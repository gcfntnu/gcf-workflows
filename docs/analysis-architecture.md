# Downstream analysis architecture

Durable principles for the quantified measurements of the scientific workflows (small RNA, bulk RNA-seq,
single-cell, metagenome, WGS) and for analysing them after production: data and measurement semantics, scientific
constraints, execution boundaries and validation.
This page is not a design for every implementation, and existing implementations are not templates: each moves
towards these principles when it is next reworked.

Where the workflows are going, and the target level of each capability, are in the [master plan](masterplan.md).
What a workflow does now is in its own documentation; where the code does not yet meet a requirement, the work is in
the issues.

[Requirements](#requirements) are stable. [Current conventions](#current-conventions) describe how things are done
now; each may change through the issue it names.

The small-RNA benchmark's own design is in [its README](../smallrna/benchmark/README.md).

## Service levels and terms

- **Delivery levels** group what a project gets delivered:
  - L1: the FASTQ files;
  - L2: standard QC and quantification or alignment;
  - L3: downstream work.

  They are not code or repository boundaries. A product's level does not decide where its code lives or which context
  runs it (requirement 10). What standard delivery covers can change, and an analysis can be a Level 2 product, such as
  small RNA's PCA. A workflow's delivery rules group the products it stages by level, in `rules/bfq/bfq_level<N>.smk`:
  default has Level 1 only; metagenome, microbiome and wgs stop at Level 2; rnaseq, smallrna and singlecell (apart from
  its TCR route) have a Level 3 group, which is empty.
- **Service and maintenance levels** are the target of each intended capability in the [master plan](masterplan.md):
  delivered by default, maintained on request, or enabled by the measurements for project-specific analysis, which we
  do not maintain.
- **"Analysis"** names three things:
  - the gcf-bfq stage named analysis, which runs a project's production target `multiqc_report` ([suite.md](suite.md));
  - workflow rules in `rules/analysis/`, with outputs conventionally under `ANALYSIS_INTERIM`
    ([architecture.md](architecture.md#stages)), which singlecell and microbiome include in production (#600);
  - work on production's outputs outside production: independent analyses, run from entry files
    (`<workflow>/analysis/<name>.smk`, [models.md](models.md)), and one-off research.

  On this page, an analysis is the last kind.
- **Repositories.** [suite.md](suite.md#ownership) gives each repository's ownership. For analyses:
  - gcf-bfq runs production targets and no independent analyses;
  - gcf-tools initializes projects;
  - gcf-docker publishes the images analyses run in, including research environments with the readers;
  - gcf-workflows holds the scientific code of production, analyses and benchmarks.

## Requirements

1. **Canonical measurements.**
   - In the RNA workflows, AnnData/MuData is the canonical representation of quantified molecular measurements.
     In metagenome and WGS it is the preferred direction for new matrix-oriented measurements, subject to the domain's
     requirements.
   - The objects complement FASTQ, BAM, CRAM and other appropriate formats; they do not replace them.
   - The canonical measurements carry enough to analyse them flexibly, without reconstructing the production
     quantification.
   - The object is the normal starting point for analysing those measurements. Research may also start from other
     sources: reads, alignments, QC data, external data.
   - Delivered TSV and other exports remain deliverables, not the internal analysis interface.
   - An analysis reads rule outputs in the project folder (what it reads is in a production rule's `output:`), not a
     delivery; it is not meant to be reproduced from a customer delivery.
2. **Self-sufficient objects.** An object carries what is needed to interpret its measurements:
   - matrices and named layers;
   - the identities of observations and features, and the entities behind them;
   - sample metadata;
   - exposure (library sizes) that cannot be derived from the object itself;
   - the measurement semantics that analyses need.

   Standalone QC reports and workflow logs stay outside the object; observation-level QC decisions and the provenance
   of a representation can be part of it.

   **Columns first** for new fields (#705). Facts about observations and features are `obs` and `var` columns,
   partly filled where they apply to some rows only. A one-to-many link is a separated text column, with one
   separator per workflow contract.
   `uns` holds what has no observation or feature axis: small records about the whole object, and tables of a relation
   or entity of their own. Each such table is read by the object type's tested readers, and exported as a table where
   users need it. The small-RNA rule: [contract, section 12](../smallrna/docs/anndata-contract.md#12-new-fields).
3. **One metadata model with explicit relationships.**
   - Biological sample, technical library, observation and feature are entities.
   - Their relationships are explicit, with their cardinality stated.
     Samples and libraries may be many-to-many: several libraries per sample, several samples per library.
     A single-cell observation (a barcode) belongs to one sample and one library, as the single-cell contract
     requires; a derived observation, such as a pseudobulk, may come from many cells, libraries or samples, so no
     observation is assumed to have exactly one library.
   - The replicate unit is explicit.
   - The [single-cell metadata contract](../singlecell/docs/metadata-contract.md) is the starting point for a
     shared core (#604).
   - Metadata that arrives after delivery (a design, new covariates) is added by an explicit, recorded join on entity
     identity, under the same rules, not by rewriting the object.
4. **Values as written; types are not roles.**
   - Values and levels are stored exactly as written, and missing values have a declared meaning.
   - No type is inferred from values: non-text types are declared at ingestion.
   - A stored type is not a statistical role; the analysis decides whether a variable is a factor, a slope, a
     grouping or a selection criterion.
5. **Measurement semantics, grown from need.**
   - An object records the semantics analyses have shown they need, such as integer or fractional counts, the
     counting universe or eligibility, and the exposure definition.
   - There is no measurement ontology up front.
6. **Derived representations.**
   - Aligned derived measurements, such as pseudobulk, isomiR or seed abundance, compositions, scores and entropy,
     are preferably AnnData objects that name their source and semantics, so they can feed further analyses.
   - They are built in memory when cheap and used once, and persisted when expensive, reused or delivered.
   - Other products (result tables, model artifacts, gene sets, figures) use the format that suits them.
7. **Native R and Python access.** Each object type has a named, tested reader in both languages (#604).
8. **Production measurements are protected.**
   - Research never rebuilds or modifies completed production outputs, and production never depends on research or
     on experimental code.
   - Production and independent analyses do not write the same outputs, and neither needs the other to succeed.
     An analysis whose input is missing fails; it does not schedule the input's producer.
   - A benchmark may run production code explicitly, in projects it owns, never in a production project.
   - Within research, analyses resolve their own dependencies freely, apart from production outputs, which they only
     read.
9. **Three tiers.** Tiers are maintenance and test obligations, not places in the code.
   - **Production:** strict contracts, full validation, conservative change.
   - **Recurring analyses:** light shared configuration, Snakemake integration and documented outputs, where
     recurring use justifies them.
   - **One-off research:** read the object and use any R or Python library. Nothing more is required.

   Shared code is extracted from working implementations, at the earliest when a second one shows the same need
   (requirement 11).
   Benchmarks and other expensive scientific validation run explicitly, not in routine CI, which tests their code on
   synthetic data.
   Experimental work may be archived without indefinite support. An approach kept after it was not chosen has a stated
   status and is not presented as a validated method, as the routes the small-RNA benchmark compares with the
   workflow's own are kept in the benchmark, not in the workflow.
   The [master plan](masterplan.md#service-and-maintenance-levels)'s levels map onto these tiers: a capability
   delivered by default carries production's obligations; one maintained on request carries at least a recurring
   analysis's (production's, where production runs it); one the measurements only enable is one-off research and
   carries none of ours. Where a capability runs, independently or in production, is an execution context
   (requirement 10), not a level.
10. **Capabilities and execution contexts.**
    - A capability is maintained code with explicit inputs and outputs: a script or a set of functions.
      Several execution contexts can call it: production, independent analyses, benchmarks and one-off research.
    - Each context owns its DAG, its configuration and its outputs.
    - A capability takes the semantics it needs as inputs; it does not infer them from the workflow or context that
      calls it. Code that production calls meets production's obligations, whoever else calls it.
    - Whether a step runs automatically in production (internal QC included), whether it is production-ready and
      whether it is delivered are separate decisions; its delivery level decides none of them.
11. **Shared code needs a concrete justification.**
    - Shared statistical or measurement semantics are necessary for common code, not sufficient: extraction needs a
      concrete scientific and technical basis, and two workflows doing something similar is not one. What differs per
      workflow, such as which layer is counted or how exposure is defined, stays with that workflow.
    - Common code is extracted from working implementations (requirement 9), with explicit inputs, outputs and
      contracts.

Dependencies between requirements:

- An R analysis that reads an object directly needs that object type's tested R reader. Until then it may use an
  explicit adapter, labelled as one.
- An analysis that takes variable types from stored metadata needs typed ingestion for that workflow. Until then it
  treats metadata as text.
- Differential expression on a workflow's object needs that object; the two can be developed together.
- A composition analysis needs its parent totals defined in its representation.

## Quantification and representations

- **Two ways to a measurement matrix.** Feature-based quantification counts reads on named features, defined by a
  reference (genes, transcripts, miRNAs, taxa) or observed in the project (isomiRs). Coordinate-based quantification
  measures reference positions (genomic windows, regional coverage, reference-associated processing positions). For
  coordinate-based measurements, the reference and the interval definitions are part of the feature identity
  (requirement 2). Coordinate-based quantification does not mean that every workflow must produce or keep a BAM file.
- **Exploratory analysis depends on the representation.** The normalization, transformation, feature selection and
  distance of a PCA, MDS, sample similarity or clustering depend on the measurement representation.
  Exploratory analysis is a capability that any execution context can call; a PCA figure in a QC report is
  production calling it, with its choices fixed by the workflow.

## Scientific constraints

- **The measurement type constrains which methods are eligible, but does not by itself make an analysis valid.**
  Design, replication, variance structure and assumptions do.
  For example, fractional allocated counts rule out methods that require integers.
- **Exposure belongs to the representation.**
  - It is defined over the complete eligible universe and kept through sample selection and statistical filtering.
  - A method that normalizes internally reports what it used.
  - Not every model needs an exposure.
- **The replicate unit decides inference.** A comparison of single-cell samples uses pseudobulk or an explicit
  grouping structure, not cells as replicates.
- **Neither a structural zero nor a missing value is a measured zero.**
- **Selections stay distinct:**
  - eligibility and choice of representation belong to the representation;
  - sample selection belongs to the model;
  - expression filtering belongs to the method.
- **Model and hypothesis are separate** (the design, and the contrasts tested on it).
  - Engines encode designs differently, so a recurring analysis records the design and hypotheses it resolved.
  - A shared specification does not mean equivalent estimates from different engines.
- **Grouping mechanisms are different models:** a fixed term, a correlation within blocks and a random effect.
- **The multiple-testing family**, that is, which tests are adjusted together (per contrast, across contrasts,
  across features), is part of a result's definition and is documented with it.

## How analyses fit

All of them start from the same data contract; their methods, interfaces and outputs may differ.

| Analysis | Representation | Methods, for example |
| --- | --- | --- |
| Bulk and small-RNA differential expression | counts with eligibility and exposure | limma-voom, edgeR, DESeq2; pertpy's wrappers for integer counts |
| Single-cell differential expression | pseudobulk | the same count methods |
| Signatures, regulator activity | expression and a gcfdb resource, giving scores | decoupler, then a model on the scores |
| Regression on derived measures | scores, entropy, ratios | limma, statsmodels, mixed models |
| Differential usage | compositions with independently defined parent totals | diffSplice, usage models |
| Cell composition, neighbourhoods, distances | cells with typed labels | pertpy (scCODA, Milo, distances), as analyses of their own |
| Set-based enrichment | a fit's expression and weights | limma CAMERA and FRY |
| Exploratory analysis | a normalized, transformed and feature-selected representation, with a distance | PCA, MDS, sample similarity, clustering |
| Diversity and community composition | taxon abundances with their hierarchy | diversity indices, ordination |

What is common is the data contract and the metadata model. A model vocabulary is shared only by recurring designs.

## Model specification for recurring analyses

[models.md](models.md) is a convenience for recurring analyses, not a framework for research code. Its direction
(#548):

- **Role keys for the common case:** `condition`, `ref_level`, `covariates`, `continuous`, `batch` and `pairs`,
  validated and recorded.
- **A literal formula** (`formula`) carries what the role keys cannot, with the engine's native semantics: its own
  formula machinery encodes the variables. It replaces `covariates`, `continuous`, `batch` and `pairs`, which it is
  never combined with; `condition` and `ref_level` go with both forms.
- **Keys of their own,** with either form: `block` for methods that model grouping outside the formula, and `subset`
  and `exclude`.
- **Native specifications** (random effects, joint hypotheses, method-specific designs) pass through, and are recorded.
- **Hypotheses are named contrasts**, and the multiple-testing family is stated.
- **`method` names one implementation.** There is no backend key, registry or universal schema.
- **The entry file identifies the analysis**, and each call uses its own models file.

## Not standardized

- One-off research.
- Result schemas across analysis types; analyses of one type may share a table shape.
- A formula or selection language across R and Python.
- Plugin frameworks.
- AnnData for every product.
- Persisting every representation.

## Current conventions

How things are done now. Paths stay as they are until the issue named changes them.

- **One repository.** Production, analyses and benchmarks are all in gcf-workflows, a decision of record in the
  [master plan](masterplan.md#decisions-of-record). Explicit interfaces (files, entry points, contracts) keep them
  portable.
- **Locations.**
  - Independent analyses are entry files in `<workflow>/analysis/`, with their defaults files beside them.
  - Their shared Snakemake helpers are in `common/models.smk`.
  - The small-RNA benchmark is in `smallrna/benchmark/`.
- **Running an analysis** follows [models.md](models.md#running-an-analysis): an entry includes nothing of production
  and reads existing files, named by keys whose defaults are the project's.
- **The small-RNA benchmark** meets production only through a project's files: its configuration (`config.yaml`),
  filtered reads, filter reports, count tables and records.
  - It runs in benchmark projects, whose production run is part of the benchmark.
  - It includes the gcfdb modules of the references it shares with production, so it can build a missing shared
    reference under the same reference root. The benchmark shares these references with production by decision.
- **Tests.** Each workflow family has a CI workflow file; what each runs is in [development.md](development.md#ci).
  Benchmark datasets are not run in CI.
- **Analyses included in production.** singlecell and microbiome include analysis rules in their production runs;
  whether each moves to an entry file or becomes production QC is decided in #600.
- **Shared analytical code.** Where common differential-mean functions live, and when they are extracted from the
  small-RNA engine, is decided in #658.

## Validation

- **Readers:** conformance between the real writer and both readers: identities and order, layers, fractional values,
  types and missingness.
- **Analyses:**
  - simulated data with known truth, and calibration on null data;
  - equivalence with any predecessor on the same input;
  - representative real data, with the results kept out of public records.
- **Production:** that production does not depend on research stays tested.
