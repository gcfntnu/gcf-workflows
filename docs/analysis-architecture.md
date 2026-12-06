# Downstream analysis architecture

Direction and principles for analysing the quantified measurements of the RNA workflows (bulk RNA-seq, small RNA,
single-cell) after production, and how such analyses relate to production and to benchmarking.
This page is not a design for every implementation, and existing implementations are not templates: each moves
towards these principles when it is next reworked.

Its statements are of three kinds, in separate sections:

- [**Requirements**](#requirements) are stable. Where the code does not meet one yet, the
  [status table](#where-things-stand) names the issue that brings it there.
- [**Current conventions**](#current-conventions) describe how things are done now. Each may change through the issue
  it names.
- [**Open decisions**](#open-decisions) name the issue that decides them, if there is one.

The small-RNA benchmark's own design is in [its README](../smallrna/benchmark/README.md).

## Service levels and terms

- **Service levels** describe what a project gets delivered:
  - L1: the FASTQ files;
  - L2: standard QC and quantification or alignment;
  - L3: downstream work.

  They are not code or repository boundaries. A product's level does not decide where its code lives or which context
  runs it (requirement 10). What standard delivery covers can change, and an analysis can be a Level 2 product, such as
  small RNA's PCA. A workflow's delivery rules group the products it stages by level, in `rules/bfq/bfq_level<N>.smk`:
  default has Level 1 only; metagenome, microbiome and wgs stop at Level 2; rnaseq, smallrna and singlecell (apart from
  its TCR route) have a Level 3 group, which is empty.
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
  - gcf-docker publishes the images analyses run in, including research environments with the readers
    ([gcf-docker#69](https://github.com/gcfntnu/gcf-docker/issues/69));
  - gcf-workflows holds the scientific code of production, analyses and benchmarks.

## Requirements

1. **Canonical measurements.**
   - In the RNA workflows, AnnData/MuData is the canonical representation of quantified molecular measurements.
     Bulk RNA-seq is to deliver MuData too (#605).
   - The object is the normal starting point for analysing those measurements. Research may also start from other
     sources: reads, alignments, QC data, external data.
   - Delivered TSV exports remain deliverables, not the internal analysis interface.
2. **Self-sufficient objects.** An object carries what is needed to interpret its measurements:
   - matrices and named layers;
   - the identities of observations and features, and the entities behind them;
   - sample metadata;
   - exposure (library sizes) that cannot be derived from the object itself;
   - the measurement semantics that analyses need.

   Standalone QC reports and workflow logs stay outside the object; observation-level QC decisions and the provenance
   of a representation can be part of it.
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
7. **Native R and Python access.** Each object type has a named, tested reader in both languages (#604,
   [gcf-docker#69](https://github.com/gcfntnu/gcf-docker/issues/69)).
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

   Shared code is extracted when a second implementation shows the same need.
   Benchmarks and other expensive scientific validation run explicitly, not in routine CI, which tests their code on
   synthetic data.
   Experimental work may be archived without indefinite support. An approach kept after it was not chosen has a stated
   status and is not presented as a validated method, as the routes the small-RNA benchmark compares with the
   workflow's own are kept in the benchmark, not in the workflow (#598).
10. **Capabilities and execution contexts.**
    - A capability is maintained code with explicit inputs and outputs: a script or a set of functions.
      Several execution contexts can call it: production, independent analyses, benchmarks and one-off research.
    - Each context owns its DAG, its configuration and its outputs.
    - A capability takes the semantics it needs as inputs; it does not infer them from the workflow or context that
      calls it. Code that production calls meets production's obligations, whoever else calls it.
    - Whether a step runs automatically in production (internal QC included), whether it is production-ready and
      whether it is delivered are separate decisions; its service level decides none of them.
11. **Shared code follows shared semantics.**
    - Code is common where the statistical or measurement semantics are the same, not because two workflows do
      something similar. What differs per workflow, such as which layer is counted or how exposure is defined, stays
      with that workflow.
    - Common code is extracted from working implementations (requirement 9), with explicit inputs, outputs and
      contracts.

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

What is common is the data contract and the metadata model. A model vocabulary is shared only by recurring designs.

## Model specification for recurring analyses

[models.md](models.md) is a convenience for recurring analyses, not a framework for research code. Its direction
(#548):

- **The model is a literal formula** with the engine's native semantics: its own formula machinery encodes the
  variables, and roles are written in the formula (a factor, a slope, a random effect where the method has one).
- **Shorthand** for the common case: `condition`, `ref_level` and `covariates`.
- **Separate keys only for what a formula cannot carry:** `block` for methods that model grouping outside the formula,
  and `subset` and `exclude`.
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

- **One repository.** Production, analyses and benchmarks are all in gcf-workflows. Explicit interfaces (files, entry
  points, contracts) keep them portable.
- **Locations.**
  - Independent analyses are entry files in `<workflow>/analysis/`, with their defaults files beside them.
  - Their shared Snakemake helpers are in `common/models.smk`.
  - The small-RNA benchmark is in `smallrna/benchmark/`.
- **Running an analysis** follows [models.md](models.md#running-an-analysis): an entry includes nothing of production
  and reads existing files, named by keys whose defaults are the project's (#656).
- **The small-RNA benchmark** meets production only through a project's files: its configuration (`config.yaml`),
  filtered reads, filter reports, count tables and records.
  - It runs in benchmark projects, whose production run is part of the benchmark.
  - It includes the gcfdb modules of the references it shares with production, so it can build a missing shared
    reference under the same reference root (#659).
- **Tests.** Each workflow family has a CI workflow file ([development.md](development.md#ci)). Small RNA's runs
  production and analysis tests for any change outside other workflows and the benchmark; the benchmark's own CI
  workflow runs its tests when it changes and weekly, and production changes run its contract tests (#657). Benchmark
  datasets are not run in CI.
- **Small RNA is the pilot.** Its objects, analysis entry and benchmark are where these principles are tried first.
  - Bulk RNA-seq follows, with its object (#605) and its models (#548), then single-cell pseudobulk.
  - The analyses that singlecell and microbiome include in production move to entry files or become production QC
    (#600).

### Where things stand

| Area | Now | Direction |
| --- | --- | --- |
| Metadata model | single-cell contract; small RNA has reserved columns; bulk has none | shared core (#604) |
| Types | small RNA's and single-cell's objects keep the sheet as written (#549, #604); rnaseq and microbiome readers infer types; the configuration's `samples:` path types values through YAML | values as written at ingestion and in every reader (#604, #610; microbiome #616) |
| Semantics | small RNA's layer rules and eligibility; single-cell count provenance | grown from need |
| Readers | Python; R tested against Python in CI for small RNA's MuData (`common/scripts/read_h5mu.R`) and single-cell's filtered AnnData (`anndataR::read_h5ad`); single-cell's preprocessed object untested in R | tested readers in both (#604, gcf-docker#69) |
| Bulk RNA-seq | count tables; SARTools differential expression only through a manual include, with its own keys | MuData (#605); recurring analyses (#548) |
| Production boundary, small RNA | the DE entry includes nothing of production: it reads the delivered miRNA tables and a sample table, in the project or in a separate workspace, and a missing one stops it; its results go to a folder of its own (`analysis/de/<model>/` in a project) | in place (#656); the sample table comes from the object with #564 |
| Production boundary, singlecell and microbiome | production includes their analysis rules; singlecell's automatic-QC mask, written under `QUANT_INTERIM`, is an input of the aggregated object, which Level 2 delivers in a project with aggregation | moved to entry files, or named production QC (#600) |
| Benchmark boundary | its own workflow, reading a project's configuration and files; its routes write in a folder of their own beside production's `quant/` (`data/tmp/smallrna/benchmark/`); the filter settings it uses are read from the project's reports and records, and recorded with the evaluation; its reference modules can build a missing shared reference, which each route records | in place (#659); references stay shared by decision |
| Tests and CI | small RNA's production CI (production, the DE entry's dry runs, the benchmark's contract tests) runs for every change but those confined to other workflows, the benchmark or docs; the benchmark's runs when it changes and weekly; the DE engine's numerical R tests run locally with `DE_RSCRIPT` | in place (#657) |
| Model specification | flat keys, implemented by small-RNA differential expression; condition-centred formula | literal formula, shorthand, native pass-through (#548) |
| Small-RNA differential expression | reads the delivered tables | reworked on the object (#564) |
| Shared analytical code | the small-RNA DE engine (`smallrna/analysis/scripts/de.R`); the benchmark has its own | common differential-mean functions, extracted from the small-RNA engine (#658) |

## Open decisions

| Decision | Decided in |
| --- | --- |
| CI test selection and required checks per context | #657, agreed before CI changes |
| Location and interface of shared analytical code, and when to extract it | #658 |
| Whether singlecell's automatic QC is production QC or an independent analysis | #600 |
| Where one-off and experimental research lives | no issue yet |
| Whether the repository is split | no issue; not now |

## Work areas

These are categories for organizing issues, not a framework. Each area moves forward on its own.

| Area | Scope | Issues |
| --- | --- | --- |
| Data contracts and metadata | shared core, typed ingestion, joins, semantics, readers | #604, #549 (small RNA), #605 (bulk) |
| Research environments | R and Python environments with the readers | [gcf-docker#69](https://github.com/gcfntnu/gcf-docker/issues/69); reader tests in #604 |
| Recurring statistical analyses | model specification and routing (#548), small-RNA DE on the object (#564), shared differential-mean functions (#658) | #548, #564, #658 |
| Representations and downstream methods | small-RNA representations, differential usage, enrichment and signatures, pseudobulk | #578, #565–#567, #606 |
| Execution boundaries | small-RNA analysis entry orchestration (#656), test responsibilities (#657), the benchmark boundary (#659), analyses included in production (#600) | #656, #657, #659, #600 |

Dependencies that genuinely exist:

- An R analysis that reads an object directly needs that object type's tested R reader. Until then it may use an
  explicit adapter, labelled as one.
- An analysis that takes variable types from stored metadata needs typed ingestion for that workflow. Until then it
  treats metadata as text.
- Bulk differential expression on the object needs the bulk object; the two can be developed together.
- A composition analysis needs its parent totals defined in its representation.

## Validation

- **Readers:** conformance between the real writer and both readers: identities and order, layers, fractional values,
  types and missingness.
- **Analyses:**
  - simulated data with known truth, and calibration on null data;
  - equivalence with any predecessor on the same input;
  - representative real data, with the results kept out of public records.
- **Production:** that production does not depend on research stays tested.
