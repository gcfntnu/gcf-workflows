# Downstream analysis architecture

Direction and principles for analysing the quantified measurements of the RNA workflows (bulk RNA-seq, small RNA,
single-cell) after production.
This page is not a design for every implementation, and existing implementations are not templates: each moves
towards these principles when it is next reworked.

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
   - Research never rebuilds or modifies completed production outputs, and production never depends on research.
   - Within research, analyses resolve their own dependencies freely.
9. **Three tiers.**
   - **Production:** strict contracts, full validation, conservative change.
   - **Recurring analyses:** light shared configuration, Snakemake integration and documented outputs, where
     recurring use justifies them.
   - **One-off research:** read the object and use any R or Python library. Nothing more is required.

   Shared code is extracted when a second implementation shows the same need.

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

## Work areas

These are categories for organizing issues, not a framework. Each area moves forward on its own.

| Area | Scope | Issues |
| --- | --- | --- |
| Data contracts and metadata | shared core, typed ingestion, joins, semantics, readers | #604, #549 (small RNA), #605 (bulk) |
| Research environments | R and Python environments with the readers | [gcf-docker#69](https://github.com/gcfntnu/gcf-docker/issues/69); reader tests in #604 |
| Recurring statistical analyses | model specification, analysis entries | #548, #564 |
| Representations and downstream methods | small-RNA representations, differential usage, enrichment and signatures, pseudobulk | #578, #565–#567, #606 |

Dependencies that genuinely exist:

- An R analysis that reads an object directly needs that object type's tested R reader. Until then it may use an
  explicit adapter, labelled as one.
- An analysis that takes variable types from stored metadata needs typed ingestion for that workflow. Until then it
  treats metadata as text.
- Bulk differential expression on the object needs the bulk object; the two can be developed together.
- A composition analysis needs its parent totals defined in its representation.

## Where things stand

| Area | Now | Direction |
| --- | --- | --- |
| Metadata model | single-cell contract; small RNA has reserved columns; bulk has none | shared core (#604) |
| Types | small RNA's and single-cell's objects keep the sheet as written (#549, #604); rnaseq and microbiome readers infer types; the configuration's `samples:` path types values through YAML | values as written at ingestion and in every reader (#604, #610; microbiome #616) |
| Semantics | small RNA's layer rules and eligibility; single-cell count provenance | grown from need |
| Readers | Python; R tested against Python in CI for small RNA's MuData (`common/scripts/read_h5mu.R`) and single-cell's filtered AnnData (`anndataR::read_h5ad`); single-cell's preprocessed object untested in R | tested readers in both (#604, gcf-docker#69) |
| Bulk RNA-seq | count tables; SARTools differential expression only through a manual include, with its own keys | MuData (#605); recurring analyses (#548) |
| Production boundary | an analysis entry includes the project's production Snakefile, so a missing or stale production output is rebuilt in the analysis call ([models.md](models.md), dry-run first) | production outputs protected (#548) |
| Model specification | flat keys, implemented by small-RNA differential expression; condition-centred formula | literal formula, shorthand, native pass-through (#548) |
| Small-RNA differential expression | reads the delivered tables | reworked on the object (#564) |

## Validation

- **Readers:** conformance between the real writer and both readers: identities and order, layers, fractional values,
  types and missingness.
- **Analyses:**
  - simulated data with known truth, and calibration on null data;
  - equivalence with any predecessor on the same input;
  - representative real data, with the results kept out of public records.
- **Production:** that production does not depend on research stays tested.
