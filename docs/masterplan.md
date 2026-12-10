# Master plan

Where gcf-workflows is going, and what we consider sufficient maturity for each scientific workflow and for the
repository as a whole.

This page is stable. It describes intended capabilities and their target service levels; it does not track
implementation. What a workflow does now is in its own documentation, and the work that remains is in the issues.
A target named here is an intention: it does not say that the capability exists, or that it is being worked on.
Where a target differs from what a workflow does now, the workflow documentation describes the current behaviour.

The durable scientific requirements, data and measurement semantics and execution boundaries are in the
[downstream analysis architecture](analysis-architecture.md). This page refers to it rather than repeating it.

## Purpose and scope

gcf-workflows supports the scientific and computational responsibilities of a sequencing core facility. Its
objectives are:

- reliable and reproducible processing of sequencing data;
- scientifically meaningful and well-defined quantitative measurements;
- comprehensive and informative quality control;
- accessible data representations that support downstream research;
- maintained analytical capabilities for recurring scientific questions;
- biological interpretation of quantified measurements where appropriate;
- efficient reuse of computational and scientific capabilities across workflows;
- scientific validation of the methods we maintain.

We do not try to standardize every scientific analysis a customer might undertake. The aim is a solid foundation of
maintained capabilities that covers common requirements and makes specialized research straightforward.

## Capability model

The scientific workflows are described by related capabilities:

- processing and preservation of primary sequencing evidence;
- reference alignment or sequence classification;
- quantification of molecular measurements;
- construction of analytical representations;
- quality control and exploratory analysis;
- statistical inference;
- biological interpretation.

Not every workflow needs every capability to the same extent.

**Canonical measurements.** AnnData and MuData are the canonical representations of matrix-oriented RNA
measurements, and the preferred direction for new matrix-oriented measurements in metagenome and WGS, subject to
domain-specific requirements. They complement FASTQ, BAM, CRAM and other appropriate formats; they do not replace
them. The canonical measurements are to carry enough information for flexible downstream analysis, so that downstream
users need not reconstruct the production quantification. Metadata, feature and observation identity and measurement
semantics are fundamental parts of them; their provenance is recorded with them, in the object or beside it as each
workflow's contract defines.

**Two ways to a measurement matrix.** Feature-based quantification counts named features, defined by a reference
(genes, transcripts, miRNAs, taxa) or observed in the project (isomiRs). Coordinate-based quantification measures
reference positions: genomic windows, regional coverage, reference-associated processing positions. Most of our
workflows have reference-associated evidence, so their measurements need not be limited to predefined features. WGS is
the clearest first application of coordinate-based quantification; related capabilities may be useful in the RNA
workflows. This does not mean that every workflow must produce or keep a BAM file.

**Representations.** Downstream analysis may build other representations from the canonical measurements: abundance,
conditional usage, composition, diversity, pseudobulk, biological activity. Different questions need different
representations; no single normalized matrix serves every purpose.

## Service and maintenance levels

Each intended capability has a target level. The level is an explicit decision; it is never inferred from the
capability's place on this page.

| Level | Meaning |
| --- | --- |
| **Delivered by default** | Runs in a project's production run and is part of its standard delivery. |
| **Maintained on request** | Maintained, documented and validated code that runs when a project asks for it, as an independent analysis or a production option. |
| **Enabled** | The delivered measurements and evidence (canonical objects, alignments, other delivered files) make the analysis possible for project-specific work. We do not maintain it: an object that lets a researcher do an analysis is not a capability of ours. |

Two further labels appear in the tables. **Internal** marks our own assurance, such as a scientific benchmark,
which is maintained but is not a service to projects. **Not maintained** marks what is outside a workflow's maturity
criteria.

The levels map onto the maintenance tiers of the architecture page (production, recurring analyses, one-off research;
[requirement 9](analysis-architecture.md#requirements)): delivered by default carries production's obligations,
maintained on request at least a recurring analysis's, and enabled is one-off research. Whether a capability runs in
production or independently is an execution context, not a level. The levels are not the delivery levels L1 to L3 of a
project, which group delivered products ([terms](analysis-architecture.md#service-levels-and-terms)).

## What maturity means

A workflow is mature when it provides its intended capabilities at their target levels, and each capability that is
delivered, maintained or internal is reliable, documented and validated. For an enabled analysis, that applies to the
measurements that enable it, not to the analysis. Documented contracts, tests and validation evidence are how this is
established, not objectives in themselves; what counts as validation is in the
[architecture page](analysis-architecture.md#validation).

The order in which work is done does not decide what belongs to a workflow's maturity. A capability is a target here
whether or not it is being worked on, and a current development goal can be narrower than the target.

A proposed change is judged by what it contributes: an existing capability made reliable or validated, a missing
capability at its target level, or an optional extension that maturity does not need.

Maturity does not mean that development stops. A mature workflow moves into ordinary maintenance and incremental
improvement.

## Workflows

### Small RNA

Small RNA is the pilot of the wider downstream analysis architecture. The aim is a coherent and useful scientific
workflow, not every possible small-RNA method.

| Intended capability | Target |
| --- | --- |
| Quantification by the maintained routes, scientifically validated | Delivered by default |
| Canonical MuData with molecular and reference annotations | Delivered by default |
| QC report | Delivered by default |
| Exploratory analysis: a figure of sample relationships (PCA or similar) in the QC report | Delivered by default |
| Exploratory analysis: the common capability | Maintained on request |
| RNA-class and other molecular composition measurements | Delivered by default |
| miRNA and isomiR differential abundance | Maintained on request |
| Differential usage | Maintained on request |
| Processing representations | Maintained on request |
| Initial functional enrichment and biological interpretation | Maintained on request |
| Statistical analysis of composition | Enabled |
| Scientific benchmark and computational regression tests | Internal |

Not required: quantification routes that the benchmark compares with the maintained ones (they are kept in the
benchmark, not offered by the workflow), and small-RNA methods beyond these rows.

### Bulk RNA-seq

Bulk RNA-seq is the next major consumer of the architecture and the capabilities established in small RNA, reusing
the statistical and exploratory capabilities where their semantics and implementation genuinely fit. Its recurring
downstream analyses are to run independently of production, as the architecture page requires.

| Intended capability | Target |
| --- | --- |
| Gene and transcript quantification | Delivered by default |
| Canonical gene and transcript MuData | Delivered by default |
| QC report, including coordinate-based QC from the alignments | Delivered by default |
| Exploratory analysis: a figure of sample relationships (PCA or similar) in the QC report | Delivered by default |
| Exploratory analysis: the common capability | Maintained on request |
| Gene-level differential expression | Maintained on request |
| Transcript-level differential expression and usage | Maintained on request |
| Functional enrichment and biological activity | Maintained on request |
| Coordinate-based measurements beyond QC, from the delivered alignments | Enabled |

### Single-cell

Single-cell extends the architecture to hierarchical observations and cell populations. Measured counts stay
distinct from the analytical representations used for integration, clustering and annotation.

| Intended capability | Target |
| --- | --- |
| Quantification, cell identification and canonical AnnData | Delivered by default |
| Explicit biological sample, library and cell identities | Delivered by default |
| QC, including doublet detection | Delivered by default; whether automatic QC is production QC or an independent analysis is still to be decided in [#600](https://github.com/gcfntnu/gcf-workflows/issues/600) |
| Preprocessing and cell-level exploratory analysis | Maintained on request; the preprocessed AnnData is to leave the default delivery ([#600](https://github.com/gcfntnu/gcf-workflows/issues/600)) |
| Optional integration and batch correction | Maintained on request |
| Cell population identification and annotation | Maintained on request |
| Pseudobulk measurements and replicate-aware differential analysis | Maintained on request |
| Cell population composition and differential abundance | Maintained on request |
| Functional interpretation and cellular activity representations | Maintained on request |

The existing specialised routes, velocity, TCR, Multiome GEX, donor demultiplexing and CellBender, are kept. They are
outside the maturity criteria: maturity neither needs them nor is measured by them. Other specialized analyses remain
possible without becoming mandatory parts of the maintained workflow.

### Metagenome

Metagenome is to become a coherent consumer of the matrix-oriented abundance and composition architecture,
amplicon sequencing included.

| Intended capability | Target |
| --- | --- |
| Taxonomic classification and abundance estimation | Delivered by default |
| Quantitative taxonomic representation with explicit hierarchy and aggregation semantics | Delivered by default |
| QC report | Delivered by default |
| Exploratory analysis: a figure of sample relationships (PCA or similar) in the QC report | Delivered by default |
| Exploratory analysis: the common capability | Maintained on request |
| Diversity and community composition | Maintained on request |
| Scientifically appropriate differential abundance | Maintained on request |
| Functional profiling, assembly and other specialized analyses | Not maintained |

The existing BIOM and phyloseq deliverables are taken into account when the canonical AnnData/MuData representation
is evaluated.

### WGS

WGS projects have had very heterogeneous downstream objectives, so their downstream analyses are not standardized into
a generic workflow. That flexibility is to stay, while WGS is brought into the common quantitative and exploratory
architecture.

| Intended capability | Target |
| --- | --- |
| Genome alignment and alignment QC | Delivered by default |
| Regional genomic coverage as a sample-by-interval AnnData, with reference metadata and explicit measurement semantics | Delivered by default |
| Coverage-based exploratory analysis: PCA and sample similarity | Delivered by default |
| Exploratory analysis: the common capability | Maintained on request |
| Interpretation and visualization of regional coverage differences | Maintained on request |
| Generic variant calling, somatic and structural variation analysis, other specialized genomic analyses | Not maintained |

The coverage capability is to be evaluated for reuse in the other reference-aligned workflows.

## Other workflows

- `default` has a deliberately limited operational scope.
- `microbiome` and `sars-cov2` are outside the active scientific development programme; amplicon ambitions sit under
  metagenome.

## Cross-workflow capabilities

We look for common computational capabilities in canonical measurement and metadata handling, construction of
analytical representations, reference-coordinate quantification, exploratory analysis and visualization, feature
selection, filtering, normalization and transformation, statistical modelling and inference, biological
interpretation, reporting, and scientific and computational validation.

A shared capability does not mean identical scientific methods or presets. Common code is extracted when there is a
concrete scientific and technical basis for reuse; similar semantics in two workflows are not by themselves such a
basis. Speculative abstractions and frameworks are avoided. The rules are in the
[architecture page](analysis-architecture.md#requirements) (requirements 9 to 11).

Recurring statistical questions are to get maintained capabilities rather than a collection of unrelated scripts:
differential expression and abundance, differential molecular usage, population and molecular composition,
replicate-aware analysis, functional enrichment, and biological signatures and activity, where scientifically
appropriate. The semantics of the measurements, the experimental design, the replicate units and the hypotheses decide
which methods apply; different problems are not forced through one method for software uniformity. Biological
interpretation uses well-defined, versioned knowledge resources.

## Exploratory analysis

Exploratory analysis is a strategic capability and a maturity objective of all five scientific workflows. PCA and
other low-dimensional representations have been among the most informative QC figures at the facility.

It covers the systematic exploration of sample relationships, variation, outliers and technical or biological
structure: PCA, MDS, sample similarity, clustering, explained variance, feature loadings and associations with
experimental metadata. The right normalization, transformation, feature selection and distance depend on the
measurement representation.

Exploratory analysis is a capability that any execution context can call. Its targets are a figure of sample
relationships (PCA or similar) in the QC report of the workflows whose observations are samples, delivered by default;
a common capability, maintained on request; and project-specific investigations, which the measurements enable.

## Priorities

The primary sequence is:

1. complete the small-RNA pilot to a useful and scientifically mature state;
2. migrate bulk RNA-seq towards the common architecture;
3. extend single-cell downstream capabilities on the established foundations.

Metagenome and WGS have their own ambitions, described above. The WGS coverage capability is independent enough to be
developed separately from the RNA sequence. The common exploratory implementation may begin with bulk RNA-seq.

This is a direction of priority, not a schedule. The sequence decides what is worked on first, not what belongs to a
workflow's maturity.

## Research boundary

This plan describes maintained capabilities and concrete development ambitions for a sequencing core facility. It is
not a research agenda, a literature review or a catalogue of interesting methods.

Experimental methods and specialized investigations are not maturity criteria unless they are explicitly adopted as
maintained capabilities. The architecture enables research without committing the facility to implement it. Where
one-off and experimental research code lives is decided in [#721](https://github.com/gcfntnu/gcf-workflows/issues/721).

## Repository maturity

The repository as a whole is mature when it has:

1. stable and reproducible production;
2. well-defined canonical measurements;
3. consistent metadata and measurement semantics;
4. useful exploratory analysis;
5. maintained downstream capabilities within each workflow's declared scope;
6. scientifically justified computational reuse;
7. scientific and computational validation;
8. informative QC and reporting;
9. maintainability;
10. accurate and coherent documentation.

## Decisions of record

- **One repository.** Production, independent analyses and benchmarks stay in gcf-workflows; the repository is not
  split now. Explicit interfaces (files, entry points, contracts) keep the parts portable.
- **Changing this page.** The plan changes by pull request, with the maintainers' approval. A capability's target level
  changes only by such an explicit decision.
