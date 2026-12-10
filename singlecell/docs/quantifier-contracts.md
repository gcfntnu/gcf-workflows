# Quantifier and technology implementation contracts

## Status

This document describes the current single-cell technology- and quantifier-specific paths
used to produce canonical AnnData objects.

It is implementation documentation. It may change as library preparations, chemistries,
quantifier versions, and upstream output formats evolve.

The durable AnnData semantics are defined in `anndata-contract.md`.

## 1. Common requirement

Every supported quantifier/library-preparation path must eventually provide enough
information to construct:

- a canonical observation universe
- a canonical feature universe
- original unnormalized counts
- explicit observation-to-sample/library identity
- declared auxiliary-result coverage
- aligned optional representations where enabled

The upstream files and parsing logic used to obtain those elements are
technology-specific.

## 2. 10x Genomics + Cell Ranger

Current non-CellBender path:

```text
Cell Ranger count outputs
        |
        v
Cell Ranger called-cell universe
        |
        v
original counts + canonical identity
        |
        v
canonical filtered AnnData
```

Current CellBender-enabled path:

```text
Cell Ranger raw matrix
        |
        +--> CellBender called-cell universe
        |        |
        |        +--> denoised counts
        |
        +--> original counts projected to the same cells
                         |
                         v
                canonical filtered AnnData
```

The concrete Cell Ranger output layout is parsed by the current implementation and is not
part of the durable AnnData contract.

BFQ level-2 delivery always includes the aggregate filtered AnnData and adds the
preprocessed AnnData when preprocessing is enabled. Native matrix deliveries live
under `bfq/exprs/mtx/<method>/`: Cell Ranger retains `filtered_feature_bc_matrix/`,
Split-Pipe retains its `all-sample/` and biological-sample `DGE_filtered/` layout,
and STARsolo delivers sample and aggregate matrix/features/barcode triplets.
Cell Ranger H5 matrices and Loupe files are collected separately; aggregate
workspaces are not mirrored.

Collectors must depend on declared quantifier outputs. In particular,
`cellranger_aggr` declares `outs/count/summary.json` and `outs/aggregation.csv`
alongside its matrices and web summary, so BFQ can collect these files on a fresh
run. The collector references these named outputs directly. Canonical UMAP figures
depend on the finalized preprocessed AnnData and are collected only when
preprocessing is enabled.

### Whole-library Cell Ranger BAM

Cell Ranger 11 partitions alignments between the sample BAM and `outs/unassigned_alignments.bam` even for a singleplex run.
Reads lacking an assigned cell barcode can go to the unassigned BAM. The workflow merges both coordinate-sorted partitions
into `outs/possorted_genome_bam.bam` and writes a matching BAI or CSI index. The native BAMs stay available.
[10x BAM outputs](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/cr-outputs-bam)

### Cell Ranger count metrics in BFQ reports

BFQ delivers one wide `logs/<sample>.metrics_summary.csv` per GEX library. The native Cell Ranger 11 CSV remains in the count
pipestance under `outs/per_sample_outs/<sample>/metrics_summary.csv`. The workflow selects the following GEX metrics from its rows
for the MultiQC Cell Ranger Count module. A cached wide summary from Cell Ranger 10 is copied verbatim.

| Native scope | Report columns |
| --- | --- |
| `Library`, `Physical library ID` | Number of Reads, Estimated Number of Cells (native `Cells`), Mean Reads per Cell, Valid Barcodes, Sequencing Saturation and whole-library mapping rates |
| `Library`, `Fastq ID` | Q30 Bases in Barcode and Q30 Bases in RNA Read |
| `Cells`, whole sample or a single genome | Median Genes per Cell, Median UMI Counts per Cell and Total Genes Detected |

The report converts bare fractions to percentages and preserves values already marked with a percent sign.
The single-library run must supply read and cell counts. Other unavailable metrics stay empty.
On a mixed-genome run, separate per-genome medians and gene counts remain in the native CSV.
The workflow uses the sample-wide measurement if one is present.
[10x count metrics format](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/cr-3p-outputs-metrics-count)
and [10x metric definitions for the multi pipeline adopted by v11 count](https://github.com/10XGenomics/cellranger/tree/669395e208db7ce03354091e271d893074294d28/lib/rust/cr_websummary/src/multi).

`python -m pytest -q singlecell/.tests/test_bfq_delivery.py` constructs synthetic
reporting DAGs for all four methods with preprocessing enabled and disabled. It
checks delivery dependencies without executing quantifiers or downloading inputs.
These checks do not cover real quantifier outputs or delivery archives; a server integration run
would verify compatibility with both.

## 3. 10x Genomics + STARsolo

Current non-CellBender path:

```text
STARsolo outputs
      |
      v
STARsolo called-cell universe
      |
      v
original counts + canonical identity
      |
      v
canonical filtered AnnData
```

STARsolo may also provide per-cell technical statistics and optional velocity-like count
components. When configured as required outputs, their coverage must be validated rather
than silently producing partially populated metadata.

With CellBender enabled, the current design uses the CellBender-called universe together
with original quantifier counts projected from the raw matrix and aligned denoised counts.

## 4. Parse Biosciences + split-pipe

Current biological-cell path:

```text
split-pipe
   |
   +--> DGE_unfiltered
   |
   +--> DGE_filtered
             |
             v
      biological cells
             |
             v
   canonical filtered AnnData
```

Current Parse barcode and sublibrary metadata are mapped explicitly into the canonical
observation namespace.

The Split-pipe matrix reader uses the source-only `scipy.io.mmread` API supported by
SciPy 1.11 and converts the returned sparse matrix to CSR. Both cells-by-genes and
genes-by-cells matrices are aligned using `cell_metadata.csv` and feature-table lengths;
original counts, barcode order, feature order and zero-count features are retained.
Canonical per-cell metadata still comes from `barcode_info.tsv`.

Filtered lightweight conversion declares the biological sample's primary
`barcode_info.tsv` as a DAG input and passes it to the converter with
`--barcode-info`. This applies the strict canonical barcode check before
doublet detection. Only primary metadata is required at this stage; adding downstream
doublet or Auto-QC sidecars would introduce a dependency cycle. The same wiring applies
to both Parse STARsolo variants, whose filtered readers require the same primary mapping.
Synthetic DAG checks cover the two Parse STARsolo variants. A WT v4 Split-pipe server run can check that the filtered
matrix barcodes agree with the biological sample's primary barcode metadata before doublet detection.

CellBender support for Parse paths is currently not implemented.
The raw lightweight helper is used by CellBender and is not a supported Parse route;
filtered-cell metadata must not be applied to raw droplets.

## 5. Parse Biosciences + STARsolo

STARsolo initially produces R/T-resolved technical observations for the current Parse
implementation.

The biological-cell path collapses the paired technical representation before ordinary
downstream processing:

```text
Parse STARsolo technical counts
             |
             v
        collapse R/T
             |
             v
    biological-cell counts
             |
             v
   ordinary QC / doublets /
 assignments / annotation
             |
             v
 canonical filtered AnnData
             |
             v
      preprocessing
```

The current uncollapsed technical-QC path is exposed through the method name:

```text
parsebio_starsolo_rt
```

Its filtered AnnData uses the normal method-specific filtered path and is a terminal QC
endpoint:

```text
Parse STARsolo technical counts
             |
             v
     retain R/T observations
             |
             v
      technical QC path
             |
             v
       filtered AnnData
             |
             X
      no ordinary preprocessing
```

The technical R/T object may contain one or more available R/T observations per
biological cell; exactly two technical rows per cell are not required.

The method name `parsebio_starsolo_rt` is a current implementation convention, not a
general requirement for future combinatorial-barcoding technologies.

## 6. CellBender

Current implemented support surface:

- 10x Genomics + Cell Ranger
- 10x Genomics + STARsolo

Current Parse support is `NotImplemented`.

The CellBender-enabled 10x path follows three separate semantics:

1. CellBender defines the selected barcode/cell universe.
2. Original quantifier counts are projected from the raw quantifier matrix onto that
   universe and remain the canonical filtered count representation in `X`.
3. CellBender-denoised counts are aligned to the same ordered observation/feature axes
   and stored separately as the `cellbender` count layer.

Count-derived sidecars such as transcriptomic doublet detection, automatic QC, and
QC-support annotation consume the projected original-count matrix, not denoised counts.
They therefore use the CellBender-selected cell universe without changing their count
semantics.

The current projected-original-count locations are:

```text
10x STARsolo:
Solo.out/<feature>/cellbender_filtered/

Cell Ranger:
outs/cellbender_filtered_feature_bc_matrix/
```

The native quantifier outputs remain unchanged:

```text
STARsolo:   Solo.out/<feature>/filtered/
Cell Ranger: outs/filtered_feature_bc_matrix/
```

Preprocessing independently chooses its count representation through
`preprocessing.expression.counts_source`. With `counts_source: X`, original quantifier
counts drive preprocessing. With `counts_source: cellbender`, the denoised CellBender
layer drives gene filtering, representation construction, and normalized analysis
expression while original counts remain preserved as count provenance.

Synthetic tests check that the Cell Ranger + CellBender filtered object keeps original
counts in `X` and the denoised counts in a separate `cellbender` layer
(`test_anndata_r.py`), and that expression presence reads CellBender's own input matrix on
both 10x routes (`test_cellbender_presence.py`). They do not exercise preprocessing with
`counts_source: cellbender` or the count inputs of downstream sidecars.
Real-data validation of either CellBender path is not recorded here.

## 7. Demultiplexing sidecars

Current demultiplexing summaries are observation-level characterization results. They may
legitimately cover only a subset of canonical filtered cells, for example when a method
does not return an informative assignment for every called cell.

Canonical assembly therefore requires demultiplexing sidecar rows to be a subset of the
canonical observation universe, but does not require complete coverage. Rows that are
present must carry non-missing assignment state, and categorical `doublet_type` values
use the current convention:

```text
singlet
doublet
unassigned
```

When several demultiplexing methods are configured simultaneously, their output columns
are namespaced by method during canonical assembly so method identity is explicit and
independent of merge order.

## 8. Velocity-like count components

Velocity is supported on the STARsolo 10x and Parse paths.

Split-Pipe defaults to velocity disabled and rejects explicit velocity requests.
STARsolo defaults to enabled. Resolve these choices per quantifier
for mixed-method runs; see [velocity settings](velocity.md) for boolean/mapping
configuration and old explicit settings.

When enabled, aligned count components are carried into canonical AnnData layers.
Current conventional layer names are:

```text
spliced
unspliced
ambiguous
```

The exact set depends on the quantifier.

When CellBender and velocity-like counts are combined, the velocity components are
projected onto the selected canonical observation universe. This does not imply that
CellBender denoised those components.

For Parse STARsolo, biological-cell velocity components follow the same R/T-collapse
semantics as the ordinary biological-cell expression representation. The uncollapsed
technical-QC path may retain R/T-resolved components.

## 9. Adding or updating a quantifier

When supporting a new technology or a new software version, adapt the upstream
technology-specific layer rather than changing the semantic AnnData contract merely to
match a vendor output layout.

The implementation should explicitly determine:

- which output defines the observation universe
- which output defines the feature universe
- where original counts come from
- how local observation identifiers map to canonical identifiers
- how sample and library identity are resolved
- which optional outputs are complete-domain versus subset-domain results
- how optional count representations align to the canonical axes

A vendor or tool output-format change should normally require changes in this document
and the corresponding reader/rules, not a change to `anndata-contract.md`.
