# Multiome gene expression

Select `10X Genomics Chromium Single Cell Multiome Gene Expression` as the libprep kit
for paired-end GEX FASTQs from Chromium Single Cell Multiome ATAC + Gene Expression.
The matching entry in `libprep.config` has the ` PE` suffix; workflow configuration uses
the name without that suffix, as with the other 10x kits.

The preset selects the `singlecell` workflow and `cellranger` quantifier with
`--chemistry ARC-v1`. This is the chemistry required by
[10x for GEX-only analysis of Multiome data](https://www.10xgenomics.com/support/software/cell-ranger/latest/getting-started/cr-command-line-arguments).
It uses ordinary `cellranger count`, with no ATAC input or Cell Ranger ARC orchestration.
The workflow's `quant.assay: wt` default denotes the transcriptome path here.

## Input and chemistry

The [10x sequencing recommendation](https://www.10xgenomics.com/support/epi-multiome/documentation/steps/sequencing/sequencing-requirements-for-single-cell-multiome-atac-plus-gene-expression)
is R1/i7/i5/R2 = 28/10/10/90 cycles. R1 contains the 16-base cell barcode and 12-base UMI;
R2 contains the transcript sequence. Both index reads identify the library, using the
[Multiome GEX TT dual-index set](https://www.10xgenomics.com/support/epi-multiome/documentation/steps/library-prep/sample-index-sets-for-single-cell-multiome-atac-plus-gex-libraries).
`read_geometry` contains only the biological reads, for example `[28, 90]`.
The shared kit selector validates PE/SE layout; it does not enforce these assay-specific cycle recommendations.

Multiome GEX is not interchangeable with the ordinary 3′ v3 GEX preset:
the cell-barcode inclusion list differs, even though the R1 barcode/UMI lengths agree.
Cell Ranger supplies the appropriate barcode list for `ARC-v1` internally.
This preset therefore does not configure the v3 whitelist, STARsolo, Alevin or UMI-tools.
Only Cell Ranger is supported for this preset; do not override it with an alternative quantifier.

Cell Ranger consumes the raw paired FASTQs through the usual count rule.
The usual 10x reference selection, image in `docker.config`, aggregation defaults,
metadata/AnnData outputs, QC, doublet detection, preprocessing and delivery paths apply.

## Local verification

Environments and commands are in the [development guide](../../docs/development.md#run-the-checks);
the Multiome checks are in `singlecell/.tests/test_bfq_delivery.py`.

The pinned `gcf-tools` dependency exercises the shared libprep selector against this
checkout's configuration. Tests cover paired-end selection and rejection of a single-end
request, retain the ordinary v3 `SC3Pv3` choice, and construct reporting DAGs for two
synthetic libraries with preprocessing both enabled and disabled.
The count jobs must use `ARC-v1` and depend on both raw FASTQs; the reporting DAG must
include the aggregation, metadata and AnnData delivery dependencies.
These dry runs execute no quantifiers, containers or reference downloads.
The metadata regression tests execute only local helpers with synthetic data.

## Validation scope

Local checks establish configuration selection and DAG compatibility.
They do not validate real Multiome outputs. Enabling the preset in production requires
integration validation with the Cell Ranger image being enabled, inspecting count and
aggregation results, canonical metadata and AnnData, reports, and nuclei-related QC and
doublet assumptions.

The preset adds no BFQ BCL conversion route.
ATAC, joint Multiome analysis and alternative quantifiers are not supported.
