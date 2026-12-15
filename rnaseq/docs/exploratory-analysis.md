# Exploratory analysis (bulk RNA-seq)

Figures and tables of how the samples relate, on the project's MuData file ([contract](anndata-contract.md)). It runs on
request after production, and production never includes it:

```bash
snakemake -s src/gcf-workflows/rnaseq/analysis/explore.smk --configfile config.yaml --cores 4 --use-apptainer explore_all
```

It reads the object [differential expression](differential-expression.md) reads, the quantification rule's output in
the project folder (here named by `explore_object`), and
writes `<explore_dir>/<name>/<transform>/` (default `data/tmp/rnaseq/analysis/explore`). Defaults are in
[explore.defaults.yaml](../analysis/explore.defaults.yaml).

## What is explored

- **`all`**: every sample, the blind first look before a model is written: its transform's design is `~ 1`, and
  `Sample_Group` only colours the figures (a blank value as `(blank)`). No model may be named `all`.
- **Each entry of `models:`**, shared with DE: its samples (`subset`, `exclude`), `condition`, `covariates`,
  `continuous`, `batch` and `pairs`, fitted with their design and with the stops DE gives them, except DE's pairs check
  (an incomplete pair is worth seeing here); a design that cannot be estimated stops.
  A condition with one level among the used samples is left out of the design. DE's and
  [differential usage](differential-usage.md)'s own keys are not read here (a `feature: transcript` model is explored
  at gene level), and neither reads `transform` or `top`; any other key stops in each.
- **A model with `formula`** is explored with its samples and condition only: no role columns, no batch removal, and
  the design of `vst` and `rlog` is `~ condition`.

## Transforms

`transform` chooses one rule, in its own image; there is no filter or normalization key. The lengths enter each, as stored.

| `transform` | Steps | How lengths enter | Image |
| --- | --- | --- | --- |
| `logcpm` (default) | `filterByExpr` on the design of the roles, TMM, `cpm(log = TRUE)` | offset of `DGEListFromTximport`, kept by the filter | `r-analysis` |
| `vst` | `varianceStabilizingTransformation(blind = FALSE)` on the design of the roles, every gene kept | normalization factors of `DESeqDataSetFromTximport` | `deseq2` |
| `rlog` | `rlog(blind = FALSE)` on the design of the roles, every gene kept | normalization factors of `DESeqDataSetFromTximport` | `deseq2` |

`rlog` fits a model per gene and sample and is slow with many samples; DESeq2's advice is `vst` above about 30
samples.

The transform writes `transformed.tsv` (`gene_id`, `gene_name`, one column per used sample), `samples.tsv` (`Sample_ID`
and the role columns as written) and `record.json`.

## Figures

A common step, `common/scripts/explore_figures.R` (`r-analysis`), reads the two tables and takes the roles as
arguments, so another workflow's transform can use it. Its features are the `top` most variable genes (default 500).

| File | Content |
| --- | --- |
| `pca.pdf` | PC1 × PC2 and PC3 × PC4, colour by condition, symbol by the first `batch` column (else `pairs`); a scree page |
| `scores.tsv`, `loadings.tsv` | the samples' scores and the genes' loadings (with names) on the first ten components |
| `mds.pdf` | `limma::plotMDS`: the leading log2 fold change between each pair of samples |
| `distances.pdf` | Euclidean sample distances, clustered, with one colour bar per role column |
| `associations.tsv` | per component and role column: the share of the component's variance it explains (R²) and its p-value; NA for a column with one value or a level per sample |

**With `batch`, every figure and table comes twice** (column `view`; one page each): as measured, and after
`limma::removeBatchEffect` removes the `batch` columns while condition, `covariates` and `continuous` are protected. The
top genes are chosen again in each view. `pairs` is not removed.
