# Exploratory analysis (bulk RNA-seq)

Figures and tables of how the samples relate, on the project's MuData file ([contract](anndata-contract.md)): one
exploration per [model](../../docs/models.md) and one named `all`. It runs on request after production, and
production never includes it:

```bash
snakemake -s src/gcf-workflows/rnaseq/analysis/explore.smk --configfile config.yaml --cores 4 --use-apptainer explore_all
```

It reads `data/tmp/rnaseq/bfq/exprs/<quant.method>.h5mu`, or the file `explore_object` names, as
[differential expression](differential-expression.md) does. Each exploration writes
`<explore_dir>/<name>/<transform>/` (default `data/tmp/rnaseq/analysis/explore`). Defaults are in
[explore.defaults.yaml](../analysis/explore.defaults.yaml).

## What is explored

- **`all`**: every sample, coloured by `Sample_Group`, for a first look before a model is written. A model may not be
  named `all`.
- **Each entry of `models:`**, which DE shares: the model's samples (`subset`, `exclude`), its `condition`, and its
  `covariates`, `continuous`, `batch` and `pairs` columns, with the meaning and the stops DE gives them. A design that
  cannot be estimated stops. A condition with one level among the used samples is left out of the design.
- DE's own keys (`ref_level`, `contrasts`, `method`, `block`, `alpha`, `adjust`, `lfc`) are not read here, and DE does
  not read `transform` or `top`. Any other key stops in both.
- **A model with `formula`** is explored with its samples and its condition only: no role columns and no batch
  removal; `vst`'s design is `~ condition`.

## Transforms

`transform` (one per exploration, as `method` in DE) chooses one rule, which runs in its own image. Neither has a filter
or normalization key. The lengths enter both, as stored.

| `transform` | Steps | How lengths enter | Image |
| --- | --- | --- | --- |
| `logcpm` (default) | `filterByExpr` on the design of the roles, TMM, `cpm(log = TRUE)` | offset of `DGEListFromTximport`, kept by the filter | `r-analysis` |
| `vst` | `vst(blind = FALSE)` on the design of the roles, every gene kept | normalization factors of `DESeqDataSetFromTximport` | `deseq2` |

It writes `transformed.tsv` (`gene_id`, `gene_name`, one column per used sample), `samples.tsv` (`Sample_ID` and the
role columns as written), `record.json` and `transform.log`.

## Figures

A common step (`common/scripts/explore_figures.R`, `r-analysis` image) reads the two tables only and gets the roles as
arguments, so another workflow's transform can use it. Its features are the `top` most variable genes (default 500).

| File | Content |
| --- | --- |
| `pca.pdf` | PC1 × PC2 and PC3 × PC4, colour by condition, symbol by the first `batch` column (else `pairs`); explained variance on the axes; a scree page |
| `scores.tsv`, `loadings.tsv` | the samples' scores and the genes' loadings (with names) on the first ten components |
| `mds.pdf` | `limma::plotMDS`: the leading log2 fold change between each pair of samples |
| `distances.pdf` | Euclidean sample distances, clustered, with one colour bar per role column |
| `associations.tsv` | per component and role column: the share of the component's variance it explains (R²) and the F-test's p-value |

**With `batch`, every figure and table comes twice** (column `view` in the tables, one page each in the PDFs): as
measured, and after `limma::removeBatchEffect` removes the `batch` columns while condition, `covariates` and
`continuous` are protected. The top genes are chosen again in each view. `pairs` is not removed.
