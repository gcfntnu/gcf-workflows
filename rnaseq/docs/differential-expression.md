# Differential expression (bulk RNA-seq)

Gene-level differential expression on the project's MuData file ([contract](anndata-contract.md)), one result per
[model](../../docs/models.md). It runs on request after production, and production never includes it:

```bash
snakemake -s src/gcf-workflows/rnaseq/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all
```

It reads `data/tmp/rnaseq/bfq/exprs/<quant.method>.h5mu`, or the file `de_object` names: the gene modality's estimated
counts and effective lengths, as stored, and the sample sheet. Each model writes `<de_dir>/<model>/<method>/`
(default `data/tmp/rnaseq/analysis/de`): `results.tsv` for every contrast, `volcano.pdf` with one page per contrast,
`record.json` and `de.log`. Defaults are in [de.defaults.yaml](../analysis/de.defaults.yaml).

```yaml
treated_vs_control:          # in models.yaml (models_file:) or models: of the configuration
  ref_level: control
  batch: [Run]
  pairs: Patient
  method: deseq2             # the same model under another method is a second model
```

## Methods

`method` chooses one rule, which runs in its own image. The filter and the normalization are fixed per method, so
`normalization` and `filter` are not keys here. The lengths enter every fit, as stored, also for a subset of samples.

| `method` | Steps | How lengths enter | Image |
| --- | --- | --- | --- |
| `limma-voom` (default) | `filterByExpr`, TMM, `voomLmFit`, `contrasts.fit`, `eBayes` (`treat` when `lfc` > 0) | offset of `DGEListFromTximport`, kept by the filter | `r-analysis` |
| `edger-qlf` | `filterByExpr`, TMM, `glmQLFit`, `glmQLFTest` (`glmTreat` when `lfc` > 0) | offset of `DGEListFromTximport`, kept by the filter | `r-analysis` |
| `deseq2` | `DESeq` (Wald, no shrinkage), `results` with independent filtering at `alpha` | normalization factors of `DESeqDataSetFromTximport` (rounded counts) | `deseq2` |

## Design keys

The design is `~ 0 + condition + covariates + continuous + batch + pairs`. Every column enters as a factor of the sheet's
text, except `continuous`, whose columns enter as numbers. Nothing is inferred from the values.

| Key | Enters as | Stops when |
| --- | --- | --- |
| `covariates` | design terms (nuisance variables) | |
| `continuous` | numeric slopes (RIN, age) | a used sample's value is not a number: the message names it |
| `batch` | design terms, recorded as batch | |
| `pairs` | a design term (a unit sampled under several levels of the condition) | a used unit holds one level only: the message names it |
| `block` | the correlation within units, `voomLmFit(block=)` | the method is not `limma-voom`, or `pairs` is also given |

A column has one role. A design that cannot be estimated stops, naming the confounded term.

### `formula`

`formula` carries a design the keys cannot: an interaction between nuisance variables, a transformed or curved slope, a
nested term. The design is `~ 0 + condition` plus the formula's other terms, in R's formula syntax.

```yaml
batch_by_time:
  ref_level: control
  formula: ~ Sample_Group + Batch * Time + log(as.numeric(RIN))
  block: Unit                # limma-voom only, as without formula
```

- It replaces `covariates`, `continuous`, `batch` and `pairs`: given with one of them, the job stops. `condition`,
  `ref_level`, `block`, `subset` and `exclude` go with it.
- Its variables are the sheet's text, so each is a factor, unless the formula converts it (`as.numeric(RIN)`); in
  `subset` they keep the types R infers, so a column of `00`, `06` and `24` compares as numbers there.
- It stops when the condition is not a term of its own, when a term transforms the condition (`factor(Sample_Group)`)
  or combines it with another variable (`Sample_Group:Batch`), on `offset()`, random-effect terms (`(1 | Unit)`: use
  `block`) and `.`, and when a term cannot use a used sample's value (`as.numeric()` of text, an empty value or `NA`):
  no sample leaves the design unnoticed.
- The three methods fit the same design matrix. The record holds the formula as written, the design's columns and
  their terms.
`subset`, `exclude`, `contrasts`, `alpha`, `adjust` and `lfc` are as in [models](../../docs/models.md); in `subset`,
Sample_ID, the condition and the columns of `covariates`, `batch`, `pairs` and `block` are the sheet's text (`timepoint != '00'`),
other columns, a formula's variables included, numbers where they read as such (`timepoint != 0`).

`results.tsv` starts with `contrast`, `gene_id`, `log2FC`, `mean`, `statistic`, `pvalue`, `padj` and `significant`
(`padj` < `alpha`), followed by the method's own columns (`deseq2`: `lfcSE`). `mean` and `statistic` are the method's
own, and the record names them.
