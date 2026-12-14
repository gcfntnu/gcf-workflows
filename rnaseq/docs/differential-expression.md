# Differential expression (bulk RNA-seq)

Differential expression of genes or transcripts on the project's MuData file ([contract](anndata-contract.md)), one
result per [model](../../docs/models.md). It runs on request after production, and production never includes it:

```bash
snakemake -s src/gcf-workflows/rnaseq/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all
```

It reads `data/tmp/rnaseq/quant/<quant.method>/<quant.method>.h5mu`, the object rule `salmon_mudata` writes in the
project folder, or the file `de_object` names: the model's modality's estimated counts and effective lengths, as
stored, and the sample sheet. An analysis reads rule outputs in the project folder, not a delivery. A [transcript model](#transcript-level) of
`limma-voom` or `edger-qlf` also reads Salmon's folders. Each model writes `<de_dir>/<model>/<method>/`
(default `data/tmp/rnaseq/analysis/de`): `results.tsv` for every contrast, `volcano.pdf` with one page per contrast,
`record.json` and `de.log`. Defaults are in [de.defaults.yaml](../analysis/de.defaults.yaml).

```yaml
treated_vs_control:          # in models.yaml (models_file:) or models: of the configuration
  ref_level: control
  batch: [Run]
  pairs: Patient
  method: deseq2             # the same model under another method is a second model
```

The models are shared with the [exploratory analysis](exploratory-analysis.md) and
[differential transcript usage](differential-usage.md): DE does not read their keys (`transform`, `top`, `dtu_method`).

## Methods

`method` chooses one rule, which runs in its own image. The filter and the normalization are fixed per method, so
`normalization` and `filter` are not keys here. At gene level the lengths enter every fit, as stored, also for a subset
of samples; at [transcript level](#transcript-level), `deseq2` only.

| `method` | Steps | How lengths enter | Image |
| --- | --- | --- | --- |
| `limma-voom` (default) | `filterByExpr`, TMM, `voomLmFit`, `contrasts.fit`, `eBayes` (`treat` when `lfc` > 0) | offset of `DGEListFromTximport`, kept by the filter | `r-analysis` |
| `edger-qlf` | `filterByExpr`, TMM, `glmQLFit`, `glmQLFTest` (`glmTreat` when `lfc` > 0) | offset of `DGEListFromTximport`, kept by the filter | `r-analysis` |
| `deseq2` | `DESeq` (Wald, no shrinkage), `results` with independent filtering at `alpha` | normalization factors of `DESeqDataSetFromTximport` (rounded counts) | `deseq2` |

## Transcript level

`feature: transcript` tests each transcript instead of each gene (`feature: gene` is the default). A comparison wanted at
both levels is two models. The design keys, contrasts and methods are the same; `results.tsv` has `transcript_id` and
the transcript's `gene_id` in place of `gene_id`.

```yaml
tx_treated_vs_control:
  ref_level: control
  feature: transcript
  method: edger-qlf
```

Salmon divides a read that fits several transcripts of a gene between them, so a transcript's estimated count is less
certain than a gene's. The methods take this into account differently:

| `method` | The quantification uncertainty |
| --- | --- |
| `limma-voom`, `edger-qlf` | Each transcript's counts are divided by its overdispersion, estimated by `edgeR::catchSalmon` from Salmon's Gibbs draws of the model's own samples (a subset of samples gives another overdispersion), as edgeR's User's Guide writes differential transcript expression (sections 2.19 and 4.6). The divided counts enter a `DGEList` without a length offset; the rest is as for genes. `glmQLFit` runs without `robust`, as at gene level, though the guide's case study (4.6.8) uses `robust = TRUE`: `feature` changes what is tested, not the method's options |
| `deseq2` | Not used: `DESeqDataSetFromTximport` on the transcripts' counts and effective lengths, as for genes (see the warning below) |

> **Warning: use `limma-voom` or `edger-qlf` for transcript models.** `deseq2` does not use the quantification
> uncertainty and has no expression filter. On simulated reads (6 against 6 libraries, planted transcript-level
> changes) it called many low-count transcripts falsely: a false discovery proportion of 0.24, and 63 transcripts
> between replicates of one condition. `limma-voom` and `edger-qlf` on divided counts had 0.06–0.08 and none. A
> transcript model with `deseq2` still runs; its log and record carry this warning.

The draws are read from `<de_quant>/<Sample_ID>/aux_info/bootstrap/bootstraps.gz`, beside `quant.sf` and
`aux_info/meta_info.json`; `de_quant` defaults to the object's folder, `data/tmp/rnaseq/quant/<quant.method>`, where the
map rule (`salmon2_map` or `salmon_map`, 100 draws per sample) writes the sample folders. The job stops when a used sample's folder has no draws, and when
the folders' counts differ from the object's transcript counts by name (another quantification than the object's).
The record names the folders and summarises the overdispersion (minimum, median, 90th percentile, maximum).

Transcript level is not valid for 3' tag libraries (such as Lexogen QuantSeq FWD), whose reads cover a transcript's 3'
end only and cannot tell most of a gene's transcripts apart. The object does not record the kit, so the job does not
check it.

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
