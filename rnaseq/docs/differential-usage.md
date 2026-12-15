# Differential transcript usage (bulk RNA-seq)

Whether the shares of a gene's transcripts differ between levels of the condition, on the project's MuData file
([contract](anndata-contract.md)), one result per [model](../../docs/models.md). A gene whose total changes while its
transcripts keep their shares has no change in usage. Like [differential expression](differential-expression.md), it
runs on request after production, and production never includes it:

```bash
snakemake -s src/gcf-workflows/rnaseq/analysis/dtu.smk --configfile config.yaml --cores 4 --use-apptainer dtu_all
```

It reads the transcript modality of `data/tmp/rnaseq/quant/<quant.method>/<quant.method>.h5mu`, the object rule
`salmon_mudata` writes in the project folder, or the file `dtu_object` names: estimated counts, effective lengths and the
sample sheet. `limma-diffsplice` and `edger-diffsplice` also read Salmon's folders. An analysis reads rule outputs in the
project folder, not a delivery. Each model writes `<dtu_dir>/<model>/<dtu_method>/` (default
`data/tmp/rnaseq/analysis/dtu`). Defaults are in [dtu.defaults.yaml](../analysis/dtu.defaults.yaml).

```yaml
treated_vs_control:          # in models.yaml (models_file:), shared with DE and the exploration
  ref_level: control
  batch: [Run]
  dtu_method: saturn         # DE keeps the model's `method`
```

`models:` is shared with DE and the [exploratory analysis](exploratory-analysis.md), so every model is analysed by each
entry's all-target. DTU's method key is `dtu_method`; it does not read DE's `method`, `feature` and `lfc`, or the
exploration's `transform` and `top`, and they do not read `dtu_method`. The design keys (`condition`, `ref_level`,
`contrasts`, `covariates`, `continuous`, `batch`, `pairs`, `block`, `formula`, `subset`, `exclude`), `alpha` and
`adjust` are DE's, with the same [design and stops](differential-expression.md#design-keys): the two entries build
samples, design and contrasts with one shared implementation (`scripts/model_frame.R`).

## Methods

`dtu_method` chooses one rule, which runs in its own image. The filter is fixed: `filterByExpr` on transcripts, then genes
with at least two transcripts left.

| `dtu_method` | Steps | Counts | Gene-level test | Image |
| --- | --- | --- | --- | --- |
| `limma-diffsplice` (see the warning below) | `filterByExpr`, TMM, `voomLmFit` (with `block`, the correlation within units), `contrasts.fit`, `diffSplice`, `topSplice` | divided by the overdispersion | F | `r-analysis` |
| `edger-diffsplice` (default) | `filterByExpr`, TMM, `glmQLFit` (no `robust`), `diffSplice` per contrast, `topSplice` | divided by the overdispersion | quasi-likelihood F | `r-analysis` |
| `saturn` | `filterByExpr`, `fitDTU` (quasi-binomial models of each transcript's share), `testDTU` | as stored | none | `saturn` |
| `limma-logodds` | `filterByExpr`, log odds of each transcript against the rest of its gene, `lmFit`, `contrasts.fit`, `eBayes` (trended) | as stored | Simes | `r-analysis` |

- **The diffSplice methods** follow edgeR's User's Guide for differential transcript usage (sections 2.20 and 4.6.9):
  each transcript's counts are divided by its overdispersion, which `edgeR::catchSalmon` estimates from Salmon's Gibbs
  draws of the model's own samples, as for [transcript-level DE](differential-expression.md#transcript-level), with the
  same folder key (`dtu_quant`, default the object's folder) and the same stops (a folder without draws, counts that
  differ from the object's). `diffSplice` tests each transcript's log fold change against its gene's (`test = 't'`) and
  each gene's transcripts together (`test = 'F'`, which the guide says controls errors best); it leaves out genes with
  one transcript after the filter. `limma-diffsplice` fits limma's model on the same counts in place of edgeR's.
  `block` is fitted by `limma-diffsplice` only; the other methods stop on it.
- **`saturn`** (satuRn 1.22.0) reads the object only; it does not use the draws. Its contrasts are positional (one row
  per design column, in the frame's design order). Its p-value is satuRn's empirical one, or its regular one in a
  contrast with fewer than 500 tested transcripts, where satuRn computes no empirical one; the record says which. It has
  no gene-level test.
- **`limma-logodds`** is small RNA's usage model ([isomir and usage models](../../smallrna/docs/differential-expression.md#isomir-and-usage-models))
  on a gene's transcripts: per transcript and sample the log odds `log2((y + 0.5) / (N - y + 0.5))`, `N` the gene's total
  over all its transcripts in the object (not only the tested ones), fitted by `lmFit` without weights, with `eBayes`'s
  prior trended on the mean binomial information. A gene's p-value is Simes' over its tested transcripts (no statistic).
  It reads the object only. Unlike small RNA, a sample where the gene has fewer than 10 reads (`filterByExpr`'s default
  count) gives no observation rather than log odds 0, so a gene switched off in one condition, or off but for a few
  stray reads, is not read as a change in usage. A gene below 10 reads in every sample of a condition is not tested in
  the contrasts that need that condition; its rows have empty p-values.
> **Warning: prefer `edger-diffsplice` or `saturn`.** On simulated reads `limma-diffsplice` called more false transcripts
> and genes than its adjusted p-values allow, also between replicates of one condition ([below](#on-simulated-reads)).
> A model with `limma-diffsplice` still runs; its log and record carry this warning.

- `saturn` filters with edgeR 5.0.0 (its image), the diffSplice methods with edgeR 4.10.7 (`r-analysis`).

## Outputs

| File | Content |
| --- | --- |
| `transcripts.tsv` | per contrast and tested transcript: `contrast`, `transcript_id`, `gene_id`, `usage_change`, `statistic`, `pvalue`, `padj` (within the contrast, by `adjust`), `significant` (`padj` < `alpha`); `saturn` adds `se` and `df` |
| `genes.tsv` | every method but `saturn`, per contrast and tested gene: `contrast`, `gene_id`, `statistic` (empty for `limma-logodds`), `pvalue`, `padj` (over the contrast's genes), `significant` |
| `usage.pdf` | per contrast, the change in usage against the p-value, then the shares of each transcript per sample for the six top genes (by the gene-level p-value; for `saturn`, by their transcripts' smallest), samples ordered by level |
| `record.json` | as DE's: arguments, input (and the draws' folders and overdispersion summary), samples, design, contrasts, transcripts left out by the filter and as single transcripts of their gene, tested and significant transcripts and genes, the method's steps, versions |
| `dtu.log` | the engine's messages |

`usage_change` is the method's own measure, and the record names it: for the diffSplice methods the transcript's log2
fold change minus its gene's, for `limma-logodds` the log2 odds ratio of the transcript against the rest of its gene,
for `saturn` the log odds ratio of the transcript's share in natural log (`se` is on the same scale). The shares in the figures are
each transcript's counts over its effective length, as a share of its gene's (TPM's within a gene), over all the gene's
transcripts in the object; the share of those not tested is drawn in grey.

## On simulated reads

Simulated reads (two sets, 6 against 6 libraries each; planted isoform switches and single-transcript changes in 244
genes, and genes changed as a whole with their shares kept), quantified by production, at an adjusted p-value of 0.05:

| `dtu_method` | Transcripts: false discovery proportion | Genes: false discovery proportion | Calls between replicates of one condition |
| --- | --- | --- | --- |
| `edger-diffsplice` | 0.055 | 0.068 | none |
| `limma-diffsplice` | 0.081 | 0.120 | 1 transcript, 2 genes |
| `saturn` | 0.032 | (no gene test) | none |
| `limma-logodds` | 0.045 | 0.047 | none |

`limma-diffsplice` gave more small p-values than expected for genes without a change, also between replicates, so its
calls are less reliable than `edger-diffsplice`'s. Without the division by the overdispersion both diffSplice methods
called more false transcripts (0.19 and 0.13). No gene changed as a whole was called by the diffSplice methods;
`limma-logodds` called one of 137, where Salmon gave one transcript almost no reads in one condition and many in the
other. The diffSplice methods found every planted transcript that passed their filter, `saturn` 94 of 135 and
`limma-logodds` 85 of 135; the filter left out most planted transcripts of
low expression (the diffSplice methods' more, as it reads the divided counts).

Transcript level is not valid for 3' tag libraries (such as Lexogen QuantSeq FWD), whose reads cannot tell most of a
gene's transcripts apart. The object does not record the kit, so the job does not check it.
