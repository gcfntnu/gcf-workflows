# Differential expression of miRNAs

A Level 3 analysis ([statistical models](../../docs/models.md)): one result per model, run as its own Snakemake call
after production. Production never includes it.

- Entry: [`analysis/de.smk`](../analysis/de.smk); defaults: [`analysis/de.defaults.yaml`](../analysis/de.defaults.yaml);
  engine: [`analysis/scripts/de.R`](../analysis/scripts/de.R), run in the `sartools` image (`docker.config`).
- Tests: [`.tests/test_de.py`](../.tests/test_de.py).

## Running it

Write the models into the project configuration (`models:`) or a file that `models_file:` names, then, from the
project directory after a complete production run:

```bash
snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --cores 4 -n de_all   # check it plans only smallrna_de jobs
snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --cores 4 --use-apptainer de_all
```

```yaml
# models.yaml
treated_vs_control:
  ref_level: control
paired:
  ref_level: control
  block: subject
  lfc: 0.5
liver_only:
  ref_level: control
  subset: tissue == 'liver'
  covariates: [batch]
```

A model states only what differs from the defaults, and a `null` removes a default:

| Key | Default | Values |
| --- | --- | --- |
| `condition` | `Sample_Group` | a sample-sheet column |
| `ref_level` | none: required | a value of `condition` |
| `method` | `limma-voom` | `limma-voom` only |
| `normalization` | `tmmwsp` | `tmm`, `tmmwsp`, `rle`, `upperquartile`; `libsize` or `none` (library sizes alone) |
| `filter` | `filterByExpr` | `filterByExpr`, `counts` (with `min_count`, `min_samples`), `none` |
| `alpha` | `0.05` | between 0 and 1 |
| `adjust` | `BH` | `BH`, `BY`, `holm`, `hochberg`, `hommel`, `bonferroni`, `none` |
| `lfc` | `0` | 0 or more; above 0, TREAT tests for a larger change |

`contrasts`, `covariates`, `block`, `formula`, `subset` and `exclude` have no default, and mean what
[docs/models.md](../../docs/models.md#keys) says. `feature` is not supported: the analysis tests miRNAs only.

## What it tests

- **Counts:** the route's delivered miRNA tables (`quant/<route>/export/mir_counts.tsv` and `mir_features.tsv`).
  Only routes that export these tables from a validated object have them: today `unitas`.
  `quant.method` must select exactly one such route; none, or several, stops the analysis call with a message.
- **Features:** those that can be counted in the matrix (`counted_in` `all`).
  An arm feature (`all_forms`) has zeros there that are not measurements, so it is left out.
- **Library size:** a sample's total in the counted miRNA matrix (`X` of the `mirna` modality, the column sums of
  `mir_counts.tsv`), taken before filtering.
  This is the miRNAs' own total, not the reads of the run, so the normalization factors correct for composition among
  miRNAs only.
- **Samples:** the sample sheet (`sample_info.tsv`) after `exclude` and `subset`.
  `subset` is an R expression on the sheet's columns.
  A column whose values are all numbers is read as numbers, so a covariate such as `age` is a slope; `Sample_ID`, the
  condition and the block stay text.
- **Design:** `~ 0 + condition + covariates`, or `~ 0 + condition` plus the other terms of `formula`, so each level of
  the condition has its own column and contrasts are differences between levels.
  A formula term that combines the condition with another variable (`Sample_Group:batch`) stops the job.
- **`block`:**
  - every block holds several levels of the condition (pairs): `block` is a fixed term;
  - every block holds one level (repeated samples of a subject): the correlation within blocks is estimated
    (`voomLmFit(block=)`), and recorded;
  - otherwise the job stops: a design that mixes the two is not decided yet.
- **Contrasts:** without `contrasts`, every level against `ref_level`.
  A contrast names levels as R names (`treated - control`, `(low + high)/2 - control`), and its weights must sum
  to 0: it is a difference between levels.
  A level that is not an R name, such as `CTRL/G1` or `2-weeks`, can only be compared through the default contrasts.
- **Fit:** limma-voom with `voomLmFit` (edgeR's, or limma's where it has one), then `eBayes`, or `treat` when `lfc` is
  above 0.
  `significant` is the adjusted p-value below `alpha`.

## Outputs

Per model, in `<interim>/smallrna/analysis/de/<route>/<model>/`:

- `results.tsv`: every tested miRNA of every contrast, sorted by p-value within a contrast: `contrast`, `mirna_id`,
  `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `significant`.
- `volcano.pdf`: a page per contrast.
- `record.json`: the arguments, the samples used and left out, the design formula and columns, the block handling and
  correlation, the feature counts (in the table, countable, tested, significant), the library sizes, the
  normalization factors, the engine's path and MD5, and the R, edgeR and limma versions.
- `de.log`: the engine's messages.

A changed model or default reruns that model's job only; a changed engine (`de.R`) reruns every model's.

## Running the engine alone

The engine takes the same arguments without Snakemake, every one as `--<key>=<value>`, and has no defaults:

```bash
Rscript de.R --name=paired --counts=mir_counts.tsv --features=mir_features.tsv --samples=sample_info.tsv \
  --results=out/results.tsv --volcano=out/volcano.pdf --record=out/record.json \
  --condition=Sample_Group --ref_level=control --block=subject --method=limma-voom --normalization=tmmwsp \
  --filter=filterByExpr --alpha=0.05 --adjust=BH --lfc=0
```

It stops with a message on:

- a flag that is not exactly one of its own, that is given twice, or that has an empty value;
- a value it does not support, or a number that is not finite;
- a column the sheet does not have, or a design variable without a value for a used sample;
- a reference level or contrast level without samples after `subset` and `exclude`;
- samples that differ between the counts and the sheet, or a sample or feature that is in the counts twice;
- a design that cannot be estimated or leaves no residual degrees of freedom;
- fewer than two features after filtering.

## Tests

`test_de.py` dry-runs the entry on the smallrna fixture and runs the engine on simulated counts with known differences.
The engine tests need `DE_RSCRIPT`, an `Rscript` with edgeR, limma and jsonlite (such as the `sartools` image's), and
are skipped without it.
