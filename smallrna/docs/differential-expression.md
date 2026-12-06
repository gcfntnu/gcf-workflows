# Differential expression of miRNAs

An independent analysis ([statistical models](../../docs/models.md)): one result per model, run as its own Snakemake call
after production. Production never includes it, and it includes nothing of production (#656).

- Entry: [`analysis/de.smk`](../analysis/de.smk); defaults: [`analysis/de.defaults.yaml`](../analysis/de.defaults.yaml);
  engine: [`analysis/scripts/de.R`](../analysis/scripts/de.R), run in the `r-analysis` image (`docker: r-analysis:` in `docker.config`; the `sartools` image before #668).
- Tests: [`analysis/.tests/test_de.py`](../analysis/.tests/test_de.py).

## Running it

Write the models into the project configuration (`models:`) or a file that `models_file:` names, then, from the
project directory after a complete production run:

```bash
snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all
```

The analysis reads three existing files and writes into a folder of its own. Each is a key, with a project's file as
its default, in the interim folder as production resolves it (`interim_dir`, then `GCF_INTERIM`, then `data/tmp`):

| Key | Default | |
| --- | --- | --- |
| `de_counts` | `<interim>/smallrna/bfq/exprs/mir_counts.tsv` | the delivered route's miRNA counts |
| `de_features` | `<interim>/smallrna/bfq/exprs/mir_features.tsv` | its miRNA features |
| `de_samples` | `<interim>/sample_info.tsv` | the sample table, with `Sample_ID` and the columns the models name |
| `de_dir` | `<interim>/smallrna/analysis/de` | the results, a folder per model |

- **A missing input stops the call.** The analysis never plans the production job that would make it, and never
  rebuilds a production output.
- **In a workspace of its own**, such as one reading a delivery's `exprs/` tables, name every file and the output
  folder, in the workspace's configuration or with
  `--config de_counts=... de_features=... de_samples=... de_dir=...`.
- **The sample table** is a file of its own, because small RNA delivers its sample metadata only in the MuData object.
  It is transitional: the analysis reads the object with #564.
- **In a project**, the only files it writes outside `de_dir` are Snakemake's own records in the project's
  `.snakemake/`.
- **Before #656** the analysis included the project's `Snakefile` and wrote to
  `<interim>/smallrna/analysis/de/<route>/<model>/`. Those results stay where they are; the analysis neither reads nor
  replaces them.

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

- **Counts:** the delivered miRNA tables (`exprs/mir_counts.tsv` and `mir_features.tsv`), which a project delivers
  from one route's validated object (`de_counts`, `de_features`).
- **Features:** those that can be counted in the matrix (`counted_in` `all`).
  An arm feature (`all_forms`) has zeros there that are not measurements, so it is left out.
- **Library size:** a sample's total in the counted miRNA matrix (`X` of the `mirna` modality, the column sums of
  `mir_counts.tsv`), taken before filtering.
  This is the miRNAs' own total, not the reads of the run, so the normalization factors correct for composition among
  miRNAs only.
- **Samples:** the samples of the counts, with their rows of the sample sheet (`sample_info.tsv`), after `exclude` and
  `subset`.
  A sample of the sheet that the route did not count is left out and recorded (`not_in_input`); a sample of the counts
  that the sheet does not have stops the job.
  `subset` is an R expression on the sheet's columns, with R's own column types (a column of numbers compares as
  numbers); `Sample_ID`, the condition and the block stay text there.
- **Design:** `~ 0 + condition + covariates`, or `~ 0 + condition` plus the other terms of `formula`, so each level of
  the condition has its own column and contrasts are differences between levels.
  - Design variables are the sheet's values as written, so each is a factor of its values, also when they look like
    numbers (batches `1`, `2`, `3`).
  - A slope is written in the formula: `~ Sample_Group + as.numeric(age)`.
    A value it cannot convert, such as `abc`, stops the job, as does an empty value: no sample leaves the design
    unnoticed.
  - The formula must hold the condition as a term of its own. A term that transforms the condition
    (`factor(Sample_Group)`) or combines it with another variable (`Sample_Group:batch`), `offset()`, random-effect
    terms (`(1 | subject)`: use `block`) and `.` stop the job. `0 +` and `- 1` change nothing: the condition always
    has a column per level.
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
  The p-values are adjusted per contrast, across the tested miRNAs.
  Contrasts are computed with `contrasts.fit`.
  Its standard errors are exact for the condition alone, and approximate when a covariate, a slope or `block` is added:
  limma's documentation calls them exact only when the compared coefficients are independent.
  In simulated data the t-statistics differed from an exact fit by up to 6% (median 1%) with a fixed subject term, 2%
  with a batch covariate, and 4% with an uncentred slope; that can change small p-values by up to about a factor of
  two.
  The engine keeps `contrasts.fit` for now; an exact fit per contrast can be revisited later (#564).

## Outputs

Per model, in `<de_dir>/<model>/` (in a project: `<interim>/smallrna/analysis/de/<model>/`):

- `results.tsv`: every tested miRNA of every contrast, sorted by p-value within a contrast: `contrast`, `mirna_id`,
  `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `significant`.
- `volcano.pdf`: a page per contrast.
- `record.json`: the arguments, the input files (as given, as read with links resolved, and their MD5), the samples used and left out (not counted, excluded, removed by `subset`), the design
  formula and columns, the block handling and
  correlation, the feature counts (in the table, countable, tested, significant), the library sizes, the
  normalization factors, the engine's path and MD5, and the R, edgeR and limma versions.
- `de.log`: the engine's messages.

With Snakemake's default rerun triggers, a changed model or default reruns that model's job only, and a changed
engine (`de.R`) or image reruns every model's. The move from the `sartools` image to `r-analysis` (#668) therefore
reruns each earlier model once; both images have the same R, edgeR, limma and BLAS, so the results are the same.
A run limited to file times (`--rerun-triggers mtime`) reruns none of these: add `--forcerun smallrna_de` to refresh
every model.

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
- a column the sheet does not have, or a design variable without a usable value for a used sample;
- a formula the engine cannot represent faithfully (see [What it tests](#what-it-tests));
- a reference level or contrast level without samples in the counts after `subset` and `exclude`;
- a sample of the counts that the sheet does not have, or a sample or feature that is in the counts twice;
- a design that cannot be estimated or leaves no residual degrees of freedom;
- fewer than two features after filtering.

## Tests

`analysis/.tests/test_de.py` dry-runs the entry on the smallrna fixture and runs the engine on simulated counts with known differences.
The engine tests need `DE_RSCRIPT`, an `Rscript` with edgeR, limma and jsonlite (such as the `r-analysis` image's), and
are skipped without it.
