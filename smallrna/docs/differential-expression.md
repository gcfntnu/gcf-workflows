# Differential expression of miRNAs, isomiRs and isomiR usage

An independent analysis ([statistical models](../../docs/models.md)): one result per model, run as its own Snakemake call
after production. Production never includes it, and it includes nothing of production (#656).
A model's `type` says what it tests: miRNAs (`mirna`, the default), isomiRs (`isomir`), or how a miRNA's reads divide
over its forms (`usage`, #566; [isomir and usage models](#isomir-and-usage-models)).

- Entry: [`analysis/de.smk`](../analysis/de.smk); defaults: [`analysis/de.defaults.yaml`](../analysis/de.defaults.yaml);
  engine: [`analysis/scripts/de.R`](../analysis/scripts/de.R) with its small-RNA adapter
  [`analysis/scripts/de_object.R`](../analysis/scripts/de_object.R), run in the `r-analysis` image (`docker: r-analysis:`
  in `docker.config`). The isomir and usage models' representations are written by
  [`analysis/scripts/representation.py`](../analysis/scripts/representation.py) in the `scanpy` image (`docker: scanpy:`).
- Tests: [`analysis/.tests/test_de.py`](../analysis/.tests/test_de.py) (the entry),
  [`analysis/.tests/test_de_engine.py`](../analysis/.tests/test_de_engine.py) (the engine),
  [`analysis/.tests/test_de_usage.py`](../analysis/.tests/test_de_usage.py) (the isomir and usage types),
  [`analysis/.tests/test_representation.py`](../analysis/.tests/test_representation.py) (the representation step).

## Running it

Write the models into the project configuration (`models:`) or a file that `models_file:` names, then, from the
project directory after a complete production run:

```bash
snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all
```

The analysis reads one existing file, the route's MuData object as its rule writes it (#564), and writes into folders
of its own.
Each is a key, with a project's as its default, in the interim folder as production resolves it (`interim_dir`, then
`GCF_INTERIM`, then `data/tmp`):

| Key | Default | |
| --- | --- | --- |
| `de_object` | `<interim>/smallrna/quant/<route>/<route>.h5mu` | the route's object, the output of its rule (`unitas_mudata`, `biocore_mudata`): its miRNA counts, features and samples |
| `de_dir` | `<interim>/smallrna/analysis/de` | the results of `mirna` and `isomir` models, a folder per model |
| `usage_dir` | `<interim>/smallrna/analysis/usage` | the results of `usage` models, a folder per model |
| `representation_dir` | `<interim>/smallrna/analysis/representations` | the representations the `isomir` and `usage` models read, `isomir.h5mu` and `canonical.h5mu`, each written once for every model that reads it |

The three folders must differ, compared as the folders they resolve to (a link to one of them is that folder); the
same folder twice stops the call.

- **The route** is `quant.method` as production reads it: the project configuration, then the `GCF_SECRET` file,
  `main.config` and `smallrna/smallrna.config` (`unitas`), each name trimmed. The default is one route's object; with
  several, name the object with `de_object`. Kit entries are not read; no small-RNA kit sets it (a test checks).
- **A missing input stops the call.** The analysis never plans the production job that would make it, and never
  rebuilds a production output.
- **Not from a delivery.** The analysis starts from the files the workflow's rules write, not from `bfq/exprs/` or a
  customer delivery. Another object or other folders are named in the configuration or with
  `--config de_object=... de_dir=... usage_dir=... representation_dir=...`.
- **Delivered tables are not read.** The keys `de_counts`, `de_features` and `de_samples` stop the call with a
  message: the object holds the same counts and features as those tables and the sample sheet's columns, so the
  results are the same as from the tables (the evidence is in #564's PR). Samples follow the object's order, not the
  sheet's: where the two differ, the results agree to rounding (the same rows and calls).
  A sample the route did not count is not in the object, so `exclude` naming it stops, a level with only such samples
  is no level, and `subset`'s column types are inferred without its values.
- **In a project**, the only files it writes outside its three folders are Snakemake's own records in the project's
  `.snakemake/`.

```yaml
# models.yaml
treated_vs_control:
  ref_level: control
paired:
  ref_level: control
  pairs: subject
  lfc: 0.5
repeated:
  ref_level: control
  block: subject
liver_only:
  ref_level: control
  subset: tissue == 'liver'
  batch: [run]
  continuous: [age]
isomirs:
  type: isomir
  ref_level: control
isomir_usage:
  type: usage
  composition: isomir
  ref_level: control
canonical_usage:
  type: usage
  composition: canonical
  ref_level: control
```

A model states only what differs from the defaults, and a `null` removes a default:

| Key | Default | Values |
| --- | --- | --- |
| `type` | `mirna` | `mirna`, `isomir`, `usage` |
| `composition` | none | `usage` only, and required there: `isomir` (each isomiR against the rest of its miRNA) or `canonical` (the canonical form against the rest) |
| `condition` | `Sample_Group` | a sample-sheet column |
| `ref_level` | none: required | a value of `condition` |
| `method` | `limma-voom` | `limma-voom` only; a `usage` model checks it but fits #565's log odds, which the record's `method` describes |
| `normalization` | `tmmwsp` | `tmm`, `tmmwsp`, `rle`, `upperquartile`; `libsize` or `none` (library sizes alone); not used by `usage` models, whose denominator is the parent's total |
| `filter` | `filterByExpr` | `filterByExpr`, `counts` (with `min_count`, `min_samples`), `none` |
| `alpha` | `0.05` | between 0 and 1 |
| `adjust` | `BH` | `BH`, `BY`, `holm`, `hochberg`, `hommel`, `bonferroni`, `none` |
| `lfc` | `0` | 0 or more; above 0, TREAT tests for a larger change; `usage` models take 0 only |

`contrasts`, `covariates`, `continuous`, `batch`, `pairs`, `block`, `formula`, `subset` and `exclude` have no default,
and mean what [docs/models.md](../../docs/models.md#keys) says. `feature` is not supported: `type` says what is tested.
`type` and `composition` choose a model's rule and representation, so a value the analysis does not know, a `usage`
model without `composition`, or a `composition` on another type stops the call when it plans the model; the engine
checks them again.

## What it tests

- **Counts:** `X` of the object's `mirna` modality, the route's raw counts under the default rule
  (`uns['mirna_default_layer']`, recorded), for every feature whose `counted_in` is not `none`: the rows of
  `exprs/mir_counts.tsv`.
- **Features:** those that can be counted in the matrix (`counted_in` `all`).
  An arm feature (`all_forms`) has zeros there that are not measurements, so it is left out.
- **Library size:** a sample's total in the counted miRNA matrix (the column sums of those counts, as of
  `mir_counts.tsv`), taken before filtering.
  This is the miRNAs' own total, not the reads of the run, so the normalization factors correct for composition among
  miRNAs only.
- **Samples:** the object's samples (`obs_names` as `Sample_ID`), with their sample sheet columns from `obs`, after
  `exclude` and `subset`. The object holds the samples the route counted, so a sample of the sheet that it did not
  count is not there.
  Every `obs` value is read as the sheet's text: anndata stores a column with repeated values as categories, which R
  would read as a factor (whose `as.numeric()` gives level codes). Column names come back as written (the object
  escapes `/` as `%2F`).
  `subset` is an R expression on the sheet's columns, with R's own column types inferred over the object's samples (a
  column of numbers compares as numbers); `Sample_ID`, the condition and the `covariates`, `batch`, `pairs` and `block` columns stay text there.
- **Design:** `~ 0 + condition + covariates + continuous + batch + pairs`, or `~ 0 + condition` plus the other terms of
  `formula`, so each level of the condition has its own column and contrasts are differences between levels.
  `formula` takes neither `continuous`, `batch` nor `pairs`, a column has one role, and an empty value of a design
  variable stops the job.
  - Design variables are the sheet's values as written, so each is a factor of its values, also when they look like
    numbers (batches `1`, `2`, `3`).
  - A slope is a `continuous` column, or written in the formula: `~ Sample_Group + as.numeric(age)`.
    A value that is not a number, such as `abc`, stops the job, naming the samples: no sample leaves the design
    unnoticed.
  - The formula must hold the condition as a term of its own. A term that transforms the condition
    (`factor(Sample_Group)`) or combines it with another variable (`Sample_Group:batch`), `offset()`, random-effect
    terms (`(1 | subject)`: use `block`) and `.` stop the job. `0 +` and `- 1` change nothing: the condition always
    has a column per level.
- **`pairs`** is a fixed term of the units (subjects sampled under several levels of the condition); a used unit with
  one level only stops the job, naming it.
- **`block`** is the correlation within units (`voomLmFit(block=)`), estimated and recorded, whatever the design.
  `pairs` and `block` in one model stop.
  A models file written before this change that has `block` on a paired design must now say `pairs` (with `formula`:
  the unit as a term of the formula, and no `block`): `block` there fits a correlation instead, and does not stop.
  The text `NA` in a `covariates`, `continuous`, `batch`, `pairs` or `block` column now stops, as an empty value does,
  and a `subset` that compared a `covariates` column as a number must now compare its text (`visit != '00'`).
- **Contrasts:** without `contrasts`, every level against `ref_level`.
  A contrast names levels as R names (`treated - control`, `(low + high)/2 - control`), and its weights must sum
  to 0: it is a difference between levels.
  A level that is not an R name, such as `CTRL/G1` or `2-weeks`, can only be compared through the default contrasts.
- **Fit:** limma-voom with `voomLmFit` (edgeR's, or limma's where it has one), then `eBayes`, or `treat` when `lfc` is
  above 0.
  `significant` is the adjusted p-value below `alpha`.
  The p-values are adjusted per contrast, across the tested miRNAs.
  Contrasts are computed with `contrasts.fit`.
  Its standard errors are exact for the condition alone, and approximate when a covariate, `batch`, `pairs`, a slope or `block` is added:
  limma's documentation calls them exact only when the compared coefficients are independent.
  In simulated data the t-statistics differed from an exact fit by up to 6% (median 1%) with a fixed subject term, 2%
  with a batch covariate, and 4% with an uncentred slope; that can change small p-values by up to about a factor of
  two.
  The engine keeps `contrasts.fit`.

## isomir and usage models

Both read a representation of the object ([analytical representations](analytical-representations.md)), written by
the rule `smallrna_representation` (`representation.py`) on the object's default layer, the rule the miRNA model's
counts are under (`templated_tails` in the routes' objects). The representation records the object's MD5 and that
layer (`uns['source']`); the engine stops unless they are the object's, the representation is the one the model's type
and composition read, its samples are the object's in the object's order, each component's parent is among its
parents, its parents are the features the layer counts (`counted_in` `all`), and their totals are the object's counts
in `X` (to 1e-6 plus 1e-9 relative, the validator's tolerance). Samples, design (`pairs` and `block` included) and
contrasts are the miRNA model's.

**`isomir`: isomiR abundance.** The features are the components of `isomir_usage`, each isomiR row of the default
universe (`<read>|<miRNA>`).
- The library sizes and normalization factors are the miRNA model's on the same object and samples: the column sums
  of the counted miRNA matrix, and `normalization` applied to the miRNAs after the model's `filter`.
- The components are filtered with the model's `filter` and the same library sizes, then fitted as the miRNAs are
  (`voomLmFit` with those sizes and factors, `contrasts.fit`, `eBayes`, or `treat` when `lfc` is above 0).
- `results.tsv` is the miRNA model's with `component` and `parent` in place of `mirna_id`; the p-values are adjusted
  per contrast across the tested components.

**`usage`: isomiR usage**, the method chosen in #565
([decision](https://github.com/gcfntnu/gcf-workflows/issues/565#issuecomment-7466862308)).
- **Compositions:** `isomir` divides each miRNA (the parent) into its isomiR rows (`isomir_usage`); `canonical` into
  its canonical form and the rest (`canonical_usage`), tested once per parent on the canonical component.
- **Per component**, its log odds against the rest of its parent in each sample,
  `E = log2((y + 0.5) / (N - y + 0.5))`, where `N` is the parent's total in the layer, from the representation's
  `parents`: filtering never changes a parent's denominator. `N - y` is clipped at 0.
- **Fit:** `lmFit` on `E` without precision weights (`block`: `duplicateCorrelation` on `E`, with the correlation in
  `lmFit`), `contrasts.fit`, then `eBayes` with the prior variance trended on each row's mean binomial
  information, `log2(y (N - y) / max(N, 1) + 0.5)` (a sample without the parent's reads gives 0). The estimate is a
  log2 odds ratio: the change in a component's odds of being the parent's read form.
  The correlation within blocks needs residual degrees of freedom both within and between blocks: a design that leaves
  none of either (no subject repeated, or one subject per condition), or a correlation that is not finite (one repeated
  subject among single samples), stops the job, naming the block.
- **Filter:**
  - `isomir`: the model's `filter` on the component counts, with the miRNA library sizes, and reads in at least one
    used sample (also with `filter: none`: a form seen only in samples left out is not one of the analysis); a parent
    needs at least two kept components;
  - `canonical`: the model's `filter` on the parents' totals, and the parent's canonical and non-canonical counts must
    each be above 0 in at least one used sample.
- **The parent's call** is fixed in advance: per contrast, Simes over the parent's tested components
  (`min(k p(i) / i)` over its `k` sorted p-values), then `adjust` (BH by default) over the tested parents of that
  contrast. The multiple-testing family is the parents of one contrast; `significant` is the adjusted p-value below
  `alpha`. A parent of two components has two mirrored log odds (one is the other's negative), so their p-values are
  equal and the parent's is that p-value.
- **Not testable** parents are listed, with no statistics: `not testable: one component kept` (`isomir`: one component
  passed the filter; `canonical`: the total passed, but one of the two components has no reads) and
  `not testable: no component kept` (`isomir`: none passed; `canonical`: the total did not pass).
- **No tests:** with fewer than two components to fit (no parent testable, or one parent's canonical component), the
  trended prior cannot be estimated. The job does not stop: `parents.tsv` lists every parent with its status and no
  statistics (a parent that was testable has `not tested: fewer than two components to fit`), `components.tsv` holds its
  header only, each volcano page says no tests ran, and the record says why.
- **`lfc` above 0 stops:** limma's `treat()` takes only a logical trend, so TREAT with the trended prior is not
  implemented. `normalization` is not used: the denominator is the parent's total.
- **Limitation (#565):** in high-variability material, such as plasma, at five or fewer samples per group the FDR can
  run modestly above nominal (about 0.08 at 0.05 under stress settings); at three or fewer per group in such
  material, expect almost no calls.
- **Benchmark (#567):** the small-RNA benchmark runs this model on the official routes' objects of a synthetic set
  with designed usage changes and scores the parent calls against the truth
  ([benchmark evaluation](../benchmark/evaluation.md#differential-isomir-usage)).

## Outputs

Per `mirna` or `isomir` model, in `<de_dir>/<model>/` (in a project: `<interim>/smallrna/analysis/de/<model>/`):

- `results.tsv`: every tested miRNA of every contrast, sorted by p-value within a contrast: `contrast`, `mirna_id`,
  `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `significant`. For `isomir`: `component` and `parent` in place of
  `mirna_id`.
- `volcano.pdf`: a page per contrast.
- `record.json`: the arguments, the type, the input (the object as given, as read with links resolved, and its MD5;
  the route, modality and layer; for `isomir` the representation likewise, with its name and source), the samples
  used and left out (excluded, removed by `subset`), the design formula and columns, its `covariates`, `continuous`,
  `batch`, `pairs` and `block`, the correlation within blocks, the contrasts, the method in words, the testing family, the feature counts (in the table, countable,
  tested, significant; for `isomir` the components' and the miRNAs'), the library sizes, the normalization factors,
  the engine's files (`de.R`, the adapter and the object reader) with their paths and MD5s, and the R, edgeR and limma
  versions.
- `de.log`: the engine's messages.

Per `usage` model, in `<usage_dir>/<model>/` (in a project: `<interim>/smallrna/analysis/usage/<model>/`):

- `components.tsv`: every tested component of every contrast, sorted by p-value within a contrast: `contrast`,
  `component`, `parent`, `logFC` (the log2 odds ratio), `AveExpr` (the mean log2 odds), `t`, `P.Value`.
- `parents.tsv`: every parent of the composition in every contrast, the tested first, sorted by p-value: `contrast`,
  `parent`, `status` (`tested`, `not testable: one component kept`, `not testable: no component kept`,
  `not tested: fewer than two components to fit`),
  `components_tested`, `P.Value` (Simes), `adj.P.Val`, `significant`, `top_component` (the component with the smallest
  p-value) and `top_logFC`; `NA` for a parent not tested.
- `volcano.pdf`: the components' log2 odds ratios against their p-values, the components of significant parents
  highlighted, a page per contrast.
- `record.json`: as above, with the composition, the representation, and the counts of components and parents (in the
  representation, tested, not testable by reason, significant per contrast); the normalization factors are recorded
  as not used; and under `testing`, `tests_ran` and, when it ran none, `no_tests_because`.
- `de.log`: the engine's messages.

In `<representation_dir>`: `isomir.h5mu` and `canonical.h5mu` as the models need them, and `<composition>.log`.

With Snakemake's default rerun triggers, a changed model or default reruns that model's job only, and a changed
engine (`de.R`, `de_object.R` or `common/scripts/read_h5mu.R`) or image reruns every model's. A change to `representation.py` or a module it imports (`smallrna_representations.py`, `mirgff3.py`,
`smallrna_mudata.py`, `rna_classes.py`) rebuilds the representations, and so reruns the models that read them.
A run limited to file times (`--rerun-triggers mtime`) reruns none of these: add `--forcerun smallrna_de` (and
`smallrna_representation`, `smallrna_usage`) to refresh every model.

## Running the engine alone

The engine takes the same arguments without Snakemake, every one as `--<key>=<value>`, and has no defaults: every key
the entry's `de.defaults.yaml` supplies must be given, `--type` included (`--type=mirna` for a miRNA model).

```bash
Rscript de.R --name=paired --object=quant/unitas/unitas.h5mu \
  --results=out/results.tsv --volcano=out/volcano.pdf --record=out/record.json \
  --type=mirna --condition=Sample_Group --ref_level=control --pairs=subject --method=limma-voom --normalization=tmmwsp \
  --filter=filterByExpr --alpha=0.05 --adjust=BH --lfc=0

python representation.py --object=quant/unitas/unitas.h5mu --composition=isomir --output=representations/isomir.h5mu
Rscript de.R --name=usage --object=quant/unitas/unitas.h5mu --representation=representations/isomir.h5mu \
  --results=usage/components.tsv --parents=usage/parents.tsv --volcano=usage/volcano.pdf --record=usage/record.json \
  --type=usage --composition=isomir --condition=Sample_Group --ref_level=control --method=limma-voom \
  --normalization=tmmwsp --filter=filterByExpr --alpha=0.05 --adjust=BH --lfc=0
```

`--representation` is read by the `isomir` and `usage` types only, and `--parents` written by `usage` only.

It stops with a message on:

- a flag that is not exactly one of its own, that is given twice, or that has an empty value;
- a value it does not support, or a number that is not finite;
- an object it cannot read, or one without a `mirna` modality with `counted_in` (`all`, `all_forms` or `none`);
- checks of production's validator that the fit depends on, for an object named with `de_object` that it may not have
  checked: an `obs` column stored as numbers or logicals (no longer the sheet's text), and a shared `obs` that differs
  from `mod['mirna'].obs` (a column changed or joined in one of them only);
- an object that changed while the engine ran (it is read once, at its resolved path, and its MD5 checked before the
  results are written);
- a column the sheet (`obs`) does not have, or a design variable without a usable value for a used sample;
- a column given two roles, `pairs` with `block`, `formula` with `covariates`, `continuous`, `batch` or `pairs`, a
  `continuous` value that is not a number, or a `pairs` unit with one level of the condition among the used samples;
- a formula the engine cannot represent faithfully (see [What it tests](#what-it-tests));
- a reference level or contrast level without samples in the counts after `subset` and `exclude`;
- a sample or feature that is in the object twice, or counts that are not finite numbers of 0 or more;
- a design that cannot be estimated or leaves no residual degrees of freedom;
- fewer than two features after filtering (`mirna`, `isomir`; a `usage` model runs no tests instead);
- `usage` with a `block` whose correlation within blocks cannot be estimated (see the fit above);
- a type the engine does not know, a `usage` model without `composition` (or another type with it), or files that do
  not fit the type: `--representation` without `isomir` or `usage`, `--parents` without `usage`, or either missing
  where needed;
- `lfc` above 0 with `usage`;
- a representation that is not the one the type and composition read, was built from another object (its source MD5)
  or on another layer, holds other samples or another order than the object, has a component whose parent is not
  among its parents, or parents or parent totals that are not the object's; and a representation that changed while
  the engine ran.

`representation.py` stops on an output that is the object, by its path or through a link, before it reads anything.

## Tests

`analysis/.tests/test_de.py` dry-runs the entry in a bare workspace (`.dev/ci`).
`analysis/.tests/test_de_engine.py` runs the engine on simulated counts with known differences, written as objects with
the production writer's sample-table code. `analysis/.tests/test_de_usage.py` runs the `isomir` and `usage` types on
simulated compositions (negative binomial parent totals, per-sample Dirichlet shares, a planted usage change), with
representations written in `representation.py`'s format. Both need mudata (`.dev/anndata`) and `DE_RSCRIPT`, an
`Rscript` with edgeR, limma, jsonlite, anndataR and rhdf5 (such as the `r-analysis` image's), and are skipped without
them. `analysis/.tests/test_de_usage_tables.py` reads the columns and status values of the usage tables from `de.R`'s source,
without R, so the benchmark's reader of them stays in step. `analysis/.tests/test_representation.py` runs `representation.py` on the synthetic object of
`smallrna/.tests/test_smallrna_mudata.py` (`.dev/anndata`). CI runs the entry's tests (`test_de.py`, `test_de_usage_tables.py`), the representation step's test,
one engine test on an object with a categorical and an escaped sample column, and `test_de_usage.py` in the
`anndata-regression` job, the engine in the `r-analysis` image.
