# Benchmark evaluation

What `benchmark.py evaluate` reads and writes, and what `summary`, `depth` and `imbalance` add, for the steps in the
[README](README.md#how-to-run). The metrics are defined in [metrics.md](metrics.md), the datasets in
[datasets.md](datasets.md), the routes in [routes.md](routes.md).

## Outputs

`benchmark.py evaluate --project <project>` writes `<project>/benchmark/`: `common.tsv` (every
method's counts in one table), `isomirs.tsv` (the methods with isomiR output: their counts per read sequence),
`per_mirna.tsv` (pools: `per_sequence.tsv` and `filter_stages.tsv`), `metrics.tsv`,
`report.md` (the quantification layer, with the DE in short) and, with `evaluate --de`, `de.md` (every test,
normalisation arm, level and null comparison).

## Reading the routes

`adapters.py` turns each method's native output into the common table: method, sample, the method's miRNA name, the
miRBase accession and the count (canonical reads and isomiRs together). Matching is by accession, because the methods
name miRNAs differently: UNITAS and biocore 2.0 are read from their objects' exported tables (`export/mir_counts.tsv`,
the object's default count of templated reads with 3' tails; `export/mir_features.tsv`, each mature feature's miRBase
accession; UNITAS's feature IDs have no species prefix), so both are scored on what a project delivers, not on the
tools' own tables; their arm features (reads on a hairpin arm without a mature) have no accession. miRge3 (the workflow's own `miR.Counts.csv`, built from
miRge3's `mapped.csv` with the project-level exact-read rule) reports merge groups (`name1/name2`, counted on the
first member), mirflowz names miRNAs after their locus (`mmu-miR-194-2-5p`) and reports isomiRs as separate rows,
TEsmall reports mature miRNAs by miRBase name (a name at several loci counted once), and tiny-count reports one row per
locus by miRBase feature ID (`MIMAT0000416_1`), summed per accession. Only TEsmall's `miRNA` rows are
scored: reads it assigns to the precursor (`hairpin`: reads lying less than 90% within the mature miRNA, e.g. a moved
5' end) are not mature counts and are left out. nf-core/smrnaseq's `mirna.tsv` names miRNAs by miRBase name, isomiRs
summed. biocore_htseq's `htseq_counts.tsv` (the genome counter of an earlier in-house pipeline) names miRNAs by miRBase
name, isomiRs summed; a read counts in full for every miRNA name it overlaps, so miRNAs with identical sequences, scored
as one group, sum to a multiple of their reads. biocore_miraligner's `mirna.tsv` names miRNAs by miRBase name, its
substitution-free isomiRs summed, a sequence annotated to several miRNAs divided between them. A new method needs one
function in `ADAPTERS`, next to its route in the benchmark workflow ([routes.md](routes.md)).

**isomiR table** (`isomirs.tsv`). For the methods that report read sequences, one row per method, sample, reported
miRNA and read sequence, with the method's own label (canonical or isomiR, none for UNITAS, biocore 2.0 and
biocore_htseq). Each
reader counts as the method's own route does, so a miRNA's rows add up to its count in the common table; the evaluation
stops when they do not.
- **UNITAS, biocore 2.0:** the exported `isomir_counts.tsv` with `isomir_counts_anno.tsv`, the reads in the default
  count (placed on the mature, no substitution), so a miRNA's reads add up to its exported count. No labels: the
  objects call a read canonical by comparing it with the miRBase mature, as the truth does, so the label would score
  right by construction.
- **miRge3:** `mapped.csv`, names folded by the project library's merge file, and only miRNAs with at least 2 exact
  reads in the project (as `miR.Counts.csv`); a read under `exact miRNA` is labelled canonical. miRge3's exact class
  holds reads matching its library's sequences, not only the miRBase mature, so its label metrics describe that class.
- **mirflowz:** its isomiR rows. A plain row counts the reads matching mirflowz's annotated mature exactly; the table
  does not give their sequence, so they cannot be matched by sequence.
- **nf-core/smrnaseq:** `joined_samples_mirtop.tsv`, the first row of each UID; `Variant` NA is canonical.
- **biocore_miraligner:** each sample's `isomir.tsv`, the rows without a substitution, as its mature table.
- **biocore_htseq:** each sample's `isomir.tsv` (miRNA and read sequence), from the same records as its mature table,
  so a sequence counts in full for every miRNA it overlaps. No labels: the route makes no canonical/isomiR call.

TEsmall and tiny-count report features only and have no isomiR metrics. `isomirs.py` describes a
sequence relative to its mature miRNA (`variant`: 5' and 3' offsets up to 3 nt, up to 3 non-templated 3' bases, one
substitution; a templated extension is told from an added base only on the hairpin, so pools and biological samples
report `3p_longer`).

## MirGeneDB strata

With `--mirgenedb GFF3` (MirGeneDB's annotation of the organism, e.g. miRge3's library file
`annotation.Libs/<species>_MirGeneDB.gff3`), every miRBase accession gets a stratum: `mirgenedb` (listed), `star`
(listed as a star arm) or `mirbase_only`. Identical sequences count as one, in the first stratum any of them has.
- **Biological datasets:** `detected.<stratum>`, `detected_alone.<stratum>` (detections no other route makes in
  the sample) and `reads.<stratum>` are added to the metrics, and the report lists the miRNAs the routes dispute
  most (totals at least 4-fold apart), with their stratum.
- **Checks:** the file's MirGeneDB IDs must be the dataset organism's (`Hsa-`, `Mmu-`, `Rno-`), and the report names
  the release from its header.
- **Null comparisons:** `edger_null_called.<stratum>` and `voom_null_called.<stratum>`, the null splits'
  false calls among each stratum's tested miRNAs.
- **The mixture series:** `linearity_error.<stratum>` and `within_1_5fold.<stratum>`.
- **The genome-wide synthetic set:** the strata become rows of its recovery-by-stratum table.

## Abundance strata

Metrics on real data that depend on counting noise are also given per abundance
stratum, reads per million at the project's own depth with the depth step's edges (`cpm_0-1`, `cpm_1-10`,
`cpm_10-100`, `cpm_100+`; `abundance.py`). A stratum is the same for every route, so each route is scored over the
same miRNAs: the mixture's and the pools' strata get bootstrap intervals and paired differences, and a report leaves
empty strata out (a project at about 1M reads per sample has nothing scored below about 10 per million).
- **The mixture series:** `linearity_error.<stratum>` and `within_1_5fold.<stratum>` over the miRNA-sample pairs
  every route scores, by the routes' mean predicted reads per million; `pairs.<stratum>`. `replicate_error.<stratum>`
  over the miRNA-replicate pairs every route counts, by the routes' mean reads per million in the pair;
  `replicate_pairs.<stratum>`.
- **Pools:** the equimolar pools' `within_2fold.<stratum>` and the ratiometric pools' `median_abs_error.<stratum>`
  (with the oracle's), by the oracle's mean reads per million over the runs; `sequences.<stratum>`.
- **Biological datasets:** per pair of routes, `median_abs_log2_ratio.<stratum>` over the miRNAs both detect, by
  their mean CPM, and `both.<stratum>` (in `agreement.tsv`, and a table of its own in the report).

## Checks before scoring

Before scoring, it sets a method aside as `stopped` when its count table is missing or does not have exactly the
project's samples (a missing sample would count as zero), or, for pools and biological datasets, when the method's
`reference.tsv` (in `quant/<route>/`, or `data/tmp/smallrna/benchmark/<route>/` for the benchmark's routes) is missing or
names another miRNA database or release than the dataset's
`mirbase.release`; the other methods are scored without it. It stops when the project's configured
samples differ from the benchmark's, or when no method can be scored. UNITAS, biocore 2.0 and miRge3 record their
reference's release; `quant_reference` records it for mirflowz, TEsmall, tiny-count and biocore_htseq (`db.mirbase.release`,
or `NA` for a `db.mirflowz.custom` reference) and nf-core/smrnaseq and biocore_miraligner (`db.mirbase.release`), with the
SHA-256 of the count
table it was written after, which must match the table. UNITAS and biocore 2.0 are scored from their exports, so
their export must be no older than their object, and the object no older than that count table, the order a complete
run writes them in; a run stopped between them leaves them out of order.

## RNA classes and read lengths

For every dataset kind (classes.py): each evaluated route's own class
assignment, read from the files it writes per read sequence, mapped to common classes (miRNA, miRNA of other
species, hairpin, tRNA, rRNA, snoRNA, snRNA, misc ncRNA, piRNA, lncRNA, mRNA, intron, pseudogene, TE, low
complexity, other, `unmapped` for a native class the mapping does not know, `unassigned`). Nothing is quantified
again: UNITAS's `unitas.full_annotation_matrix.txt`, read with the route's own class precedence and share
(unitas_ncrna.py's code, on the dump the run's reference record names), so the classes are its object's
`class_counts.tsv`, which the reader checks, and its `no annotation` piRNA-cluster part is piRNA (UNITAS's own even
split over a read's annotations stays in the depth series below), biocore 2.0's `<sample>/assigned.tsv.gz` (a read shared
among its candidates by the route's own rule, so the classes are its `class_counts.tsv`, which the reader checks;
its candidates' classes are the common ones), miRge3's `mapped.csv`, TEsmall's `.anno.rlen.info`, `.rRNA.bam` (the reads
its rRNA filter removed) and `count_summary.txt` (structural RNA by type, totals only), tiny-count's
`assigned_nt_len_dist.csv`, smrnaseq's and miraligner's isomiR tables, and biocore_htseq's `isomir.tsv` and, for
human, `ncrna.tsv`. The baseline is each sample's filtered reads by length, from miRge3's `mapped.csv` and
`unmapped.csv`, which hold every filtered read, or else the filtered FASTQ; `unassigned` is the baseline minus the
reads a route assigned (biocore_htseq: the sequences in neither of its tables). With native spike-ins the baseline
holds the spike-in reads; every route but UNITAS and miRge3 reads the spike-in filter's reads, so those reads are its
spike-in reads (class `other`), from the filter's alignments. Per route and class
`class_states.tsv` gives `reported`, `lumped` (miRge3's `ncrna others`, TEsmall's structural RNA and gene exons),
`totals only`, `spike-ins only (the spike-in filter's)` (`other` of a route without that class of its own, marked
`‡` in the report), `not reported` or `not available` (a file the route writes is missing, e.g. TEsmall's rRNA BAM:
its rRNA and unassigned reads are then not given); the report shows the median share of each sample's filtered reads per class and
route, every row by sample and length is in `classes.tsv`. Where matplotlib is installed, two plots follow MultiQC's UNITAS section, pooled over samples as % of
the filtered reads, with the classes grouped (miRNA, tRNA, rRNA, snoRNA, misc ncRNA with snRNA, lncRNA, mRNA, other,
lumped, unassigned): `classes.png`, one stacked bar per route, and `class_lengths.png`, reads by length per class,
one line per route that reports the class. Classes come from each route's own references and precedence, so their shares
partly reflect those. A route whose files cannot be read is left out with a note; the evaluation goes on.
On a synthetic set with decoy probe samples, `class_truth.tsv` and a report table score the class
assignment against the truth: each `P_decoy_<class>-<source>` sample adds the reads of one class to `P_control`'s
carriers, and the share of those reads (that passed the filter) a route puts in the right class, in a coarser
class holding it, in miRNA, elsewhere or nowhere. Routes with outputs per sequence are read again without the
truth's carrier sequences (a route can place a carrier differently from sample to sample); TEsmall and tiny-count
by their classes minus `P_control`'s. Right classes: tRNA for GtRNAdb and mitochondrial tRNA, rRNA, misc ncRNA for
Y RNA, snoRNA, snRNA or misc ncRNA for `other_ncRNA` (snRNA, 7SK, 7SL, vault RNA), mRNA, and hairpin for miRNA
precursors. The piRNA decoys are not scored for their class: they are windows of piRNAclusterDB's genomic
clusters, the database UNITAS and TEsmall use, not piRNAs; counted as miRNA they stay false. For the routes with
outputs per sequence, the rRNA decoys are also scored by molecule (RefSeq's 18S, 5.8S, the 5.8S long form's 5' end,
28S, reads from one nt before the 28S, 5S and the 45S pre-rRNA's spacers; Ensembl's 5S, 5.8S and mitochondrial
rRNA), the tRNA decoys by fragment type and the Y RNA decoys by piece, from the truth's origin.

## Intervals

Every metric gets a 95% bootstrap interval, and so does every difference between two methods, paired
because both are computed on the same resample. A resample draws the scoring units (truth miRNAs; the scored exact
and shifted pool sequences) and, where there are several, the runs or samples, the ratiometric pools' runs within
pool A and pool B, with replacement. `metrics_ci.tsv` (metric, row, value, low, high) and `differences.tsv`
(metric, row_a, row_b, difference, low, high) are published with the metrics and listed with their SHA-256 in
`evaluation.json`, with the resamples and seed (`--bootstrap N`, default 1000, `0` for none; `--seed`, default 1).
`report.md` has a section with the intervals and the differences whose interval excludes 0. Some values have no
interval: the synthetic totals `misassigned` and `unplaced`, and biological `detected_all_samples`, which a
resample repeating a sample biases upwards. With few samples (e.g. the 6 of the GSE317995 quick run) the sample part of the interval
is approximate.

## Route states

Every declared route is `evaluated`, `not run` (not selected with `prepare --methods`,
recorded as `not_selected` in the project's `benchmark/dataset.yaml`; or a run not done, e.g. for resources,
recorded by hand in `benchmark/not_run.tsv` with the columns `route` and `reason`) or `stopped` (a check above
failed, with the check's message). `routes.tsv` and the report's Routes section list them, and the summary shows
the state in the route's cells.

## Counting settings

Each route records the settings that decide its counting with its count table
(`settings.tsv` in the route's folder, written by the workflow's `quant_settings` rule from the values its commands use, with
the table's SHA-256): e.g. tiny-count's mismatches and hit normalisations, TEsmall's class order, miRge3's
arguments and project rule, mirflowz's run configuration. The report's Routes section lists them per evaluated
route (`fixed` ones set in the rule or script), and `settings.tsv` holds them all. A record written for another
table stops the route; a route without a record is "not recorded".

## The project's filter

`settings.tsv`'s `filter` rows and a line of the Routes section record the filter
as the evaluation read it, each with its source: the trimming route (the filtered reads' folder), the end cuts and
the minimum length (the filter reports), the spike-in sets (`config.yaml`) and, with sets, the spike-in quantifier
(the production routes' settings records, otherwise `config.yaml`; [routes.md](routes.md)). A value the files do not give is
`not found`, with the reason as its source.

## Runtime and memory

The last section of `report.md` is each method's runtime and memory (`resources.py`), from the Snakemake
benchmark files its rules write under `quant/benchmarks/` (the benchmark's routes under
`data/tmp/smallrna/benchmark/benchmarks/`). Per method:
- the wall time and CPU time of its quantification jobs, summed;
- the largest job's peak memory;
- the run's input reads per second of summed wall time.

Reference steps built in the project, such as smrnaseq's hairpin index, are listed apart. Shared builds under
`EXT_DIR` (the mirflowz reference, TEsmall's genome index and database, biocore_htseq's Bowtie 2 index) are not in the
report: each records its build in its own folder, as `<reference>/benchmarks/<rule>.tsv`.
Every job is in `resources.tsv`, which is listed in `evaluation.json`. A method with a step's
file missing is reported as not measured. `evaluate` checks the benchmark files before it writes anything.
Snakemake rewrites a job's benchmark file whenever the job runs, so each file describes the run that made that
job's current output. After a partial rerun a method's jobs can come from different runs, possibly on different
machines; quantify a benchmark project from scratch to measure it in one run. The numbers depend on the machine, its storage and the cores and memory
the run was given.
The wall time is exact, I/O waits included. Snakemake samples memory and CPU every 30 s after a job's first 15 s,
so short memory peaks can be missed. CPU time is a lower bound: a route that starts many short processes is
undercounted most, such as mirflowz.

## Differential expression

One step for every dataset that declares `de:`: a ratiometric pool, the
genome-wide synthetic dataset or a biological dataset. `evaluate` also writes the inputs to `benchmark/de/input/`:
the counts of each row (a reference row, the pools' oracle or the synthetic truth, and each method), the library
sizes, the design and the model (`model.tsv`: the contrast, the covariates that are numbers and the least mean
count a row tests). A dataset can have more DE sets, each in a folder of its own, listed in
`benchmark/de/levels.tsv`:
- a pool or biological dataset with `de: {within: lab}`: each lab's runs, in `benchmark/de/lab/<lab>/`;
- the synthetic dataset: the same samples with the true nuisance scores as a covariate, in
  `benchmark/de/adjusted/nuisance/`.

`de.smk` tests every set with edgeR's exact and GLM tests and limma-voom (`de.R`, in the `sartools` image), and
`evaluate --de` adds the scores of their calls ([metrics.md](metrics.md)):

```bash
snakemake -s smallrna/benchmark/de.smk -d <project> --use-apptainer --cores 1
python smallrna/benchmark/benchmark.py evaluate --project <project> --de
```

Run `de.smk` with the same container settings as the project's `quant_all`: the repository holding `de.R` must be
visible in the container. `de.R` fits copies of the inputs and records their MD5s, its own and that of the results
table it writes. `evaluate --de` stops before writing anything unless that record matches the current inputs, `de.R`
and the results table; after new counts, run `evaluate` without `--de` (it writes the current inputs), then
`de.smk`, which also reruns after a change to `de.R`. A project prepared before its dataset declared `de:` enables
DE by adding the dataset's `de:` to `benchmark/dataset.yaml`. DE inputs without `model.tsv` or the column `feature` in
the counts and results come from code that did not yet write them: run `evaluate` once more, without `--de`, before
`de.smk`. The DE files are not listed in `evaluation.json`; the report gives each set's results SHA-256.
`evaluation.json` records which analysis made the DE metrics (`de_analysis`: `preset` or `other`, from the fits
`evaluate --de` checked); the summary shows a synthetic or biological project's DE metrics only under `preset`.

### The preset

For the genome-wide synthetic and the biological datasets, limma-voom is the main test, on
edgeR's TMMwsp normalisation factors (`calcNormFactors(method = "TMMwsp")`) of the workflow's library sizes (all the
miRNA reads a method reported), over the features edgeR's `filterByExpr(design = ...)` keeps on each row's own counts
and the set's design (`min.count` 10: a CPM cutoff of 10 reads at the median library size). edgeR's exact and GLM
tests run on the same features and factors. The ratiometric pools and a mixture's contrasts keep the workflow's library
sizes without factors (most of their features change by design, which every factor normalisation assumes they do
not). The summary and the overview use the preset's limma-voom.

What a declaration's `de:` takes:

| Dataset | `de:` | Contrast | Rows test |
|---|---|---|---|
| ratiometric pool | `covariates`, `within` | pool A against pool B | every scored sequence with reads |
| genome-wide synthetic | nothing (`de: {}`) | the group the designed fold changes raise against the other | the miRNAs edgeR's `filterByExpr` keeps (the preset) |
| biological | `contrast: [numerator, denominator]`, `covariates`, `within`, `null` | two of the samples' groups; samples of other groups are left out | the miRNAs edgeR's `filterByExpr` keeps (the preset) |
| mixture | nothing (`de: {}`) | the pure samples against each other, and each pair of the mixtures' fractions, the higher against the lower; each paired by subject | miRNAs with at least 10 reads on average |

A covariate is any field of the declaration's runs (pools) or samples (biological), e.g. `lab`, `patient` or
`mouse`; each needs a value for every run or sample of the contrast, and the design must leave residual degrees of
freedom. Group labels and covariate values are text, whatever YAML makes of them (a dose `100` against `0`). A row
with a single feature to test is not tested: one feature gives no common dispersion. A biological dataset prepared
with `--lanes` has no DE: the lanes of one library are no replicates. Its calls are reported, not scored, since no
change is known; with `within`, the report has a table for the whole contrast and one for each level.

### Null comparisons

Declared as `de: {'null': {splits: 50, seed: 1}}` (the key quoted, since a bare `null` is YAML's null): the samples of one group split in two at random
and tested against each other, so every call is false: the false-call rate under real variance. Each group with at
least 4 samples gets up to `splits` distinct splits drawn from the seed (a split and its mirror are one), each a DE
set (`benchmark/de/null/<group>-<k>/`) with pseudo-groups `x` and `y`. A split halves each stratum of the declared
covariates and `within`, so the halves are balanced on the design; a covariate the group's samples share is left out
of its splits, and so is a pairing covariate with a value of its own for every sample of the group (GSE196633's
patient, whose other sample is in the other group): it would make each stratum one sample and use up the design. Per method and test, over all splits: `<test>_null_called` (the median share of tested miRNAs
called, the report adds its range), `<test>_null_any` (the share of splits with a call) and `<test>_null_p05` (the
share of tested p-values of at most 0.05, 5% when they are uniform); the report also lists the miRNAs called in the
most splits. Their spread over the splits is their uncertainty, so the sample bootstrap leaves them out.

## Differential isomiR usage

In usage.py and usage.smk, for a declaration with `synthetic.usage`
(`synthetic_hsa_genome_usage`, which runs the official routes, `unitas` and `biocore`), the DE analysis's usage
model ([differential expression](../docs/differential-expression.md)) on each route's object, scored against
`usage.tsv`. The truth unit is the miRNA, the parent of a composition: a parent is called when de.R's parent-level
call is significant (Simes over its tested components, BH over the parents, below 0.05); which component moved is
not scored. `prepare` writes each sample's group to the sample table (`Sample_Group`: a mixed sample's group, `probe`
for the probe samples), so the routes' objects carry it; a declaration without `usage` gets no
`Sample_Group` column. With `usage`, the group names of `synthetic.groups` must be text: quote one YAML would read as a number or a
boolean (`'1'`, `'yes'`); `prepare` stops on it. `evaluate` writes the step's inputs to `benchmark/usage/`: `model.tsv` (the analysis defaults of
`smallrna/analysis/de.defaults.yaml`, `type=usage`, `condition=Sample_Group` with the first group as `ref_level`, and
`subset=Sample_Group != "probe"`), `rows.tsv` (each row, its object and a route's `export/mir_features.tsv`) and
`truth/classes.tsv` (each mixed sample's true reads by miRNA and read class, an edited read counted as canonical).
`usage.smk` then writes, per row, `benchmark/usage/<row>/groups.tsv`, the samples' `Sample_Group` in the object as
the fits read it (`usage_groups.py`), and runs, per row and composition (`isomir`, `canonical`), the analysis entry's
scripts in its images (`representation.py` in `scanpy`, `de.R --type=usage` in `r-analysis`) into
`benchmark/usage/<row>/<composition>/`, and `evaluate --usage` scores them:

```bash
python smallrna/benchmark/benchmark.py evaluate --project <project>
snakemake -s smallrna/benchmark/usage.smk -d <project> --use-apptainer --cores 4
python smallrna/benchmark/benchmark.py evaluate --project <project> --usage
```

Run `usage.smk` with the same container settings as the project's `quant_all`. Each of its jobs writes an MD5
record of the code it ran, the files it read and the files it wrote; `evaluate --usage` stops before writing anything
unless those records and de.R's `record.json` match the current model, objects, accession tables
(`mir_features.tsv`), representation code and `de.R`, as `--de` does, naming the `usage.smk` rules to force
(`--forcerun`, which reruns the fits downstream too) and the targets; and unless each fit used every mixed sample,
with its group in `samples.tsv`, and no probe sample (add `--de` too when the project's DE is scored: each evaluate
writes `metrics.tsv` anew). The rows are the
official routes the evaluation scores and `truth`: the same test on the true reads of each class (`usage_truth.py`
writes the truth's object and representations, the miRNA's true total as N), what the method allows on these
samples. Per row and composition, `metrics.tsv` holds `usage.<composition>.<metric>`, without intervals:
- `tested`; `not_tested`, truth miRNAs without a parent in the route's object (listed in the report); and, by
  de.R's status, `one_component`, `no_component` and `no_fit` (testable, but the model had fewer than two
  components to fit);
- `null_p05`, the share of the tested miRNAs with unchanged usage (`neither` and `abundance`) with a p-value below
  0.05 (5% when the test is calibrated), and `null_p05_abundance`, of `abundance` alone (an abundance change leaking
  into usage);
- `calls`, `false_calls` (calls with unchanged usage) and `fdr`, their share of the calls, at BH 0.05;
- `power`, the share of `usage` and `both` miRNAs called (one not tested is not called), overall and per declared
  |log odds ratio| (`power_lo<x>`, the value as Python writes the float: `power_lo0.7`, `power_lo1.0`);
- `outside_tested`, `outside_called`: a route's parents that are no truth miRNA (another miRNA, an arm, a probe
  sample's carrier, an extra site miRNA of `edited`, which has no designed change but is not in `usage.tsv`), apart
  from the scores, so a call on one is in no `fdr`;
- `same_sequence_tested`, `same_sequence_called`: a truth miRNA's other parents, where a route counts the matures of
  one sequence apart (biocore 2.0 shares their reads), also apart.

A route's parent counts the truth miRNA of its miRBase accession (`mir_features.tsv`), identical sequences collapsed
as the evaluation does; of several parents of one truth miRNA, the one with the truth's accession (the sequence's
first) is scored, whatever its status. `benchmark/usage_scores.tsv` has every truth miRNA and parent per row and
composition, published with `metrics.tsv` and `report.md` and listed in `evaluation.json` (an evaluation without
`--usage` removes it); the report gives each `parents.tsv`'s SHA-256. The look-alike reads rise with the nuisance factor, which correlates with
the group: a route that counts look-alikes as a miRNA's isomiRs can show usage changes the design did not make,
which score as false calls.

### isomiR abundance

`usage.smk` also runs, per row, the DE analysis's isomir type (`de.R --type=isomir`:
limma-voom on the components with the miRNA model's library sizes and normalisation factors) on the row's `isomir`
representation, with `model.tsv`'s fields and its own type, into `benchmark/usage/<row>/abundance/`; `evaluate
--usage` checks it as it checks the usage fits and scores it. A unit is a truth miRNA's read class with an
error-free read in the mixed samples (`truth.tsv`); its expected log2 fold change is the miRNA's `log2fc` plus
log2(share_b / share_a) of the class (`usage.tsv`), so 0 for the classes of `neither` miRNAs. That is a change of
expected reads, while limma fits mean log counts, which differ from it when a class's spread differs between the
groups: the `truth` row shows what the method makes of it, and the routes are best read against it. The truth row's
components are the classes; a route's unit is the component of the class's designed read on the parent that counts
the miRNA. `metrics.tsv` holds `isomir_abundance.<metric>`, without intervals: `units`, `tested`, `null_p05`,
`calls`; `called` (units changed at least 2-fold called in their direction, an untested one not called), also
`called_abundance`, `called_usage` and `called_both`; `false_calls` (share of the unchanged units called),
`wrong_direction` and `fdr`; `fc_bias`, `offset` and `fc_error` against the expected changes, as the miRNA model's
(`de.py`); `fc_shift_vs_truth` and `fc_error_vs_truth` against the truth row's fold changes; and apart, `other_*`
(reads with a sequencing error, edited reads, reads of another miRNA or class), `outside_*` and `same_sequence_*`.
`benchmark/isomir_abundance_scores.tsv` has every unit and component per row. Edited reads count as canonical in the
shares, so `evaluate --usage` stops for a declaration that changes the edited share between the groups
(`synthetic.edited.group`).

## Summary

`benchmark.py summary` reads several evaluated projects and writes one overview, a Markdown file or a
single self-contained HTML file (no external resources), by the output's extension
([README](README.md#how-to-run), step 5).

It opens with an **Overview** (`overview.py`, #338): one row per route and one column per criterion across the
projects, each cell the raw value binned as good, intermediate or poor by fixed cut-offs printed under the table
(good at or past the first, poor past the second; colours in HTML, the bin in brackets in Markdown). Its headers
and note are in plain words for readers who do not know these metrics' names. Columns, each
from the projects that declare and hold its metric (settings variants left out; a column without one is omitted):
the genome-wide synthetic sets with designed changes (`recovered`, `precision`, `exact`; averaged), the equimolar pools' `within_2fold` and the ratiometric pools'
`median_abs_error` over the oracle's, per kit; the mixture's `linearity_error` and `within_1_5fold`; the knockouts'
`knockout_surviving_unexpected`; **DE under the preset**, from projects whose DE records show it (`de.analysis`):
the synthetic sets' `voom_called` over the truth's and the biological null comparisons' `voom_null_p05` above 0.05;
the decoy probes'
`decoy_as_mirna` and the mean share in the right class over the decoy sources whose class a route reports; and, not
binned, the runtime per sample and peak memory of the biological project with the most samples. There is no
overall score.

An **Analysis overview** follows (`overview.analysis`): one row per test and normalisation (`workflow`,
`fixed`, `tmm`, `rle`, `tmmwsp`), not binned, each cell the median over the routes averaged over the projects that
hold it: the synthetic sets' changes called and FDR, the null scenario's false calls, the unbalanced scenario's calls
against the changes, the set-ratio pools' `offset`, and the biological null comparisons' `<test>_null_p05`, from each
project's `benchmark/imbalance/imbalance.tsv` (`imbalance --ratios none`) where its record `imbalance.json` is of the
project's evaluation now and of the preset's filter (only the routes evaluated now), else the preset alone. A
column lists the projects that gave it a value; run `imbalance` after the project's last `evaluate`.

In HTML, **Figures** follow (`figures.py`), embedded as PNG with a title and caption in plain words, each from the
projects that hold its data (settings variants left out; a figure without one is omitted):
- how sure the results are: per route the value and its bootstrap interval for the equimolar pools' `within_2fold`,
  one genome-wide synthetic set's `recovered` (the lowest seed; intervals of different draws are not averaged) and
  the mixture's `within_1_5fold`;
- changes called where there are none: per route and test the null comparisons' `<test>_null_p05` of the biological
  projects, against the 5% chance gives;
- sequencing depth, per biological or mixture project with a `benchmark/depth/depth.tsv` (`depth`, its default
  `--output`): the share of the full depth's miRNAs per abundance stratum still seen, and the new miRNAs per
  doubling of depth, for the first declared route the series has.

Figures need matplotlib; without it the page says so. Markdown has no figures.

Then a section per dataset kind (synthetic, equimolar pool, ratiometric pool, biological, mixture) with a row per
project: a link to its `report.md`, its dataset, kit, samples, reads processed and reads per sample (their mean over
the samples; real data only, where it is the project's depth). Per project a compact table follows: the
kind's headline metrics (`summary.HEADLINE`, 3 to 5 of the section's metrics) as rows and its routes (and the oracle
or truth, where they have values) as columns, to three significant figures; the intervals and the other metrics
stay in each `report.md`. A metric no route of the project has is left out.
In HTML, each section has its figure (`figures.sections`) between its project rows and the compact tables,
the routes in one order and colour across all figures and named beside their marks, with a caption on what to look
for; a route run in none of a figure's projects is left out of it, a figure without its data is left out, and none
without matplotlib:
- synthetic data: `recovered`, `precision` and `exact` per route, a point per seed of each declaration (the line
  spans the seeds; one draw shows its bootstrap interval), with the truth's value;
- equal-amount pools: per scored exact sequence log2((route + 1) / (oracle + 1)), the median over the samples where
  the oracle counts it, a panel per kit, from `benchmark/per_sequence.tsv`;
- set-ratio pools: observed against designed log2(A/B) of the scored exact sequences, a panel per route with the
  identity line and the oracle's median per designed ratio, scored from `per_sequence.tsv`, `pool.tsv` and
  `samples.tsv` as the evaluation scores them (`pool.ratiometric_metrics`);
- tissue mixture: `linearity_error.<stratum>` per route, from `replicate_error.<stratum>` (its floor);
- biological samples (merged lanes): `detected` per route and project, and the routes' pairwise
  `median_abs_log2_ratio` from `benchmark/agreement.tsv` as a heatmap; knockouts: `knockout_surviving` per route,
  split into `knockout_surviving_unexpected` and `knockout_surviving_expected` where declared.
A declared route that was not evaluated shows its state, `not run` or `stopped`; a metric missing from a
project's table is an empty cell. Routes and dataset kinds carry one set of names in the tables and figures
(`overview.ROUTE_NAMES`, `overview.KIND_NAMES`); the data keep the machine keys.
Projects of one synthetic declaration that differ only by the seed of the draw (`prepare --synthetic-seed`)
also get a table over the seeds after their section: per key metric and route the mean and the range, and how many
pairs of the routes with a value in every seed keep their order in every seed. Two projects with one seed stop it. The seed is read from `evaluation.json`
(`synthetic_seed`), or from the project's `benchmark/dataset.yaml` for an evaluation that does not record it.
**Findings** (`--findings FILE`): curated statements of what the benchmark shows, first on the page. The file
(YAML, `findings.py`) lists each finding's `claim`, its `evidence` (per cited value: `project`, `metric`, `route`,
the `value` as written, and optionally a matched `depth` of the depth series), `see` and `caveat`. Each cited value is
shown as the evaluations hold it now, with its interval; a value that moved beyond its written precision marks the
finding stale, a project not in the summary leaves it unchecked. The file stays with its readers, outside the
repository.
**At matched depth**: the projects with a depth series (`benchmark/depth/depth.tsv`, [Depth](#depth)) are shown at the
depths of its ladder 1M, 4M and 16M and at their own depth: per evaluated route, the miRNAs detected with at least 10
reads and the miRNA reads (medians per sample). Within a project the routes are at the same depth already; the table
compares projects, and whether a route's gap holds at another project's depth. A series stops at the depth every
sample reaches. Differential expression and agreement by depth stay in each `depth.md`: recall is against each
project's own full depth, and agreement under independent thinning is not that of real shallow data: each method's
counts are thinned with draws of their own ([Depth](#depth)), noise that two routes counting the same shallow reads
would not have.
A settings variant (`prepare --set`) gets a table against the project of the same dataset, samples, draw and
reads processed run with the defaults (metrics over the routes' shared features left out): per key metric, the
varied route's value with the defaults and with the setting, and the routes whose order with it (higher, lower or
equal) the setting changes. Two such default projects stop it. It writes nothing into the
projects; an output inside one stops it. Evaluations publish `evaluation.json` with checksums for the metrics
and report, and coordinate readers and writers through a regular lock file in the benchmark directory.
An evaluation without that record, from code that did not yet write it, is read in a legacy mode: its metrics must
match the complete metrics table embedded in its report, and the summary can read that report and metrics from a
read-only project.
The command prints the canonical summary path to open, including when its directory is a symlink.
Rerun `evaluate` on the existing outputs if the pair is incomplete or inconsistent. `reads processed` is the reads
the evaluated run filtered: each sample's input to the first cutadapt pass, from the JSON report the run wrote
(`filter/cutadapt_stages/<sample>.adapter.json`, kept with `--notemp`), summed over the samples. `evaluate` reads
them and records the total in `evaluation.json`, so a later rerun without a new evaluation does not change it. It is
empty when a sample had no report (another filter route, or the reports were removed) and for evaluations that
do not record the total; `samples.tsv` keeps the reads copied (`--reads`) or declared at preparation.

## Depth

`benchmark.py depth` gives the sequencing-depth (saturation) curves of an evaluated biological
or mixture project, from its tables, without running the workflow again ([README](README.md#how-to-run), step 6).

Each method's common table (and isomiR output) is thinned binomially to each depth: every read is kept with
probability depth / the sample's sequenced reads (the first cutadapt pass's input, from the reports kept with
`--notemp`), with one seeded generator whose draws are independent for each method's counts and for the isomiR
output, so methods with the same counts at full depth can differ once thinned. For detection this equals subsampling the reads when a read counts
for one miRNA; tiny-count's and mirflowz's fractional counts are rounded first, so it is approximate for them.
Depths above the shallowest sample are left out, and each sample's full depth ends the series. Merged samples only.
- **Per method and depth** (`depth.tsv`, `depth.md`): median miRNA reads per sample; miRNAs with at least 1, 5 and
  10 reads (median per sample) and with at least 10 in every sample; `detected_cpm`, the miRNAs with at least
  `--cpm` reads per million of the sample's miRNA reads (default 0.1, about 3-5 reads at 30-50M miRNA reads; at
  least 1 read), the same abundance at every depth, or with `--per-million filtered` of the sample's filtered reads
  (the cutadapt route's; scaled to each depth), a denominator the same for every route; `full_cpm_seen`, the share of the miRNAs a sample has at
  `--cpm` per million or more at its full depth that the depth sees with at least 3 reads; the replicate CV, the median over groups of
  the median CPM coefficient of variation of the miRNAs with at least 10 reads in every sample of the group; and
  the distinct read sequences of the isomiR output (median per sample).
- **By abundance:** the full depth's miRNAs at `--cpm` per million or more split at 1, 10 and 100 per million, with
  the share of each stratum a depth still sees with at least 3 reads (`seen_cpm_<low>-<high>`), and the miRNAs per
  stratum at full depth.
- **New miRNAs per step of depth:** per doubling of depth and per extra million reads, for at least 1, 5 and 10
  reads (`gain_doubling_<key>`, `gain_per_million_<key>` at each step's upper depth), the form of saturation that
  does not depend on how deep the dataset is.
- **Per pair of methods** (`depth_agreement.tsv`): the biological report's agreement (Spearman over miRNAs either
  detects, median |log2 ratio|, top-100 overlap) at each depth.
- **Saturation:** the depth at which detection reaches 90% and 95% of its full-depth value, interpolated on log
  depth, for both definitions of detected: at least 10 reads, and `full_cpm_seen`. On deep data a fixed count
  keeps rising, as rarer reads, permissive matches among them, pass it; `full_cpm_seen` rises to its full-depth
  value, so its 90% and 95% depths say how deep a dataset must be to see (with 3 reads) the miRNAs it has above
  that abundance. `detected_cpm` levels off too, but below the depth where `--cpm` is a read it counts every miRNA
  with a read and overshoots, so it is reported, not used for saturation.
- **Plot** (`--plot`, needs matplotlib): `depth.png`, both detections, the replicate CV and the new miRNAs per
  doubling against depth; `depth_strata.png`, the share seen per abundance stratum.
- **Other RNA classes** (`--classes`, a project that runs UNITAS and keeps its full annotation matrices). UNITAS's
  read sequences are thinned per sample (each sequence's reads as a whole, one generator per sample), then divided
  over their features as UNITAS divides them, so a depth is a real subsample of UNITAS's reads. A feature is an
  Ensembl gene (records naming one), a tRNA gene (tRNA fragments), an rRNA subunit (SILVA copies), a piRNA cluster or
  a miRNA. miRNA labels are those of the dump the run recorded (`quant/unitas/reference.tsv`), so MirGeneDB names
  count as miRNA too; the added spike-in and contaminant references count as `other`. Per class and depth (`depth_classes.tsv`, a section of `depth.md`): reads, share of the reads (unassigned
  included), features with at least 1 and 10 reads and at `--cpm` per million of the sample's reads or more,
  `full_cpm_seen` as for miRNAs, features with at least 10 in every sample, and the depth at which features reach
  90% and 95% of their full-depth value, for both definitions. With `--plot`,
  `depth_classes.png`. The matrices are large at depth (about 5 GB per sample at 75M reads); `--jobs` reads that
  many samples at a time, each in its own process.
- **Differential expression by depth**, for a dataset that declares `de:`. The evaluation's DE sets (the
  contrast, each level of `within`, the null comparisons) are tested on each depth's thinned tables (the
  draw of the detection metrics) and on the full depth. The tests are de.R's, over the full depth's miRNAs, with
  every miRNA read a route reported at that depth as its library size. `depth` writes the inputs to `de/<depth>/<set>/`
  (`all` for the contrast, `lab.L1` for a level, `null.case-01` for a split), with the full depth's equal to the
  evaluation's. de.smk fits them, and `depth --de`, with the same depths and seed, checks and scores the results:

  ```bash
  snakemake -s <repo>/smallrna/benchmark/de.smk -d <depth output> --config de=de --use-apptainer --cores 8
  python smallrna/benchmark/benchmark.py depth --project <project> --output <depth output> --de
  ```

  Per route, test and depth (`depth_de.tsv`, `depth.md`), against the route's own full-depth calls (BH-adjusted p
  of at most 0.05, in the same direction): `calls`, `recall` (share of the full-depth calls made) and `precision`
  (share of the calls the full depth makes), `recall_strict` (recall of the full-depth calls at a BH-adjusted p of at
  most 0.01, fewer borderline calls a shallower depth cannot recall) and `lfc_spearman` (Spearman of the log2 fold
  changes with the full depth's over the miRNAs both test). For the null comparisons, `null_called`, `null_any` and `null_p05` per
  depth, as in the evaluation. Nothing is written when a result comes from other inputs (other depths or seed).
  With `--plot`, `depth_de.png`: a row per DE set (the contrast, then each level), its recall, precision, calls and
  log2 fold-change Spearman against depth, a colour per route and a line style per test; with null comparisons
  also `depth_de_null.png` (`null_any`, `null_p05` against 0.05, `null_called`). A mixture's contrasts between
  fractions are not plotted.
  These scores show how depth changes a route's calls, not whether the calls are right. They are optimistic: each
  depth is a subset of the full-depth reads, and the full depth is what the project holds (a read cap where one was
  set). de.smk fits each set at each depth, plus the full depth, one fit of a few seconds each. 50 null splits in
  each of three groups give 150 sets, so 600 fits over three depths and the full depth: run de.smk with `--cores`
  to match.
- **A mixture**: its own DE sets and library sizes (reads on miRNAs with an accession). The pure
  samples are scored as above, against the full depth's calls. The contrasts between fractions are scored against
  each route's expected changes, which come from its unthinned pure samples and content ratios and are the same at
  every depth, with the evaluation's metrics: `called`, `called_shared`, `wrong_direction`, `fc_bias` and
  `unchanged_called`, set `between`. `scored` counts the miRNAs a route expects at least 2-fold apart and still
  tests, since `called` is a share of those.

It writes to `--output`, or `benchmark/depth/` in the project; it changes nothing else there.

## Depth imbalance

`benchmark.py imbalance` is a stress test of the normalisation arms for an evaluated
biological or mixture project that declares `de:`, without running the workflow again. It thins each DE set's samples
unevenly from the count tables, binomially as `depth` does, and tests the sets again with de.R
([README](README.md#how-to-run), step 7: `imbalance` writes the inputs, `de.smk` fits them, `imbalance --de` scores).

- **Designs** per set (the contrast, each level of `within`, the null splits), at each ratio r:
  - `independent-<r>`: half the samples of each group, a seeded draw, thinned to 1/r.
  - `tied-<r>`: the set's second group only (the contrast's denominator, a split's `y`) thinned to 1/r, so a
    contrast is tested with the imbalance in one direction.
  - `none`: unthinned.
- **Arms:**
  - `workflow`: every miRNA read the route reported, the evaluation's library size.
  - `fixed`: the sample's filtered reads times its thinning fraction.
  - `tmm`: edgeR's TMM factors on the workflow's.
  - `rle` and `tmmwsp`: edgeR's RLE (median of ratios) and TMMwsp factors on the workflow's.

  `--arms` picks them (default `workflow,fixed,tmmwsp`; every arm multiplies the fits). `--ratios none` runs the `none`
  design alone, so `--ratios none --arms workflow,fixed,tmm,rle,tmmwsp` gives each arm's false calls on the real
  null comparisons, unthinned. Inputs go to `de/<design>_<arm>/<set>/`. `none` in the `workflow` arm equals the evaluation's inputs.
- **Scores** (`imbalance.tsv`, `imbalance.md`), per design, arm, route and test; `imbalance.json` binds `imbalance.tsv`
  to the evaluation it was scored from (the SHA-256 of both) and records the analysis (`preset` with filterByExpr):
  - the null splits' `null_called`, `null_any` and `null_p05`, and `offset`, the median over the splits of the
    median log2 fold change (every change is null, so any shift comes from the normalisation);
  - the contrast's sets against the same arm's unthinned fits: `calls`, `recall`, `precision` and `fc_shift`, the
    median change of the log2 fold changes;
  - a mixture's contrasts between fractions against the expected changes, as for `depth` (set `between`). There
    every miRNA has an expected direction and size, so this is the best real test of what an arm does. The expected
    changes are on the scale of a route's miRNA reads, the `workflow` arm's. `fixed` is scored against them shifted,
    per subject before the mean, by the log2 ratio of the route's miRNA share of filtered reads between the two
    fractions, from the unthinned data (the mean over the subjects is printed per contrast). `tmm` is scored on the
    workflow's scale, as TMM meeting a design where most miRNAs change. A mixture's `tied` thins each contrast's lower fraction, the samples with less of the second tissue.
- **Realised depths** (`imbalance_depths.tsv`, a table in `imbalance.md`): per design and set, the median
  filtered reads times the fraction of each group, and their ratio. The ratios act on the project's own depths,
  which may differ between the groups already in `none` (a proportional read cap keeps them).
- **Caveat:** thinning keeps each sample's composition and every arm's library sizes follow it. The designs
  therefore show the cost of the imbalance (power, false calls from the shallower samples' variance), not a bias
  from composition.
- **Fits:** sets × (1 + 2 × ratios) × 3 arms. 150 null splits at two ratios make 2,250 fits.

Nothing is written when a result comes from other inputs (other ratios or seed), and new inputs remove an earlier
`imbalance.tsv`.
