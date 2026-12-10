# Small-RNA quantification benchmark

Compares small-RNA quantification methods on datasets with a known truth, and makes adding a method or a dataset a
small change ([#338](https://github.com/gcfntnu/gcf-workflows/issues/338)): the smallrna workflow's official routes,
UNITAS and biocore 2.0, which a project's `quant_all` runs and which are evaluated from the tables their MuData objects
export ([#643](https://github.com/gcfntnu/gcf-workflows/issues/643)), and the routes compared with them (miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq,
biocore_htseq, biocore_miraligner), which run in the benchmark's own workflow on the reads that run filtered
([routes.md](routes.md), [#598](https://github.com/gcfntnu/gcf-workflows/issues/598)). Both run as rules, never the
tools directly, so the benchmark measures what a project would get.
Its datasets are not run in CI; its code and workflow are tested in `smallrna/benchmark/.tests/`, by CI's
`test-small-rna-benchmark.yml` when the benchmark changes and weekly (#657).

## Two layers (#527)

The benchmark answers two questions, and keeps them apart:

- **Quantification** (layer 1): how close are a route's counts to the truth, and to each other? Routes and route
  settings vary; everything downstream is fixed. `report.md`, the summary's **Overview** (one row per route) and the
  metrics without a test prefix: recovery, misassignment, oracle errors, linearity, knockouts, classes, isomiRs,
  detection, agreement, detection by depth, runtime and memory.
- **Downstream** (layer 2): given the count tables, how do analysis choices perform? The test and the normalisation
  vary; routes are one factor. `de.md`, the summary's **Analysis overview** (one row per test and normalisation), the
  metrics with a test prefix (`edger_*`, `edger_glm_*`, `voom_*`) and the normalisation arms (`.workflow`, `.fixed`,
  `.tmm`, `.rle`, `.tmmwsp`), `imbalance` and `depth --de`.

They meet in **the preset**: one fixed analysis (limma-voom on edgeR's TMMwsp factors, the miRNAs `filterByExpr`
keeps; below) under which DE results measure the counts. Its main-set `voom_*` metrics are in both layers: in short in
`report.md` and the Overview's "DE under the preset", in full in `de.md`. A DE anomaly in one route under the preset
points to its counts; one shared by all routes, or that changes with the test or normalisation, to the data or the
analysis.

## Steps

1. **Reference** (synthetic datasets). A reduced reference (a few chromosomes) lets mirflowz run on a workstation. It goes to
   `EXT_DIR/benchmark/references/<name>/`, the place the dataset declaration names:

   ```bash
   python smallrna/benchmark/reduce_reference.py \
       --genome https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.chromosome.19.fa.gz \
       --gtf https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz \
       --mirna-gff https://www.mirbase.org/download_version_genome_files/23.1/mmu.gff3 \
       --mature https://www.mirbase.org/download_version_files/23.1/mature.fa \
       --species mmu --chromosomes 19 --output "$EXT_DIR/benchmark/references/mmu-chr19"
   ```

   UNITAS and miRge3 match reads by sequence and use their normal references from `EXT_DIR`.
2. **Project.** `benchmark.py prepare` writes a smallrna project from a declaration: configuration (organism, kit,
   `quant.method: unitas,biocore`), the benchmark workflow's configuration (`benchmark/config.yaml`: the other routes, the
   reduced reference as `db.mirflowz.custom`), sample table, reads and the truth table:

   ```bash
   python smallrna/benchmark/benchmark.py prepare --dataset smallrna/benchmark/datasets/synthetic_mmu_chr19.yaml \
       --project <project> --ext-dir "$EXT_DIR"
   ```
3. **Run** `snakemake quant_all unitas_export biocore_export --notemp` in the project, as for any project on that
   machine (containers, cores, resources): the two export targets write the tables the evaluation reads from each
   route's object (`quant/<route>/export/`, the code that writes `bfq/exprs`; `quant_all` does not request them). Then
   the benchmark workflow with the same settings
   (`snakemake -s smallrna/benchmark/benchmark.smk -d <project> benchmark_all`; [routes.md](routes.md)). Its routes
   read the workflow's temporary filtered reads, as does the evaluation (and, for biological datasets, the cutadapt
   reports; `evaluate` checks those before writing anything). After a complete run without `--notemp`, rerun with
   `--notemp --forceall`.
4. **Evaluate.** `benchmark.py evaluate --project <project>` writes `<project>/benchmark/`: `common.tsv` (every
   method's counts in one table), `isomirs.tsv` (the methods with isomiR output: their counts per read sequence, #454),
   `per_mirna.tsv` (pools: `per_sequence.tsv` and `filter_stages.tsv`), `metrics.tsv`,
   `report.md` (the quantification layer, with the DE in short) and, with `evaluate --de`, `de.md` (every test,
   normalisation arm, level and null comparison; #527).
   With `--mirgenedb GFF3` (#493; MirGeneDB's annotation of the organism, e.g. miRge3's library file
   `annotation.Libs/<species>_MirGeneDB.gff3`), every miRBase accession gets a stratum: `mirgenedb` (listed), `star`
   (listed as a star arm) or `mirbase_only`. Identical sequences count as one, in the first stratum any of them has.
   - **Biological datasets:** `detected.<stratum>`, `detected_alone.<stratum>` (detections no other route makes in
     the sample) and `reads.<stratum>` are added to the metrics, and the report lists the miRNAs the routes dispute
     most (totals at least 4-fold apart), with their stratum.
   - **Checks:** the file's MirGeneDB IDs must be the dataset organism's (`Hsa-`, `Mmu-`, `Rno-`), and the report names
     the release from its header.
   - **Null comparisons (#449):** `edger_null_called.<stratum>` and `voom_null_called.<stratum>`, the null splits'
     false calls among each stratum's tested miRNAs.
   - **The mixture series:** `linearity_error.<stratum>` and `within_1_5fold.<stratum>`.
   - **The genome-wide synthetic set:** the strata become rows of its recovery-by-stratum table.
   **Abundance strata** (#519): metrics on real data that depend on counting noise are also given per abundance
   stratum, reads per million at the project's own depth with the depth step's edges (`cpm_0-1`, `cpm_1-10`,
   `cpm_10-100`, `cpm_100+`; `abundance.py`). A stratum is the same for every route, so each route is scored over the
   same miRNAs: the mixture's and the pools' strata get bootstrap intervals and paired differences, and a report leaves
   empty strata out (a project at about 1M reads per sample has nothing scored below about 10 per million).
   - **The mixture series:** `linearity_error.<stratum>` and `within_1_5fold.<stratum>` over the miRNA-sample pairs
     every route scores, by the routes' mean predicted reads per million; `pairs.<stratum>`. `replicate_error.<stratum>`
     over the miRNA-replicate pairs every route counts, by the routes' mean reads per million in the pair;
     `replicate_pairs.<stratum>` (#543).
   - **Pools:** the equimolar pools' `within_2fold.<stratum>` and the ratiometric pools' `median_abs_error.<stratum>`
     (with the oracle's), by the oracle's mean reads per million over the runs; `sequences.<stratum>`.
   - **Biological datasets:** per pair of routes, `median_abs_log2_ratio.<stratum>` over the miRNAs both detect, by
     their mean CPM, and `both.<stratum>` (in `agreement.tsv`, and a table of its own in the report).
   Before scoring, it sets a method aside as `stopped` when its count table is missing or does not have exactly the
   project's samples (a missing sample would count as zero), or, for pools and biological datasets, when the method's
   `reference.tsv` (in `quant/<route>/`, or `benchmark/<route>/` for the benchmark's routes, #659) is missing or
   names another miRNA database or release than the dataset's
   `mirbase.release` (#407); the other methods are scored without it (#448). It stops when the project's configured
   samples differ from the benchmark's, or when no method can be scored. UNITAS, biocore 2.0 and miRge3 record their
   reference's release; `quant_reference` records it for mirflowz, TEsmall, tiny-count and biocore_htseq (`db.mirbase.release`,
   or `NA` for a `db.mirflowz.custom` reference) and nf-core/smrnaseq and biocore_miraligner (`db.mirbase.release`), with the
   SHA-256 of the count
   table it was written after, which must match the table. UNITAS and biocore 2.0 are scored from their exports, so
   their export must be no older than their object, and the object no older than that count table, the order a complete
   run writes them in; a run stopped between them leaves them out of order.
   **RNA classes and read lengths** (#504, classes.py), for every dataset kind: each evaluated route's own class
   assignment, read from the files it writes per read sequence, mapped to common classes (miRNA, miRNA of other
   species, hairpin, tRNA, rRNA, snoRNA, snRNA, misc ncRNA, piRNA, lncRNA, mRNA, intron, pseudogene, TE, low
   complexity, other, `unmapped` for a native class the mapping does not know, `unassigned`). Nothing is quantified
   again: UNITAS's `unitas.full_annotation_matrix.txt`, read with the route's own class precedence and share (#554,
   #555; unitas_ncrna.py's code, on the dump the run's reference record names), so the classes are its object's
   `class_counts.tsv`, which the reader checks, and its `no annotation` piRNA-cluster part is piRNA (UNITAS's own even
   split over a read's annotations stays in the depth series below), biocore 2.0's `<sample>/assigned.tsv.gz` (a read shared
   among its candidates by the route's own rule, so the classes are its `class_counts.tsv`, which the reader checks;
   its candidates' classes are the common ones), miRge3's `mapped.csv`, TEsmall's `.anno.rlen.info`, `.rRNA.bam` (the reads
   its rRNA filter removed) and `count_summary.txt` (structural RNA by type, totals only), tiny-count's
   `assigned_nt_len_dist.csv`, smrnaseq's and miraligner's isomiR tables, and biocore_htseq's `isomir.tsv` and, for
   human, `ncrna.tsv` (#503). The baseline is each sample's filtered reads by length, from miRge3's `mapped.csv` and
   `unmapped.csv`, which hold every filtered read, or else the filtered FASTQ; `unassigned` is the baseline minus the
   reads a route assigned (biocore_htseq: the sequences in neither of its tables). With native spike-ins the baseline
   holds the spike-in reads; every route but UNITAS and miRge3 reads the spike-in filter's reads, so those reads are its
   spike-in reads (class `other`), from the filter's alignments (#649, #651). Per route and class
   `class_states.tsv` gives `reported`, `lumped` (miRge3's `ncrna others`, TEsmall's structural RNA and gene exons),
   `totals only`, `spike-ins only (the spike-in filter's)` (`other` of a route without that class of its own, marked
   `‡` in the report), `not reported` or `not available` (a file the route writes is missing, e.g. TEsmall's rRNA BAM:
   its rRNA and unassigned reads are then not given); the report shows the median share of each sample's filtered reads per class and
   route, every row by sample and length is in `classes.tsv`. Where matplotlib is installed, two plots follow MultiQC's UNITAS section, pooled over samples as % of
   the filtered reads, with the classes grouped (miRNA, tRNA, rRNA, snoRNA, misc ncRNA with snRNA, lncRNA, mRNA, other,
   lumped, unassigned): `classes.png`, one stacked bar per route, and `class_lengths.png`, reads by length per class,
   one line per route that reports the class. Classes come from each route's own references and precedence, so their shares
   partly reflect those. A route whose files cannot be read is left out with a note; the evaluation goes on.
   On a synthetic set with decoy probe samples (#412), `class_truth.tsv` and a report table score the class
   assignment against the truth: each `P_decoy_<class>-<source>` sample adds the reads of one class to `P_control`'s
   carriers, and the share of those reads (that passed the filter) a route puts in the right class, in a coarser
   class holding it, in miRNA, elsewhere or nowhere. Routes with outputs per sequence are read again without the
   truth's carrier sequences (a route can place a carrier differently from sample to sample); TEsmall and tiny-count
   by their classes minus `P_control`'s. Right classes: tRNA for GtRNAdb and mitochondrial tRNA, rRNA, misc ncRNA for
   Y RNA, snoRNA, snRNA or misc ncRNA for `other_ncRNA` (snRNA, 7SK, 7SL, vault RNA), mRNA, and hairpin for miRNA
   precursors. The piRNA decoys are not scored for their class (#509): they are windows of piRNAclusterDB's genomic
   clusters, the database UNITAS and TEsmall use, not piRNAs; counted as miRNA they stay false. For the routes with
   outputs per sequence, the rRNA decoys are also scored by molecule (RefSeq's 18S, 5.8S, the 5.8S long form's 5' end,
   28S, reads from one nt before the 28S, 5S and the 45S pre-rRNA's spacers; Ensembl's 5S, 5.8S and mitochondrial
   rRNA), the tRNA decoys by fragment type and the Y RNA decoys by piece, from the truth's origin.
   Every metric gets a 95% bootstrap interval (#413), and so does every difference between two methods, paired
   because both are computed on the same resample. A resample draws the scoring units (truth miRNAs; the scored exact
   and shifted pool sequences) and, where there are several, the runs or samples, the ratiometric pools' runs within
   pool A and pool B, with replacement. `metrics_ci.tsv` (metric, row, value, low, high) and `differences.tsv`
   (metric, row_a, row_b, difference, low, high) are published with the metrics and listed with their SHA-256 in
   `evaluation.json`, with the resamples and seed (`--bootstrap N`, default 1000, `0` for none; `--seed`, default 1).
   `report.md` has a section with the intervals and the differences whose interval excludes 0. Some values have no
   interval: the synthetic totals `misassigned` and `unplaced`, and biological `detected_all_samples`, which a
   resample repeating a sample biases upwards. With few samples (e.g. the 6 of the GSE317995 quick run) the sample part of the interval
   is approximate.
   **Route states** (#448): every declared route is `evaluated`, `not run` (not selected with `prepare --methods`,
   recorded as `not_selected` in the project's `benchmark/dataset.yaml`; or a run not done, e.g. for resources,
   recorded by hand in `benchmark/not_run.tsv` with the columns `route` and `reason`) or `stopped` (a check above
   failed, with the check's message). `routes.tsv` and the report's Routes section list them, and the summary shows
   the state in the route's cells.
   **Counting settings** (#417): each route records the settings that decide its counting with its count table
   (`settings.tsv` in the route's folder, written by the workflow's `quant_settings` rule from the values its commands use, with
   the table's SHA-256): e.g. tiny-count's mismatches and hit normalisations, TEsmall's class order, miRge3's
   arguments and project rule, mirflowz's run configuration. The report's Routes section lists them per evaluated
   route (`fixed` ones set in the rule or script), and `settings.tsv` holds them all. A record written for another
   table stops the route; a project quantified before #417 has none ("not recorded").
   **The project's filter** (#659): `settings.tsv`'s `filter` rows and a line of the Routes section record the filter
   as the evaluation read it, each with its source: the trimming route (the filtered reads' folder), the end cuts and
   the minimum length (the filter reports), the spike-in sets (`config.yaml`) and, with sets, the spike-in quantifier
   (the production routes' settings records, otherwise `config.yaml`; [routes.md](routes.md)). A value the files do not give is
   `not found`, with the reason as its source.
   The last section of `report.md` is each method's runtime and memory (#386, `resources.py`), from the Snakemake
   benchmark files its rules write under `quant/benchmarks/` (the benchmark's routes under `benchmark/benchmarks/`,
   #659). Per method:
   - the wall time and CPU time of its quantification jobs, summed;
   - the largest job's peak memory;
   - the run's input reads per second of summed wall time.

   Reference steps built in the project, such as smrnaseq's hairpin index, are listed apart. Shared builds under
   `EXT_DIR` (the mirflowz reference, TEsmall's genome index and database, biocore_htseq's Bowtie 2 index) are not in the
   report: each records its build in its own folder, as `<reference>/benchmarks/<rule>.tsv`.
   Every job is in `resources.tsv`, which is listed in `evaluation.json`. A method run before #386, or with a step's
   file missing, is reported as not measured. `evaluate` checks the benchmark files before it writes anything.
   Snakemake rewrites a job's benchmark file whenever the job runs, so each file describes the run that made that
   job's current output. After a partial rerun a method's jobs can come from different runs, possibly on different
   machines; quantify a benchmark project from scratch to measure it in one run. The numbers depend on the machine, its storage and the cores and memory
   the run was given.
   The wall time is exact, I/O waits included. Snakemake samples memory and CPU every 30 s after a job's first 15 s,
   so short memory peaks can be missed. CPU time is a lower bound: a route that starts many short processes is
   undercounted most (mirflowz: 12 s recorded, 45 s measured with `/usr/bin/time`).

   **Differential expression** (#414, #447). One step for every dataset that declares `de:`: a ratiometric pool, the
   genome-wide synthetic dataset or a biological dataset. `evaluate` also writes the inputs to `benchmark/de/input/`:
   the counts of each row (a reference row, the pools' oracle or the synthetic truth, and each method), the library
   sizes, the design and the model (`model.tsv`: the contrast, the covariates that are numbers and the least mean
   count a row tests). A dataset can have more DE sets, each in a folder of its own, listed in
   `benchmark/de/levels.tsv`:
   - a pool or biological dataset with `de: {within: lab}` (#444): each lab's runs, in `benchmark/de/lab/<lab>/`;
   - the synthetic dataset: the same samples with the true nuisance scores as a covariate, in
     `benchmark/de/adjusted/nuisance/`.

   `de.smk` tests every set with edgeR's exact and GLM tests and limma-voom (`de.R`, in the `sartools` image), and
   `evaluate --de` adds the scores of their calls (Metrics, below):

   ```bash
   snakemake -s smallrna/benchmark/de.smk -d <project> --use-apptainer --cores 1
   python smallrna/benchmark/benchmark.py evaluate --project <project> --de
   ```

   Run `de.smk` with the same container settings as the project's `quant_all`: the repository holding `de.R` must be
   visible in the container. `de.R` fits copies of the inputs and records their MD5s, its own and that of the results
   table it writes. `evaluate --de` stops before writing anything unless that record matches the current inputs, `de.R`
   and the results table; after new counts, run `evaluate` without `--de` (it writes the current inputs), then
   `de.smk`, which also reruns after a change to `de.R`. A project prepared before its dataset declared `de:` enables
   DE by adding the dataset's `de:` to `benchmark/dataset.yaml`. The inputs changed with #447 (`model.tsv`, and the
   column `feature` in the counts and results), so a project evaluated earlier needs `evaluate` once more before
   `de.smk`. The DE files are not listed in `evaluation.json`; the report gives each set's results SHA-256.
   `evaluation.json` records which analysis made the DE metrics (`de_analysis`: `preset` or `other`, from the fits
   `evaluate --de` checked); the summary shows a synthetic or biological project's DE metrics only under `preset`.

   **The preset** (#527) for the genome-wide synthetic and the biological datasets: limma-voom is the main test, on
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
   | genome-wide synthetic | nothing (`de: {}`) | the group the designed fold changes raise against the other | the miRNAs edgeR's `filterByExpr` keeps (the preset, #527) |
   | biological | `contrast: [numerator, denominator]`, `covariates`, `within`, `null` (#449) | two of the samples' groups; samples of other groups are left out | the miRNAs edgeR's `filterByExpr` keeps (the preset, #527) |
   | mixture | nothing (`de: {}`) | the pure samples against each other, and each pair of the mixtures' fractions, the higher against the lower; each paired by subject | miRNAs with at least 10 reads on average |

   A covariate is any field of the declaration's runs (pools) or samples (biological), e.g. `lab`, `patient` or
   `mouse`; each needs a value for every run or sample of the contrast, and the design must leave residual degrees of
   freedom. Group labels and covariate values are text, whatever YAML makes of them (a dose `100` against `0`). A row
   with a single feature to test is not tested: one feature gives no common dispersion. A biological dataset prepared
   with `--lanes` has no DE: the lanes of one library are no replicates. Its calls are reported, not scored, since no
   change is known; with `within`, the report has a table for the whole contrast and one for each level.

   **Null comparisons** (#449, `de: {'null': {splits: 50, seed: 1}}`; the key quoted, since a bare `null` is YAML's null): the samples of one group split in two at random
   and tested against each other, so every call is false: the false-call rate under real variance. Each group with at
   least 4 samples gets up to `splits` distinct splits drawn from the seed (a split and its mirror are one), each a DE
   set (`benchmark/de/null/<group>-<k>/`) with pseudo-groups `x` and `y`. A split halves each stratum of the declared
   covariates and `within`, so the halves are balanced on the design; a covariate the group's samples share is left out
   of its splits, and so is a pairing covariate with a value of its own for every sample of the group (GSE196633's
   patient, whose other sample is in the other group): it would make each stratum one sample and use up the design. Per method and test, over all splits: `<test>_null_called` (the median share of tested miRNAs
   called, the report adds its range), `<test>_null_any` (the share of splits with a call) and `<test>_null_p05` (the
   share of tested p-values of at most 0.05, 5% when they are uniform); the report also lists the miRNAs called in the
   most splits. Their spread over the splits is their uncertainty, so the sample bootstrap leaves them out.

   **Differential isomiR usage** (#567, usage.py, usage.smk): for a declaration with `synthetic.usage`
   (`synthetic_hsa_genome_usage`, which runs the official routes, `unitas` and `biocore`), the DE analysis's usage
   model (#566, [differential expression](../docs/differential-expression.md)) on each route's object, scored against
   `usage.tsv`. The truth unit is the miRNA, the parent of a composition: a parent is called when de.R's parent-level
   call is significant (Simes over its tested components, BH over the parents, below 0.05); which component moved is
   not scored. `prepare` writes each sample's group to the sample table (`Sample_Group`: a mixed sample's group, `probe`
   for the probe samples), so the routes' objects carry it; a declaration without `usage` gets the sample table as
   before. With `usage`, the group names of `synthetic.groups` must be text: quote one YAML would read as a number or a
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

   **isomiR abundance** (#697): `usage.smk` also runs, per row, the DE analysis's isomir type (`de.R --type=isomir`:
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
5. **Summary.** `benchmark.py summary` reads several evaluated projects and writes one overview, a Markdown file or a
   single self-contained HTML file (no external resources), by the output's extension:

   ```bash
   python smallrna/benchmark/benchmark.py summary --projects <project> [<project> ...] --output summary.html
   ```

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

   An **Analysis overview** follows (`overview.analysis`, #527): one row per test and normalisation (`workflow`,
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
   the samples; real data only, where it is the project's depth, #519). Per project a compact table follows (#534): the
   kind's headline metrics (`summary.HEADLINE`, 3 to 5 of the section's metrics) as rows and its routes (and the oracle
   or truth, where they have values) as columns, to three significant figures; the intervals and the other metrics
   stay in each `report.md`. A metric no route of the project has is left out.
   In HTML, each section has its figure (`figures.sections`, #534) between its project rows and the compact tables,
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
   A declared route that was not evaluated shows its state, `not run` or `stopped` (#448); a metric missing from a
   project's table is an empty cell. Routes and dataset kinds carry one set of names in the tables and figures
   (`overview.ROUTE_NAMES`, `overview.KIND_NAMES`); the data keep the machine keys.
   Projects of one synthetic declaration that differ only by the seed of the draw (`prepare --synthetic-seed`, #455)
   also get a table over the seeds after their section: per key metric and route the mean and the range, and how many
   pairs of the routes with a value in every seed keep their order in every seed. Two projects with one seed stop it. The seed is read from `evaluation.json`
   (`synthetic_seed`), or from the project's `benchmark/dataset.yaml` for an earlier evaluation.
   **Findings** (#534, `--findings FILE`): curated statements of what the benchmark shows, first on the page. The file
   (YAML, `findings.py`) lists each finding's `claim`, its `evidence` (per cited value: `project`, `metric`, `route`,
   the `value` as written, and optionally a matched `depth` of the depth series), `see` and `caveat`. Each cited value is
   shown as the evaluations hold it now, with its interval; a value that moved beyond its written precision marks the
   finding stale, a project not in the summary leaves it unchecked. The file stays with its readers, outside the
   repository.
   **At matched depth** (#519): the projects with a depth series (`benchmark/depth/depth.tsv`, step 6) are shown at the
   depths of its ladder 1M, 4M and 16M and at their own depth: per evaluated route, the miRNAs detected with at least 10
   reads and the miRNA reads (medians per sample). Within a project the routes are at the same depth already; the table
   compares projects, and whether a route's gap holds at another project's depth. A series stops at the depth every
   sample reaches. Differential expression and agreement by depth stay in each `depth.md`: recall is against each
   project's own full depth, and agreement under independent thinning falls faster than on real shallow data.
   A settings variant (`prepare --set`, #417) gets a table against the project of the same dataset, samples, draw and
   reads processed run with the defaults (metrics over the routes' shared features left out): per key metric, the
   varied route's value with the defaults and with the setting, and the routes whose order with it (higher, lower or
   equal) the setting changes. Two such default projects stop it. It writes nothing into the
   projects; an output inside one stops it. New evaluations publish `evaluation.json` with checksums for the metrics
   and report. For an older evaluation, the metrics must match the complete metrics table embedded in the report.
   New evaluations coordinate readers and writers through a regular lock file in the benchmark directory. Legacy
   summaries can read the existing report and metrics from a read-only project.
   The command prints the canonical summary path to open, including when its directory is a symlink.
   Rerun `evaluate` on the existing outputs if the pair is incomplete or inconsistent. `reads processed` is the reads
   the evaluated run filtered: each sample's input to the first cutadapt pass, from the JSON report the run wrote
   (`filter/cutadapt_stages/<sample>.adapter.json`, kept with `--notemp`), summed over the samples. `evaluate` reads
   them and records the total in `evaluation.json`, so a later rerun without a new evaluation does not change it. It is
   empty when a sample had no report (another filter route, or the reports were removed) and for evaluations published
   before the total was recorded; `samples.tsv` keeps the reads copied (`--reads`) or declared at preparation.
6. **Depth.** `benchmark.py depth` (#409) gives the sequencing-depth (saturation) curves of an evaluated biological
   or mixture project, from its tables, without running the workflow again:

   ```bash
   python smallrna/benchmark/benchmark.py depth --project <project> [--output <dir>] [--depths 500k,1M,2M,4M,8M,16M,32M] [--seed 1] [--cpm 0.1] [--per-million mirna|filtered] [--plot] [--classes [--jobs N]]
   ```

   Each method's common table (and isomiR output) is thinned binomially to each depth: every read is kept with
   probability depth / the sample's sequenced reads (the first cutadapt pass's input, from the reports kept with
   `--notemp`), the same draw for every method. For detection this equals subsampling the reads when a read counts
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
     count as miRNA too (#648); the added spike-in and contaminant references count as `other`. Per class and depth (`depth_classes.tsv`, a section of `depth.md`): reads, share of the reads (unassigned
     included), features with at least 1 and 10 reads and at `--cpm` per million of the sample's reads or more,
     `full_cpm_seen` as for miRNAs, features with at least 10 in every sample, and the depth at which features reach
     90% and 95% of their full-depth value, for both definitions. With `--plot`,
     `depth_classes.png`. The matrices are large at depth (about 5 GB per sample at 75M reads); `--jobs` reads that
     many samples at a time, each in its own process.
   - **Differential expression by depth** (#414), for a dataset that declares `de:`. The evaluation's DE sets (the
     contrast, each level of `within`, the null comparisons of #449) are tested on each depth's thinned tables (the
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
   - **A mixture** (#451, #488): its own DE sets and library sizes (reads on miRNAs with an accession). The pure
     samples are scored as above, against the full depth's calls. The contrasts between fractions are scored against
     each route's expected changes, which come from its unthinned pure samples and content ratios and are the same at
     every depth, with the evaluation's metrics: `called`, `called_shared`, `wrong_direction`, `fc_bias` and
     `unchanged_called`, set `between`. `scored` counts the miRNAs a route expects at least 2-fold apart and still
     tests, since `called` is a share of those.

   It writes to `--output`, or `benchmark/depth/` in the project; it changes nothing else there.
7. **Depth imbalance.** `benchmark.py imbalance` (#488) is a stress test of the normalisation arms for an evaluated
   biological or mixture project that declares `de:`, without running the workflow again. It thins each DE set's samples
   unevenly from the count tables, binomially as `depth` does, and tests the sets again with de.R:

   ```bash
   python smallrna/benchmark/benchmark.py imbalance --project <project> [--output <dir>] [--ratios 1.5,4] [--arms workflow,fixed,tmmwsp] [--seed 1]
   snakemake -s <repo>/smallrna/benchmark/de.smk -d <output> --config de=de --use-apptainer --cores 16
   python smallrna/benchmark/benchmark.py imbalance --project <project> [--output <dir>] [--ratios 1.5,4] [--arms workflow,fixed,tmmwsp] [--seed 1] --de
   ```

   - **Designs** per set (the contrast, each level of `within`, the #449 null splits), at each ratio r:
     - `independent-<r>`: half the samples of each group, a seeded draw, thinned to 1/r.
     - `tied-<r>`: the set's second group only (the contrast's denominator, a split's `y`) thinned to 1/r, so a
       contrast is tested with the imbalance in one direction.
     - `none`: unthinned.
   - **Arms:**
     - `workflow`: every miRNA read the route reported, the evaluation's library size.
     - `fixed`: the sample's filtered reads times its thinning fraction.
     - `tmm`: edgeR's TMM factors on the workflow's.
     - `rle` and `tmmwsp` (#527): edgeR's RLE (median of ratios) and TMMwsp factors on the workflow's.

     `--arms` picks them (default `workflow,fixed,tmmwsp`; every arm multiplies the fits). `--ratios none` runs the `none`
     design alone, so `--ratios none --arms workflow,fixed,tmm,rle,tmmwsp` gives each arm's false calls on the real
     null comparisons, unthinned (#527). Inputs go to `de/<design>_<arm>/<set>/`. `none` in the `workflow` arm equals the evaluation's inputs.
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

## Datasets

Declarations live in `datasets/`.

**Synthetic** (`kind: synthetic`): miRNAs with reads per sample (`mirnas`), miRNAs drawn from those annotated on the
reference (`random_mirnas`), isomiRs (`isomirs`: `3p_trim_1`, `3p_add_A`, `5p_trim_1`) and random reads; reads are
generated from a fixed seed with the kit's adapter (and `umi` random nucleotides at each end for kits that use them),
so the workflow's own filtering runs as usual. Not stored. This is the quick check on a reduced reference
(`synthetic_mmu_chr19`).

**Genome-wide synthetic** (`kind: synthetic`, `synthetic.mode: genome`, #412; `synthetic_hsa_genome`): reads of known
origin on the full human references, generated by `synthetic_genome.py` from the miRBase 23.1 mature, hairpin and GFF
files the declaration fills into `EXT_DIR/<data>/mirbase/23.1/` (`benchmark.py fill`, once).
- **miRNAs:** 500 annotated miRNAs. Accessions with the same mature sequence count as one, named by their first
  accession sorted, as the evaluation collapses them. Pairs one substitution apart are taken first (at 100:1 either
  way, or with the partner left out). Each is a family of its own: its other near-identical relatives are absent and
  related to no other chosen miRNA, so a read on a relative has one source; in large families such as miR-548 most
  pairs are therefore left out. Then matures at several loci, then the rest at random, both without near-identical
  relatives.
- **Abundances:** by rank, a Zipf curve (top 10 about 60% of the reads, as in plasma) and a low tail of 1–50 reads per
  million.
- **Mixed samples:** 6 + 6 in two groups, with about 1M reads each. log2 μ = log2 base + log2 fold change × group
  (sparse: 15% of the miRNAs, some near-identical and multi-locus) + loading × nuisance (a factor correlated 0.3 with the
  group, shared by miRNAs of one miRBase cluster). Counts are negative binomial with dispersion 0.05 + 2 / expected count.
- **Reads of a miRNA:** canonical (about 70%), 3' trimmed by 1–2 nt, 3' extended by 1–2 hairpin bases, a non-templated
  3' tail (A, U, AA, UU or AAA: adenylation and uridylation, #509; declared 0.14 of the reads, the mean of cell, plasma
  and tissue libraries, and about 0.10 drawn, since a miRNA whose hairpin continues with a tail's first base does not get
  that tail and its share goes to its other classes), or the 5' end moved by one. An isomiR that would equal another mature, or a read of any of these
  classes that another miRNA's loci could give, is not generated; nor is a tail whose first base any of the miRNA's
  hairpins has next. Each class has its probe samples.
- **Differential usage** (#567, `synthetic.usage`, `synthetic_genome.Usage`; optional, declared by the
  `synthetic_hsa_genome_usage` scenario): in the mixed samples each drawn truth miRNA splits its reads in a sample by
  shares of the sample's own, drawn from a Dirichlet around the miRNA's shares in the sample's group with a precision
  alpha_i of the miRNA's own (sample-to-sample variation of the shares beyond multinomial sampling): `alpha` x
  exp(`alpha_sd_log` x z_i), z_i standard normal, so lognormal over the miRNAs with median `alpha` (default 300) and log
  SD `alpha_sd_log` (default 0, one precision for all). Measured in public datasets, the median is about 300 in cell
  lines and about 30 in plasma, and the log SD about 1.1 and 0.8. The first group's shares are those the miRNA drew. A
  share `fraction` of the miRNAs, drawn independently of the group design's changes, change their usage: one class
  other than the largest, with a share of at least `min_share` (default 0.05), has its odds multiplied by exp(delta) in
  the second group, delta one of `log_odds` (natural log odds ratios above 0 and at most 20) with a random sign, and the
  shares are renormalised; a positive delta raises it in the second group, as a positive log2 fold change raises a
  miRNA. That class is the one changed directly: the other classes keep their ratios to one another, but their shares
  change too, through the renormalisation (a class of 0.80 beside a changed one of 0.15 falls when that one rises), so
  the usage change is the miRNA's, its parent, and `class` names its directly changed component. The miRNAs are taken
  in random order, passing over those without such a class; too few with one stop `prepare`. So the miRNAs fall into
  four categories: neither change, abundance only, usage only, both. `fraction` and `log_odds` are required, and the
  values are checked when the declaration loads; a precision above 1e300, or one that gives a class of either group a
  Dirichlet concentration below the smallest normal float, and a change that leaves a class without a positive share
  stop `prepare` before any share is drawn. `usage.tsv` and `usage` (the usage step's folder) are names the benchmark
  writes only with `usage`, so an input list of a declaration with `usage` may not take them; `usage_scores.tsv`, an
  evaluation file every evaluation publishes or removes, is reserved in every declaration, as the other evaluation files.
  The design, the precisions (z_i, drawn for every miRNA whatever `alpha_sd_log`) and the per-sample shares draw from
  three streams of their own, so a scenario that changes `alpha` or `alpha_sd_log` keeps the usage design, and with
  `usage` the miRNAs, abundances, fold changes, counts (each miRNA's total in each mixed sample), isomiR reads, random
  reads, decoys and look-alikes (their FASTQ records too), the extra site miRNAs of `edited` (which keep fixed shares),
  and every sample but the mixed ones are as without it; the drawn truth miRNAs' class splits in the mixed samples
  change, and with them their reads' errors, qualities and UMIs, the random reads' qualities and UMIs, and which
  canonical reads of site miRNAs are edited. Without `usage` the draw is the one before #567. The truth is
  `usage.tsv`; the usage step (Steps, Differential isomiR usage) scores the DE module's usage models (#566) on it.
  With `usage`, each group name is a `Sample_Group` value: letters, digits, `.`, `_` or `-`, and not `probe`.
- **Sequencing errors:** substitutions at 0.1% per base and 2% at the first base, with binned NextSeq qualities, low on
  the substituted bases; a few random reads.
- **Probe samples:** one canonical carrier set of miRNAs outside the truth, plus one read class of truth miRNAs (each
  isomiR class, or canonical reads with at least one error), two replicates each; and a carrier-only control.
- **Decoys** (#412 PR 2, `synthetic.decoys`, decoys.py): reads of other RNA classes, from a random stream of their own
  after the miRNA reads, so those stay the same with or without decoys. Each class and source is a unit:
  - **rRNA:** RefSeq 18S, 28S, 5.8S, 5S, the 5′ end of the 5.8S long form (from 5–7 nt before the 5.8S) and reads
    from one nt before the 28S start (both cut from the 45S), and the 45S spacers; Ensembl mitochondrial 12S/16S and
    5S/5.8S genes.
  - **tRF-1** (`tRNA-trailer`, #509): pre-tRNA 3′ trailers, from the gene's end through its terminator's T run
    (reads stop within the T run). `fill` cuts them from the reference genome (`trna_trailers.genome`, relative to
    EXT_DIR, with its `.fai`) after each GtRNAdb gene of the `gtrnadb` source, and keeps the file only when its
    checksum is the declared `sha256`; trailers without a terminator within 60 nt are left out. Scored as tRNA.
  - **tRNA:** GtRNAdb mature tRNAs, and Ensembl mitochondrial tRNAs, both with CCA added. Fragments are 3′-tRFs ending
    in the CCA, i-tRFs, 5′-tRFs and 5′ and 3′ halves; a share (`modification`) of the reads of fragments covering m1A58
    or m1G9 carry a mismatch there (m1A58 where a fragment covers both, the common read-through).
  - **Ensembl:** Y RNA (3′-region pieces of 22–27 nt ending a few nt before the annotated end, 5′ ends, internal
    pieces), snoRNA and scaRNA, other ncRNA (snRNA, 7SK, 7SL, vault RNA; functional genes, no pseudogenes), and mRNA.
  - **piRNA:** piRNAclusterDB clusters, 24–32 nt with a 5′ U bias.
  - **Precursor:** miRBase hairpin loops and flanks outside the matures.

  The sources are filled with checksums into `<data>/decoys/`.
- **Near look-alikes** (#550, `synthetic.lookalikes`, decoys.LookAlikes): the windows of the decoy sources' tRNAs (with
  the trailers), rRNAs, Y RNAs, snoRNAs and other ncRNAs that a substitution- or tail-tolerant route could count as a
  miRBase mature, found by a scan (`decoys.scan`): one substitution from the mature (`substitutions`), or the mature, up
  to two bases its hairpin has next (`templated`) and one to three other bases (`tail`); no read a miRNA could give. A
  unit per class (`<class>-lookalike`), reads in the mixed samples (`load`, per read of the miRNA library; `group`, its
  log2 change between the groups) and a probe sample per unit (`P_decoy_<class>-lookalike_<replicate>`), with tRNA
  modification mismatches as the decoys (a modified window resembles what its own sequence resembles, possibly none);
  from a stream of their own after every other draw, the probe samples from another, so a scenario's mixed samples
  leave them as they are. The windows and the matures they resemble are in `lookalikes.tsv`. Scored as
  `decoy_as_mirna_<class>-lookalike` and `lookalike_as_mirna` (not in `decoy_as_mirna`; both sum the signed,
  control-subtracted reads), by the MirGeneDB stratum of the miRNA the reads land on (`--mirgenedb`), and with DE fits as
  `<test>_lookalike_calls`, the share of the resembled matures, unchanged by design, that a test calls (also without
  probe samples, `--no-probes`): the matures of the windows whose reads the mixed samples' truth holds, the same for
  every route; a target a route reports no fit for is not called. The control-subtracted reads cover every miRNA a
  method counts in the unit's samples or in the control; a unit whose probe samples hold no look-alike read is left
  out of the pooled scores.
- **Edited reads** (#550, `synthetic.edited`): A-to-I sites from a table beside the declaration (`sites`; mature,
  its sequence, the position on it, sources), each an A of the mature; on a release whose mature is missing or
  differs, or whose mature is shorter than the minimum read length, the site is left out; no decoy or look-alike read,
  window or error, is an edited read. A share (`share`, with `group` its log2 change
  between the groups) of a site miRNA's canonical reads without errors is read with G at the site, in place, from a
  stream of their own (truth class `edited`, its miRNA's). Site miRNAs the draw leaves out join as extra truth miRNAs
  without a designed change (abundance drawn from the truth miRNAs' of at least 20 per million, scaled by each sample's
  composition as the unchanged miRNAs are; their reads after the others); `P_edited_<replicate>` holds the edited reads of up to `probes.probe.mirnas` site miRNAs. Scored as the probe
  class `edited` (recovery and `misplaced`), the isomiR class `edited` (`isomir_recovered_edited`, and in
  `isomir_recovered`; a read that is also a sequencing error's keeps both classes' true reads, and what a route reports
  for it is shared between them), and with DE fits as `<test>_edited_calls` (the site miRNAs with reads in the mixed
  samples' truth). The sites and their state are in
  `edited_sites.tsv`; the site table must not take the name of a file the benchmark writes (e.g. `truth.tsv`).

**Scenarios** (#453): a declaration can extend another of the same folder (`extends: <file>`) and change some of its
values (mappings are merged key by key, anything else replaced; one level only, with a name of its own). A scenario
keeps only its changes, so a later edit of its base (a new route, another release) applies to it too; it may change
the design (`synthetic.structure`, `synthetic.usage`, `de`, `methods`), not the dataset or its references (`kind`,
`organism`, `libprepkit`, `data`, `mirbase`, `synthetic.mode`, `synthetic.decoys`). The generator draws the group
design, the isomiR design and read errors, the usage design and per-sample shares, and the probe samples from streams
of their own, so a scenario keeps its base set's miRNAs, abundances, nuisance loadings, isomiR reads and probe samples
at the same seed; only the mixed samples' counts, or with `usage` their class splits, follow its design. The
genome-wide synthetic set has three, with the same seed, data folder, decoys and probe samples:
- `synthetic_hsa_genome_null`: no miRNA designed to change (`structure.group.fraction: 0`), so every DE call is false:
  each route's, test's and normalisation arm's false-call rate under the generator's variance alone;
- `synthetic_hsa_genome_unbalanced`: every change goes up (1.5-, 2- or 4-fold), and the 5 most abundant miRNAs (about
  half the miRNA reads) always change (`structure.group.abundant: 5`, which makes the most abundant miRNAs change
  first; without it the draws are the base set's). The composition shifts, so library sizes made of all miRNA reads move
  the unchanged miRNAs the other way; `false_calls_against` counts the calls that makes, and the normalisation arms
  show how much `fixed` and the factor arms (`tmm`, `rle`, `tmmwsp`) remove.
  - **Fragments:** each unit draws a fixed catalogue of fragments with lognormal weights.
  - **Parts per read** (#509): tRNA fragment types, rRNA molecules, Y RNA and snoRNA pieces and the other ncRNA's gene
    families (U1 with its variant genes, U2, U4, U5, U6, U11/U12, 7SK, 7SL, vault) have shares of the
    unit's reads (`decoys.PARTS`, a middle mix of cell, plasma and tissue libraries; `parts` overrides them per unit).
    The catalogue is drawn part by part and each part's weights scaled to its share, so the shares hold for reads
    rather than for distinct fragments.
  - **No look-alikes:** a fragment sharing 18 nt with a miRBase hairpin, or a shorter one lying inside one, is drawn
    again, so these decoys measure reads unrelated to miRBase.
  - **Mixed samples:** `load` gives decoy reads per read of the sample's library size (#509: not per miRNA read after
    the design, which no other-class fragment follows), rising with the nuisance factor (`nuisance`).
  - **Probe samples:** each unit has its own (`P_decoy_<unit>_<n>`, kind `decoy`), with the carrier.
  - **miRBase matures inside other-class molecules** (e.g. tRNA- and rRNA-derived entries) are probed from both sides:
    their canonical reads (`P_embedded_<class>_<n>`), and fragments of the host molecules that cover at least half of
    such a mature without being a read any miRNA could give (`P_overlap_<class>_<n>`, kind `overlap`).
- `synthetic_hsa_genome_usage` (#567): the base set's abundance design with differential usage (`synthetic.usage`):
  15% of the miRNAs change one class's odds by a log odds ratio of 0.7, 1.1 or 1.6 (about 2-, 3- and 5-fold) either
  way, and every miRNA's shares vary between samples with a precision of its own (median 300, log SD 1.0); `usage.tsv`
  has the truth. It runs the official routes only (`methods: [unitas, biocore]`), whose objects the usage step tests.

`prepare` writes:
- the reads;
- `truth.tsv`: per sample, class and read sequence, with its number of substitutions, its `source` and, for decoys,
  its `origin` (molecule and fragment type);
- `samples.tsv`: each sample's kind, group, probe class and true factor scores;
- `mirnas.tsv`: each miRNA's abundance, fold change, nuisance loading, dispersion, cluster, loci, near-identical
  partners, probe classes, and the other-class molecules it lies `inside`;
- with `usage` (#567), `usage.tsv`: a row per drawn truth miRNA (not the extra site miRNAs of `edited`), sorted by name:
  `mature_id`, `mature_name`, `log2fc` (the abundance change, as in `mirnas.tsv`), `usage` (1 when its usage changes),
  `category` (`neither`, `abundance`, `usage` or `both`), `class` (k*, the directly changed class; empty without a
  change) and `log_odds` (delta, signed; 0 without a change), `alpha` (the miRNA's precision alpha_i), `group_a` and
  `group_b` (the first and second declared group), and `share_a_<class>` and `share_b_<class>`, the mean share of
  each read class in each group (0 for a class the miRNA does not have; the per-sample shares are not written, the
  truth's counts per class show their draw).
  A site miRNA's canonical share includes its reads `truth.tsv` labels `edited`, which are taken from its canonical
  reads after the split.

The project uses the standard references (no `db.mirflowz.custom`). `--reads N` sets the mean reads of a mixed sample.

**Synthetic RNA pools** (`kind: pool`), from Giraldez et al. 2018 (*Nat Biotechnol* 36:746, doi:10.1038/nbt.4183),
one declaration per pool and kit, as a project has one kit:

| Declaration | Pool | Runs |
|---|---|---|
| `giraldez2018_equimolar_truseq` | 1,152 RNAs at equal amounts (GEO GSE94584) | 3 TruSeq runs, three labs |
| `giraldez2018_equimolar_nextflex` | same | 4 NEXTflex (4N) runs, one lab |
| `giraldez2018_ratiometric_truseq` | pools A and B, 334 RNAs at designed ratios from 1:10 to 10:1 (GEO GSE94585) | 2 A + 2 B per lab, two labs |
| `giraldez2018_ratiometric_nextflex` | same | 2 A + 2 B, one lab |

Each names the runs (ENA FASTQ with MD5), the composition table from the study's code
([rspengle/CrossU01_exRNA_Manuscript2017](https://github.com/rspengle/CrossU01_exRNA_Manuscript2017), MIT, at a fixed
commit) and the miRBase mature sequences, with SHA-256. `benchmark.py fill` downloads them once into
`EXT_DIR/<data>/` (each download to its own temporary file, renamed after the checksum matches, so fills of
declarations sharing a folder can run at the same time); it is the only step that writes to `EXT_DIR`:

```bash
python smallrna/benchmark/benchmark.py fill --dataset smallrna/benchmark/datasets/giraldez2018_equimolar_truseq.yaml \
    --ext-dir "$EXT_DIR"
```

`prepare` links the runs into the project, or copies the first `--reads N` reads of each for a quick run, or with
`--fraction F` the first F of each run's declared reads: the same total can be had either way, but `--reads` gives every
run the same depth, while `--fraction` keeps the depths the runs have relative to each other, which the normalisation
in differential expression is there to handle. `--methods`
picks a subset of the declared methods (mirflowz and TEsmall on human need the full human reference), and, for a
biological dataset, `--per-group N` the first N samples of each group in declared order; for a synthetic dataset,
`--synthetic-seed N` another draw of the same declaration (#455: the miRNAs chosen, their abundances and changes, the
counts and, for the genome-wide set, the decoys), each seed a project of its own, recorded in its
`benchmark/dataset.yaml` and in `evaluation.json`, and for the genome-wide set `--no-probes` the mixed samples alone,
without the probe, decoy, overlap and control samples (`no_probes: true` in the project's `benchmark/dataset.yaml`).
The mixed samples' reads and truth are the ones the same seed gives with them. Their metrics are the same for a route
that counts each sample on its own; a route with a rule over the whole project can differ on rare miRNAs (miRge3
keeps a miRNA with two exact reads anywhere in the project, and a probe sample can supply one of them). The project
has no `probe_*`, decoy or overlap metrics, its report says so, and the summary still groups it with the other seeds
of its declaration. It is
for further seeds and scenarios, where the probe samples (most of a project's samples, a few percent of its reads)
would test the same read handling again. `--set quant.ROUTE.SETTING=VALUE` (repeatable) a settings variant
(#417): a route setting of `smallrna.config` or `benchmark.config` changed for the project (in `config.yaml` for
UNITAS, `benchmark/config.yaml` for the others), for a route it runs, not to its default. The
variant is recorded as `variant` in `benchmark/dataset.yaml` and named in the report; run it with only the varied route
(`--methods`) and compare it with the project run with the defaults in `summary`. #417's variants: tiny-count
`mismatch` 1 and `normalize_by_genomic_hits` false, TEsmall's own class `order`
(`structural_RNA,miRNA,hairpin,exon,TE,intron,piRNA_cluster`), biocore_miraligner's `ties` `best` (#524). miRge3's `--crThreshold` is no variant: the scored
table is rebuilt from miRge3's alignments (exact and isomiR reads of miRNAs with 2 exact reads in the project), which
the threshold does not reach; mirflowz's multimapper handling is not configurable. `evaluate` scores a variant only when
its route's settings record (`settings.tsv` in the route's folder) has the setting at the variant's value. Every declaration but `synthetic_hsa_genome_usage` (the two official routes) lists the
nine routes (#448; biocore 2.0 since [#643](https://github.com/gcfntnu/gcf-workflows/issues/643)); the ones left out at `prepare` are `not run` in the evaluation. Run `quant_all` with
`--notemp`: the oracle count reads the workflow's filtered reads, those of the project's filter route (`filter/cutadapt/`
with the kit default; the spike-in prefilter's when the project's `filter.spikein.ref` lists sets removed by Bowtie,
although the trimmed reads it starts from remain; the trimmed reads with native spike-ins, which UNITAS and miRge3
read), and the filter-route count reads those after each of the route's passes. Reads left by two trimming routes stop
`evaluate`.

The genome-wide synthetic set is drawn at the filter's minimum read length (#500): the declaration's
`config.filter.trim.cutadapt.minimum_length`, otherwise its kit's in `libprep.config` (the set runs the cutadapt route).
No read of the truth, of the reads another miRNA's loci could give, of the decoys or of the random reads is shorter. `prepare` records the
minimum as `synthetic.min_length` in the project's `benchmark/dataset.yaml`; a declaration cannot set it. That record
is the length the truth was drawn at, not the one a later run filters at. A project drawn at 15 nt and run with the
filter at 16 keeps 15-nt reads in its truth that no route sees (3′ ends shortened and 5′ ends moved on 16- and 17-nt
miRNAs); they count as not recovered for every route alike. A project drawn at 16 has none. Projects prepared before
#500 have no `min_length` and were drawn at 15; `summary` reads them so and groups their seeds with draws recorded at 15.
At the same minimum and seed the draw is the same as before #500. `prepare` of this set reads the kit with configmaker,
as the workflow does, so it runs in an environment that has it (the workflow's own, or the repository's `.dev/ci`).

**Runs from SRA instead of ENA.** ENA serves a client one slow connection and may cut or refuse transfers (`fill`
resumes a cut one). NCBI's copy of the Sequence Read Archive on AWS takes many requests at once:

```bash
python smallrna/benchmark/benchmark.py fill --dataset <declaration> --ext-dir "$EXT_DIR" --source sra \
    --fasterq-dump "apptainer exec --contain --bind $EXT_DIR docker://quay.io/biocontainers/sra-tools:3.2.1--h4304569_1 fasterq-dump"
```

- **What a run needs:** `sra: {md5: ..., bytes: ...}` in its entry, the SRA file's checksum and size from NCBI's
  locator (`https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=<run>`: the file of type `sra` named as the run).
  A run without it stops the fill; runs already in place are skipped, whatever their source.
- **What happens:** the SRA file is downloaded in parts (`--connections` at a time, `--jobs` runs at a time),
  checked against its MD5, converted with `fasterq-dump` (`--fasterq-dump`: the command; sra-tools 3.2.1, as 3.4.1's
  image crashes) and written as `fastq/<run>.fastq.gz`, with `fastq/<run>.sra.json` recording the source, the
  checksums and the tool version.
- **How it is checked:** the reads are those of ENA's file in the same order, with other read names, so the file's
  bytes and MD5 differ from the declared ENA `md5`. The check is the number of reads (`reads`) and, when the run
  declares it, `content_md5`: the MD5 over the sequence and quality lines, which is the same for a file from either
  archive (`fill.file_content` computes it for a file in place). A fill without a declared `content_md5` prints the
  value to declare.
- **Limits:** single-end runs only. `prepare` cannot check a declared lane against read names from SRA and says so.

**Another miRBase release** (#431). A declaration lists other releases under `mirbase_releases`, each with `url` and
`sha256` (and `hairpin` and `gff` for the genome-wide synthetic set); the human declarations list miRBase 22.
- `fill --mirbase-release 22` fetches that release's files into `EXT_DIR/<data>/mirbase/22/`.
- `prepare --mirbase-release 22` makes the project use it. The truth, the names and the release check come from it, and
  the project's `db.mirbase.release` is set to it for every method; `prepare` always sets the declaration's release.
- Every method's reference must then be built from that release:
  - UNITAS and miRge3 need a dump and a library built from it (`db.unitas.release`, `db.mirge3.release`). UNITAS stops at
    its reference check before counting; miRge3 records its library's release, and `evaluate` stops on a mismatch after
    quantification;
  - nf-core/smrnaseq and biocore_miraligner build theirs from gcfdb's miRBase files;
  - the genome routes need a genome reference for that release's assembly (#431).
- Evaluate each release in its own project, and compare across releases only where the miRNA set does not matter.

**Biological samples** (`kind: biological`): runs and metadata, no known composition, so the methods are compared with
each other, and agreement is not accuracy. A declaration lists `samples`, each with its `group` and `runs` (with `lane`
when known; `prepare` checks it against the read names), and the miRBase release for names and accessions. A sample's
runs are merged by the workflow (`R1` lists them comma-separated); `prepare --lanes` makes each run its own sample
(`<sample>_L<lane>`, so one run per lane and sample) for the lane-replicate metric. Run IDs must be unique and lanes
whole numbers; a lane is checked against the first 1,000 read names when they carry it.

| Declaration | Samples | Runs |
|---|---|---|
| `gse317995_nextflex_v4` | human plasma, NEXTflex v4 (GEO GSE317995): all 30 samples, 10 in each of three groups (#448); `prepare --per-group 2` takes the two lowest-numbered of each, the quick run | 4 per sample: the 4 lanes of one NextSeq 500 run |
| `gse77989_hct116_knockouts` | HCT116 cells, TruSeq Small RNA (GEO GSE77989, Kim et al. 2016): parental cells (3), DROSHA (2), XPO5 (2) and DICER (2) knockouts, in two sets of libraries | 1 per sample (MiSeq) |
| `gse271895_nextflex_v4_lps` | human fibroblasts, NEXTflex v4 (GEO GSE271895, McLaurin et al. 2025): a scenario of `gse271895_nextflex_v4` grouped by drug, LPS (11) against DMSO (12) with the siRNA arm as a covariate and per arm (`within: sirna`), and null splits; the 55,677-read library is left out (#414) | 1 per sample (NextSeq 2000) |
| `gse271895_nextflex_v4` | human fibroblasts, NEXTflex v4 (GEO GSE271895): control, two coilin and the WRAP53 siRNAs, each with DMSO or LPS, in triplicate (24); the base of `gse271895_nextflex_v4_lps`; `prepare --per-group 1` takes one library per group | 1 per sample (NextSeq 2000) |
| `gse168416_nextflex_v3` | human colorectal cancer cell line DiFi, NEXTflex v3 (GEO GSE168416, Zhang et al. 2021): cells and three extracellular fractions (sEV-P, exomeres, supermeres), 3 each; `prepare --per-group 1` takes one library per fraction | 1 per sample (NovaSeq 6000) |
| `gse196633_truseq` | human lung adenocarcinoma and adjacent normal tissue of 10 patients, paired, TruSeq Small RNA (GEO GSE196633): tumour against normal with the patient as a covariate, and null splits; `prepare --per-group 3` takes the first three patients | 1 per sample (HiSeq 2500) |

A biological dataset with knockout cells declares `knockout:` (#452): the `control` group, the knockout whose
surviving miRNAs are listed (`survival`), and optionally `within`, a field of the samples that pairs each knockout sample
with the controls of its own level. GSE77989 has `within: set`: the DROSHA knockout was sequenced with two parental
libraries (set 1), the XPO5 and DICER knockouts with one (set 2). Its knockout clones are 2 libraries each, shallow, from
one cell line after gel selection; XPO5 knockout lowers miRNAs only partly, so it is reported but not used for the list.

`knockout.expected` (#478) names a list of the miRNAs made without DROSHA, a file next to the declaration that `prepare`
copies into the project's `benchmark/`. GSE77989's `knockout_expected_hsa.tsv` is written by `knockout_expected.py` from
two sources, each recorded in its header:
- **Kim et al. 2016, Fig. 3B:** the study's own list of the miRNAs its DROSHA knockout keeps, among the 200 most
  abundant: the 5' capped miR-320a-3p, miR-320b-3p, miR-484 (miRBase's hsa-miR-484-5p), miR-7706-3p and miR-3615-3p,
  and the mirtron miR-877-5p. Its miR-1254-5p, from an Alu element, is not in miRBase 23.1.
- **mirtronDB version 2:** every miRBase mature that lies exactly inside one of its 607 human mirtron precursors (469
  matures), with the PubMed IDs of the papers behind them. Most are predictions from small RNA data, not tested in
  these cells.

With `other_rna` declared, the flagged miRNAs (inside another RNA class) are expected too.

A biological dataset may declare `other_rna:` (#415), the sources of molecules of other RNA classes: `refseq_rrna`,
`gtrnadb` and `ensembl_ncrna`, each with url and sha256, the same files as the synthetic decoys, filled into
`<data>/other_rna/`. Its miRBase entries whose mature lies inside such a molecule (rRNA, tRNA, Y RNA, snoRNA,
other ncRNA) are flagged (`other_rna.tsv`, with the fewest `differences`): exactly, or for a named functional gene with
one difference (a mismatch or a base past the molecule's end, such as a tRNA's added CCA) at 18-19 nt or two from 20 nt,
since miRBase holds such fragments with an error or a modification read through. Pseudogenes and generic loci count only
exactly: they overlap repeats that give whole miRBase families. A fragment that overlaps a mature only partly is not
flagged. The report and
metrics.tsv then give, per method:
- `flagged_reads`: the median share of its miRNA reads on flagged entries;
- `flagged_detected` and `detected_unflagged`: the median detected miRNAs among the flagged and without them, so
  `detected` can be compared without the inflation (#385); only `detected_unflagged` has an interval;
- `read_in_other_class`: the share of its miRNA reads (isomiR output, #454) whose read sequence lies exactly inside
  another class's molecule.

Both the flag and `read_in_other_class` are lower bounds: they cover five classes (no mRNA, introns or repeats), and
`read_in_other_class` takes exact matches only, so a read with a non-templated end or a sequencing error does not match.

With knockouts, `knockout.tsv` names each tested miRNA's other class, and `knockout_surviving_flagged` counts the
surviving miRNAs that are flagged. Two of the human biological declarations have `other_rna`: `gse317995_nextflex_v4` and `gse77989_hct116_knockouts`.

GSE317995 and GSE271895 are the NEXTflex v4 datasets declared here. GSE317995's four lanes per sample sequence the same library, so they replicate sequencing
only; library-preparation reproducibility needs separate libraries of one sample (e.g. the Giraldez 2018 plasma pool
made in several labs). `blockers: [blood miRNA]` is inferred, not recorded: miR-486-5p and miR-451a are nearly absent.

**Tissue mixtures** (`kind: mixture`, #451): biological runs of a known structure. Total RNA of two tissues
(`mixture: {components: [first, second]}`) of each subject is mixed at known fractions. A declaration lists `samples`
as a biological one does, each with:
- `subject`: the animal or donor whose two tissues were mixed;
- `fraction`: the share of the second tissue in the total RNA, from 0 to 1; 0 and 1 are the subject's pure samples;
- `replicate` (optional, from 2): a further library of the same subject and fraction, a technical replicate.

A subject's series is its two pure samples and its mixtures. A sample of a subject without both pure samples, such as
a pool of several subjects' RNA, is outside the series and not scored. The composition of no sample is known, but each
mixture is the weighted sum of its subject's pure samples, so every method is scored against its own counts (Metrics,
below). The project is prepared and quantified as a biological one, without `--lanes` and without `--notemp`: the
evaluation reads only the count tables.

| Declaration | Samples | Runs |
|---|---|---|
| `srp697344_liver_spleen_nebnext` | mouse liver and spleen of five mice, each at 0, 20, 40, 60, 80 and 100% spleen, with a technical replicate at each fraction that has spleen and a pool of the five livers; NEBNext (SRA SRP697344; Aparicio-Puerta et al., bioRxiv 2026, doi:10.64898/2026.05.08.723923, a preprint) | 36, one per library, 17–40M reads |

The study's own truth table is not used: it is derived from one tool's counts and would favour methods that count
like it. The authors note pancreas RNA in mouse 3; the report gives the error per subject, so an outlying subject
shows.

## Methods

`adapters.py` turns each method's native output into the common table: method, sample, the method's miRNA name, the
miRBase accession and the count (canonical reads and isomiRs together). Matching is by accession, because the methods
name miRNAs differently: UNITAS and biocore 2.0 are read from their objects' exported tables (`export/mir_counts.tsv`,
the object's default count of templated reads with 3' tails; `export/mir_features.tsv`, each mature feature's miRBase
accession; UNITAS's feature IDs have no species prefix), so both are scored on what a project delivers, not on the
tools' own tables; their arm features (reads on a hairpin arm without a mature) have no accession. miRge3 (the workflow's own `miR.Counts.csv`, built from
miRge3's `mapped.csv` with the project-level exact-read rule, #349) reports merge groups (`name1/name2`, counted on the
first member), mirflowz names miRNAs after their locus (`mmu-miR-194-2-5p`) and reports isomiRs as separate rows,
TEsmall reports mature miRNAs by miRBase name (a name at several loci counted once), and tiny-count reports one row per
locus by miRBase feature ID (`MIMAT0000416_1`), summed per accession. Only TEsmall's `miRNA` rows are
scored: reads it assigns to the precursor (`hairpin`: reads lying less than 90% within the mature miRNA, e.g. a moved
5' end) are not mature counts and are left out. nf-core/smrnaseq's `mirna.tsv` names miRNAs by miRBase name, isomiRs
summed. biocore_htseq's `htseq_counts.tsv` (the genome counter of an earlier in-house pipeline, #425) names miRNAs by miRBase
name, isomiRs summed; a read counts in full for every miRNA name it overlaps, so miRNAs with identical sequences, scored
as one group, sum to a multiple of their reads. biocore_miraligner's `mirna.tsv` (#426) names miRNAs by miRBase name, its
substitution-free isomiRs summed, a sequence annotated to several miRNAs divided between them. A new method needs one
function in `ADAPTERS`, next to its route in the benchmark workflow ([routes.md](routes.md)).

**isomiR table** (`isomirs.tsv`, #454). For the methods that report read sequences, one row per method, sample, reported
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
  holds reads matching its library's sequences, not only the miRBase mature: 82% are the mature sequence on the
  genome-wide synthetic set, the rest mostly 3′ shorter or longer, so its label metrics describe that class.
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

## Metrics

**Genome-wide synthetic data** (`genome_metrics.py`), per method, with `truth` (the truth counts analysed as a method,
the best the design allows) as a column:
- **Mixed samples:** `recovered`, `precision` (the smaller of truth and observed over the observed, so overcounting
  and reads on absent miRNAs lower it), `exact`, `misassigned` and `unplaced` (shares of the observed reads),
  `near_spill` (reads above the truth on near-identical partners, relative to the high member's truth) and
  `deviation_correlation` (each miRNA's log counts around its mean, observed against truth).
- **Differential expression** (#447; `de: {}` and `evaluate --de`): the preset (#527, above) on the mixed samples. The
  group the designed fold changes raise is tested against the other, on the workflow's library sizes (all the miRNA
  reads a method reported; the truth: its miRNA reads) with TMMwsp factors. Each row tests the miRNAs `filterByExpr`
  keeps on its own counts, as an analysis of them would, so reads spilled onto a relative of a changing miRNA can make
  a false call. The scored miRNAs are those designed to
  change with at least 10 truth reads on average, and every other miRNA of the truth or reported by a method that is
  designed not to change. The metrics are the pools', with the same prefixes: `called`, `false_calls`, `fdr`,
  `fc_bias` and `offset` against the designed changes, and against the truth's fits `own_false_calls`,
  `discordant_vs_truth`, `fc_shift_vs_truth` and `fc_error_vs_truth`. A second set adds the nuisance factor's true
  sample scores as a covariate of the GLM test and voom; its metrics end in `.adjusted` (the exact test takes no
  covariates, but `filterByExpr` uses the set's full design, so its features and factors, and so its values, can differ
  from the unadjusted ones). The report gives the share called per designed fold
  change, and the share of each method's miRNAs whose fractional counts were rounded for the tests.
- **Structure:** `structure_group_r2` and `structure_nuisance_r2` (each true factor regressed on the top two principal
  components) and `coexpression` (agreement of the miRNA-miRNA correlations).
- **Probe samples:** `probe_<class>`, the recovery of each read class, control subtracted. A generated read can still be
  a variant of another mature beyond these classes (a 2-nt 3′ trim of miR-320d-3p is the 5′ 17 nt of the miR-320
  family). The truth keeps its origin, which no counting method can know, so a method may count such reads on a
  relative.
- **Decoys** (#412 PR 2): `decoy_as_mirna_<class>-<source>`, the share of a decoy probe's reads that a method counts
  on miRNAs other than the carrier, control subtracted; `decoy_as_mirna` pools the units. Every such read is false.
  `probe_embedded_<class>` is the recovery of the miRBase matures inside that class's molecules, so 1 − recovery is the
  share lost to the other class. `overlap_on_mirna_<class>` and `overlap_as_mirna_<class>`: the share of the overlap
  fragments counted on the mature they overlap and on any miRNA (not false positives, as miRBase has the mature). The
  report lists the miRNAs decoys land on. Decoys in the mixed samples act on
  `precision` and `misassigned`. There are no intervals, as for the probes.
- **isomiRs** (#454; mixed samples; intervals resample the miRNAs, #459): a true read counts as reported when the method reports its own
  sequence on its miRNA, up to the true count. `isomir_recovered_<class>` per read class (`canonical`, the isomiR
  classes, and `substituted` for reads with a substitution), and `isomir_recovered` over the isomiR classes. Over a
  method's reads: `isomir_misassigned` (on a sequence the sample has under another miRNA or as a random read) and
  `isomir_not_in_sample`. A method's own labels against the truth: `isomir_as_canonical` and `canonical_as_isomir`.

The report also gives recovery by stratum (unique, near-identical, multi-locus, identical sequences, low abundance),
each probe class's misplaced reads, and the miRNAs absent from the truth that receive reads.

**Synthetic data.** For truth as reads per miRNA, per method: `recovered` (share of the true reads counted on the right
miRNA), `exact` (share of miRNAs counted exactly, to within 1e-6 for the fractional counts of divided multimappers),
`misassigned` (reads on miRNAs not in the truth) and `unplaced` (reads on names without a miRBase accession).

**Pools** (`pool.py`):

- **Truth groups.** As in the study, sequences of 16-25 nt with only a 5' phosphate and unique in the pool are
  analysed, grouped against the organism's miRBase mature sequences: `exact` (the sequence of one or more mature
  miRNAs), `shifted` (a mature miRNA with up to 3 nt more or less at either end: expected as an isomiR), `foreign`
  (other species, viral, revised or non-miRNA sequences) and `excluded`. Against human miRBase 23.1 the equimolar pool
  has 407 `exact` sequences, the ratiometric pools 211.
- **Oracle.** The workflow's filtered reads counted by exact match to each pool sequence: what a sample contains after
  the kit's bias. Methods are scored against it on the `exact` group, so a kit's per-sequence bias (up to 100-fold) does
  not hide the differences between methods, and on the `shifted` group: isomiRs of known amount, which a method should
  count on their miRNA. An `exact` or `shifted` sequence whose miRNA is also that of another one is left out (in the
  equimolar pool 7 `exact` and 11 `shifted`, none in the ratiometric pools): a method's count of the miRNA holds the
  reads of both sequences, the oracle those of one. In `per_sequence.tsv` (oracle and method counts per `exact` and
  `shifted` sequence) such entries keep their oracle count, their method counts are `NA`, and `shared_with` names the
  others; `shift` gives the kind of shift.
- **Kinds of shift** against the miRNA's mature sequence: `3p_shorter` and `3p_longer` (the 5' end and so the seed in
  place), `5p_moved` (another seed, whatever the 3' end does) and `mixed` (a sequence shifted from several miRNAs in
  different ways). The report gives the `shifted` group's metrics per kind.
- **Equimolar pool**, per method and for the oracle: `detected`, `cv` and `qcd` (quartile coefficient of dispersion)
  across the group; per method against the oracle: `median_log2_vs_oracle` (of (method + 1) / (oracle + 1)),
  `within_2fold`, `beyond_10fold`, `spearman_vs_oracle`, and of all the reads the method reported as miRNAs, `outside`
  (the share on miRNAs of no `exact` or `shifted` sequence, i.e. assigned from foreign sequences) and `unplaced` (the
  share on names without a miRBase accession). Over the `shifted` group, with a `shifted_` prefix: `detected` and the
  metrics against the oracle. `within_2fold.<stratum>`: per abundance stratum of the oracle (#519, step 4).
- **Ratiometric pools**: counts per million of the group, averaged per pool, give an observed log2(A/B) per sequence,
  centred on the sequences designed 1:1. Against the design: `median_abs_error`, `spearman_vs_design`, `called`
  (designed at least 2-fold apart and observed so, in the right direction) and `false_calls` (designed less than 2-fold
  apart, observed at least 2-fold apart). A fold change cancels the per-sequence kit bias, so what differs between
  methods is quantification. The report also lists the median observed log2(A/B) per designed ratio. Over the
  `shifted` group, with a `shifted_` prefix, the same four, its sequences scaled by the `exact` group's counts and
  centred on its 1:1 sequences, so the `exact` results do not depend on them. `median_abs_error.<stratum>`: per
  abundance stratum of the oracle (#519, step 4).
- **Differential expression on the ratiometric pools** (#414; `de:` and `evaluate --de`). Each method's counts of the
  scored `exact` sequences, rounded to whole numbers, are tested pool A against pool B with edgeR's exact test, edgeR's
  GLM likelihood-ratio test and limma-voom. Library sizes are all the miRNA reads the method reported in a sample, the
  workflow's counts per million (the oracle: its pool reads). There is no TMM and, unlike the metrics above, no
  centring, so an offset between the pools stays in the fold changes. The exact test runs as the best configuration in
  the McCall lab's benchmark of miRNA-seq normalisation and differential expression (Aparicio-Puerta et al., bioRxiv
  2026, doi:10.64898/2026.05.08.723923): a common dispersion and the exact test, so two groups without covariates. The
  GLM test and voom take the declaration's covariates (`de: {covariates: [lab]}`: `~ lab + group`). The GLM test keeps
  the exact test's single common dispersion but estimates it under that design. Without covariates it calls nearly what
  the exact test calls, so it differs from the exact test mainly by the covariates, and from voom by the method. DESeq2
  is left out: it did worst there. A call is a BH-adjusted p of at most 0.05. Metrics, prefixed `edger_`, `edger_glm_`
  and `voom_`: `called` (sequences designed at least 2-fold apart called in the designed direction), `false_calls` (1:1
  sequences called; a call on a sequence designed 1.5-fold apart is a true one), `fdr` (the share of calls on 1:1
  sequences or in the wrong direction), `fc_bias` (median of sign(d) × (log2 fold change − d), negative when fold
  changes are compressed) and `offset` (median log2 fold change of the 1:1 sequences). Against the oracle's fits on
  the same runs, for each method (#444): `own_false_calls` (1:1 sequences the method calls and the oracle does not),
  `discordant_vs_oracle` (sequences whose call, up, down or none, differs from the oracle's), and over the sequences
  both test `fc_shift_vs_oracle` (the median difference of the log2 fold changes, method − oracle) and
  `fc_error_vs_oracle` (their median absolute deviation from that shift). The shift is common to all sequences and
  comes from the library sizes, all of a method's miRNA reads against the oracle's pool reads; it also moves calls near
  the cutoff. The error is the disagreement of the counts themselves. The pools' 1:1 sequences are not all 1:1 in the
  libraries: the oracle calls some of them, and different ones in each lab of the TruSeq pools. So `false_calls`
  measures the libraries as well as the method, while the metrics against the oracle compare the methods on the same
  libraries.
  Their intervals resample the sequences on the fixed fits, on every draw: a draw without a 1:1 sequence has no
  `offset` or `false_calls` but still scores the rest, while the metrics above skip it. The declaration must leave the
  design residual degrees of freedom. The report gives the share called per designed fold change and the tools'
  versions and settings; `de/de.log` has each row's two common dispersions.

  **Normalisation arms** (#453, #527): the whole design is tested again in other normalisations, for the pools and the
  genome-wide synthetic set, and the report's Normalisation arms section shows them beside the main result (the pools:
  the workflow's library sizes; the synthetic set: the preset). The synthetic set's arms are `workflow` (the library
  sizes without factors), `fixed`, `tmm` and `rle`, on the preset's filtered features, so only the normalisation
  changes; the pools' are `fixed`, `tmm`, `rle` and `tmmwsp`:
  - `fixed` (folder `de/arm/fixed`, metrics `.fixed`): every row's library size is the sample's filtered reads, the
    cutadapt route's kept reads, the same for every method, so what a method counts as miRNA no longer changes it;
  - `tmm` (folder `de/arm/tmm`, metrics `.tmm`): edgeR's TMM factors (`calcNormFactors`) on the workflow's library
    sizes, for all three tests (voom on the normalised sizes);
  - `rle` and `tmmwsp` (#527; folders `de/arm/rle`, `de/arm/tmmwsp`, metrics `.rle`, `.tmmwsp`): the same with edgeR's
    RLE factors (DESeq2's median of ratios) and TMMwsp factors (TMM with singleton pairing, for counts with many zeros).
  The depth-imbalance stress test (`imbalance`, #488) runs `workflow`, `fixed` and `tmmwsp` unless `--arms` says otherwise:
  every arm multiplies its fits.
  `false_calls_against` (all DE sets, #453): the share of the unchanged features called in the direction opposite to
  the known changes, when at least two thirds of them go one way (empty otherwise, as in the pools and the balanced
  synthetic set).
  An `offset` that differs between the arms is the normalisation's, not the method's. Biological datasets have no arms
  in `evaluate` (no change is known to score them against); `imbalance --ratios none --arms ...` scores every arm on
  their null comparisons. The `fixed` arm reads the
  cutadapt route's reports (the kits' default), so `evaluate` of a pool or synthetic project that declares `de:` on
  another filter route stops and names the missing reports. On the pools `false_calls` is a share of their 25 1:1
  sequences and, with dispersions near 0.002, follows the offset, so read the arms by their `offset`.

  With `de: {within: lab}` (#444) each lab's runs are also tested on their own with `~ group`, as replicate benchmarks
  of a single-lab experiment; each lab needs at least two runs per pool. Their metrics carry the lab, e.g.
  `edger_fc_error_vs_oracle.Lab1`. They are in `metrics.tsv`, `metrics_ci.tsv` and `differences.tsv`, whose paired
  differences show whether a difference between methods holds in each lab. The report shows their values in a section
  of their own, outside the main table and the uncertainty section.
- **isomiRs** (#454; intervals resample the scored sequences and the runs, #459). Against the oracle, per run: `exact_sequence_recovered` and
  `shifted_isomir_recovered`, the share of the oracle's reads of the scored `exact` and `shifted` sequences a method
  reports as that sequence on the entry's miRNA, and `shifted_isomir_within_2fold`. A synthetic pool holds only its
  designed sequences, so a method's reads on other sequences of its miRNAs are library or sequencing artefacts
  (`artefact_share`, broken down by kind in the report); all methods read the same filtered reads, so the differences
  are the methods'.
- **Filter route.** The same exact-match count of the pool sequences after each pass of the project's filter route
  (`filter_stages.tsv`): for cutadapt after the 3' adapter, the filter (random ends, 5' adapter, length, N, expected
  errors) and the artefact pass, for fastp after the adapter and the filter pass, then the spike-in prefilter with
  Bowtie spike-ins. The reads after the adapter pass still carry the kit's random ends; they are cut before matching, by
  as many bases as the next pass cuts (cutadapt `-u`, fastp `-f`/`-t`, read from its JSON report). The report gives the
  share of the pool reads each later pass removes, per truth group, and the sequences with at least 20 reads after the
  adapter pass that lose more than 10% of them, with their length and GC content. A read that is not an exact pool
  sequence after the adapter pass (a sequencing error, an untrimmed adapter) is counted in no pass; the reads before the
  adapter pass are not compared.

**Biological samples** (`biological.py`; detected = at least 10 reads in a sample; CPM relative to each method's
miRNA reads):

- **Differential expression** (#447; `de:` and `evaluate --de`): the preset (#527) between two groups of samples, each
  method on the miRNAs `filterByExpr` keeps on its own counts and the set's design, identical sequences as one. The report
  gives what each method tests and calls up and down per test. No change is known, so nothing is scored and
  `metrics.tsv` gets no DE metrics.

- **Knockouts** (#452; `knockout:`): canonical miRNAs need DROSHA and DICER, so their reads should nearly vanish in
  those knockouts. Reads per million filtered reads (the cutadapt route's kept reads, not miRNA reads, which the
  knockout changes); each knockout sample against the control samples of its `within` level, merged samples only.
  - `knockout_mirna_share`: the survival knockout's miRNA reads per million filtered reads over its controls' (mean
    over its samples); the report has it for every knockout group, and the controls' miRNA reads per million.
  - The ratios are upper bounds: they are shares of the filtered reads, so when the miRNAs go, the other RNAs take a
    larger share. In GSE77989's DROSHA knockout (miRNAs 60-71% of the parental filtered reads, 3-7% in the knockout)
    an RNA whose amount did not change rises about 3x, so a miRNA kept at 25% has fallen to about 8%; the report
    gives the factor per dataset. The routes share the denominator, so they compare.
  - Per miRNA with at least 10 reads on average in the controls: the knockout's reads per million over the controls';
    it survives above 25%. `knockout_surviving` counts those of the survival knockout; the report lists them with
    each method's ratio, those every method lists, and per method those only it lists (`only`) with their reads.
    Surviving miRNAs common to every method are biology (e.g. mirtrons) or annotation; those that differ are
    quantification. `knockout.tsv` has every tested miRNA of every knockout group.
  - With `knockout.expected` (#478): the miRNAs expected to survive, made without DROSHA (the list) or inside another RNA
    class (`other_rna`). `knockout.tsv` gives each one's reason.
    - The report counts per method the expected miRNAs it tests and those that survive (`knockout_surviving_expected`),
      and names those tested but not surviving.
    - It splits `only` into the expected, those another method tests without listing them (it measures them lower),
      and those no other method tests. That split depends on which methods run; `knockout_surviving_unexpected`, the
      surviving miRNAs not expected, does not.
    - It names the miRNAs surviving in every method (two or more) that are not expected: candidates to check for the
      list rather than one method's false counts. `expected` in `knockout.tsv` is filled for the survival knockout only.
- **Accessions.** miRNAs with the same mature sequence count as one (the lowest accession), since the methods credit
  their reads to different members (miRge3 to its merge group's first name; UNITAS and mirflowz to either, e.g.
  hsa-miR-199a-3p and hsa-miR-199b-3p). Reads on names without a miRBase accession are left out of every metric and
  reported as `unplaced`, with the names that have most.
- **Per method:** miRNA reads, `unplaced`, miRNAs detected per sample and in every sample, and the share of the 10 most abundant.
- **isomiRs** (#454), a description: `isomir_share` (the share of a method's miRNA reads that are not the mature
  sequence; its interval resamples the samples, #459) and `isomirs_detected` (sequences with at least 10 reads over all
  samples; no interval, as `detected_all_samples`); the report adds each method's reads by kind and the overlap of
  detected isomiRs between methods (Jaccard).
- **Between methods**, per pair (medians over samples): Spearman of log2(CPM + 1) over the miRNAs either detects
  and over those both detect, median |log2 CPM ratio| over those both detect, overlap of the 100 most abundant, and miRNAs only one detects
  (`only_a` and `only_b` for the first and second method of the pair). Per abundance stratum of the pair's mean CPM
  (#519, step 4): `median_abs_log2_ratio.<stratum>` and `both.<stratum>`.
- **Blocked miRNAs:** CPM of miR-451a, miR-486-5p and miR-92a-3p, the targets of the NEXTflex blood miRNA blockers.
- **Filtering:** reads through the cutadapt route's three passes (3' adapter found, 5' adapter discarded, too short,
  N, expected errors, 3' artefacts and reagent oligo reads discarded, kept), from their JSON reports, which must chain (each pass read what the
  one before wrote); only for the cutadapt route.
- **First bases:** in the 20 most abundant miRNAs, the share of reads that match from the second base on but have
  another first base, with the median quality of canonical and substituted first bases (reads of miRNAs that differ
  only at the first base, such as hsa-miR-17-5p and hsa-miR-106a-5p, keep their own miRNA; a third first base is not
  placed). On NEXTflex v4 (no random 5' bases, so the insert starts at cycle 1 of a two-colour NextSeq) about 2-3% have a
  substituted first base of low quality: a sequencing error, in every lane but at a rate that differs by lane.
- **Lane replicates** (`--lanes`): per method, the dispersion index of lane counts against sampling alone
  (multinomial within the method's miRNA reads; miRNAs with at least 20 reads per lane), with the values sampling
  alone gives (mean 1; with 4 lanes a median of 0.79 and about 3% above 3), how many miRNA–sample pairs exceed 3
  (`mirna_sample_pairs` tested), that share by mean reads per lane, and the bin of mean reads per lane from which the
  lanes' CPM agree within 10% (median sample CV). All methods count the same reads, so a lane effect raises every
  method's values, and most for abundant miRNAs, whose sampling noise is small: a share above 3 that grows with
  abundance is a multiplicative lane effect (e.g. an error rate that differs by lane), not a method's. Compare the
  methods with each other rather than with the sampling values.

**Tissue mixtures** (`mixture.py`, #451), per method, against its own counts of the pure samples:

- **The model.** With `fraction` f of the total RNA from the second tissue, the share of a mixture's miRNA reads from
  it is w = f k / (f k + 1 − f). The content ratio k is the second tissue's miRNA reads per unit of RNA over the
  first's, as the method counts them; it is fitted per method and subject, since each subject's tissue samples have
  their own RNA content (each mixture's weight by least squares of its proportions on the subject's two pure
  profiles, turned into k; the median over the subject's mixtures). A per-miRNA bias that is the same in every sample
  changes k and nothing else, so the kit's bias does not enter the scores.
- **`linearity_error`**: the median |log2(observed / predicted)| over the miRNA-sample pairs of the mixtures with at
  least 10 predicted reads; **`within_1_5fold`**: the share within 1.5-fold. The report also gives the error per
  subject and by predicted reads, and both metrics per abundance stratum (#519, step 4) over the pairs every method
  scores.
- **`monotonic`**: of the tissue-specific miRNAs (at least 4-fold apart between a subject's pure samples, 10 predicted
  reads in every mixture), the share of subject series that never move against the trend over the fractions.
- **`replicate_error`**: the median |log2 ratio| of the proportions of technical replicates, miRNAs with at least 10
  reads on average in the pair. Two libraries of one RNA differ by this much, so it is the floor for
  `linearity_error`. It is over each method's own miRNAs: a method that detects more adds low-count miRNAs, noisy
  for every method, and its value rises without noisier counting. To compare methods, the report gives it per
  abundance stratum (#543) over the miRNA-replicate pairs every method counts, by the methods' mean reads per
  million in the pair (`replicate_error.<stratum>`, `replicate_pairs.<stratum>`).
- **`content_ratio`** (the median of the subjects' k) and **`content_ratio_spread`** (the median |log2| deviation of
  the subjects from it): a description of the fit, not a score. The report gives each subject's k.
- **What it shows.** Linear and consistent counting across samples. It does not show correct assignment: a method that
  puts a read on the wrong miRNA in every sample still passes. The pools and the synthetic dataset score assignment.
- **Differential expression** (`de: {}` and `evaluate --de`), with the pools' tests. The GLM test and voom pair the
  samples by subject (`~ subject + group`); the exact test takes no covariates. Library sizes are a method's reads on
  miRNAs with an accession, the total its proportions and so its expected changes use:
  - the pure samples, second tissue against first: what each method tests and calls, as for biological samples; not
    scored, since the pure samples define the expectation;
  - each pair of the mixtures' fractions: a method's expected change of a miRNA is the mean over the subjects of
    log2(prediction at one fraction / prediction at the other), from pure samples that are in none of these
    contrasts. Over the miRNAs a method tests with an expected change of at least 0.2 log2, all contrasts together,
    prefixed `edger_`, `edger_glm_` and `voom_`: `called` (expected at least 2-fold apart and called in the expected
    direction), `wrong_direction` (the share of its calls against it), `fc_bias` (as for the pools),
    `called_shared` (`called` over the miRNAs every method expects at least 2-fold apart in the same direction, so
    the methods are compared on the same miRNAs) and `unchanged_called` (the share called of the miRNAs with a
    smaller expected change than 0.2 log2; hardly any miRNA is truly unchanged between two mixtures, so it compares
    the methods and is not a false-call rate).
- **Intervals** resample the miRNAs and the subjects on the fitted content ratios (`replicate_error`: the miRNAs
  only); the DE metrics have none.

On the mouse chr19 dataset, UNITAS and miRge3 count every miRNA exactly. mirflowz counts a third of
`mmu-miR-146b-5p`, whose sequence occurs three times on chr19: it divides a read that maps equally well to several loci
between them, while UNITAS and miRge3 match by sequence.
