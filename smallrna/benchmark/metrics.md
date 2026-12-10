# Benchmark metrics

The metrics `benchmark.py evaluate` writes to `metrics.tsv`, per dataset kind. How the routes' outputs are read and
what the evaluation checks: [evaluation.md](evaluation.md).

## Genome-wide synthetic data

Genome-wide synthetic data (`genome_metrics.py`), per method, with `truth` (the truth counts analysed as a method,
the best the design allows) as a column:
- **Mixed samples:** `recovered`, `precision` (the smaller of truth and observed over the observed, so overcounting
  and reads on absent miRNAs lower it), `exact`, `misassigned` and `unplaced` (shares of the observed reads),
  `near_spill` (reads above the truth on near-identical partners, relative to the high member's truth) and
  `deviation_correlation` (each miRNA's log counts around its mean, observed against truth).
- **Differential expression** (`de: {}` and `evaluate --de`): the preset ([evaluation.md](evaluation.md#the-preset)) on the mixed samples. The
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
- **Decoys**: `decoy_as_mirna_<class>-<source>`, the share of a decoy probe's reads that a method counts
  on miRNAs other than the carrier, control subtracted; `decoy_as_mirna` pools the units. Every such read is false.
  `probe_embedded_<class>` is the recovery of the miRBase matures inside that class's molecules, so 1 − recovery is the
  share lost to the other class. `overlap_on_mirna_<class>` and `overlap_as_mirna_<class>`: the share of the overlap
  fragments counted on the mature they overlap and on any miRNA (not false positives, as miRBase has the mature). The
  report lists the miRNAs decoys land on. Decoys in the mixed samples act on
  `precision` and `misassigned`. There are no intervals, as for the probes.
- **isomiRs** (mixed samples; intervals resample the miRNAs): a true read counts as reported when the method reports its own
  sequence on its miRNA, up to the true count. `isomir_recovered_<class>` per read class (`canonical`, the isomiR
  classes, and `substituted` for reads with a substitution), and `isomir_recovered` over the isomiR classes. Over a
  method's reads: `isomir_misassigned` (on a sequence the sample has under another miRNA or as a random read) and
  `isomir_not_in_sample`. A method's own labels against the truth: `isomir_as_canonical` and `canonical_as_isomir`.

The report also gives recovery by stratum (unique, near-identical, multi-locus, identical sequences, low abundance),
each probe class's misplaced reads, and the miRNAs absent from the truth that receive reads.

## Synthetic data

For truth as reads per miRNA, per method: `recovered` (share of the true reads counted on the right
miRNA), `exact` (share of miRNAs counted exactly, to within 1e-6 for the fractional counts of divided multimappers),
`misassigned` (reads on miRNAs not in the truth) and `unplaced` (reads on names without a miRBase accession).

## Pools

Pools (`pool.py`):

- **Truth groups.** As in the study, sequences of 16-25 nt with only a 5' phosphate and unique in the pool are
  analysed, grouped against the organism's miRBase mature sequences: `exact` (the sequence of one or more mature
  miRNAs), `shifted` (a mature miRNA with up to 3 nt more or less at either end: expected as an isomiR), `foreign`
  (other species, viral, revised or non-miRNA sequences) and `excluded`. Against human miRBase 23.1 the equimolar pool
  has 407 `exact` sequences, the ratiometric pools 211.
- **Oracle.** The workflow's filtered reads counted by exact match to each pool sequence: what a sample contains after
  the kit's bias. Methods are scored against it on the `exact` group, so a kit's per-sequence bias does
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
  metrics against the oracle. `within_2fold.<stratum>`: per abundance stratum of the oracle ([abundance strata](evaluation.md#abundance-strata)).
- **Ratiometric pools**: counts per million of the group, averaged per pool, give an observed log2(A/B) per sequence,
  centred on the sequences designed 1:1. Against the design: `median_abs_error`, `spearman_vs_design`, `called`
  (designed at least 2-fold apart and observed so, in the right direction) and `false_calls` (designed less than 2-fold
  apart, observed at least 2-fold apart). A fold change cancels the per-sequence kit bias, so what differs between
  methods is quantification. The report also lists the median observed log2(A/B) per designed ratio. Over the
  `shifted` group, with a `shifted_` prefix, the same four, its sequences scaled by the `exact` group's counts and
  centred on its 1:1 sequences, so the `exact` results do not depend on them. `median_abs_error.<stratum>`: per
  abundance stratum of the oracle ([abundance strata](evaluation.md#abundance-strata)).
- **Differential expression on the ratiometric pools** (`de:` and `evaluate --de`). Each method's counts of the
  scored `exact` sequences, rounded to whole numbers, are tested pool A against pool B with edgeR's exact test, edgeR's
  GLM likelihood-ratio test and limma-voom. Library sizes are all the miRNA reads the method reported in a sample, the
  workflow's counts per million (the oracle: its pool reads). There is no TMM and, unlike the metrics above, no
  centring, so an offset between the pools stays in the fold changes. The exact test runs as the best configuration in
  the McCall lab's benchmark of miRNA-seq normalisation and differential expression (Aparicio-Puerta et al., bioRxiv
  2026, doi:10.64898/2026.05.08.723923): a common dispersion and the exact test, so two groups without covariates. The
  GLM test and voom take the declaration's covariates (`de: {covariates: [lab]}`: `~ lab + group`). The GLM test keeps
  the exact test's single common dispersion but estimates it under that design. Without covariates the GLM test and
  the exact test call nearly the same, so the GLM test differs from the exact test mainly by the covariates, and from
  voom by the method. DESeq2
  is left out: it did worst in that benchmark. A call is a BH-adjusted p of at most 0.05. Metrics, prefixed `edger_`, `edger_glm_`
  and `voom_`: `called` (sequences designed at least 2-fold apart called in the designed direction), `false_calls` (1:1
  sequences called; a call on a sequence designed 1.5-fold apart is a true one), `fdr` (the share of calls on 1:1
  sequences or in the wrong direction), `fc_bias` (median of sign(d) × (log2 fold change − d), negative when fold
  changes are compressed) and `offset` (median log2 fold change of the 1:1 sequences). Against the oracle's fits on
  the same runs, for each method: `own_false_calls` (1:1 sequences the method calls and the oracle does not),
  `discordant_vs_oracle` (sequences whose call, up, down or none, differs from the oracle's), and over the sequences
  both test `fc_shift_vs_oracle` (the median difference of the log2 fold changes, method − oracle) and
  `fc_error_vs_oracle` (their median absolute deviation from that shift). The shift is common to all sequences and
  comes from the library sizes, all of a method's miRNA reads against the oracle's pool reads; it also moves calls near
  the cutoff. The error is the disagreement of the counts themselves. Sequences designed 1:1 need not be 1:1 in the
  libraries, so `false_calls` measures the libraries as well as the method, while the metrics against the oracle
  compare the methods on the same libraries.
  Their intervals resample the sequences on the fixed fits, on every draw: a draw without a 1:1 sequence has no
  `offset` or `false_calls` but still scores the rest, while the metrics above skip it. The declaration must leave the
  design residual degrees of freedom. The report gives the share called per designed fold change and the tools'
  versions and settings; `de/de.log` has each row's two common dispersions.

  **Normalisation arms**: the whole design is tested again in other normalisations, for the pools and the
  genome-wide synthetic set, and the report's Normalisation arms section shows them beside the main result (the pools:
  the workflow's library sizes; the synthetic set: the preset). The synthetic set's arms are `workflow` (the library
  sizes without factors), `fixed`, `tmm` and `rle`, on the preset's filtered features, so only the normalisation
  changes; the pools' are `fixed`, `tmm`, `rle` and `tmmwsp`:
  - `fixed` (folder `de/arm/fixed`, metrics `.fixed`): every row's library size is the sample's filtered reads, the
    cutadapt route's kept reads, the same for every method, so what a method counts as miRNA no longer changes it;
  - `tmm` (folder `de/arm/tmm`, metrics `.tmm`): edgeR's TMM factors (`calcNormFactors`) on the workflow's library
    sizes, for all three tests (voom on the normalised sizes);
  - `rle` and `tmmwsp` (folders `de/arm/rle`, `de/arm/tmmwsp`, metrics `.rle`, `.tmmwsp`): the same with edgeR's
    RLE factors (DESeq2's median of ratios) and TMMwsp factors (TMM with singleton pairing, for counts with many zeros).
  The depth-imbalance stress test (`imbalance`) runs `workflow`, `fixed` and `tmmwsp` unless `--arms` says otherwise:
  every arm multiplies its fits.
  `false_calls_against` (all DE sets): the share of the unchanged features called in the direction opposite to
  the known changes, when at least two thirds of them go one way (empty otherwise, as in the pools and the balanced
  synthetic set).
  An `offset` that differs between the arms is the normalisation's, not the method's. Biological datasets have no arms
  in `evaluate` (no change is known to score them against); `imbalance --ratios none --arms ...` scores every arm on
  their null comparisons. The `fixed` arm reads the
  cutadapt route's reports (the kits' default), so `evaluate` of a pool or synthetic project that declares `de:` on
  another filter route stops and names the missing reports. On the pools `false_calls` is a share of their 25 1:1
  sequences and follows the offset, so read the arms by their `offset`.

  With `de: {within: lab}` each lab's runs are also tested on their own with `~ group`, as replicate benchmarks
  of a single-lab experiment; each lab needs at least two runs per pool. Their metrics carry the lab, e.g.
  `edger_fc_error_vs_oracle.Lab1`. They are in `metrics.tsv`, `metrics_ci.tsv` and `differences.tsv`, whose paired
  differences show whether a difference between methods holds in each lab. The report shows their values in a section
  of their own, outside the main table and the uncertainty section.
- **isomiRs** (intervals resample the scored sequences and the runs). Against the oracle, per run: `exact_sequence_recovered` and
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

## Biological samples

Biological samples (`biological.py`; detected = at least 10 reads in a sample; CPM relative to each method's
miRNA reads):

- **Differential expression** (`de:` and `evaluate --de`): the preset ([evaluation.md](evaluation.md#the-preset)) between two groups of samples, each
  method on the miRNAs `filterByExpr` keeps on its own counts and the set's design, identical sequences as one. The report
  gives what each method tests and calls up and down per test. No change is known, so nothing is scored and
  `metrics.tsv` gets no DE metrics.

- **Knockouts** (`knockout:`): canonical miRNAs need DROSHA and DICER, so their reads should nearly vanish in
  those knockouts. Reads per million filtered reads (the cutadapt route's kept reads, not miRNA reads, which the
  knockout changes); each knockout sample against the control samples of its `within` level, merged samples only.
  - `knockout_mirna_share`: the survival knockout's miRNA reads per million filtered reads over its controls' (mean
    over its samples); the report has it for every knockout group, and the controls' miRNA reads per million.
  - The ratios are upper bounds: they are shares of the filtered reads, so when the miRNAs go, the other RNAs take a
    larger share. The report
    gives the factor per dataset. The routes share the denominator, so they compare.
  - Per miRNA with at least 10 reads on average in the controls: the knockout's reads per million over the controls';
    it survives above 25%. `knockout_surviving` counts those of the survival knockout; the report lists them with
    each method's ratio, those every method lists, and per method those only it lists (`only`) with their reads.
    Surviving miRNAs common to every method are biology (e.g. mirtrons) or annotation; those that differ are
    quantification. `knockout.tsv` has every tested miRNA of every knockout group.
  - With `knockout.expected`: the miRNAs expected to survive, made without DROSHA (the list) or inside another RNA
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
- **isomiRs**, a description: `isomir_share` (the share of a method's miRNA reads that are not the mature
  sequence; its interval resamples the samples) and `isomirs_detected` (sequences with at least 10 reads over all
  samples; no interval, as `detected_all_samples`); the report adds each method's reads by kind and the overlap of
  detected isomiRs between methods (Jaccard).
- **Between methods**, per pair (medians over samples): Spearman of log2(CPM + 1) over the miRNAs either detects
  and over those both detect, median |log2 CPM ratio| over those both detect, overlap of the 100 most abundant, and miRNAs only one detects
  (`only_a` and `only_b` for the first and second method of the pair). Per abundance stratum of the pair's mean CPM
  ([abundance strata](evaluation.md#abundance-strata)): `median_abs_log2_ratio.<stratum>` and `both.<stratum>`.
- **Blocked miRNAs:** CPM of miR-451a, miR-486-5p and miR-92a-3p, the targets of the NEXTflex blood miRNA blockers.
- **Filtering:** reads through the cutadapt route's three passes (3' adapter found, 5' adapter discarded, too short,
  N, expected errors, 3' artefacts and reagent oligo reads discarded, kept), from their JSON reports, which must chain (each pass read what the
  one before wrote); only for the cutadapt route.
- **First bases:** in the 20 most abundant miRNAs, the share of reads that match from the second base on but have
  another first base, with the median quality of canonical and substituted first bases (reads of miRNAs that differ
  only at the first base, such as hsa-miR-17-5p and hsa-miR-106a-5p, keep their own miRNA; a third first base is not
  placed). On a kit without random 5' bases, such as NEXTflex v4, the insert's first base is read in the run's
  first cycle.
- **Lane replicates** (`--lanes`): per method, the dispersion index of lane counts against sampling alone
  (multinomial within the method's miRNA reads; miRNAs with at least 20 reads per lane), with the values sampling
  alone gives (mean 1; with 4 lanes a median of 0.79 and about 3% above 3), how many miRNA–sample pairs exceed 3
  (`mirna_sample_pairs` tested), that share by mean reads per lane, and the bin of mean reads per lane from which the
  lanes' CPM agree within 10% (median sample CV). All methods count the same reads, so a lane effect raises every
  method's values, and most for abundant miRNAs, whose sampling noise is small: a share above 3 that grows with
  abundance is a multiplicative lane effect (e.g. an error rate that differs by lane), not a method's. Compare the
  methods with each other rather than with the sampling values.

## Tissue mixtures

Tissue mixtures (`mixture.py`), per method, against its own counts of the pure samples:

- **The model.** With `fraction` f of the total RNA from the second tissue, the share of a mixture's miRNA reads from
  it is w = f k / (f k + 1 − f). The content ratio k is the second tissue's miRNA reads per unit of RNA over the
  first's, as the method counts them; it is fitted per method and subject, since each subject's tissue samples have
  their own RNA content (each mixture's weight by least squares of its proportions on the subject's two pure
  profiles, turned into k; the median over the subject's mixtures). A per-miRNA bias that is the same in every sample
  changes k and nothing else, so the kit's bias does not enter the scores.
- **`linearity_error`**: the median |log2(observed / predicted)| over the miRNA-sample pairs of the mixtures with at
  least 10 predicted reads; **`within_1_5fold`**: the share within 1.5-fold. The report also gives the error per
  subject and by predicted reads, and both metrics per abundance stratum ([abundance strata](evaluation.md#abundance-strata)) over the pairs every method
  scores.
- **`monotonic`**: of the tissue-specific miRNAs (at least 4-fold apart between a subject's pure samples, 10 predicted
  reads in every mixture), the share of subject series that never move against the trend over the fractions.
- **`replicate_error`**: the median |log2 ratio| of the proportions of technical replicates, miRNAs with at least 10
  reads on average in the pair. Two libraries of one RNA differ by this much, so it is the floor for
  `linearity_error`. It is over each method's own miRNAs: a method that detects more adds low-count miRNAs, noisy
  for every method, and its value rises without noisier counting. To compare methods, the report gives it per
  abundance stratum over the miRNA-replicate pairs every method counts, by the methods' mean reads per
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
