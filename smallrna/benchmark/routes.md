# The benchmark workflow's routes

The quantification routes the benchmark compares with the smallrna workflow's official routes, UNITAS and biocore 2.0: miRge3, mirflowz,
TEsmall, tiny-count, nf-core/smrnaseq and the two routes of an earlier in-house pipeline, biocore_htseq and
biocore_miraligner. They run in the benchmark's own workflow, [`benchmark.smk`](benchmark.smk)
([#598](https://github.com/gcfntnu/gcf-workflows/issues/598)), not in the smallrna workflow, and are not delivered.

## Running them

`benchmark.py prepare` writes a project's `config.yaml` with both official routes as `quant.method` (`unitas,biocore`)
and `benchmark/config.yaml` with the other routes (`benchmark.routes`). In the project:

```bash
snakemake quant_all unitas_export biocore_export --notemp
snakemake -s <repo>/smallrna/benchmark/benchmark.smk -d <project> benchmark_all
```

with the same container settings for both. In a project that ran these routes before #598, Snakemake's records hold
the old script paths of their rules, reference builds included: run its first `benchmark_all` with
`--rerun-triggers mtime`, after a dry run, or those builds rerun in `EXT_DIR`, removing the files first.

The benchmark workflow never includes `smallrna.smk` or its rules: it takes from the project's own run only its files
([`project_files.py`](project_files.py), [`rules/project.smk`](rules/project.smk)), and plans none of its jobs:

- **the reads:** every route reads the spike-in prefilter's reads when `filter.spikein.ref` lists sets, otherwise the
  trimming route's (`data/tmp/smallrna/filter/<cutadapt|fastp>/`); with `filter.spikein.quantifier: native` miRge3
  reads the trimmed reads and estimates the spike-ins itself, as UNITAS does in the project. The filter's reads are
  temporary in the workflow, hence `--notemp`; without them the benchmark stops and says so. With native spike-ins the
  prefilter's reads are kept only when asked for (the message names the file).
- **the spike-in setting** the project's run used (#659), when `config.yaml` lists spike-in sets (most projects list
  none: then there is nothing to resolve and nothing below applies), from its production routes' settings records
  (`quant/<route>/settings.tsv`, bound to their count tables; every benchmark project runs both): UNITAS's `refseq` row
  names the spike-in FASTA only when UNITAS estimated the spike-ins itself (native), and biocore 2.0's `spike-ins` row
  says whether the run had spike-ins at all (so not native means bowtie). A `filter.spikein.quantifier` in
  `config.yaml` must agree with them; where the records don't show it, `config.yaml`'s is taken. The benchmark stops on:
  - sets listed with neither: the workflow's default at the time of evaluation may not be the one the run had;
  - sets the records say the run did not have;
  - a record written for another count table or older than it (a recount with another spike-in setting can leave the
    miRNA table unchanged).

  `evaluate` resolves this and the filter rows of `settings.tsv` once, before it writes any table.
- **the minimum read length** miRge3, mirflowz and TEsmall apply again themselves, from the filter pass's report
  (cutadapt's `-m`, fastp's `-l`), the same for every sample. A project with `filter.trim.quantifier: skip` has no
  such report, so the benchmark stops.
- **the configuration:** organism, references (`db.*`), spike-in sets and `quant.<route>` settings of the project's
  `config.yaml`, then `benchmark/config.yaml`, then [`benchmark.config`](benchmark.config) for the routes' defaults and
  images, and `main.config` for the rest.

The routes write in the benchmark's own folder, `data/tmp/smallrna/benchmark/<route>/` (#659), beside the production
workflow's `quant/`, which the benchmark never writes; their rules' Snakemake benchmark files go to
`data/tmp/smallrna/benchmark/benchmarks/`. Each route's folder holds its `settings.tsv` and `reference.tsv` (miRge3
writes its own record, [`rules/records.smk`](rules/records.smk) the others'), bound to the route's count table. Their
references are built in `EXT_DIR` by the benchmark's own gcfdb modules ([`gcfdb/`](gcfdb/)), below, and the shared
gcfdb modules for Ensembl, miRBase and the UNITAS dumps.

**Projects from before #659** have the routes' outputs under `data/tmp/smallrna/quant/<route>/` and their benchmark
files under `quant/benchmarks/<route>_*`. The benchmark workflow and `evaluate` stop on them, naming them, and read
nothing from there. Evaluations written before stay as they are. Two ways on:

- **Run the routes again** (the default): remove those outputs, dry-run `benchmark_all`, then run it.
- **Move them**, only to evaluate the existing results again as they are:
  `mkdir -p data/tmp/smallrna/benchmark/benchmarks`, then `mv data/tmp/smallrna/quant/<route> data/tmp/smallrna/benchmark/`
  for each route and `mv data/tmp/smallrna/quant/benchmarks/<route>_* data/tmp/smallrna/benchmark/benchmarks/`, none
  onto a path already there (a route folder moved onto an existing one ends up inside it).
  Snakemake keeps its records of a job's settings by output path, so it has none for the moved outputs and does not
  rerun them when a setting changes later; run the routes again before changing a setting. Each route's `settings.tsv`
  and `reference.tsv` move with its counts, so `evaluate` still reports what they were counted with.

**Shared references.** A missing reference is built into the project's `EXT_DIR`, the store the production workflow
reads too: Ensembl, miRBase and the UNITAS dumps through the shared gcfdb modules, the routes' own references through
[`gcfdb/`](gcfdb/). Rerunning or forcing jobs in a benchmark project can therefore rebuild a shared reference: dry-run
first and check that nothing under `EXT_DIR` is planned unless intended. Nothing locks or guards these builds; each
route records the reference it counted with in its `reference.tsv`.

## Routes

Every route reads the same filtered reads and removes no adapters itself (mirflowz still trims N bases at read ends).

- **miRge3** 0.1.4 (`benchmark/mirge3/`), with a versioned library (`db.mirge3.release`) and `quant.mirge3.db` (`mirbase` or `mirgenedb`). `miR.Counts.csv` is built by the workflow from miRge3's alignments: exact and isomiR reads together, for miRNAs with at least 2 exact reads in the project ([`mirge3_counts.py`](rules/scripts/mirge3_counts.py)); miRge3's own table is kept as `miR.Counts.mirge3.csv`.
- **mirflowz** 0.10.0 (`benchmark/mirflowz/`): genome and transcriptome alignment with segemehl, counting miRNAs, isomiRs and pri-miRs from miRBase coordinates. It needs a reference on the miRBase GFF's assembly, so a rat project's mirflowz alignments are on Rnor_6.0. A read aligning equally well to several loci is split between them. Runs nested in `gcfntnu/mirflowz:0.10.0-1` ([`run_mirflowz.py`](rules/scripts/run_mirflowz.py)), within `quant.mirflowz.mem_gb`; the image's oligomap maps its target in up to 16 parts in parallel, and `quant.mirflowz.threads` above 16 runs two oligomap steps at once. Every part holds all of a sample's distinct reads, so the oligomap steps' memory is declared from the largest sample's (about 10 kB per distinct read per part on the genome, 5 kB on the transcriptome) and the parts are capped to fit `mem_gb`. The run's work directory holds a second copy of the genome and transcriptome FASTA (the parts, about 3 GB for human) and the genome mappings (about 9 GB for a 4M-read plasma sample) until it ends.
- **TEsmall** 2.1.0 (`benchmark/tesmall/`): exact Bowtie 1 alignment to the genome; each read goes to the first class it overlaps by 90% in `quant.tesmall.order` (miRNA first by default; TEsmall's own default puts structural RNA first and takes the reads of miRNAs inside snoRNA genes). `gcfntnu/tesmall:2.1.0-1` with `--no-trim`, so the filtered reads are not trimmed again ([`tesmall.smk`](rules/tesmall.smk)). Its temporary files go to the sample's work directory, and since TEsmall reports success even when a step failed, the job stops on a failed step or an empty annotation (#419). Sample names with dots stop the workflow at load. `quant.tesmall.structural_rnacentral: true` adds RNAcentral's snoRNA, scaRNA, Y RNA, vault RNA and 7SK entries to the structural RNA class, in a database of its own (#378; human and mouse).
- **tiny-count** 1.6.0 (`benchmark/tinyrna/`), the counter of [tinyRNA](https://github.com/MontgomeryLab/tinyRNA) without the rest of its pipeline: reads collapsed to unique sequences, aligned end to end to the genome with Bowtie 1 (`quant.tinyrna.mismatch`, all alignments of the best stratum) and counted against the miRBase GFF with a Features Sheet written from `quant.tinyrna`: a read counts for a mature miRNA when it starts at one of the 5′ offsets of the annotated 5′ end (default −1, 0, +1) and ends at most `three_prime_extension` beyond its 3′ end (default 4). A sequence's reads are divided between its loci and between the features at a locus (`normalize_by_genomic_hits`, `normalize_by_feature_hits`). Feature IDs are miRBase's, one row per locus (`MIMAT0000416`, `MIMAT0000416_1`); `tinyrna_counts.tsv` joins the samples. `gcfntnu/tiny-count:1.6.0-1`, with a wrapper that checks tiny-count's log and tables, as it exits 0 after an error ([`tinyrna.py`](rules/scripts/tinyrna.py)).
- **nf-core/smrnaseq** 2.4.1's mirtop counting (`benchmark/smrnaseq/`): reads collapsed to unique sequences, aligned to the organism's miRBase hairpins with Bowtie 1 (up to 2 mismatches in the first 28 bases, none limited beyond; the best alignments, at most 50) and annotated by mirtop; `mirna.tsv` sums each miRNA's isomiRs. The pipeline's steps, images and arguments are reproduced as rules, without Nextflow ([`smrnaseq.smk`](rules/smrnaseq.smk)); on the same reads its tables are identical to the pipeline's. It needs no genome reference.
- **biocore_htseq** (`benchmark/biocore_htseq/`), the genome counter of an earlier in-house small-RNA pipeline (#425): reads collapsed to unique sequences with fastx_collapser, those of at least 15 nt aligned end to end to the genome with Bowtie 2 (`-k 10`: up to 10 alignments, mismatches within Bowtie 2's score threshold), and every alignment annotated by htseq-count against the miRBase GFF (union overlap mode, stranded). Only alignments without mismatches count, and a read counts in full for every miRNA name it overlaps at any of its alignments, never divided ([`htseq_counts.py`](rules/scripts/htseq_counts.py)); `htseq_counts.tsv` joins the samples, and each sample also has an isomiR table and statistics. It uses TEsmall's genome and tiny-count's renamed miRBase GFF, without any GFF rows that have no strand, which htseq-count's stranded mode cannot place (gcfdb's corrected miRBase GFF3 has none, #429), and its own Bowtie 2 index. Its ncRNA tables (#503), as the pipeline wrote them, where gcfdb builds the pipeline's annotation (human on the Ensembl reference): htseq-count then annotates against the miRBase GFF, the transcripts of RNAcentral 9.0, the pipeline's release (current releases are about 40 times larger, with circRNAs and alignment-placed piRNAs and rRNAs the pipeline never saw; 9.0's mouse coordinates are on GRCm38) (`<URS id>-<type>`) and the reference's Ensembl genes (`<gene id>-<biotype>`), all as feature type `miRNA`; the miRNA tables do not change (the extra features only make a miRNA hit ambiguous, which the counting expands back). Records without a miRNA, with a feature and a perfect alignment go to the ncRNA path, per alignment record as in the pipeline, so a read with alignments on a miRNA and on an ncRNA counts in both. Per sample `ncrna_types.tsv` (RNAcentral types and Ensembl biotypes in one list, each read divided evenly between its distinct types, so counts can be fractions), `ncrna.tsv` (URS/ENS feature and read sequence) and `ncrna_stats.tsv` (the RNAcentral total and the tRNA, rRNA, snoRNA, snRNA and lncRNA totals, each by substring: `rRNA` also takes `Mt_rRNA` and `rRNA_pseudogene`); `ncrna_types.tsv` in the route's folder joins the samples. Genome-only, like the pipeline: tRNA fragments that end in CCA or span an intron and most 18S/28S reads (the rDNA repeats are not in the assembly) are not counted.
- **biocore_miraligner** (SeqBuster's, `benchmark/biocore_miraligner/`), counted as an earlier in-house small-RNA pipeline counted it (#426): reads collapsed with fastx_collapser and annotated by miraligner against the organism's miRBase hairpins (`-sub 1 -trim 3 -add 3`: at most one substitution, ends at most 3 nt from the mature miRNA's, at most 3 nt of non-templated 3′ addition; its default minimum length of 16 nt). A sequence annotated to several mature miRNAs is divided between them, and `mirna.tsv` sums each miRNA's rows without a substitution ([`miraligner_counts.py`](rules/scripts/miraligner_counts.py)). `quant.biocore_miraligner.ties` (#524) decides which annotations share a sequence: `split`, the pipeline's, all of them, so a read that matches one miRNA exactly is also divided with a miRNA it matches only with a 3′ addition or a substitution; `best` only its best ones, exact before an addition alone before a substitution. Its database is written from gcfdb's miRBase files, since miRBase serves no `miRNA.str` for 23.1. It needs no genome reference.

## Settings

| Key | Default | Set in |
| --- | --- | --- |
| `db.mirge3.release`, `quant.mirge3.db` | `20-11-2026-2`, `mirbase` | [benchmark.config](benchmark.config) |
| `db.mirflowz.ensembl_release`, `db.mirflowz.custom`, `quant.mirflowz.threads`, `quant.mirflowz.mem_gb` | 116 for human and mouse, 104 for rat; none; 8; 60 | [benchmark.config](benchmark.config) |
| `quant.tesmall.order`, `max_length`, `mismatch`, `maxaln`, `structural_rnacentral` | `miRNA,hairpin,structural_RNA,exon,TE,intron,piRNA_cluster`, 36, 0, 100, false | [benchmark.config](benchmark.config) |
| `quant.biocore_htseq.alignment`, `local_min_aligned`, `local_max_5p_clip` | `end_to_end` (or `local`), 0.9, 0 | [benchmark.config](benchmark.config) |
| `quant.biocore_miraligner.ties` | `split` (or `best`) | [benchmark.config](benchmark.config) |
| `quant.tinyrna.mismatch`, `alignment`, `seed_length`, `seed_total`, `five_prime_offsets`, `three_prime_extension`, `strand`, `length`, `normalize_by_genomic_hits`, `normalize_by_feature_hits` | 0, `end_to_end` (or `seed`), 18, 1, `-1,0,1`, 4, `sense`, `16-28`, true, true | [benchmark.config](benchmark.config) |

Unsupported values of these keys stop the benchmark workflow at load, except the tiny-count counting rules
(`five_prime_offsets`, `three_prime_extension`, `strand`, `length`), which the `tinyrna_features` job checks when it
writes the Features Sheet. The mode-specific keys are checked only in their mode: `local_min_aligned` and
`local_max_5p_clip` with `alignment: local`, `seed_length` and `seed_total` with `alignment: seed`. A dataset's `variant` sets one of them for its project (`benchmark/config.yaml`).

## References

Each route uses its own reference under `EXT_DIR`; the getter files' docstrings give their identity, sources and
checks. Those built from the corrected miRBase GFF3 are named by its identity (`gff-<id>`), as described in
[gcfdb](../../gcfdb/README.md#mirbase-gff3-correction).

- **miRge3 libraries** ([`mirge3.db`](gcfdb/mirge3.db), [`mirge3_library.py`](gcfdb/scripts/mirge3_library.py)): dated releases
  built from public sources ([gcfntnu/gcf-docker#41](https://github.com/gcfntnu/gcf-docker/pull/41), which lists the
  changes from the old SourceForge libraries: miRBase 23.1, MirGeneDB 3.0, Ensembl 116, merge groups of identical
  sequences only), checked against `SHA256SUMS`; `sourceforge` keeps the old unversioned library for retained
  analyses. The benchmark builds each project's own library with its spike-in index
  ([`mirge3_project_library.py`](rules/scripts/mirge3_project_library.py)).
- **mirflowz references** ([`mirflowz.db`](gcfdb/mirflowz.db)): genome, GTF and miRBase GFF on one assembly, the Ensembl
  release fixed per organism in `db.mirflowz.ensembl_release`, prepared with mirflowz's own rules. segemehl needs about
  50 GB of memory for a human genome index.
- **TEsmall databases** ([`tesmall.db`](gcfdb/tesmall.db)): built on the mirflowz reference's genome, with a Bowtie 1 index
  of it, and once per UNITAS dump, from which the piRNA clusters come. The genome FASTA and its index are built from the
  genome alone, so a new annotation does not rebuild them or the biocore_htseq index
  ([#433](https://github.com/gcfntnu/gcf-workflows/issues/433)). With `quant.tesmall.structural_rnacentral`, a database
  derived from that one adds RNAcentral's snoRNA, scaRNA, Y RNA, vault RNA and 7SK entries (release 28.0) to the
  structural RNA class, in its own folder beside the base database, whose other files it links
  ([`tesmall_rnacentral.py`](gcfdb/scripts/tesmall_rnacentral.py), [#378](https://github.com/gcfntnu/gcf-workflows/issues/378));
  human and mouse only.
- **tiny-count reference** ([`tinyrna.db`](gcfdb/tinyrna.db), [`tinyrna_gff.py`](gcfdb/scripts/tinyrna_gff.py)): TEsmall's Bowtie 1
  genome index, and the miRBase GFF renamed to the genome's sequence names with the mirflowz chromosome map
  (`mirna.v<n>.gff3`; `<n>` is raised when the script's output changes, so an older GFF is rebuilt). A mature miRNA
  listed at one locus under several hairpins is one row with every parent; repeated IDs at other loci get a numeric
  suffix.
- **biocore_htseq reference** ([`biocore_htseq.db`](gcfdb/biocore_htseq.db)): a Bowtie 2 index of TEsmall's genome FASTA, under
  `EXT_DIR/biocore_htseq/<mirflowz reference>/genome/bowtie2/`; the route annotates with tiny-count's renamed miRBase GFF.
- **biocore_miraligner database** ([`biocore_miraligner.db`](gcfdb/biocore_miraligner.db), [`miraligner_db.py`](../../gcfdb/scripts/miraligner_db.py)): the
  organism's miRBase hairpins and a `miRNA.str` with each mature miRNA's position in its hairpin, where its sequence lies
  there, guided by the GFF3 (for miRBase 22 identical to miRBase's own file; miRBase serves none for 23.1). The record
  `miraligner_db.tsv` lists the rows whose GFF3 position disagrees with the sequences; with the corrected GFF3 (below),
  those the correction checks for placement only or not at all ([gcfdb](../../gcfdb/README.md#mirbase-gff3-correction)).
