# smallrna

**Status: active.** Maintained and covered by a CI dry run and an AnnData regression test. Maintenance status does not mean every kit, route or output listed here has been scientifically validated.

Small RNA sequencing: adapter clipping and trimming, spike-in (calibrator) handling, genome alignment, miRNA, isomiR and tRNA-fragment quantification, and AnnData assembly.
Entry point: [`smallrna.smk`](smallrna.smk). For how BFQ runs a workflow and what it delivers, see the [README](../README.md#how-a-workflow-runs-under-bfq).

## Library-prep kits

Kits whose [libprep.config](../libprep.config) entry sets `workflow: smallrna`. `libprep.config` is authoritative; this list reflects it at the time of writing.

| Kit | Layouts |
| --- | --- |
| Bioo Scientific NEXTflex Small RNA-Seq Kit v3 | SE |
| Bioo Scientific NEXTflex Small RNA-Seq Kit v4 | SE |
| NEBNext Multiplex Small RNA Library Prep Kit | SE |
| TruSeq Small RNA Library Prep Kit | SE |

The kit entries set the filter route (`filter.trim.quantifier: cutadapt` with `filter.trim.cutadapt`) and `db.reference_db: ensembl`.
Read 1 reads the RNA in sense orientation (`read_orientation: forward`); no quantifier reads this setting.
NEXTflex v4 offers blockers that deplete abundant RNAs before ligation: a project lists the ones used in `blockers` (`tRNA/YRNA`, `blood miRNA`, `custom`; default none). They are shown in the MultiQC report header and change no processing.

### Filtering with cutadapt (kit default)

Three cutadapt 5.2 passes per sample. [`cutadapt_config.py`](rules/filter/scripts/cutadapt_config.py) gives each rule and the evidence for its lengths and error rates.

1. **3′ adapter** removed.
2. **Filter:** the kit's random ends cut from both ends; reads containing fragments of the 5′ adapter discarded (they pass other filters and are counted as miRNAs); the kit's minimum length, N limit and expected-error limit (`max_ee`).
3. **Artefacts:** reads still containing 3′ adapter or Illumina primer sequence discarded, and reads of the kit's reagent oligos (the TruSeq Stop Oligo).

| Kit | `adapter5` | `five_prime_piece` | `random_ends` | `minimum_length` | `max_n` | `max_ee` | `reagent_oligos` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| NEXTflex v3 | `GTTCAGAGTTCTACAGTCCGACGATC` | 14 | 4 | 16 | 5 | 1 | none |
| NEXTflex v4 | `TCTTTCCCTACACGACGCTCTTCCGATCT` | 15 | 0 | 16 | 5 | 1 | none |
| TruSeq Small RNA | `GTTCAGAGTTCTACAGTCCGACGATC` | 14 | 0 | 16 | 5 | 1 | Stop Oligo (STP) |
| NEBNext Multiplex Small RNA | `GTTCAGAGTTCTACAGTCCGACGATC` | 14 | 0 | 16 | 5 | 1 | none |

The NEXTflex and TruSeq kits share the 3′ adapter (`adapter`) `TGGAATTCTCGGGTGCCAAGG`; NEBNext's is `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`, its 3′ SR Adapter read through into Illumina's index-read primer as NEB gives it for trimming. miRge3 and mirflowz take their minimum read length from `minimum_length`. The minimum is 16 nt (#498): no human mature miRNA in miRBase 23.1 is shorter, and in plasma the reads of 15 nt were mostly fragments of other transcripts, on which UNITAS reported miRNAs that no other method supported (#385). With `filter.trim.quantifier: skip` the workflow does not filter the reads, and the quantifiers that apply a minimum of their own (miRge3, TEsmall, mirflowz) use the kit's, as before: they now leave out reads of 15 nt that UNITAS still reads. A project that wants another minimum sets `filter.trim.cutadapt.minimum_length`.
The passes' reports are merged into `logs/<sample>/<sample>.cutadapt.json` ([`merge_cutadapt.py`](rules/filter/scripts/merge_cutadapt.py)), shown in MultiQC by gcf-multiqc's `gcf_smallrna_cutadapt` module; the per-pass reports are delivered under `provenance/cutadapt/`.

### fastp route

`filter.trim.quantifier: fastp` runs fastp 0.20.1 in two passes, adapter removal and then the project's `filter.trim.fastp.args` ([`cliptrim.smk`](rules/filter/cliptrim.smk) explains why two). No kit selects it; projects initialized before #350 keep it through their own `config.yaml`, which sets both keys. `filter.trim.fastp.args` with another route stops the workflow at load.

The kits' former options:

| Kit | Final options |
| --- | --- |
| NEXTflex v3 | `-f 4 -t 4 -l 16 -q 15 -u 40 -n 5 -e 0 --low_complexity_filter --complexity_threshold 30` |
| NEXTflex v4, TruSeq Small RNA | `-l 15 -q 15 -u 40 -n 5 -e 0 --low_complexity_filter --complexity_threshold 30` |

**Migrating older projects.** Projects with the old sibling key `trim_args` (even empty) or a nonempty `params` stop at load. Remove `trim_args` without appending its `-Q -n 0 -l 0 -G` to `args`: those were first-pass controls, which the workflow now generates. `args` must set a final length policy (`-l N` or `-L`, not both); note that `-Q` also disables N-base filtering. Resumed workdirs keep their captured configuration.

The fastp report `logs/<sample>/<sample>.fastp.json` combines both passes; each pass's native report is under `provenance/fastp/`.

## Stages

| Stage | Rule files | Notes |
| --- | --- | --- |
| gcfdb | `rules/gcfdb.smk` | Reference selection |
| filter | `rules/quant/spikein.smk`, `rules/filter/cutadapt.smk`, `rules/filter/cliptrim.smk`, `rules/filter/spikein_bowtie.smk`, shared `common/` rules | Spike-in sets; FASTQ merging; adapter removal and filtering; spike-in counts and removal |
| align | `rules/align/star.smk` | STAR, the only supported aligner |
| quant | `rules/quant/unitas.smk`, `mirge3.smk`, `mirflowz.smk`, `tesmall.smk`, `tinyrna.smk`, `smrnaseq.smk`, `biocore_htseq.smk`, `biocore_miraligner.smk` | UNITAS (delivered); miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq, biocore_htseq, biocore_miraligner |
| qc | `rules/qc/`, shared `common/` rules | FastQC; miRTrace contamination check and miRNA complexity on the filtered reads |
| bfq | `rules/bfq/` (levels 1–3) | Collect delivery products into `bfq/` |

**`quant.method` and delivery.** `quant.method` selects what the `quant_all` target builds: `unitas`, `mirge3`, `mirflowz`, `tesmall`, `tinyrna`, `smrnaseq`, `biocore_htseq`, `biocore_miraligner`, or several, comma-separated. It does not change delivery: `bfq_all` and `multiqc_report` always deliver the UNITAS products. miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq, biocore_htseq and biocore_miraligner are routes to evaluate (see the [benchmark](benchmark/README.md)).
Each route also writes `quant/<route>/settings.tsv`, the settings that decide its counting, with its count table's SHA-256 (#417).

## Quantification routes

Every route reads the same filtered reads and removes no adapters itself (mirflowz still trims N bases at read ends). There is no read deduplication: `filter.dedup: true` stops the workflow at load. The routes' references are described in [gcfdb](../gcfdb/README.md#small-rna-quantifier-references).

- **UNITAS** 1.8.0 (`gcfntnu/unitas:1.8.0-1`, patched to run offline and fail on errors), the delivered route. Reference dumps exist for human and mouse (Ensembl 116) and rat (Ensembl 113, mRatBN7.2, from release `04-12-2026` on); another organism stops the workflow at load. With `db.unitas.mirna_db: mirgenedb` miRNAs are annotated against MirGeneDB 3.0 and named by gene and arm (`Let-7-P1b-5p`), so tables are not comparable by name with miRBase runs. Ensembl ncRNA targets are named `<class>|<symbol>-<gene>` (`lncRNA|A1BG-AS1-ENSG00000268895.6`), a gene's further transcripts with `_(n)` appended, and transcripts without a gene symbol `<class>|<transcript>-<gene>`; dumps before `20-11-2026` kept a `>` in the latter and wrote `<symbol>-(n)` (gcfntnu/gcf-docker#56). Each sample runs in its own work directory ([`run_unitas.sh`](rules/quant/scripts/run_unitas.sh)). UNITAS runs with `-species_miR_only`: it otherwise maps the reads left after the organism's miRNAs to other species' miRNA hairpins before tRNA and the other classes, and many are tRNA 3′ fragments. The `24-11-2026` dumps add the 45S pre-rRNA (reads from the 5.8S long form, 28S 5′-end variants and spacers) and mask snoRNA copies inside host-gene transcripts, as UNITAS divides a read equally over every matching record (gcfntnu/gcf-docker#61, #62). Dumps that record their assembly (`gcf_manifest.tsv`, from gcfntnu/gcf-docker#67 on) must be built from the genome's Ensembl release, `db.ensembl.release`, or the run stops; older dumps are recorded as not checked ([`unitas_reference.py`](rules/quant/scripts/unitas_reference.py)). The `misc_RNA` class is also split by gene family into `Y_RNA`, `7SK`, `7SL` and `other` ([`unitas_misc_rna.py`](rules/quant/scripts/unitas_misc_rna.py)). Y RNA counts as `misc_RNA`, family `Y_RNA`, in all three species (#423): Ensembl files human RNY5 as a `lncRNA` transcript (gene `ENSG00000286171`), a second mouse Rny1 gene (`ENSMUSG00000138036`) as `lncRNA`, and rat's Y RNA genes under a class of their own (`Y_RNA`); their reads are moved to `misc_RNA` in `annotations.tsv` and counted in the family table, so each sample's classes still add up. MultiQC's UNITAS section is made by the gcf-multiqc plugin from UNITAS's own summaries and still shows those reads under UNITAS's classes; the family plot below it and `annotations.tsv` have them as Y RNA.
- **miRge3** 0.1.4 (`quant/mirge3/`), with a versioned library (`db.mirge3.release`) and `quant.mirge3.db` (`mirbase` or `mirgenedb`). `miR.Counts.csv` is built by the workflow from miRge3's alignments: exact and isomiR reads together, for miRNAs with at least 2 exact reads in the project ([`mirge3_counts.py`](rules/quant/scripts/mirge3_counts.py)); miRge3's own table is kept as `miR.Counts.mirge3.csv`.
- **mirflowz** 0.10.0 (`quant/mirflowz/`): genome and transcriptome alignment with segemehl, counting miRNAs, isomiRs and pri-miRs from miRBase coordinates. It needs a reference on the miRBase GFF's assembly, so a rat project's mirflowz alignments are on Rnor_6.0. A read aligning equally well to several loci is split between them. Runs nested in `gcfntnu/mirflowz:0.10.0-1` ([`run_mirflowz.py`](rules/quant/scripts/run_mirflowz.py)), within `quant.mirflowz.mem_gb`; the image's oligomap maps its target in up to 16 parts in parallel, and `quant.mirflowz.threads` above 16 runs two oligomap steps at once. Every part holds all of a sample's distinct reads, so the oligomap steps' memory is declared from the largest sample's (about 10 kB per distinct read per part on the genome, 5 kB on the transcriptome) and the parts are capped to fit `mem_gb`. The run's work directory holds a second copy of the genome and transcriptome FASTA (the parts, about 3 GB for human) and the genome mappings (about 9 GB for a 4M-read plasma sample) until it ends.
- **TEsmall** 2.1.0 (`quant/tesmall/`): exact Bowtie 1 alignment to the genome; each read goes to the first class it overlaps by 90% in `quant.tesmall.order` (miRNA first by default; TEsmall's own default puts structural RNA first and takes the reads of miRNAs inside snoRNA genes). `gcfntnu/tesmall:2.1.0-1` with `--no-trim`, so the filtered reads are not trimmed again ([`tesmall.smk`](rules/quant/tesmall.smk)). Its temporary files go to the sample's work directory, and since TEsmall reports success even when a step failed, the job stops on a failed step or an empty annotation (#419). Sample names with dots stop the workflow at load. `quant.tesmall.structural_rnacentral: true` adds RNAcentral's snoRNA, scaRNA, Y RNA, vault RNA and 7SK entries to the structural RNA class, in a database of its own (#378; human and mouse).
- **tiny-count** 1.6.0 (`quant/tinyrna/`), the counter of [tinyRNA](https://github.com/MontgomeryLab/tinyRNA) without the rest of its pipeline: reads collapsed to unique sequences, aligned end to end to the genome with Bowtie 1 (`quant.tinyrna.mismatch`, all alignments of the best stratum) and counted against the miRBase GFF with a Features Sheet written from `quant.tinyrna`: a read counts for a mature miRNA when it starts at one of the 5′ offsets of the annotated 5′ end (default −1, 0, +1) and ends at most `three_prime_extension` beyond its 3′ end (default 4). A sequence's reads are divided between its loci and between the features at a locus (`normalize_by_genomic_hits`, `normalize_by_feature_hits`). Feature IDs are miRBase's, one row per locus (`MIMAT0000416`, `MIMAT0000416_1`); `tinyrna_counts.tsv` joins the samples. `gcfntnu/tiny-count:1.6.0-1`, with a wrapper that checks tiny-count's log and tables, as it exits 0 after an error ([`tinyrna.py`](rules/quant/scripts/tinyrna.py)).
- **nf-core/smrnaseq** 2.4.1's mirtop counting (`quant/smrnaseq/`): reads collapsed to unique sequences, aligned to the organism's miRBase hairpins with Bowtie 1 (up to 2 mismatches in the first 28 bases, none limited beyond; the best alignments, at most 50) and annotated by mirtop; `mirna.tsv` sums each miRNA's isomiRs. The pipeline's steps, images and arguments are reproduced as rules, without Nextflow ([`smrnaseq.smk`](rules/quant/smrnaseq.smk)); on the same reads its tables are identical to the pipeline's. It needs no genome reference.
- **biocore_htseq** (`quant/biocore_htseq/`), the genome counter of an earlier in-house small-RNA pipeline (#425): reads collapsed to unique sequences with fastx_collapser, those of at least 15 nt aligned end to end to the genome with Bowtie 2 (`-k 10`: up to 10 alignments, mismatches within Bowtie 2's score threshold), and every alignment annotated by htseq-count against the miRBase GFF (union overlap mode, stranded). Only alignments without mismatches count, and a read counts in full for every miRNA name it overlaps at any of its alignments, never divided ([`htseq_counts.py`](rules/quant/scripts/htseq_counts.py)); `htseq_counts.tsv` joins the samples, and each sample also has an isomiR table and statistics. It uses TEsmall's genome and tiny-count's renamed miRBase GFF, without any GFF rows that have no strand, which htseq-count's stranded mode cannot place (gcfdb's corrected miRBase GFF3 has none, #429), and its own Bowtie 2 index. Its ncRNA tables (#503), as the pipeline wrote them, where gcfdb builds the pipeline's annotation (human on the Ensembl reference): htseq-count then annotates against the miRBase GFF, the transcripts of RNAcentral 9.0, the pipeline's release (current releases are about 40 times larger, with circRNAs and alignment-placed piRNAs and rRNAs the pipeline never saw; 9.0's mouse coordinates are on GRCm38) (`<URS id>-<type>`) and the reference's Ensembl genes (`<gene id>-<biotype>`), all as feature type `miRNA`; the miRNA tables do not change (the extra features only make a miRNA hit ambiguous, which the counting expands back). Records without a miRNA, with a feature and a perfect alignment go to the ncRNA path, per alignment record as in the pipeline, so a read with alignments on a miRNA and on an ncRNA counts in both. Per sample `ncrna_types.tsv` (RNAcentral types and Ensembl biotypes in one list, each read divided evenly between its distinct types, so counts can be fractions), `ncrna.tsv` (URS/ENS feature and read sequence) and `ncrna_stats.tsv` (the RNAcentral total and the tRNA, rRNA, snoRNA, snRNA and lncRNA totals, each by substring: `rRNA` also takes `Mt_rRNA` and `rRNA_pseudogene`); `ncrna_types.tsv` in the route's folder joins the samples. Genome-only, like the pipeline: tRNA fragments that end in CCA or span an intron and most 18S/28S reads (the rDNA repeats are not in the assembly) are not counted.
- **biocore_miraligner** (SeqBuster's, `quant/biocore_miraligner/`), counted as an earlier in-house small-RNA pipeline counted it (#426): reads collapsed with fastx_collapser and annotated by miraligner against the organism's miRBase hairpins (`-sub 1 -trim 3 -add 3`: at most one substitution, ends at most 3 nt from the mature miRNA's, at most 3 nt of non-templated 3′ addition; its default minimum length of 16 nt). A sequence annotated to several mature miRNAs is divided between them, and `mirna.tsv` sums each miRNA's rows without a substitution ([`miraligner_counts.py`](rules/quant/scripts/miraligner_counts.py)). `quant.biocore_miraligner.ties` (#524) decides which annotations share a sequence: `split`, the pipeline's, all of them, so a read that matches one miRNA exactly is also divided with a miRNA it matches only with a 3′ addition or a substitution; `best` only its best ones, exact before an addition alone before a substitution. Its database is written from gcfdb's miRBase files, since miRBase serves no `miRNA.str` for 23.1. It needs no genome reference.

### UNITAS counting limitations

What UNITAS does that the delivered tables inherit, and where the workflow's own placement of the miRNA reads limits the effect (#561). None is fixed; UNITAS's own tables in `quant/unitas/` keep them in full.

- **miRNA is searched first, with up to three differences** (internal mismatches plus a tail), before tRNA and the other classes. A read that matches a tRNA exactly but a miRNA with one mismatch is a miRNA read in `annotations.tsv` and `libsize_mirna`. In the object it stays out of the default layer and `mir_counts.tsv` where its placement keeps the substitution or falls outside the placement window; a mismatch at the mature's last base places as a trimmed 3′ end plus a non-templated tail, without a substitution, and such a read counts in the default layer (#550).
- **No hierarchy among the other classes.** A read is divided evenly over every matching record of the ncRNA and cDNA references. lncRNA keeps every transcript as a record, so it takes shares of reads from small RNAs that overlap or resemble lncRNA transcripts (`annotations.tsv`; #555). This is why the dumps mask snoRNA copies in host-gene transcripts.
- **Precursor reads count as miRNA.** Reads from the hairpin loop, or reaching past the mature's ends, are counted on the miRNA. The object keeps those beyond the placement window outside it (`beyond_limits`, or `no_mature` on an arm feature): in `all_forms` and `libsize_mirna`, not in the default layer. Within the window, a longer read is an isomiR of the mature (a templated extension, a non-templated tail) and counts in the default layer.
- **The arm is assigned by position** (the read's start plus half its length against half the hairpin's length). The object resolves the label to the mature on that arm by the same rule, so a mature whose name disagrees with its position still gets its reads. A read whose own position falls on the other half from its mature's (near the hairpin's middle) gets the other arm: it does not place on that arm's mature and is counted on the arm's feature outside the window (`beyond_limits` or `no_mature`; `all_forms` only).
- **N bases and reads extending past the hairpin end** hide substitutions from UNITAS's own tail and modification tables. The object places the reads itself: an N that stays a substitution in the read's placement keeps it out of the default layer, while an N among the last bases (the mature's last base included) can place as a non-templated tail, and such a read counts in the default layer. The mirtop copy leaves every read with N out.
- **The piRNA-cluster search has no read-length window:** short reads hit clusters by chance, and long reads that are not piRNAs are included.
- **Mitochondrial tRF-1 and leader records overlap neighbouring mitochondrial genes**, so their reads are shared with those genes (`trf_counts.tsv`, `annotations.tsv`).
- **Collapsed reads with equal counts are written in Perl's hash order**, which varies between runs; whether that changes any output was not tested.

### Spike-in counts

Spike-ins are a project setting: listing sets in `filter.spikein.ref` (gcfdb sets such as `ERCC92` and `smallrna_calibrators`, or a project FASTA) turns them on. By default (`filter.spikein.quantifier: bowtie`) bowtie counts each spike-in from exact, forward-strand matches over the whole read and removes those reads before every other step ([`spikein_bowtie.smk`](rules/filter/spikein_bowtie.smk)); the counts are delivered as `exprs/spikein_counts.tsv` and shown in MultiQC's General Statistics. With `native`, UNITAS and miRge3 estimate the spike-ins themselves from the reads that include them. Switching spike-ins off stops the workflow at load while an earlier run's spike-in outputs remain in `bfq/`.

## Outputs in `bfq/`

`data/tmp/smallrna/bfq/`, as planned by the fixture's dry run (NEXTflex v3). The set is the same for every `quant.method`, because delivery always uses UNITAS.

```text
multiqc_<project>.html, .multiqc_config.yaml
align/<sample>.sorted.bam
exprs/unitas.h5mu, mir_counts.tsv, mir_features.tsv, isomir_counts.tsv, isomir_counts_anno.tsv, trf_counts.tsv, isotrf_counts.tsv, annotations.tsv
exprs/misc_rna_families.tsv  (UNITAS misc_RNA reads by gene family)
exprs/isomirs.mirtop.gff  (a miRBase dump: the isomiRs for mirtop and isomiRs)
exprs/spikein_counts.tsv  (with spike-in sets in filter.spikein.ref)
figs/gene_high_mqc.yaml, pca_mqc.yaml, unitas_misc_rna_mqc.yaml, spikein_mqc.yaml (with spike-ins)
logs/unitas/<sample>  (relative links to quant/unitas/unitas/<sample>)
logs/mirtrace/mirtrace-results.json, mirtrace-report.html, mirtrace-stats-{length,contamination_basic,mirna-complexity}.tsv
logs/<sample>/<sample>.cutadapt.json, _fastqc.html, _fastqc.zip, .Log.final.out  (fastp route: .fastp.json, .fastp.html)
provenance/cutadapt/<sample>.{adapter,filter,artefacts}.{json,log}  (fastp route: provenance/fastp/)
```

- `trf_counts.tsv` is UNITAS's tRNA reads per isoacceptor (nuclear `tRNA-<amino acid>-<anticodon>`, gene copies summed) and per mitochondrial tRNA, fractionated counts of every fragment type including tRF-1 and tRNA-leader, so it adds up to the tRNA class of `annotations.tsv` per sample (#558).
- `unitas.h5mu` is the route's MuData object, modalities `mirna` and `isomir`, built from UNITAS's isomiRs written as mirGFF3 (`quant/unitas/unitas.mirgff3.gff`); see the [MuData contract](docs/anndata-contract.md). It holds what analysis needs (counts, the sample sheet's design columns, library sizes, feature and isomiR annotation), not provenance or QC. The miRNA and isomiR tables are exported from it (rule `unitas_export`), so they cannot disagree with it (#560).
- `mir_counts.tsv`: one row per miRNA feature that can have counts, zeros included (the same rows in every project of one reference), samples as columns; the object's default counting rule (`mod['mirna'].X`). A feature is a mature miRNA, or a hairpin arm without exactly one mature; reads UNITAS names after a hairpin copy (`let-7a-1-5p`) are counted on the mature. The reference mature can differ from the most frequent read; the object's `canonical` layer counts the reference sequence only. `mir_features.tsv` describes every feature (miRBase name and accessions, sequence, hairpins, arm, `counted_in`).
- `isomir_counts.tsv`: one row per read sequence and miRNA feature (`read|mirna`), samples as columns, a read on several features shared between them; `isomir_counts_anno.tsv` gives each row's placement and variant fields (NA for reads without placement). `variant` is `NA` for the reference mature sequence, as in mirGFF3, and for reads without placement: `placement` and the `iso_*` fields (0 for the reference sequence) tell them apart.
- `isomirs.mirtop.gff`: the isomiRs as mirtop reads them (miRBase names, whole read counts, UIDs), for `mirtop export --format isomir` and isomiRs; a read on the hairpin of an identical mature is named after that mature, as miRBase annotates it there; reads with N, hairpin arms without a mature and matures miRBase does not annotate on the read's hairpin are left out (see the [MuData contract](docs/anndata-contract.md), mirGFF3). R reads `unitas.h5mu` with Bioconductor's MuData.
- `trf_counts.tsv` has features as rows and samples as columns; `isotrf_counts.tsv` and `annotations.tsv` are long tables with a `Sample_ID` column.
- The report's PCA uses log2(CPM + 1) of the miRNAs detected in at least min(3, samples) samples of the object's `mirna` modality, with a note instead when two components are impossible; `gene_high_mqc.yaml` shows the ten most abundant miRNAs.
- UNITAS's own tables stay in `quant/unitas/` (`mir_counts.tsv`, `isomir_counts.tsv`) as the route's raw output. `quant/unitas/adata.h5ad` (rule `unitas_mirna_anndata`, [`create_anndata.py`](rules/quant/scripts/create_anndata.py)) is legacy and no longer built by the delivery.

## Key configuration

| Key | Default | Set in |
| --- | --- | --- |
| `db.ensembl.release` | `116` for human and mouse; a rat project sets `113` (mRatBN7.2), the rat release of smallrna's references, and any other stops the workflow at load (#588) | `main.config`, project |
| `quant.method` | `unitas`; also `mirge3`, `mirflowz`, `tesmall`, `tinyrna`, `smrnaseq`, `biocore_htseq`, `biocore_miraligner`, comma-separated. Selects the `quant_all` targets, not delivery | [smallrna.config](smallrna.config) |
| `filter.trim.quantifier` | `cutadapt`; also `fastp` or `skip` (reads already trimmed) | Kit entry |
| `filter.trim.cutadapt` | Per kit (table above) | Kit entry |
| `filter.trim.fastp.args` | None; required with the fastp route only | Project |
| `filter.spikein.ref` | `null` (no spike-ins); spike-in sets or project FASTA paths, comma-separated | `smallrna.config` |
| `filter.spikein.quantifier` | `bowtie`; or `native` | `smallrna.config` |
| `filter.contaminants` | Off; `quantifier: unitas` adds the sequences to the UNITAS reference | `smallrna.config` |
| `blockers` | `[]`; NEXTflex v4 only | Project |
| `db.unitas.release`, `db.unitas.mirna_db`, `db.unitas.mirgenedb_release` | `04-12-2026`, `mirbase`, `04-12-2026-mirgenedb` | [main.config](../main.config) |
| `db.mirbase.release` | `23.1`; must equal the UNITAS dump's miRBase release | `main.config` |
| `db.mirge3.release`, `quant.mirge3.db` | `20-11-2026-2`, `mirbase` | `main.config`, `smallrna.config` |
| `db.mirflowz.ensembl_release`, `db.mirflowz.custom`, `quant.mirflowz.threads`, `quant.mirflowz.mem_gb` | 116 for human and mouse, 104 for rat; none; 8; 60 | `main.config`, `smallrna.config` |
| `quant.tesmall.order`, `max_length`, `mismatch`, `maxaln`, `structural_rnacentral` | `miRNA,hairpin,structural_RNA,exon,TE,intron,piRNA_cluster`, 36, 0, 100, false | `smallrna.config` |
| `quant.biocore_miraligner.ties` | `split` (or `best`) | `smallrna.config` |
| `quant.tinyrna.mismatch`, `five_prime_offsets`, `three_prime_extension`, `strand`, `length`, `normalize_by_genomic_hits`, `normalize_by_feature_hits` | 0, `-1,0,1`, 4, `sense`, `16-28`, true, true | `smallrna.config` |
| `align.genome.aligner`, `align.star.args` | `star` (the only accepted value); STAR options for short reads | `smallrna.config` |

Unsupported values of these keys stop the workflow at load, except the tiny-count counting rules (`five_prime_offsets`, `three_prime_extension`, `strand`, `length`), which the `tinyrna_features` job checks when it writes the Features Sheet. Precedence between these sources is described in [docs/configuration.md](../docs/configuration.md#effective-precedence).

## miRNA knowledge resources

miRNA sets from public resources, prepared as tables keyed by the mature's miRBase accession for enrichment and regulator
analyses (#582): miRBase's seed families and genomic clusters, TransmiR's transcription factor → miRNA sets (unsigned and
signed) and miRPathDB's GO, Reactome and WikiPathways sets. The tables and the join are defined in the
[knowledge-resource contract](docs/knowledge-resources.md); releases, names and terms of each resource are in
[gcfdb/README.md](../gcfdb/README.md#mirna-knowledge-resources). No target of the workflow builds or reads them, and the
enrichment analysis is not part of the workflow yet.

**Build** them for the project's organism, in the project directory:

```bash
snakemake --cores 1 mirbase_collections transmir mirpathdb
```

TransmiR and miRPathDB are downloaded from the release store, so `winecellar.url` must be set (see
[configuration](../docs/configuration.md#paths)). Only these getters use the network; the tables and the join are read
from local files.

**Find** the tables. Their directory is named by a digest, and earlier builds stay beside the current ones; `--summary`
lists the current ones:

```bash
snakemake --cores 1 --summary mirbase_collections transmir mirpathdb | grep sets.tsv
```

**Join** one collection to a route's object, in the `scanpy` image (pandas and mudata):

```bash
python src/gcf-workflows/smallrna/rules/quant/scripts/smallrna_knowledge.py join --sets <tables>/sets.tsv --collection transmir_literature \
    --object quant/unitas/unitas.h5mu --output net.tsv --coverage coverage.tsv
```

`net.tsv` has one row per set and feature: `source` (the set), `target` (the object's miRNA feature) and `weight`. A
mature counted under an identical sequence's name is represented by that feature. `coverage.tsv` gives, per set, its
members, those in the object and its size in the object; a minimum set size is the analysis's choice.

**Read** `net.tsv` as decoupler's network as it is, or split by `source` as limma's index lists (limma 3.68.5 in the
`sartools` image), with `y` an `EList` or matrix whose row names are the object's miRNA features:

```r
net <- read.delim("net.tsv")
sets <- split(net$target, net$source)                          # camera, cameraPR, fry, mroast, romer
signed <- lapply(split(net[, c("target", "weight")], net$source), function(s) { rownames(s) <- NULL; s })   # fry, mroast
camera(y, sets, design, contrast = 2)
fry(y, signed, design, contrast = 2)
```

Signed sets (`transmir_literature_signed`, weights +1 and −1) belong in `fry` and `mroast`, not `camera` (see the
[contract](docs/knowledge-resources.md#joining-a-collection-to-an-object)). `camera` and `fry` drop members without a
row in `y` and keep a set none is left of, with `NGenes` 0 and no P value. decoupler is not in the `scanpy` image; its
methods use the weights and skip a set with fewer than `tmin` features in the data (5 by default in decoupler 2.2), which
leaves out most small sets.

**Limits.**

- Curated sets follow the literature, so well-studied miRNAs are in many sets and a set's members are those someone
  studied.
- Pathway sets rest on target-interaction evidence and inherit its bias towards studied miRNAs and genes.
- Many sets are small against the few hundred miRNAs a sample expresses: at miRPathDB's highest tier most rat sets have
  one member. `coverage.tsv` shows each set's size in the object.
- The resources name miRNAs in miRBase 22 or older (TransmiR 22, miRPathDB 21), so miRNAs added later are in none of their
  sets. A name miRBase has dropped since is resolved, but the workflow's release has no feature for it.
- A collection exists for an organism only where the resource has it; there is no transfer between species. In an
  object built from MirGeneDB, a feature whose MirGeneDB entry has no miRBase alias is in no set.

## Tests

- `smallrna/.tests`: synthetic dry-run fixture (NEXTflex v3, `mus_musculus`, four samples). CI runs `snakemake -n -p --cores 1 multiqc_report` there (`test-small-rna.yml`).
- `smallrna/.tests/test_*.py` and the smallrna references' tests in `gcfdb/.tests/`: each route, the reference checks, the delivery scripts and the load errors, on synthetic data. Tests needing a tool (fastp 0.20.1, cutadapt 5.2, bowtie, samtools) skip without it. CI runs the AnnData regression and the report-figure tests.
- Commands and environments: [development guide](../docs/development.md#run-the-checks).

A dry run shows only that the job graph can be built. See [what the checks prove](../docs/development.md#what-the-checks-prove).

## More documentation

- [`methods.txt`](methods.txt): methods text for reports. It is not read by the workflow.
- [Quantification benchmark](benchmark/README.md)
- [miRNA knowledge-resource tables](docs/knowledge-resources.md)
- [Architecture](../docs/architecture.md), [configuration](../docs/configuration.md), [reference data](../gcfdb/README.md)

## Credits

Written by Arnar Flatberg ([flatberg](https://github.com/flatberg)) at the Genomics Core Facility, [Norwegian University of Science and Technology, NTNU](http://www.ntnu.no). Licence: [LICENSE](LICENSE).
