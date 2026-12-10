# smallrna

**Status: active.** Maintained and covered by CI: a dry run, the routes' and delivery tests, the MuData object and its R reader, the DE entry's tests and the report figures. Maintenance status does not mean every kit, route or output listed here has been scientifically validated.

Small RNA sequencing: adapter clipping and trimming, spike-in (calibrator) handling, miRNA, isomiR and tRNA-fragment quantification, and a MuData object per route.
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

The NEXTflex and TruSeq kits share the 3′ adapter (`adapter`) `TGGAATTCTCGGGTGCCAAGG`; NEBNext's is `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`, its 3′ SR Adapter read through into Illumina's index-read primer as NEB gives it for trimming. The benchmark's routes take their minimum read length from the filter's report of `minimum_length`. The minimum is 16 nt: no human mature miRNA in miRBase 23.1 is shorter, and in plasma the reads of 15 nt were mostly fragments of other transcripts, on which UNITAS reported miRNAs that no other method supported. With `filter.trim.quantifier: skip` the workflow does not filter the reads, and the quantifiers that apply a minimum of their own (miRge3, TEsmall, mirflowz) use the kit's, so they leave out reads of 15 nt that UNITAS reads. A project that wants another minimum sets `filter.trim.cutadapt.minimum_length`.
The passes' reports are merged into `logs/<sample>/<sample>.cutadapt.json` ([`merge_cutadapt.py`](rules/filter/scripts/merge_cutadapt.py)), shown in MultiQC by gcf-multiqc's `gcf_smallrna_cutadapt` module; the per-pass reports are delivered under `provenance/cutadapt/`.

### fastp route

`filter.trim.quantifier: fastp` runs fastp 0.20.1 in two passes, adapter removal and then the project's `filter.trim.fastp.args` ([`cliptrim.smk`](rules/filter/cliptrim.smk) explains why two). No kit selects it; a project selects it in its own `config.yaml`, which sets both keys. `filter.trim.fastp.args` with another route stops the workflow at load.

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
| quant | `rules/quant/unitas.smk`, `rules/quant/biocore.smk` | UNITAS (default); biocore 2.0 ([route](docs/biocore-route.md)); `quant.method` names the delivered one |
| qc | `rules/qc/`, shared `common/` rules | FastQC; miRTrace contamination check and miRNA complexity on the filtered reads |
| bfq | `rules/bfq/` (levels 1–3) | Collect delivery products into `bfq/` |

**`quant.method` and delivery.** `quant.method` is `unitas` or `biocore`, the route `quant_all` builds and `bfq_all` and `multiqc_report` deliver. Both may be listed (`unitas,biocore`) to quantify a project by both routes, but a delivery holds one route's tables, so delivery then stops. The routes the [benchmark](benchmark/README.md) compares with it (miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq, biocore_htseq, biocore_miraligner) run in its own workflow on a project's filtered reads ([routes](benchmark/routes.md)); naming one in `quant.method` stops the workflow.

## Quantification

Both routes read the filtered reads: [UNITAS](docs/unitas-route.md), the default ([what its counting leaves out](docs/unitas-route.md#counting-limitations)), and [biocore 2.0](docs/biocore-route.md). Each builds the route's MuData object ([contract](docs/anndata-contract.md)) and exports the delivered tables from it.

### Spike-in counts

Spike-ins are a project setting: listing sets in `filter.spikein.ref` (gcfdb sets such as `ERCC92` and `smallrna_calibrators`, or a project FASTA) turns them on. By default (`filter.spikein.quantifier: bowtie`) bowtie counts each spike-in from exact, forward-strand matches over the whole read and removes those reads before every other step ([`spikein_bowtie.smk`](rules/filter/spikein_bowtie.smk)); a sample without reads after trimming gets zeros. Both routes then hold the filter's counts, so they estimate spike-ins alike. With `native`, UNITAS estimates the spike-ins itself from the reads that include them; biocore 2.0 always takes the filter's counts. Either way the counts are the route's object's `spikein` modality, with a `spike-in` class row ([MuData contract](docs/anndata-contract.md#7-the-spikein-modality)), delivered as `exprs/spikein_counts.tsv` and shown in MultiQC's General Statistics by `gcf_smallrna`, from the `spike-in` class row of the report logs. Switching spike-ins off stops the workflow at load while an earlier run's `exprs/spikein_counts.tsv` remains in `bfq/`.

## Outputs in `bfq/`

`data/tmp/smallrna/bfq/`, as planned by the fixture's dry run (NEXTflex v3) for UNITAS. Delivery takes one route, the one `quant.method` names: with both routes listed, `quant_all` runs them side by side, but `bfq_all` and `multiqc_report` stop.

```text
multiqc_<project>.html, .multiqc_config.yaml
exprs/unitas.h5mu, settings.tsv
exprs/mir_counts.tsv, mir_features.tsv, isomir_counts.tsv, isomir_counts_anno.tsv, class_counts.tsv, ncrna_counts.tsv, ncrna_features.tsv, misc_rna_families.tsv
exprs/trf_counts.tsv, trf_fragment_counts.tsv, trf_fragment_absolute.tsv  (UNITAS)
exprs/isomirs.mirtop.gff  (UNITAS with a miRBase dump: the isomiRs for mirtop and isomiRs)
exprs/mirna_loci.tsv  (with a miRBase reference, so not from UNITAS with a MirGeneDB dump: the matures' genome loci, miRNA genes and host genes)
exprs/spikein_counts.tsv  (with spike-in sets in filter.spikein.ref)
figs/gene_high_mqc.yaml, pca_mqc.yaml
logs/unitas/<sample>  (relative links to quant/unitas/unitas/<sample>)
logs/smallrna_mqc_versions.yml  (configured images for the delivered route and miRTrace)
logs/mirtrace/mirtrace-results.json, mirtrace-report.html, mirtrace-stats-{length,contamination_basic,mirna-complexity}.tsv
logs/<sample>/<sample>.cutadapt.json, _fastqc.html, _fastqc.zip  (fastp route: .fastp.json, .fastp.html)
logs/<sample>/<sample>.smallrna.json  (the report log, from the route's object)
provenance/cutadapt/<sample>.{adapter,filter,artefacts}.{json,log}  (fastp route: provenance/fastp/)
```

- `<route>.h5mu` is the route's MuData object, and the tables in `exprs/`, except `settings.tsv` and the mirtop copy, are exported from it (rule `<route>_export`), so they cannot disagree with it: the count tables a row per feature and a column per sample, the others (`mir_features.tsv`, `ncrna_features.tsv`, `isomir_counts_anno.tsv`, `misc_rna_families.tsv`, the loci tables) the features' annotation. `spikein_counts.tsv` is its `spikein` modality. The [MuData contract](docs/anndata-contract.md) describes the object and each table. It holds what analysis needs (counts, the sample sheet's design columns, feature and isomiR annotation), not provenance or QC; library sizes are sums of the classes, taken at analysis time. The reference mature can differ from the most frequent read; the object's `canonical` layer counts the reference sequence only. In R, `read_h5mu_modality` of `common/scripts/read_h5mu.R` reads a modality (the [contract](docs/anndata-contract.md) says why not Bioconductor's MuData). `settings.tsv`, written by the `quant_settings` rule and not from the object, records the settings that decided the route's counting.
- A biocore 2.0 delivery has `biocore.h5mu` and `isomir_loci.tsv` (where each isomiR's reads lie) instead of `unitas.h5mu` and the three tRNA tables, and no mirtop copy or `logs/unitas`.
- The report: the export writes a report log per sample, `logs/<sample>/<sample>.smallrna.json`, with the classes, misc ncRNA families and miRNA statistics of the delivered tables and the reads the trim route passed on, which the classes must add up to, or the export stops. gcf-multiqc's `gcf_smallrna` module reads it and makes the report's General Statistics columns (miRNA reads, % miRNA, % no annotation, # miRNAs, % top 10 miRNAs, spike-ins) and its RNA class section. The header names the delivered quantifier. Software Versions lists its configured images and miRTrace’s image alongside the versions reported by tools, including MultiQC itself. Exploratory analysis follows General Statistics. Each PCA point is labelled with its sample ID and coloured by sample group when available. The report's PCA uses log2(CPM + 1) of the miRNAs detected in at least min(3, samples) samples of the object's `mirna` modality, with a note instead when two components are impossible; `gene_high_mqc.yaml` shows the ten most abundant miRNAs.
- No genome alignment or BAM: the routes align the reads themselves where they need to, and the FASTQ allows anything else. A project's `align.*` settings are ignored.
- What stops delivery (`bfq_all` and `multiqc_report`; `quant_all` still runs): an earlier run's `align/` folder or STAR logs (`logs/<sample>/<sample>.Log.final.out`) in `bfq/`; a delivery of the other route left in `bfq/`; an earlier `mirna_loci.tsv` or mirtop copy in a MirGeneDB delivery; a retired file that is not a link, such as an earlier run's spike-in columns `figs/spikein_mqc.yaml`, until it is moved out of `bfq/`. Links of retired tables (`exprs/annotations.tsv`, `exprs/isotrf_counts.tsv`, `figs/unitas_misc_rna_mqc.yaml`) are removed by the delivery.

## Key configuration

| Key | Default | Set in |
| --- | --- | --- |
| `db.ensembl.release` | `116` for human and mouse; a rat project sets `113` (mRatBN7.2), the rat release of smallrna's references, and any other stops the workflow at load | `main.config`, project |
| `quant.method` | `unitas`; or `biocore` ([biocore 2.0](docs/biocore-route.md)); the benchmark's routes stop the workflow | [smallrna.config](smallrna.config) |
| `filter.trim.quantifier` | `cutadapt`; also `fastp` or `skip` (reads already trimmed) | Kit entry |
| `filter.trim.cutadapt` | Per kit (table above) | Kit entry |
| `filter.trim.fastp.args` | None; required with the fastp route only | Project |
| `filter.spikein.ref` | `null` (no spike-ins); spike-in sets or project FASTA paths, comma-separated | `smallrna.config` |
| `filter.spikein.quantifier` | `bowtie` (the filter's counts, alike for both routes); or `native` (UNITAS counts them itself) | `smallrna.config` |
| `filter.contaminants` | Off; `quantifier: unitas` adds the sequences to the UNITAS reference | `smallrna.config` |
| `blockers` | `[]`; NEXTflex v4 only | Project |
| `db.unitas.release`, `db.unitas.mirna_db`, `db.unitas.mirgenedb_release` | `05-12-2026`, `mirbase`, `05-12-2026-mirgenedb` | [main.config](../main.config) |
| `db.mirbase.release` | `23.1`; must equal the UNITAS dump's miRBase release | `main.config` |

Unsupported values of these keys stop the workflow at load. Precedence between these sources is described in [docs/configuration.md](../docs/configuration.md#effective-precedence).

## Tests

`smallrna/.tests` holds the synthetic dry-run fixture (NEXTflex v3, `mus_musculus`, four samples), where CI runs `snakemake -n -p --cores 1 multiqc_report` (`test-small-rna.yml`), and the workflow's tests on synthetic data; the smallrna references' tests are in `gcfdb/.tests/`. A dry run shows only that the job graph can be built. Commands, environments and [what the checks prove](../docs/development.md#what-the-checks-prove): [development guide](../docs/development.md#run-the-checks).

## More documentation

- [`methods.txt`](methods.txt): methods text for reports. It is not read by the workflow.
- [UNITAS](docs/unitas-route.md) and [biocore 2.0](docs/biocore-route.md): the two routes, their settings, outputs and limitations
- [MuData contract](docs/anndata-contract.md): the route's object and the delivered tables
- [Quantification benchmark](benchmark/README.md)
- [Differential expression](docs/differential-expression.md): the independent analysis `analysis/de.smk` of miRNAs, isomiRs and isomiR usage, one result per model, run after production
- [Analytical representations](docs/analytical-representations.md): isomiR compositions and processing measurements derived from the route's MuData object, their universe, sum check and limits
- [miRNA knowledge resources](docs/knowledge-resources.md): miRNA set tables (miRBase, TransmiR, miRPathDB), how to build, join and read them, and their limits
- [miRBase on the rat genome](docs/mirbase-rat-placement.md): miRBase 23.1 hairpins placed on mRatBN7.2 by sequence, its checks and the rat outcome (read for rat by the matures' genome loci and by biocore 2.0's extended features)
- [Architecture](../docs/architecture.md), [configuration](../docs/configuration.md), [reference data](../gcfdb/README.md)

## Credits

Written by Arnar Flatberg ([flatberg](https://github.com/flatberg)) at the Genomics Core Facility, [Norwegian University of Science and Technology, NTNU](http://www.ntnu.no). Licence: [LICENSE](LICENSE).
