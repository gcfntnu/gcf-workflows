# smallrna

**Status: active.** Maintained and covered by a CI dry run and an AnnData regression test. Maintenance status does not mean every kit, route or output listed here has been scientifically validated.

Small RNA sequencing: adapter clipping and trimming, spike-in (calibrator) handling, miRNA, isomiR and tRNA-fragment quantification, and AnnData assembly.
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

The NEXTflex and TruSeq kits share the 3′ adapter (`adapter`) `TGGAATTCTCGGGTGCCAAGG`; NEBNext's is `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`, its 3′ SR Adapter read through into Illumina's index-read primer as NEB gives it for trimming. The benchmark's routes take their minimum read length from the filter's report of `minimum_length`. The minimum is 16 nt (#498): no human mature miRNA in miRBase 23.1 is shorter, and in plasma the reads of 15 nt were mostly fragments of other transcripts, on which UNITAS reported miRNAs that no other method supported (#385). With `filter.trim.quantifier: skip` the workflow does not filter the reads, and the quantifiers that apply a minimum of their own (miRge3, TEsmall, mirflowz) use the kit's, as before: they now leave out reads of 15 nt that UNITAS still reads. A project that wants another minimum sets `filter.trim.cutadapt.minimum_length`.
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
| quant | `rules/quant/unitas.smk`, `rules/quant/biocore.smk` | UNITAS (delivered); biocore 2.0 ([route](docs/biocore-route.md), count tables only) |
| qc | `rules/qc/`, shared `common/` rules | FastQC; miRTrace contamination check and miRNA complexity on the filtered reads |
| bfq | `rules/bfq/` (levels 1–3) | Collect delivery products into `bfq/` |

**`quant.method` and delivery.** `quant.method` is `unitas` or `biocore` ([biocore 2.0](docs/biocore-route.md)), the route `quant_all` builds and `bfq_all` and `multiqc_report` deliver. Both may be listed (`unitas,biocore`) to quantify a project by both routes, but a delivery holds one route's tables, so delivery then stops (#555). The routes the [benchmark](benchmark/README.md) compares with it (miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq, biocore_htseq, biocore_miraligner) run in its own workflow on a project's filtered reads ([routes](benchmark/routes.md), #598); naming one in `quant.method` stops the workflow.
UNITAS also writes `quant/unitas/settings.tsv`, the settings that decide its counting, with its count table's SHA-256 (#417).

## Quantification

UNITAS reads the filtered reads and removes no adapters itself. There is no read deduplication: `filter.dedup: true` stops the workflow at load. Its reference is described in [gcfdb](../gcfdb/README.md#small-rna-quantifier-references).

**UNITAS** 1.8.0 (`gcfntnu/unitas:1.8.0-1`, patched to run offline and fail on errors), one of the two routes a project can deliver. Reference dumps exist for human and mouse (Ensembl 116) and rat (Ensembl 113, mRatBN7.2, from release `04-12-2026` on); another organism stops the workflow at load. With `db.unitas.mirna_db: mirgenedb` miRNAs are annotated against MirGeneDB 3.0 and named by gene and arm (`Let-7-P1b-5p`), so tables are not comparable by name with miRBase runs. Ensembl ncRNA targets are named `<class>|<symbol>-<gene>` (`lncRNA|A1BG-AS1-ENSG00000268895.6`), a gene's further transcripts with `_(n)` appended, and transcripts without a gene symbol `<class>|<transcript>-<gene>`; dumps before `20-11-2026` kept a `>` in the latter and wrote `<symbol>-(n)` (gcfntnu/gcf-docker#56). Each sample runs in its own work directory ([`run_unitas.sh`](rules/quant/scripts/run_unitas.sh)). UNITAS runs with `-species_miR_only`: it otherwise maps the reads left after the organism's miRNAs to other species' miRNA hairpins before tRNA and the other classes, and many are tRNA 3′ fragments. The `24-11-2026` dumps add the 45S pre-rRNA (reads from the 5.8S long form, 28S 5′-end variants and spacers) and mask snoRNA copies inside host-gene transcripts, as UNITAS divides a read equally over every matching record (gcfntnu/gcf-docker#61, #62). The `05-12-2026` dumps keep only the primary assembly's genes (no alternative-haplotype or patch copies) and name cDNA targets `<class>|<symbol>-<gene>`, or `<class>|<gene>` for a gene without a symbol (`IG_V_gene|ENSG00000278263.2`). They build the tRF-1 and tRNA-leader records from the dump's own sources, so rat's name their tRNA: nuclear ones from its GtRNAdb tRNAs and genome, mitochondrial ones from Ensembl's Mt_tRNA records in its ncRNA file and the mitochondrial sequence, named as UNITAS names those records without the gene ID (`tRNA-leader_AY172581.13`) (gcfntnu/gcf-docker#71, #72). Dumps that record their assembly (`gcf_manifest.tsv`, from gcfntnu/gcf-docker#67 on) must be built from the genome's Ensembl release, `db.ensembl.release`, or the run stops; older dumps are recorded as not checked ([`unitas_reference.py`](rules/quant/scripts/unitas_reference.py)). Y RNA counts as misc ncRNA, family `Y_RNA` in `misc_rna_families.tsv`, in all three species and both routes (#423): Ensembl files human RNY5 as a `lncRNA` transcript (gene `ENSG00000286171`), a second mouse Rny1 gene (`ENSMUSG00000138036`) as `lncRNA`, and rat's Y RNA genes under a class of their own (`Y_RNA`); the class map the routes share ([`rna_classes.py`](rules/quant/scripts/rna_classes.py)) places them in misc ncRNA. MultiQC's UNITAS section is made by the gcf-multiqc plugin from UNITAS's own summaries; the report hides its class plot and its General Statistics columns, which `gcf_smallrna` replaces for both routes, and keeps its read lengths until the object has them (#667).

### UNITAS counting limitations

What UNITAS does that the delivered tables inherit, and where the workflow's own placement of the miRNA reads limits the effect (#561). None is fixed; UNITAS's own tables in `quant/unitas/` keep them in full.

- **miRNA is searched first, with up to three differences** (internal mismatches plus a tail), before tRNA and the other classes. A read that matches a tRNA exactly but a miRNA with one mismatch is a miRNA read in UNITAS's own summaries and the object's `miRNA` class. In the object it stays out of the default layer and `mir_counts.tsv` where its placement keeps the substitution or falls outside the placement window; a mismatch at the mature's last base places as a trimmed 3′ end plus a non-templated tail, without a substitution, and such a read counts in the default layer (#550).
- **No hierarchy among the other classes.** A read is divided evenly over every matching record of the ncRNA and cDNA references. lncRNA keeps every transcript as a record, so it takes shares of reads from small RNAs that overlap or resemble lncRNA transcripts (UNITAS's own summaries; #555). This is why the dumps mask snoRNA copies in host-gene transcripts. The object's `classes`, `ncrna` and `trf` modalities count these reads again by the class precedence biocore 2.0 shares ([`unitas_ncrna.py`](rules/quant/scripts/unitas_ncrna.py), [contract](docs/anndata-contract.md)), and the delivered tables are exported from it; UNITAS's own tables in `quant/unitas/` still show its split.
- **Precursor reads count as miRNA.** Reads from the hairpin loop, or reaching past the mature's ends, are counted on the miRNA. The object keeps those beyond the placement window outside it (`beyond_limits`, or `no_mature` on an arm feature): in `all_forms` and the `miRNA` class, not in the default layer. Within the window, a longer read is an isomiR of the mature (a templated extension, a non-templated tail) and counts in the default layer.
- **The arm is assigned by position** (the read's start plus half its length against half the hairpin's length). The object resolves the label to the mature on that arm by the same rule, so a mature whose name disagrees with its position still gets its reads. A read whose own position falls on the other half from its mature's (near the hairpin's middle) gets the other arm: it does not place on that arm's mature and is counted on the arm's feature outside the window (`beyond_limits` or `no_mature`; `all_forms` only).
- **N bases and reads extending past the hairpin end** hide substitutions from UNITAS's own tail and modification tables. The object places the reads itself: an N that stays a substitution in the read's placement keeps it out of the default layer, while an N among the last bases (the mature's last base included) can place as a non-templated tail, and such a read counts in the default layer. The mirtop copy leaves every read with N out.
- **The low-complexity filter runs before the miRNA search** (DUST, UNITAS's default), so a mature that is itself a low-complexity sequence loses its exact reads to the `low_complexity` class: a few matures of each reference, e.g. miR-574-5p and miR-483-5p. It judges each read by its own sequence, so it also removes some isomiRs of other repeat-rich matures; the common ones are trimmed forms (e.g. miR-214-3p one base shorter at each end). The filter is kept; the object flags the matures whose own sequence it removes (`var['low_complexity']`, the last column of `mir_features.tsv`) and holds the removed reads that fit any mature, delivered as `exprs/mirna_low_complexity.tsv` ([contract](docs/anndata-contract.md#2-the-mirna-modality), #559). The counts stay UNITAS's.
- **The piRNA-cluster search has no read-length window:** short reads hit clusters by chance, and long reads that are not piRNAs are included.
- **Mitochondrial tRF-1 and leader records overlap neighbouring mitochondrial genes**, so UNITAS shares their reads with those genes; the object drops the tRF-1 or leader label of a read that also lies on a mitochondrial gene's body ([`unitas_ncrna.py`](rules/quant/scripts/unitas_ncrna.py)).
- **Collapsed reads with equal counts are written in Perl's hash order**, which varies between runs; whether that changes any output was not tested.

### Spike-in counts

Spike-ins are a project setting: listing sets in `filter.spikein.ref` (gcfdb sets such as `ERCC92` and `smallrna_calibrators`, or a project FASTA) turns them on. By default (`filter.spikein.quantifier: bowtie`) bowtie counts each spike-in from exact, forward-strand matches over the whole read and removes those reads before every other step ([`spikein_bowtie.smk`](rules/filter/spikein_bowtie.smk)); a sample without reads after trimming gets zeros (#637). Both routes then hold the filter's counts, so they estimate spike-ins alike. With `native`, UNITAS estimates the spike-ins itself from the reads that include them; biocore 2.0 always takes the filter's counts. Either way the counts are the route's object's `spikein` modality, with a `spike-in` class row ([MuData contract](docs/anndata-contract.md#7-the-spikein-modality), #574), delivered as `exprs/spikein_counts.tsv` and shown in MultiQC's General Statistics by `gcf_smallrna`, from the `spike-in` class row of the report logs (#667). Switching spike-ins off stops the workflow at load while an earlier run's `exprs/spikein_counts.tsv` remains in `bfq/`.

## Outputs in `bfq/`

`data/tmp/smallrna/bfq/`, as planned by the fixture's dry run (NEXTflex v3) for UNITAS. Delivery takes one route, the one `quant.method` names (#555): with both routes listed, `quant_all` runs them side by side, but `bfq_all` and `multiqc_report` stop.

```text
multiqc_<project>.html, .multiqc_config.yaml
exprs/unitas.h5mu, settings.tsv
exprs/mir_counts.tsv, mir_features.tsv, isomir_counts.tsv, isomir_counts_anno.tsv, class_counts.tsv, ncrna_counts.tsv, ncrna_features.tsv, misc_rna_families.tsv
exprs/trf_counts.tsv, trf_fragment_counts.tsv, trf_fragment_absolute.tsv, mirna_low_complexity.tsv  (UNITAS)
exprs/isomirs.mirtop.gff  (UNITAS with a miRBase dump: the isomiRs for mirtop and isomiRs)
exprs/mirna_loci.tsv  (with a miRBase reference, so not from UNITAS with a MirGeneDB dump: the matures' genome loci, miRNA genes and host genes)
exprs/spikein_counts.tsv  (with spike-in sets in filter.spikein.ref)
figs/gene_high_mqc.yaml, pca_mqc.yaml
logs/unitas/<sample>  (relative links to quant/unitas/unitas/<sample>)
logs/mirtrace/mirtrace-results.json, mirtrace-report.html, mirtrace-stats-{length,contamination_basic,mirna-complexity}.tsv
logs/<sample>/<sample>.cutadapt.json, _fastqc.html, _fastqc.zip  (fastp route: .fastp.json, .fastp.html)
logs/<sample>/<sample>.smallrna.json  (the report log, from the route's object)
provenance/cutadapt/<sample>.{adapter,filter,artefacts}.{json,log}  (fastp route: provenance/fastp/)
```

- No genome alignment or BAM: the routes align the reads themselves where they need to, and the FASTQ allows anything else (#670). Delivery stops while an earlier run's `align/` folder or STAR logs (`logs/<sample>/<sample>.Log.final.out`) remain in `bfq/`; a project's `align.*` settings are ignored.
- A biocore 2.0 delivery has `biocore.h5mu` and `isomir_loci.tsv` (where each isomiR's reads lie) instead of `unitas.h5mu` and the three tRNA tables, and no mirtop copy or `logs/unitas`.
- `<route>.h5mu` is the route's MuData object ([MuData contract](docs/anndata-contract.md)); in R, `read_h5mu_modality` of `common/scripts/read_h5mu.R` reads a modality. It holds what analysis needs (counts, the sample sheet's design columns, feature and isomiR annotation), not provenance or QC; library sizes are sums of the classes, taken at analysis time. The feature tables in `exprs/` are exported from it (rule `<route>_export`), a row per feature and a column per sample, so they cannot disagree with it (#560, #555); the contract describes each. `spikein_counts.tsv` is its `spikein` modality (#574). `settings.tsv` records the settings that decided the route's counting (#417). The export also writes a report log per sample, `logs/<sample>/<sample>.smallrna.json` (#664): the classes, misc ncRNA families and miRNA statistics of the delivered tables and the reads the trim route passed on, which the classes must add up to, or the export stops; gcf-multiqc's `gcf_smallrna` module reads it (gcfntnu/gcf-multiqc#13) and makes the report's General Statistics columns (miRNA reads, % miRNA, % no annotation, # miRNAs, % top 10 miRNAs, spike-ins) and its RNA class section (#667).
- `class_counts.tsv` has the reads per class; `misc_rna_families.tsv` the misc ncRNA class by family (`Y_RNA`, `7SK`, `7SL`, `other`); UNITAS's `trf_counts.tsv` the tRNA reads per isoacceptor (nuclear `tRNA-<amino acid>-<anticodon>`, gene copies summed) and per mitochondrial tRNA, tRF-1 and tRNA-leader included, adding up to the tRNA class (#558).
- A delivery of the other route left in `bfq/` stops `bfq_all` and `multiqc_report`, as does an earlier `mirna_loci.tsv` or mirtop copy in a MirGeneDB delivery; `quant_all` still runs. Links of the tables #555 retired (`exprs/annotations.tsv`, `exprs/isotrf_counts.tsv`, `figs/unitas_misc_rna_mqc.yaml`) are removed by the delivery; a retired file that is not a link, such as an earlier run's spike-in columns `figs/spikein_mqc.yaml` (#667), stops `bfq_all` and `multiqc_report` until it is moved out of `bfq/`.
- `mir_counts.tsv`: one row per miRNA feature that can have counts, zeros included (the same rows in every project of one reference), samples as columns; the object's default counting rule (`mod['mirna'].X`). A feature is a mature miRNA, or a hairpin arm without exactly one mature; reads UNITAS names after a hairpin copy (`let-7a-1-5p`) are counted on the mature. The reference mature can differ from the most frequent read; the object's `canonical` layer counts the reference sequence only. `mir_features.tsv` describes every feature (miRBase name and accessions, sequence, hairpins, arm, `counted_in`).
- `isomir_counts.tsv`: one row per read sequence and miRNA feature (`read|mirna`), samples as columns, a read on several features shared between them; `isomir_counts_anno.tsv` gives each row's placement and variant fields (NA for reads without placement). `variant` is `NA` for the reference mature sequence, as in mirGFF3, and for reads without placement: `placement` and the `iso_*` fields (0 for the reference sequence) tell them apart.
- `isomirs.mirtop.gff`: the isomiRs as mirtop reads them (miRBase names, whole read counts, UIDs), for `mirtop export --format isomir` and isomiRs; a read on the hairpin of an identical mature is named after that mature, as miRBase annotates it there; reads with N, hairpin arms without a mature and matures miRBase does not annotate on the read's hairpin are left out (see the [MuData contract](docs/anndata-contract.md), mirGFF3). R reads `<route>.h5mu` with Bioconductor's MuData.
- The report's PCA uses log2(CPM + 1) of the miRNAs detected in at least min(3, samples) samples of the object's `mirna` modality, with a note instead when two components are impossible; `gene_high_mqc.yaml` shows the ten most abundant miRNAs.
- UNITAS's own tables stay in `quant/unitas/` (`mir_counts.tsv`, `isomir_counts.tsv`) as the route's raw output. `quant/unitas/adata.h5ad` (rule `unitas_mirna_anndata`, [`create_anndata.py`](rules/quant/scripts/create_anndata.py)) is legacy and no longer built by the delivery.

## Key configuration

| Key | Default | Set in |
| --- | --- | --- |
| `db.ensembl.release` | `116` for human and mouse; a rat project sets `113` (mRatBN7.2), the rat release of smallrna's references, and any other stops the workflow at load (#588) | `main.config`, project |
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

- `smallrna/.tests`: synthetic dry-run fixture (NEXTflex v3, `mus_musculus`, four samples). CI runs `snakemake -n -p --cores 1 multiqc_report` there (`test-small-rna.yml`).
- `smallrna/.tests/test_*.py` and the smallrna references' tests in `gcfdb/.tests/`: each route, the reference checks, the delivery scripts and the load errors, on synthetic data. Tests needing a tool (fastp 0.20.1, cutadapt 5.2, bowtie, samtools) skip without it. CI runs the AnnData regression and the report-figure tests.
- Commands and environments: [development guide](../docs/development.md#run-the-checks).

A dry run shows only that the job graph can be built. See [what the checks prove](../docs/development.md#what-the-checks-prove).

## More documentation

- [`methods.txt`](methods.txt): methods text for reports. It is not read by the workflow.
- [Quantification benchmark](benchmark/README.md)
- [Differential expression](docs/differential-expression.md): the independent analysis `analysis/de.smk` of miRNAs, isomiRs and isomiR usage, one result per model, run after production
- [Analytical representations](docs/analytical-representations.md): isomiR compositions derived from the route's MuData object, their universe, sum check and limits (#578)
- [miRNA knowledge resources](docs/knowledge-resources.md): miRNA set tables (miRBase, TransmiR, miRPathDB), how to build, join and read them, and their limits
- [miRBase on the rat genome](docs/mirbase-rat-placement.md): miRBase 23.1 hairpins placed on mRatBN7.2 by sequence, its checks and the rat outcome (no route reads it yet)
- [Architecture](../docs/architecture.md), [configuration](../docs/configuration.md), [reference data](../gcfdb/README.md)

## Credits

Written by Arnar Flatberg ([flatberg](https://github.com/flatberg)) at the Genomics Core Facility, [Norwegian University of Science and Technology, NTNU](http://www.ntnu.no). Licence: [LICENSE](LICENSE).
