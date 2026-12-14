# rnaseq

**Status: active.** Maintained and covered by a CI dry run. Maintenance status does not mean every kit, route or output listed here has been scientifically validated.

Bulk RNA sequencing: read QC and trimming, genome alignment, transcript and gene quantification, QC metrics and exploratory figures.
Entry point: [`rnaseq.smk`](rnaseq.smk). For how BFQ runs a workflow and what it delivers, see the [README](../README.md#how-a-workflow-runs-under-bfq).

## Library-prep kits

Kits whose [libprep.config](../libprep.config) entry sets `workflow: rnaseq`. `libprep.config` is authoritative; this list reflects it at the time of writing.

| Kit | Layouts |
| --- | --- |
| Lexogen SENSE mRNA-Seq Library Prep Kit V2 | SE, PE |
| Lexogen SENSE Total RNA-Seq Library Prep Kit (w/RiboCop rRNA Depletion Kit V1.2) | SE, PE |
| CORALL Total RNA-Seq Library Prep Kit (w/RiboCop rRNA Depletion Kit V1.2) | SE, PE |
| Lexogen CORALL mRNA-Seq Library Prep Kit | SE, PE |
| Illumina TruSeq Stranded mRNA Library Prep | SE, PE |
| Illumina Stranded mRNA Prep | SE, PE |
| Illumina Stranded Total mRNA Prep with Ribo-Zero Plus | SE, PE |
| Illumina TruSeq Stranded Total RNA Library Prep (Globin) | SE, PE |

The kit entries set the strand orientation, adapters, trimming parameters, read-length adjustment and `db.reference_db: ensembl`.

## Stages

| Stage | Rule files | Notes |
| --- | --- | --- |
| filter | `rules/filter.smk`, shared `common/` rules | FASTQ merging and fastp trimming |
| assembly | `rules/assembly.smk` | Transcript and genome assembly rules, loaded only when an assembler is not `skip` (the default) |
| align | `rules/align/star.smk`, `hisat2.smk` | STAR by default (`align.genome.aligner`); HISAT2 available |
| quant | `rules/quant/salmon.smk`, `featurecounts.smk` | Salmon 2 by default (`quant.method`), Salmon 1.x, featureCounts |
| qc | `rules/qc/fastq.smk`, `bam.smk`, `quant.smk`; shared `common/` rules | FastQC and Kraken2 screening (shared); BAM (Picard RNA metrics, RSeQC TIN) and quantification QC |
| bfq | `rules/bfq/` (levels 1–3) | Collect delivery products into `bfq/` |

**Inactive source.** Files present in the source tree are not necessarily loaded. The entry point does not load these, so configuration cannot select them:

- `rules/analysis/` (`diff_expr`, `co-exprs`): `rules/analysis.smk` includes nothing.
  The SARTools differential-expression rules (`rules/analysis/diff_expr/sartools.smk`) read `config['models']` and run only through an include added by hand ([models](../docs/models.md)).
  They and the co-expression rules (`gwena.smk`, `wgcna.smk`) read the tximport RDS and its VST table, which the workflow no longer writes, so they no longer run.
- `rules/quant/` alternative splicing, CNVkit, HLA typing, T-cell repertoire and variant calling.

## Outputs in `bfq/`

`data/tmp/rnaseq/bfq/`, as planned by the fixture's dry run (single-end, Salmon, STAR). Paired-end data has `_R1`/`_R2` FastQC files. Other methods change the set.

```text
multiqc_<project>.html, .multiqc_config.yaml
align/<sample>.sorted.bam, .sorted.bai, .sorted.bam.md5
exprs/salmon2.h5mu
exprs/gene_counts.tsv, gene_tpm.tsv, gene_lengths.tsv, gene_info.tsv
exprs/transcript_counts.tsv, transcript_tpm.tsv, transcript_info.tsv
figs/gene_biotypes_mqc.yaml, gene_high_mqc.yaml, pca_mqc.yaml
logs/krona_all_samples_kraken.html
logs/<sample>/<sample>.fastp.html, .fastp.json, _fastqc.html, _fastqc.zip
logs/<sample>/<sample>.kraken.kreport, .kraken.out
logs/<sample>/<sample>.Log.final.out, .rnaseq.metrics, .tin.summary.txt
logs/<sample>/aux_info/meta_info.json
```

`exprs/salmon2.h5mu` (`salmon.h5mu` with `quant.method: salmon`) is the bulk object ([contract](docs/anndata-contract.md)); the `exprs/` tables are its export. Transformed values (logcpm, vst, rlog) come from the [exploratory analysis](docs/exploratory-analysis.md), on request.

## Key configuration

| Key | Default | Set in |
| --- | --- | --- |
| `quant.method` | `salmon2` (Salmon 2, its own index); `salmon` runs Salmon 1.x | [rnaseq.config](rnaseq.config) |
| `align.genome.aligner` | `star` | [rnaseq.config](rnaseq.config) |
| `align.star.args`, `align.star.guided_index` | STAR options | `rnaseq.config` |
| `db.reference_db`, `db.ensembl.release` | `ensembl`, release in `main.config` | Kit entry, `main.config` |
| `read_orientation`, `adapter`, `filter.trim` | Per kit | Kit entry |
| `assembly.*` | `skip`; `merge.type: fastq` | `rnaseq.config` |
| `qc.bam_subset` | `housekeeping_genes` | `rnaseq.config` |

**Quantifier.** A project whose `config.yaml` does not set `quant.method` follows the default, so a finished project rerun under current code is quantified again with Salmon 2, and level 2 replaces `exprs/salmon.h5mu` with `exprs/salmon2.h5mu`.
To stay on Salmon 1.x, set `quant: {method: salmon}`. Salmon 2 has no decoy-aware (`quant.salmon.index: gentrome`) index: such projects stop when the object is built, and need `quant.method: salmon`.

Precedence between these sources is described in [docs/configuration.md](../docs/configuration.md#effective-precedence).

## Tests

`rnaseq/.tests` is the synthetic dry-run fixture (single-end, kit `Lexogen SENSE Total RNA-Seq …`, `homo_sapiens`) that CI dry-runs. Commands are in the [development guide](../docs/development.md#run-the-checks); a dry run shows only that the job graph can be built ([what the checks prove](../docs/development.md#what-the-checks-prove)).

## More documentation

- [`methods.txt`](methods.txt): methods text for reports. It is not read by the workflow.
- [Architecture](../docs/architecture.md), [configuration](../docs/configuration.md), [reference data](../gcfdb/README.md)

## Credits

Written by Arnar Flatberg ([flatberg](https://github.com/flatberg)) at the Genomics Core Facility, [Norwegian University of Science and Technology, NTNU](http://www.ntnu.no). Licence: [LICENSE](LICENSE).
