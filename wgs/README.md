# wgs

**Status: active.** Maintained and covered by a CI dry run; its QC delivery regression tests run locally, not in CI. Maintenance status does not mean every kit, route or output listed here has been scientifically validated.

Whole-genome sequencing: read QC and trimming, alignment with BWA, duplicate marking and alignment QC (Picard, Qualimap).
Entry point: [`wgs.smk`](wgs.smk). For how BFQ runs a workflow and what it delivers, see the [README](../README.md#how-a-workflow-runs-under-bfq).

## Library-prep kits

Kits whose [libprep.config](../libprep.config) entry sets `workflow: wgs`. `libprep.config` is authoritative; this list reflects it at the time of writing.

| Kit | Layouts | `db.reference_db` |
| --- | --- | --- |
| WGS Custom | SE, PE | `ensembl` |

A project can select another reference, for example a custom assembly with `db.reference_db: custom_reference` and `db.custom_reference.assembly`, as the test fixture does.

## Stages

| Stage | Rule files | Notes |
| --- | --- | --- |
| gcfdb | `rules/gcfdb.smk` | Reference selection through `gcfdb/reference_db.db` |
| filter | `rules/filter.smk`, shared `common/` rules | FASTQ merging and fastp trimming |
| align | `rules/align/` | BWA; iVar rules included |
| qc | `rules/qc/`, shared `common/` rules | FastQC and Kraken2 screening (shared); Picard alignment summary, WGS and duplicate metrics; Qualimap BAM QC |
| bfq | `rules/bfq/` (levels 1–2) | Collect delivery products into `bfq/` |

**Inactive source.** Files present in the source tree are not necessarily loaded. `rules/reference_db.smk` is not loaded; it would include `gcfdb/indexes.rules`, which does not exist. Reference selection uses `rules/gcfdb.smk`.

## Outputs in `bfq/`

`data/tmp/wgs/bfq/`, as planned by the fixture's dry run (paired-end, custom reference):

```text
multiqc_<project>.html, .multiqc_config.yaml
align/<sample>.sorted.bam, .sorted.bai
logs/krona_all_samples_kraken.html
logs/<sample>/<sample>_qualimap/
logs/<sample>/picard_alignment_summary.metrics, picard_wgs.metrics, picard_rmdup.metrics
logs/<sample>/<sample>.fastp.html, .fastp.json, _R1_fastqc.html, _R1_fastqc.zip, _R2_fastqc.html, _R2_fastqc.zip
logs/<sample>/<sample>.kraken.kreport, .kraken.out
```

BFQ delivers each sample's Qualimap directory and three Picard metrics files in one sample-specific job (`bfq_level2_bam_qc`).
It stops unless Qualimap's `genome_results.txt` and `qualimapReport.html` and the three metrics files are nonempty.
The reports are copied to their delivery paths, so Snakemake can timestamp the delivered directory without changing its source.
BAM and BAI are delivered by a separate rule.

## Key configuration

| Key | Default | Set in |
| --- | --- | --- |
| `db.reference_db` | `ensembl` | Kit entry; project for custom references |
| `db.<reference>.release` / `assembly` | Releases in `main.config` | [main.config](../main.config), project |
| `ref_dir` | Unset uses the configured provider | Top-level project configuration |

[wgs.config](wgs.config) ships empty. WGS reads it after the project, kit and shared settings and uses it to fill missing values. A project can select its own reference database and assembly in `config.yaml`. See [configuration precedence](../docs/configuration.md#effective-precedence).

## Tests

CI dry-runs the synthetic fixture `wgs/.tests` (paired-end, custom reference, two samples); the QC delivery regression tests `wgs/.tests/test_bfq_qc.py` run locally, not in CI ([what they cover](.tests/README.md)). Commands are in the [development guide](../docs/development.md#run-the-checks).

## More documentation

[Architecture](../docs/architecture.md), [configuration](../docs/configuration.md), [reference data](../gcfdb/README.md)
