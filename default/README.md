# default

**Status: active.** Maintained and covered by a CI dry run. Maintenance status does not mean every kit or output listed here has been scientifically validated.

The workflow for library-prep kits that have no dedicated workflow. It runs the shared FASTQ quality control and the MultiQC report, without alignment or quantification.
Entry point: [`default.smk`](default.smk). For how BFQ runs a workflow and what it delivers, see the [README](../README.md#how-a-workflow-runs-under-bfq).

## Library-prep kits

Kits whose [libprep.config](../libprep.config) entry sets `workflow: default`. `libprep.config` is authoritative; this list reflects it at the time of writing.

| Kit | Layouts |
| --- | --- |
| Custom | SE, PE |
| Illumina TruSeq DNA PCR-Free Library Prep | SE, PE |

A kit reaches this workflow only through such an entry. Unknown kits are rejected during selection; they are never routed here automatically ([gcf-tools libprep-config.md](https://github.com/gcfntnu/gcf-tools/blob/bfq-dev/docs/libprep-config.md)).

## Stages

| Stage | Rule files | Notes |
| --- | --- | --- |
| shared QC | shared `common/` rules | FASTQ merging, fastp, FastQC, Kraken2 screening and Krona ([screening, including samples with no reads](../docs/architecture.md#shared-kraken2-screening)) |
| bfq | `rules/bfq/bfq_level1.smk` | Collect the QC products into `bfq/` |

**Inactive source.** Files present in the source tree are not necessarily loaded. `rules/qc.smk` and `rules/qc/fastq.smk` are not loaded by `default.smk`; the QC comes from the shared `common/` rules.

## Outputs in `bfq/`

`data/tmp/default/bfq/`, as planned by the fixture's dry run (`Custom`, paired-end):

```text
multiqc_<project>.html, .multiqc_config.yaml
logs/krona_all_samples_kraken.html
logs/<sample>/<sample>.fastp.html, .fastp.json
logs/<sample>/<sample>_R1_fastqc.html, _R1_fastqc.zip, _R2_fastqc.html, _R2_fastqc.zip
logs/<sample>/<sample>.kraken.kreport, .kraken.out
```

## Key configuration

| Key | Default | Set in |
| --- | --- | --- |
| `filter.trim`, `filter.subsample_fastq` | Shared defaults | [main.config](../main.config), kit entry |
| `db.langmead.*` | Kraken2 screening database | `main.config` |
| `multiqc.default.modules` | Report modules | `main.config` |

[default.config](default.config) is empty. Precedence is described in [docs/configuration.md](../docs/configuration.md#effective-precedence).

## Tests

CI dry-runs the synthetic fixture `default/.tests` (`Custom`, paired-end, four samples) in `test-default.yaml`, with the MultiQC, configuration and shared screening tests; commands are in the [development guide](../docs/development.md#run-the-checks).

## More documentation

[Architecture](../docs/architecture.md), [configuration](../docs/configuration.md), [MultiQC configuration](../misc/multiqc/README.md)
