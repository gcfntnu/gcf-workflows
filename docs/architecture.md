# Architecture

A source-navigation guide for making bounded changes.
The [README](../README.md) is the overview; [configuration.md](configuration.md) covers configuration and paths; [suite.md](suite.md) covers the other GCF repositories.
Paths are relative to the repository root.

## Repository layout

| Path | Contents |
| --- | --- |
| `utils.py` | Included after `project.smk` in raw workflows: path resolution, configuration merging, interim directories, shared helpers (`src_gcf`, `update_config2`, `get_raw_fastq`) |
| `common.smk`, `common/` | Shared rules: FASTQ merging (`fastq.smk`), fastp, FastQC, Kraken2 screening on subsampled reads, FastQ Screen, the `sample_info` rule; helper scripts |
| `postprocess.smk` | Shared reporting: `multiqc_config` and `multiqc_report` |
| `<workflow>/` | One directory per workflow: entry point `<workflow>.smk`, optional `<workflow>.config`, `rules/`, `.tests/` |
| `gcfdb/` | Reference getters (`*.db`), index and format conversion rules (`indexes.smk`, `convert.smk`), checksums and tables |
| `misc/multiqc/` | MultiQC report configuration per workflow and `create_mqc_config.py` |
| `scripts/` | Shared scripts: annotation projection from `samples.tsv`, AnnData helpers |
| `main.config`, `libprep.config`, `docker.config`, `demultiplexing.config` | Shared configuration ([configuration.md](configuration.md)) |
| `schemas/config.yaml` | Minimal schema, not used for validation ([configuration.md](configuration.md#validation)) |
| `test-all.sh`, `.tests/`, `<workflow>/.tests/`, `.github/workflows/` | Checks ([Tests](#area-map)) |
| `docs/` | Cross-workflow documentation |
| `containers/` | A legacy conversion image recipe ([tenx-demultiplexing.md](tenx-demultiplexing.md)) |

## Include order

### Convention

A generated project `Snakefile` loads `config.yaml`, then includes `src/gcf-workflows/<workflow>/<workflow>.smk`. Entry points follow this order:

1. `../project.smk` validates the root table and read sets, then `../utils.py`: path resolution, merges, interim directories ([configuration.md](configuration.md#workflow-loading-utilspy-and-entry-points))
2. the workflow's own `<workflow>.config`, fill missing
3. `../common.smk`: reference getters (`gcfdb/ensembl.db`, `indexes.smk`, `convert.smk`) and the shared FASTQ rules
4. the workflow's stage rules, `rules/<stage>.smk`
5. `rules/bfq.smk`: the delivery products (`BFQ_ALL`, `bfq_all`)
6. `../postprocess.smk`: `multiqc_config` and `multiqc_report`

`src_gcf(path)` resolves `path` relative to the file currently being included, so an entry point calling `src_gcf('<workflow>.config')` reads its own directory.

### Actual order per workflow

| Workflow | Includes after `utils.py` and the workflow config |
| --- | --- |
| `default` | `common.smk`, `rules/bfq.smk`, `postprocess.smk` |
| `rnaseq` | `common.smk`, `rules/filter`, `assembly`, `align`, `quant`, `analysis`, `qc`, `bfq`, `postprocess.smk` |
| `smallrna` | `common.smk`, `rules/gcfdb`, `filter`, `quant`, `qc`, `bfq`, `postprocess.smk` |
| `wgs` | `common.smk`, `rules/gcfdb`, `filter`, `align`, `qc`, `bfq`, `postprocess.smk` |
| `metagenome` | `common.smk`, `rules/reference_db`, `filter`, `quant`, `bfq`, `postprocess.smk` (`rules/qc` and `rules/analysis` are commented out) |
| `microbiome` (unmaintained) | `common.smk`, `rules/reference_db`, `filter`, `qc`, `quant`, `analysis`, `bfq`, `postprocess.smk` |
| `singlecell`, `quant.assay: wt` | `rules/immune_config.py` (assay validation), then `common.smk`, `rules/gcfdb`, `filter`, `quant`, `qc`, `bfq`, `postprocess.smk`, **then** `rules/analysis` |
| `singlecell`, `quant.assay: tcr` | `rules/immune_config.py`, then **only** `rules/immune.smk` |
| `sars-cov2` (unmaintained) | Legacy layout: `sars-cov2/sars-cov2.sm` and vendored external pipelines |

### Exceptions to know

- **singlecell includes `rules/analysis.smk` after `postprocess.smk`.** Its analysis rules add nothing to `BFQ_ALL` themselves, but the automatic-QC mask they write (under `QUANT_INTERIM`) is an input of the aggregated scanpy object. Where Level 2 stages that object (a project with aggregation), `multiqc_report` and BFQ delivery depend on the mask (#600).
- **The singlecell TCR route has no `multiqc_report`.** With `quant.assay: tcr` it includes neither `common.smk` nor `postprocess.smk`. Its target is `tcr_all`, equivalent to `bfq_all` in that route. It is run as described in [singlecell/docs/tcr.md](../singlecell/docs/tcr.md), not through BFQ's standard `multiqc_report` invocation.
- **metagenome omits the qc and analysis stages.** Their includes are commented out.
- **Not every rule file is loaded.** Some files under `rules/<stage>/` are not included by any stage file, for example rnaseq's analysis rules (its `analysis.smk` includes nothing), several singlecell quantifiers. Configuration cannot select them. The READMEs of rnaseq, singlecell, wgs, default and microbiome list their inactive source.
- **Some rule files load conditionally.** For example:
  - singlecell's sample-demultiplexing rules (`rules/quant/multiplex.smk`, with `multiplex.config`) load only when `quant.demultiplex.method` is set and not `skip`
  - metagenome and microbiome `rules/reference_db.smk` include different getters depending on `db.reference_db`

## Stages

Each stage is a file `rules/<stage>.smk`, which includes rule files from `rules/<stage>/`. Stage-specific scripts live in `rules/<stage>/scripts/`. Not every workflow has every stage.

| Stage | Purpose | Interim directory |
| --- | --- | --- |
| filter | Merging, subsampling, trimming and contaminant filtering of FASTQs | `FILTER_INTERIM` |
| align | Alignment to a reference | `ALIGN_INTERIM` |
| quant | Quantification (expression, taxonomy, single-cell counts) | `QUANT_INTERIM` |
| analysis | Downstream analysis rules a workflow includes (exploratory, differential, clustering); independent analyses are entry files of their own ([terms](analysis-architecture.md#service-levels-and-terms)) | `ANALYSIS_INTERIM` |
| qc | Workflow-specific QC metrics | `QC_INTERIM` |
| bfq | Collect delivery products into `BFQ_INTERIM` and append them to `BFQ_ALL` | `BFQ_INTERIM` |
| gcfdb / reference_db | Select and include the reference getters the workflow needs | under `EXT_DIR` |
| assembly | Transcript assembly (rnaseq) | rnaseq-specific |

### Interim directories

`utils.py` derives one directory per stage from `INTERIM_DIR` and `workflow`:

```text
<INTERIM_DIR>/sample_info.tsv            sample table written by the shared sample_info rule
<INTERIM_DIR>/<workflow>/filter          FILTER_INTERIM
<INTERIM_DIR>/<workflow>/align           ALIGN_INTERIM
<INTERIM_DIR>/<workflow>/quant           QUANT_INTERIM
<INTERIM_DIR>/<workflow>/analysis        ANALYSIS_INTERIM
<INTERIM_DIR>/<workflow>/qc              QC_INTERIM
<INTERIM_DIR>/<workflow>/bfq             BFQ_INTERIM: delivery staging, copied by BFQ
```

Raw FASTQs are read from `FASTQ_DIR`. Reference data lives under `EXT_DIR`, with downloads cached in `EXT_DIR/.cache`.
Only `BFQ_INTERIM` and `sample_info.tsv` are delivered; see the [README outputs](../README.md#outputs).

### Reporting

- **`bfq_all`** collects `BFQ_ALL`, the list of delivery products. The workflow's `rules/bfq.smk` and the files it includes append to it.
- **`multiqc_config`** renders `BFQ_INTERIM/.multiqc_config.yaml`. It uses `misc/multiqc/multiqc_config-<workflow>.yaml`, `config.yaml` and `sample_info.tsv`, and records the workflow's Git branch and commit ([misc/multiqc/README.md](../misc/multiqc/README.md)).
- **`multiqc_report`** takes `BFQ_ALL` and that configuration. It runs MultiQC with the modules from `multiqc.<workflow>.modules` over `BFQ_INTERIM` (its `logs/` and `figs/` subdirectories when present), and writes `BFQ_INTERIM/multiqc_<project>.html`.

### Shared Kraken2 screening

`common/kraken2.smk` screens each sample the requested target requires. The deliveries of rnaseq, wgs, default and singlecell's whole-transcriptome route
require every sample (`krona_all_samples_kraken.html`, per-sample `.kraken.kreport` and `.kraken.out`); singlecell's TCR route does not load the shared rules.
metagenome loads them but delivers its own Kraken2 and Bracken classification instead.
It samples 40% of the filtered reads (R1; R2 for 10x kits) with seed 1234 and keeps at most one million.
It reads the entire input, including after the cap, so a damaged gzip trailer or sampling failure fails the job.
Only a successful subsample is published.

`k2_screen` validates the decompressed, four-line FASTQ records before screening.
For a valid gzip FASTQ containing no records, it skips Kraken2, emits a warning naming the input,
and writes an empty `.kraken.out` plus a standard six-column `.kraken.kreport`:

```text
0.00	0	0	U	0	unclassified
```

This represents zero input reads, not evidence that a nonempty sample is entirely unclassified.
The sample stays in the workflow; the KrakenTools converter passes its zero-count unclassified row to Krona,
including in mixed or all-empty screening sets. No reads or positive counts are invented.
Nonempty inputs are classified by Kraken2 (`--gzip-compressed --memory-mapping`, the screening database). Missing input, corrupt gzip data,
malformed FASTQ records and classifier failures remain errors.
Validation reads the compressed input through EOF before classification, adding one streaming read/decompression pass.
The helper (`common/scripts/k2_screen.sh`) uses Bash, gzip and awk from the Kraken2 image.

A resumed BFQ workdir runs its own workflow copy ([README](../README.md#how-a-workflow-runs-under-bfq)).
To bring a change to these rules into a retained analysis, apply it to the workflow copy in that analysis's workdir, inspect the Snakemake dry run,
and use BFQ's analysis resume mode. A changed rule can rerun completed screening jobs under Snakemake's rerun triggers, so inspect the planned work before continuing.
An ordinary analysis rerun rebuilds the workdir from the installed checkout instead of reusing it
(gcf-bfq [analysis resume](https://github.com/gcfntnu/gcf-bfq/blob/bfq-dev/docs/analysis-resume.md)).

`.tests/test_kraken_screen.py` checks empty, nonempty and corrupt inputs, the classifier's arguments, failure propagation and the rule wiring, with the classifier mocked;
`.tests/test_kraken_subsample.py` stands in for seqkit. Neither runs Kraken2, seqkit or Krona, or renders the report.

## Rules and containers

- **Containers.** Rules run in containers selected by key: `container: 'docker://' + config['docker']['<key>']`. `docker.config` supplies an image only when no earlier source sets the key: the project, the selected kit entry, `GCF_SECRET` or `main.config` ([configuration.md](configuration.md#effective-precedence)). BFQ runs Snakemake with `--use-singularity`. Rules that download with `wget` or `curl` are the exception: they have no `container:` and run in the BFQ image, which provides both tools (`.tests/test_download_rules.py`). There is no workflow-level `container:`: it would apply to every later rule without its own container, across includes, so each rule sets its image explicitly (`.tests/test_workflow_containers.py`).
- **Scripts.** Substantial processing belongs in standalone command-line scripts. Rules call them through `shell:`, with the script path in `params.script` and inputs, outputs, parameters and threads passed as arguments. Directive order and formatting conventions are in [AGENTS.md](../AGENTS.md#snakemake-conventions). Older rules may still use `script:` or `run:`.
- **Notebooks.** Some analysis and quant steps use Snakemake `notebook:` templates. Committed notebooks must not contain saved outputs.

## Environment variables

| Variable | Read by | Effect |
| --- | --- | --- |
| `GCF_INTERIM`, `GCF_EXT`, `GCF_FASTQ` | `utils.py` | Path defaults when the project does not set `interim_dir`, `ext_dir` or `fastq_dir` ([configuration.md](configuration.md#paths)) |
| `GCF_SECRET` | `utils.py` | Path to a YAML file merged into the defaults ([configuration.md](configuration.md#effective-precedence)) |
| `TMPDIR` | `utils.py`, some rules | Temporary directory, default `/tmp` |
| `BFQ_TEST` | `singlecell/rules/quant/scripts/convert_scanpy.py` | Test switch: forces the `emptydrops` cell-calling strategy |

BFQ's own variables (for example `GCF_WORKFLOWS_DOCKER_CONFIG` and `BFQ_GPU`) are documented in gcf-bfq.

## Area map

Where to look first for a change, and where its tests are.
The commands, environments and test selections are in the [development guide](development.md#run-the-checks).

| Area | Source | Tests and checks |
| --- | --- | --- |
| Configuration loading, paths | `utils.py`, `<workflow>/<workflow>.smk` | Workflow dry runs; `gcfdb/.tests/test_reference_roots.py` (reference root) |
| Shared FASTQ rules | `common.smk`, `common/*.smk` | Workflow dry runs; `.tests/test_kraken_screen.py` (empty/nonempty screening and failures) |
| QIAseq region demultiplexing | `common/scripts/demultiplex_16s_its.py` and its rules | `common/.tests/test_qiaseq_demultiplex.py` ([qiaseq-demultiplexing.md](qiaseq-demultiplexing.md)) |
| Reference getters | `gcfdb/*.db`, `gcfdb/indexes.smk`, `gcfdb/convert.smk` | `gcfdb/.tests/`, `metagenome/.tests/` ([gcfdb/README.md](../gcfdb/README.md)) |
| Reporting and provenance | `postprocess.smk`, `misc/multiqc/` | `misc/multiqc/.tests/` ([misc/multiqc/README.md](../misc/multiqc/README.md)) |
| Sample table | `common.smk` `sample_info`, `scripts/create_sampleinfo.py` | Workflow dry runs |
| Statistical models and independent analyses | `common/models.smk`; entry files `<workflow>/analysis/<name>.smk` and their defaults files, such as `smallrna/analysis/de.smk` | `.tests/test_models.py`, `smallrna/analysis/.tests/` ([models.md](models.md); direction in [analysis-architecture.md](analysis-architecture.md)) |
| 10x conversion profiles (read by BFQ) | `demultiplexing.config` | `singlecell/.tests/test_demultiplexing_profiles.py` ([tenx-demultiplexing.md](tenx-demultiplexing.md)) |
| rnaseq | `rnaseq/`, the shared sample sheet reading `common/scripts/sample_sheet.py` ([MuData contract](../rnaseq/docs/anndata-contract.md), draft) | `rnaseq/.tests/test_*.py` (the object's in the tximport image), dry run |
| singlecell | `singlecell/` ([singlecell/docs](../singlecell/docs)) | `singlecell/.tests/`, dry run |
| smallrna | `smallrna/`, the R reader `common/scripts/read_h5mu.R` ([MuData contract](../smallrna/docs/anndata-contract.md), [knowledge-resource tables](../smallrna/docs/knowledge-resources.md), [analytical representations](../smallrna/docs/analytical-representations.md)) | `smallrna/.tests/`, dry run |
| metagenome | `metagenome/` | `metagenome/.tests/test_*.py`, dry run |
| wgs | `wgs/` | `wgs/.tests/test_bfq_qc.py`, dry run |
| default | `default/` | `default/.tests` dry run |
| Dry-run gate | `test-all.sh` | `.tests/test_test_all.py` |
| CI | `.github/workflows/` | One workflow file per workflow family; [development guide](development.md#ci) |

Each workflow's README (`<workflow>/README.md`) lists its kits, stages, `bfq/` outputs, key configuration and tests.
Its synthetic dry-run fixture is in `<workflow>/.tests/` ([test fixtures](development.md#test-fixtures-and-data)).
