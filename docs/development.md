# Development guide

How to prepare local environments, run the checks and interpret what they prove.
The contribution process (branches, coordination, PR content) is in [CONTRIBUTING.md](../CONTRIBUTING.md).
Where code lives is in [architecture.md](architecture.md).

Local checks use synthetic fixtures only. They do not need facility data, containers, reference downloads, network mounts or a running BFQ.

## Snakemake version

The suite's supported runtime is **Snakemake 9.7.1**.
Every CI job that uses Snakemake pins this exact version, including the focused reference tests.
The PyYAML 6.0 and PuLP 2.7.0 pins and the unpinned peppy requirement work with 9.7.1.

## Prepare local environments

Keep environments inside the checkout under `.dev/`, which Git ignores.
Each checkout or worktree gets its own `.dev/`; do not share environments between independent tasks.
Python packages are never installed globally and nothing needs to be activated: call the environment's `python` explicitly.

Two environments cover the current CI families:

```bash
# Snakemake 9.7.1: workflow dry runs, test-all.sh, MultiQC, singlecell and QIAseq tests
python3.11 -m venv .dev/ci
.dev/ci/bin/python -m pip install --upgrade pip
.dev/ci/bin/python -m pip install -r singlecell/.tests/requirements.txt pandas matplotlib biopython cutadapt==4.9 pytest-xdist

# Python 3.14: small-RNA AnnData regression and the MuData object
python3.14 -m venv .dev/anndata
.dev/anndata/bin/python -m pip install pytest anndata==0.13.3.post0 numpy==2.5.2 pandas==3.0.5 mudata==0.4.1
```

`.dev/ci` is the union of the dependencies of the CI jobs that use Snakemake 9.7.1, plus `pytest-xdist` for parallel local runs (see [Run the checks](#run-the-checks)).

The Cell Ranger BAM regression uses `samtools` to create and inspect small synthetic alignments. The single-cell CI job installs it with `apt-get install -y samtools`.

**System prerequisite: `pigz`.** The QIAseq tests compress output with `pigz`, which the Python environments do not provide; CI installs it with `apt-get install -y pigz`. Without it, two compressed cases fail with `pigz is required for the compression contract`. Check with `command -v pigz` and, if it is missing, install it with your system package manager, for example `sudo apt-get install pigz` on Debian/Ubuntu.
`singlecell/.tests/requirements.txt` pins Snakemake, PyYAML and PuLP and includes the shared `.tests/requirements-config.txt` gcf-tools baseline. Every workflow environment needs that selector dependency; setup needs network access once.
If Python 3.14 is not available, the small-RNA AnnData test can be left to CI; say so in the PR.

## Run the checks

Run from the repository root.
Clear the GCF environment variables first, so a personal environment cannot change what the checks resolve.

```bash
unset GCF_EXT GCF_INTERIM GCF_FASTQ GCF_SECRET
```

**Parallel pytest.** Add `-n auto` (`pytest-xdist`) to any `.dev/ci/bin/python -m pytest` command below to run its tests in parallel.
Only `.dev/ci` installs `pytest-xdist`; in other environments (`.dev/anndata`, the scanpy figure tests) `-n` is an unrecognized argument unless `pytest-xdist` is installed there too.
Each test works in its own pytest temporary directory, so the results are the same as a serial run; most of the time goes into the Snakemake dry runs the tests start, so the dry-run-heavy selections take about a quarter of the time (`smallrna/.tests`: about 4 minutes serially, 1 minute in parallel).
The `unittest discover` commands are unaffected. CI runs the small-RNA selections with `-n auto`; the other workflows' tests run serially.

| Check | Command | Environment |
| --- | --- | --- |
| Reporting dry runs of the seven CI workflows | `PATH="$PWD/.dev/ci/bin:$PATH" bash test-all.sh` (agents: [log-file form](#keep-the-output-in-a-log)) | `.dev/ci` |
| Reporting dry run of one workflow | `(cd <workflow>/.tests && ../../.dev/ci/bin/snakemake -n --cores 1 multiqc_report)` | `.dev/ci` |
| Configuration loading, kit selection, download-rule and workflow-level containers, `src_gcf` script paths and `test-all.sh` failure handling | `.dev/ci/bin/python -m unittest discover -s .tests -p 'test_*.py' -v` | `.dev/ci` |
| Shared Kraken2 screening, including empty FASTQs | `.dev/ci/bin/python -m unittest discover -s .tests -p 'test_kraken*.py' -v` | `.dev/ci`; Bash/gzip/awk, mocked classifier |
| MultiQC configuration and provenance | `.dev/ci/bin/python -m unittest discover -s misc/multiqc/.tests -p 'test_*.py' -v` | `.dev/ci` |
| Single-cell regressions (CI selection) | `.dev/ci/bin/python -m pytest -q singlecell/.tests/test_metadata.py singlecell/.tests/test_bfq_delivery.py singlecell/.tests/test_velocity.py singlecell/.tests/test_splitpipe_velo.py singlecell/.tests/test_demultiplexing_profiles.py singlecell/.tests/test_tenx_reference.py singlecell/.tests/test_reference_selection.py singlecell/.tests/test_cellranger_count_outputs.py singlecell/.tests/test_cellranger_count_metrics.py singlecell/.tests/test_containers.py singlecell/.tests/test_doublet_seeds.py singlecell/.tests/test_lightweight_encoding.py singlecell/.tests/test_cellbender_presence.py` | `.dev/ci` |
| Single-cell TCR and assay configuration (not in CI) | `.dev/ci/bin/python -m pytest -q singlecell/.tests/test_tcr_workflow.py singlecell/.tests/test_immune_config.py` | `.dev/ci` |
| QIAseq demultiplexing | `.dev/ci/bin/python -m pytest -q common/.tests/test_qiaseq_demultiplex.py` | `.dev/ci` |
| Metagenome reference and Bracken paths | `.dev/ci/bin/python -m unittest discover -s metagenome/.tests -p 'test_*.py' -v` | `.dev/ci` |
| Reference roots, miRBase rules and GFF3 correction, UNITAS dump selection (miRBase or MirGeneDB), dump verification, the miraligner database, ERCC92 downloads, the miRNA knowledge-resource tables, the miRBase name table, the miRBase reference collections, TransmiR and miRPathDB | `.dev/ci/bin/python -m unittest discover -s gcfdb/.tests -p 'test_*.py' -v` | `.dev/ci` |
| WGS QC delivery (not in CI) | `.dev/ci/bin/python -m unittest discover -s wgs/.tests -p 'test_bfq_qc.py' -v` | `.dev/ci` |
| Small-RNA fastp stages | `FASTP_0201="$PWD/.dev/bin/fastp" .dev/ci/bin/python -m pytest -q smallrna/.tests/test_fastp.py` | `.dev/ci`, pinned fastp below |
| Small-RNA cutadapt route | `.dev/ci/bin/python -m pytest -q smallrna/.tests/test_cutadapt.py` (read outcomes need cutadapt 5.2 on `PATH`, e.g. `.dev/ci/bin/pip install cutadapt==5.2`; they skip otherwise) | `.dev/ci` |
| Small-RNA `quant.method` selection, route guards, the delivered route, biocore 2.0 and its competing-origin evidence, UNITAS execution, UNITAS feature counts and reads per RNA class, the shared RNA class map, UNITAS reference checks, UNITAS modification tables, bowtie spike-in counts, kit metadata in the report header | `.dev/ci/bin/python -m pytest -q smallrna/.tests/test_quant_methods.py smallrna/.tests/test_route_guards.py smallrna/.tests/test_biocore_assign.py smallrna/.tests/test_biocore_route.py smallrna/.tests/test_biocore_competitors.py smallrna/.tests/test_run_unitas.py smallrna/.tests/test_bfq_unitas_links.py smallrna/.tests/test_bfq_route.py smallrna/.tests/test_unitas_tables.py smallrna/.tests/test_unitas_feature_counts.py smallrna/.tests/test_unitas_ncrna.py smallrna/.tests/test_rna_classes.py smallrna/.tests/test_unitas_reference.py smallrna/.tests/test_unitas_modifications.py smallrna/.tests/test_spikein_bowtie.py smallrna/.tests/test_kit_metadata.py` (the spike-in read outcomes need bowtie 1.x on `PATH`; they skip otherwise) | `.dev/ci` |
| Small-RNA benchmark: its routes (miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq, biocore_htseq, biocore_miraligner), their references and records, what it reads from a project, its evaluation, datasets, DE and usage steps, and where its code must agree with production's | `.dev/ci/bin/python -m pytest -q -n auto smallrna/benchmark/.tests` (read outcomes need cutadapt 5.2 on `PATH`) | `.dev/ci` |
| Small-RNA benchmark workflow, dry run on the test project | `.dev/ci/bin/python smallrna/benchmark/.tests/bench_fixture.py <dir>`, then `.dev/ci/bin/snakemake -n -p --cores 1 -s smallrna/benchmark/benchmark.smk -d <dir> benchmark_all` | `.dev/ci` |
| Small-RNA AnnData | `.dev/anndata/bin/python -m pytest -q smallrna/.tests/test_create_anndata.py` | `.dev/anndata` |
| Small-RNA isomiR placement, mirGFF3, the UNITAS mirGFF3 step (with its dry run), the route's mirGFF3 as mirtop reads it, and the matures' genome loci | `.dev/ci/bin/python -m pytest -q smallrna/.tests/test_mirgff3.py smallrna/.tests/test_unitas_mirgff3.py smallrna/.tests/test_unitas_mirtop.py smallrna/.tests/test_mirna_loci.py` (one mirtop test needs mirtop installed; it skips otherwise) | `.dev/ci` |
| Small-RNA MuData object and its validator; its analytical representations and the DE analysis's step that writes them; joining knowledge-resource sets to it | `.dev/anndata/bin/python -m pytest -q smallrna/.tests/test_smallrna_mudata.py smallrna/.tests/test_smallrna_representations.py smallrna/analysis/.tests/test_representation.py smallrna/.tests/test_smallrna_knowledge.py` (skipped without `mudata`) | `.dev/anndata` with `mudata==0.4.1` |
| R readers against Python's, with the comparison of `common/.tests/anndata_r.py`: the small-RNA MuData object (`common/scripts/read_h5mu.R`: `read_h5mu_modality` per modality, `read_h5mu_shared` for the file-level `uns`), single-cell's filtered AnnData (`anndataR::read_h5ad`) | `ANNDATA_RSCRIPT=<Rscript> .dev/anndata/bin/python -m pytest -q smallrna/.tests/test_smallrna_mudata_r.py` and `ANNDATA_RSCRIPT=<Rscript> .dev/ci/bin/python -m pytest -q singlecell/.tests/test_anndata_r.py`, where `<Rscript>` runs `Rscript` in the `r-analysis` image of `docker.config` with the test's temporary directory and the checkout mounted, as `.github/scripts/Rscript-r-analysis` does in CI (skipped without it) | `.dev/anndata` with `mudata==0.4.1`; `.dev/ci` (scanpy) |
| Small-RNA DE analysis entry (dry runs in a bare workspace) | `.dev/ci/bin/python -m pytest -q smallrna/analysis/.tests/test_de.py` | `.dev/ci` |
| Small-RNA DE engine on simulated objects, its `isomir` and `usage` types on simulated compositions | `DE_RSCRIPT=<Rscript> .dev/anndata/bin/python -m pytest -q --basetemp=<dir> smallrna/analysis/.tests/test_de_engine.py smallrna/analysis/.tests/test_de_usage.py`; `<Rscript>` needs edgeR, limma, jsonlite, anndataR and rhdf5 (the `r-analysis` image), and must see `<dir>` (skipped without `mudata` or `DE_RSCRIPT`) | `.dev/anndata` |
| Small-RNA report figures (PCA, top miRNAs) | `python -m pytest -q smallrna/.tests/test_report_figures.py`; the figure tests need scanpy 1.12.3 and anndata 0.13.3.post0 (the `scanpy` image), the dry runs need `.dev/ci` | scanpy image versions |

Pick the rows for the areas you changed; the [area map](architecture.md#area-map) shows where each area's source and tests live.
Before handoff, run every check whose area the change touches and dry-run the workflows the change can affect:

- a change inside `<workflow>/`: that workflow;
- a change to a shared file in `gcfdb/` or `common/`: the workflows that include it, directly or through another include (`grep -rl '<file name>' --include='*.smk' --include='*.db' .`);
- a change that reaches most workflows (configuration merging, `src_gcf`, `test-all.sh` itself): `test-all.sh`.

CI runs every workflow's dry run on each PR commit (small RNA's for the changes it covers, which include every shared file), so the full sweep need not be repeated locally.

### Small-RNA fastp regression

The small-RNA fastp regression test runs only fastp 0.20.1 on tiny synthetic FASTQs in pytest-owned temporary directories.
It does not run alignment/quantification, containers, real fixtures or SMTP.
Prepare the binary once (the same checksum is enforced in CI):

```bash
mkdir -p .dev/bin
# opengene.org, else the Internet Archive's copy of the same file; installed only when it passes the pinned checksum
sum=7860c80dea92c42ee0583544aa66057a7ce1ad1c37b99a22557bdb7f4c9497e3
for url in https://opengene.org/fastp/fastp.0.20.1 \
           https://web.archive.org/web/2024id_/https://opengene.org/fastp/fastp.0.20.1; do
  curl -fsSL "$url" -o .dev/bin/fastp.part && echo "$sum  .dev/bin/fastp.part" | sha256sum -c --status - &&
    mv .dev/bin/fastp.part .dev/bin/fastp && chmod +x .dev/bin/fastp && break
done
rm -f .dev/bin/fastp.part
echo "$sum  .dev/bin/fastp" | sha256sum -c -
```

Set `FASTP_0201` as shown in the check table. Without it, read-outcome cases skip explicitly;
configuration, reporting-unit and dry-run cases still run. CI always supplies the pinned executable.
See the [small-RNA fastp route](../smallrna/README.md#fastp-route) for the route and its former kit options.

### `test-all.sh`

`test-all.sh` dry-runs `multiqc_report` with `-n -p --cores 1` in each of `smallrna`, `singlecell`, `metagenome`, `rnaseq`, `microbiome`, `default` and `wgs`.

- It resolves the checkout from its own location, so it can be run from any directory.
- It stops with exit status 2 before running anything if `snakemake` is not on `PATH` or a fixture directory is missing.
- It attempts every workflow, keeps Snakemake's output, names the failed workflows at the end and exits 1 if any dry run failed.
- It removes only `.snakemake/` directories that the run created.

`singlecell` fails with `ModuleNotFoundError` unless the singlecell test requirements are installed. That is why `.dev/ci` includes them.

#### Keep the output in a log

`-p` prints every planned shell command of seven workflows. A coding agent should not read that into its context when only the result is needed.
Write the output to a git-ignored log and read back the exit status and the summary line.
The subshell keeps `test-all.sh`'s exit status as the command's own, also under `bash -e`, without exiting an interactive shell:

```bash
(
    status=0
    PATH="$PWD/.dev/ci/bin:$PATH" bash test-all.sh > .dev/test-all.log 2>&1 || status=$?
    printf 'test-all.sh exit %s\n' "$status"
    tail -n 1 .dev/test-all.log
    exit "$status"
)
```

- Exit 0: the summary line confirms all seven workflows. There is no need to read the full log for routine pass/fail verification; inspect warnings or planned commands when they are relevant to the change.
- Exit 1: the summary line names the failed workflows. `grep -n '^=== ' .dev/test-all.log` lists where each workflow's section starts and which failed; read only the failed sections.
- Exit 2: the last lines name the missing `snakemake` or fixture directory.

The log is retained diagnostic output, not a complete record: it does not capture the outer invocation, source revision, environment or final exit status, and the next run overwrites it.
Keep the exact commands, revisions, environments and results in the PR's verification summary, as [CONTRIBUTING.md](../CONTRIBUTING.md#verify) requires.

### One workflow by hand

```bash
cd rnaseq/.tests
../../.dev/ci/bin/snakemake -n -p --cores 1 multiqc_report
```

To try a real project layout instead of the fixture, use the [standalone recipe](../README.md#running-standalone).

## CI

Each file in [.github/workflows](../.github/workflows) runs once per pull-request commit (`pull_request`) and on pushes to `bfq-dev` and `main`; a branch without a pull request gets no CI run.
The two small-RNA files run only for the changes they cover, by `paths:`:

- `test-small-rna.yml` (production) runs for any change except one that touches only other workflows' folders, `docs/`, Markdown, other CI files, or the benchmark (`smallrna/benchmark/`) apart from its two contract test files. A new shared file therefore runs it.
- `test-small-rna-benchmark.yml` runs for changes under `smallrna/benchmark/` (not Markdown alone), weekly on the default branch, and on request (Actions, Run workflow).
- Production changes run the benchmark's contract with production: its tests `test_project_files.py` (what the benchmark reads from a project) and `test_production_agreement.py` (where the benchmark's code must agree with production's), and the `benchmark_all` dry run on the test project, which loads production's configuration, gcfdb modules and test fixture. Not the benchmark's other tests: a production change that breaks only those (an organism-specific shared table, a helper only another benchmark test imports) is found in the weekly run or the next benchmark change.
- `bfq-dev` has no branch protection or required checks, so a workflow skipped by its paths blocks nothing.

| File | Job | Python | Snakemake | Runs |
| --- | --- | --- | --- | --- |
| `test-default.yaml` | `build` | 3.11 | 9.7.1 | MultiQC tests, `.tests` (configuration and `test-all.sh` harness), `default` dry run |
| `test-rna-seq.yaml` | `build` | 3.11 | 9.7.1 | `rnaseq` dry run |
| `test-single-cell.yaml` | `build` | 3.11 | 9.7.1 (`singlecell/.tests/requirements.txt`) | `singlecell` dry run, singlecell pytest selection |
| `test-single-cell.yaml` | `anndata-r-reader` | 3.12 | none | the filtered AnnData written with the scanpy image's versions, read in the `r-analysis` image of `docker.config` |
| `test-small-rna.yml` | `build` | 3.11 | 9.7.1 | `smallrna` dry run, synthetic fastp 0.20.1 and cutadapt regressions, the small-RNA pytest selection, the DE entry's tests (`smallrna/analysis/.tests`), the benchmark's contract tests and its `benchmark_all` dry run |
| `test-small-rna.yml` | `anndata-regression` | 3.14 | none | small-RNA AnnData and MuData pytest, with the DE analysis's representation step; the R reader test, two DE engine tests on objects (a fit, and the stop without the records the fit names) and the engine's `isomir` and `usage` tests (`test_de_usage.py`) in the `r-analysis` image of `docker.config` |
| `test-small-rna.yml` | `report-figures` | 3.12 | none | the report figures with the scanpy image's versions |
| `test-small-rna-benchmark.yml` | `build` | 3.11 | 9.7.1 | every test in `smallrna/benchmark/.tests`, and the `benchmark_all` dry run on the test project |
| `test-metagenome.yaml` | `bracken-database` | 3.11 | 9.7.1 | `metagenome/.tests`, `gcfdb/.tests` |
| `test-metagenome.yaml` | `build` | 3.11 | 9.7.1 | `metagenome` dry run |
| `test-microbiome.yaml` | `build` | 3.11 | 9.7.1 | `microbiome` dry run |
| `test-wgs.yaml` | `build` | 3.11 | 9.7.1 | `wgs` dry run |
| `test-qiaseq.yaml` | `paired-reads` | 3.11 | 9.7.1 | QIAseq pytest (installs `pigz` with `apt-get`) |

- `wgs/.tests/test_bfq_qc.py`, `singlecell/.tests/test_tcr_workflow.py` and `singlecell/.tests/test_immune_config.py` are not run by CI. Run them locally when you change those areas.

## What the checks prove

| Evidence | Shows | Does not show |
| --- | --- | --- |
| Dry run (`snakemake -n`, `test-all.sh`) | Configuration loads, includes resolve and Snakemake can build the job graph to `multiqc_report` | That tools run, containers start, references download, the report renders, or results are scientifically correct |
| Unit and regression tests | The specific behaviour each test asserts, on synthetic inputs | Behaviour of real data, real containers or BFQ |
| CI success | The checks above passed in CI's environments | Anything beyond them |

Running real workflows, containers, reference downloads and BFQ integration is outside the local checks.
When a change affects behaviour that only those can show, say so in the PR and leave that verification to the maintainers' integration process.

## Test fixtures and data

- `<workflow>/.tests/` contains each workflow's dry-run fixture: `Snakefile`, `config.yaml`, `pep/`, and empty FASTQ placeholders under `data/raw/fastq/`. Some fixtures also have `data/tmp/sample_info.tsv` or small reference files.
- Fixtures use clearly synthetic identifiers, for example projects `GCF-0000-00N`. Keep config, PEP and `sample_info.tsv` consistent when you change them, and preserve the relationships the tests rely on: sample sets, paired mates, groups and quoting edge cases.
- Unit tests create their own inputs in temporary directories. They must not depend on files outside the checkout or on network access at test time.
- Never add real project, sample, run or instrument identifiers, customer metadata, facility paths or credentials ([AGENTS.md](../AGENTS.md#public-repository-content)).

## Isolation

- Keep environments, caches and outputs under `.dev/` or an invocation-owned temporary directory.
- Run independent tasks in separate checkouts or worktrees, each with its own `.dev/`.
- Dry runs create `.snakemake/` and empty directories under `data/` in the fixture directory. `test-all.sh` removes the `.snakemake/` it creates. `.snakemake/` is ignored by Git.
- Do not point `GCF_EXT` at a shared reference store for local checks. The checks do not need references, and a dry run must not depend on what a shared store contains.
