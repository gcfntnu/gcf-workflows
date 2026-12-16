# MultiQC configuration

`--sample-info` supplies the authoritative sample metadata for General Statistics.
The TSV must contain nonblank, unique `Sample_ID` values. IDs are compared as exact
text: `001` and `1` are distinct, and identifiers such as `NA` or `NULL` are literal
values. Text metadata, including `External_ID`, retains leading zeros and is not
inferred as numeric or missing. Empty metadata cells are omitted or displayed blank.

The YAML file passed to `--project-config` supplies report headers and column descriptors.
When the project has no `libprepkit`, the report header records `Lib prep kit: none`.
Columns explicitly described with `dtype: numerical` use numeric values rounded to
two decimal places; missing-value tokens in those columns display blank, while
annotations such as `<1` remain intact. `Sample_ID` and `External_ID` always remain
text. Sample rows and metadata values are never reconstructed from the config.

`create_mqc_config.py` records the workflow branch and full commit ID in the existing
`Analysis pipeline` entry. Git resolves the revision in `--repo-dir`, preserving slash-containing
branch names and supporting packed refs and linked worktrees. Detached checkouts use the commit ID
in the report's tree URL. No branch is inferred from tags or remote refs.

The script requires the `git` executable in its runtime environment, including the container used
by `multiqc_config`. The workflow checkout's Git metadata must be readable. Linked worktrees also
need access to their shared Git directory inside the container. Missing Git, invalid repositories,
and checkouts without a commit fail explicitly rather than producing unknown or incorrect provenance.

The focused checks create temporary Git repositories and execute the CLI with YAML and TSV
inputs. Synthetic Snakemake dry-runs exercise the shared report command, all seven module selections,
report/configuration paths, search directories and explicit project overrides.
They do not run scientific analysis or download containers. They run in the default CI job;
the command and environment are in the [development guide](../../docs/development.md#run-the-checks), and they also need the `git` executable on `PATH`.

A server run of an affected project's `multiqc_config` and `multiqc_report` targets in the normal container
environment would establish that both `.multiqc_config.yaml` and the rendered report record the full commit ID
returned by `git -C <workflow-checkout> rev-parse HEAD`, with the full branch name in the tree URL for a checkout on a
branch, or that commit in the tree URL for a detached checkout. Completed targets alone do not show this, and neither
do the synthetic checks.
A resumed BFQ workdir reports from its own `src/gcf-workflows` copy, not the installed checkout
([README](../../README.md#how-a-workflow-runs-under-bfq)).

## Delivered reports

All seven workflow profiles hide analysis-directory paths in the report header and disable MultiQC’s AI controls.
The introduction describes the project delivery. For small RNA it points to the count tables, MuData object and quantification settings.
Single-end FastQC plots use the sample ID. Paired-end plots label each mate separately.

## Upstream MultiQC with the GCF extension

The [root image mapping](../../docker.config) gives the reporting default for this checkout. For a new release,
select the published version tag using the [MultiQC update procedure](../../docs/suite.md#add-or-change-a-multiqc-module).

### Issue 318 adoption record

Issue 318 selected the candidate `gcfntnu/gcf-multiqc:1.35-gcf0.1.0-rc4-issue7` by its registry digest:

```text
gcfntnu/gcf-multiqc@sha256:d6acc3ebe9eb23323cfd37ef730c988f0ae2c0d51d7629b04ebe7bbd614778ab
```

It packages upstream MultiQC 1.35 and the
[GCF extension](https://github.com/gcfntnu/gcf-multiqc) 0.1.0rc4
at source revision `90d3e253f2f837c6779b3c77aa5422f5a9bae117`
([plugin PR 8](https://github.com/gcfntnu/gcf-multiqc/pull/8)).
The tag is a readable release label; the digest identifies the candidate to evaluate.
GCF fastp reports omit the overrepresented-sequence chart and top-sequences
table. Raw fastp data, the other QC sections and FastQC overrepresentation
remain available. Native fastp with `gcf_compatibility: false` retains upstream's
displays. All 123 plugin reporting tests passed inside the built image, including
flat-image rendering; manual project-report acceptance remains pending.
Image preparation is tracked in [gcf-docker issue 34](https://github.com/gcfntnu/gcf-docker/issues/34)
and this mapping in [issue 318](https://github.com/gcfntnu/gcf-workflows/issues/318).
The configuration generator continues to use `docker.default`.
The shared report rule retains its existing CLI, profile module lists, `.multiqc_config.yaml` input,
`multiqc_<project>.html` output, and log/figure search paths.
The curated `sample_info.tsv` remains authoritative for report metadata.

Workflow image defaults are loaded from the workflow checkout actually used by the invocation.
An explicit `docker.multiqc` in project configuration takes precedence over this default, as do
explicit profile module selections. Audit those overrides when preparing an acceptance run.
BFQ's `GCF_WORKFLOWS_DOCKER_CONFIG` selects the image mapping for its standalone wrapper;
it does not change a Snakemake project's configuration.

### Preparing the later build and acceptance run

This branch prepares adoption; it does not establish report parity on operational inputs.
For an evaluation build or runtime checkout, select the reviewed head of
`issues/318-multiqc-no-overrepresentation`, record its full commit ID, and verify that the packaged workflow
checkout and `docker.config` match that revision.
Use the same reviewed image mapping when evaluating BFQ's standalone wrapper,
via `GCF_WORKFLOWS_DOCKER_CONFIG` if needed. This does not change project overrides.
Record the BFQ revision, workflow revision, effective project overrides and resolved image digest
alongside the eventual acceptance results. A branch name alone does not identify reproducible inputs.

Retained recovery workdirs may contain their own `src/gcf-workflows` and saved configuration.
Updating the installed checkout does not update those copies or remove saved image overrides.
For acceptance, create a separate local copy of the retained workdir and report inputs,
then explicitly select the reviewed workflow revision and mapping in that copy.
Keep existing operational reports and source inputs untouched.

Compare generated configuration and reports against copied legacy outputs, including sample identity,
General Statistics, custom content, module sections, report filenames and diagnostic warnings.
Parse is required acceptance coverage.
QIIME2 and legacy mkfastq are deprecated for this migration's acceptance scope;
STARsolo has low testing priority. Their current selections and compatibility adapters are retained.
The other active profile modules still need operational report checks appropriate to their usage.
Synthetic dry-runs validate orchestration only; they cannot establish numerical or visual report parity.

### Rollback

The previous reporting image is `gcfntnu/gcf-multiqc:1.35-gcf0.1.0-rc4`, pinned as
`gcfntnu/gcf-multiqc@sha256:2c356684c03d24c11e63be5724d4f107c253eccd8be98c236952bd3df5435878`.
Before evaluation, record the prior workflow/BFQ revisions and effective image configuration.
To roll back a separate evaluation workdir, restore those reviewed revisions/configuration or set its
explicit `docker.multiqc` to the previous image, including the mapping used by the standalone BFQ wrapper.
Restore any retained workflow copy separately, and regenerate reports only into the evaluation outputs.
No changes to the legacy MultiQC fork are required by this migration.

## Acceptance checkpoint

The previous rc4 candidate passed fresh server integration across seven fixtures, with
eight project and seven sequencing reports accepted against source inputs and
matched legacy renders. [The acceptance record](https://github.com/gcfntnu/gcf-docker/blob/multiqc/upstream-plugin-candidate/gcf-multiqc/VALIDATION-RC4.md)
records that artifact and its tested boundaries. This historical evidence does
not establish acceptance of the issue-7 candidate. Its image-level reporting
checks passed; manual report review, merges, production promotion and deployment
remain separate steps.
