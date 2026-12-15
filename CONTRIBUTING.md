# Contributing to gcf-workflows

The goal is that a developer and their coding agent can take a bounded issue from a clean checkout to a reviewable PR without another developer's chat history.
Review, merging, production promotion and deployment are separate, deliberate steps.

| Need | Reference |
| --- | --- |
| Prepare environments and run the checks | [Development guide](docs/development.md) |
| Find where code lives and which tests cover it | [Architecture](docs/architecture.md) |
| Understand configuration merging and paths | [Configuration](docs/configuration.md) |
| Understand the companion repositories and shared interfaces | [Suite relationships](docs/suite.md) |
| Formatting, Snakemake conventions and public-content rules | [AGENTS.md](AGENTS.md) |
| Overview, outputs, standalone runs, production branches | [README](README.md) |

## Choosing a PR target

**If every follow-up were postponed, could we support the state this change
leaves on `bfq-dev`?** A self-contained fix or compatible
improvement can branch from and target current `bfq-dev`. Give a known upstream
regression priority for a verified fix or revert.

When planning the board, look for issues that depend on each other. Issues in
the same workflow can have independent PRs. For a shared delivery, agree on
the outcome and PR targets before implementation.

1. Use one tracking issue (an existing issue is fine). Name the outcome, who will
   verify it, the contributing issues and companion PRs, and what an operator
   should be able to observe. If the outcome is unclear, agree on it before implementation.
2. Create a short-lived `delivery/<outcome>` branch from current `bfq-dev`. Base
   each component branch on it and target it with the component PR. Keep reviews small,
   bring in upstream changes regularly, and exercise the first complete path early.
3. Open one PR in this repository from the delivery branch to `bfq-dev` and
   link any companion PRs in their own repositories. Bring the candidate up to date
   with upstream, review the combined diff, and run the applicable checks.
   Record the revisions tested, any companion merge order, and acceptance results.
   A known regression in a supported path blocks upstream merge. Production
   promotion is a later decision.

For example, a report reader that accepts both the old and new input formats
can land on its own. If switching the workflow writer would break the installed
report reader, track the writer, reader and expected report contents as one
delivery. Review them together so an unrelated fix can still branch from a
working `bfq-dev` while the format change is in progress.

## Start a bounded task

1. **Read the issue.** Identify the intended behaviour, the affected workflows and interfaces, and the relevant source and tests ([area map](docs/architecture.md#area-map)).
2. **Check for overlapping work.** Look at open PRs and issues that touch the same files or interfaces. Record dependencies on other tasks in the issue or PR; a branch name alone is not a coordination record.
3. **Branch from the chosen PR target** in a separate worktree or clone. Use a unique branch name that references the issue.

   ```bash
   git fetch origin
   pr_target=bfq-dev  # For a component, use delivery/<outcome> here.
   git worktree add -b issues/NUMBER-short-description ../gcf-workflows-NUMBER "origin/$pr_target"
   cd ../gcf-workflows-NUMBER
   ```

   Do not work directly on `bfq-dev` or `main`.
4. **Inspect an existing checkout before editing.** Check `git status --short` and `git rev-parse HEAD`. Keep unrelated edits; never reset or clean another task's work.
5. **Prepare `.dev/`** in that checkout ([development guide](docs/development.md#prepare-local-environments)).

## Implement

- **Stay in scope.** Keep changes bounded to the issue. Record functional defects found along the way as separate issues instead of fixing them incidentally. Do not bundle unrelated reformatting or dependency modernization.
- **Follow `AGENTS.md`.** That includes the Snakemake directive order, `shell:` calling scripts through `params.script`, semantic line breaks, and fail-fast workflow logic without fallbacks that hide misconfiguration.
- **Preserve contracts unless the issue changes them:**
  - output paths
  - the `multiqc_report` target
  - the `BFQ_INTERIM` delivery layout
  - the shared configuration files and the keys other repositories read ([suite.md](docs/suite.md#interfaces-provided-by-gcf-workflows))
  - the reference root contract
- **Configuration.** Shared defaults go in `main.config`, workflow-specific ones in `<workflow>.config`; a workflow config cannot override `main.config` ([merge order](docs/configuration.md#effective-precedence)).
- **Reference getters** resolve outputs under `EXT_DIR`. They never assign it or hardcode an absolute root (`gcfdb/.tests` checks this).
- **Containers.** Set `container:` on each rule, never at workflow level; download rules that call `wget` or `curl` have none ([rules and containers](docs/architecture.md#rules-and-containers)).
- **Tests.** Add regression coverage that proves the changed behaviour, using synthetic inputs in temporary directories. Fixture changes must keep config, samples.tsv and `sample_info.tsv` consistent.
- **Documentation.** Update the relevant documentation in the same PR as the behaviour it describes.
- **Public content.** Use only synthetic identifiers and general descriptions in code, fixtures, commits, issues, PRs and logs ([AGENTS.md](AGENTS.md#public-repository-content)). Site-specific settings, real fixtures and operational procedures do not belong in this repository.

## Coordinate with companion repositories

A change that alters what another repository reads, or that needs a change there, is a cross-repository change ([suite.md](docs/suite.md)):

| Change | Also involves |
| --- | --- |
| `libprep.config` entries or fields | gcf-tools, if selection or validation rules change; gcf-bfq, if the orchestration contract changes |
| Image keys in `docker.config` | gcf-docker (publishes the image); gcf-bfq, for the tools it runs itself |
| MultiQC modules or report inputs | gcf-multiqc and gcf-docker; gcf-bfq, if its sequencing report is affected |
| `demultiplexing.config` | gcf-bfq |
| The `multiqc_report` target, `BFQ_INTERIM` layout or workdir layout | gcf-bfq and gcf-tools |

- Link the issues or PRs in each participating repository. Choose its PR target using its own contribution guidance and the [suite branch map](docs/suite.md).
- State the merge order when one change depends on another.
- Do not extend a gcf-workflows issue into a companion repository's implementation without that scope being agreed.

## Verify

Run the checks for every area the change touches, and the dry run of each workflow the change can affect ([development guide](docs/development.md#run-the-checks)).
CI dry-runs the workflows on every PR commit (small RNA's when the change can reach it); run `test-all.sh` locally when the change reaches most workflows, e.g. configuration merging or `src_gcf`.
Record exact commands, environments and results. An aggregate "all green" is not enough.

Local checks are dry runs and unit tests on synthetic data. They do not show that tools run, containers start, reports render or results are scientifically correct.

If a claim needs real execution, say what the available checks leave open.
Authors, reviewers and coordinating agents may recommend a server run in the issue
or PR. Identify the question and the result that would answer it. A human maintainer
decides whether and when to authorize the run and whether the merge should wait.
Use the [server integration instructions](AGENTS.md#server-integration-operations)
and relevant fixture guides to carry out an authorized run.

## PR and handoff

Commit at logical checkpoints and push the issue branch. Open the PR against its chosen target.
Describe the problem and the resulting behaviour first, then include:

- the issue(s), the base commit and the head commit
- the changed behaviour and the affected files, interfaces and contracts
- for cross-repository work, the companion issues or PRs and the merge order
- the environments, exact check commands and their results, separating failures that were observed from checks that were not run
- the limits of the evidence and any server checks recommended or requested
- confirmation that the complete diff was reviewed for public-content suitability

Reference the tracking issue and component issue in PRs to a delivery branch.
Use `Closes #NUMBER` in the PR to `bfq-dev` for each issue it actually completes.
After the upstream merge, verify closure and link the merged PR when closing a completed issue manually.

Address review findings in new commits, reply to each review thread with what changed, and update the PR description so it matches the final change.
Merge only an approved head with passing CI.

## Promotion to production

`bfq-dev` is the integration branch. **`main`** is the production branch: BFQ production images are built with gcf-workflows `main`.

- Promotion is a separate PR from `bfq-dev` to `main`. Use a regular merge so the two branches keep their shared history.
- Merging to `main` does not deploy anything. Building and deploying a BFQ image belongs to the BFQ release process (see the gcf-bfq README).
- A successful local check never merges, promotes or deploys.
