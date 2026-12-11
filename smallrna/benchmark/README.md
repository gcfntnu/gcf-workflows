# Small-RNA quantification benchmark

**Status: finished** ([#745](https://github.com/gcfntnu/gcf-workflows/issues/745)). The benchmark guided the choice of
the default routes and is not kept in step with production. Its tests run only when its files change or on request,
not on production changes. They last passed against production at
[`09f387cd`](https://github.com/gcfntnu/gcf-workflows/commit/09f387cdc05e4f173134e11ba9a33079bad296e9): check out that
commit to rerun it.

Compares small-RNA quantification methods on datasets with a known truth, and makes adding a method or a dataset a
small change ([#338](https://github.com/gcfntnu/gcf-workflows/issues/338)): the smallrna workflow's official routes,
UNITAS and biocore 2.0, which a project's `quant_all` runs and which are evaluated from the tables their MuData objects
export, and the routes compared with them (miRge3, mirflowz, TEsmall, tiny-count, nf-core/smrnaseq,
biocore_htseq, biocore_miraligner), which run in the benchmark's own workflow on the reads that run filtered
([routes.md](routes.md)). Both run as rules, never the
tools directly, so the benchmark measures what a project would get.
Its datasets are not run in CI; its code and workflow are tested in `smallrna/benchmark/.tests/`, by CI's
`test-small-rna-benchmark.yml` when the benchmark changes and on request.

| Page | Contents |
| --- | --- |
| [datasets.md](datasets.md) | The dataset declarations, the synthetic generators, `fill` and `prepare` |
| [routes.md](routes.md) | How the benchmark workflow's routes run, their settings and references |
| [evaluation.md](evaluation.md) | What `evaluate`, `summary`, `depth` and `imbalance` read, check and write |
| [metrics.md](metrics.md) | What each metric means, per dataset kind |

## Two layers

The benchmark answers two questions, and keeps them apart:

- **Quantification** (layer 1): how close are a route's counts to the truth, and to each other? Routes and route
  settings vary; everything downstream is fixed. `report.md`, the summary's **Overview** (one row per route) and the
  metrics without a test prefix: recovery, misassignment, oracle errors, linearity, knockouts, classes, isomiRs,
  detection, agreement, detection by depth, runtime and memory.
- **Downstream** (layer 2): given the count tables, how do analysis choices perform? The test and the normalisation
  vary; routes are one factor. `de.md`, the summary's **Analysis overview** (one row per test and normalisation), the
  metrics with a test prefix (`edger_*`, `edger_glm_*`, `voom_*`) and the normalisation arms (`.workflow`, `.fixed`,
  `.tmm`, `.rle`, `.tmmwsp`), `imbalance` and `depth --de`.

They meet in **the preset**: one fixed analysis (limma-voom on edgeR's TMMwsp factors, the miRNAs `filterByExpr`
keeps; [evaluation.md](evaluation.md#the-preset)) under which DE results measure the counts. Its main-set `voom_*`
metrics are in both layers: in short in
`report.md` and the Overview's "DE under the preset", in full in `de.md`. A DE anomaly in one route under the preset
points to its counts; one shared by all routes, or that changes with the test or normalisation, to the data or the
analysis.

## How to run

1. **Reference** (synthetic datasets). A reduced reference (a few chromosomes) lets mirflowz run on a workstation. It goes to
   `EXT_DIR/benchmark/references/<name>/`, the place the dataset declaration names:

   ```bash
   python smallrna/benchmark/reduce_reference.py \
       --genome https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.chromosome.19.fa.gz \
       --gtf https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz \
       --mirna-gff https://www.mirbase.org/download_version_genome_files/23.1/mmu.gff3 \
       --mature https://www.mirbase.org/download_version_files/23.1/mature.fa \
       --species mmu --chromosomes 19 --output "$EXT_DIR/benchmark/references/mmu-chr19"
   ```

   UNITAS and miRge3 match reads by sequence and use their normal references from `EXT_DIR`.
   Datasets of public runs are downloaded once with `benchmark.py fill` ([datasets.md](datasets.md)).
2. **Project.** `benchmark.py prepare` writes a smallrna project from a declaration: configuration (organism, kit,
   `quant.method: unitas,biocore`), the benchmark workflow's configuration (`benchmark/config.yaml`: the other routes, the
   reduced reference as `db.mirflowz.custom`), sample table, reads and the truth table
   (its options: [datasets.md](datasets.md#preparing-a-project)):

   ```bash
   python smallrna/benchmark/benchmark.py prepare --dataset smallrna/benchmark/datasets/synthetic_mmu_chr19.yaml \
       --project <project> --ext-dir "$EXT_DIR"
   ```
3. **Run** `snakemake quant_all unitas_export biocore_export --notemp` in the project, as for any project on that
   machine (containers, cores, resources): the two export targets write the tables the evaluation reads from each
   route's object (`quant/<route>/export/`, the code that writes `bfq/exprs`; `quant_all` does not request them). Then
   the benchmark workflow with the same settings
   (`snakemake -s smallrna/benchmark/benchmark.smk -d <project> benchmark_all`; [routes.md](routes.md)). Its routes
   read the workflow's temporary filtered reads, as does the evaluation (and, for biological datasets, the cutadapt
   reports; `evaluate` checks those before writing anything). After a complete run without `--notemp`, rerun with
   `--notemp --forceall`, after a dry run: forcing jobs can rebuild shared references under `EXT_DIR`
   ([routes.md](routes.md#running-them), shared references).
4. **Evaluate.** `benchmark.py evaluate --project <project>` writes `<project>/benchmark/`, with the metrics, the
   report and their records ([evaluation.md](evaluation.md#outputs)). Datasets that declare `de:` add a DE step
   (`de.smk`, then `evaluate --de`), and a declaration with `synthetic.usage` an isomiR usage step (`usage.smk`, then
   `evaluate --usage`): [evaluation.md](evaluation.md#differential-expression).
5. **Summary** of several evaluated projects, as Markdown or a single HTML file
   ([evaluation.md](evaluation.md#summary)):

   ```bash
   python smallrna/benchmark/benchmark.py summary --projects <project> [<project> ...] --output summary.html
   ```
6. **Depth**: sequencing-depth curves of an evaluated biological or mixture project
   ([evaluation.md](evaluation.md#depth)):

   ```bash
   python smallrna/benchmark/benchmark.py depth --project <project> [--output <dir>] [--depths 500k,1M,2M,4M,8M,16M,32M] [--seed 1] [--cpm 0.1] [--per-million mirna|filtered] [--plot] [--classes [--jobs N]]
   ```
7. **Depth imbalance**: a stress test of the normalisation arms
   ([evaluation.md](evaluation.md#depth-imbalance)):

   ```bash
   python smallrna/benchmark/benchmark.py imbalance --project <project> [--output <dir>] [--ratios 1.5,4] [--arms workflow,fixed,tmmwsp] [--seed 1]
   snakemake -s <repo>/smallrna/benchmark/de.smk -d <output> --config de=de --use-apptainer --cores 16
   python smallrna/benchmark/benchmark.py imbalance --project <project> [--output <dir>] [--ratios 1.5,4] [--arms workflow,fixed,tmmwsp] [--seed 1] --de
   ```
