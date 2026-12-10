# gcfdb

Snakemake rules that download, check and build reference data under `EXT_DIR`.

## Getters

The getters this page or a linked page describes. Defaults are in [main.config](../main.config); a kit entry or the
project can set other values, and a workflow's configuration file fills only keys still missing
([precedence](../docs/configuration.md#effective-precedence)).
The other getters in this folder are described, where at all, in their file's docstring.

| Getter | Resource and identity | Default | Read by | Documented in |
|---|---|---|---|---|
| [`ensembl.db`](ensembl.db) | Genome FASTA and GTF, `EXT_DIR/ensembl/release-<release>/<organism>/<assembly>/` | `db.ensembl.release` (`116`): the release for vertebrates and the assembly lookup; other Ensembl divisions download and store under `db.ensemblgenomes.release` (`56`) | Reference selection ([`reference_db.db`](reference_db.db)) with `db.reference_db: ensembl` | [Paths](../docs/configuration.md#paths) |
| [`10xgenomics.db`](10xgenomics.db) | 10x bundles, `EXT_DIR/10xgenomics/release-<release>/<organism>/<assembly>/` | `db.10xgenomics.release` (`2024-A`) | Reference selection with `db.reference_db: 10xgenomics`, for the organisms in the table below | [Below](#10x-gene-expression-reference-bundles) |
| [`custom_reference.db`](custom_reference.db) | `EXT_DIR/custom_reference/<organism>/<assembly>/`, from the release store | `db.custom_reference.assembly`, set by the project | Reference selection with `db.reference_db: custom_reference` | [Below](#resource-identity-and-test-overrides) |
| [`langmead.db`](langmead.db) | Kraken2 and Bracken database, `EXT_DIR/langmead/release-<release>/metagenome/<assembly>/`, and its RAM copy | `db.langmead.release` (`20260626`), `db.langmead.assembly` (`k2_pluspf`) | Shared Kraken2 screening, metagenome classification | [Below](#langmead-prebuilt-kraken-databases) |
| [`mirbase.db`](mirbase.db) | Hairpin and mature FASTA and the corrected GFF3 `anno/genes.<id>.gff3`, `EXT_DIR/mirbase/<organism>/release-<release>/` | `db.mirbase.release` (`23.1`) | smallrna: UNITAS with a miRBase dump (annotation, feature info, mirtop output), biocore 2.0, the matures' genome loci, the getters below; the benchmark | [miRBase GFF3 correction](#mirbase-gff3-correction) |
| [`mirbase_genome.db`](mirbase_genome.db) | Rat: miRBase placed on the genome by sequence, `anno/mirbase-<release>/genes.placed.<id>.gff3` under the genome's reference directory | `db.mirbase.release` (23.1 only) | Rat: the matures' genome loci, the extended features | [Rat placement](../smallrna/docs/mirbase-rat-placement.md) |
| [`mirbase_confidence.db`](mirbase_confidence.db) | miRBase's confidence class of each hairpin, `anno/confidence.<id>.tsv` under the miRBase release directory, from captured website pages in the release store, pinned in [`checksums/mirbase_confidence.sha256`](checksums/mirbase_confidence.sha256) | `db.mirbase.release`; captured for 23.1 only (human, mouse, rat), other releases have no table | smallrna: both routes' object (`uns['hairpins']`), as metadata only | The getter's docstring, [MuData contract](../smallrna/docs/anndata-contract.md) |
| [`gtrnadb.db`](gtrnadb.db) | GtRNAdb's high-confidence tRNA genes on the genome, `anno/gtrnadb-<set>/`, the set taken from the assembly | None; download SHA-256 and time recorded | The extended genome | The getter's docstring |
| [`rdna_genome.db`](rdna_genome.db) | One annotated 45S rDNA unit per organism and the genome's copies of it as a mask, `anno/rdna-<id>/` | None; units pinned by SHA-256 | The extended genome | The getter's docstring |
| [`extended_genome.db`](extended_genome.db) | Genome, GTF and Bowtie 2 index extended with the 45S unit and mature tRNAs, rDNA copies masked, `genome.extended-trna-rrna.<id>` beside the Ensembl genome | None | biocore 2.0 (alignment) | The getter's docstring, [biocore 2.0](../smallrna/docs/biocore-route.md) |
| [`extended_features.db`](extended_features.db) | featureCounts' annotation of the extended genome with miRBase's arms, `anno/features.extended-trna-rrna.mirbase-<release>.<id>.saf` and tables | `db.mirbase.release` | biocore 2.0 (counting) | The getter's docstring, [biocore 2.0](../smallrna/docs/biocore-route.md) |
| [`unitas.db`](unitas.db) | `UNITAS_refdump_<organism>` under `EXT_DIR/unitas/<release>/`, from the release store | `db.unitas.release` (`05-12-2026`) | smallrna: UNITAS | [Below](#small-rna-quantifier-references), [UNITAS route](../smallrna/docs/unitas-route.md) |
| [`mirbase_names.db`](mirbase_names.db), [`mirbase_collections.db`](mirbase_collections.db), [`transmir.db`](transmir.db), [`mirpathdb.db`](mirpathdb.db) | miRNA knowledge resources, named by digests | [Below](#mirna-knowledge-resources) | The name table: the other three getters, which resolve names with it. The prepared tables: no workflow rule; joined to a route's object with `smallrna_knowledge.py` | [Knowledge resources](../smallrna/docs/knowledge-resources.md) |

## Resource identity and test overrides

Resource rules resolve paths below `EXT_DIR`, selected by `config.ext_dir`,
`GCF_EXT`, or the default `data/ext` (see [utils.py](../utils.py)). A test setup
can reuse an existing resource tree while selecting a distinct release or
assembly. Keep reduced resources beside full resources under a different
identity; do not replace a full reference or database with test contents.

The values below describe configuration interfaces, not a site's selections.
Changing a test override does not change the suite's scientific defaults.

**Reduced custom references.** The custom-reference route uses this configuration shape (names are illustrative):

```yaml
db:
  reference_db: custom_reference
  custom_reference:
    assembly: ExampleAssembly_reduced
```

Together with the normalized organism name, the FASTA location is:

```text
<EXT_DIR>/custom_reference/<organism>/<assembly>/fasta/genome.fa
```

[`custom_reference.db`](custom_reference.db) obtains missing resources from the
configured `winecellar.url` under the matching `custom_reference` path. It does
not perform downsampling. A fixture preparation step can place a
verified derived FASTA at the selected resource path before the normal
[index rules](indexes.smk) are invoked. Required annotations remain separate
resources; a FASTA-only fixture is not sufficient for routes that need them.

For a reduced WGS fixture, retain intact reference sequences to preserve names
and coordinates, and select corresponding paired reads. Keep a deterministic
recipe with original/derived checksums and paired-read integrity checks. Build
indexes under the new assembly's paths using the existing rules. Validate
meaningful alignment and coverage rather than completion alone.

**Reduced classification databases.** A reduced database, such as the size-capped Langmead variant, changes
classification results. Test useful retained classification and abundance outputs; do not require numerical equality
with a different database/release. Record cold download/preparation time separately from warm workflow execution.

### Project reference for Cell Ranger

For a genome augmented with a reporter contig, set the top-level path in the project's `config.yaml`.

```yaml
ref_dir: refs/panel-v1
```

Relative paths start at the Snakemake working directory. The directory can have any name.
Prepare both files before starting the workflow.

| File | Contents |
| --- | --- |
| `refs/panel-v1/fasta/genome.fa` | The genome FASTA with the reporter contig added |
| `refs/panel-v1/anno/genes.gtf` | Matching annotation, including gene and exon records for the reporter on that contig |

Cell Ranger 11's `buildref gex` takes this FASTA as `--fasta` and this GTF as `--genes`.
The subsequent `count` takes `refs/panel-v1/cellranger` as `--transcriptome`.
The workflow also uses the selected annotation to build `anno/genes.tsv` for the report.

### 10x gene-expression reference bundles

When `ref_dir` is absent, empty or null, standard 10x kits select a vendor bundle by organism and release.
Projects that omit the release inherit `2024-A`. To reproduce an analysis that used `2020-A`, pin the earlier release in the project’s `config.yaml`.

```yaml
db:
  10xgenomics:
    release: '2020-A'
```

| Project organism | `2020-A` | `2024-A` |
| --- | --- | --- |
| `homo_sapiens` | GRCh38, GENCODE v32 | GRCh38, GENCODE v44 |
| `mus_musculus` | GRCm38 (mm10), GENCODE vM23 | GRCm39, GENCODE vM33 |
| `homo_sapiens__mus_musculus` | GRCh38 + GRCm38 | GRCh38 + GRCm39 |

The combined bundle uses the human and mouse annotations from its release. Each release has its own directory under
`EXT_DIR/10xgenomics/release-<release>/<organism>/<assembly>/`. Human gene counts can change even though both releases use GRCh38.
See the [10x reference release notes](https://www.10xgenomics.com/support/software/cell-ranger/latest/release-notes/cr-reference-release-notes).

For organisms outside this table, a matching Ensembl reference supplies the FASTA and GTF for the build and reporting.
With Ensembl release 116, `salmo_salar` uses `Ssal_v3.1` and `rattus_norvegicus` uses `GRCr8`.

### Download dates in logs

Reference rules write their source and download date to the rule's log (e.g.
`Mirbase mature,<release>,<url>,<dd-mm-yyyy>`). The date is taken when the job
runs, in the shell command (`$(date +%d-%m-%Y)`), never in `params`: Snakemake
reruns a finished job when its params change, so a date param would rerun completed
references and everything downstream when a workflow is resumed on a later
day ([#330](https://github.com/gcfntnu/gcf-workflows/issues/330)).
`.tests/test_rule_param_dates.py` checks that no rule's `params` reads the clock.

## Small-RNA references

### miRBase GFF3 correction

`mirbase.db` corrects miRBase's genome GFF3 with a reviewed table and checks it against the release's sequences.
The corrected file and the shared files built from it are named by `MIRBASE_GFF_ID`, a digest of the table and the
correction script, so a change to either gives new files beside the old ones.
Rules, consumers and the 23.1 corrections: [miRBase GFF3 correction](../smallrna/docs/mirbase-gff-correction.md).

### Small-RNA quantifier references

The smallrna quantification route's reference is under `EXT_DIR`; the getter file's docstring gives its identity,
sources and checks.

- **UNITAS reference dumps** ([`unitas.db`](unitas.db)): `UNITAS_refdump_<organism>` from `db.unitas.release`
  (miRBase) or `db.unitas.mirgenedb_release` (MirGeneDB, with `db.unitas.mirna_db: mirgenedb`), for human, mouse and
  rat only. `unitas_db_verify` checks a cached dump against its release's `SHA256SUMS`. smallrna's `unitas_reference`
  (per project, [`unitas_reference.py`](../smallrna/rules/quant/scripts/unitas_reference.py)) records the dump's
  releases and stops when its miRNA database or miRBase release differs from `db.unitas.mirna_db` or
  `db.mirbase.release`: UNITAS counts are joined to the annotation by name, and names change between releases (with
  the miRBase 22 GFF, 35% of the miRNAs a miRBase 23.1 dump counts are unannotated).

The routes the smallrna benchmark compares with UNITAS build their references with the benchmark's own gcfdb modules
([smallrna/benchmark/routes.md](../smallrna/benchmark/routes.md#references)).

### miRNA knowledge resources

Getters of miRNA sets and regulator–miRNA relations, keyed by miRBase accession, with names resolved by the
miRBase name table ([`mirbase_names.db`](mirbase_names.db)); sources pinned in [`checksums/`](checksums/).
The tables, their identity and their use are in [smallrna/docs/knowledge-resources.md](../smallrna/docs/knowledge-resources.md).

| Getter | Release (default) | Names in | Terms recorded |
|---|---|---|---|
| [`mirbase_collections.db`](mirbase_collections.db) | `db.mirbase.release` (`23.1`) | accessions of the release | public domain |
| [`transmir.db`](transmir.db) | `db.transmir.release` (`3.0`), from the release store | miRBase 22 | free for academic use |
| [`mirpathdb.db`](mirpathdb.db) | `db.mirpathdb.release` (`2027.1`), from the release store | miRBase 21 | none stated |

## Langmead prebuilt Kraken databases

The shared default is full **`k2_pluspf`, release `'20260626'`**. The
[upstream catalogue](https://benlangmead.github.io/aws-indexes/k2) publishes both
that archive and the optional `k2_pluspf_16_GB` variant for the same release.
The capped variant is an explicit override, not the production default:

```yaml
db:
  langmead:
    release: '20260626'
    assembly: k2_pluspf_16_GB
```

[`langmead.db`](langmead.db) reads the effective `db.langmead.release` and
`db.langmead.assembly` values. For an assembly beginning with `k2`, it requests:

```text
https://genome-idx.s3.amazonaws.com/kraken/<assembly>_<release>.tar.gz
```

The destination is:

```text
<EXT_DIR>/langmead/release-<release>/metagenome/<assembly>/
```

Use a quoted string for the release. Select an assembly/release combination
that actually exists upstream; the getter does not invent a reduced database or
fall back to a different release. A size-limited prebuilt variant is selected
through the assembly value using the same getter.

The `k2` rule requires `hash.k2d`, `taxo.k2d`, `opts.k2d`, `seqid2taxid.map` and
Bracken distributions for read lengths 50, 75, 100, 150, 200, 250 and 300.
An archive that lacks those declared products does not satisfy the rule.
Assemblies not beginning with `k2` follow the separate legacy SILVA branch.

For the two PlusPF 20260626 variants, acquisition checks every extracted file
against the upstream per-file MD5 manifest before reporting success. The
reviewed manifests are retained in [checksums](checksums); their sources are
[full PlusPF](https://genome-idx.s3.amazonaws.com/kraken/pluspf_20260626/pluspf.md5)
and [PlusPF-16](https://genome-idx.s3.amazonaws.com/kraken/pluspf_16_GB_20260626/pluspf_16_GB.md5).
The archive entry is omitted because acquisition streams the compressed archive
directly to extraction; all 17 extracted files are checked, including the three
Kraken files, sequence mapping and all seven Bracken distributions. Other
releases are acquired without a manifest check. Completed cache entries are not
re-downloaded; to audit one, run `md5sum --check /absolute/path/to/the/matching/manifest.md5`
from the database directory.

The RAM copy is `/dev/shm/langmead/release-<release>/metagenome/<assembly>/`. Both shared Kraken
screening and metagenome classification obtain that location from the producer,
so neither can silently use another release's RAM copy. The getter does not remove other releases' disk or RAM copies;
keep them while an active or retained workdir needs them. A resumed workdir runs its own workflow copy and
configuration, with the release and paths it was configured with ([README](../README.md#how-a-workflow-runs-under-bfq)),
and explicit overrides keep their release. RAM capacity must accommodate the selected
database (the full June 2026 index is about 110 GiB); the limited variant's size
cap changes classification sensitivity independently of the release.

Metagenome Bracken selects the nearest available distribution to the configured
read length, the lower length on a tie. The
available lengths are 50, 75, 100, 150, 200, 250 and 300. The metagenome dry-run tests
exercise both consumers, both PlusPF variants, an older release, every supported
distribution and regeneration when a required distribution is missing; they do not download references or
classify reads ([development guide](../docs/development.md#run-the-checks)). Scientific integration results on real
classification and abundance outputs must be recorded separately.

A kit entry or the project can override `main.config`'s database selection; check the effective
configuration ([precedence](../docs/configuration.md#effective-precedence)) and preserve database choices other routes need.
For reduced databases, see [test overrides](#resource-identity-and-test-overrides).
