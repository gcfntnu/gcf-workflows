# gcfdb
Snakemake rules for downloading data from external sources

## Resource identity and test overrides

Resource rules resolve paths below `EXT_DIR`, selected by `config.ext_dir`,
`GCF_EXT`, or the default `data/ext` (see [utils.py](../utils.py)). A test setup
can reuse an existing resource tree while selecting a distinct release or
assembly. Keep reduced resources beside full resources under a different
identity; do not replace a full reference or database with test contents.

The values below describe configuration interfaces, not a site's selections.
Changing a test override does not change the suite's scientific defaults.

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
reruns a finished job when its params change, so a date param made completed
references and everything downstream rerun when a workflow was resumed on a later
day ([#330](https://github.com/gcfntnu/gcf-workflows/issues/330)).
`.tests/test_rule_param_dates.py` checks that no rule's `params` reads the clock.

### miRBase GFF3 correction

[`mirbase.db`](mirbase.db) downloads the hairpin and mature sequences and the genome GFF3 of `db.mirbase.release`. The
GFF3 that every consumer reads, `EXT_DIR/mirbase/<organism>/release-<release>/anno/genes.<id>.gff3` (named after the
corrections, below), is miRBase's file
(`sources/<code>.gff3`) corrected with the reviewed rows of
[`tables/mirbase_gff_corrections.tsv`](tables/mirbase_gff_corrections.tsv) and checked by
[`mirbase_gff_correct.py`](scripts/mirbase_gff_correct.py) ([#429](https://github.com/gcfntnu/gcf-workflows/issues/429)).
Its consumers are UNITAS's annotation and `genes.<id>.tsv`, and the references of the benchmark's routes.

- **Table rows:** each names a GFF3 row by ID, `Derives_from` and old position, and gives its new position, how it is
  checked and the reason. A row not found at that position stops the build, so a changed download or a stale table is
  noticed. So does a row moved onto another row of the same miRNA and hairpin, which would merge two loci.
- **Check:** every row must agree with the release's sequences, or the build stops:
  - a hairpin row has a strand and spans its hairpin sequence;
  - a mature row lies where its sequence is in its hairpin;
  - chromosome names use one style.

  Two table levels relax this. `placement`, for a mature whose sequence differs from a paralogous hairpin, checks only
  that the row lies in the hairpin, on its strand, with the sequence's length. `none`, for a reviewed anomaly, skips
  the check.
- **Record:** the applied rows go to `logs/gff_corrections.<id>.tsv`.
- **Name:** `<id>` (`MIRBASE_GFF_ID`) is a digest of the table and `mirbase_gff_correct.py`, so any change to either
  gives new files, which an `EXT_DIR` then builds, and the consumers rebuild through the new path. Unchanged files are
  never rebuilt: the table is an `ancient()` input, since a checkout gives it the checkout time
  ([#438](https://github.com/gcfntnu/gcf-workflows/issues/438)). The shared files built from the GFF3 carry the same
  identity ([#440](https://github.com/gcfntnu/gcf-workflows/issues/440)): `anno/genes.<id>.tsv`, and a `gff-<id>`
  folder in the references built from it. Code versions with different corrections can therefore share an `EXT_DIR`,
  each using its own; the files built from the genome alone are shared.

**miRBase 23.1's corrections:**
- hairpin rows that cover only the stem, with their matures placed from them; some of these rows have no strand;
- hairpin rows not updated when release 23 changed the hairpin sequence;
- mature rows away from their sequence;
- in mouse, rows still on GRCm38 instead of GRCm39.

The new positions are where the hairpin sequences lie exactly in GRCh38, GRCm39 and Rnor_6.0. Matures whose sequence
differs from a paralogous hairpin are placed at their best match and checked for placement only. Releases 20, 21 and 22
pass unchanged; 22 checks three rat rows for placement only, as their accession is missing from its `mature.fa`.

### miRBase on the rat genome

miRBase 23.1 annotates rat on Rnor_6.0; smallrna runs rat on mRatBN7.2 (Ensembl 113,
[#588](https://github.com/gcfntnu/gcf-workflows/issues/588)). [`mirbase_genome.db`](mirbase_genome.db) places the rat
hairpins on that genome by sequence ([#587](https://github.com/gcfntnu/gcf-workflows/issues/587)), target
`mirbase_genome_gff`, as `anno/mirbase-<release>/genes.placed.<id>.gff3` with a per-hairpin record under the genome's
reference directory. The matures' genome loci and biocore 2.0's extended features read it for rat. Method, checks and the rat 23.1 outcome are in
[smallrna/docs/mirbase-rat-placement.md](../smallrna/docs/mirbase-rat-placement.md).

### miRBase confidence classes

[`mirbase_confidence.db`](mirbase_confidence.db) gives each hairpin of the organism miRBase's confidence class (High,
Medium, Low, Not enough data) for the small-RNA object ([#694](https://github.com/gcfntnu/gcf-workflows/issues/694)).
miRBase shows them only on its website, for its current release, so each release is captured once and the pages are
downloaded from the release store, pinned in [`checksums/mirbase_confidence.sha256`](checksums/mirbase_confidence.sha256)
and checked against the release's hairpin FASTA. Captured: 23.1 (human, mouse, rat). Other releases have no table.

### GtRNAdb tRNA genes

[`gtrnadb.db`](gtrnadb.db) takes GtRNAdb's tRNA set from the genome's assembly (hg38, mm39, rn6 or rn7; any other
assembly stops), downloads it once to `EXT_DIR/gtrnadb/<set>/` and puts its high-confidence genes on the genome, every
gene and mature sequence checked against it, as `anno/gtrnadb-<set>/` under the genome's reference directory (target
`gtrnadb_all`; [#585](https://github.com/gcfntnu/gcf-workflows/issues/585)). The extended genome reads it.

### rDNA unit and mask

[`rdna_genome.db`](rdna_genome.db) cuts one annotated 45S rDNA unit per organism (human KY962518.1, mouse
BK000964.3, rat the chr3 copy of mRatBN7.2) and finds the genome's copies of it as a mask, listing the Ensembl genes
the mask covers, under the genome's reference directory (target `rdna_mask_all`;
[#585](https://github.com/gcfntnu/gcf-workflows/issues/585)). The extended genome reads it.

### Extended genome for small RNA

[`extended_genome.db`](extended_genome.db) builds, beside the Ensembl genome, `fasta/genome.extended-trna-rrna.<id>.fa` (the
rDNA copies masked, the 45S unit and the mature tRNAs with CCA added), `anno/genes.extended-trna-rrna.<id>.gtf` (the Ensembl GTF
plus GtRNAdb's genomic tRNA genes and the added sequences, with Ensembl biotypes) and its Bowtie 2 index (target
`extended_genome_all`; [#585](https://github.com/gcfntnu/gcf-workflows/issues/585)). biocore 2.0 aligns to it ([route](../smallrna/docs/biocore-route.md)).

[`extended_features.db`](extended_features.db) writes featureCounts' annotation of the extended genome beside it:
`anno/features.extended-trna-rrna.mirbase-<release>.<id>.saf` (the extended GTF's genes and miRBase's mature arms,
from the corrected GFF3 or, for rat, the placement), a table of the features and the arms' check on the genome (target
`extended_features_all`; [#620](https://github.com/gcfntnu/gcf-workflows/issues/620)). biocore 2.0 counts with it.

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

Getters of miRNA sets and regulator–miRNA relations (#582), keyed by miRBase accession, with names resolved by the
miRBase name table ([`mirbase_names.db`](mirbase_names.db)). Sources are pinned in [`checksums/`](checksums/): miRBase's in
`mirbase_names.sha256`, the others in `transmir.sha256` and `mirpathdb.sha256`. The
tables, their identity and their use are in [smallrna/docs/knowledge-resources.md](../smallrna/docs/knowledge-resources.md).

| Getter | Release (default) | Names in | Terms recorded |
|---|---|---|---|
| [`mirbase_collections.db`](mirbase_collections.db) | `db.mirbase.release` (`23.1`) | accessions of the release | public domain |
| [`transmir.db`](transmir.db) | `db.transmir.release` (`3.0`), from the release store | miRBase 22 | free for academic use |
| [`mirpathdb.db`](mirpathdb.db) | `db.mirpathdb.release` (`2027.1`), from the release store | miRBase 21 | none stated |

### Langmead prebuilt Kraken databases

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
Kraken files, sequence mapping and all seven Bracken distributions. Existing
older/custom release acquisition remains supported without requiring these new
manifests. Existing completed cache entries are not automatically re-downloaded;
to audit them, run `md5sum --check /absolute/path/to/the/matching/manifest.md5`
from the database directory.

RAM copies now use
`/dev/shm/langmead/release-<release>/metagenome/<assembly>/`. Both shared Kraken
screening and metagenome classification obtain that location from the producer,
so neither can silently use another release's RAM copy. Old disk and RAM paths
are left intact; do not remove them while retained or active workflows need
them. New workdirs use the new default; explicit overrides and retained workflow
copies keep their configured release. RAM capacity must accommodate the selected
database (the full June 2026 index is about 110 GiB); the limited variant's size
cap changes classification sensitivity independently of the release.

Metagenome Bracken selects the nearest available distribution to the configured
read length; the existing lower-length tie behavior remains unchanged. The
available lengths are 50, 75, 100, 150, 200, 250 and 300. Focused dry-run tests
exercise both consumers, both PlusPF variants, the old release, every supported
distribution and regeneration when a required distribution is missing:

```bash
python -m unittest discover -s metagenome/.tests -p 'test_*.py' -v
```

These tests require Snakemake and pandas. They do not download references or
classify reads; scientific integration results must be recorded separately.

Check library-prep overrides as well as `main.config`: a selected kit can
override the main database selection, and explicit project configuration can
take precedence over defaults. Inspect the actual effective configuration used
by the analysis. Preserve unrelated database choices required by other routes.

A reduced database changes classification results. Test useful retained
classification and abundance outputs; do not require numerical equality with a
different database/release. Record cold download/preparation time separately
from warm workflow execution.

### Reduced custom references

The custom-reference route uses this configuration shape (names are illustrative):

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
