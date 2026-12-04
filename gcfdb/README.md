# gcfdb
Snakemake rules for downloading data from external sources

## Resource identity and test overrides

Resource rules resolve paths below `EXT_DIR`, selected by `config.ext_dir`,
`GCF_EXT`, or the default `data/ext` (see [utils.py](../utils.py)). A test setup
can reuse an existing resource tree while selecting a distinct release or
assembly. Keep reduced resources beside full resources under a different
identity; do not replace a full reference or database with test contents.

The values below describe configuration interfaces. Actual site selections,
private fixtures, provenance and storage locations belong in the operator's
private configuration/runbook. Changing a test override does not change the
suite's scientific defaults.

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
Its consumers are UNITAS's annotation and `genes.<id>.tsv`, the genome routes, smrnaseq's mirtop and biocore_miraligner.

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
  folder in the mirflowz (chromosome map, extended annotations), tiny-count, TEsmall and biocore_miraligner
  references. Code versions with different corrections can therefore share an `EXT_DIR`, each using its own; the
  files built from the genome alone (the genome FASTA and its indexes, mirflowz's segemehl indexes) are shared.

**miRBase 23.1's corrections:**
- hairpin rows that cover only the stem, with their matures placed from them; some of these rows have no strand;
- hairpin rows not updated when release 23 changed the hairpin sequence;
- mature rows away from their sequence;
- in mouse, rows still on GRCm38 instead of GRCm39.

The new positions are where the hairpin sequences lie exactly in GRCh38, GRCm39 and Rnor_6.0. Matures whose sequence
differs from a paralogous hairpin are placed at their best match and checked for placement only. Releases 20, 21 and 22
pass unchanged; 22 checks three rat rows for placement only, as their accession is missing from its `mature.fa`.

### miRBase on the rat genome

miRBase 23.1 annotates rat on Rnor_6.0, while smallrna runs rat on Ensembl 113, mRatBN7.2
([#588](https://github.com/gcfntnu/gcf-workflows/issues/588)). [`mirbase_genome.db`](mirbase_genome.db) places the rat
hairpins on that genome by sequence ([#587](https://github.com/gcfntnu/gcf-workflows/issues/587)), as
`EXT_DIR/ensembl/release-113/rattus_norvegicus/mRatBN7.2/anno/mirbase-<release>/genes.placed.<id>.gff3` with a record
`genes.placed.<id>.tsv` (target `mirbase_genome_gff`, for miRBase 23.1 only). Nothing in the workflow reads it yet; human and mouse, whose
miRBase GFF3 is on the genome's assembly, get their interface with
[#526](https://github.com/gcfntnu/gcf-workflows/issues/526).

- **Hairpins:** Bowtie 1 finds every full-length, ungapped locus of each hairpin in the genome (`-v 2 -a --best
  --strata`, with the genome's shared Bowtie index), and all loci of the best class are kept: exact, else with 1, else
  with 2 mismatches. Each hairpin row says `placement=exact` or `placement=mismatch;mismatches=<n>`. A hairpin without
  a locus is left out and recorded.
- **Mature miRNAs:** at their position in the hairpin, as `miraligner_db.py` finds it from the corrected GFF3 (above),
  at every locus of the hairpin. The corrections' placement-only rows (a paralog's mature, 1 nt off; three in rat
  23.1), which that leaves out, keep their GFF offset. A hairpin without rows in that GFF3 (ten rat hairpins in 23.1)
  takes the mature miRNAs named after it (`rno-mir-30b`: `rno-miR-30b-5p` and `-3p`), each of which must occur once in
  the hairpin.
- **IDs** follow miRBase 22.1: a hairpin's further loci are `<accession>_2`, `_3`, ...; a mature accession's rows are
  numbered over the file in genome order, `<accession>`, `<accession>_1`, ..., also when several hairpins share it.
  `Alias` and `Derives_from` give the bare accessions.
- **Checks**, each stopping the build when it fails:
  - the genome differs from the hairpin exactly where Bowtie reports mismatches;
  - each mature row is the genome at the mature's position in the placed hairpin (so on a mismatch locus it can
    differ from miRBase's sequence at the mismatch);
  - a hairpin's single Rnor_6.0 locus in the corrected GFF3, lifted with UCSC's rn6-to-rn7 chain (both ends in one
    chain's aligned blocks, length kept), is one of its placed loci, or holds the hairpin with more mismatches than
    they do; otherwise Bowtie missed it. A lifted locus that is not placed is recorded with its differences: in rat
    23.1 only `rno-mir-344a-2`, identical to `rno-mir-344a-1`, whose own copy differs at 6 positions on mRatBN7.2, so
    both are placed at 344a-1's locus, as the identical paralogs at 26 other loci are. A locus the chain does not lift
    this way is recorded only;
  - a lifted locus's UCSC sequence name gives exactly one genome sequence through UCSC's `rn7.chromAlias.txt`.
- **Record:** per hairpin its class (`exact`, `several`, `mismatch`, `not found`), loci, mismatches, mature miRNAs, where
  their positions came from (`gff`, `name`), the matures at a GFF offset that differs from them (`mature_differs`) and
  those covering a locus's mismatch (`mature_mismatches`), the chain check (`agrees`, `lifted elsewhere`, `lifted,
  hairpin not placed`, `not lifted`, `no single locus in the GFF3`) and an unplaced lifted locus with its differences
  (`lifted_locus`). `sources/sources.tsv` keeps the UCSC files' URLs, SHA-256 and download time, as UCSC does not
  version them.
- **Rat 23.1 on mRatBN7.2:** 517 of 521 hairpins placed: 509 at one exact locus, 6 at several, 2 with mismatches
  (`rno-mir-214`, 2; `rno-mir-3120`, 1). Not found: `rno-mir-6715` (one inserted base, inside miR-6715-5p; Bowtie 1 is
  ungapped), `rno-mir-215` (its miRBase hairpin has `NN`, and 2 deletions), `rno-mir-347` and `rno-mir-352`. The chain
  agrees for 507 of the 511 hairpins with one GFF3 locus; 3 are not lifted.
- **Name:** `<id>` is a digest of `MIRBASE_GFF_ID`, `mirbase_place.py` and `miraligner_db.py`.

### Small-RNA quantifier references

The smallrna quantification routes each use their own reference under `EXT_DIR`; the getter files' docstrings give
their identity, sources and checks.

- **UNITAS reference dumps** ([`unitas.db`](unitas.db)): `UNITAS_refdump_<organism>` from `db.unitas.release`
  (miRBase) or `db.unitas.mirgenedb_release` (MirGeneDB, with `db.unitas.mirna_db: mirgenedb`), for human, mouse and
  rat only. `unitas_db_verify` checks a cached dump against its release's `SHA256SUMS`. smallrna's `unitas_reference`
  (per project, [`unitas_reference.py`](../smallrna/rules/quant/scripts/unitas_reference.py)) records the dump's
  releases and stops when its miRNA database or miRBase release differs from `db.unitas.mirna_db` or
  `db.mirbase.release`: UNITAS counts are joined to the annotation by name, and names change between releases (with
  the miRBase 22 GFF, 35% of the miRNAs a miRBase 23.1 dump counts are unannotated).
- **miRge3 libraries** ([`mirge3.db`](mirge3.db), [`mirge3_library.py`](scripts/mirge3_library.py)): dated releases
  built from public sources ([gcfntnu/gcf-docker#41](https://github.com/gcfntnu/gcf-docker/pull/41), which lists the
  changes from the old SourceForge libraries: miRBase 23.1, MirGeneDB 3.0, Ensembl 116, merge groups of identical
  sequences only), checked against `SHA256SUMS`; `sourceforge` keeps the old unversioned library for retained
  analyses. smallrna builds each project's own library with its spike-in index
  ([`mirge3_project_library.py`](../smallrna/rules/quant/scripts/mirge3_project_library.py)).
- **mirflowz references** ([`mirflowz.db`](mirflowz.db)): genome, GTF and miRBase GFF on one assembly, the Ensembl
  release fixed per organism in `db.mirflowz.ensembl_release`, prepared with mirflowz's own rules. segemehl needs about
  60 GB of memory for a human or mouse genome index.
- **TEsmall databases** ([`tesmall.db`](tesmall.db)): built on the mirflowz reference's genome, with a Bowtie 1 index
  of it, and once per UNITAS dump, from which the piRNA clusters come. The genome FASTA and its index are built from the
  genome alone, so a new annotation does not rebuild them or the biocore_htseq index
  ([#433](https://github.com/gcfntnu/gcf-workflows/issues/433)). With `quant.tesmall.structural_rnacentral`, a database
  derived from that one adds RNAcentral's snoRNA, scaRNA, Y RNA, vault RNA and 7SK entries (release 28.0) to the
  structural RNA class, in its own folder beside the base database, whose other files it links
  ([`tesmall_rnacentral.py`](scripts/tesmall_rnacentral.py), [#378](https://github.com/gcfntnu/gcf-workflows/issues/378));
  human and mouse only.
- **tiny-count reference** ([`tinyrna.db`](tinyrna.db), [`tinyrna_gff.py`](scripts/tinyrna_gff.py)): TEsmall's Bowtie 1
  genome index, and the miRBase GFF renamed to the genome's sequence names with the mirflowz chromosome map
  (`mirna.v<n>.gff3`; `<n>` is raised when the script's output changes, so an older GFF is rebuilt). A mature miRNA
  listed at one locus under several hairpins is one row with every parent; repeated IDs at other loci get a numeric
  suffix.
- **biocore_htseq reference** ([`biocore_htseq.db`](biocore_htseq.db)): a Bowtie 2 index of TEsmall's genome FASTA, under
  `EXT_DIR/biocore_htseq/<mirflowz reference>/genome/bowtie2/`; the route annotates with tiny-count's renamed miRBase GFF.
- **biocore_miraligner database** ([`biocore_miraligner.db`](biocore_miraligner.db), [`miraligner_db.py`](scripts/miraligner_db.py)): the
  organism's miRBase hairpins and a `miRNA.str` with each mature miRNA's position in its hairpin, where its sequence lies
  there, guided by the GFF3 (for miRBase 22 identical to miRBase's own file; miRBase serves none for 23.1). The record
  `miraligner_db.tsv` lists the rows whose GFF3 position disagrees with the sequences; with the corrected GFF3 (below),
  those the correction checks for placement only or not at all.

### miRNA knowledge resources

miRNA sets and regulator–miRNA relations from public resources are prepared into `collections.tsv`, `sets.tsv` and
`interactions.tsv`, keyed by miRBase accession, with each source file's SHA-256 and the terms the resource states
(#582). [`mirna_knowledge.py`](scripts/mirna_knowledge.py) holds the rules and the one writer of these tables; the
format is defined in [smallrna/docs/knowledge-resources.md](../smallrna/docs/knowledge-resources.md).

The first resource is the **reference collections** of the configured miRBase release
([`mirbase_collections.db`](mirbase_collections.db), [`mirbase_collections.py`](scripts/mirbase_collections.py)): seed
families (positions 2 to 8) and genomic clusters (hairpin loci of the corrected GFF3 within 10 kb on one strand, with
their matures from the name table), written to `EXT_DIR/mirbase/<organism>/release-<release>/collections/mirbase.<digest>/`.
The digest covers the prepare script, the table writer and the identities of the corrected GFF3 and the name table.

**TransmiR**'s literature set ([`transmir.db`](transmir.db), [`transmir.py`](scripts/transmir.py), `db.transmir.release`)
gives transcription factor → miRNA statements for human, mouse and rat, with sets by TF, unsigned and signed. Its file is
kept as downloaded under `EXT_DIR/transmir/<release>/` with the SHA-256 in
[`checksums/transmir.sha256`](checksums/transmir.sha256), checked when downloaded and before every build (the host
serves HTTP only); the tables are written to `EXT_DIR/transmir/<release>/<organism>/transmir.<digest>/`.

Resource names are resolved with the **miRBase name table** ([`mirbase_names.db`](mirbase_names.db),
[`mirbase_names.py`](scripts/mirbase_names.py)): every mature and hairpin name and accession of the organism in each
served miRBase release, and the matures of each hairpin (GFF3 `Derives_from`, and by sequence for matures without a GFF3
row). Its sources are kept as downloaded under `EXT_DIR/mirbase/downloads/release-<release>/` and must have the SHA-256
in [`checksums/mirbase_names.sha256`](checksums/mirbase_names.sha256), checked when downloaded and before every build; the table and its links are named by a digest of
that file and the build scripts. The rules of `mirbase.db` for the configured release are unchanged.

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
not perform downsampling. A private fixture preparation step can place a
verified derived FASTA at the selected resource path before the normal
[index rules](indexes.smk) are invoked. Required annotations remain separate
resources; a FASTA-only fixture is not sufficient for routes that need them.

For a reduced WGS fixture, retain intact reference sequences to preserve names
and coordinates, and select corresponding paired reads. Keep a deterministic
recipe with original/derived checksums and paired-read integrity checks. Build
indexes under the new assembly's paths using the existing rules. Validate
meaningful alignment and coverage rather than completion alone.
