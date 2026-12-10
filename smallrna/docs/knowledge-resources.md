# miRNA knowledge-resource tables (v0)

## Scope

Public miRNA knowledge resources (miRNA sets, regulator–miRNA relations) are prepared once into plain tables and read
offline by analyses (#582). This document defines those tables, their keys and rules, and how a collection is joined to
a route's MuData object ([MuData contract](anndata-contract.md)).

Version 0 is the draft: fields can still change without a new version, and prepared tables of an earlier draft are
prepared again, not migrated. The tables hold nothing specific to small RNA; the join is specific to the smallrna object.

| Part | Code | Tests |
|---|---|---|
| Rules and the one writer of the tables | [`gcfdb/scripts/mirna_knowledge.py`](../../gcfdb/scripts/mirna_knowledge.py) (`validate`, `write`; standard library only) | `gcfdb/.tests/test_mirna_knowledge.py` |
| miRBase name table and name resolution | [`gcfdb/mirbase_names.db`](../../gcfdb/mirbase_names.db), [`gcfdb/scripts/mirbase_names.py`](../../gcfdb/scripts/mirbase_names.py) (`build`, `NameTable`; standard library only) | `gcfdb/.tests/test_mirbase_names.py` |
| Reference collections: seed families and genomic clusters | [`gcfdb/mirbase_collections.db`](../../gcfdb/mirbase_collections.db), [`gcfdb/scripts/mirbase_collections.py`](../../gcfdb/scripts/mirbase_collections.py) (standard library only) | `gcfdb/.tests/test_mirbase_collections.py` |
| TransmiR's literature set: TF → miRNA | [`gcfdb/transmir.db`](../../gcfdb/transmir.db), [`gcfdb/scripts/transmir.py`](../../gcfdb/scripts/transmir.py) (standard library only) | `gcfdb/.tests/test_transmir.py` |
| miRPathDB's pathway sets: GO, Reactome, WikiPathways | [`gcfdb/mirpathdb.db`](../../gcfdb/mirpathdb.db), [`gcfdb/scripts/mirpathdb.py`](../../gcfdb/scripts/mirpathdb.py) (standard library only) | `gcfdb/.tests/test_mirpathdb.py` |
| Join to a route's object, with coverage | [`smallrna_knowledge.py`](../rules/quant/scripts/smallrna_knowledge.py) (`join`) | `smallrna/.tests/test_smallrna_knowledge.py` |

Each resource gets its own `gcfdb` getter and prepare script, which write the tables with `mirna_knowledge.write`. The
first are the [reference collections](#reference-collections) computed from miRBase itself,
[TransmiR](#transmir)'s TF → miRNA statements and [miRPathDB](#mirpathdb)'s pathway sets.

## The tables

A prepared resource is a directory with `collections.tsv` and `sets.tsv`, `interactions.tsv` when the resource
states regulator–target relations, and `unresolved.tsv` when names of a collection could not be resolved. A collection is one kind of set from one resource release for one organism, for
example a transcription factor's miRNAs, or the miRNAs associated with a GO term.

### `sets.tsv`

One row per member of a set.

| Column | Value |
|---|---|
| `collection` | the collection the set belongs to (`collections.tsv`) |
| `source` | the set, as the resource names it: a transcription factor's symbol, a GO term, a seed |
| `target` | the member: a mature miRNA's miRBase accession (`MIMAT` and seven digits), always |
| `weight` | `1` for membership; in a signed collection `1` or `-1`, the direction the resource states |

A member is listed once in its set. A resource that states its members as hairpins has them resolved to their matures,
both arms, when it is prepared (`level` `hairpin` in the record).

### `collections.tsv`

One row per collection: what a reader needs to know about it, and what a provenance record (#327) would cite.

| Column | Value |
|---|---|
| `collection` | its name: lower-case letters, digits and `_`, unique in the directory |
| `resource`, `release` | the resource and its release, as the resource names them |
| `organism` | as in the workflow configuration (`homo_sapiens`); a collection exists for an organism only where the resource has it |
| `level` | `mature` or `hairpin`: the level the resource states its members at |
| `set` | what one set is |
| `rule` | how the sets were derived from the source, including any threshold |
| `signed` | `yes` or `no` |
| `names_release` | the miRBase release of the names the resource uses; empty for a collection that uses no names (one computed from the reference itself) |
| `names`, `resolved`, `unresolved`, `ambiguous` | distinct names in the source; those resolved in `names_release` (one accession there, or several by the collection's `rule`, as TransmiR's names without a locus number); those not resolved; those with more than one accession there. `names` is the sum of the other three; all four are `0` without `names_release` |
| `sources` | the source files and their SHA-256, `<file>=<sha256>`, comma-separated, each file once, in file-name order |
| `terms` | the terms of use as the resource states them, or `none stated` |
| `terms_url` | where they are stated; may be empty |

The record holds no dates, so preparing the same sources again gives the same file. The download date is in the
getter's log (#330).

### `interactions.tsv`

One row per statement of the source and miRNA: a statement whose name the collection's `rule` resolves to several
accessions gives a row for each (TransmiR's names without a locus number: one row per mature their loci share, at
level `mature`).

| Column | Value |
|---|---|
| `regulator` | the regulator as the source names it; gene identifiers are not mapped |
| `regulator_type` | what the regulator is, e.g. `tf` |
| `target`, `target_level` | the miRNA's miRBase accession at the source's level: `MIMAT…` with `mature`, `MI…` with `hairpin` |
| `direction` | `1` activation, `-1` repression, `0` stated without a direction |
| `evidence`, `reference`, `context` | as the source gives them (method, PubMed ID, tissue or cell type); may be empty |

Sets are derived from the statements by the collection's `rule`.

### `unresolved.tsv`

One row per name of a collection's source that was not resolved to an accession ([Identifiers](#identifiers)).

| Column | Value |
|---|---|
| `collection` | the collection |
| `name` | the name as the source writes it |
| `status` | `unresolved` (not a name of `names_release`) or `ambiguous` (a name with more than one accession there) |
| `accessions` | for `ambiguous`, its accessions at the collection's level, sorted, comma-separated; empty for `unresolved` |

Each collection's rows agree with its `unresolved` and `ambiguous` counts; without the table, every collection counts
none.

### Rules for every table

- UTF-8, tab-separated text with a line feed after every line, the last too, no quoting; the header exactly as above;
  every line with all fields.
- Every field has a value unless the table says it may be empty. No field starts or ends with a blank or holds a tab or
  line break.
- Rows are sorted by their fields in column order, as text, and `sources` lists its files in file-name order. With
  the single text form of each weight, a resource prepared twice from the same sources gives identical files.

`mirna_knowledge.py validate <directory>` lists every failed rule of the tables; a table it cannot read (missing,
header, line ends, field count, encoding) stops it with that error. `mirna_knowledge.write()` sorts the rows, writes
them into a staged directory beside the target, validates them as read back, and then replaces the previous tables as a
whole: a reader finds the old tables or the new ones, never a mixture, and a failed write changes nothing.

## Identifiers

The key is the miRBase accession, never a name. Accessions are kept across miRBase releases, names are not: between
releases 22 and 23.1 nearly a third of the human mature names changed (`hsa-miR-107` became `hsa-miR-107-3p`, both
`MIMAT0000104`), while most resources use the names of release 22 or older.

Names are resolved with the organism's **miRBase name table** (`gcfdb/mirbase_names.db`): every name and accession of
its matures and hairpins in each release the miRBase getter serves (20, 21, 22, 23.1), built from that release's
`mature.fa` and `hairpin.fa`.

- **One release only.** A resource's names are resolved in the release it uses (`names_release`), never in the union of
  releases: the same name can stand for different accessions in different releases.
- **Exact names.** A name is matched as the source writes it; any clean-up is the prepare script's, stated in its
  collection's `rule` (TransmiR's: surrounding blanks removed, a hairpin name without its locus number read as the
  matures its numbered loci share).
- **Ambiguous names** have more than one accession in the release (a rat mature name in 23.1). They are not resolved.
- **A limit per resource.** The build stops when the share of names not resolved (unresolved and ambiguous) is above the
  resource's limit, which is how a wrongly declared release shows. The record counts every name; `unresolved.tsv` lists
  those not resolved.

**Hairpins to matures.** A resource that names hairpins has them resolved to accessions, then to their matures, by the
table's links of the same release:

- `gff3`: the mature's GFF3 row derives from the hairpin, miRBase's own annotation;
- `sequence`: for a mature without a GFF3 row in that release (its hairpin is not on the genome), every hairpin of the
  organism whose sequence holds the mature's sequence. A mature with a GFF3 row is never linked by sequence.

The links are not found by sequence alone, because a short mature also lies by chance inside unrelated hairpins.
GFF3 links to an accession missing from the release's FASTA are left out; the build's record counts them.

The sources are kept as downloaded under `EXT_DIR/mirbase/downloads/release-<release>/` with their SHA-256 pinned in
`gcfdb/checksums/mirbase_names.sha256`, checked when downloaded and again before every build. The table is named by a digest of that file and the build scripts
(`EXT_DIR/mirbase/<organism>/names/mirbase_names.<digest>.tsv`, with `mirbase_hairpin_matures.<digest>.tsv`), so a
change to any of them gives new files beside the old ones.

## Reference collections

`gcfdb/mirbase_collections.db` computes two collections from the configured miRBase release (`db.mirbase.release`) for
the organism, as the resource `miRBase` (public domain, as its LICENSE states). They belong to that release, and use no
names (`names_release` empty).

| Collection | Level | A set | Members |
|---|---|---|---|
| `seed_family` | `mature` | a seed, positions 2 to 8 of the mature sequence (DNA), as #578 reads them | every mature of the organism in the release's `mature.fa` with that seed; a seed held by one mature is a set of one, so every mature is in exactly one family |
| `genomic_cluster` | `hairpin` | hairpin loci of the corrected GFF3 (`mirbase.db`, #429) on one chromosome and strand, chained while the gap from the end of the cluster so far to the start of the next locus is at most 10 kb; two or more different hairpins | the matures of its hairpins by the name table's links of the release, both arms |

- A cluster is named by its first and last hairpin in the order of transcription (`hsa-mir-17~hsa-mir-92a-1`,
  `hsa-mir-106a~hsa-mir-363` on the minus strand); a name given to two clusters stops the build. Two loci of one
  hairpin are not a cluster; a hairpin with loci in two clusters is in both.
- `seed_family` reads the release's `mature.fa` as downloaded for the name table, checked against its pin before the
  build. `genomic_cluster` reads the corrected GFF3 and the name table's hairpin links. `sources` gives the SHA-256 of
  the files read.
- The tables are written to `EXT_DIR/mirbase/<organism>/release-<release>/collections/mirbase.<digest>/`, named by a
  digest of the prepare script, the table writer and the identities of the corrected GFF3 and the name table; the build's
  counts are in the release directory's `logs/collections.<digest>.tsv`.

## TransmiR

`gcfdb/transmir.db` prepares the literature set of TransmiR (`db.transmir.release`, `3.0`): transcription factor →
miRNA statements with an action and a PubMed ID, for human, mouse and rat. TransmiR states its names as miRBase 22
hairpin names (`names_release` `22`) and its terms as "TransmiR v3.0 is freely available for academic usage."

| Collection | Level | A set | Members |
|---|---|---|---|
| `transmir_literature` | `hairpin` | a TF, as TransmiR writes it | the matures of every hairpin a statement names for the TF, both arms, by the name table's links of release 22 (for a name without its locus number, the matures its loci share); weight `1` |
| `transmir_literature_signed` | `hairpin` | a TF | those of its matures whose statements give one direction and none the other, also through two hairpins of one mature; weight `1` (activation) or `-1` (repression) |

- **Statements** are the lines of the organism (TransmiR's species column), the TF and the name without surrounding
  blanks. A line without nine fields, a PubMed ID or a known action stops the build. `interactions.tsv` keeps one row
  per statement and hairpin (or shared mature, below), with TransmiR's kind of evidence (`literature`), PubMed ID and
  tissue.
- **Direction:** an activation is `1`, a repression `-1`; "Regulation" and the other wordings of a regulation without a
  direction are `0`. The qualifier in brackets (`(feedback)`) is not kept.
- **Names** are resolved exactly in release 22. A name that is not a hairpin name there but the stem of numbered loci
  (`hsa-mir-1` for `hsa-mir-1-1` and `hsa-mir-1-2`) stands for the matures all its loci share, as miRBase numbers loci
  with identical matures: a mature of one locus only (`hsa-let-7a-2-3p`) is not what the stem names. Its statements
  are kept at level `mature`, one row per shared mature; loci that share none stop the build. The build's record lists
  each stem with its loci. Other names stay unresolved, those of another species (a mouse name in a
  human line) and names miRBase had renamed by release 20 (`hsa-mir-203`, `hsa-mir-203a` in 20 to 23.1) too. The limit is 15 %
  of an organism's names: in 3.0 human leaves 11.9 % unresolved, mouse 10.7 % and rat 8.0 %. Names resolve alike in
  releases 20 to 23.1, so the limit guards the build rather than telling releases apart.
- The source is downloaded from the release store (`winecellar.url`, `transmir/<release>/`), where it was archived
  from TransmiR's site, which serves it over HTTP only. It is kept as downloaded under `EXT_DIR/transmir/<release>/`,
  pinned in `gcfdb/checksums/transmir.sha256` and checked before every build. The tables are written to
  `EXT_DIR/transmir/<release>/<organism>/transmir.<digest>/`, named by a digest of the checksum file, the prepare
  script, the table writer and the name table's identity; the build's counts are in `logs/transmir.<digest>.tsv` beside
  them.

## miRPathDB

`gcfdb/mirpathdb.db` prepares the pathway sets of miRPathDB (`db.mirpathdb.release`, `2027.1`): the GO, Reactome and
WikiPathways terms in which a miRNA's target genes are over-represented, for human, mouse and rat. The release states
no terms of use for the data (`none stated`); its authors ask to be cited.

| Collection | Level | A set | Members |
|---|---|---|---|
| `mirpathdb_go_bp`, `mirpathdb_go_cc`, `mirpathdb_go_mf` | `mature` | a GO term of the family (biological process, cellular component, molecular function), by its ID | the matures associated with the term at the High tier with `p_adjust` at or below 0.05; weight `1` |
| `mirpathdb_reactome`, `mirpathdb_wikipathways` | `mature` | a Reactome or WikiPathways pathway, by its ID | as above |

- **Tier and threshold** (#582): the High tier, whose targets are miRTarBase's strong and functional and DIANA-TarBase's
  verified-strong interactions, and the release's adjusted P value (`p_adjust`, Benjamini–Hochberg over every eligible
  term of the family) at or below 0.05, the release's own threshold of significance. The release keeps rows up to
  0.25; the Medium and Low tiers add weaker and predicted targets and are not prepared. A family without a passing row
  for the organism is left out.
- **Few miRNAs per set outside human.** At the High tier most rat sets have one member (57 % of GO biological process,
  81 % to 100 % of the other families) and so do 65 % of the mouse Reactome sets; human has 12 % to 45 % per family.
  Sets of one are kept, as everywhere; the reader decides on a minimum size.
- **Names** are mature names. miRPathDB states no miRBase release; its High tier resolves best as release 21
  (`names_release` `21`): 0.8 % of human names unresolved, none of mouse or rat. Release 22 renamed seven of them
  (`hsa-miR-137` to `hsa-miR-137-3p`), and the lower tiers fit 22 better, so the release is tied to the tier in the
  prepare script. The limit is 5 % of an organism's names: it stops a build that reads them as 23.1 for human (15.1 %)
  and rat (6.7 %), but not as 20 or 22.
- **Term labels:** the sets are named by term ID (`GO:0042127`, `R-HSA-…`, `WP…`). The release's `pathway_labels.tsv`
  is kept beside the archive, so readers can name them offline; every term in a set must have a label of its family
  there, or the build stops.
- The archive (`enrichment_retained.tar.gz`, about 200 MB) and the labels are downloaded from the release store
  (`winecellar.url`, `mirpathdb/<release>/`), where they were archived because the site's download links carry no
  release. They are kept as downloaded under `EXT_DIR/mirpathdb/<release>/`, pinned in `gcfdb/checksums/mirpathdb.sha256`
  with the SHA-256 the release lists, and checked before every build. The archive is read as a stream, without extracting it. The tables are written to
  `EXT_DIR/mirpathdb/<release>/<organism>/mirpathdb.<digest>/`, named by a digest of the checksum file, the prepare
  script, the table writer and the name table's identity; the build's counts are in `logs/mirpathdb.<digest>.tsv` beside
  them.

## Weights

A weight carries membership and direction only. Evidence counts, scores and P values stay in `interactions.tsv` or the
source; a collection's `rule` may use them to choose rows, never as weights.

## Building and finding the tables

No target of the smallrna workflow builds the tables. In a project directory:

```bash
snakemake --cores 1 mirbase_collections transmir mirpathdb
snakemake --cores 1 --summary mirbase_collections transmir mirpathdb | grep sets.tsv
```

The second command lists the current table directories; earlier builds, under other digests, stay beside them.
TransmiR and miRPathDB are downloaded from the release store, so `winecellar.url` must be set
([configuration](../../docs/configuration.md#paths)).

## Joining a collection to an object

In the `scanpy` image (pandas and mudata), from the project directory, with `tables` a directory the summary lists
and the route's object under the interim directory (`data/tmp` by default, `interim_dir` or `GCF_INTERIM`):

```bash
python src/gcf-workflows/smallrna/rules/quant/scripts/smallrna_knowledge.py join --sets "$tables/sets.tsv" \
    --collection transmir_literature --object data/tmp/smallrna/quant/unitas/unitas.h5mu --output net.tsv --coverage coverage.tsv
```

A signed collection (`transmir_literature_signed`) is joined the same way, here to `signed.tsv`.

`smallrna_knowledge.py join` reads one collection of a `sets.tsv` and the route's object, and writes the sets as the
object's miRNA features with a coverage table. The prepared tables do not depend on the route, the project or the
workflow's miRBase release; the join is made at use.

- **Key:** `mod['mirna'].var['mirbase_accession']`. No hairpin column is used, so the join is the same for an object
  built from MirGeneDB, whose matures have an accession where its GFF has a miRBase alias.
- **Identical sequences:** the member is the feature that carries the sequence's counts. A mature counted in the layers
  (`counted_in` `all`) stands for itself; one counted under another name (`counted_in` `none`) is represented by the
  counted mature of its `same_sequence` with its sequence. The join stops if there is none.
- **Arm features** (`kind` `arm`) are in no set. A feature without a miRBase accession (a MirGeneDB mature without
  alias) is never matched by itself, but carries a member whose identical sequence the route counts under it.
- **One row per pair:** members that fall on one feature become one row. A feature given different weights by its
  members leaves the set and is counted in `conflicts`.

Output, one row per set and feature:

| Column | Value |
|---|---|
| `source` | the set |
| `target` | the feature (`mod['mirna'].var_names`) |
| `weight` | its weight |

This is decoupler's network as it is (`source`, `target`, `weight`). Split by `source`, it is limma's index lists:
unsigned sets for `camera`, `cameraPR`, `fry`, `mroast` and `romer`, signed sets for `fry` and `mroast` as data frames
of feature and weight (limma 3.68.5 in the `r-analysis` image). Signed sets in `camera` need limma 4.0.0. A minimum set size is the
analysis's choice, not the join's.

```r
net <- read.delim("net.tsv")                                   # an unsigned collection
sets <- split(net$target, net$source)                          # camera, cameraPR, fry, mroast, romer
camera(y, sets, design, contrast = 2)
snet <- read.delim("signed.tsv")                               # a signed collection
signed <- lapply(split(snet[, c("target", "weight")], snet$source), function(s) { rownames(s) <- NULL; s })   # fry, mroast
fry(y, signed, design, contrast = 2)
```

Here `y` is an `EList` or matrix whose row names are the object's miRNA features. `camera` and `fry` drop members
without a row in `y` and keep a set none is left of, with `NGenes` 0 and no P value. decoupler is not in the `scanpy`
image; its methods use the weights and skip a set with fewer than `tmin` features in the data (5 by default in decoupler
2.2), which leaves out most small sets.

Coverage, one row per set of the collection, also a set the object holds no member of:

| Column | Value |
|---|---|
| `collection`, `source` | the set |
| `members` | its members in the collection |
| `in_object` | those with a feature in the object |
| `features` | the features in the joined set: its size |
| `conflicts` | features left out because their members gave them different weights |

## Limits

- Curated sets follow the literature, so well-studied miRNAs are in many sets and a set's members are those someone
  studied.
- Pathway sets rest on target-interaction evidence and inherit its bias towards studied miRNAs and genes.
- Many sets are small against the few hundred miRNAs a sample expresses: at miRPathDB's highest tier most rat sets have
  one member. The coverage table shows each set's size in the object.
- TransmiR and miRPathDB name miRNAs in miRBase 22 and 21, so miRNAs added later are in none of their sets. A mature
  renamed since keeps its accession and joins; one whose accession miRBase has removed since has no feature in the
  object and is counted in coverage as a member not in the object. The reference collections use the configured
  release.
- A collection exists for an organism only where the resource has it; there is no transfer between species. In an
  object built from MirGeneDB, a feature whose MirGeneDB entry has no miRBase alias is matched only through an
  identical mature that has one (see the join's identical sequences).

## Offline

Only the getters use the network, once per resource release. The prepared tables, the validator and the join read
local files.
