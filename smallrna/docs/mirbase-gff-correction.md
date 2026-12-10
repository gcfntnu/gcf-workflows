# miRBase GFF3 correction

[`gcfdb/mirbase.db`](../../gcfdb/mirbase.db) downloads the hairpin and mature sequences and the genome GFF3 of `db.mirbase.release`. The
GFF3 that every consumer reads, `EXT_DIR/mirbase/<organism>/release-<release>/anno/genes.<id>.gff3` (named after the
corrections, below), is miRBase's file
(`sources/<code>.gff3`) corrected with the reviewed rows of
[`gcfdb/tables/mirbase_gff_corrections.tsv`](../../gcfdb/tables/mirbase_gff_corrections.tsv) and checked by
[`mirbase_gff_correct.py`](../../gcfdb/scripts/mirbase_gff_correct.py) ([#429](https://github.com/gcfntnu/gcf-workflows/issues/429)).
Its consumers:

- with a miRBase dump, UNITAS's annotation, its feature info `genes.<id>.tsv` and the mirGFF3 for mirtop (`unitas_mirtop`),
  so a coordinate correction can change isomiR output too (`smallrna/rules/quant/unitas.smk`); with a MirGeneDB dump,
  UNITAS uses the dump's own annotation;
- for human and mouse, the matures' genome loci (`smallrna/rules/quant/mirna_loci.smk`) and the miRBase arms of
  biocore 2.0's extended features (`gcfdb/extended_features.db`); rat uses the [placement](mirbase-rat-placement.md)
  instead, which is checked against this GFF3 and named after its identity;
- the genomic clusters of the miRBase reference collections (`gcfdb/mirbase_collections.db`,
  [knowledge resources](knowledge-resources.md#reference-collections));
- the references of the benchmark's routes ([routes](../benchmark/routes.md#references)).

## Rules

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

## miRBase 23.1's corrections

- hairpin rows that cover only the stem, with their matures placed from them; some of these rows have no strand;
- hairpin rows not updated when release 23 changed the hairpin sequence;
- mature rows away from their sequence;
- in mouse, rows still on GRCm38 instead of GRCm39.

The new positions are where the hairpin sequences lie exactly in GRCh38, GRCm39 and Rnor_6.0. Matures whose sequence
differs from a paralogous hairpin are placed at their best match and checked for placement only. Releases 20, 21 and 22
pass unchanged; 22 checks three rat rows for placement only, as their accession is missing from its `mature.fa`.
