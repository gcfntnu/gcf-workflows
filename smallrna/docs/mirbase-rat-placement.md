# miRBase on the rat genome

## Scope

miRBase 23.1 annotates rat on Rnor_6.0, while smallrna runs rat on Ensembl 113, mRatBN7.2
([#588](https://github.com/gcfntnu/gcf-workflows/issues/588)). gcfdb places the rat hairpins on that genome by sequence
([#587](https://github.com/gcfntnu/gcf-workflows/issues/587)) and writes a GFF3 in miRBase's layout with a record per
hairpin. For rat, the matures' genome loci (`mirna_loci`) and biocore 2.0's extended features read it; human and mouse,
whose miRBase GFF3 is on the genome's assembly, use miRBase's corrected GFF3 there.

| Part | Code | Tests |
|---|---|---|
| Rules (rat only; target `mirbase_genome_gff`, miRBase 23.1 only) | [`gcfdb/mirbase_genome.db`](../../gcfdb/mirbase_genome.db) | [`test_route_guards.py`](../.tests/test_route_guards.py) (dry runs) |
| Placement and checks | [`gcfdb/scripts/mirbase_place.py`](../../gcfdb/scripts/mirbase_place.py) | [`gcfdb/.tests/test_mirbase_place.py`](../../gcfdb/.tests/test_mirbase_place.py) |

## Output

Under the genome's reference directory, `EXT_DIR/ensembl/release-113/rattus_norvegicus/mRatBN7.2/anno/mirbase-<release>/`:

- `genes.placed.<id>.gff3`: `miRNA_primary_transcript` and `miRNA` rows, with `# genome-build-id: mRatBN7.2` and a
  `# placement` line;
- `genes.placed.<id>.tsv`: the record (below);
- `hairpin_hits.tsv`: Bowtie's hits;
- `sources/`: UCSC's rn6-to-rn7 chain and `rn7.chromAlias.txt`, with `sources.tsv` keeping their URLs, SHA-256 and
  download time, as UCSC does not version them.

`<id>` is a digest of the corrected miRBase GFF3's identity (`MIRBASE_GFF_ID`, see the [gcfdb README](../../gcfdb/README.md)),
`mirbase_place.py` and `miraligner_db.py`, so another code version or correction builds its own files.

## Method

- **Hairpins:** Bowtie 1 finds every full-length, ungapped locus of each hairpin in the genome (`-v 2 -a --best
  --strata`, with the genome's shared Bowtie index), and all loci of the best class are kept: exact, else with 1, else
  with 2 mismatches. Each hairpin row says `placement=exact` or `placement=mismatch;mismatches=<n>`. A hairpin without
  a locus is left out and recorded.
- **Mature miRNAs:** at their position in the hairpin, as `miraligner_db.py` finds it from the corrected GFF3, at every
  locus of the hairpin. The corrections' placement-only rows (a paralog's mature, 1 nt off; three in rat 23.1), which
  that leaves out, keep their GFF offset. A hairpin without rows in that GFF3 (ten rat hairpins in 23.1) takes the
  mature miRNAs named after it (`rno-mir-30b`: `rno-miR-30b-5p` and `-3p`), each of which must occur once in the hairpin.
- **IDs** follow miRBase 22.1: a hairpin's further loci are `<accession>_2`, `_3`, ...; a mature accession's rows are
  numbered over the file in genome order, `<accession>`, `<accession>_1`, ..., also when several hairpins share it.
  `Alias` and `Derives_from` give the bare accessions.

## Checks

Each stops the build when it fails:

- the genome differs from the hairpin exactly where Bowtie reports mismatches;
- each mature row is the genome at the mature's position in the placed hairpin (so on a mismatch locus it can differ
  from miRBase's sequence at the mismatch);
- a hairpin's single Rnor_6.0 locus in the corrected GFF3, lifted with UCSC's chain (both ends in one chain's aligned
  blocks, length kept), is one of its placed loci, or holds the hairpin with more mismatches than they do; otherwise
  Bowtie missed it. A lifted locus that is not placed is recorded with its differences; a locus the chain does not lift
  this way is recorded only;
- a lifted locus's UCSC sequence name gives exactly one genome sequence through `rn7.chromAlias.txt`.

## Record

One row per hairpin: its class (`exact`, `several`, `mismatch`, `not found`), loci, mismatches, mature miRNAs, where
their positions came from (`gff`, `name`), the matures at a GFF offset that differs from them (`mature_differs`) and
those covering a locus's mismatch (`mature_mismatches`), the chain check (`agrees`, `lifted elsewhere`, `lifted,
hairpin not placed`, `not lifted`, `no single locus in the GFF3`) and an unplaced lifted locus with its differences
(`lifted_locus`).

## Rat 23.1 on mRatBN7.2

- 517 of 521 hairpins placed: 509 at one exact locus, 6 at several, 2 with mismatches (`rno-mir-214`, 2;
  `rno-mir-3120`, 1).
- Not found: `rno-mir-6715` (one inserted base, inside miR-6715-5p; Bowtie 1 is ungapped), `rno-mir-215` (its miRBase
  hairpin has `NN`, and 2 deletions), `rno-mir-347` and `rno-mir-352`.
- The chain agrees for 507 of the 511 hairpins with one GFF3 locus; 3 are not lifted. `rno-mir-344a-2` is lifted
  elsewhere: its hairpin is identical to `rno-mir-344a-1`'s, and its own copy differs at 6 positions on mRatBN7.2, so
  both are placed at 344a-1's locus, as the identical paralogs at 26 other loci are.
