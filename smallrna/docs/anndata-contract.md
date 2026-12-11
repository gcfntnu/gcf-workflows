# Small-RNA MuData contract (v3)

## Scope

Version 3 adds miRBase's confidence class of each miRBase hairpin to `mod['mirna'].uns['hairpins']` (#694); version 2
added the matures' reference geometry to `mod['mirna'].var` (#704); version 1 added the `lengths` modality
(#666) to version 0. All are drafts, before the contract's first release: fields
can still change without a new version, and an object written under an earlier draft is rebuilt from the route's
outputs, not migrated.

This contract defines the canonical object of a small-RNA quantification route in `gcf-workflows`: a MuData file
(`.h5mu`) with one AnnData modality per feature level over one sample table.
It is specific to the smallrna workflow until a repository-level contract exists (#548).
It follows the single-cell workflow's [AnnData contract](../../singlecell/docs/anndata-contract.md) where that applies to
bulk small RNA (see [Relation to the single-cell contract](#relation-to-the-single-cell-contract)).

A writer exists for each route that can be `quant.method`.
Today those are UNITAS and biocore 2.0 (`unitas_mudata`, `biocore_mudata`); another route gets its own writer to this contract.

Why MuData: mature miRNAs, isomiRs, RNA classes, ncRNA genes and tRNA fragments have different feature axes of
different kinds. The miRNA axis is the reference's complete set; the isomiR, ncRNA and tRNA-fragment axes are what the
route counted in the project; the class axis is the route's classes. One file keeps them together with one sample table,
and each isomiR names its parent miRNA, each tRNA fragment its parent ncRNA feature.
Each modality is an ordinary AnnData, so a reader of one level reads that modality alone
(`mudata.read_h5ad(path, 'mirna')`).
In R, `read_h5mu_modality(path, 'mirna')` of [common/scripts/read_h5mu.R](../../common/scripts/read_h5mu.R) is the
tested reader: it reads one modality with anndataR (the `r-analysis` image of `docker.config`, 1.2.3; 1.4.0 and later
read it another way, chosen by the installed version); `test_smallrna_mudata_r.py` checks that it reads
each modality's obs, var, X, layers and `uns` as mudata does.
The file-level `uns` records are read with `read_h5mu_shared(path)$uns` of the same file,
as named lists whose values are vectors of length one; the same test compares them with mudata's. anndataR's SingleCellExperiment conversion of the result makes
column names syntactic (`Project ID` becomes `Project.ID`); the values stay as written.
Bioconductor's MuData package does not read the file under R 4.5, the R of the `r-analysis` image: MuData 1.14.0
(Bioconductor 3.22) stops at the `nullable-string-array` encoding in which anndata 0.13 stores text sample columns.
MuData 1.18.0 (Bioconductor 3.24, R 4.6) has code for that encoding; reading the object with it is untested.
Only the container library `mudata` is needed, not `muon`.

The object holds what downstream analysis needs: counts, the sample design, the annotation of the
features and isomiRs, the window the isomiRs were placed in, and the reads of every RNA class. Provenance (images, commits, reference files and checksums) and QC (FASTQ files, filter reports)
are recorded outside it; the route's mirGFF3 header keeps its tools and reference checksums.

## The object

`quant/<route>/<route>.h5mu`, with the modalities `mirna`, `isomir`, `classes`, `ncrna`, in that order, then `trf`
when the route counts tRNA fragments (UNITAS does, biocore 2.0 does not), then `spikein` when the project lists
spike-in sets, then `lengths`, the reads by read length (both routes write it).
Later levels (e.g. `isotrf`) are added after them.

| Part | Content |
| --- | --- |
| `obs` (shared, and the same in every modality) | one row per sample: the sample sheet's design columns |
| `mod['mirna']` | `X`: the route's raw miRNA counts under the default rule; `layers`: the counts under each rule; `var`: the reference's miRNA features; `uns['hairpins']`: the hairpins' sequences; `uns['mirna_loci']` (from miRBase): the matures' genome loci and genes |
| `mod['isomir']` | `X`: raw counts per isomiR, sparse; `var`: the read, its miRNA and its variant fields; `uns['loci']` (a route that records it): where the reads lie |
| `mod['classes']` | `X`: every read of each sample in one class row (and part); `var`: the class and part |
| `mod['ncrna']` | `X`: raw counts per ncRNA feature (a gene of a class), sparse; `var`: its class, compartment, gene and name |
| `mod['trf']` | `X`: raw counts per tRNA feature and fragment type, sparse; `layers['absolute']`: each read in full; `var`: the feature and type |
| `mod['spikein']` | `X`: reads per spike-in of the project's sets, and reads on several; `var`: the set and sequence; `uns['counted_by']`: the route or the spike-in filter before it |
| `mod['lengths']` | `X`: reads per class row and misc ncRNA family by read length, sparse; `var`: the kind, row and length |
| `uns` | contract version, route, the miRNA database and release, the layer rules, the placement window |

## 1. Observations

- One row per sample, after merging that sample's runs and lanes. `obs_names` are the workflow's sample IDs.
  Every sample the route counted must have a sample sheet row; samples in the sheet that the route did not count are
  left out.
- The sample sheet columns are carried as written, in the shared `obs` and in each modality's `obs` alike, except
  the file columns (`R1`, `R2`, `paired_end`), which describe the sequencing files, not the design.
  Every value is the text of `sample_info.tsv` (`010` stays `010`, `1.50` stays `1.50`, `NA` stays `NA`), and a gap is
  an empty string: no type is inferred from the values. A type is not a statistical role, so an analysis that needs a
  number converts the text ([analysis architecture](../../docs/analysis-architecture.md), #604).
  The text values are the guarantee; a written object may store a column as categorical text or as plain strings
  (anndata leaves a column with a different value for every sample as strings).
  A `/` in a column name is written as `%2F` (`%` as `%25`), and a column named `_index`, a name anndata reserves, as
  `%5Findex`; `uns['obs_column_names']` maps the written names back.
- Reserved sample sheet columns, carried like any other: `sample_key` (the identifier the sample has in other assays of
  the same material, e.g. its RNA-seq library) and `donor` (the individual or source, for paired or repeated designs). They are filled by the project, never invented; when present
  they must have a value for every sample. Both names are provisional: a project-level declaration of which column
  identifies an individual or the same material in another assay, recorded in the object, is to replace them (#604).
- No library sizes: `obs` holds the sample sheet alone. `mod['classes']` holds every read the route classified, so a
  library size is a sum of its rows, and the analysis chooses which classes count (#555). The DE module uses the miRNA
  column sums. In Python:

  ```python
  classes = mudata.read_h5ad(path, 'classes')
  x, cls = classes.X, classes.var['class']
  total = x.sum(axis=1)                                       # every read the route classified
  mirna = x[:, (cls == 'miRNA').to_numpy()].sum(axis=1)       # = mod['isomir'].X summed
  annotated = x[:, ~cls.isin(['no annotation', 'contaminant']).to_numpy()].sum(axis=1)
  ```

  In R, with `read_h5mu_modality`:

  ```r
  classes <- read_h5mu_modality(path, 'classes')
  x <- classes$X; cls <- classes$var$class
  total <- rowSums(x)
  mirna <- rowSums(x[, cls == 'miRNA', drop = FALSE])
  annotated <- rowSums(x[, !cls %in% c('no annotation', 'contaminant'), drop = FALSE])
  ```

- Descriptors from the sample sheet (`uns['descriptors']`) have room here once configmaker provides them; not part of v0.

## 2. The `mirna` modality

- **Features:** the complete miRNA universe of the route's reference, including features without reads in the project.
  `kind` is `mature` for a mature miRNA, or `arm` for a hairpin arm (`<hairpin>-5p`, `<hairpin>-3p`) that has no mature
  sequence, or several, in the reference (by position, as UNITAS tells the arms apart; no arm feature where a mature
  has the arm's name); a route counts reads there that it cannot give to one mature.
- **`X`:** raw counts in float64 (fractional where the route divides reads), unnormalized: the default layer.
  The file holds the four named layers; anndata 0.13 also lists `X` as `layers[None]` when it reads the object back.
  Normalized or transformed values go in further named layers (e.g. `vsd`), never in `X`; the validator requires the
  four rule layers and allows others beside them.
- **Layers:** a miRNA's count under each rule, as a filter on the isomiR variant fields (section 3), recorded in
  `uns['mirna_layers']`; `uns['mirna_default_layer']` names the one in `X`.

  | Layer | Sums the isomiRs that are |
  | --- | --- |
  | `canonical` | placed, the mature sequence exactly |
  | `templated` | placed, without non-templated bases or substitutions (5' and 3' templated variants included) |
  | `templated_tails` (**default, `X`**) | placed, without substitutions (non-templated 3' tails included) |
  | `all_forms` | every isomiR row, substitutions and reads outside the window included |

  Substitutions stay out of the default but are kept as isomiRs. A substitution in the last bases of a read can also
  be placed as a shorter templated end plus a non-templated tail, because the placement prefers fewer substitutions;
  such reads are in the default.
- **`var`:**

  | Column | Type | Content |
  | --- | --- | --- |
  | index | str | the route's feature ID (UNITAS: the name without the species code; `<name>_<accession>` for matures that share a name) |
  | `name` | str | the name |
  | `kind` | str | `mature` or `arm` |
  | `accession` | str | the reference's own ID of the mature: its miRBase accession (MIMAT), or its MirGeneDB ID (a star feature included); empty for an arm. The join key to the reference the object was built from |
  | `mirbase_name` | str | the mature's miRBase ID (`hsa-let-7a-5p`); empty for an arm and from MirGeneDB |
  | `mirbase_accession` | str | the mature's miRBase accession (MIMAT); empty for an arm, and from MirGeneDB where its GFF has no alias |
  | `sequence` | str | the mature sequence (DNA); empty for an arm |
  | `hairpins` | str | the hairpins that hold the sequence, comma-separated (the route's names) |
  | `mirbase_hairpins` | str | the miRBase hairpin IDs (`hsa-mir-376d`) with the sequence of one of `hairpins`, sorted, comma-separated; empty from MirGeneDB |
  | `hairpin_accessions` | str | their MI accessions, in the order of `mirbase_hairpins` |
  | `arm` | str | `5p`, `3p` (or both, comma-separated, when the hairpins differ) |
  | `same_sequence` | str | other matures with the identical sequence, comma-separated |
  | `counted_in` | str | where the feature can have counts: `all` layers; `all_forms` only (an `arm` feature: its reads have no placement); `none` (the route counts this sequence's reads under another name of `same_sequence`). A zero in a layer the feature cannot be counted in is not a measurement |

  The miRBase columns are the join keys to other resources, from the release the reference records
  (`uns['reference']`). The route's names (index, `name`, `hairpins`) are UNITAS's: no species code, and a reference
  dump keeps one of several identical hairpins, sometimes under a name of its own (`miR-376a` for `hsa-mir-376d`). So
  hairpins are joined by sequence, never by name rule, and one route hairpin can stand for several miRBase hairpins.
  A MirGeneDB reference records no miRBase names; its matures' MIMAT accessions come from the aliases in its GFF.

  How the route treats miRNAs with identical mature sequences is recorded in `same_sequence` and `counted_in`. UNITAS:
  they count as one, all their reads on one member (the name UNITAS keeps for the sequence); the others have no reads
  (`counted_in` `none`).

  The matures' reference geometry follows (#704): what the hairpins in `uns['hairpins']` and the loci in
  `uns['mirna_loci']` give each mature, so that a reader needs no sequence search. Text; a list follows
  `var['hairpins']`, comma-separated; empty for an arm.

  | Column | Content |
  | --- | --- |
  | `hairpin_offsets` | the 0-based start of the mature's first copy in each of its hairpins, where the placement anchors its reads' offsets |
  | `hairpin_after` | the number of hairpin bases after that copy, on each hairpin |
  | `identity` | `identifiable` when each of its hairpins has one genome locus in `uns['mirna_loci']` and shares no mature core with another hairpin; else the reasons, in this order and joined by `; `: `no locus`, `several loci`, `shares a mature core`. Empty without `uns['mirna_loci']` (MirGeneDB) |
  | `shares_with` | the hairpins other than its own that hold its core (its sequence without `max_offset` bases at each end, `uns['placement_window']`) or list a feature of its sequence: other hairpins its placed reads can come from |

  An offset pair (`iso_5p`, `iso_3p`) is possible for a mature when, on one of its hairpins, `iso_5p` ≥ −`hairpin_offsets`
  and `iso_3p` ≤ `hairpin_after`, each within the window (`uns['placement_window']['max_offset']`), and the read keeps
  templated bases (the mature's length + `iso_3p` − `iso_5p` > 0); the seed at a 5' offset `s` is that hairpin's sequence from
  `hairpin_offsets` + `s` + 1, 7 bases. `identity` is relative to the reference the object represents: its hairpins and
  annotated loci, not a unique genomic origin. How the representations use these, and the same filters and sums in
  Python and R: [analytical representations](analytical-representations.md#without-the-builders-filters-and-sums).

- **`uns['hairpins']`** (#556): the hairpins the route places its reads on, one row for each hairpin that
  `var['hairpins']` names and no other, so the template beyond a mature's ends is in the object (which 5' and 3'
  offsets a hairpin allows, the seed of an offset without reads). All columns are text; an empty value is an empty
  string.

  | Column | Content |
  | --- | --- |
  | `hairpin` | the route's name, as in `var['hairpins']` and in the isomiRs' `hairpin` |
  | `sequence` | the sequence the reads are placed on (DNA); it holds the mature sequence of every feature on the hairpin and, at a placed isomiR's `start`, its templated part (the read without `iso_add3p`, `iso_snv_ref` at `iso_snv_pos`) |
  | `mirbase_hairpins` | the miRBase hairpin IDs with this sequence, comma-separated (several where a dump keeps one of identical hairpins); at least one from miRBase, empty from MirGeneDB. A feature's `var['mirbase_hairpins']` and `var['hairpin_accessions']` are the pairs of its hairpins' rows |
  | `hairpin_accessions` | their MI accessions, in the same order |
  | `mirbase_confidence` | miRBase's confidence class of each of them, in the same order (#694): `High`, `Medium`, `Low` or `Not enough data`. Empty on every row when `uns['reference']` names no `mirbase_confidence` source: a MirGeneDB reference, or a miRBase release whose classes were not captured |

  The route's mirGFF3 script writes the table beside the mirGFF3 (`mirgff3.HAIRPIN_COLUMNS`), and
  `smallrna_mudata.py build --hairpin-table` reads it with format v1's reader. It sits in the modality for the reason
  `uns['loci']` does (section 3). The writer computes `var`'s reference geometry from it (above).
  `mirbase_confidence` comes from gcfdb's table of miRBase's classes for the reference's release
  (`--hairpin-confidence`, [`gcfdb/mirbase_confidence.db`](../../gcfdb/mirbase_confidence.db)), joined by MI accession;
  an accession the table lacks or names differently from the row stops the writer, and the validator requires the source
  record to name the reference's release. miRBase classifies a hairpin locus from the reads of all its collected
  datasets (Doran et al. 2026, doi:10.1093/nar/gkag1249): `Not enough data` is not in itself evidence that the
  annotation is wrong. A mature's classes are those of its hairpins' rows, one per miRBase hairpin, never combined into
  one. The classes are reference metadata: no count, layer or other field depends on them.
- **`uns['mirna_loci']`** (#556, an object from miRBase): where the matures lie on the genome, to join them to genomic
  resources (variants, QTLs, host genes, promoters). One row per mature feature, miRBase hairpin and locus of that
  hairpin; a table, not `var` columns, because a mature can lie in several hairpins and a read cannot say which locus
  made it. The genome and the gene annotation are in `uns['reference']` (section 11). Positions are int64, 1-based and
  inclusive; the other columns are text, gene lists comma-separated and empty for none.

  | Column | Content |
  | --- | --- |
  | `mirna` | the mature feature (a `var_name`) |
  | `hairpin` | its hairpin (the route's name, a row of `uns['hairpins']`) |
  | `mirbase_hairpin`, `hairpin_accession` | the miRBase hairpin of this locus, one of the hairpin's pairs in `uns['hairpins']` |
  | `chromosome` | the genome's sequence name (Ensembl's: `1`, `MT`) |
  | `start`, `end`, `strand` | the mature on the genome |
  | `hairpin_start`, `hairpin_end` | the hairpin locus; at the mature's offset in it, the hairpin's sequence is the mature's |
  | `span_from` | `annotation`: miRBase's row of the mature in this locus; `hairpin_sequence`: where the release annotates the mature on another hairpin of the same sequence, the place it annotates there; else the mature's only place in the hairpin's sequence; else, of several copies, the first when it lies on the 5p arm (as the feature writers name the arm) and the last otherwise; anything else stops the script |
  | `mirna_genes` | Ensembl genes of biotype miRNA that overlap the hairpin locus on its strand |
  | `host_genes`, `host_gene_names` | Ensembl genes of other biotypes that contain the hairpin locus on its strand, and their names (else their IDs) |

  `rules/quant/scripts/mirna_loci.py` writes it (rule `mirna_loci`) from the route's feature and hairpin tables,
  miRBase's annotation on the genome (the release's corrected GFF3 for human and mouse; the placement by sequence,
  `gcfdb/mirbase_genome.db`, for rat) and the genome's Ensembl GTF, and stops unless both name the genome's assembly.
  `smallrna_mudata.py build --mirna-loci --genome-assembly --gene-annotation` reads it with format v1's reader. Arm
  features have no rows, nor do the few matures whose miRBase hairpins have no locus on the genome (the script lists
  them). An object from MirGeneDB has no table yet: MirGeneDB's coordinates for mouse and rat are on earlier assemblies.
  For the same reason the table needs miRBase's annotation on the workflow's genome: a mouse project on a miRBase release
  annotated on GRCm38 stops in `mirna_loci`, and the rat placement is checked for miRBase 23.1 only.
  Delivered as `exprs/mirna_loci.tsv` ([implementation](#unitas-implementation-and-status)).

## 3. The `isomir` modality

- **Key:** an isomiR is (read sequence, miRNA), not the sequence alone. `var_names` are `<read>|<miRNA>`.
  A read the route counts on several miRNAs appears under each.
- **`X`:** raw counts, samples by isomiRs, sparse (CSR), float64.
- **Variant fields** come from the read sequence by one placement (`rules/quant/scripts/mirgff3.py`), never from the
  route's own labels: the read is placed on the hairpins that hold its miRNA's mature sequence, within a window of
  3 nt from either end of the mature, 3 non-templated 3' bases and 1 substitution.
  Bases that match the hairpin are templated.
  A read outside the window is still counted on its miRNA, without variant fields.
  The object records the window its reads were placed in (`uns['placement_window']`): it bounds the offsets and tails
  a placed row can have and decides which reads are `beyond_limits`, so the absence of a longer tail or a larger offset
  among the placed rows is the window's doing, not a measurement.
  Signs follow mirGFF3: `+` is a shift towards the 3' end.
- **`var`**: the variant fields (`iso_5p` to `variant` below) are missing (NA) on every row without placement, and
  only there, so a filter on them alone cannot take an unplaced read for the mature sequence (`iso_5p == 0` is NA,
  not true, for such a row). The integer variant fields are nullable integers (`Int64`). On a placed row, absent
  details are 0 or an empty string. No other column has missing values.

  | Column | Type | Content |
  | --- | --- | --- |
  | `read` | str | the read sequence (DNA), with its non-templated bases |
  | `mirna` | str | the parent: a `var_name` of `mod['mirna']` |
  | `hairpin`, `start`, `end` | str, int, int | the hairpin and the read's 1-based span on it, its non-templated 3' bases included (they can run past the hairpin's last base). A read without placement: its best ungapped position, an estimate; one that runs past the hairpin (a read longer than every hairpin of its miRNA; biocore counts a read that overlaps an arm, and its genome locus shows where it lies) spans only its bases on the hairpin, so `end` − `start` + 1 is less than the read's length, and the mirGFF3's `Cigar` soft-clips the others (#700). Such a span that reaches exactly one end of the hairpin names the clipped end: at `start` 1 the read's first bases lie before the hairpin, at the hairpin's last base its last ones after it. A span over the whole hairpin does not say which ends are clipped (`71M1S` and `1S71M` give the same span); the `Cigar` does |
  | `placement` | str | `placed`; `beyond_limits` (outside the window); `no_mature` (counted on an `arm` feature) |
  | `iso_5p` | int | read start against the mature start: -1 one base upstream, +1 one downstream |
  | `iso_3p` | int | end of the templated part against the mature end: +1 one templated base longer, -1 shorter |
  | `iso_add3p`, `iso_add3p_nt` | int, str | the non-templated 3' bases: number and sequence |
  | `iso_snv` | int | substitutions (0 or 1) |
  | `iso_snv_pos`, `iso_snv_region` | int, str | the 1-based position on the read; its mirGFF3 region by that position: `seed` 2-7, `central_offset` 8, `central` 9-12, `central_supp` 13-17, `other` |
  | `iso_snv_ref`, `iso_snv_alt` | str | the hairpin base and the read base |
  | `variant` | str | mirGFF3 `Variant` (`NA`: the mature sequence) |
  | `hits` | int | the number of miRNAs the read is counted on in this object |
  | `weight` | float | the share of the read's counts in this row, the same in every sample; a read's rows add up to it once |

- **How a read is assigned** (UNITAS, #554): from its hits in UNITAS's annotation matrix, which lists each read with
  all its best hits the same in every sample; each hit goes to the feature its name resolves to. A read whose hits go
  to several features is shared in proportion to each feature's reads from reads on that feature alone, summed over
  all samples (an equal share per hit when none has any), so its share on a feature is the same in every sample.
  UNITAS's miR table is not used for this: it files each hit under the read's tail-trimmed sequence and names that row
  after the first hit in SeqMap's output, which follows the hairpin reference, so reads that trim to one sequence are
  pooled under the miRNA whose hairpin comes first in the reference file. The miRNA reads of the matrix and of the miR
  table are checked equal, read by read.

- **`uns['loci']`**, when the route records where its reads lie (biocore 2.0, #628): a table with at least `read`,
  `mirna` (a feature of `mod['mirna']`), `reference`, `start` and `end` (integers, 1-based and inclusive) and `strand`
  (`+` or `-`), one row per read, miRNA and locus: a read and miRNA can have several loci (a mature of two hairpins).
  Each (read, miRNA) is an isomiR of the modality.
  `smallrna_mudata.py build --loci` reads it from the route's table of these columns (format v1's reader).
  It sits in the modality, not in the file-level `uns`, because the tested R reader reads a modality, with its tables, as
  a whole (`test_smallrna_mudata_r.py` checks the table's columns and types in R).

- **The route's own rows** (UNITAS's miR table) are not in the object: they are not the assignment in `X` (above),
  and UNITAS's own tables stay the route's raw output in `quant/unitas/`. (They were `obsm['route_rows']` until #549's
  readers work: Bioconductor's MuData cannot read a sparse `obsm`, which the validator therefore refuses in every
  modality.)

### mirGFF3

The placement writes mirGFF3 (`quant/<route>/<route>.mirgff3.gff`, version 1.2; Desvignes et al. 2019) directly from what
the route counted; `mod['isomir']` is built from that file.
Reads are not realigned to hairpins and `mirtop gff` is not run: an aligner's limits would cap what the route counted.

| mirGFF3 | MuData |
| --- | --- |
| `Expression` per sample | `mod['isomir'].X` |
| a line: `Read`, `Name`, `Parent`, start/end, `Hits`, `Filter` | a row of `mod['isomir'].var` (`read`, `mirna`, `hairpin`, `start`, `end`, `hits`) |
| `Variant` (with `Cigar` and `Read` for the details) | the typed variant columns (`Cigar` stays in the file) |
| `COLDATA` | the shared `obs` |
| header (version, `source-ontology`, `TOOLS`, reference checksums, placement window) | the miRNA database and release in `uns['reference']` and the placement window in `uns['placement_window']`; the rest stays in the file |
| `placement`, `weight` (this workflow's attributes) | the same columns; `route_name` and `route_hits` (the route's own names and hits for the read) stay in the file |

`Filter` is `PASS`, or `PASS:ignore` for a read without placement; such a line has `Variant=NA` and `Cigar=.` in the
file, and missing variant fields in the object. A read without placement that runs past its hairpin has start/end of
its bases on the hairpin and a soft-clipped `Cigar` (`12M10S`: its last 10 bases lie after the hairpin's last base;
#700). biocore 2.0 clips a read whose genome locus runs past the end of a hairpin of an arm it was assigned by there,
at the hairpin's annotated locus in the miRBase GFF3 the route's arms come from (linked to the arm as `uns['mirna_loci']`
links a mature to its loci), unless it lies within such a hairpin at another of its loci; the clipped bases come from
the alignment, so they may mismatch the hairpin. Its other reads without placement keep the best ungapped position, an
estimate. A hairpin locus whose annotated length differs from the hairpin's sequence takes no part either, but only in
the intermediate mirGFF3: the object needs every hairpin locus of `uns['mirna_loci']` to have its sequence's length, so
it is not built from such a reference. UNITAS reads lie within their hairpins. A read longer than every hairpin of its miRNA spans a whole one, clipped on both sides as it
fits best (`2S90M2S`), unless biocore finds from its genome locus that it covers only part of a hairpin.
This file names reads by the route's features and hairpins, gives each line the read's share (`weight`) and writes no
`UID`, so mirtop's database-dependent commands find none of its lines. For mirtop and isomiRs, a copy is made from it
(`quant/unitas/unitas.mirtop.gff`, delivered as `exprs/isomirs.mirtop.gff`; a miRBase dump only;
`scripts/unitas_mirtop.py`):

| Route's mirGFF3 | mirtop copy |
| --- | --- |
| `Name`: the feature (`mod['mirna']` var name) | the mature's miRBase ID (`mirbase_name`), or the identical mature miRBase annotates on the read's hairpin (UNITAS counts `hsa-miR-199a-3p`'s and `hsa-miR-199b-3p`'s one sequence under one name wherever the read lies); the feature is `mirna_id` |
| seqid, `Parent`: the route's hairpin | the release's hairpin of that sequence whose GFF3 lists the mature, else one listing a mature of the same sequence (first by ID); the route's is `hairpin_id` |
| `Expression`: the read's share on this feature | the read's whole count, on each feature it is on (mirtop's convention); `Hits`, `weight` unchanged |
| no `UID` | mirtop's sequence code (`mirtop.mirna.realign.make_id`), checked to decode to the read |

Left out, and counted in its `## MIRTOP:` header line: reads with a base other than A, C, G or T (mirtop has no UID for
them and stops on them), features without a miRBase name (hairpin arms without a mature), and matures the release's
GFF3 annotates on the read's hairpin neither under their name nor under another of their sequence (a mature that lies
inside, or overlaps, another one annotated there, or that the GFF3 annotates on no hairpin). A read count that is not whole stops it. mirtop 0.4.30's validator takes
every line, and `mirtop export --format isomir` (with the release's `hairpin.fa` and GFF3, which the
`## MIRTOP_REFERENCE:` line names by checksum) keeps every line, which `isomiRs::IsomirDataSeqFromMirtop` reads.

## 4. The `classes` modality

- **Features:** the route's classes, each sample's reads all in exactly one row: `<class>`, or `<class>|<part>` for a
  class divided into parts. The rows are the same in every sample, zeros included, in the route's order.
  - A class of ncRNA features has a row per compartment (`tRNA|nuclear`, `tRNA|mitochondrial`).
  - `miRNA` is one row; so are `spike-in` and `contaminant`, where the project adds such sequences. With spike-in sets
    the `spike-in` row is always there, zeros included: the reads the route counted as spike-ins, or those the spike-in
    filter removed before the route (section 7).
  - `no annotation` has the route's parts: UNITAS `piRNA cluster` (unannotated reads inside a piRNA cluster) and
    `unannotated`; biocore 2.0 `no feature`, `unusable` and `unaligned`.

  The classes and their precedence come from `rules/quant/rna_classes.tsv`, shared by the routes (#555, #526).
- **`X`:** reads, float64 (fractional where a read is shared within a class level), unnormalized.
- **`var`:** `class` and `part` (empty without parts), as text.

## 5. The `ncrna` modality

- **Features:** the ncRNA and mRNA features with reads in the project (a tRNA counted only as a fragment's `absolute`
  included, with zeros): one per class and gene. The feature ID is `<class>|<gene_id>`, the unversioned Ensembl gene ID,
  or `<class>|<name>` for a sequence without one (a GtRNAdb tRNA, `rRNA|45S rDNA`, a cDNA symbol). The miRNAs are not
  here; they are `mod['mirna']`.
- **`X`:** raw counts, sparse (CSR), float64. Each route chooses a read's class its own way, so the same read can count
  for different classes in the two routes:
  - UNITAS (`unitas_ncrna`): the classes of the highest level among the read's labels (#555).
  - biocore 2.0: the class most of the read's loci vote for, structured classes outvoting host classes, ties going to
    the higher level ([biocore-route.md](biocore-route.md), step 4).

  Within the class, both share a read among features in proportion to their reads from reads on them alone, summed over
  all samples (#554).
- **`var`:**

  | Column | Type | Content |
  | --- | --- | --- |
  | `class` | str | the class (`tRNA`, `rRNA`, `snoRNA`, `mRNA`, ...), as in `mod['classes']` |
  | `compartment` | str | `nuclear` or `mitochondrial` |
  | `gene_id` | str | the unversioned Ensembl gene ID; empty without one |
  | `name` | str | the gene's name (symbol, GtRNAdb name) |

## 6. The `trf` modality

Only for a route that counts tRNA fragments (UNITAS).

- **Features:** a tRNA feature of `mod['ncrna']` and a fragment type, `<feature>|<type>`, with reads in the project. The
  types are the route's (UNITAS: `5p-tR-half`, `5p-tRF`, `3p-tR-half`, `3p-CCA-tRF`, `3p-tRF`, `tRF-1`, `tRF-leader`,
  `misc-tRF`).
- **`X`:** raw counts, sparse (CSR), float64: the tRNA feature's count divided by where its reads lie, so a feature's
  fragments add up to its count in `mod['ncrna']`. Every tRNA feature has its fragments.
- **`layers['absolute']`:** each read in full on every fragment it lies on (as UNITAS's tRF table counts), so it is
  never below `X` and does not add up.
- **`var`:** `ncrna` (the parent, a `var_name` of `mod['ncrna']`) and `fragment_type`.

## 7. The `spikein` modality

Only when the project lists spike-in sets (`filter.spikein.ref`, #574).

- **Features:** the spike-ins of the sets, in the order the sets are listed and the records within each, by the FASTA
  record's name (the header up to the first whitespace), then `__ambiguous`: the reads on more than one spike-in. Every
  spike-in is a feature, zeros included.
- **`X`:** reads, float64, unnormalized. Who counted them is `uns['counted_by']`:
  - `route`: UNITAS with `filter.spikein.quantifier: native`, from its annotation matrices, which it gets with the
    spike-ins in its reference. A read labelled both spike-in and contaminant counts half for each, as in
    `mod['classes']`, so values can be fractional. The route's own classes have the `spike-in` row.
  - `spike-in filter`: the bowtie filter before the route (`rules/filter/spikein_bowtie.smk`), from exact,
    forward-strand matches over the whole read; it removed those reads, so the route never saw them and the writer adds
    the `spike-in` class row, their sum. biocore 2.0 always, and UNITAS with `bowtie` (the default).
- **`var`:** `set` (the set as `filter.spikein.ref` lists it: a gcfdb name or the project FASTA's path) and `sequence`
  (DNA letters, U read as T, with IUPAC ambiguity codes where the set has them, e.g. the Y of ERCC92's ERCC-00138), as
  text; both empty for `__ambiguous`.
- Each sample's spike-ins add up to its `spike-in` row of `mod['classes']`. Spike-in amounts (e.g. the ERCC mixes'
  concentrations) are not part of the object.

## 8. The `lengths` modality

The reads of each class row and misc ncRNA family by read length (#666), for the report's length distributions and for
QC; written when the route's rule gives the writer its reads by length, which both routes' rules do.

- **Features:** one per class row of `mod['classes']` or misc ncRNA family and read length with reads in some sample,
  named `<kind>|<row>|<length>` (e.g. `class|miRNA|22`, `class|tRNA|nuclear|33`, `family|Y_RNA|31`): the class rows in
  the order of `mod['classes']`, then the families in the order of `misc_rna_families.tsv` (`Y_RNA`, `7SK`, `7SL`,
  `other`), each by length, ascending. A row or family without reads in any sample has no feature.
- **`X`:** reads, float64, sparse, unnormalized: a read counts at the length of the sequence the route counted (after
  trimming), in the class row the route put it in; a read the route shares between rows counts its share in each, so
  values can be fractional.
  - UNITAS: from the annotation matrices, by the class step's own precedence (`unitas_ncrna`, which writes them with
    the classes).
  - biocore 2.0: from the samples' assignments by its own sharing rule (`biocore_lengths`, beside `biocore_tables`).
  - With spike-ins counted by the bowtie filter before the route, the `spike-in` row's lengths are the filter's
    (`spikein_bowtie_lengths`): the reads it removed, by their length.
- **`var`:** `kind` (`class` or `family`) and `row` (a `var_name` of `mod['classes']`, or the family) as text, and
  `length` (int64, 1 or more).
- Each sample's lengths add up to its class rows of `mod['classes']`, every row, and its families to
  `misc_rna_families.tsv`; at each length the families add up to the misc ncRNA class rows (section 9).

## 9. Consistency between levels

The validator checks, for every miRNA and sample, that each `mirna` layer equals the sum of `mod['isomir'].X` over the
rows of that miRNA its rule selects, and that `X` equals the default layer. As the rules nest, so do the layers
(`canonical` ≤ `templated` ≤ `templated_tails` ≤ `all_forms`).

UNITAS: its own miRNA table (`mir_counts.tsv`) sums every read per UNITAS name, not a layer per miRNA. The mirGFF3
step checks that UNITAS's miR-table rows add up to that table for every name and sample, and that each sample's miRNA
reads in the annotation matrix equal its miR table's, read by read, and stops on a difference. The validator also
checks that a read's share on each miRNA is the same in every sample (`weight`).

The classes, for every sample:
- the `miRNA` class equals the sum of `mod['isomir'].X`, and so of `mod['mirna'].layers['all_forms']`;
- each class and compartment of the ncRNA features is a `mod['classes']` row, which their counts add up to (a row with a
  compartment as its part and no features is zero);
- with `mod['trf']`, every tRNA feature's fragments add up to its count in `mod['ncrna']` (a feature without
  fragments: zero), and every fragment's parent is a tRNA feature;
- `mod['spikein']` and a `spike-in` row of `mod['classes']` come both or neither, and the spike-ins add up to that row
  (one row, without a part);
- with `mod['lengths']`, each class row's lengths add up to it, each misc ncRNA family's to the family in
  `misc_rna_families.tsv`, and at each length the families to the misc ncRNA class rows.

UNITAS: the class step (`unitas_ncrna`) stops unless each sample's reads, miRNA and unannotated reads and
its piRNA-cluster part equal UNITAS's own summary; precedence moves reads only between the other classes.

## 10. Integrity

These stop the rule; nothing becomes zero or empty silently:

- a counted sample without a sample sheet row or class rows; a reference record without the miRNA database or release;
- a route name that is neither a mature nor a hairpin arm of the reference; a mature sequence in no hairpin;
- duplicate sample, feature or (read, miRNA) identifiers; an isomiR whose miRNA is not a feature;
- a route table that does not add up (UNITAS: a row's tails against its total, rows against its simplified table);
- any validator rule (`smallrna_mudata.py validate`): types (the sample sheet's columns as text), missing values (variant fields missing exactly on the
  rows without placement), `counted_in` against `kind`, `same_sequence` and the counts, the sums of section 9, `hits`
  and `weight`, the `uns` keys, placed rows inside the placement window, every row's start and end within its hairpin
  and over its read (section 3), the hairpin table against the features (its confidence classes against the
  reference's source) and
  the placed isomiRs, the loci table against the features and hairpins, the matures' reference geometry against both
  (the anchors recomputed, `identity` from the loci and `shares_with`; which hairpins hold a core is the writer's
  search, checked by the tests), no sparse `obsm`, the
  classes, ncRNA features and tRNA fragments against each other and the isomiRs (section 9), and the spike-ins:
  at least one spike-in, `__ambiguous` last and only there (zero with one spike-in), every spike-in with its set and
  sequence, `uns['counted_by']`, and the lengths: features named and ordered as section 8 gives them;
- a spike-in table whose rows are not the spike-ins of the listed sets in their order, then `__ambiguous`, or that
  names a sample the mirGFF3 lacks or misses one; a record without a name, or a name twice across the sets; with
  `--spikein-prefiltered`, route totals that already have a `spike-in` row;
- a length table (`--lengths`, and with spike-ins counted before the route `--spikein-lengths`) with a kind, row or
  sample the object lacks, a length that is not a whole number of 1 or more, a cell twice, or a `spike-in` row from the
  route when the filter counted the spike-ins (the filter's table gives that row and only it); with spike-ins counted
  before the route, lengths without the filter's or the filter's without the route's;
- a class, ncRNA or tRNA-fragment table of the route (the writer's input format v1) that names a sample or feature it
  should not, misses a sample, counts a cell twice, has a count that is not a non-negative number, gives two samples
  different class rows, names a column twice or has a row with more or fewer fields than its header;
- a mirGFF3 file whose header does not record the placement window.

## 11. `uns`

| Key | Content |
| --- | --- |
| `contract` | name, version (`2`), this document |
| `route` | e.g. `unitas` |
| `reference` | `mirna_database` (`mirbase` or `mirgenedb`) and `mirna_release`: what the names, accessions and "canonical" refer to; with `mod['mirna'].uns['mirna_loci']`, `genome_assembly` (e.g. `GRCh38`) and `gene_annotation` (e.g. `Ensembl 116`; the GTF's path when the workflow reads a project `ref_dir` that may hold another release); with confidence classes in `mod['mirna'].uns['hairpins']`, `mirbase_confidence`, their source (`miRBase 23.1 browse table, retrieved 2026-12-10`), absent without them |
| `mirna_layers`, `mirna_default_layer` | the layer rules and the default |
| `placement_window` | `max_offset` (nt from either end of the mature), `max_added` (non-templated 3' bases) and `max_substitutions`: the window the reads were placed in, from the mirGFF3 header's `PLACEMENT` line |
| `obs_column_names` | only when a sample sheet column name had a `/` or `%` or was `_index`: the written names mapped back |

"Canonical" depends on the reference: a miRNA's dominant 5' form can be an `iso_5p` against miRBase and the mature in
MirGeneDB, so the reference is part of every object.

## 12. New fields

Where a field added to the object goes (#705). The existing `uns` tables and records stay where they are.

- **Columns first.** A fact about a sample is an `obs` column; a fact about a feature is a `var` column of its
  modality. Counts and other values per sample and feature are matrices (`X`, layers, a modality), never `obs`, `var` or
  `uns`.
- **Partial fill is allowed.** A column can be filled for some rows only; this contract states what an empty value
  means for that column.
- **One separator.** A one-to-many link is a text column of items separated by `,`. A set is sorted. A positional
  list names the column it follows and has one item per item there, or is empty as a whole where the column does not
  apply to the row. An empty string is the empty list. Items are never empty and never contain `,`: R's `strsplit`
  drops a trailing empty item. `|` stays reserved for composite identifiers (`<read>|<miRNA>`, `<class>|<part>`), which
  a list can hold.
- **No nesting.** A relation that needs a second list level, carries several typed attributes per link, or describes
  another entity (precursors, genome loci) is a table: a data frame in the modality's `uns`, read by the tested R
  reader and added to its test (`test_smallrna_mudata_r.py`), and exported as a table where users need it. `uns` also
  holds small records about the whole object or modality: contract, route, reference, rules (section 11).
- **Not in the object.** QC reports and the provenance of the run stay outside, as the scope says.

The lists in the object today:

| Column | Kind |
| --- | --- |
| `mod['mirna'].var`: `hairpins`, `mirbase_hairpins`, `arm`, `shares_with` | sets, sorted |
| `mod['mirna'].var['same_sequence']` | a set in the route's order, not sorted: UNITAS keeps the dump's order, biocore sorts by feature ID |
| `mod['mirna'].var['hairpin_accessions']` | positional, follows `mirbase_hairpins` |
| `mod['mirna'].var`: `hairpin_offsets`, `hairpin_after` | positional, follow `hairpins`; empty for an arm feature |
| `mod['mirna'].uns['hairpins']`: `mirbase_hairpins`; `hairpin_accessions`, `mirbase_confidence` | a sorted set; positional, follow it |
| `mod['mirna'].uns['mirna_loci']`: `mirna_genes`, `host_genes`; `host_gene_names` | sorted lists, an ID repeated where the GTF repeats its gene row; positional, follows `host_genes` |

Two values keep their own form: `mod['mirna'].var['identity']` joins its reasons with `; ` in a fixed order (section 2),
and `mod['isomir'].var['variant']` is mirGFF3's `Variant`, whose tags mirGFF3 separates with `,`.

## Relation to the single-cell contract

Kept: `X` holds the original, unnormalized counts; the miRNA axis is the complete universe, zero-count features
included (the isomiR, ncRNA and tRNA-fragment axes are what the route counted, and the class axis its classes); identities are explicit and unique and do not come from file names; incomplete coverage is an error, never
silent missing values.
Different: observations are samples (bulk), not cells; there is no filtered/preprocessed pair; the levels are MuData
modalities sharing `obs`.

## UNITAS implementation and status

- `unitas_mirgff3` (`rules/quant/scripts/unitas_mirgff3.py`): UNITAS's species miR tables and its reference dump to
  `unitas.mirgff3.gff` and the feature table `unitas_mirna_features.tsv`.
- `unitas_ncrna` (`rules/quant/scripts/unitas_ncrna.py`, #555): UNITAS's annotation matrices and summaries and the
  reference dump to the classes, ncRNA features and tRNA fragments (`quant/unitas/ncrna/`, the writer's input format v1);
  with `native` spike-ins also UNITAS's reads per spike-in (`spikeins.tsv`, #574). UNITAS's labels carry its own form of
  the FASTA header; the step maps them back to the record names and stops when two records would share a label.
- `unitas_mudata` (`rules/quant/scripts/smallrna_mudata.py build`): those, the sample sheet and `reference.tsv` to
  `unitas.h5mu`, written only when it passes the validator.
- Built by `unitas_all`, so by `quant_all` (the `scanpy` image has `mudata` from 1.12.3-1), and delivered as
  `bfq/exprs/unitas.h5mu` when UNITAS is the delivered route.
- `unitas_export` (`smallrna_mudata.py export`): the tables for delivery, from a valid object (#560, #555), a row per
  feature and a column per sample:
  - `mir_counts.tsv` (`mod['mirna'].X` of every feature whose `counted_in` is not `none`), `mir_features.tsv`
    (`mod['mirna'].var`, ending with `counted_in` and the reference geometry columns), `isomir_counts.tsv` and
    `isomir_counts_anno.tsv` (`mod['isomir']`);
  - `class_counts.tsv` (`mod['classes']`), `ncrna_counts.tsv` and `ncrna_features.tsv` (`mod['ncrna']`);
  - `misc_rna_families.tsv`: the misc ncRNA features by family (Y RNA, 7SK, 7SL, other, by gene name), Y RNA genes
    without a Y RNA name by gene ID; the families add up to the misc ncRNA class;
  - `trf_counts.tsv`: the tRNA fragments summed per isoacceptor, a mitochondrial tRNA by its name; it adds up to the
    tRNA class. `trf_fragment_counts.tsv` and `trf_fragment_absolute.tsv`: `mod['trf']`'s X and `layers['absolute']`.

  - `mirna_loci.tsv` (`mod['mirna'].uns['mirna_loci']` as stored, #556), from a miRBase dump only.
  - `spikein_counts.tsv` (`mod['spikein']`, #574), with spike-in sets only, for both routes.
  - The report logs (#664), `export/multiqc/<sample>.smallrna.json`, for gcf-multiqc's `gcf_smallrna` module (log
    version 1, gcfntnu/gcf-multiqc#13): the sample's `classes` (as `class_counts.tsv`), `misc_rna_families`,
    `mirna_table_reads`, `mirna_detected` (miRNAs with at least 3 and 10 reads) and `mirna_top10_reads` (from
    `mir_counts.tsv`), `spikein_counted_by` with a spike-in class, `lengths` and `misc_rna_family_lengths` from
    `mod['lengths']` (#666; every class, `{}` without reads, and the four families, as {length: reads} with the
    lengths as decimal text, ascending), and `filtered_reads`, the reads the trim route passed
    on, from its report (cutadapt's or fastp's merged report; with `skip` the count of the reads). A sample whose classes
    do not add up to them stops the export. Delivery links them into `bfq/logs/<sample>/`.

  biocore 2.0's `biocore_export` writes the same without the tRNA tables (no `trf`), and `isomir_loci.tsv`
  (`mod['isomir'].uns['loci']`). A table the object cannot give stops the export before it writes anything. The
  report's PCA and highly-expressed figures read `mod['mirna']`.
- Delivery (`bfq_level2_exprs`, #555) links the tables of the one route `quant.method` names into `bfq/exprs/`, with
  its object and `quant/<route>/settings.tsv`; with both routes listed it stops, while `quant_all` runs both.
- What UNITAS's counting leaves in the object, and what the placement limits: [UNITAS counting limitations](unitas-route.md#counting-limitations) (#561).
