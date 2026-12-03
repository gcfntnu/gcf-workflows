# Small-RNA MuData contract (v0)

## Scope

This contract defines the canonical object of a small-RNA quantification route in `gcf-workflows`: a MuData file
(`.h5mu`) with one AnnData modality per feature level over one sample table.
It is specific to the smallrna workflow until a repository-level contract exists (#548).
It follows the single-cell workflow's [AnnData contract](../../singlecell/docs/anndata-contract.md) where that applies to
bulk small RNA (see [Relation to the single-cell contract](#relation-to-the-single-cell-contract)).

A writer exists for each route that can be `quant.method`.
Today that is UNITAS; a route chosen later by the benchmark (#338) gets its own writer to this contract.

Why MuData: mature miRNAs and isomiRs have different feature axes of different kinds.
The miRNA axis is the reference's complete set; the isomiR axis is the sequences the route counted in the project.
One file keeps them together with one sample table, and each isomiR names its parent miRNA.
Each modality is an ordinary AnnData, so a reader of one level reads that modality alone
(`mudata.read_h5ad(path, 'mirna')`); Bioconductor's MuData package reads the file into a MultiAssayExperiment.
Only the container library `mudata` is needed, not `muon`.

## The object

`quant/<route>/<route>.h5mu`, with the modalities `mirna`, then `isomir`, in that order.
Later levels (e.g. `trf`, `isotrf`) are added after them.

| Part | Content |
| --- | --- |
| `obs` (shared, and the same in every modality) | one row per sample: the sample sheet, the runs, library sizes |
| `mod['mirna']` | `X`: the route's raw miRNA counts under the default rule; `layers`: the counts under each rule; `var`: the reference's miRNA features |
| `mod['isomir']` | `X`: raw counts per isomiR, sparse; `var`: the read, its miRNA and its variant fields |
| `uns` | contract version, route, provenance, reference, the layer rules, library-size meanings, the route's counting notes |

## 1. Observations

- One row per sample, after merging that sample's runs and lanes. `obs_names` are the workflow's sample IDs.
  Every sample the route counted must have a sample sheet row; samples in the sheet that the route did not count are
  left out.
- The sample sheet columns are carried with their types, in the shared `obs` and in each modality's `obs` alike
  (mudata 0.4.1's reader may give the shared `obs` other numeric types than the file holds; a modality's `obs` reads
  as written).
  HDF5 and Bioconductor's reader have no NA, so a gap is an empty string in a text column and NaN in a numeric column.
  A `/` in a column name is written as `%2F` (`%` as `%25`); `uns['obs_column_names']` maps the written names back.
- The runs or lanes of a sample are recorded, so one sample is not assumed to be one library: `R1` (the sample sheet's
  comma-separated FASTQ files), `n_fastq` (their number), and `uns['sample_files']`, a table (`sample`, `file`) of the
  files merged into each sample, by name without directories, in order. The reads of each file are not recorded: the
  files are concatenated before any counting.
- Reads through the workflow's filter, from its merged report per sample (`uns['read_accounting']` names the filter):

  | Column | Meaning |
  | --- | --- |
  | `reads_sequenced` | reads entering the filter: all files of the sample merged (after any subsampling) |
  | `reads_filtered` | reads leaving the filter; the route's input after any spike-in removal is `libsize_input` |

  `obsm['filter_discarded']` holds the reads the filter discarded per sample, by its reason (columns as cutadapt or
  fastp name them). With `filter.trim.quantifier: skip` no filter runs: the columns and `obsm['filter_discarded']` are
  absent and `uns['read_accounting']['filter']` is `none`. The validator checks that they and `reads_filtered` add up to `reads_sequenced`, and that reads
  never grow from `reads_sequenced` to `reads_filtered` to `libsize_input`.
- Reserved sample sheet columns, carried like any other and listed in `uns['reserved_obs']`: `sample_key` (the
  identifier the sample has in other assays of the same material, e.g. its RNA-seq library) and `donor` (the
  individual or source, for paired or repeated designs). They are filled by the project, never invented; when present
  they must have a value for every sample.
- Library sizes, each with its meaning in `uns['library_sizes']`. DE and normalization name the column they use.

  | Column | Meaning (UNITAS) |
  | --- | --- |
  | `libsize_input` | reads the route classified: the sum of UNITAS's top-level classes, i.e. its input after the workflow's filters |
  | `libsize_assigned` | `libsize_input` without UNITAS's `no annotation` and `low_complexity` classes |
  | `libsize_mirna` | reads on the organism's miRNAs in every form: the sum of `mod['isomir'].X` and of `mod['mirna'].layers['all_forms']` |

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
  | `accession` | str | miRBase accession or MirGeneDB ID; empty for an arm |
  | `mirbase_name` | str | the mature's miRBase ID (`hsa-let-7a-5p`); empty for an arm and from MirGeneDB |
  | `mirbase_accession` | str | the mature's miRBase accession (MIMAT); empty for an arm, and from MirGeneDB where its GFF has no alias |
  | `sequence` | str | the mature sequence (DNA); empty for an arm |
  | `hairpins` | str | the hairpins that hold the sequence, comma-separated (the route's names) |
  | `mirbase_hairpins` | str | the miRBase hairpin IDs (`hsa-mir-376d`) with the sequence of one of `hairpins`, sorted, comma-separated; empty from MirGeneDB |
  | `hairpin_accessions` | str | their MI accessions, in the order of `mirbase_hairpins` |
  | `arm` | str | `5p`, `3p` (or both, comma-separated, when the hairpins differ) |
  | `same_sequence` | str | other matures with the identical sequence, comma-separated |
  | `route_reads` | bool | false when the route counts this sequence's reads under another name of `same_sequence` |
  | `counted_in` | str | where the feature can have counts: `all` layers; `all_forms` only (an `arm` feature: its reads have no placement); `none` (`route_reads` false). A zero in a layer the feature cannot be counted in is not a measurement |

  The miRBase columns are the join keys to other resources, from the release the reference records
  (`uns['reference']`). The route's names (index, `name`, `hairpins`) are UNITAS's: no species code, and a reference
  dump keeps one of several identical hairpins, sometimes under a name of its own (`miR-376a` for `hsa-mir-376d`). So
  hairpins are joined by sequence, never by name rule, and one route hairpin can stand for several miRBase hairpins.
  A MirGeneDB reference records no miRBase names; its matures' MIMAT accessions come from the aliases in its GFF.

  How the route treats miRNAs with identical mature sequences is recorded (`same_sequence`, `route_reads`,
  `uns['route_counting']`). UNITAS: they count as one, all their reads on the member with `route_reads` true (the
  name UNITAS keeps for the sequence); the others have no reads (`counted_in` `none`).

## 3. The `isomir` modality

- **Key:** an isomiR is (read sequence, miRNA), not the sequence alone. `var_names` are `<read>|<miRNA>`.
  A read the route counts on several miRNAs appears under each.
- **`X`:** raw counts, samples by isomiRs, sparse (CSR), float64.
- **Variant fields** come from the read sequence by one placement (`rules/quant/scripts/mirgff3.py`), never from the
  route's own labels: the read is placed on the hairpins that hold its miRNA's mature sequence, within a window of
  3 nt from either end of the mature, 3 non-templated 3' bases and 1 substitution.
  Bases that match the hairpin are templated.
  A read outside the window is still counted on its miRNA, without variant fields.
  Signs follow mirGFF3: `+` is a shift towards the 3' end.
- **`var`**: the variant fields (`iso_5p` to `cigar` below) are missing (NA) on every row without placement, and
  only there, so a filter on them alone cannot take an unplaced read for the mature sequence (`iso_5p == 0` is NA,
  not true, for such a row). The integer variant fields are nullable integers (`Int64`). On a placed row, absent
  details are 0 or an empty string. No other column has missing values.

  | Column | Type | Content |
  | --- | --- | --- |
  | `read` | str | the read sequence (DNA), with its non-templated bases |
  | `mirna` | str | the parent: a `var_name` of `mod['mirna']` |
  | `hairpin`, `start`, `end` | str, int, int | the hairpin and the read's 1-based span on it (for a read without placement: its best ungapped position) |
  | `placement` | str | `placed`; `beyond_limits` (outside the window); `no_mature` (counted on an `arm` feature) |
  | `iso_5p` | int | read start against the mature start: -1 one base upstream, +1 one downstream |
  | `iso_3p` | int | end of the templated part against the mature end: +1 one templated base longer, -1 shorter |
  | `iso_add3p`, `iso_add3p_nt` | int, str | the non-templated 3' bases: number and sequence |
  | `iso_snv` | int | substitutions (0 or 1) |
  | `iso_snv_pos`, `iso_snv_region` | int, str | the 1-based position on the read; its mirGFF3 region by that position: `seed` 2-7, `central_offset` 8, `central` 9-12, `central_supp` 13-17, `other` |
  | `iso_snv_ref`, `iso_snv_alt` | str | the hairpin base and the read base |
  | `variant`, `cigar` | str | mirGFF3 `Variant` (`NA`: the mature sequence) and `Cigar` |
  | `hits` | int | the number of miRNAs the read is counted on in this object |
  | `weight` | float | the share of the read's counts in this row, the same in every sample; a read's rows add up to it once |
  | `route_name` | str | the route's names for the read that lead to this miRNA (comma-separated). UNITAS: its hits in the annotation matrix |
  | `route_hits` | int | the read's number of hits in the route (UNITAS: its hits in the annotation matrix; at least `hits`) |

- **How a read is assigned** (UNITAS, #554): from its hits in UNITAS's annotation matrix, which lists each read with
  all its best hits the same in every sample; each hit goes to the feature its name resolves to. A read whose hits go
  to several features is shared in proportion to each feature's reads from reads on that feature alone, summed over
  all samples (an equal share per hit when none has any), so its share on a feature is the same in every sample.
  UNITAS's miR table is not used for this: it files each hit under the read's tail-trimmed sequence and names that row
  after the first hit in SeqMap's output, which follows the hairpin reference, so reads that trim to one sequence are
  pooled under the miRNA whose hairpin comes first in the reference file. The miRNA reads of the matrix and of the miR
  table are checked equal, read by read.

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
| a line: `Read`, `Name`, `Parent`, start/end, `Cigar`, `Hits`, `Filter` | a row of `mod['isomir'].var` (`read`, `mirna`, `hairpin`, `start`, `end`, `cigar`, `hits`) |
| `Variant` (with `Cigar` and `Read` for the details) | the typed variant columns |
| `COLDATA` | the shared `obs` |
| header (version, `source-ontology`, `TOOLS`, reference checksums, placement window) | `uns['provenance']['mirgff3']`, `uns['reference']` |
| `placement`, `weight`, `route_name`, `route_hits` (this workflow's attributes) | the same columns |

`Filter` is `PASS`, or `PASS:ignore` for a read without placement; such a line has `Variant=NA` and `Cigar=.` in the
file, and missing variant fields in the object.
This file names reads by the route's features and hairpins, gives each line the read's share (`weight`) and writes no
`UID`, so mirtop's database-dependent commands find none of its lines. For mirtop and isomiRs, a copy is made from it
(`quant/unitas/unitas.mirtop.gff`, delivered as `exprs/isomirs.mirtop.gff`; a miRBase dump only;
`scripts/unitas_mirtop.py`):

| Route's mirGFF3 | mirtop copy |
| --- | --- |
| `Name`: the feature (`mod['mirna']` var name) | the mature's miRBase ID (`mirbase_name`); the feature is `mirna_id` |
| seqid, `Parent`: the route's hairpin | the release's hairpin of that sequence whose GFF3 lists the mature (first by ID); the route's is `hairpin_id` |
| `Expression`: the read's share on this feature | the read's whole count, on each feature it is on (mirtop's convention); `Hits`, `weight` unchanged |
| no `UID` | mirtop's sequence code (`mirtop.mirna.realign.make_id`), checked to decode to the read |

Left out, and counted in its `## MIRTOP:` header line: reads with a base other than A, C, G or T (mirtop has no UID for
them and stops on them), features without a miRBase name (hairpin arms without a mature), and matures that no hairpin
of the sequence holds in the release's GFF3. A read count that is not whole stops it. mirtop 0.4.30's validator takes
every line, and `mirtop export --format isomir` (with the release's `hairpin.fa` and GFF3, which the
`## MIRTOP_REFERENCE:` line names by checksum) keeps every line, which `isomiRs::IsomirDataSeqFromMirtop` reads.

## 4. Consistency between levels

The validator checks, for every miRNA and sample, that each `mirna` layer equals the sum of `mod['isomir'].X` over the
rows of that miRNA its rule selects, and that `X` equals the default layer. As the rules nest, so do the layers
(`canonical` ≤ `templated` ≤ `templated_tails` ≤ `all_forms`).

UNITAS: its own miRNA table (`mir_counts.tsv`) sums every read per UNITAS name, not a layer per miRNA. The mirGFF3
step checks that UNITAS's miR-table rows add up to that table for every name and sample, and that each sample's miRNA
reads in the annotation matrix equal its miR table's, read by read, and stops on a difference. The validator also
checks that a read's share on each miRNA is the same in every sample (`weight`).

## 5. Integrity

These stop the rule; nothing becomes zero or empty silently:

- a counted sample without a sample sheet row or library sizes; a sample sheet without `R1`;
- a route name that is neither a mature nor a hairpin arm of the reference; a mature sequence in no hairpin;
- duplicate sample, feature or (read, miRNA) identifiers; an isomiR whose miRNA is not a feature;
- a route table that does not add up (UNITAS: a row's tails against its total, rows against its simplified table);
- any validator rule (`smallrna_mudata.py validate`): types, missing values (variant fields missing exactly on the
  rows without placement), `counted_in` against `kind` and `route_reads`, the sums of section 4, `hits` and `weight`,
  library sizes, provenance.

## 6. Provenance (`uns`)

| Key | Content |
| --- | --- |
| `contract` | name, version (`0`), this document |
| `route` | e.g. `unitas` |
| `provenance` | `tool`, `image`, `workflow_commit` (the configuration's `workflow_commit`, else `UNRECORDED`), `mirgff3` (the file's header: version, `source-ontology`, `TOOLS`, reference checksums, placement window) |
| `reference` | the route's reference record (UNITAS: `reference.tsv`): miRNA database and release, dump, verification. Paths keep only their file or folder name; the validator rejects storage paths |
| `mirna_layers`, `mirna_default_layer` | the layer rules and the default |
| `library_sizes` | the meaning of each library-size column |
| `route_counting` | how the route counts multi-hit reads, identical mature sequences and tails |

"Canonical" depends on the reference: a miRNA's dominant 5' form can be an `iso_5p` against miRBase and the mature in
MirGeneDB, so the reference is part of every object.

## Relation to the single-cell contract

Kept: `X` holds the original, unnormalized counts; the feature axis is the complete universe, zero-count features
included; identities are explicit and unique and do not come from file names; incomplete coverage is an error, never
silent missing values.
Different: observations are samples (bulk), not cells; there is no filtered/preprocessed pair; the levels are MuData
modalities sharing `obs`.

## UNITAS implementation and status

- `unitas_mirgff3` (`rules/quant/scripts/unitas_mirgff3.py`): UNITAS's species miR tables and its reference dump to
  `unitas.mirgff3.gff` and the feature table `unitas_mirna_features.tsv`.
- `unitas_mudata` (`rules/quant/scripts/smallrna_mudata.py build`): those, the sample sheet, UNITAS's class table and
  `reference.tsv` to `unitas.h5mu`, written only when it passes the validator.
- Built by `unitas_all`, so by `quant_all` (the `scanpy` image has `mudata` from 1.12.3-1), and delivered as
  `bfq/exprs/unitas.h5mu`.
- `unitas_export` (`smallrna_mudata.py export`): the delivered `mir_counts.tsv` (`mod['mirna'].X` of every feature
  whose `counted_in` is not `none`), `mir_features.tsv` (`mod['mirna'].var`), `isomir_counts.tsv` and
  `isomir_counts_anno.tsv` (`mod['isomir']`), from a valid object (#560). The report's PCA and highly-expressed
  figures read `mod['mirna']`.
