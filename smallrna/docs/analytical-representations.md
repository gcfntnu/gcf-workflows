# Analytical representations of the small-RNA object

## Scope

A route's MuData object ([MuData contract](anndata-contract.md)) is the one primary dataset of a small-RNA project. An
analytical representation is a count matrix derived from it for one kind of question: how a miRNA's reads divide over
its forms, rather than how many reads it has. This document defines the representations, their universe, parents,
components and denominators, the invariants the code checks, and their limits (#578), and the processing measurements
built on them (#695): endpoints, joint products, tails and forms per mature, and arms and duplex offsets per precursor.
Using a representation as model input is #566; which rule the usage tests use is #565's decision. Representations are
measurements, kept apart from statistical inference: they hold counts and their denominators, and no fractions, scores,
thresholds or tests.

| Part | Code | Tests |
|---|---|---|
| The universe, the builder with its sum check, `isomir_usage`, `canonical_usage` | [`smallrna_representations.py`](../rules/quant/scripts/smallrna_representations.py) | `smallrna/.tests/test_smallrna_representations.py` |
| The DE analysis's step: `isomir_usage` or `canonical_usage` of the object's default layer written to a file, with the object's MD5 and the layer in `uns['source']` (#566, [differential expression](differential-expression.md#isomir-and-usage-models)) | [`analysis/scripts/representation.py`](../analysis/scripts/representation.py) (rule `smallrna_representation`) | `smallrna/analysis/.tests/test_representation.py` |
| The processing representations (#695): `processing_5p`, `processing_3p`, `processing_joint`, `tailing`, `form_usage`, and per precursor `hairpin_identity`, `arm_usage`, `duplex_offsets` | [`smallrna_processing.py`](../rules/quant/scripts/smallrna_processing.py) | `smallrna/.tests/test_smallrna_representations.py` |

The module imports the object's validator (`smallrna_mudata.py`) and the layer rules (`mirgff3.py`), so a representation
cannot count other rows than the object's layers do. It builds a representation in memory from a valid object; writing
one to a file on request comes with its CLI and rule (#578). The DE analysis's step (above) writes the two it reads.
`smallrna_processing.py` builds on `smallrna_representations.py` (its compositions go through `compose()`), in a module
of its own. The reference geometry both read, where each mature lies in its hairpins and whether a hairpin is
identifiable, is stored in the object's `mod['mirna'].var` (#704); each representation is also a filter and a sum per
group of the object's columns ([below](#without-the-builders-filters-and-sums)).

## The universe

Every representation names one of the object's four layer rules (`mirgff3.LAYER_RULES`, recorded in the object's
`uns['mirna_layers']`) as its universe: the isomiR rows that rule counts (`mirgff3.in_layer`), with no other filter.

| Rule | The rows it counts |
| --- | --- |
| `canonical` | placed, the mature sequence exactly |
| `templated` | placed, without non-templated bases or substitutions |
| `templated_tails` (**default**) | placed, without substitutions |
| `all_forms` | every isomiR row, substitutions, reads outside the placement window and reads on hairpin arms included |

The default is `templated_tails`, the object's `X`: a parent's total is then its count in the delivered
`mir_counts.tsv`. A representation refuses a rule it is not defined for: `canonical_usage` needs placed rows, so it takes
the first three, as do the offset, joint and tail compositions and the precursor measurements; `form_usage` takes
`all_forms` only. Eligibility is decided on `placement` first, so a row without placement, whose variant fields are
missing, is never taken for the mature sequence.

## Parents

A composition's parents are the miRNA features of `mod['mirna']` that can have counts under the rule, by `counted_in`
(`arm_usage`'s parents are hairpins instead, below):

| `counted_in` | Parent under |
| --- | --- |
| `all` (a mature the route counts reads under) | every rule |
| `all_forms` (a hairpin arm: its reads have no placement) | `all_forms` only |
| `none` (a mature whose identical sequence the route counts under another name of `same_sequence`) | no rule: left out, never given a zero |

A parent without reads in the project is still a parent, with a total of zero. A row of the universe on a feature that is
no parent stops the build, naming the rows and features: leaving it out would lose its counts unseen. The routes'
objects have none: a `none` feature has no counts (the validator checks it), and an arm feature's rows have no
placement (the writers give them none; the validator does not compare placement with the feature's kind).

## Compositions

A composition divides each parent's rows of the universe into components, each row into exactly one, and sums the
rows' counts per component and sample.

- **Counts as the object holds them:** raw, unnormalised and unrounded float64 from `mod['isomir'].X`. A read the route
  counts on several miRNAs is in `X` with its share on each, the same in every sample; the share is used as it is, and
  `weight` is never applied again. Where its miRNAs differ in eligibility, only its eligible shares are in the universe.
- **Components** are either fixed categories, which every parent has, zeros kept, so the features are the same in every
  project of one reference; or the components observed in the project, which differ between projects.
- **Feature IDs** are unique and explicit, and every component names its parent, a feature of `mod['mirna']`, so the
  parent's miRBase names and accessions are at hand for set tests. Parents are sorted by name, components by parent and
  then component (fixed categories in their listed order), so the result does not depend on the order of the object's
  rows or features.
- **No fractions, log-ratios or metrics** are stored: a composition is counts, its parents' totals and its universe.

## Denominators and the sum check

A parent's total is its count in the layer of the universe's rule, `mod['mirna'].layers[<rule>]`, which the validator
already checks against the isomiR rows. For `arm_usage`, a hairpin's total is the sum of its matures' counts in
the layer, and its arms add up to it by construction. The representation carries these totals in its `parents` modality, copied, so a
consumer that filters or drops components still has them.

The builder validates the object first (`smallrna_mudata.validate`) and stops on any broken rule. Before it sums
anything, it stops on a row of the universe that is on no parent (above), and on a row given no component or a
component that is not one of the categories, naming the rows, however small their counts. A representation's labels
are paired with the rows by their IDs (`<read>|<miRNA>`), never by position, and must name every row once. Last, it
checks for every parent and sample that the components add up to the parent's total, within the validator's tolerance
(1e-6 absolute plus 1e-9 relative), and stops otherwise, naming the first parents that do not. It follows that:

- components are non-negative and add up to their parent's count in the layer, in every sample;
- the components of all parents add up, per sample, to the whole layer (under the `templated_tails` default, the
  delivered miRNA counts' column sums);
- the parents' totals are the object's layer values exactly;
- the object itself is never changed: the representation's counts, tables and `uns` are copies.

## The representations

| Name | Universe | Parent | Components | Feature ID |
| --- | --- | --- | --- | --- |
| `isomir_usage` | any rule | miRNA | the isomiR rows of the universe, observed | the isomiR's, `<read>\|<miRNA>` |
| `canonical_usage` | `canonical`, `templated`, `templated_tails` | miRNA | fixed: `canonical`, `non_canonical` | `<miRNA>\|canonical`, `<miRNA>\|non_canonical` |
| `processing_5p` | the placed rules | miRNA | fixed: 5' offsets −3 to +3 | `<miRNA>\|-1`, `<miRNA>\|0`, `<miRNA>\|+1` |
| `processing_3p` | the placed rules | miRNA | fixed: templated 3' offsets −3 to +3 | as `processing_5p` |
| `processing_joint` | the placed rules | miRNA | joint products (5' offset, 3' offset), observed | `<miRNA>\|-1:+1` |
| `tailing` | the placed rules | miRNA | fixed: `none`, `A`, `U`, `other`, `mixed`, `ambiguous` | `<miRNA>\|U` |
| `form_usage` | `all_forms` | miRNA | fixed: `templated`, `tailed`, `substituted`, `beyond_limits`, `no_mature` | `<miRNA>\|beyond_limits` |
| `arm_usage` | the placed rules | identifiable hairpin | fixed: `5p`, `3p` | `<hairpin>\|5p` |

- **`isomir_usage(mdata, layer='templated_tails')`**: every row of the universe on a parent is a component of its own,
  as it is. The composition the usage tests of #565 and #566 start from, and the one diversity metrics are computed on.
  Its `var` has `parent`, `component` (the read), and the row's `hairpin`, `start`, `end`, `placement`, variant fields,
  `hits` and `weight` as annotations. Under `all_forms` the arm features are parents too, and rows without placement
  are components, with missing variant fields.
- **`canonical_usage(mdata, layer='templated_tails')`**: `canonical` is the rows the `canonical` rule counts, the
  reference's mature sequence; `non_canonical` the universe's other rows. Both are counted from the rows, not by
  subtracting layers, so they are exact and never negative; they equal `layers['canonical']` and the layer minus it.
  Under the `canonical` rule, `non_canonical` is zero. "Canonical" is the reference's mature sequence (the database and
  release are in `uns['reference']`), which need not be a miRNA's most frequent form, and a miRBase and a MirGeneDB
  object can call different forms canonical.

### Endpoints, tails and forms (#695)

Offsets follow mirGFF3: `+` is a shift towards the 3' end. `iso_5p` +1 starts one base downstream (shorter), −1 one
base upstream; `iso_3p` is the end of the read's templated part against the mature's end, so non-templated bases do
not move it. The window's largest offset is read from `uns['placement_window']`.

- **`processing_5p(mdata, layer='templated_tails')`**: the rows by `iso_5p`. Annotations: `offset`; `possible`, whether
  the reference geometry allows that start on one of the mature's hairpins (`mature_placements()`: `iso_5p` ≥
  −`var['hairpin_offsets']`, the mature's first copy, where `mirgff3.place()` anchors it, within the window). False is
  certain: no placed read can have the offset. True means the read fits the hairpin; in a repetitive sequence
  `place()` can still rank smaller offsets first for it;
  `in_universe`, whether the layer's rule counts such a read at all (`mirgff3.in_layer`; under `canonical` only offset
  0); `seed`, read positions 2–8 at that start, taken from the hairpins' sequences in `uns['hairpins']` (7 nt, as targeting tools define the seed; the
  contract's `iso_snv_region` calls positions 2–7 `seed`). Several seeds, comma-separated, where the mature's hairpins
  differ upstream of it; empty where the offset is not possible. Without substitutions in the placed rules, the seed
  is fixed by the mature and the 5' offset where the offset has one seed, and there this composition is also the
  within-miRNA seed usage. Where it lists several (offsets −2 and −3 of a mature whose hairpins differ upstream), the
  component counts the reads of all of them together: endpoint usage with candidate seeds, not seed usage.
- **`processing_3p(mdata, layer='templated_tails')`**: the rows by `iso_3p`, with `offset`, `possible` (`iso_3p` ≤
  `var['hairpin_after']` on one of the mature's hairpins) and `in_universe`.
- **`processing_joint(mdata, layer='templated_tails')`**: the rows by (`iso_5p`, `iso_3p`), the products observed in
  the project, with both offsets as annotations. Summed over 3' offsets it is `processing_5p`, over 5' offsets
  `processing_3p` (the tests check both). It separates a mature's most frequent product from the most frequent 5' and
  3' ends chosen apart, which need not belong to one product. A product without rows has no component: it is zero in
  every sample. Whether it is possible needs both ends on one hairpin (`mature_placements()` lists such pairs); it does not
  follow from the two offsets' `possible` where a mature lies on several hairpins, as one can allow the 5' offset and
  another the 3' offset.
- **`tailing(mdata, layer='templated_tails')`**: the rows by their non-templated 3' bases (`iso_add3p_nt`): `none`; `A`
  or `U` (only that base; `U` is `T` in the object's DNA alphabet); `other` (only C or only G); `mixed` (more than one of
  A, C, G, T); `ambiguous` (any other base). Under `templated_tails`, `none` is `layers['templated']`. Annotation:
  `in_universe`, False for every category but `none` under `canonical` and `templated`, which count no tails.
- **`form_usage(mdata, layer='all_forms')`**: every row by form: a placed row is `substituted` with a substitution in
  its templated part (with or without a tail), else `tailed` with non-templated 3' bases, else `templated`;
  `beyond_limits` and `no_mature` by placement. For a mature, `templated` is its count in
  `layers['templated']`, `templated` and `tailed` add up to `layers['templated_tails']`, and `substituted` and
  `beyond_limits` are the reads the placed rules leave out. An arm feature's reads are all `no_mature`. Annotation:
  `possible`, whether the parent's kind can have the form; a row whose placement its feature's kind cannot have (a
  placed row on an arm feature, which the validator does not check) stops the build. It does not split off the
  canonical sequence:
  `canonical_usage` does.

**Additions and substitutions.** `substituted` is a mismatch inside the read's templated part; a tail is bases after
it. The placement prefers no substitution: a mismatch in a read's last 3 bases is placed as a templated part ending
that many bases before the read's end plus a tail of that length, provided that templated end still lies within the
window (`uns['placement_window']`, a 3' offset of at least −3); otherwise, and for a mismatch further in, it is a
substitution. So a 3' sequencing error or a 3' variant of the reference usually counts as `tailed` in `form_usage`, in
its base's `tailing` category and at a 3' offset shorter than the read's: a read already 3 bases short with a mismatch
at its end stays `substituted`, while one 3 bases longer than the mature with a mismatch at its end is tailed at +2. The
tail categories describe observed bases, not which enzyme or error made them.

**Precision is conditional on eligibility.** Endpoint and tail measurements on `templated_tails` describe the reads
the placement window accepts, without substitutions. The reads outside it are a complementary measurement, not a
part of precision: `form_usage`'s `beyond_limits` and `substituted` against the parent's `all_forms` count. Under
`all_forms` a read outside the window has no offsets. Its hairpin coordinates are an estimate, its best ungapped
position on the hairpin, except where biocore 2.0's genome locus shows that it runs past a hairpin end: then they are
its span on the hairpin from the genome, clipped to the hairpin (#700, [contract](anndata-contract.md)). UNITAS reads
keep the estimate. (A hairpin locus whose annotated length differs from the hairpin's sequence keeps it too, but only in
the intermediate mirGFF3: the object needs consistent lengths and is not built from such a reference.) `isomir_usage`
carries either as it is.

### Precursors (#695)

These measure a precursor (a hairpin of `mod['mirna'].uns['hairpins']`) rather than a mature: they need the hairpins'
genome loci (`uns['mirna_loci']`, an object from miRBase) and stop on an object without them.

- **`hairpin_identity(mdata)`**: whether the object ties a hairpin's reads to one locus, a row per hairpin with `loci`,
  `matures`, `shares_with`, `identifiable` and `reason`, from the matures' `var['shares_with']` and `uns['mirna_loci']`;
  each mature's `var['identity']` is that of its hairpins (#704). A hairpin is identifiable when it
  has one genome locus and no mature's core lies in it and in another hairpin. The core is the mature without its first
  and last `max_offset` bases; every placed templated read of the mature holds it, so a read of that mature could come
  from any hairpin that holds the core, whichever hairpin the route names; the object's writer searches the hairpins
  for the cores once (`smallrna_mudata.core_holders()`), into `var['shares_with']`. This covers a mature listed on several
  hairpins, identical hairpins at several loci, and a paralog that holds a mature's core but not the whole mature
  (`mmu-let-7f-2` in miRBase 23.1, #701). Reasons: `no locus`, `several loci`, `shares a mature core`.
  Identifiable is relative to the reference the object represents, its hairpins and their annotated loci: a hairpin
  identifiable in one release can stop being so when a paralog is added. It does not establish a unique genomic or
  molecular origin: identical or similar sequence elsewhere in the genome (#693's evidence), unannotated loci and
  reads of other origin that the route counts as the mature are not seen here. A paralog the object does not
  represent is not seen either: the writers' hairpin tables hold the hairpins the features name, so a miRBase hairpin
  whose only mature differs from the one it is annotated with would be missing. In miRBase 23.1 (human and mouse) every
  such paralog has a mature of its own, so it is represented and the rule leaves both hairpins out (#701); biocore's
  read loci (`mod['isomir'].uns['loci']`) are not used here.
- **`arm_usage(mdata, layer='templated_tails')`**: each identifiable hairpin's count by arm, summed from its matures'
  counts in the layer (they lie on that hairpin only). The arm is the mature's by position (`var['arm']`, as UNITAS
  tells the arms apart), so a mature named `-5p` can be in the `3p` component. Both arms for every hairpin, with
  `matures` and `possible`:
  an arm without a mature the layer counts is not measured (`possible` False), never an observed zero. The `parents`
  are the hairpins, with their miRBase names and genome locus; the other hairpins are not parents, and are listed in
  `uns['not_identifiable']` with their reason. Both-arm support is both arms `possible` and above zero; the absence of
  the other arm is descriptive, and weak evidence at low depth. The placed rules only: the core rule says nothing
  about rows without placement.
- **`duplex_offsets(mdata, layer='templated_tails', pooled=False)`**: a table, not a composition. A row per sample, or
  per pool of samples whose counts are summed first (`pooled=True`: the project; a mapping `{sample: pool}`, e.g. a
  condition, named by text), and identifiable hairpin with one counted mature on each arm, each where the placement
  anchors it: offsets are relative to the mature's first copy in the hairpin, so a hairpin where `uns['mirna_loci']`
  annotates a mature on another copy has no row. Per arm: the mature, its count in the layer (`total`), its dominant
  joint product (`product`, `count`, `iso_5p`, `iso_3p`) and `tied` (several products within `TIE`, 1e-9 reads, of the
  largest count, a margin far below a read and far above the noise of summing shares: all named, no offsets, as no
  order can choose between them). Then `loop_offset` = `iso_3p` of the 5p
  product + `iso_5p` of the 3p product, and `base_offset` = `iso_5p` of the 5p product + `iso_3p` of the 3p product.

**Annotation-relative offsets, not overhangs.** An offset is 0 where the two products' ends keep the spacing of the
annotated pair, as when both cuts on that side move together by the same number of bases. Where the stem pairs base
for base within 3 nt of the annotated ends, it is the change in that side's 3' overhang against the annotated duplex.
No secondary structure is computed, so a bulge or mismatch there makes the offset differ from a structure-supported
overhang, and the annotated duplex's own overhang is not known here. Neither offset is a structure measurement.

**Levels.** A per-sample row is sample-level; a pooled row is project-level empirical evidence from the project's
reads. Neither is reference confidence: external annotation confidence (#694) is separate metadata, not combined with
these measurements.

## No evidence, no reads, low depth and observed zero

| State | How it appears |
| --- | --- |
| Impossible in the reference geometry | `possible` False: an offset the mature's hairpins cannot hold, a form the parent's kind cannot have, an arm without a counted mature. A hairpin that is not identifiable is no parent of `arm_usage` (listed in `uns['not_identifiable']`) and has no `duplex_offsets` row; a hairpin with one annotated arm, or with a mature annotated on another copy than the placement's, has no row either |
| Outside the universe | `in_universe` False: a component the layer's rule does not count, zero by definition. Under `canonical` every offset but 0; under `canonical` and `templated` every tail category but `none`. `canonical_usage`'s `non_canonical` under `canonical` is the same case (documented above, not annotated) |
| No reads | the parent's total is 0 in that sample: every component is 0 and the composition is undefined. In `duplex_offsets`: an arm `total` of 0, an empty `product`, NaN offsets |
| Low depth | the parent's total (and in `duplex_offsets` each arm's `total` and the product's `count`) stands beside every component; nothing is cut at a threshold |
| Observed zero | `possible` and `in_universe` True (where annotated), the parent's total above 0, the component 0 |

## Without the builders: filters and sums

Every count rule is a filter on `mod['isomir'].var`, and every composition is that filter plus a sum per group; the
reference geometry the builders use is in `mod['mirna'].var` (#704, [contract](anndata-contract.md)). So a
representation can be computed from the object in a few lines, in Python or R, without these modules. The builders
remain the tested implementation, with the checks above. The code below is tested against them:
`test_smallrna_representations.py` runs the Python, `test_smallrna_mudata_r.py` the R in the `r-analysis` image.

| Representation | Rows (the universe) | Summed per |
| --- | --- | --- |
| `isomir_usage` | the rule's | `mirna` and row |
| `canonical_usage` | the rule's | `mirna`, and whether `canonical` counts the row |
| `processing_5p`, `processing_3p` | the rule's | `mirna` and `iso_5p` (`iso_3p`) |
| `processing_joint` | the rule's | `mirna`, `iso_5p` and `iso_3p` |
| `tailing` | the rule's | `mirna` and the tail category of `iso_add3p_nt` (above) |
| `form_usage` | every row | `mirna` and form (above) |
| `arm_usage` | the matures' counts in `mod['mirna'].layers[<rule>]`, those with `identity` `identifiable` and `counted_in` `all` | `hairpins` and `arm` |

The parents' totals are `mod['mirna'].layers[<rule>]`. A sum per group gives the groups observed; the fixed categories
with their zeros, `possible` and `in_universe` come from the definitions above. The window is the object's
`uns['placement_window']['max_offset']`, at the file's root.

In Python with `mudata`, `path` the object:

```python
import h5py
import mudata
import numpy as np
import pandas as pd
import scipy.sparse as sp

isomir = mudata.read_h5ad(path, 'isomir')  # samples by isomiR rows; var: each row's miRNA and variant fields
mirna = mudata.read_h5ad(path, 'mirna')    # samples by miRNA features; layers: their counts under each rule
v = isomir.var
placed = v['placement'] == 'placed'
rules = {'canonical': placed & (v['iso_5p'] == 0) & (v['iso_3p'] == 0) & (v['iso_add3p'] == 0) & (v['iso_snv'] == 0),
         'templated': placed & (v['iso_add3p'] == 0) & (v['iso_snv'] == 0),
         'templated_tails': placed & (v['iso_snv'] == 0),
         'all_forms': pd.Series(True, index=v.index)}


def group_sum(rule, *keys):
    """The counts of the rule's rows summed per group of `keys` (columns of isomir.var): samples by groups."""
    rows = rules[rule].to_numpy()
    codes, groups = pd.MultiIndex.from_frame(v.loc[rows, list(keys)].astype(str)).factorize()
    member = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(groups)))
    return pd.DataFrame((sp.csr_matrix(isomir.X)[:, rows] @ member).toarray(), index=isomir.obs_names, columns=groups)


by_5p = group_sum('templated_tails', 'mirna', 'iso_5p')  # processing_5p: the 5' offsets observed, per miRNA
totals = pd.DataFrame(mirna.layers['templated_tails'], index=mirna.obs_names, columns=mirna.var_names)  # the parents

# possible: on one hairpin of the mature, iso_5p >= -offset and iso_3p <= after, both within the recorded window, for
# a read with templated bases; an end not given can be any
window = int(h5py.File(path, 'r')['uns/placement_window/max_offset'][()])
matures = mirna.var[mirna.var['kind'] == 'mature'].astype(str)
lengths = matures['sequence'].str.len()
anchors = {name: [(int(a), int(b)) for a, b in zip(offsets.split(','), after.split(','))]
           for name, offsets, after in zip(matures.index, matures['hairpin_offsets'], matures['hairpin_after'])}


def possible(name, iso_5p=None, iso_3p=None):
    offsets = range(-window, window + 1)
    return any(lengths[name] + e - s > 0 and s >= -a and e <= b for a, b in anchors[name]
               for s in (offsets if iso_5p is None else [iso_5p] if abs(iso_5p) <= window else [])
               for e in (offsets if iso_3p is None else [iso_3p] if abs(iso_3p) <= window else []))


# arm_usage: the counted matures of identifiable hairpins (each on that hairpin only), summed by hairpin and arm; the
# identity needs the genome loci, which an object from MirGeneDB does not have
if (matures['identity'] == '').all():
    raise ValueError("arm_usage needs the genome loci (mod['mirna'].uns['mirna_loci']), which this object does not have")
counted = matures[(matures['identity'] == 'identifiable') & (matures['counted_in'] == 'all')]
arms = totals[counted.index].T.groupby([counted['hairpins'], counted['arm']]).sum().T
```

In R with `read_h5mu_modality()` of [`common/scripts/read_h5mu.R`](../../common/scripts/read_h5mu.R) sourced, `path`
the object:

```r
isomir <- read_h5mu_modality(path, 'isomir')  # samples by isomiR rows; var: each row's miRNA and variant fields
mirna <- read_h5mu_modality(path, 'mirna')    # samples by miRNA features; layers: their counts under each rule
v <- isomir$var
placed <- v$placement == 'placed'
rules <- list(canonical = placed & v$iso_5p %in% 0 & v$iso_3p %in% 0 & v$iso_add3p %in% 0 & v$iso_snv %in% 0,
              templated = placed & v$iso_add3p %in% 0 & v$iso_snv %in% 0,
              templated_tails = placed & v$iso_snv %in% 0,
              all_forms = rep(TRUE, nrow(v)))

# the counts of the rule's rows summed per group of the columns `...` of isomir$var: samples by groups
group_sum <- function(rule, ...) {
  rows <- which(rules[[rule]])
  group <- interaction(v[rows, c(...), drop = FALSE], sep = '|', drop = TRUE, lex.order = TRUE)
  as.matrix(isomir$X[, rows, drop = FALSE] %*% Matrix::t(Matrix::fac2sparse(group)))
}

by_5p <- group_sum('templated_tails', 'mirna', 'iso_5p')  # processing_5p: the 5' offsets observed, per miRNA
totals <- mirna$layers[['templated_tails']]  # the parents
dimnames(totals) <- list(mirna$obs_names, mirna$var_names)

# possible: on one hairpin of the mature, iso_5p >= -offset and iso_3p <= after, both within the recorded window, for
# a read with templated bases; an end not given can be any
window <- as.integer(rhdf5::h5read(path, '/uns/placement_window/max_offset'))
mature <- mirna$var$kind == 'mature'
matures <- mirna$var[mature, ]
as_lists <- function(x) setNames(lapply(strsplit(as.character(x), ','), as.integer), mirna$var_names[mature])
offsets <- as_lists(matures$hairpin_offsets)
after <- as_lists(matures$hairpin_after)
lengths <- setNames(nchar(as.character(matures$sequence)), mirna$var_names[mature])
possible <- function(name, iso_5p = NULL, iso_3p = NULL) {
  ends <- function(x) if (is.null(x)) -window:window else x[abs(x) <= window]
  pairs <- expand.grid(s = ends(iso_5p), e = ends(iso_3p))
  pairs <- pairs[lengths[[name]] + pairs$e - pairs$s > 0, ]
  any(outer(pairs$s, -offsets[[name]], '>=') & outer(pairs$e, after[[name]], '<='))
}

# arm_usage: the counted matures of identifiable hairpins (each on that hairpin only), summed by hairpin and arm; the
# identity needs the genome loci, which an object from MirGeneDB does not have
if (all(matures$identity == '')) stop("arm_usage needs the genome loci (mod['mirna'].uns['mirna_loci']), which this object does not have")
counted <- matures$identity == 'identifiable' & matures$counted_in == 'all'
arms <- t(rowsum(t(totals[, mirna$var_names[mature][counted], drop = FALSE]), paste(matures$hairpins, matures$arm, sep = '|')[counted]))
```

## The result

A `mudata.MuData` over the object's samples:

| Part | Content |
| --- | --- |
| `obs` (shared, and in both modalities) | a copy of the object's shared `obs`: the sample sheet's columns as text, their names as the object stores them (a `/` written as `%2F`) |
| `mod['components']` | `X`: samples by components, sparse (CSR) float64; `var`: `parent`, `component` and the representation's annotations |
| `mod['parents']` | `X`: samples by parents, dense float64, the parents' counts in the layer; `var`: the parents' rows of `mod['mirna'].var` |
| `uns` | `representation` (its name), `version` (`1`), `universe` (`layer`: the rule's name, `rule`: its text in `mirgff3.LAYER_RULES`); copied from the object: `contract`, `route`, `reference`, and `obs_column_names` when the object has it |

`arm_usage` has the same parts, with the hairpins as parents (`var`: `mirbase_hairpins`, `hairpin_accessions`,
`chromosome`, `start`, `end`, `strand`) and `uns['not_identifiable']` (the other hairpins: `hairpin`, `loci`, `matures`,
`shares_with`, `reason`). `duplex_offsets` returns a table (above).

Nothing else is stored: no provenance block (as for the object), and no fractions. When the format was chosen, a
representation written with mudata 0.4.1 was read in R with `read_h5mu_modality(path, 'components')` and
`read_h5mu_modality(path, 'parents')` of [`common/scripts/read_h5mu.R`](../../common/scripts/read_h5mu.R), and its
`uns` with `rhdf5::h5read(path, '/uns')`. The tests here write it and read it back in Python; the DE engine reads
representations in this format in R (`de_object.R`, tested in `smallrna/analysis/.tests/test_de_usage.py`).

## Limits

- **Read-weighted and depth-dependent.** Counts are reads; a few abundant miRNAs dominate any sum across miRNAs, and a
  miRNA with few reads has a noisy composition. A parent total of zero leaves its composition undefined; the
  representation keeps the zeros and divides nothing.
- **The placement window bounds the placed rules.** A placed row lies within 3 nt of the mature's ends, has at most 3
  non-templated 3' bases and at most 1 substitution (`uns['placement_window']`); a read beyond it is in `all_forms`
  only. So the absence of longer tails or larger offsets among the components is the window's doing, not a measurement.
- **A mismatch at a read's 3' end** can place as a shorter templated end plus a tail, as the placement prefers fewer
  substitutions; such reads are `non_canonical` components of the default universe.
- **Structural zeros are marked** where they arise: `possible` False for an offset a mature's hairpins cannot hold
  (a mature within 3 nt of its hairpin's end), a form its kind cannot have, an arm without a counted mature. Zeros by
  the universe's definition are marked apart (`in_universe` False).
  `canonical_usage`'s two categories can always occur. A tail category is not marked: an added base that matches the
  hairpin is templated, so which tails a mature can show depends on the base after each end; tails are observed
  sequence features, not evidence of an enzyme.
- **Ambiguous precursors are left out**, not divided: a hairpin whose reads the object cannot tie to one locus has no
  arm or duplex measurement. Its matures' endpoint, tail and form usage stay, as mature-level measurements.
- **Observed components differ between projects**: `isomir_usage`'s features are the rows of the project, and a read
  shared by several miRNAs is a component of each, with its share.
- **What the route does not count** is in no representation ([UNITAS counting limitations](../README.md#unitas-counting-limitations), #561).

## Planned

The rest of #578's catalogue, each built on the same universe, parents and sum check:

- `seed_abundance` and `sequence_abundance` (abundances without a parent);
- `parent_metrics`: per sample and miRNA, the parent total, canonical fraction, dominant-isomiR fraction, Shannon
  entropy and effective number of isomiRs, computed from `isomir_usage` and `canonical_usage`; dominant and reference
  fractions of the endpoint compositions belong there too;
- a CLI and a rule that write a representation on request, and the Level 2 report section. MultiQC summaries of the
  processing measurements wait until the measurements and their biological reading have been reviewed (#695).

Definitions, open decisions and later representations are in #578 and #695.
