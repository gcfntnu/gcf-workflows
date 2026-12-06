# Analytical representations of the small-RNA object

## Scope

A route's MuData object ([MuData contract](anndata-contract.md)) is the one primary dataset of a small-RNA project. An
analytical representation is a count matrix derived from it for one kind of question: how a miRNA's reads divide over
its forms, rather than how many reads it has. This document defines the representations, their universe, parents,
components and denominators, the invariants the code checks, and their limits (#578). Using a representation as model
input is #566; which rule the usage tests use is #565's decision.

| Part | Code | Tests |
|---|---|---|
| The universe, the builder with its sum check, `isomir_usage`, `canonical_usage` | [`smallrna_representations.py`](../rules/quant/scripts/smallrna_representations.py) | `smallrna/.tests/test_smallrna_representations.py` |
| The DE analysis's step: `isomir_usage` or `canonical_usage` of the object's default layer written to a file, with the object's MD5 and the layer in `uns['source']` (#566, [differential expression](differential-expression.md#isomir-and-usage-models)) | [`analysis/scripts/representation.py`](../analysis/scripts/representation.py) (rule `smallrna_representation`) | `smallrna/analysis/.tests/test_representation.py` |

The module imports the object's validator (`smallrna_mudata.py`) and the layer rules (`mirgff3.py`), so a representation
cannot count other rows than the object's layers do. It builds a representation in memory from a valid object; writing
one to a file on request comes with its CLI and rule (#578). The DE analysis's step (above) writes the two it reads.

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
the first three. Eligibility is decided on `placement` first, so a row without placement, whose variant fields are
missing, is never taken for the mature sequence.

## Parents

A composition's parents are the miRNA features of `mod['mirna']` that can have counts under the rule, by `counted_in`:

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
already checks against the isomiR rows. The representation carries these totals in its `parents` modality, copied, so a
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

## The result

A `mudata.MuData` over the object's samples:

| Part | Content |
| --- | --- |
| `obs` (shared, and in both modalities) | a copy of the object's shared `obs`: the sample sheet's columns as text, their names as the object stores them (a `/` written as `%2F`) |
| `mod['components']` | `X`: samples by components, sparse (CSR) float64; `var`: `parent`, `component` and the representation's annotations |
| `mod['parents']` | `X`: samples by parents, dense float64, the parents' counts in the layer; `var`: the parents' rows of `mod['mirna'].var` |
| `uns` | `representation` (its name), `version` (`1`), `universe` (`layer`: the rule's name, `rule`: its text in `mirgff3.LAYER_RULES`); copied from the object: `contract`, `route`, `reference`, and `obs_column_names` when the object has it |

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
- **Structural zeros are not marked.** Where a mature lies within 3 nt of its hairpin's end, some offsets cannot occur;
  a fixed-category composition by offset would have a zero there that is not a measurement. The object now holds the
  hairpins' sequences (`mod['mirna'].uns['hairpins']`, #556), so such categories can be marked when offset compositions
  are built; `canonical_usage`'s two categories can always occur.
- **Observed components differ between projects**: `isomir_usage`'s features are the rows of the project, and a read
  shared by several miRNAs is a component of each, with its share.
- **What the route does not count** is in no representation ([UNITAS counting limitations](../README.md#unitas-counting-limitations), #561).

## Planned

The rest of #578's catalogue, each built on the same universe, parents and sum check:

- `processing_5p` and `processing_3p` (compositions by 5' and 3' offset, −3 to +3, the seed of each 5' component as its
  annotation), `tailing` (tail categories), `seed_abundance` and `sequence_abundance` (abundances without a parent);
- `parent_metrics`: per sample and miRNA, the parent total, canonical fraction, dominant-isomiR fraction, Shannon
  entropy and effective number of isomiRs, computed from `isomir_usage` and `canonical_usage`;
- a CLI and a rule that write a representation on request, and the Level 2 report section.

Definitions, open decisions and later representations are in #578.
