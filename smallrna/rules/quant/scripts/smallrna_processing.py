#!/usr/bin/env python
"""Processing representations of a route's MuData object (#695, #578 task 2 in part; smallrna/docs/analytical-representations.md):
how a miRNA's reads divide over 5' ends, templated 3' ends, joint products, non-templated additions and forms, and, per
precursor, over its arms, with the two arms' products against the annotated duplex.

The mature-level ones are compositions of smallrna_representations.compose(), with its universe, parents and sum check.
The precursor-level ones are built from the layers and from processing_joint(), on the hairpins whose reads the object
ties to one locus (hairpin_identity()). They are measurements: counts with their denominators, and no fractions,
scores, thresholds or tests. Kept apart from smallrna_representations.py, whose bytes are in the DE step's code digest
(smallrna/analysis/de.smk), so that adding them reruns nothing. Needs anndata, mudata, numpy, pandas and scipy (the
`scanpy` image).
"""
import copy

import anndata as ad
import mudata
import numpy as np
import pandas as pd
import scipy.sparse as sp

import mirgff3
import smallrna_mudata
import smallrna_representations as rep
from smallrna_mudata import _dense

TAILS = ('none', 'A', 'U', 'other', 'mixed', 'ambiguous')
FORMS = ('templated', 'tailed', 'substituted', 'beyond_limits', 'no_mature')
MATURE_FORMS = FORMS[:4]  # an arm feature's rows are no_mature, a mature's never
ARMS = ('5p', '3p')
LOCUS = ['chromosome', 'hairpin_start', 'hairpin_end', 'strand']
REASONS = ('no locus', 'several loci', 'shares a mature core')


def placed_only(name, layer):
    if layer not in rep.PLACED_RULES:
        raise rep.RepresentationError('{} needs placed rows: the layer must be {}, not {!r}'.format(name, ', '.join(rep.PLACED_RULES), layer))


def window(mdata):
    """The placement window's largest offset of a read's ends (uns['placement_window'], mirgff3.MAX_OFFSET)."""
    return int(mdata.uns['placement_window']['max_offset'])


def label(offset):
    """An offset as a component: '-1', '0', '+1'."""
    return '{:+d}'.format(int(offset)) if offset else '0'


def placements(mature, sequences, max_offset):
    """{(iso_5p, iso_3p): [seed on each hairpin]}: the reference geometry of `mature` on the hairpins `sequences`, as
    mirgff3.place() anchors it (on each that holds the mature, at its first occurrence): the offset pairs whose read lies
    inside the hairpin, its start within `max_offset` of the mature's start and its templated part's end within it of
    the mature's end. A pair it leaves out no placed read can have. A pair it lists fits the hairpin; in a repetitive
    sequence place() can still rank smaller offsets first for that read, so a listed pair is allowed by the geometry,
    not shown reachable. The seed is read positions 2-8, from the hairpin (empty for a templated part shorter than 8)."""
    out = {}
    for hairpin in sequences:
        at = hairpin.find(mature)
        if at < 0:
            continue
        for start in range(-max_offset, max_offset + 1):
            for end in range(-max_offset, max_offset + 1):
                begin, length = at + start, len(mature) + end - start
                if begin >= 0 and length > 0 and begin + length <= len(hairpin):
                    out.setdefault((start, end), []).append(hairpin[begin + 1:begin + 8] if length >= 8 else '')
    return out


def mature_placements(mdata):
    """{mature feature: placements()} on the hairpins each feature names (mod['mirna'].var['hairpins'], those the
    writers place its reads on), with the sequences of mod['mirna'].uns['hairpins']."""
    mirna = mdata.mod['mirna']
    sequence = dict(zip(mirna.uns['hairpins']['hairpin'].astype(str), mirna.uns['hairpins']['sequence'].astype(str)))
    var = mirna.var[['kind', 'sequence', 'hairpins']].astype(str)
    return {name: placements(row.sequence, [sequence[h] for h in row.hairpins.split(',') if h], window(mdata))
            for name, row in zip(var.index, var.itertuples(index=False)) if row.kind == 'mature'}


def annotate(out, columns):
    """`out` with `columns` ({name: values in the components' order}) added to its components' table."""
    var = out.mod['components'].var.copy()
    for name, values in columns.items():
        var[name] = values
    out.mod['components'].var = var
    out.update()
    return out


def in_universe(layer, iso_5p=0, iso_3p=0, added=0):
    """Whether the layer's rule (mirgff3.in_layer) counts a placed read without substitutions that has these offsets
    and this many added bases: a component it does not count is outside the universe, zero by definition."""
    return mirgff3.in_layer(layer, {'placement': mirgff3.PLACED, 'iso_5p': iso_5p, 'iso_3p': iso_3p, 'iso_add3p': added, 'iso_snv': 0})


def offset_usage(mdata, layer, name, field):
    placed_only(name, layer)
    limit = window(mdata)
    result = rep.compose(mdata, layer, name, lambda rows: rows[field].astype(int).map(label),
                         categories=[label(k) for k in range(-limit, limit + 1)])
    var = result.mod['components'].var
    offsets = [int(c) for c in var['component'].astype(str)]
    side = 0 if field == 'iso_5p' else 1
    lookup = mature_placements(mdata)
    found = [{key: seeds for key, seeds in lookup[parent].items() if key[side] == offset}
             for parent, offset in zip(var['parent'].astype(str), offsets)]
    columns = {'offset': np.array(offsets, dtype='int64'), 'possible': np.array([bool(f) for f in found]),
               'in_universe': np.array([in_universe(layer, **{field: offset}) for offset in offsets])}
    if field == 'iso_5p':
        columns['seed'] = [','.join(sorted({s for seeds in f.values() for s in seeds if s})) for f in found]
    return annotate(result, columns)


def processing_5p(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Each parent's rows by 5' offset (`iso_5p`, the read's start against the mature's): every offset of the window
    (−3 to +3) for every parent, zeros kept, `<parent>|-1`. Annotations: `offset`; `possible`, whether a placed read
    can have it on one of the mature's hairpins (False: impossible in the reference geometry, a structural zero);
    `in_universe`, whether the layer's rule counts such a read at all (False under `canonical` for every offset but 0:
    zero by definition); `seed`, read positions 2-8 at that start, from the hairpins (several, comma-separated, where
    they differ upstream of the mature; empty where not possible). Neither False is a measured zero. The placed rules
    only."""
    return offset_usage(mdata, layer, 'processing_5p', 'iso_5p')


def processing_3p(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Each parent's rows by templated 3' offset (`iso_3p`, the end of the read's templated part against the
    mature's; non-templated bases are not counted in it): every offset of the window for every parent, zeros kept.
    Annotations: `offset`, `possible`, `in_universe` (as processing_5p). The placed rules only."""
    return offset_usage(mdata, layer, 'processing_3p', 'iso_3p')


def processing_joint(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Each parent's rows by joint product (`iso_5p`, `iso_3p`), as observed in the project, `<parent>|0:+1`, with
    `iso_5p` and `iso_3p` as annotations. A product without rows has no component: its count is zero in every sample.
    Whether it is possible needs both ends on one hairpin: placements() lists such pairs. It does not follow from the
    two offsets' `possible` in processing_5p and processing_3p where a mature lies on several hairpins (one can allow
    the 5' offset and another the 3' offset). The placed rules only."""
    placed_only('processing_joint', layer)

    def product(rows):
        start, end = rows['iso_5p'].astype(int), rows['iso_3p'].astype(int)
        return pd.DataFrame({'component': ['{}:{}'.format(label(s), label(e)) for s, e in zip(start, end)],
                             'iso_5p': start.astype('int64'), 'iso_3p': end.astype('int64')}, index=rows.index)

    return rep.compose(mdata, layer, 'processing_joint', product)


def tail_category(tail):
    """`none` (no added base), `A` or `U` (that base only; U is T in the object's DNA), `other` (C or G only), `mixed`
    (more than one of A, C, G, T) or `ambiguous` (a base other than those)."""
    bases = set(tail)
    if not bases:
        return 'none'
    if not bases <= set('ACGT'):
        return 'ambiguous'
    if len(bases) > 1:
        return 'mixed'
    return {'A': 'A', 'T': 'U'}.get(tail[0], 'other')


def tailing(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Each parent's rows by their non-templated 3' bases (`iso_add3p_nt`, tail_category()): TAILS for every parent,
    zeros kept, `<parent>|A`. The placed rules leave out rows with a substitution in the templated part, but
    mirgff3.place() reads a mismatch in a read's last 3 bases as a shorter templated end plus a tail, so such a read is
    a tail here (and a negative offset in processing_3p): a tail is an observed sequence feature, not necessarily a
    non-templated addition. Annotation: `in_universe`, whether the layer's rule counts the category at all (under
    `canonical` and `templated` only `none`). The placed rules only."""
    placed_only('tailing', layer)
    result = rep.compose(mdata, layer, 'tailing', lambda rows: rows['iso_add3p_nt'].astype(object).fillna('').astype(str).map(tail_category),
                         categories=TAILS)
    added = [0 if c == 'none' else 1 for c in result.mod['components'].var['component'].astype(str)]
    return annotate(result, {'in_universe': np.array([in_universe(layer, added=n) for n in added])})


def form(rows):
    """FORMS of isomiR rows: `beyond_limits` and `no_mature` by placement; a placed row is `substituted` with a
    substitution in its templated part (with or without a tail), else `tailed` with non-templated 3' bases (a mismatch
    in the last 3 bases included, as mirgff3.place() reads it), else `templated`."""
    placement = rows['placement'].astype(str).to_numpy()
    snv = rows['iso_snv'].astype('Float64').fillna(0).to_numpy(dtype=float) > 0
    added = rows['iso_add3p'].astype('Float64').fillna(0).to_numpy(dtype=float) > 0
    placed = placement == mirgff3.PLACED
    labels = np.select([placement == mirgff3.BEYOND, placement == mirgff3.NO_MATURE, placed & snv, placed & added, placed],
                       ['beyond_limits', 'no_mature', 'substituted', 'tailed', 'templated'], '')
    return pd.Series(labels, index=rows.index, dtype=object).replace('', None)


def form_usage(mdata, layer='all_forms'):
    """Each parent's rows of `all_forms` by form (FORMS), every form for every parent, zeros kept, `<parent>|tailed`:
    a mature's `templated` is its count in layers['templated'], and `templated` and `tailed` add up to its count in
    layers['templated_tails']; `substituted` and `beyond_limits` are the reads the placed rules leave out; an arm
    feature's reads are `no_mature`. Annotation: `possible`, whether the parent's kind can have the form; a row whose
    placement its feature's kind cannot have stops the build. `all_forms` only: the other rules leave out what it
    divides."""
    if layer != 'all_forms':
        raise rep.RepresentationError("form_usage divides every row: the layer must be all_forms, not {!r}".format(layer))
    kind = mdata.mod['mirna'].var['kind'].astype(str)
    allowed = lambda parent, label: label in (MATURE_FORMS if kind[parent] == 'mature' else ('no_mature',))  # noqa: E731

    def checked(rows):
        labels = form(rows)
        wrong = [r for r, m, f in zip(rows.index, rows['mirna'].astype(str), labels) if f is not None and not allowed(m, f)]
        if wrong:  # the validator does not compare placement with the feature's kind
            raise rep.RepresentationError("form_usage: rows whose placement their feature's kind cannot have (a mature is never "
                                          'no_mature, an arm feature only no_mature): {}'.format(wrong[:5]))
        return labels

    result = rep.compose(mdata, layer, 'form_usage', checked, categories=FORMS)
    var = result.mod['components'].var
    return annotate(result, {'possible': np.array([allowed(p, c) for p, c in zip(var['parent'].astype(str), var['component'].astype(str))])})


def hairpin_identity(var, hairpins, loci, max_offset):
    """Whether the object ties each hairpin's reads to one locus: a row per hairpin of `hairpins` (uns['hairpins']), in
    its order, with `loci` (the genome loci `loci`, uns['mirna_loci'], gives it), `matures` (the mature features `var`
    lists on it), `shares_with` (the other hairpins that hold the core of a mature whose core it holds, or on which a
    mature of it is listed), `identifiable`, and `reason` (REASONS, comma-separated; empty when identifiable).

    A mature's core is its sequence without the first and last `max_offset` bases: every placed templated read of the
    mature holds it. So a hairpin that holds a core another hairpin holds too can give that mature's reads, whichever
    hairpin the route names; this includes a hairpin that holds a core but not the whole mature (a paralog whose copy
    differs at an end, #701).

    Identifiable is relative to the reference the object represents: its hairpins (`hairpins`) and their annotated loci
    (`loci`). It does not establish a unique genomic or molecular origin: identical or similar sequence elsewhere in the
    genome (#693), unannotated loci and reads of other origin that the route counts as the mature are not seen here."""
    names = hairpins['hairpin'].astype(str).tolist()
    sequences = hairpins['sequence'].astype(str).tolist()
    matures = var.loc[var['kind'].astype(str) == 'mature', ['sequence', 'hairpins']].astype(str)
    listed = {}
    for name, sequence, on in zip(matures.index, matures['sequence'], matures['hairpins']):
        listed.setdefault(sequence, set()).update(h for h in on.split(',') if h)
    shares = {h: set() for h in names}
    for sequence, on in listed.items():
        core = sequence[max_offset:len(sequence) - max_offset] if len(sequence) > 2 * max_offset else sequence
        holding = on | {h for h, s in zip(names, sequences) if core in s}
        for h in holding & set(names):
            shares[h] |= holding - {h}
    count = loci[['hairpin'] + LOCUS].astype(str).drop_duplicates().groupby('hairpin').size()
    on_hairpin = {h: [] for h in names}
    for name, on in zip(matures.index, matures['hairpins']):
        for h in on.split(','):
            if h in on_hairpin:
                on_hairpin[h].append(str(name))
    rows = []
    for h in names:
        n = int(count.get(h, 0))
        reasons = [r for r, broken in zip(REASONS, (n == 0, n > 1, bool(shares[h]))) if broken]
        rows.append((h, n, ','.join(sorted(on_hairpin[h])), ','.join(sorted(shares[h])), not reasons, ', '.join(reasons)))
    table = pd.DataFrame(rows, columns=['hairpin', 'loci', 'matures', 'shares_with', 'identifiable', 'reason'])
    return table.astype({'loci': 'int64', 'identifiable': bool})


def precursors(mdata, name):
    """(identity, matures) of a valid object from miRBase: its hairpin_identity() table, and the counted mature features
    (counted_in all) on identifiable hairpins, with their `hairpin` and `arm`."""
    smallrna_mudata.validate(mdata)
    mirna = mdata.mod['mirna']
    if 'mirna_loci' not in mirna.uns:
        raise rep.RepresentationError("{} needs mod['mirna'].uns['mirna_loci'] (an object from miRBase): without it the hairpins' "
                                      "loci are not known".format(name))
    identity = hairpin_identity(mirna.var, mirna.uns['hairpins'], mirna.uns['mirna_loci'], window(mdata))
    kept = set(identity.loc[identity['identifiable'], 'hairpin'])
    var = mirna.var[['kind', 'counted_in', 'hairpins', 'arm']].astype(str)
    matures = var[(var['kind'] == 'mature') & (var['counted_in'] == 'all') & var['hairpins'].isin(kept)]
    matures = matures.rename(columns={'hairpins': 'hairpin'})[['hairpin', 'arm']]
    if not matures['arm'].isin(ARMS).all():
        odd = list(matures.index[~matures['arm'].isin(ARMS)][:5])
        raise rep.RepresentationError('{}: matures on an identifiable hairpin without one arm: {}'.format(name, odd))
    return identity, matures


def result(mdata, layer, name, X, features, totals, parents, **extra):
    """A representation's MuData as compose() makes it (`components`, `parents`, the universe and the object's contract,
    route and reference in `uns`), for parents that are not features of mod['mirna']; `extra` goes to `uns`."""
    obs = mdata.obs.copy()
    out = mudata.MuData({'components': ad.AnnData(X=X, obs=obs.copy(), var=features),
                         'parents': ad.AnnData(X=totals, obs=obs.copy(), var=parents)})
    out.obs = obs
    out.uns.update({'representation': name, 'version': rep.VERSION, 'universe': {'layer': layer, 'rule': mirgff3.LAYER_RULES[layer]}})
    out.uns.update({k: copy.deepcopy(mdata.uns[k]) for k in ('contract', 'route', 'reference', 'obs_column_names') if k in mdata.uns})
    out.uns.update(extra)
    return out


def arm_usage(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Each identifiable hairpin's count in the layer by arm (hairpin_identity(): identifiable among the object's
    reference hairpins, not of proven unique origin): both arms for every such hairpin, zeros kept, `<hairpin>|5p`,
    summed from its mature features' counts (they are on that hairpin only). Annotations: `matures` on the arm, and
    `possible`, whether the arm has a mature the layer counts (False: an arm without an annotated mature, not measured,
    never an observed zero). The parents are the hairpins, with their miRBase names and genome locus; the other
    hairpins are not parents, and are listed in uns['not_identifiable'] with their reason. The placed rules only:
    a row without placement is not covered by the core rule of hairpin_identity()."""
    placed_only('arm_usage', layer)
    identity, matures = precursors(mdata, 'arm_usage')
    mirna = mdata.mod['mirna']
    parents = sorted(identity.loc[identity['identifiable'], 'hairpin'])
    keys = [(h, arm) for h in parents for arm in ARMS]
    codes = pd.Series(range(len(keys)), index=pd.MultiIndex.from_tuples(keys) if keys else pd.MultiIndex.from_arrays([[], []]))
    code = [codes[(h, arm)] for h, arm in zip(matures['hairpin'], matures['arm'])]
    counts = _dense(mirna.layers[layer])[:, mirna.var_names.get_indexer(matures.index)]
    X = counts @ rep.grouping(code, len(keys))
    on = matures.groupby(['hairpin', 'arm']).groups
    features = pd.DataFrame({'parent': [h for h, _ in keys], 'component': [a for _, a in keys],
                             'matures': [','.join(sorted(map(str, on.get((h, a), [])))) for h, a in keys]},
                            index=pd.Index(['{}|{}'.format(h, a) for h, a in keys]))
    features['possible'] = features['matures'] != ''
    totals = np.asarray(X @ rep.grouping(np.repeat(np.arange(len(parents)), len(ARMS)), len(parents)))
    if not np.allclose(totals.sum(axis=1), counts.sum(axis=1), rtol=1e-9, atol=1e-6):
        raise rep.RepresentationError('arm_usage: the arms do not add up to their matures')
    hairpins = mirna.uns['hairpins'].astype(str).set_index('hairpin')
    loci = mirna.uns['mirna_loci'].drop_duplicates(['hairpin'] + LOCUS).set_index('hairpin')
    table = pd.DataFrame({'mirbase_hairpins': hairpins.loc[parents, 'mirbase_hairpins'].to_numpy(),
                          'hairpin_accessions': hairpins.loc[parents, 'hairpin_accessions'].to_numpy(),
                          'chromosome': loci.loc[parents, 'chromosome'].astype(str).to_numpy(),
                          'start': loci.loc[parents, 'hairpin_start'].to_numpy(dtype='int64'),
                          'end': loci.loc[parents, 'hairpin_end'].to_numpy(dtype='int64'),
                          'strand': loci.loc[parents, 'strand'].astype(str).to_numpy()}, index=pd.Index(parents))
    left_out = identity.loc[~identity['identifiable'], ['hairpin', 'loci', 'matures', 'shares_with', 'reason']].reset_index(drop=True)
    return result(mdata, layer, 'arm_usage', sp.csr_matrix(X), features, totals, table, not_identifiable=left_out)


TIE = 1e-9  # reads: counts closer than this are tied (fractional shares summed in another order differ by far less)


def dominant(values, names):
    """(product, count, tied) of one arm's products in one sample: the largest count's product, or the products within
    TIE reads of it, comma-separated, with tied True; ('', 0, False) without reads."""
    top = values.max() if len(values) else 0.0
    if top <= 0:
        return '', 0.0, False
    at = np.flatnonzero(top - values < TIE)
    return ','.join(names[i] for i in at), float(top), len(at) > 1


def annotated_at(start, end, hairpin_start, hairpin_end, strand):
    """The 0-based offset of a mature's span from its hairpin's start, strand-relative (a row of uns['mirna_loci'])."""
    return int(start) - int(hairpin_start) if strand == '+' else int(hairpin_end) - int(end)


def pools(mdata, pooled):
    """(names, samples by pools indicator) of duplex_offsets()'s `pooled`: False, a pool per sample; True, one pool of
    all samples (`all`); a mapping {sample: pool} with a pool for every sample of the object, pools in sorted order."""
    samples = list(map(str, mdata.obs_names))
    if pooled is False:
        return samples, np.eye(len(samples))
    given = {s: 'all' for s in samples} if pooled is True else dict(pooled)
    if not all(isinstance(v, str) for v in given.values()):
        raise rep.RepresentationError('duplex_offsets: pool names must be text, so that 1 and "1" are not one pool')
    given = {str(k): v for k, v in given.items()}
    missing = [s for s in samples if s not in given]
    if missing or set(given) - set(samples):
        raise rep.RepresentationError('duplex_offsets: pooled must give a pool for each sample of the object and no other: '
                                      'missing {}, unknown {}'.format(missing[:5], sorted(set(given) - set(samples))[:5]))
    names = sorted(set(given.values()))
    return names, np.array([[given[s] == n for n in names] for s in samples], dtype=float)


def duplex_offsets(mdata, layer=mirgff3.DEFAULT_LAYER, pooled=False):
    """A table per sample (`sample`) or, `pooled` (pools()), per pool of samples whose counts are summed first (`pool`
    and its number of `samples`; True: the project), and identifiable hairpin with one counted mature on each arm, at
    its annotated span (offsets are relative to the mature's first copy in the hairpin, as mirgff3.place() anchors it;
    a hairpin where that is not the annotated span has no row): per arm (`arm5p_`, `arm3p_`), the mature, its count in
    the layer (`total`), its dominant joint product of processing_joint() (`product`, `count`, `iso_5p`, `iso_3p`) and
    `tied` (products within TIE reads of the largest count: all named, no offsets); then the annotation-relative
    offsets of the two dominant products: `loop_offset` = iso_3p of the 5p product + iso_5p of the 3p product,
    `base_offset` = iso_5p of the 5p product + iso_3p of the 3p product. An offset is 0 where the two ends keep the
    annotated pair's spacing, as when both cuts move together; it is the change in the duplex's 3' overhang only where
    the stem pairs base for base there. It is computed from no structure, and NaN without reads on an arm or with a
    tie. The placed rules only."""
    placed_only('duplex_offsets', layer)
    _, matures = precursors(mdata, 'duplex_offsets')
    names, into = pools(mdata, pooled)
    per_arm = matures.groupby(['hairpin', 'arm']).size().unstack(fill_value=0).reindex(columns=list(ARMS), fill_value=0)
    pairs = sorted(per_arm.index[(per_arm['5p'] == 1) & (per_arm['3p'] == 1)])
    # the offsets are relative to place()'s anchor, the mature's first copy in the hairpin: keep a pair only where that
    # is the annotated span of both matures (a mature twice in its hairpin can be annotated on its second copy)
    mirna = mdata.mod['mirna']
    sequence = dict(zip(mirna.uns['hairpins']['hairpin'].astype(str), mirna.uns['hairpins']['sequence'].astype(str)))
    loci = mirna.uns['mirna_loci']
    annotated = {(str(m), str(h)): annotated_at(*span) for m, h, *span in
                 zip(loci['mirna'], loci['hairpin'], loci['start'], loci['end'], loci['hairpin_start'], loci['hairpin_end'], loci['strand'].astype(str))}
    mature = mirna.var['sequence'].astype(str)
    on = matures.groupby('hairpin').groups
    pairs = [h for h in pairs if all(sequence[h].find(mature[m]) == annotated[(m, h)] for m in on[h])]
    joint = processing_joint(mdata, layer).mod['components']
    X = into.T @ _dense(joint.X)
    parent = joint.var['parent'].astype(str).to_numpy()
    product, start, end = joint.var['component'].astype(str).to_numpy(), joint.var['iso_5p'].to_numpy(), joint.var['iso_3p'].to_numpy()
    by_arm = {(h, a): m for m, h, a in zip(matures.index, matures['hairpin'], matures['arm'])}
    totals = into.T @ _dense(mirna.layers[layer])[:, mirna.var_names.get_indexer([by_arm[(h, a)] for h in pairs for a in ARMS])]
    rows = []
    for i, h in enumerate(pairs):
        for j, name in enumerate(names):
            row = {'sample': name} if pooled is False else {'pool': name, 'samples': int(into[:, j].sum())}
            row['hairpin'] = h
            ends = {}
            for k, arm in enumerate(ARMS):
                m = by_arm[(h, arm)]
                cols = np.flatnonzero(parent == m)
                found, count, tied = dominant(X[j, cols], product[cols])
                at = cols[product[cols] == found][0] if found and not tied else None
                ends[arm] = (float(start[at]), float(end[at])) if at is not None else (np.nan, np.nan)
                row.update({'arm{}_mature'.format(arm): m, 'arm{}_total'.format(arm): float(totals[j, 2 * i + k]),
                            'arm{}_product'.format(arm): found, 'arm{}_count'.format(arm): count,
                            'arm{}_iso_5p'.format(arm): ends[arm][0], 'arm{}_iso_3p'.format(arm): ends[arm][1], 'arm{}_tied'.format(arm): tied})
            row['loop_offset'] = ends['5p'][1] + ends['3p'][0]
            row['base_offset'] = ends['5p'][0] + ends['3p'][1]
            rows.append(row)
    per = ('mature', 'total', 'product', 'count', 'iso_5p', 'iso_3p', 'tied')
    columns = (['sample'] if pooled is False else ['pool', 'samples']) + ['hairpin'] + \
        ['arm{}_{}'.format(arm, c) for arm in ARMS for c in per] + ['loop_offset', 'base_offset']
    return pd.DataFrame(rows, columns=columns).astype({c: float for c in ('loop_offset', 'base_offset')})
