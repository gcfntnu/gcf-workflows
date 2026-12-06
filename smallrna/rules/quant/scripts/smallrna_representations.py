#!/usr/bin/env python
"""Analytical representations of a route's MuData object (#578; smallrna/docs/analytical-representations.md): counts
derived from its isomiR rows for analyses of how a miRNA's reads divide over its forms, not of how many it has.

A representation's universe is one of the object's layer rules (mirgff3.LAYER_RULES): the isomiR rows that rule counts
(mirgff3.in_layer), on the miRNA features that can have counts under it, the parents. A composition divides each
parent's rows into components; compose() is the one builder, and stops unless every parent's components add up to its
count in the layer, in every sample. Built so far: isomir_usage() and canonical_usage(). The result is a MuData over the
object's samples with the modalities `components` and `parents` (the parents' counts copied from the layer), built in
memory from a valid object, which is never changed; writing one to a file comes with its CLI and rule (#578).
Needs anndata, mudata, numpy, pandas and scipy (the `scanpy` image).
"""
import copy

import anndata as ad
import mudata
import numpy as np
import pandas as pd
import scipy.sparse as sp

import mirgff3
import smallrna_mudata

VERSION = 1
# The parents under each rule: the features that can have counts in its layer (smallrna_mudata.COUNTED_IN). An arm
# feature's reads have no placement, so it is a parent under all_forms only; a feature counted in no layer (`none`)
# never is one: left out, not given zeros.
PARENTS = {layer: ('all', 'all_forms') if layer == 'all_forms' else ('all',) for layer in mirgff3.LAYER_RULES}
PLACED_RULES = tuple(layer for layer in mirgff3.LAYER_RULES if layer != 'all_forms')
CANONICAL = ('canonical', 'non_canonical')


class RepresentationError(ValueError):
    pass


def grouping(codes, n):
    """Sparse rows-by-groups indicator of `codes`, a group per row (-1: none), so that X @ grouping(codes, n) sums the
    columns of X per group; smallrna_mudata.grouping() is the case of a group per miRNA."""
    codes = np.asarray(codes, dtype='int64')
    kept = np.flatnonzero(codes >= 0)
    return sp.csr_matrix((np.ones(len(kept)), (kept, codes[kept])), shape=(len(codes), n))


def eligible(var, layer):
    """Whether each isomiR row of `var` counts in `layer`: mirgff3.in_layer of the row, as smallrna_mudata.layer_sums()
    takes it."""
    records = var[['placement', 'iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv']].to_dict('records')
    return np.array([mirgff3.in_layer(layer, row) for row in records], dtype=bool)


def universe(mdata, layer):
    """(parents, rows) of `layer` in a valid object: the parents' names, sorted, and whether each isomiR row counts in
    the layer on a parent. A row the layer counts on a feature that is no parent is left out."""
    counted = mdata.mod['mirna'].var['counted_in'].astype(str)
    parents = sorted(map(str, counted.index[counted.isin(PARENTS[layer]).to_numpy()]))
    var = mdata.mod['isomir'].var
    return parents, eligible(var, layer) & var['mirna'].astype(str).isin(parents).to_numpy()


def compose(mdata, layer, name, component, categories=None, feature_id='{parent}|{component}'):
    """The representation `name` of a valid object under `layer`: the rows of the universe divided into components of
    their parent and summed per sample, as X holds them (a shared read's share; `weight` is never applied again).

    `component(rows)` gets the rows (of mod['isomir'].var) and gives each its component: a Series of text, or a frame
    with a `component` column and annotations, the same in every row of a component. With `categories`, every parent has
    each of them, in that order, zeros kept; without, the components observed, sorted. A feature is named `feature_id`
    of its parent and component, and the features are ordered by parent, then component. Stops unless every parent's
    components add up to its count in the layer, in every sample: a row given no component, or a component that is not
    one of `categories`, is missing there."""
    if layer not in mirgff3.LAYER_RULES:
        raise RepresentationError('{}: no layer rule {!r}; the rules are {}'.format(name, layer, ', '.join(mirgff3.LAYER_RULES)))
    smallrna_mudata.validate(mdata)
    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    parents, rows = universe(mdata, layer)
    var = isomir.var[rows]
    given = component(var)
    labels = (given.to_frame('component') if isinstance(given, pd.Series) else given.copy()).reset_index(drop=True)
    labels['component'] = labels['component'].astype(object)  # text, not a written object's categories, to sort
    labels.insert(0, 'parent', var['mirna'].astype(str).to_numpy())
    annotation = labels[labels['component'].notna()].drop_duplicates()
    if annotation.duplicated(['parent', 'component']).any():
        raise RepresentationError('{}: a component whose rows have different annotations'.format(name))
    if categories is None:
        features = annotation.sort_values(['parent', 'component'], kind='mergesort')
    else:
        grid = pd.DataFrame([(p, c) for p in parents for c in categories], columns=['parent', 'component'], dtype=object)
        features = grid.merge(annotation, how='left', on=['parent', 'component'])
    features = features.reset_index(drop=True)
    features.index = [feature_id.format(parent=p, component=c) for p, c in zip(features['parent'], features['component'])]
    if features.index.has_duplicates:
        raise RepresentationError('{}: feature IDs named twice: {}'.format(name, sorted(set(features.index[features.index.duplicated()]))[:5]))
    position = {key: j for j, key in enumerate(zip(features['parent'], features['component']))}
    codes = np.full(isomir.n_vars, -1)
    codes[np.flatnonzero(rows)] = [position.get(key, -1) for key in zip(labels['parent'], labels['component'])]
    X = sp.csr_matrix(sp.csr_matrix(isomir.X) @ grouping(codes, len(features)), dtype='float64')
    totals = np.array(smallrna_mudata._dense(mirna.layers[layer])[:, mirna.var_names.get_indexer(parents)], dtype='float64')
    sums = smallrna_mudata._dense(X @ grouping(pd.Index(parents).get_indexer(features['parent']), len(parents)))
    wrong = [p for j, p in enumerate(parents) if not smallrna_mudata.close(sums[:, j], totals[:, j])]
    if wrong:
        raise RepresentationError("{}: the components of {} parent(s) do not add up to their count in layers[{!r}]: {}".format(
            name, len(wrong), layer, wrong[:5]))
    obs = mdata.obs.copy()
    out = mudata.MuData({'components': ad.AnnData(X=X, obs=obs.copy(), var=features),
                         'parents': ad.AnnData(X=totals, obs=obs.copy(), var=mirna.var.loc[parents].copy())})
    out.obs = obs
    out.uns.update({'representation': name, 'version': VERSION, 'universe': {'layer': layer, 'rule': mirgff3.LAYER_RULES[layer]}})
    out.uns.update({k: copy.deepcopy(mdata.uns[k]) for k in ('contract', 'route', 'reference', 'obs_column_names') if k in mdata.uns})
    return out


def isomir_usage(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Every eligible isomiR row of a parent as its own component, as it is. The ID is the isomiR's, `<read>|<miRNA>`;
    `component` is the read, and the row's hairpin, span, placement, variant fields, hits and weight annotate it."""
    return compose(mdata, layer, 'isomir_usage', lambda rows: rows.drop(columns='mirna').rename(columns={'read': 'component'}),
                   feature_id='{component}|{parent}')


def canonical_usage(mdata, layer=mirgff3.DEFAULT_LAYER):
    """Each parent's eligible rows as `canonical` (the rows of the canonical rule: the reference's mature sequence) and
    `non_canonical` (the other rows), both for every parent, zeros kept: `<parent>|canonical`, `<parent>|non_canonical`.
    The placed rules only: under all_forms, a row without placement is neither."""
    if layer not in PLACED_RULES:
        raise RepresentationError('canonical_usage needs placed rows: the layer must be {}, not {!r}'.format(', '.join(PLACED_RULES), layer))
    return compose(mdata, layer, 'canonical_usage',
                   lambda rows: pd.Series(np.where(eligible(rows, 'canonical'), *CANONICAL), index=rows.index, dtype=object), categories=CANONICAL)
