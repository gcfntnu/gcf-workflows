#!/usr/bin/env python
"""The usage scenario's truth as a route's object and its two representations (#567), so that de.R's usage model
(smallrna/analysis/scripts/de.R --type=usage) tests the true reads as it tests a route's: the same code, on the truth.

From truth/classes.tsv (written by `benchmark.py evaluate`: each mixed sample's true reads by miRNA and read class,
an edited read as canonical) it writes what de.R reads (smallrna/analysis/scripts/de_object.R, de_representation):
- the object: mod['mirna'] with each miRNA's true total per sample as X, var counted_in `all`, obs the samples'
  Sample_Group as text (the shared obs the same), uns route `truth` and mirna_default_layer `truth`;
- per composition, the representation as representation.py writes one (smallrna/docs/analytical-representations.md):
  mod['components'] (var parent and component) and mod['parents'] (the totals), uns representation (isomir_usage or
  canonical_usage) and source (the object's MD5 and layer). isomir: each read class a miRNA has in some sample a
  component, `<class>|<miRNA>`; canonical: `<miRNA>|canonical` and `<miRNA>|non_canonical`, zeros kept.

    usage_truth.py --classes truth/classes.tsv --object truth/truth.h5mu --isomir truth/isomir/representation.h5mu \\
        --canonical truth/canonical/representation.h5mu --record truth/object.md5

--record, in md5sum's format: this script, truth/classes.tsv and the object, the classes' MD5 that of the bytes the
object was built from (read once), so that a table changed during the job cannot pass for the one used.

Needs anndata, mudata, numpy and pandas (the `scanpy` image), as representation.py.
"""
import argparse
import hashlib
import io
import os
import sys

import numpy as np
import pandas as pd

COLUMNS = ['sample', 'group', 'mature_id', 'class', 'count']

LAYER = 'truth'
NAMES = {'isomir': 'isomir_usage', 'canonical': 'canonical_usage'}


def md5(path):
    with open(path, 'rb') as fh:
        return hashlib.md5(fh.read()).hexdigest()


def read_classes(path):
    """(the MD5 of truth/classes.tsv's bytes, its rows), both from one read."""
    with open(path, 'rb') as fh:
        data = fh.read()
    rows = pd.read_csv(io.BytesIO(data), sep='\t', dtype={'sample': str, 'group': str, 'mature_id': str, 'class': str, 'count': 'int64'},
                       keep_default_na=False)
    if rows.empty or list(rows.columns) != COLUMNS:
        raise ValueError('{}: expected the columns {}, and rows'.format(path, ', '.join(COLUMNS)))
    return hashlib.md5(data).hexdigest(), rows


def components(table, composition):
    """(features by samples, var) of a composition from the long table's (mature_id, class) by sample counts."""
    if composition == 'isomir':
        kept = table[table.sum(axis=1) > 0]
        var = pd.DataFrame({'parent': kept.index.get_level_values(0), 'component': kept.index.get_level_values(1)},
                           index=['{}|{}'.format(c, p) for p, c in kept.index])
        return kept.to_numpy(dtype='float64'), var
    parents = sorted(table.index.get_level_values(0).unique())
    canonical = table[table.index.get_level_values(1) == 'canonical'].groupby(level=0).sum().reindex(parents, fill_value=0)
    other = table[table.index.get_level_values(1) != 'canonical'].groupby(level=0).sum().reindex(parents, fill_value=0)
    x = np.vstack([np.vstack([canonical.loc[p].to_numpy(), other.loc[p].to_numpy()]) for p in parents]).astype('float64')
    var = pd.DataFrame({'parent': [p for p in parents for _ in (0, 1)], 'component': ['canonical', 'non_canonical'] * len(parents)},
                       index=['{}|{}'.format(p, c) for p in parents for c in ('canonical', 'non_canonical')])
    return x, var


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0], allow_abbrev=False)
    parser.add_argument('--classes', required=True, help='truth/classes.tsv')
    parser.add_argument('--object', required=True, help='the truth object (.h5mu)')
    for composition in NAMES:
        parser.add_argument('--' + composition, required=True, help='the {} representation (.h5mu)'.format(NAMES[composition]))
    parser.add_argument('--record', required=True, help="the object's MD5 record (md5sum's format)")
    args = parser.parse_args(argv)
    import anndata as ad
    import mudata
    try:
        classes_md5, rows = read_classes(args.classes)
    except ValueError as error:
        sys.exit('usage_truth.py: {}'.format(error))
    samples = list(dict.fromkeys(rows['sample']))
    groups = rows.drop_duplicates('sample').set_index('sample')['group']
    if rows.groupby('sample')['group'].nunique().max() != 1:
        sys.exit('usage_truth.py: {}: a sample with two groups'.format(args.classes))
    table = rows.pivot_table(index=['mature_id', 'class'], columns='sample', values='count', aggfunc='sum', fill_value=0)[samples].sort_index()
    totals = table.groupby(level=0).sum()
    obs = pd.DataFrame({'Sample_Group': [str(groups[s]) for s in samples]}, index=samples)
    var = pd.DataFrame({'counted_in': ['all'] * len(totals)}, index=list(totals.index))
    mdata = mudata.MuData({'mirna': ad.AnnData(X=totals.to_numpy(dtype='float64').T, obs=obs.copy(), var=var)})
    mdata.obs = obs.copy()
    mdata.uns.update(route=LAYER, mirna_default_layer=LAYER)
    for path in [args.object] + [getattr(args, c) for c in NAMES]:
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    mdata.write(args.object)
    source = md5(args.object)
    for composition, name in NAMES.items():
        x, cvar = components(table, composition)
        out = mudata.MuData({'components': ad.AnnData(X=x.T, obs=obs.copy(), var=cvar),
                             'parents': ad.AnnData(X=totals.to_numpy(dtype='float64').T, obs=obs.copy(), var=var.copy())})
        out.obs = obs.copy()
        out.uns.update(representation=name, version=1, universe={'layer': LAYER, 'rule': "the true reads of each class of a miRNA's, an edited read canonical"},
                       source={'md5': source, 'layer': LAYER})
        out.write(getattr(args, composition))
    with open(args.record, 'w') as fh:
        fh.write(''.join('{}  {}\n'.format(d, p) for d, p in ((md5(os.path.realpath(__file__)), os.path.realpath(__file__)),
                                                              (classes_md5, args.classes), (source, args.object))))


if __name__ == '__main__':
    main()
