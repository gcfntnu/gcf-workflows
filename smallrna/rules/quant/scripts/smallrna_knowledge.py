#!/usr/bin/env python
"""Join a collection of a miRNA knowledge resource to a route's object (#582; smallrna/docs/knowledge-resources.md): the
collection's sets as the object's miRNA features, and how much of each set the object holds.

    smallrna_knowledge.py join --sets <prepared>/sets.tsv --collection transmir_tf --object quant/unitas/unitas.h5mu \\
        --output sets.tsv --coverage coverage.tsv

The prepared tables are keyed by the mature's miRBase accession and know nothing of a route; the join is made here, on
`mod['mirna'].var['mirbase_accession']`. A member is the feature that carries its sequence's counts: a mature the route
counts under another name (`counted_in` `none`) is represented by that feature of its `same_sequence`, members on one
feature become one, and a feature given two different weights leaves the set. Arm features and features without a
miRBase accession are in no set. `--output` has `source`, `target` (the feature) and `weight`, one row per pair: decoupler's
network as it is, and limma's index lists when split by `source`. `--coverage` has one row per set of the collection,
also a set no feature is left of. Needs pandas, and mudata to read the object (the `scanpy` image).
"""
import argparse
import csv
import sys

import pandas as pd

SETS_COLUMNS = ['collection', 'source', 'target', 'weight']
VAR_COLUMNS = ['kind', 'mirbase_accession', 'sequence', 'same_sequence', 'counted_in']
NET_COLUMNS = ['source', 'target', 'weight']
COVERAGE_COLUMNS = ['collection', 'source', 'members', 'in_object', 'features', 'conflicts']


class JoinError(ValueError):
    pass


def fail(message):
    sys.exit('smallrna_knowledge.py: ' + message)


def read_sets(path, collection):
    """The rows of one collection of a prepared `sets.tsv`, weights as numbers."""
    sets = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
    if list(sets.columns) != SETS_COLUMNS:
        raise JoinError('{}: the header must be {}'.format(path, ', '.join(SETS_COLUMNS)))
    found = sorted(set(sets['collection']))
    sets = sets[sets['collection'] == collection].reset_index(drop=True)
    if sets.empty:
        raise JoinError('{}: no collection {!r} (it has {})'.format(path, collection, ', '.join(found) or 'none'))
    weight = pd.to_numeric(sets['weight'], errors='coerce')
    if weight.isna().any():
        raise JoinError('{}: a weight of {} is not a number'.format(path, collection))
    return sets.assign(weight=weight.astype(float))


def features_by_accession(var):
    """{miRBase accession: the features that carry its counts} for the matures of `mod['mirna'].var`.

    A mature counted in the layers stands for itself. One counted under another name (`counted_in` `none`) is represented
    by the counted matures of its `same_sequence` that have its sequence; the object's contract promises at least one.
    """
    absent = [c for c in VAR_COLUMNS if c not in var.columns]
    if absent:
        raise JoinError("mod['mirna'].var has no {}".format(', '.join(absent)))
    var = var[VAR_COLUMNS].astype(str)  # written objects store text columns as categoricals
    matures = var[var['kind'] == 'mature']
    counted = set(matures.index[matures['counted_in'] == 'all'])
    sequence = matures['sequence'].to_dict()
    features, unrepresented = {}, []
    for name, accession, same, where in zip(matures.index, matures['mirbase_accession'], matures['same_sequence'], matures['counted_in']):
        if not accession:
            continue  # e.g. a MirGeneDB mature without a miRBase alias
        if where == 'all':
            represented_by = [name]
        else:
            represented_by = [m for m in same.split(',') if m in counted and sequence[name] and sequence[m] == sequence[name]]
            if where != 'none' or not represented_by:
                unrepresented.append(name)
        features.setdefault(accession, set()).update(represented_by)
    if unrepresented:
        raise JoinError("mod['mirna'].var: no counted mature of the same sequence stands for {}".format(', '.join(unrepresented[:5])))
    return features


def join(sets, var):
    """(net, coverage) of one collection's sets against `mod['mirna'].var`.

    net: `source`, `target` (the feature), `weight`; one row per pair. coverage: per set, its members in the collection,
    those with a feature in the object, the features in the joined set, and the features left out because their members
    gave them different weights.
    """
    names = sorted(set(sets['collection']))
    if len(names) != 1:
        raise JoinError('one collection is joined at a time, not {}'.format(', '.join(names) or 'none'))
    features = features_by_accession(var)
    rows, coverage = [], []
    for source, members in sets.groupby('source', sort=True):
        weights, in_object = {}, set()
        for accession, weight in zip(members['target'], members['weight']):
            for feature in features.get(accession, ()):
                in_object.add(accession)
                weights.setdefault(feature, set()).add(float(weight))
        agreed = sorted((feature, w.pop()) for feature, w in weights.items() if len(w) == 1)
        rows += [(source, feature, weight) for feature, weight in agreed]
        coverage.append((names[0], source, members['target'].nunique(), len(in_object), len(agreed), len(weights) - len(agreed)))
    net = pd.DataFrame(rows, columns=NET_COLUMNS).astype({'source': str, 'target': str, 'weight': float})
    if net.duplicated(['source', 'target']).any():  # what decoupler refuses
        raise JoinError('a feature is listed twice in a set')
    return net, pd.DataFrame(coverage, columns=COVERAGE_COLUMNS)


def read_var(path):
    """`mod['mirna'].var` of a route's object."""
    import mudata
    return mudata.read_h5ad(path, mod='mirna').var


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    j = sub.add_parser('join', help="a collection's sets as the features of an object, with coverage")
    j.add_argument('--sets', required=True, help='sets.tsv of a prepared resource')
    j.add_argument('--collection', required=True)
    j.add_argument('--object', required=True, help="the route's .h5mu")
    j.add_argument('--output', required=True)
    j.add_argument('--coverage', required=True)
    args = parser.parse_args(argv)
    try:
        net, coverage = join(read_sets(args.sets, args.collection), read_var(args.object))
    except JoinError as error:
        fail(str(error))
    net.to_csv(args.output, sep='\t', index=False, float_format='%g')
    coverage.to_csv(args.coverage, sep='\t', index=False)


if __name__ == '__main__':
    main()
