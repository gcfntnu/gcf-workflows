#!/usr/bin/env python
"""The samples' groups as a usage fit reads them (#567): an object's mod['mirna'].obs Sample_Group, which de_object.R
gives de.R as its sample sheet, written as a table, so that `benchmark.py evaluate --usage` checks the groups each fit
tested against the design (samples.tsv) without reading the object itself.

    usage_groups.py --object quant/unitas/unitas.h5mu --output benchmark/usage/unitas/groups.tsv

Writes `sample` and `Sample_Group`, a row per sample in the object's order, the value as its text (empty when
missing). Stops when mod['mirna'] has no Sample_Group column. Needs mudata (the `scanpy` image).
"""
import argparse
import os
import sys

COLUMN = 'Sample_Group'


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0], allow_abbrev=False)
    parser.add_argument('--object', required=True, help='the object (.h5mu) the usage fits read')
    parser.add_argument('--output', required=True, help='groups.tsv')
    args = parser.parse_args(argv)
    import mudata
    obs = mudata.read_h5mu(args.object)['mirna'].obs
    if COLUMN not in obs.columns:
        sys.exit("usage_groups.py: {}: mod['mirna'].obs has no column {}".format(args.object, COLUMN))
    values = ['' if v != v or v is None else str(v) for v in obs[COLUMN].astype(object)]
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, 'w') as fh:
        fh.write('sample\t{}\n'.format(COLUMN) + ''.join('{}\t{}\n'.format(s, v) for s, v in zip(obs.index.astype(str), values)))


if __name__ == '__main__':
    main()
