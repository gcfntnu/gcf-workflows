#!/usr/bin/env python
"""biocore 2.0's reads per class row and misc ncRNA family by read length (#666), from the samples' assignments
(biocore_assign.py) with biocore_tables.py's own sharing rule, so they add up to its totals.

    biocore_lengths.py --assigned S1/assigned.tsv.gz ... --samples S1 ... --features features.tsv
                       --totals ncrna/totals.tsv --lengths ncrna/lengths.tsv

A separate step from biocore_tables.py: that one reads the samples' temporary loci files, so a new output there would
rerun every project's assignment and with it its alignments. This one reads only the assignments and the route's totals.

Writes --lengths as unitas_ncrna.py does (sample, kind, row, length, reads; rows with reads): kind `class`, the reads of
each class row of --totals (row `<class>` or `<class>|<part>`) by the length of the read sequence, a shared read adding
its shares (biocore_tables.shares) at its length; kind `family`, the misc ncRNA features' reads by family
(rna_families.family(), the export's rule) and length. Stops unless each sample's rows add up to --totals, the route's
own (biocore_tables.py --totals), and at each length the families to the misc ncRNA rows.
"""
import argparse
import collections
import csv
import os
import sys

import biocore_tables
import unitas_ncrna


def fail(message):
    sys.exit('biocore_lengths.py: ' + message)


def read_totals(path):
    """([(class, part)] in file order, {sample: {(class, part): reads}}) of a totals table (biocore_tables.py --totals)."""
    rows, totals = [], collections.defaultdict(dict)
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        if reader.fieldnames != ['sample', 'class', 'part', 'count']:
            fail('{}: header must be sample, class, part, count'.format(path))
        for row in reader:
            key = (row['class'], row['part'])
            if key not in rows:
                rows.append(key)
            totals[row['sample']][key] = unitas_ncrna.number(row['count'], path)
    return rows, totals


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--assigned', nargs='+', required=True)
    parser.add_argument('--samples', nargs='+', required=True)
    parser.add_argument('--features', required=True)
    parser.add_argument('--totals', required=True, help="the route's totals (biocore_tables.py --totals)")
    parser.add_argument('--lengths', required=True)
    args = parser.parse_args(argv)
    if len(args.samples) != len(args.assigned) or len(set(args.samples)) != len(args.samples):
        fail('give one distinct sample name per assignment file ({} names, {} files)'.format(len(args.samples), len(args.assigned)))
    info = biocore_tables.ncrna_features(args.features)
    rows, totals = read_totals(args.totals)
    if set(totals) != set(args.samples):
        fail('{}: its samples {} are not the assignments\' {}'.format(args.totals, sorted(totals), sorted(args.samples)))
    alone = biocore_tables.alone_reads(args.assigned)

    tmp = args.lengths + '.tmp'
    try:
        with open(tmp, 'w', newline='') as out:
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            writer.writerow(unitas_ncrna.LENGTH_COLUMNS)
            for sample, path in zip(args.samples, args.assigned):
                lengths = collections.defaultdict(lambda: collections.defaultdict(float))
                features = collections.defaultdict(float)  # (v1 feature, length): share, for the families
                named = {}  # v1 feature: {'class', 'gene_id', 'name'}
                for row in biocore_tables.rows(path):
                    reads, length = float(row['reads']), len(row['sequence'])
                    if row['status'] != 'assigned':
                        lengths[(unitas_ncrna.NO_ANNOTATION, row['status'])][length] += reads
                        continue
                    for candidate, cls, share in biocore_tables.shares(row, alone):
                        if not share:
                            continue  # in no table (biocore_tables.py)
                        if cls == unitas_ncrna.MIRNA:
                            lengths[(cls, '')][length] += share
                            continue
                        if candidate not in info:
                            fail('{}: feature {} is not in the feature table {}'.format(path, candidate, args.features))
                        gene_id, name, compartment = info[candidate]
                        lengths[(cls, compartment)][length] += share
                        key = '{}|{}'.format(cls, gene_id or name)  # the v1 feature (biocore_tables.write_v1)
                        named[key] = {'class': cls, 'gene_id': gene_id, 'name': name}
                        features[(key, length)] += share
                try:
                    writer.writerows(unitas_ncrna.length_rows(sample, rows, lengths, unitas_ncrna.family_lengths(features, named),
                                                              totals[sample]))
                except ValueError as error:
                    fail(str(error))
        os.replace(tmp, args.lengths)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


if __name__ == '__main__':
    main()
