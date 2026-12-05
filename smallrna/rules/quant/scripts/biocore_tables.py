#!/usr/bin/env python
"""biocore 2.0's count tables of a project (#624): the samples' assignments (biocore_assign.py) with shared reads split
by one rule for every sample (#554, as the UNITAS route).

A read with one candidate counts there whole. A read with several (mature accessions of a miRNA read, or features of
the winning classes) is shared in proportion to each candidate's reads from reads on it alone, summed over all samples,
so a sequence's shares are the same in every sample; when none of its candidates has such reads, equally.

Writes, one column per sample (--samples, in the order of --assigned):
- --mir-counts: reads per mature miRNA (templated + tails, the default count; and tRNA-rule reads, which reach a
  miRNA only when an arm overlaps a tRNA), named by miRBase's mature name from the feature table (--features); the
  benchmark and the route's settings record read it;
- --isomir-counts: reads per mature miRNA and read sequence, with the sequence's form (templated, tails, trna);
- --class-counts: reads per class (the class map's, --classes, in its order; `hairpin` for reads on an Ensembl
  miRNA gene but on no arm), then the reads without a feature (`no feature`), without a usable alignment
  (`unusable`) and without an alignment (`unaligned`); each sample's column sums to its reads.

Counts are written with at most three decimals. Stops: a sample name given twice, as many names as files not given, a
mature accession the feature table lacks, a candidate class the class map lacks.

Usage: biocore_tables.py --assigned S1/assigned.tsv.gz ... --samples S1 ... --features features.tsv
                         --classes rna_classes.tsv --mir-counts mir_counts.tsv --isomir-counts isomir_counts.tsv
                         --class-counts class_counts.tsv
"""
import argparse
import collections
import csv
import gzip
import os
import sys

import rna_classes

STATUSES = ('no feature', 'unusable', 'unaligned')


def fail(message):
    sys.exit('biocore_tables.py: ' + message)


def rows(path):
    with gzip.open(path, 'rt', newline='') as fh:
        yield from csv.DictReader(fh, delimiter='\t')


def number(value):
    text = '{:.3f}'.format(value).rstrip('0').rstrip('.')
    return '0' if text in ('', '-0') else text


def write(path, header, table, keys, samples):
    with open(path + '.tmp', 'w') as out:
        out.write('\t'.join(header + samples) + '\n')
        for key in keys:
            out.write('\t'.join(list(key if isinstance(key, tuple) else (key,)) +
                                [number(table.get(key, {}).get(s, 0.0)) for s in samples]) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--assigned', nargs='+', required=True)
    parser.add_argument('--samples', nargs='+', required=True)
    for option in ('--features', '--classes', '--mir-counts', '--isomir-counts', '--class-counts'):
        parser.add_argument(option, required=True)
    args = parser.parse_args()
    if len(args.samples) != len(args.assigned) or len(set(args.samples)) != len(args.samples):
        fail('give one distinct sample name per assignment file ({} names, {} files)'.format(len(args.samples), len(args.assigned)))
    names = {}
    with open(args.features, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            if row['mirbase_accession']:
                names[row['mirbase_accession']] = row['name']
    classes = []
    for cls, level in sorted(set(rna_classes.load(args.classes).values()), key=lambda item: (item[1], item[0])):
        classes.append(cls)

    # reads on each candidate alone, over all samples (a sequence has the same candidates in every sample: it is named by
    # itself, so Bowtie 2 gives it the same alignments)
    alone = collections.defaultdict(float)
    for path in args.assigned:
        for row in rows(path):
            if row['status'] == 'assigned' and ',' not in row['candidates']:
                alone[row['candidates']] += float(row['reads'])

    mir, isomir, forms = collections.defaultdict(dict), collections.defaultdict(dict), {}
    totals = collections.defaultdict(dict)
    for sample, path in zip(args.samples, args.assigned):
        for row in rows(path):
            reads = float(row['reads'])
            if row['status'] != 'assigned':
                totals[row['status']][sample] = totals[row['status']].get(sample, 0.0) + reads
                continue
            candidates, kinds = row['candidates'].split(','), row['candidate_classes'].split(',')
            evidence = [alone.get(c, 0.0) for c in candidates]
            total = sum(evidence)
            for candidate, cls, weight in zip(candidates, kinds, evidence):
                share = reads * (weight / total if total else 1 / len(candidates))
                if cls not in classes:
                    fail('{}: class {} of {} is not in the class map {}'.format(path, cls, candidate, args.classes))
                totals[cls][sample] = totals[cls].get(sample, 0.0) + share
                if cls == 'miRNA':
                    if candidate not in names:
                        fail('{}: mature accession {} is not in the feature table {}'.format(path, candidate, args.features))
                    name = names[candidate]
                    mir[name][sample] = mir[name].get(sample, 0.0) + share
                    key = (name, row['sequence'])
                    isomir[key][sample] = isomir[key].get(sample, 0.0) + share
                    forms[key] = row['form']

    write(args.mir_counts, ['mirna_id'], mir, sorted(mir), args.samples)
    iso = {(name, sequence, forms[(name, sequence)]): counts for (name, sequence), counts in isomir.items()}
    write(args.isomir_counts, ['mirna_id', 'sequence', 'form'], iso, sorted(iso), args.samples)
    write(args.class_counts, ['class'], totals, classes + list(STATUSES), args.samples)
    for path in (args.mir_counts, args.isomir_counts, args.class_counts):
        os.replace(path + '.tmp', path)


if __name__ == '__main__':
    main()
