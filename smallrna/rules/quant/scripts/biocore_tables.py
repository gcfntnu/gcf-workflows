#!/usr/bin/env python
"""biocore 2.0's count tables of a project (#624): the samples' assignments (biocore_assign.py) with shared reads split
by one rule for every sample (#554, as the UNITAS route).

A read with one candidate counts there whole. A read with several (mature accessions of a miRNA read, or features of
the winning classes) is shared in proportion to each candidate's reads from reads on it alone, summed over all samples,
so a sequence's shares are the same in every sample; when none of its candidates has such reads, equally. A candidate
whose share is zero (no reads of its own beside one with some) is in no table, as in the mirGFF3.

Writes, one column per sample (--samples, in the order of --assigned):
- --mir-counts: reads per mature miRNA (templated + tails, the default count; and tRNA-rule reads, which reach a
  miRNA only when an arm overlaps a tRNA), by feature ID (mirna_ids(): the miRBase mature name from the feature table,
  --features, or `<name>_<accession>` for a name of several accessions); the route's settings record reads it;
- --isomir-counts: reads per mature miRNA and read sequence, with the sequence's form (templated, tails, trna; the
  genome alignment's mismatches, not the read's position on the mature as in the mirGFF3, biocore_mirgff3.py);
- --loci-table (with --loci, the samples' loci files of biocore_assign.py): the loci behind each sequence's
  candidates, once per sequence (its alignments, and so its loci, are the same in every sample);
- --class-counts: reads per class (the class map's, --classes, in its order; `hairpin` for reads on an Ensembl
  miRNA gene but on no arm), then the reads without a feature (`no feature`), without a usable alignment (`unusable`) and without an alignment (`unaligned`); each sample's
  column sums to its reads;
- the route's classes in the MuData writer's input format v1 (#555, as unitas_ncrna.py writes it; counts as plain
  decimals in their shortest exact form):
  - --ncrna-features: feature_id (`<class>|<gene_id or name>`), class, compartment (mitochondrial for a biotype Mt_*
    or an MT- gene name, rna_classes.is_mitochondrial(), otherwise nuclear), gene_id (an Ensembl gene's ID; empty for
    the extended genome's added sequences, named by their own names) and name; the features of every class but miRNA
    with reads (`hairpin` included);
  - --ncrna-counts: sample, feature_id, count; rows with reads;
  - --totals: sample, class, part, count; every sample has the same rows, zeros included: miRNA, each class and
    compartment of the features, and `no annotation` with the parts
    `no feature`, `unusable` and `unaligned`. A sample's rows add up to its reads.

Counts are written with at most three decimals. Stops: a sample name given twice, as many names as files not given, a
mature accession the feature table lacks, a candidate class the class map lacks.

Usage: biocore_tables.py --assigned S1/assigned.tsv.gz ... --samples S1 ... --features features.tsv
                         --classes rna_classes.tsv --mir-counts mir_counts.tsv --isomir-counts isomir_counts.tsv
                         --class-counts class_counts.tsv --ncrna-features features.tsv --ncrna-counts counts.tsv
                         --totals totals.tsv
                         [--loci S1/loci.tsv.gz ... --loci-table loci.tsv.gz]
"""
import argparse
import collections
import csv
import gzip
import math
import os
import re
import sys
import zlib

import rna_classes
import unitas_mirgff3
import unitas_ncrna

STATUSES = ('no feature', 'unusable', 'unaligned')
LOCI_COLUMNS = ['sequence', 'class', 'candidate', 'reference', 'start', 'end', 'strand', 'arms']
NO_ANNOTATION = 'no annotation'
COMPARTMENTS = ('nuclear', 'mitochondrial')
ENSEMBL_GENE = re.compile(r'ENS[A-Z]*G\d+')


def fail(message):
    sys.exit('biocore_tables.py: ' + message)


ASSIGNED_COLUMNS = ('sequence', 'reads', 'status', 'form', 'candidates', 'candidate_classes')  # those read here, of biocore_assign.py's


def rows(path):
    """The rows of an assignment table (biocore_assign.py). Stops on a missing column, a row of another width than the
    header, a row the csv module cannot read, or a truncated or damaged file."""
    try:
        with gzip.open(path, 'rt', newline='') as fh:
            reader = csv.DictReader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)  # as written: tab-joined, unquoted, one row a line
            missing = [c for c in ASSIGNED_COLUMNS if c not in (reader.fieldnames or ())]
            if missing:
                fail('{}: no {} column'.format(path, ', '.join(missing)))
            for row in reader:
                if None in row or None in row.values():
                    fail('{}: line {} has another number of fields than the header ({})'.format(path, reader.line_num, len(reader.fieldnames)))
                yield row
    except (EOFError, zlib.error, gzip.BadGzipFile) as error:
        fail('{}: truncated or damaged ({}: {})'.format(path, type(error).__name__, error))
    except csv.Error as error:  # e.g. a field over the csv module's size limit, on the line after the last one read
        fail('{}: line {}: {}'.format(path, reader.line_num + 1, error))


def number(value):
    text = '{:.3f}'.format(value).rstrip('0').rstrip('.')
    return '0' if text in ('', '-0') else text


def mirna_ids(path):
    """{mature accession: feature ID} of the feature table's matures: the miRBase name, or `<name>_<accession>` for a
    name that several accessions have (rat miR-3084b-3p), the IDs of the UNITAS route (unitas_mirgff3.mature_ids)."""
    names = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            if row['mirbase_accession']:
                names.setdefault(row['mirbase_accession'], row['name'])
    matures = sorted((name, accession) for accession, name in names.items())
    return dict(zip((accession for _, accession in matures), unitas_mirgff3.mature_ids(matures)))


def ncrna_features(path):
    """{feature: (gene_id, name, compartment)} of the feature table, for the v1 features (module text)."""
    out = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            gene_id = row['feature'] if ENSEMBL_GENE.fullmatch(row['feature']) else ''
            mitochondrial = row['biotype'].startswith('Mt_') or rna_classes.is_mitochondrial(row['name'])
            out[row['feature']] = (gene_id, row['name'] or row['feature'], COMPARTMENTS[mitochondrial])
    return out


def alone_reads(paths):
    """{(class, candidate): reads on that candidate alone, summed over the samples' assignment files}. A sequence has the
    same candidates in every sample: it is named by itself, so Bowtie 2 gives it the same alignments."""
    alone = collections.defaultdict(float)
    for path in paths:
        for row in rows(path):
            if row['status'] == 'assigned' and ',' not in row['candidates']:
                alone[row['candidate_classes'], row['candidates']] += float(row['reads'])
    return alone


def shares(row, alone):
    """[(candidate, class, reads)] of an assigned row: each candidate's share of the row's reads, in proportion to its
    reads alone (alone_reads(), by class and candidate), equal when none has any (#554)."""
    candidates, kinds = row['candidates'].split(','), row['candidate_classes'].split(',')
    evidence = [alone.get(key, 0.0) for key in zip(kinds, candidates)]
    total, reads = sum(evidence), float(row['reads'])
    return [(c, k, reads * (w / total if total else 1 / len(candidates))) for c, k, w in zip(candidates, kinds, evidence)]


def write_loci(paths, output):
    """The samples' loci files as one table, each sequence's rows from the first sample that has it."""
    seen = set()
    with gzip.open(output + '.tmp', 'wt') as out:
        out.write('\t'.join(LOCI_COLUMNS) + '\n')
        for path in paths:
            with gzip.open(path, 'rt', newline='') as fh:
                header = fh.readline().rstrip('\n').split('\t')
                if header != LOCI_COLUMNS:
                    fail('{}: header must be {}{}'.format(path, ', '.join(LOCI_COLUMNS),
                         '; a table from before its arms column (#700): rerun biocore_assign' if header == LOCI_COLUMNS[:-1] else ''))
                new = None
                for line in fh:
                    sequence = line.split('\t', 1)[0]
                    if sequence != new:
                        new = sequence if sequence not in seen else None
                        seen.add(sequence)
                    if new is not None:
                        out.write(line)


def write_v1(args, ids, counts, totals, reads_of, level_of):
    """The v1 features, counts and totals (module text), beside their paths; stops when a sample's totals do not add up
    to its reads."""
    plain = unitas_ncrna.plain
    keys = sorted(ids, key=lambda k: (level_of[ids[k][1]], k))
    with open(args.ncrna_features + '.tmp', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(unitas_ncrna.FEATURE_COLUMNS)
        for key in keys:
            writer.writerow([key] + list(ids[key][1:]))
    with open(args.ncrna_counts + '.tmp', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample', 'feature_id', 'count'])
        for sample in args.samples:
            writer.writerows([sample, key, plain(counts[sample, key])] for key in keys if counts.get((sample, key)))
    parts = {(c, p) for (_, c, p) in totals if c not in ('miRNA', NO_ANNOTATION)}
    rows_ = [('miRNA', '')] + sorted(parts, key=lambda k: (level_of[k[0]], k[0], COMPARTMENTS.index(k[1])))
    rows_ += [(NO_ANNOTATION, status) for status in STATUSES]
    with open(args.totals + '.tmp', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample', 'class', 'part', 'count'])
        for sample in args.samples:
            values = [totals.get((sample, c, p), 0.0) for c, p in rows_]
            if not math.isclose(sum(values), reads_of[sample], rel_tol=1e-9, abs_tol=1e-6):
                fail('sample {}: totals add up to {!r}, the assignment has {!r} reads'.format(sample, sum(values), reads_of[sample]))
            writer.writerows([sample, c, p, plain(v)] for (c, p), v in zip(rows_, values))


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
    for option in ('--features', '--classes', '--mir-counts', '--isomir-counts', '--class-counts', '--ncrna-features',
                   '--ncrna-counts', '--totals'):
        parser.add_argument(option, required=True)
    parser.add_argument('--loci', nargs='+')
    parser.add_argument('--loci-table')
    args = parser.parse_args()
    if bool(args.loci) != bool(args.loci_table) or (args.loci and len(args.loci) != len(args.assigned)):
        fail('give --loci-table with one --loci file per assignment file')
    if len(args.samples) != len(args.assigned) or len(set(args.samples)) != len(args.samples):
        fail('give one distinct sample name per assignment file ({} names, {} files)'.format(len(args.samples), len(args.assigned)))
    ids = mirna_ids(args.features)
    info = ncrna_features(args.features)
    level_of = {cls: level for cls, level in rna_classes.load(args.classes).values()}
    classes = [cls for cls, level in sorted(set(rna_classes.load(args.classes).values()), key=lambda item: (item[1], item[0]))]

    alone = alone_reads(args.assigned)

    mir, isomir, forms = collections.defaultdict(dict), collections.defaultdict(dict), {}
    totals = collections.defaultdict(dict)
    v1_ids, v1_counts, v1_totals, reads_of = {}, collections.defaultdict(float), collections.defaultdict(float), {}
    for sample, path in zip(args.samples, args.assigned):
        reads_of[sample] = 0.0
        for row in rows(path):
            reads = float(row['reads'])
            reads_of[sample] += reads
            if row['status'] != 'assigned':
                totals[row['status']][sample] = totals[row['status']].get(sample, 0.0) + reads
                v1_totals[sample, NO_ANNOTATION, row['status']] += reads
                continue
            for candidate, cls, share in shares(row, alone):
                if cls not in classes:
                    fail('{}: class {} of {} is not in the class map {}'.format(path, cls, candidate, args.classes))
                if cls == 'miRNA' and candidate not in ids:
                    fail('{}: mature accession {} is not in the feature table {}'.format(path, candidate, args.features))
                if cls != 'miRNA' and candidate not in info:
                    fail('{}: feature {} is not in the feature table {}'.format(path, candidate, args.features))
                if not share:
                    continue  # a candidate without reads of its own beside one with some (#554): in no table
                totals[cls][sample] = totals[cls].get(sample, 0.0) + share
                if cls == 'miRNA':
                    v1_totals[sample, cls, ''] += share
                else:
                    gene_id, name, compartment = info[candidate]
                    key = '{}|{}'.format(cls, gene_id or name)
                    if v1_ids.setdefault(key, (candidate, cls, compartment, gene_id, name))[0] != candidate:
                        fail('features {} and {} have one v1 feature ID {}'.format(v1_ids[key][0], candidate, key))
                    v1_counts[sample, key] += share
                    v1_totals[sample, cls, compartment] += share
                if cls == 'miRNA':
                    name = ids[candidate]
                    mir[name][sample] = mir[name].get(sample, 0.0) + share
                    key = (name, row['sequence'])
                    isomir[key][sample] = isomir[key].get(sample, 0.0) + share
                    forms[key] = row['form']

    write(args.mir_counts, ['mirna_id'], mir, sorted(mir), args.samples)
    iso = {(name, sequence, forms[(name, sequence)]): counts for (name, sequence), counts in isomir.items()}
    write(args.isomir_counts, ['mirna_id', 'sequence', 'form'], iso, sorted(iso), args.samples)
    write(args.class_counts, ['class'], totals, classes + list(STATUSES), args.samples)
    write_v1(args, v1_ids, v1_counts, v1_totals, reads_of, level_of)
    outputs = [args.mir_counts, args.isomir_counts, args.class_counts, args.ncrna_features, args.ncrna_counts, args.totals]
    if args.loci_table:
        write_loci(args.loci, args.loci_table)
        outputs.append(args.loci_table)
    for path in outputs:
        os.replace(path + '.tmp', path)


if __name__ == '__main__':
    main()
