#!/usr/bin/env python
"""The matures UNITAS's low-complexity filter removes, and the removed reads that fit a mature (#559).

UNITAS runs its low-complexity filter on every read before any annotation: a read it flags is counted as
`low_complexity` and never reaches the miRNA search. Some matures are low-complexity sequences themselves (e.g.
miR-574-5p, UGAGUGUGUGUGUGUGAGUGUGU), so their exact reads are missing from UNITAS's miRNA counts; and some isomiRs of
matures it keeps are removed (e.g. miR-214-3p trimmed by a base at each end, CAGCAGGCACAGACAGGCAG). The route keeps the
filter, as UNITAS's defaults have it, and records what it removes instead; the counts are unchanged.

    unitas_low_complexity.py fastq --dump UNITAS_refdump_<organism> --organism <genus_species> > matures.fastq
    unitas_low_complexity.py table --dump UNITAS_refdump_<organism> --organism <genus_species> \\
        --filtered unitas.full_annotation_matrix.txt --annotation-matrices <sample>/unitas.full_annotation_matrix.txt ... \\
        --matures matures.tsv --reads reads.tsv

- fastq: one read per distinct mature sequence of the organism in the dump (unitas_mirgff3.dump_matures), for UNITAS to
  run on with the route's settings; its filter decides which are low-complexity.
- table, from that run's annotation matrix (--filtered) and the samples' (--annotation-matrices, a sample per folder):
  - --matures: sequence, mirna_ids: the mature sequences UNITAS labelled low_complexity, with the mature features
    (unitas_mirgff3.features) of each sequence, comma-separated. Stops unless every mature sequence is in the matrix.
  - --reads: the reads a sample's matrix labels low_complexity that fit a mature, removed or not: placed on its
    hairpins within the object's window (mirgff3.place), on the feature UNITAS counts the mature's sequence under
    (`route_reads`). Columns READ_COLUMNS (the read, the feature, its placement and variant fields, mirgff3.fields;
    `hits`: the features the read fits), then the read's count per sample, in the order of --annotation-matrices.
    A read that fits several features has a row on each. The window is the object's, not UNITAS's miRNA search: a
    repeat read can fit a repeat-rich mature without being its read. Each distinct read is placed once, only on the
    matures it holds a piece of (`pieces`, an index of them): every read the placement places passes that test.
"""
import argparse
import collections
import csv
import os
import sys
from pathlib import Path

import mirgff3
import unitas_mirgff3
import unitas_ncrna

UNPLACED_CACHE = 1 << 19  # reads placed on no mature, remembered across samples; cleared when full, to bound memory
READ_COLUMNS = ('read', 'mirna', 'hairpin', 'start', 'end', 'iso_5p', 'iso_3p', 'iso_add3p', 'iso_add3p_nt', 'iso_snv',
                'iso_snv_pos', 'iso_snv_region', 'iso_snv_ref', 'iso_snv_alt', 'variant', 'hits')
MATURE_COLUMNS = ('sequence', 'mirna_ids')


def fail(message):
    sys.exit('unitas_low_complexity.py: {}'.format(message))


def mature_sequences(dump, organism):
    """{DNA sequence: [mature names]} of the organism's matures in the dump, in file order."""
    out = collections.OrderedDict()
    for name, _, seq, _ in unitas_mirgff3.dump_matures(dump, organism):
        out.setdefault(seq, []).append(name)
    return out


def fastq(dump, organism, out):
    for i, seq in enumerate(mature_sequences(dump, organism)):
        out.write('@mature{}\n{}\n+\n{}\n'.format(i + 1, seq, 'I' * len(seq)))


def low_complexity(path):
    """(read, count) of each read a UNITAS annotation matrix labels low_complexity (alone, as UNITAS labels them)."""
    for line, read, count, labels in unitas_ncrna.matrix_rows(path):
        if unitas_ncrna.LOW_COMPLEXITY in labels:
            if labels != [unitas_ncrna.LOW_COMPLEXITY]:
                fail('{}:{}: low_complexity with other labels: {}'.format(path, line, labels))
            yield read, count


def pieces(mature):
    """Parts of `mature` of which every read mirgff3.place places on it holds at least one: its part without
    MAX_OFFSET bases at each end lies inside every placed read (offsets of at most MAX_OFFSET at either end), split
    into one more piece than the substitutions allowed, so one piece has none."""
    core = mature[mirgff3.MAX_OFFSET:len(mature) - mirgff3.MAX_OFFSET]
    n = mirgff3.MAX_SUBSTITUTIONS + 1
    cuts = [round(i * len(core) / n) for i in range(n + 1)]
    return [core[a:b] for a, b in zip(cuts, cuts[1:])]


class Index:
    """The targets, [(feature, mature, {hairpin: sequence})], by their pieces: the targets a read holds a piece of."""

    def __init__(self, targets):
        self.targets, self.by_piece = list(targets), collections.defaultdict(set)
        for i, (_, mature, _) in enumerate(self.targets):
            for part in pieces(mature):
                self.by_piece[part].add(i)
        self.lengths = sorted({len(p) for p in self.by_piece})

    def candidates(self, read):
        found = set()
        for n in self.lengths:
            for i in range(len(read) - n + 1):
                found |= self.by_piece.get(read[i:i + n], set())
        return sorted(found)


def fits(read, index):
    """[(feature, Placement)] of the index's targets the read places on, in the targets' order."""
    out = []
    for i in index.candidates(read):
        key, mature, holders = index.targets[i]
        placed = mirgff3.place(read, mature, holders)
        if placed is not None:
            out.append((key, placed))
    return out


def probe(filtered, sequences):
    """{mature sequence: whether UNITAS's filter removed it}, from its run on `fastq`'s reads: a row for each mature
    sequence of the dump, with one read, and no other row."""
    out = {}
    for line, read, count, labels in unitas_ncrna.matrix_rows(filtered):
        where = '{}:{}'.format(filtered, line)
        if read in out:
            fail('{}: {} is on two rows; UNITAS collapses reads to one'.format(where, read))
        if read not in sequences or count != 1:
            fail('{}: {} with {:g} reads; expected the dump\'s mature sequences with one read each: not a UNITAS run on the '
                 'dump\'s matures'.format(where, read, count))
        if unitas_ncrna.LOW_COMPLEXITY in labels and labels != [unitas_ncrna.LOW_COMPLEXITY]:
            fail('{}: low_complexity with other labels: {}'.format(where, labels))
        out[read] = unitas_ncrna.LOW_COMPLEXITY in labels
    missing = [s for s in sequences if s not in out]
    if missing:
        fail('{}: {} of the {} mature sequences are not in the matrix (e.g. {}); not a UNITAS run on the dump\'s matures'.format(
            filtered, len(missing), len(sequences), missing[0]))
    return out


def write_tables(tables):
    """Write [(path, header, rows)] each beside its path, then put them all in place: a run that stops leaves the
    earlier tables as they were."""
    for path, header, rows in tables:
        with open('{}.tmp'.format(path), 'w', newline='') as fh:
            writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
            writer.writerow(header)
            writer.writerows(rows)
    for path, _, _ in tables:
        os.replace('{}.tmp'.format(path), path)


def table(dump, organism, filtered, matrices, matures_out, reads_out):
    sequences = mature_sequences(dump, organism)
    removed = probe(filtered, sequences)
    _, hairpins = unitas_mirgff3.dump_hairpins(dump)
    feats, _ = unitas_mirgff3.features(unitas_mirgff3.dump_matures(dump, organism), hairpins)
    by_sequence = collections.defaultdict(list)
    for key, f in feats.items():
        if f['kind'] == 'mature':
            by_sequence[f['sequence']].append(key)
    # in the dump's order: the run's rows are tied at one read each
    mature_rows = [[seq, ','.join(by_sequence[seq])] for seq in sequences if removed[seq]]
    # every mature sequence, on the feature UNITAS counts its reads under (unitas.pl keeps the last name of a sequence)
    index = Index((key, f['sequence'], {h: hairpins[h] for h in f['hairpins']})
                  for key, f in feats.items() if f['kind'] == 'mature' and f['route_reads'])
    samples = [Path(m).parent.name for m in matrices]
    if len(set(samples)) != len(samples):
        fail('two annotation matrices of one sample folder: {}'.format(samples))
    placements, unplaced, counts = {}, set(), collections.defaultdict(dict)  # each distinct read placed once, mostly
    for sample, path in zip(samples, matrices):
        for read, count in low_complexity(path):
            if read not in placements and read not in unplaced:
                placed = fits(read, index)
                if placed:
                    placements[read] = placed
                else:
                    if len(unplaced) >= UNPLACED_CACHE:
                        unplaced.clear()
                    unplaced.add(read)
            if read in placements:
                if sample in counts[read]:
                    fail('{}: {} is on two rows; UNITAS collapses reads to one'.format(path, read))
                counts[read][sample] = count
    rows = []
    for read in sorted(counts):
        placed = placements[read]
        for key, p in placed:
            f = mirgff3.fields(read, p, mirgff3.PLACED)
            rows.append([read, key, p.hairpin, p.start, p.end] + [f[c] for c in READ_COLUMNS[5:-1]] + [len(placed)]
                        + [mirgff3.number(counts[read].get(s, 0.0)) for s in samples])
    write_tables([(matures_out, MATURE_COLUMNS, mature_rows), (reads_out, list(READ_COLUMNS) + samples, rows)])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ('fastq', 'table'):
        p = sub.add_parser(name)
        p.add_argument('--dump', required=True)
        p.add_argument('--organism', required=True)
    t = sub.choices['table']
    t.add_argument('--filtered', required=True, help="UNITAS's annotation matrix of the run on `fastq`'s reads")
    t.add_argument('--annotation-matrices', nargs='+', required=True, help="the samples' annotation matrices, a sample per folder")
    t.add_argument('--matures', required=True)
    t.add_argument('--reads', required=True)
    args = parser.parse_args(argv)
    if args.command == 'fastq':
        fastq(args.dump, args.organism, sys.stdout)
    else:
        table(args.dump, args.organism, args.filtered, args.annotation_matrices, args.matures, args.reads)


if __name__ == '__main__':
    main()
