#!/usr/bin/env python
"""The matures UNITAS's low-complexity filter removes, and the removed reads that fit them (#559).

UNITAS runs its low-complexity filter on every read before any annotation: a read it flags is counted as
`low_complexity` and never reaches the miRNA search. Some matures are low-complexity sequences themselves (e.g.
miR-574-5p, UGAGUGUGUGUGUGUGAGUGUGU), so their exact reads are missing from UNITAS's miRNA counts. The route keeps the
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
  - --reads: the reads a sample's matrix labels low_complexity that fit one of those matures: placed on its hairpins
    within the object's window (mirgff3.place), on the feature UNITAS would count the sequence's reads under
    (`route_reads`). Columns READ_COLUMNS (the read, the feature, its placement and variant fields, mirgff3.fields;
    `hits`: the features the read fits), then the read's count per sample, in the order of --annotation-matrices.
    A read that fits several features has a row on each. The window is the object's, not UNITAS's miRNA search: a
    repeat read can fit a repeat-rich mature without being its read, and an isomiR of a mature that is not itself
    removed is not listed. Each distinct read is placed once; a substring test that every placed read passes (`pieces`)
    spares the placement of the many that cannot fit.
"""
import argparse
import collections
import csv
import sys
from pathlib import Path

import mirgff3
import unitas_mirgff3
import unitas_ncrna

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


def fits(read, targets):
    """[(feature, Placement)] of the targets (feature, mature, {hairpin: sequence}, pieces) the read places on."""
    out = []
    for key, mature, holders, parts in targets:
        if any(part in read for part in parts):
            placed = mirgff3.place(read, mature, holders)
            if placed is not None:
                out.append((key, placed))
    return out


def table(dump, organism, filtered, matrices, matures_out, reads_out):
    sequences = mature_sequences(dump, organism)
    seen = {read for _, read, _, _ in unitas_ncrna.matrix_rows(filtered)}
    missing = [s for s in sequences if s not in seen]
    if missing:
        fail('{}: {} of the {} mature sequences are not in the matrix (e.g. {}); not a UNITAS run on the dump\'s matures'.format(
            filtered, len(missing), len(sequences), missing[0]))
    flagged = [s for s, _ in low_complexity(filtered) if s in sequences]
    _, hairpins = unitas_mirgff3.dump_hairpins(dump)
    feats, _ = unitas_mirgff3.features(unitas_mirgff3.dump_matures(dump, organism), hairpins)
    by_sequence = collections.defaultdict(list)
    for key, f in feats.items():
        if f['kind'] == 'mature':
            by_sequence[f['sequence']].append(key)
    with open(matures_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(MATURE_COLUMNS)
        for seq in flagged:
            writer.writerow([seq, ','.join(by_sequence[seq])])
    # the feature UNITAS counts each removed sequence's reads under (unitas.pl keeps the last name of a sequence)
    targets = [(key, feats[key]['sequence'], {h: hairpins[h] for h in feats[key]['hairpins']}, pieces(feats[key]['sequence']))
               for seq in flagged for key in by_sequence[seq] if feats[key]['route_reads']]
    samples = [Path(m).parent.name for m in matrices]
    if len(set(samples)) != len(samples):
        fail('two annotation matrices of one sample folder: {}'.format(samples))
    placements, unplaced, counts = {}, set(), collections.defaultdict(dict)  # each distinct read placed once
    for sample, path in zip(samples, matrices):
        for read, count in low_complexity(path):
            if read not in placements and read not in unplaced:
                placed = fits(read, targets)
                if placed:
                    placements[read] = placed
                else:
                    unplaced.add(read)
            if read in placements:
                counts[read][sample] = count
    rows = []
    for read in sorted(counts):
        placed = placements[read]
        for key, p in placed:
            f = mirgff3.fields(read, p, mirgff3.PLACED)
            rows.append([read, key, p.hairpin, p.start, p.end] + [f[c] for c in READ_COLUMNS[5:-1]] + [len(placed)]
                        + [mirgff3.number(counts[read].get(s, 0.0)) for s in samples])
    with open(reads_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(list(READ_COLUMNS) + samples)
        writer.writerows(rows)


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
