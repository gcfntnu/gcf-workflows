#!/usr/bin/env python
"""biocore 2.0's priority reference (#624): the extended genome's added sequences and a window around every miRBase
arm, for a second alignment that finds the records Bowtie 2's -k cap can leave out of the genome alignment (a sequence
with more than 100 equally good loci gets an arbitrary 100 of them, so its arm or added tRNA can be missing).

Input: the extended genome (--fasta, #585) and the route's features (--features, --saf, #620).
Output:
- --out-fasta: every added sequence (a feature marked added, e.g. the 45S unit and the mature tRNAs) under its own name,
  and the genome around the arms: each arm widened by --flank bases on both sides, overlapping windows merged, clipped
  to the sequence; a window is named <sequence>@<start> (its first base on the genome, 1-based), so an alignment's
  genome position is start + position - 1 (biocore_assign.py);
- --out-saf: every feature overlapping a window, clipped to it, in window coordinates (so a window's record carries the
  features a genome record at that locus would: an arm's host gene, a tRNA it overlaps), and the added sequences'
  features as they are.
A read that overlaps an arm fits its window when it is at most --flank bases longer than the overlap.

Stops: an arm or added sequence the FASTA lacks, a windowed sequence name with '@', an arm in no window.

Usage: biocore_priority.py --fasta genome.fa --features features.tsv --saf features.saf --flank 200
                           --out-fasta priority.fa --out-saf priority.saf
"""
import argparse
import bisect
import csv
import os
import sys

ARM_BIOTYPE = 'mature_miRNA'
SAF_COLUMNS = ['GeneID', 'Chr', 'Start', 'End', 'Strand']


def fail(message):
    sys.exit('biocore_priority.py: ' + message)


def sequences(path):
    """(name, sequence) per FASTA record."""
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, ''.join(parts)


def windows(spans, flank, length):
    """Merged [start, end] windows (1-based, inclusive) around spans, clipped to 1..length."""
    out = []
    for start, end in sorted((max(1, s - flank), min(length, e + flank)) for s, e in spans):
        if out and start <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--fasta', '--features', '--saf', '--out-fasta', '--out-saf'):
        parser.add_argument(option, required=True)
    parser.add_argument('--flank', type=int, required=True)
    args = parser.parse_args()
    if args.flank < 0:
        fail('--flank must be 0 or more')
    with open(args.features, newline='') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    arm_ids = {r['feature'] for r in rows if r['biotype'] == ARM_BIOTYPE}
    added_ids = {r['feature'] for r in rows if r['added'] == '1'}
    with open(args.saf, newline='') as fh:
        saf = list(csv.DictReader(fh, delimiter='\t'))
    added = {r['Chr'] for r in saf if r['GeneID'] in added_ids}
    on_sequence, arms = {}, {}
    for r in saf:
        on_sequence.setdefault(r['Chr'], []).append(r)
        if r['GeneID'] in arm_ids:
            arms.setdefault(r['Chr'], []).append(r)
    placed, found, n_arms = [], set(), 0
    tmp_fasta, tmp_saf = args.out_fasta + '.tmp', args.out_saf + '.tmp'
    with open(tmp_fasta, 'w') as out:
        for name, sequence in sequences(args.fasta):
            if name in added:
                found.add(name)
                out.write('>{}\n{}\n'.format(name, sequence))
            if name in arms:
                found.add(name)
                if '@' in name:
                    fail('{}: sequence name {} has "@", which window names use'.format(args.fasta, name))
                spans = windows([(int(r['Start']), int(r['End'])) for r in arms[name]], args.flank, len(sequence))
                for start, end in spans:
                    out.write('>{}@{}\n{}\n'.format(name, start, sequence[start - 1:end]))
                for r in arms[name]:
                    s, e = int(r['Start']), int(r['End'])
                    if not any(w[0] <= s and e <= w[1] for w in spans):
                        fail('arm {} ({}:{}-{}) lies in no window'.format(r['GeneID'], name, s, e))
                    n_arms += 1
                # the windows are sorted and apart, so those a feature overlaps end the list up to its end
                starts = [w[0] for w in spans]
                for r in on_sequence[name]:
                    s, e = int(r['Start']), int(r['End'])
                    i = bisect.bisect_right(starts, e) - 1
                    while i >= 0 and spans[i][1] >= s:
                        w0, w1 = spans[i]
                        placed.append([r['GeneID'], '{}@{}'.format(name, w0), str(max(s, w0) - w0 + 1),
                                       str(min(e, w1) - w0 + 1), r['Strand']])
                        i -= 1
    missing = sorted((added | set(arms)) - found)
    if missing:
        fail('{}: no sequence {}'.format(args.fasta, ', '.join(missing[:10])))
    with open(tmp_saf, 'w') as out:
        out.write('\t'.join(SAF_COLUMNS) + '\n')
        for row in placed:
            out.write('\t'.join(row) + '\n')
        for r in saf:
            if r['Chr'] in added:
                out.write('\t'.join(r[c] for c in SAF_COLUMNS) + '\n')
    os.replace(tmp_fasta, args.out_fasta)
    os.replace(tmp_saf, args.out_saf)
    print('added sequences {}, arms {}, windows {}, window features {}'.format(
        len(added), n_arms, len({r[1] for r in placed}), len(placed)))


if __name__ == '__main__':
    main()
