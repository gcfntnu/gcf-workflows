#!/usr/bin/env python
"""biocore 2.0's collapse of a sample's filtered reads (#624): each distinct sequence once, named by its sequence.

Bowtie 2 seeds its random choices from a read's name and sequence, so a sequence named by itself gets the same
alignments, and so the same assignment, in every sample. Writes the FASTA to align (--fasta) and the sequences with
their reads (--counts, TSV: sequence, reads), both in one order (most reads first, then by sequence), which
biocore_assign.py relies on to read the alignments and counts in step. A sample without reads gives an empty FASTA
and a counts table with its header alone.

Stops: a FASTQ record of other than four lines, a sequence with letters other than ACGTN.

Usage: biocore_collapse.py --fastq READS.fastq[.gz] --fasta collapsed.fa --counts collapsed.tsv
"""
import argparse
import collections
import gzip
import os
import re
import sys

LETTERS = re.compile(r'[ACGTN]+')


def fail(message):
    sys.exit('biocore_collapse.py: ' + message)


def sequences(path):
    with open(path, 'rb') as probe:
        opener = gzip.open if probe.read(2) == b'\x1f\x8b' else open
    lines = 0
    with opener(path, 'rt') as fh:
        for lines, line in enumerate(fh, 1):
            if lines % 4 == 1 and not line.startswith('@'):
                fail('{}: line {} does not start a FASTQ record'.format(path, lines))
            if lines % 4 == 2:
                sequence = line.strip().upper()
                if not LETTERS.fullmatch(sequence):
                    fail('{}: line {}: not a DNA sequence: {!r}'.format(path, lines, sequence[:80]))
                yield sequence
    if lines % 4:
        fail('{}: {} lines, not whole FASTQ records of four'.format(path, lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--fastq', '--fasta', '--counts'):
        parser.add_argument(option, required=True)
    args = parser.parse_args()
    counts = collections.Counter(sequences(args.fastq))
    order = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    with open(args.fasta + '.tmp', 'w') as fasta, open(args.counts + '.tmp', 'w') as table:
        table.write('sequence\treads\n')
        for sequence, reads in order:
            fasta.write('>{0}\n{0}\n'.format(sequence))
            table.write('{}\t{}\n'.format(sequence, reads))
    os.replace(args.fasta + '.tmp', args.fasta)
    os.replace(args.counts + '.tmp', args.counts)


if __name__ == '__main__':
    main()
