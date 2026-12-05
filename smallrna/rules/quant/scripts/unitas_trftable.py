#!/usr/bin/env python
"""UNITAS's tRNA reads per isoacceptor and sample (`trf_counts.tsv`), from each sample's `unitas.tRF-table.txt` (#558).

A row is a nuclear isoacceptor (`tRNA-<amino acid>-<anticodon>`, the gene copies `-<n>-<n>` summed) or a mitochondrial
tRNA, its Ensembl record and its pre-tRNA record summed under the name without the gene ID. A tRNA is mitochondrial when
that name is one of the dump's Mt_tRNA records (unitas_ncrna.mitochondrial_trnas), not by its form: Ensembl names rat's
by GenBank accession (`AY172581.1-ENSRNOG00000029070.3`, row `AY172581.1`; #627), human's and mouse's `MT-T*`/`mt-T*`. The counts are UNITAS's fractionated counts
(a read divided over the tRNAs it matches), summed over every fragment type including the pre-tRNA ones (tRF-1 and
tRNA-leader), so per sample the table adds up to UNITAS's tRNA class. The absolute counts (a read counted in full at
every matching tRNA) are not used. The script stops when a sample's total differs from the tRNA class of its
`unitas.annotation_summary.txt`, or on a tRNA name it cannot place.

UNITAS's simplified table (`unitas.tRF-table.simplified.txt`), used before, leaves out the pre-tRNA reads in its second
column and every mitochondrial tRNA in both.

Usage: unitas_trftable.py --dump UNITAS_refdump_<organism> --tables unitas.tRF-table.txt...
           --summaries unitas.annotation_summary.txt... [--output OUT]
"""
import argparse
import math
import os
from pathlib import Path
import re
import sys

import unitas_ncrna

NUCLEAR = re.compile(r'(tRNA-[A-Za-z]+-[ACGTN]{3})(?:-\d+){0,2}')


def fail(message):
    sys.exit('unitas_trftable.py: {}'.format(message))


def isoacceptor(name, mt_trnas):
    """The row a tRNA of the table goes to; `mt_trnas`: the dump's Mt_tRNA names, without gene IDs."""
    if not name:
        fail('a tRNA row without a tRNA name')
    match = NUCLEAR.fullmatch(name)
    if match:
        return match.group(1)
    gene = unitas_ncrna.GENE.fullmatch(name)
    key = (gene['name'] or gene['gene']) if gene else name
    if key in mt_trnas:
        return key
    fail('cannot place tRNA {!r}: not a nuclear isoacceptor nor an Mt_tRNA record of the dump'.format(name))


def trf_totals(path, mt_trnas):
    """{isoacceptor: fractionated reads} of a unitas.tRF-table.txt (UNITAS writes notes before its header line)."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    starts = [i for i, line in enumerate(lines) if line.startswith('source_tRNA\t')]
    if len(starts) != 1:
        fail('{}: expected one header line starting with source_tRNA'.format(path))
    header = lines[starts[0]].split('\t')
    columns = [i for i, c in enumerate(header) if c.endswith('(fractionated)')]
    if not columns:
        fail('{}: no fractionated columns in {}'.format(path, header))
    totals = {}
    for number, line in enumerate(lines[starts[0] + 1:], starts[0] + 2):
        if not line.strip():
            continue
        fields = line.split('\t')
        if len(fields) != len(header):
            fail('{}:{}: {} fields, the header has {}'.format(path, number, len(fields), len(header)))
        key = isoacceptor(fields[0], mt_trnas)
        totals[key] = totals.get(key, 0.0) + sum(float(fields[i] or 0) for i in columns)
    return totals


def trna_class(path):
    """The tRNA class total of a unitas.annotation_summary.txt (its top-level `tRNA` line; 0 when absent)."""
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == 'tRNA':
                return float(fields[1])
    return 0.0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--dump', required=True, type=Path, help='the UNITAS reference dump the samples ran on')
    parser.add_argument('--tables', nargs='+', required=True, help='unitas.tRF-table.txt, one per sample')
    parser.add_argument('--summaries', nargs='+', required=True,
                        help='unitas.annotation_summary.txt, one per sample, in the order of --tables')
    parser.add_argument('-o', '--output', help='output file (default: stdout)')
    args = parser.parse_args(argv)
    samples = [os.path.basename(os.path.dirname(t)) for t in args.tables]
    if len(set(samples)) != len(samples):
        fail('sample directories are not unique: {}'.format(samples))
    if [os.path.basename(os.path.dirname(s)) for s in args.summaries] != samples:
        fail('the annotation summaries are not the samples of the tRF tables, in their order')
    mt_trnas = set(unitas_ncrna.mitochondrial_trnas(args.dump)) - {''}  # a nameless flank record names no tRNA
    per_sample = []
    for sample, table, summary in zip(samples, args.tables, args.summaries):
        totals = trf_totals(table, mt_trnas)
        expected = trna_class(summary)
        if not math.isclose(sum(totals.values()), expected, rel_tol=1e-9, abs_tol=1e-6):
            fail('{}: the tRF table adds up to {!r} reads, the tRNA class of its summary is {!r}'.format(
                sample, sum(totals.values()), expected))
        per_sample.append(totals)
    rows = sorted(set().union(*per_sample))
    out = open(args.output, 'w') if args.output else sys.stdout
    try:
        out.write('\t'.join(['TRNA_ID'] + samples) + '\n')
        for row in rows:
            out.write('\t'.join([row] + [repr(float(t.get(row, 0.0))) for t in per_sample]) + '\n')
    finally:
        if out is not sys.stdout:
            out.close()


if __name__ == '__main__':
    main()
