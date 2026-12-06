#!/usr/bin/env python
"""Spike-in reads per sample for MultiQC's General Statistics (#336): the reads counted as spike-in and their percentage
of the sample's reads, from the class counts exported from the route's object (#574), so the report agrees with the
delivered tables.

    spikein_mqc.py bowtie|unitas class_counts.tsv > spikein_mqc.yaml
        The `spike-in` row of each sample's column, of the column's sum: every read the route counted, with the
        spike-in reads removed before it. `bowtie` or `unitas` names who counted them, for the column's description: the
        bowtie spike-in filter before the route, or UNITAS itself (filter.spikein.quantifier: native).

Writes MultiQC custom content (plot_type: generalstats) as YAML; values are plain numbers, names quoted.
"""
import argparse
import csv
import json
import sys

SPIKEIN_CLASS = 'spike-in'
COLUMNS = {
    'bowtie': 'Filtered reads matching a spike-in exactly, forward strand (bowtie)',
    'unitas': 'Filtered reads UNITAS annotated as spike-in (mismatches and 3\' tails allowed)',
}


def class_totals(path):
    """{sample: (spike-in reads, all reads)} of an exported class_counts.tsv (a row per class, a column per sample)."""
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    if not rows or rows[0][:1] != ['class_id'] or len(rows[0]) < 2:
        raise ValueError('{}: not a class count table'.format(path))
    samples = rows[0][1:]
    values = {row[0]: [float(v) for v in row[1:]] for row in rows[1:] if row}
    if any(len(v) != len(samples) for v in values.values()):
        raise ValueError('{}: a row with more or fewer values than samples'.format(path))
    if SPIKEIN_CLASS not in values:
        raise ValueError('{}: no {} row'.format(path, SPIKEIN_CLASS))
    return {sample: (values[SPIKEIN_CLASS][i], sum(v[i] for v in values.values())) for i, sample in enumerate(samples)}


def mqc(route, totals):
    data = {sample: {'spikein_reads': round(n, 2), 'spikein_percent': round(100.0 * n / total, 2) if total else 0.0}
            for sample, (n, total) in sorted(totals.items())}
    lines = ['id: smallrna_spikein', 'section_name: Spike-ins', 'plot_type: generalstats', 'pconfig:',
             '  - spikein_reads:', '      title: Spike-in reads', '      description: {}'.format(json.dumps(COLUMNS[route])),
             "      format: '{:,.0f}'", '      scale: Purples', '      placement: 116',
             '  - spikein_percent:', "      title: '% Spike-in'",
             '      description: Spike-in reads as a percentage of the filtered reads', '      min: 0', '      max: 100',
             "      suffix: '%'", "      format: '{:,.1f}'", '      scale: Purples', '      placement: 117', 'data:']
    lines += ['  {}: {}'.format(json.dumps(sample), json.dumps(values)) for sample, values in data.items()]
    return '\n'.join(lines) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('counted_by', choices=sorted(COLUMNS))
    parser.add_argument('class_counts')
    args = parser.parse_args()
    try:
        totals = class_totals(args.class_counts)
    except (OSError, ValueError) as error:
        sys.exit('spikein_mqc.py: {}'.format(error))
    sys.stdout.write(mqc(args.counted_by, totals))


if __name__ == '__main__':
    main()
