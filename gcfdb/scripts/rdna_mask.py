#!/usr/bin/env python
"""The genome's copies of the 45S rDNA unit as a mask, and the genes the mask covers (#585).

Reads minimap2's PAF of the unit against the genome, every copy kept (secondary alignments included). An alignment
whose span on the genome is at least --min-length bases, at an identity of at least --min-identity (matching bases
over the alignment block, PAF columns 10 and 11), marks that span as a copy; length and identity apply per
alignment. Overlapping and adjacent spans merge into the mask.

Writes:
- `--out-bed`: the mask, BED3 sorted by sequence and start;
- `--out-alignments`: every alignment with its span, unit interval, identity and whether it is in the mask;
- `--out-overlaps`: the Ensembl genes (--gtf, `gene` rows) the mask covers, with the bases masked and the masked
  fraction of the gene. Masking moves their reads to the unit: review them before the mask is used.

Usage: rdna_mask.py --paf PAF --gtf GTF --min-length N --min-identity F --out-bed BED --out-alignments TSV
                    --out-overlaps TSV
"""
import argparse
import collections
import re
import sys

ALIGNMENT_COLUMNS = ('sequence', 'start', 'end', 'strand', 'unit_start', 'unit_end', 'matches', 'block', 'identity',
                     'type', 'masked')
OVERLAP_COLUMNS = ('gene_id', 'gene_name', 'gene_biotype', 'sequence', 'start', 'end', 'strand', 'length',
                   'masked_bases', 'masked_fraction')


def fail(message):
    sys.exit('rdna_mask.py: ' + message)


def read_paf(path):
    """[dict] of the alignments, 0-based half-open spans as in PAF."""
    alignments = []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            f = line.rstrip('\n').split('\t')
            if len(f) < 12:
                fail('{}:{}: not a PAF line'.format(path, n))
            kind = next((x[5:] for x in f[12:] if x.startswith('tp:A:')), '')
            matches, block = int(f[9]), int(f[10])
            alignments.append({'sequence': f[5], 'start': int(f[7]), 'end': int(f[8]), 'strand': f[4],
                               'unit_start': int(f[2]), 'unit_end': int(f[3]), 'matches': matches, 'block': block,
                               'identity': matches / block if block else 0.0, 'type': kind})
    return alignments


def merge(spans):
    """{sequence: [(start, end)]} merged, from [(sequence, start, end)]."""
    merged = collections.defaultdict(list)
    for sequence, start, end in sorted(spans):
        if merged[sequence] and start <= merged[sequence][-1][1]:
            merged[sequence][-1] = (merged[sequence][-1][0], max(end, merged[sequence][-1][1]))
        else:
            merged[sequence].append((start, end))
    return merged


def attribute(text, key):
    m = re.search(r'\b{} "([^"]*)"'.format(re.escape(key)), text)
    return m.group(1) if m else ''


def gene_overlaps(path, mask):
    """[row] of the GTF's genes that overlap the mask; GTF starts are 1-based."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 8)
            if len(f) < 9 or f[2] != 'gene' or f[0] not in mask:
                continue
            start, end = int(f[3]) - 1, int(f[4])
            masked = sum(max(0, min(end, e) - max(start, s)) for s, e in mask[f[0]])
            if masked:
                rows.append({'gene_id': attribute(f[8], 'gene_id'), 'gene_name': attribute(f[8], 'gene_name'),
                             'gene_biotype': attribute(f[8], 'gene_biotype'), 'sequence': f[0], 'start': start + 1,
                             'end': end, 'strand': f[6], 'length': end - start, 'masked_bases': masked,
                             'masked_fraction': '{:.3f}'.format(masked / (end - start))})
    return sorted(rows, key=lambda r: (r['sequence'], r['start'], r['gene_id']))


def write_table(path, columns, rows):
    with open(path, 'w') as out:
        out.write('\t'.join(columns) + '\n')
        for row in rows:
            out.write('\t'.join(str(row[c]) if not isinstance(row[c], float) else '{:.4f}'.format(row[c])
                                for c in columns) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--paf', '--gtf', '--out-bed', '--out-alignments', '--out-overlaps'):
        parser.add_argument(option, required=True)
    parser.add_argument('--min-length', type=int, required=True)
    parser.add_argument('--min-identity', type=float, required=True)
    args = parser.parse_args()
    if args.min_length < 1 or not 0 < args.min_identity <= 1:
        fail('--min-length must be positive and --min-identity in (0, 1]')

    alignments = read_paf(args.paf)
    if not alignments:
        fail('{}: no alignments; the unit should align to the genome at least partly'.format(args.paf))
    for a in alignments:
        a['masked'] = 'yes' if a['end'] - a['start'] >= args.min_length and a['identity'] >= args.min_identity else 'no'
    mask = merge([(a['sequence'], a['start'], a['end']) for a in alignments if a['masked'] == 'yes'])
    with open(args.out_bed, 'w') as out:
        for sequence in sorted(mask):
            for start, end in mask[sequence]:
                out.write('{}\t{}\t{}\n'.format(sequence, start, end))
    write_table(args.out_alignments, ALIGNMENT_COLUMNS,
                sorted(alignments, key=lambda a: (a['sequence'], a['start'], a['end'])))
    overlaps = gene_overlaps(args.gtf, mask)
    write_table(args.out_overlaps, OVERLAP_COLUMNS, overlaps)

    regions = sum(len(v) for v in mask.values())
    print('{} alignments, {} in the mask: {} regions, {} bases on {} sequences'.format(
        len(alignments), sum(a['masked'] == 'yes' for a in alignments), regions,
        sum(e - s for v in mask.values() for s, e in v), len(mask)))
    print('genes overlapping the mask: {}'.format(', '.join('{} {}'.format(n, b) for b, n in sorted(
        collections.Counter(r['gene_biotype'] for r in overlaps).items())) or 'none'))


if __name__ == '__main__':
    main()
