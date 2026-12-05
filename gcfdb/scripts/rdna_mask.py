#!/usr/bin/env python
"""The genome's copies of the 45S rDNA unit as a mask, and the genes the mask covers (#585).

Reads minimap2's PAF of the unit against the genome, one file per pass, in pass order, every alignment kept (secondary
ones included). An alignment whose span on the genome is at least --min-length bases, at an identity of at least
--min-identity (matching bases over the alignment block, PAF columns 10 and 11), is a copy; length and identity apply
per alignment. The copies' spans, merged, are the mask.

Beside two or more near-identical complete copies, minimap2 drops more divergent copies at its alignment stage,
whatever its options. Each pass therefore aligns the unit to the genome with the copies of the earlier passes replaced
by N (`genome`), until a pass finds no new copy (`mask` stops if the last one still does).

Subcommands:
- `genome --paf PAF... --genome FA --out-genome FA`: the genome with the copies found so far replaced by N, for the
  next pass; the lines keep their lengths.
- `mask --paf PAF... --gtf GTF --out-bed BED --out-alignments TSV --out-overlaps TSV`:
  - `--out-bed`: the mask, BED3 sorted by sequence and start;
  - `--out-alignments`: every alignment with its pass, span, unit interval, identity and whether it is a copy;
  - `--out-overlaps`: the Ensembl genes (--gtf, `gene` rows) the mask covers, with the bases masked and the masked
    fraction of the gene. Masking moves their reads to the unit: review them before the mask is used.

Both take --min-length N --min-identity F.
"""
import argparse
import collections
import os
import re
import sys

ALIGNMENT_COLUMNS = ('pass', 'sequence', 'start', 'end', 'strand', 'unit_start', 'unit_end', 'matches', 'block',
                     'identity', 'type', 'masked')
OVERLAP_COLUMNS = ('gene_id', 'gene_name', 'gene_biotype', 'sequence', 'start', 'end', 'strand', 'length',
                   'masked_bases', 'masked_fraction')


def fail(message):
    sys.exit('rdna_mask.py: ' + message)


def read_paf(path, number):
    """[dict] of a pass's alignments, 0-based half-open spans as in PAF."""
    alignments = []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            f = line.rstrip('\n').split('\t')
            if len(f) < 12:
                fail('{}:{}: not a PAF line'.format(path, n))
            kind = next((x[5:] for x in f[12:] if x.startswith('tp:A:')), '')
            matches, block = int(f[9]), int(f[10])
            alignments.append({'pass': number, 'sequence': f[5], 'start': int(f[7]), 'end': int(f[8]), 'strand': f[4],
                               'unit_start': int(f[2]), 'unit_end': int(f[3]), 'matches': matches, 'block': block,
                               'identity': matches / block if block else 0.0, 'type': kind})
    return alignments


def copies(args):
    """All passes' alignments, each marked as a copy or not, and the merged mask {sequence: [(start, end)]}."""
    alignments = [a for number, path in enumerate(args.paf, 1) for a in read_paf(path, number)]
    for a in alignments:
        copy = a['end'] - a['start'] >= args.min_length and a['identity'] >= args.min_identity
        a['masked'] = 'yes' if copy else 'no'
    return alignments, merge([(a['sequence'], a['start'], a['end']) for a in alignments if a['masked'] == 'yes'])


def merge(spans):
    """{sequence: [(start, end)]} merged, from [(sequence, start, end)]."""
    merged = collections.defaultdict(list)
    for sequence, start, end in sorted(spans):
        if merged[sequence] and start <= merged[sequence][-1][1]:
            merged[sequence][-1] = (merged[sequence][-1][0], max(end, merged[sequence][-1][1]))
        else:
            merged[sequence].append((start, end))
    return merged


def masked_genome(path, mask, out):
    """Copy a FASTA file, replacing the mask's spans by N line by line; the copy appears under its name only when
    complete."""
    spans, position = [], 0
    with open(path) as fh, open(out + '.part', 'w') as dest:
        for line in fh:
            if line.startswith('>'):
                spans, position = list(mask.get(line[1:].split()[0], ())), 0
                dest.write(line)
                continue
            sequence = line.rstrip('\n')
            end = position + len(sequence)
            if spans and spans[0][0] < end:
                chars = bytearray(sequence, 'ascii')
                for start, stop in spans:
                    if start >= end:
                        break
                    if stop > position:
                        chars[max(start, position) - position:min(stop, end) - position] = b'N' * (min(stop, end) - max(start, position))
                spans = [s for s in spans if s[1] > end]
                sequence = chars.decode()
            dest.write(sequence + '\n')
            position = end
    os.replace(out + '.part', out)


def attribute(text, key):
    m = re.search(r'\b{} "([^"]*)"'.format(re.escape(key)), text)
    return m.group(1) if m else ''


def gene_overlaps(path, mask):
    """[row] of the GTF's genes that overlap the mask (GTF starts are 1-based), and the sequences with genes."""
    rows, annotated = [], set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 8)
            if len(f) < 9 or f[2] != 'gene':
                continue
            annotated.add(f[0])
            if f[0] not in mask:
                continue
            start, end = int(f[3]) - 1, int(f[4])
            masked = sum(max(0, min(end, e) - max(start, s)) for s, e in mask[f[0]])
            if masked:
                rows.append({'gene_id': attribute(f[8], 'gene_id'), 'gene_name': attribute(f[8], 'gene_name'),
                             'gene_biotype': attribute(f[8], 'gene_biotype'), 'sequence': f[0], 'start': start + 1,
                             'end': end, 'strand': f[6], 'length': end - start, 'masked_bases': masked,
                             'masked_fraction': '{:.3f}'.format(masked / (end - start))})
    return sorted(rows, key=lambda r: (r['sequence'], r['start'], r['gene_id'])), annotated


def write_table(path, columns, rows):
    with open(path, 'w') as out:
        out.write('\t'.join(columns) + '\n')
        for row in rows:
            out.write('\t'.join(str(row[c]) if not isinstance(row[c], float) else '{:.4f}'.format(row[c])
                                for c in columns) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    commands = parser.add_subparsers(dest='command', required=True)
    genome = commands.add_parser('genome', help='the genome with the copies found so far replaced by N')
    mask = commands.add_parser('mask', help='the mask, the alignments and the genes the mask covers')
    for command in (genome, mask):
        command.add_argument('--paf', nargs='+', required=True)
        command.add_argument('--min-length', type=int, required=True)
        command.add_argument('--min-identity', type=float, required=True)
    for option in ('--genome', '--out-genome'):
        genome.add_argument(option, required=True)
    for option in ('--gtf', '--out-bed', '--out-alignments', '--out-overlaps'):
        mask.add_argument(option, required=True)
    args = parser.parse_args()
    if args.min_length < 1 or not 0 < args.min_identity <= 1:
        fail('--min-length must be positive and --min-identity in (0, 1]')

    alignments, regions = copies(args)
    if not any(a['pass'] == 1 for a in alignments):
        fail('{}: no alignments; the unit should align to the genome at least partly'.format(args.paf[0]))
    bases = sum(e - s for v in regions.values() for s, e in v)
    if args.command == 'genome':
        masked_genome(args.genome, regions, args.out_genome)
        print('{} passes: {} copies, {} bases on {} sequences replaced by N'.format(
            len(args.paf), sum(a['masked'] == 'yes' for a in alignments), bases, len(regions)))
        return

    overlaps, annotated = gene_overlaps(args.gtf, regions)
    aligned = sorted({a['sequence'] for a in alignments})
    if not annotated & set(aligned):
        fail('none of the {} sequences the unit aligns to ({}) has a gene in {}: does it name the genome\'s sequences '
             'differently?'.format(len(aligned), ', '.join(aligned[:5]), args.gtf))
    late = [a for a in alignments if a['pass'] == len(args.paf) and a['masked'] == 'yes']
    if late:
        fail('pass {} still found {} copies ({}): the passes have not converged; raise the number of passes'.format(
            len(args.paf), len(late), ', '.join('{}:{}-{}'.format(a['sequence'], a['start'] + 1, a['end']) for a in late[:5])))
    with open(args.out_bed, 'w') as out:
        for sequence in sorted(regions):
            for start, end in regions[sequence]:
                out.write('{}\t{}\t{}\n'.format(sequence, start, end))
    write_table(args.out_alignments, ALIGNMENT_COLUMNS,
                sorted(alignments, key=lambda a: (a['pass'], a['sequence'], a['start'], a['end'])))
    write_table(args.out_overlaps, OVERLAP_COLUMNS, overlaps)

    for number in range(1, len(args.paf) + 1):
        found = [a for a in alignments if a['pass'] == number]
        print('pass {}: {} alignments, {} copies'.format(number, len(found), sum(a['masked'] == 'yes' for a in found)))
    print('mask: {} regions, {} bases on {} sequences'.format(sum(len(v) for v in regions.values()), bases, len(regions)))
    print('genes overlapping the mask: {}'.format(', '.join('{} {}'.format(n, b) for b, n in sorted(
        collections.Counter(r['gene_biotype'] for r in overlaps).items())) or 'none'))


if __name__ == '__main__':
    main()
