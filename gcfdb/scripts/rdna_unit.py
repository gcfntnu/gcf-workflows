#!/usr/bin/env python
"""An organism's 45S rDNA unit with its parts annotated (#585).

The unit is the transcribed 45S region, 5'ETS to 3'ETS, cut from a sequence record or the genome (--source, --seqid,
--start, --end: 1-based, inclusive; --strand) and checked against its pinned SHA-256 (--sha256), so a changed record
or another genome stops the build. Its parts (--parts: `name:start-end,...` in unit coordinates, in order, covering
the unit without gaps or overlaps) are written as GTF exon rows on the unit's sequence (--name), one gene per part:

    <name>  gcfdb  exon  <start>  <end>  .  +  .  gene_id "45S-18S"; transcript_id "45S-18S"; gene_name "45S-18S";
    gene_biotype "rRNA"; compartment "nuclear"; source "<--label>";

Usage: rdna_unit.py --source FA[.gz] --seqid ID --start N --end N --strand +|- --sha256 HEX --parts LIST --name NAME
                    --label TEXT --out-fasta FA --out-gtf GTF
"""
import argparse
import gzip
import hashlib
import re
import sys

COMPLEMENT = str.maketrans('ACGTRYKMSWBDHVN', 'TGCAYRMKSWVHDBN')  # IUPAC


def fail(message):
    sys.exit('rdna_unit.py: ' + message)


def read_sequence(path, seqid):
    """The upper-case sequence named `seqid` (the header's first word) in a FASTA file, read once."""
    chunks, found = None, False
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if chunks is not None:
                    break
                if line[1:].split()[0] == seqid:
                    chunks, found = [], True
            elif chunks is not None:
                chunks.append(line.strip())
    if not found:
        fail('{}: no sequence {}'.format(path, seqid))
    return ''.join(chunks).upper()


def parse_parts(text, length):
    """[(part, start, end)] from `name:start-end,...`, checked to tile 1..length in order."""
    parts, expected = [], 1
    for item in text.split(','):
        m = re.fullmatch(r'([^:\s,]+):(\d+)-(\d+)', item.strip())
        if not m:
            fail('--parts: cannot read {!r}'.format(item))
        name, start, end = m.group(1), int(m.group(2)), int(m.group(3))
        if start != expected or end < start:
            fail('--parts: {} is {}-{}, but the parts must tile the unit in order from {}'.format(name, start, end, expected))
        parts.append((name, start, end))
        expected = end + 1
    if expected != length + 1:
        fail('--parts end at {}, but the unit is {} nt'.format(expected - 1, length))
    if len({p for p, _, _ in parts}) != len(parts):
        fail('--parts: a part is named twice')
    return parts


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--source', '--seqid', '--sha256', '--parts', '--name', '--label', '--out-fasta', '--out-gtf'):
        parser.add_argument(option, required=True)
    parser.add_argument('--start', type=int, required=True)
    parser.add_argument('--end', type=int, required=True)
    parser.add_argument('--strand', choices=('+', '-'), required=True)
    args = parser.parse_args()

    sequence = read_sequence(args.source, args.seqid)
    if not 1 <= args.start <= args.end <= len(sequence):
        fail('{}:{}-{} lies outside {} ({} nt)'.format(args.seqid, args.start, args.end, args.seqid, len(sequence)))
    unit = sequence[args.start - 1:args.end]
    if args.strand == '-':
        unit = unit.translate(COMPLEMENT)[::-1]
    digest = hashlib.sha256(unit.encode()).hexdigest()
    if digest != args.sha256:
        fail('{}:{}-{}({}) has SHA-256 {}, expected {}: another record version or genome?'.format(
            args.seqid, args.start, args.end, args.strand, digest, args.sha256))
    parts = parse_parts(args.parts, len(unit))

    with open(args.out_fasta, 'w') as out:
        out.write('>{}\n'.format(args.name) + ''.join(unit[i:i + 60] + '\n' for i in range(0, len(unit), 60)))
    with open(args.out_gtf, 'w') as out:
        for part, start, end in parts:
            gene = '45S-' + part
            out.write('\t'.join([args.name, 'gcfdb', 'exon', str(start), str(end), '.', '+', '.',
                                 'gene_id "{0}"; transcript_id "{0}"; gene_name "{0}"; gene_biotype "rRNA"; '
                                 'compartment "nuclear"; source "{1}";'.format(gene, args.label)]) + '\n')
    print('{}: {} nt from {}:{}-{}({}), {} parts'.format(args.name, len(unit), args.seqid, args.start, args.end,
                                                          args.strand, len(parts)))


if __name__ == '__main__':
    main()
