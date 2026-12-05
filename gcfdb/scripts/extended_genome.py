#!/usr/bin/env python
"""A genome extended for small RNA (#585): the rDNA copies masked, one annotated 45S unit and the mature tRNAs added.

FASTA (--out-fasta): the genome (--genome) with the mask's spans (--mask, BED) replaced by N, lines keeping their
lengths, then, 60 bases a line:
- the 45S unit (--unit-fasta), as it is;
- every distinct mature nuclear tRNA (--mature: GtRNAdb's mature sequences of the genome's genes, introns removed)
  with CCA added. Genes with the same mature sequence share one sequence, named after the first of them in natural
  name order with `_CCA` added (`tRNA-Ala-AGC-2-1_CCA`): GtRNAdb's names do not follow the mature sequences (two
  transcript numbers with one sequence, one with two);
- every mitochondrial tRNA gene of the GTF (gene_biotype Mt_tRNA), cut from the genome (reverse-complemented on the
  minus strand) with CCA added, named after its gene_name with `_CCA` added.

GTF (--out-gtf): the genome's GTF (--gtf) unchanged, then, in Ensembl's gene/transcript/exon layout with source
`gcfdb` (one transcript per gene, `<gene_id>.t1`):
- GtRNAdb's genomic tRNA genes (--trna-bed, BED12 on the genome's sequence names; Ensembl's GTF has no nuclear tRNA
  genes), biotype tRNA, introns as gaps between exons, `mature_sequence` naming the added sequence of their mature
  tRNA;
- the unit's parts (--unit-gtf, exon rows), biotype rRNA;
- the added tRNA sequences, one gene over the whole sequence, CCA included: biotype tRNA with `members` (the genes
  sharing the sequence), or Mt_tRNA with `ensembl_gene_id` (a gene_id of its own, so that counting by gene does not
  add the genomic gene's reads to it).

Added rows carry `compartment` (nuclear or mitochondrial) and `source` (--trna-source, --mt-source, the unit's own);
nuclear tRNA rows also `isotype` and `anticodon`, from GtRNAdb's names.

Stops: an added sequence named like a genome sequence or another added one; genes of different isotype or anticodon
sharing a mature sequence; a GtRNAdb name that does not read tRNA-<isotype>-<anticodon>-<n>-<m>; a mature sequence
with other letters than ACGT; a mask span, tRNA gene or Mt_tRNA gene on a sequence the genome lacks or beyond its end;
a GTF without Mt_tRNA genes. Outputs appear under their names only when complete.

Usage: extended_genome.py --genome FA[.gz] --gtf GTF --mask BED --unit-fasta FA --unit-gtf GTF --mature FA
                          --trna-bed BED --trna-source TEXT --mt-source TEXT --out-fasta FA --out-gtf GTF
"""
import argparse
import collections
import gzip
import os
import re
import sys

NAME = re.compile(r'^tRNA-([A-Za-z]+)-([ACGT]{3})-(\d+)-(\d+)$')
CCA = 'CCA'
SUFFIX = '_CCA'
WIDTH = 60
COMPLEMENT = str.maketrans('ACGTRYKMSWBDHVN', 'TGCAYRMKSWVHDBN')


def fail(message):
    sys.exit('extended_genome.py: ' + message)


def natural(name):
    return [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', name)]


def read_fasta(path):
    """[(name, upper-case sequence)]"""
    records = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                records.append([line[1:].split()[0], []])
            elif records:
                records[-1][1].append(line.strip())
            elif line.strip():
                fail('{}: sequence before the first header'.format(path))
    return [(name, ''.join(chunks).upper()) for name, chunks in records]


def trna_name(name, path):
    m = NAME.match(name)
    if not m:
        fail('{}: {} is not a GtRNAdb name tRNA-<isotype>-<anticodon>-<n>-<m>'.format(path, name))
    return m.group(1), m.group(2)


def nuclear_trnas(path):
    """[dict] of the distinct mature tRNAs with CCA, in natural name order, and {gene: added sequence name}."""
    shared = collections.defaultdict(list)
    for name, sequence in read_fasta(path):
        trna_name(name, path)
        if set(sequence) - set('ACGT'):
            fail('{}: {} has other letters than ACGT'.format(path, name))
        shared[sequence + CCA].append(name)
    if not shared:
        fail('{}: no tRNAs'.format(path))
    trnas, added = [], {}
    for sequence, genes in shared.items():
        genes = sorted(genes, key=natural)
        kinds = sorted({trna_name(g, path) for g in genes})
        if len(kinds) > 1:
            fail('{}: genes of different isotype or anticodon share a mature sequence: {}'.format(path, ', '.join(genes)))
        name = genes[0] + SUFFIX
        trnas.append({'name': name, 'sequence': sequence, 'isotype': kinds[0][0], 'anticodon': kinds[0][1],
                      'members': genes})
        added.update((g, name) for g in genes)
    return sorted(trnas, key=lambda t: natural(t['name'])), added


def attributes(text):
    return dict(re.findall(r'(\S+) "([^"]*)"', text))


def mt_genes(path):
    """[dict] of the GTF's Mt_tRNA genes, in file order."""
    genes = []
    with open(path) as fh:
        for line in fh:
            f = line.split('\t')
            if len(f) < 9 or f[2] != 'gene' or 'gene_biotype "Mt_tRNA"' not in f[8]:
                continue
            a = attributes(f[8])
            if not a.get('gene_name') or not a.get('gene_id'):
                fail('{}: an Mt_tRNA gene at {}:{}-{} has no gene_id or gene_name'.format(path, f[0], f[3], f[4]))
            genes.append({'sequence': f[0], 'start': int(f[3]), 'end': int(f[4]), 'strand': f[6],
                          'gene_id': a['gene_id'], 'gene_name': a['gene_name']})
    if not genes:
        fail('{}: no Mt_tRNA genes; the mitochondrial tRNAs come from them'.format(path))
    return genes


def read_mask(path):
    """{sequence: [(start, end)]} sorted, 0-based half-open."""
    spans = collections.defaultdict(list)
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 3 or not f[1].isdigit() or not f[2].isdigit() or int(f[1]) >= int(f[2]):
                fail('{}:{}: not a BED interval'.format(path, n))
            spans[f[0]].append((int(f[1]), int(f[2])))
    return {s: sorted(v) for s, v in spans.items()}


def write_masked_genome(path, mask, keep, out):
    """Copy the genome with the mask's spans replaced by N; {name: length} of its sequences and {name: sequence} of
    those in `keep` (unmasked)."""
    lengths, kept = {}, {}
    spans, position, name = [], 0, None
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    lengths[name] = position
                name = line[1:].split()[0]
                if name in lengths:
                    fail('{}: {} is named twice'.format(path, name))
                spans, position = list(mask.get(name, ())), 0
                if name in keep:
                    kept[name] = []
                out.write(line)
                continue
            sequence = line.rstrip('\n')
            if name in kept:
                kept[name].append(sequence.upper())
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
            out.write(sequence + '\n')
            position = end
    if name is not None:
        lengths[name] = position
    return lengths, {n: ''.join(chunks) for n, chunks in kept.items()}


def check_on_genome(what, sequence, start, end, lengths):
    """1-based closed `start`-`end` on `sequence`."""
    if sequence not in lengths:
        fail('{} lies on {}, which the genome lacks'.format(what, sequence))
    if start < 1 or end > lengths[sequence]:
        fail('{} lies at {}:{}-{}, beyond the end of {} ({} nt)'.format(what, sequence, start, end, sequence,
                                                                        lengths[sequence]))


def gtf_rows(sequence, strand, exons, gene_id, biotype, extra):
    """Gene, transcript and exon rows; `exons` [(start, end)] 1-based closed, in genome order. The transcript is
    `<gene_id>.t1`, as importers with one ID space for genes and transcripts need distinct IDs."""
    common = [('gene_id', gene_id), ('gene_name', gene_id), ('gene_biotype', biotype)] + extra
    transcript = [('gene_id', gene_id), ('transcript_id', gene_id + '.t1'), ('gene_name', gene_id), ('gene_biotype', biotype),
                  ('transcript_name', gene_id + '.t1'), ('transcript_biotype', biotype)] + extra

    def row(kind, start, end, pairs):
        return '\t'.join([sequence, 'gcfdb', kind, str(start), str(end), '.', strand, '.',
                          ' '.join('{} "{}";'.format(k, v) for k, v in pairs)]) + '\n'

    order = list(range(len(exons))) if strand == '+' else list(range(len(exons)))[::-1]
    rows = [row('gene', exons[0][0], exons[-1][1], common), row('transcript', exons[0][0], exons[-1][1], transcript)]
    rows += [row('exon', exons[i][0], exons[i][1], transcript + [('exon_number', str(n))]) for n, i in enumerate(order, 1)]
    return rows


def genomic_trna_rows(path, added, source, lengths):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) != 12:
                fail('{}: expected BED12: {}'.format(path, line.strip()))
            isotype, anticodon = trna_name(f[3], path)
            if f[3] not in added:
                fail('{}: {} has no mature sequence'.format(path, f[3]))
            start = int(f[1])
            sizes = [int(x) for x in f[10].rstrip(',').split(',')]
            starts = [int(x) for x in f[11].rstrip(',').split(',')]
            exons = [(start + s + 1, start + s + z) for s, z in zip(starts, sizes)]
            check_on_genome(f[3], f[0], exons[0][0], exons[-1][1], lengths)
            rows += gtf_rows(f[0], f[5], exons, f[3], 'tRNA',
                             [('compartment', 'nuclear'), ('source', source), ('isotype', isotype),
                              ('anticodon', anticodon), ('mature_sequence', added[f[3]])])
    return rows


def unit_rows(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'exon':
                fail('{}: expected exon rows: {}'.format(path, line.strip()))
            a = attributes(f[8])
            extra = [(k, a[k]) for k in ('compartment', 'source')]
            rows += gtf_rows(f[0], f[6], [(int(f[3]), int(f[4]))], a['gene_id'], a['gene_biotype'], extra)
    return rows


def write_fasta(out, name, sequence):
    out.write('>{}\n'.format(name) + ''.join(sequence[i:i + WIDTH] + '\n' for i in range(0, len(sequence), WIDTH)))


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--genome', '--gtf', '--mask', '--unit-fasta', '--unit-gtf', '--mature', '--trna-bed',
                   '--trna-source', '--mt-source', '--out-fasta', '--out-gtf'):
        parser.add_argument(option, required=True)
    args = parser.parse_args()

    trnas, added = nuclear_trnas(args.mature)
    mts = mt_genes(args.gtf)
    unit = read_fasta(args.unit_fasta)
    mask = read_mask(args.mask)
    with open(args.out_fasta + '.part', 'w') as out:
        lengths, kept = write_masked_genome(args.genome, mask, {g['sequence'] for g in mts}, out)
        for sequence, spans in mask.items():
            check_on_genome('the mask span {}-{}'.format(spans[-1][0] + 1, spans[-1][1]), sequence, 1,
                            max(e for _, e in spans), lengths)
        for g in mts:
            check_on_genome(g['gene_name'], g['sequence'], g['start'], g['end'], lengths)
            piece = kept[g['sequence']][g['start'] - 1:g['end']]
            g['name'], g['seq'] = g['gene_name'] + SUFFIX, (piece if g['strand'] == '+' else revcomp(piece)) + CCA
        names = [n for n, _ in unit] + [t['name'] for t in trnas] + [g['name'] for g in mts]
        clash = sorted(n for n in set(names) if n in lengths or names.count(n) > 1)
        if clash:
            fail('added sequences named like a genome sequence or another added one: {}'.format(', '.join(clash)))
        for name, sequence in unit:
            write_fasta(out, name, sequence)
        for t in trnas:
            write_fasta(out, t['name'], t['sequence'])
        for g in mts:
            write_fasta(out, g['name'], g['seq'])

    with open(args.out_gtf + '.part', 'w') as out:
        with open(args.gtf) as fh:
            for line in fh:
                out.write(line)
        out.writelines(genomic_trna_rows(args.trna_bed, added, args.trna_source, lengths))
        out.writelines(unit_rows(args.unit_gtf))
        for t in trnas:
            out.writelines(gtf_rows(t['name'], '+', [(1, len(t['sequence']))], t['name'], 'tRNA',
                                    [('compartment', 'nuclear'), ('source', args.trna_source), ('isotype', t['isotype']),
                                     ('anticodon', t['anticodon']), ('members', ','.join(t['members']))]))
        for g in mts:
            out.writelines(gtf_rows(g['name'], '+', [(1, len(g['seq']))], g['name'], 'Mt_tRNA',
                                    [('compartment', 'mitochondrial'), ('source', args.mt_source),
                                     ('ensembl_gene_id', g['gene_id'])]))
    os.replace(args.out_fasta + '.part', args.out_fasta)
    os.replace(args.out_gtf + '.part', args.out_gtf)
    print('genome: {} sequences, {} bases masked on {} of them'.format(
        len(lengths), sum(e - s for v in mask.values() for s, e in v), len(mask)))
    print('added: {} unit sequence(s), {} nuclear tRNAs from {} genes, {} mitochondrial tRNAs'.format(
        len(unit), len(trnas), len(added), len(mts)))


if __name__ == '__main__':
    main()
