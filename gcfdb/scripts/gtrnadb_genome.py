#!/usr/bin/env python
"""GtRNAdb's high-confidence tRNA genes on a genome, checked base by base (#585).

GtRNAdb names sequences as UCSC does; UCSC's alias table for the assembly, whose every column names the same sequence,
gives the genome's name for each. For every gene of the set's high-confidence FASTA (`<set>-tRNAs.fa`):

- its sequence lies on a sequence the genome has, under exactly one name;
- the genome's sequence at the header's coordinates equals the gene's (introns included);
- the set's BED has one row for it, with those coordinates (the BED also lists the low-confidence and tRX predictions,
  which are left out);
- the genome's sequence over that row's blocks equals the gene's mature sequence (`<set>-mature-tRNAs.fa`, introns
  removed, read as DNA).

Anything else stops the build: a set on another assembly than the genome's differs at almost every gene. The genome
is read once, one sequence at a time, so no index is needed.

Writes:
- `--out-bed`: the genes as BED12 on the genome's sequence names, in genome order: GtRNAdb's name without the species
  prefix, its score, introns as gaps between blocks;
- `--out-mature`: their mature sequences in DNA letters, in the same order (no CCA: a consumer adds it);
- `--record`: key/value rows: the set, the genome, the sources (from the download's `sources.tsv`: URL, SHA-256,
  retrieval time) and counts.

Usage: gtrnadb_genome.py --set SET --genes FA --mature FA --bed BED --alias TXT --sources TSV --genome FA[.gz]
                         --out-bed BED --out-mature FA --record TSV
"""
import argparse
import collections
import csv
import gzip
import re
import sys

# `>Homo_sapiens_tRNA-Ala-AGC-1-1 (tRNAscan-SE ID: chr6.trna116) Ala (AGC) 72 bp Sc: 84.9 chr6:28795964-28796035 (-)`;
# the mature FASTA's headers read `... 72 bp mature sequence Sc: ...`.
HEADER = re.compile(r'^>(?:[A-Z][a-z]+_[a-z]+_)?(\S+) .* (\S+):(\d+)-(\d+) \(([+-])\)\s*$')
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
SOURCES = ('archive', 'alias')


def fail(message):
    sys.exit('gtrnadb_genome.py: ' + message)


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def examples(names):
    return ', '.join(sorted(names)[:5]) + (', ...' if len(names) > 5 else '')


def read_fasta(path):
    """[(header line, upper-case sequence)]"""
    records = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                records.append([line.rstrip('\n'), []])
            elif records:
                records[-1][1].append(line.strip())
            elif line.strip():
                fail('{}: sequence before the first header'.format(path))
    return [(header, ''.join(chunks).upper()) for header, chunks in records]


def read_set(path):
    """{name: (UCSC sequence, start (1-based), end, strand, sequence)} from a GtRNAdb FASTA."""
    records = {}
    for header, sequence in read_fasta(path):
        m = HEADER.match(header)
        if not m:
            fail('{}: unexpected header {}'.format(path, header))
        name, seqid, start, end, strand = m.group(1), m.group(2), int(m.group(3)), int(m.group(4)), m.group(5)
        if name in records:
            fail('{}: {} is named twice'.format(path, name))
        records[name] = (seqid, start, end, strand, sequence)
    if not records:
        fail('{}: no tRNA genes'.format(path))
    return records


def read_bed(path, genes):
    """{gene name: its BED12 row} for the high-confidence genes, and the number of other rows."""
    rows, others = {}, 0
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            row = line.rstrip('\n').split('\t')
            if len(row) != 12:
                fail('{}: expected 12 columns, got {}: {}'.format(path, len(row), line.strip()))
            if row[3] not in genes:
                others += 1
            elif row[3] in rows:
                fail('{}: {} has two rows'.format(path, row[3]))
            else:
                rows[row[3]] = row
    missing = sorted(set(genes) - set(rows))
    if missing:
        fail('{}: {} high-confidence genes have no row: {}'.format(path, len(missing), examples(missing)))
    moved = [n for n, (seqid, start, end, strand, _) in genes.items()
             if (rows[n][0], int(rows[n][1]) + 1, int(rows[n][2]), rows[n][5]) != (seqid, start, end, strand)]
    if moved:
        fail('{}: {} genes have other coordinates than in their FASTA headers: {}'.format(path, len(moved), examples(moved)))
    return rows, others


def read_alias(path):
    """{name: [index of the row naming it]} and the rows of a UCSC chromAlias table; a name in two rows stops (UCSC's
    tables have none), so a genome name can never stand for two UCSC sequences."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            rows.append([name for name in line.rstrip('\n').split('\t') if name])
    if not rows:
        fail('{}: no rows'.format(path))
    index = collections.defaultdict(list)
    for i, row in enumerate(rows):
        for name in set(row):
            index[name].append(i)
    twice = sorted(name for name, found in index.items() if len(found) > 1)
    if twice:
        fail('{}: {} names are in several rows: {}'.format(path, len(twice), examples(twice)))
    return index, rows


def blocks(row):
    """[(start, end)] 0-based, end exclusive, of a BED12 row's blocks: positive, in order, not overlapping, the first
    starting at the row's start and the last ending at its end, as BED12 requires."""
    start, end = int(row[1]), int(row[2])
    sizes = [int(x) for x in row[10].rstrip(',').split(',')]
    starts = [int(x) for x in row[11].rstrip(',').split(',')]
    if len(sizes) != int(row[9]) or len(starts) != int(row[9]):
        fail('BED row of {}: {} blocks, but {} sizes and {} starts'.format(row[3], row[9], len(sizes), len(starts)))
    spans = [(start + s, start + s + z) for s, z in zip(starts, sizes)]
    if (not spans or spans[0][0] != start or spans[-1][1] != end or any(e <= s for s, e in spans)
            or any(spans[i][1] > spans[i + 1][0] for i in range(len(spans) - 1))):
        fail('BED row of {}: blocks {} do not tile {}-{} in order'.format(row[3], spans, start, end))
    return spans


def genome_pieces(path, genes, rows, alias):
    """{gene: (genome sequence name, its sequence over the gene's span, over its BED blocks)} and the genome's names
    of the genes' sequences in file order, reading the genome once."""
    index, alias_rows = alias
    wanted = collections.defaultdict(list)
    for name, (seqid, *_) in genes.items():
        wanted[seqid].append(name)
    mapped, pieces = collections.defaultdict(list), {}

    def take(seqid, ucsc, chunks):
        if ucsc is None:
            return
        mapped[ucsc].append(seqid)
        sequence = ''.join(chunks).upper()
        for name in wanted[ucsc]:
            _, start, end, strand, _ = genes[name]
            if end > len(sequence):
                fail('{} lies at {}:{}-{}, beyond the end of {} ({} nt)'.format(name, seqid, start, end, seqid, len(sequence)))
            span = sequence[start - 1:end]
            exons = ''.join(sequence[s:e] for s, e in blocks(rows[name]))
            pieces[name] = (seqid, span, exons) if strand == '+' else (seqid, revcomp(span), revcomp(exons))

    seqid = ucsc = chunks = None
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                take(seqid, ucsc, chunks)
                seqid = line[1:].split()[0]
                names = {n for i in index.get(seqid, ()) for n in alias_rows[i]} | {seqid}
                hits = sorted(names & set(wanted))
                if len(hits) > 1:
                    fail('genome sequence {} is {} in the alias table'.format(seqid, ' and '.join(hits)))
                ucsc = hits[0] if hits else None
                chunks = [] if ucsc else None
            elif chunks is not None:
                chunks.append(line.strip())
    take(seqid, ucsc, chunks)
    unmapped = sorted(set(wanted) - set(mapped))
    if unmapped:
        fail('the genome has no sequence for {} UCSC sequences with tRNA genes (not in the alias table, or another '
             'assembly?): {}'.format(len(unmapped), ', '.join(unmapped)))
    several = {u: g for u, g in mapped.items() if len(g) > 1}
    if several:
        fail('UCSC sequences with tRNA genes named by several genome sequences: {}'.format(
            '; '.join('{}: {}'.format(u, ', '.join(g)) for u, g in sorted(several.items()))))
    order = [g[0] for g in mapped.values()]
    return pieces, order


def read_sources(path):
    with open(path) as fh:
        sources = {row['source']: row for row in csv.DictReader(fh, delimiter='\t')}
    missing = [s for s in SOURCES if s not in sources]
    if missing:
        fail('{}: no row for {}'.format(path, ', '.join(missing)))
    return sources


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--set', '--genes', '--mature', '--bed', '--alias', '--sources', '--genome', '--out-bed',
                   '--out-mature', '--record'):
        parser.add_argument(option, required=True)
    args = parser.parse_args()

    genes = read_set(args.genes)
    mature = {name: record[4].replace('U', 'T') for name, record in read_set(args.mature).items()}
    if set(mature) != set(genes):
        fail('{} and {} name different tRNAs: {}'.format(args.genes, args.mature, examples(set(mature) ^ set(genes))))
    rows, others = read_bed(args.bed, genes)
    sources = read_sources(args.sources)
    pieces, order = genome_pieces(args.genome, genes, rows, read_alias(args.alias))

    differ = [n for n in genes if pieces[n][1] != genes[n][4]]
    if differ:
        fail('{} of {} GtRNAdb tRNA genes differ from the genome (another assembly?): {}'.format(
            len(differ), len(genes), examples(differ)))
    spliced = [n for n in genes if pieces[n][2] != mature[n]]
    if spliced:
        fail('the mature sequences of {} of {} genes differ from the genome over their BED blocks: {}'.format(
            len(spliced), len(genes), examples(spliced)))

    rank = {seqid: i for i, seqid in enumerate(order)}
    names = sorted(genes, key=lambda n: (rank[pieces[n][0]], int(rows[n][1]), int(rows[n][2]), n))
    with open(args.out_bed, 'w') as out:
        for n in names:
            out.write('\t'.join([pieces[n][0]] + rows[n][1:]) + '\n')
    with open(args.out_mature, 'w') as out:
        for n in names:
            out.write('>{}\n{}\n'.format(n, mature[n]))
    record = [('set', args.set), ('genome', args.genome)]
    for source in SOURCES:
        record += [('{}_{}'.format(source, key), sources[source][key]) for key in ('url', 'sha256', 'retrieved')]
    record += [('genes', len(genes)), ('genes_with_introns', sum(int(rows[n][9]) > 1 for n in genes)),
               ('genome_sequences', len(order)), ('mature_distinct', len(set(mature.values()))),
               ('bed_rows_left_out', others)]
    with open(args.record, 'w') as out:
        out.write('key\tvalue\n' + ''.join('{}\t{}\n'.format(k, v) for k, v in record))
    print('{}: {} tRNA genes on {} genome sequences checked'.format(args.set, len(genes), len(order)))


if __name__ == '__main__':
    main()
