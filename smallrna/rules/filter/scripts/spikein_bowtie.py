#!/usr/bin/env python
"""Per-spike-in read counts of the bowtie spike-in route (filter.spikein.quantifier: bowtie, #336).

    spikein_bowtie.py dna PROJECT.fa > custom1.fa
        A project's spike-in FASTA with its sequences in upper-case DNA (U to T), headers unchanged: the copy every
        route (bowtie, UNITAS) uses, so an RNA-letter FASTA gives the same spike-ins everywhere.
    spikein_bowtie.py fasta SET.fa [SET.fa ...] > spikein.fa
        The configured sets as one bowtie reference: names cut at the first whitespace, sequences in upper case DNA
        (U to T). Fails on a name used twice, within or across sets.
    spikein_bowtie.py counts --fasta spikein.fa --hits SAMPLE.hits --log SAMPLE.log [--lengths lengths/SAMPLE.tsv] > SAMPLE.tsv
        One table per sample: every spike-in of the reference in its order, with the reads matching it (0 if none),
        then `__ambiguous`, reads matching more than one spike-in. HITS is bowtie's default output with -a (every
        alignment; -k would cap alignment positions, not distinct spike-ins): one line per alignment (read name,
        strand, reference name, ...). Reads are told apart by name, so the table must add up to the reads bowtie's
        LOG reports with an alignment; it stops otherwise (e.g. a FASTQ that repeats a read name, #647 review). A
        sample bowtie did not run on (no reads, #637) has a log reporting 0 reads processed.
        --lengths (#666): the same reads by their length (length, reads; lengths with reads, ascending), each read once,
        at the length of its sequence in HITS; they add up to the table.
    spikein_bowtie.py lengths lengths/SAMPLE.tsv [lengths/SAMPLE.tsv ...] > spikein_lengths.tsv
        The samples' spike-in reads by length (named by the file name without .tsv) as the spike-in row of the
        MuData writer's length input (#666, as unitas_ncrna.py --lengths): sample, kind (`class`), row (`spike-in`),
        length, reads.
    spikein_bowtie.py matrix SAMPLE.tsv [SAMPLE.tsv ...] > spikein_counts.tsv
        The per-sample tables side by side, one column per sample (named by the file name without .tsv); fails when
        the tables do not list the same spike-ins.
"""
import argparse
import collections
import os
from pathlib import Path
import sys

AMBIGUOUS = '__ambiguous'
SPIKEIN_ROW = 'spike-in'  # the spike-in class row of the routes' totals (unitas_ncrna.SPIKEIN)
LENGTH_COLUMNS = ['sample', 'kind', 'row', 'length', 'reads']  # unitas_ncrna.LENGTH_COLUMNS


def read_fasta(path):
    """[(name, sequence)] of a FASTA file; the name is the header up to the first whitespace."""
    records = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                records.append([line[1:].split()[0], ''])
            elif line:
                records[-1][1] += line
    return [tuple(record) for record in records]


def dna(path):
    """The FASTA text with sequence lines in upper-case DNA; headers and line layout unchanged."""
    with open(path) as fh:
        return ''.join(line if line.startswith('>') else line.upper().replace('U', 'T') for line in fh)


def combine(paths):
    records, seen = [], {}
    for path in paths:
        for name, sequence in read_fasta(path):
            if name in seen:
                raise ValueError('spike-in {!r} is in both {} and {}'.format(name, seen[name], path) if seen[name] != path
                                 else 'spike-in {!r} is listed twice in {}'.format(name, path))
            seen[name] = path
            records.append((name, sequence.upper().replace('U', 'T')))
    return records


def alignments(hits):
    """({read: {spike-in}}, {read: length}) of bowtie's default output (read name, strand, reference name, offset, read
    sequence, ...); a read's length is that of its sequence."""
    targets, lengths = collections.defaultdict(set), {}
    for line in hits:
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 5 or fields[1] != '+':
            raise ValueError('not a forward-strand bowtie alignment line: {!r}'.format(line))
        targets[fields[0]].add(fields[2])
        if lengths.setdefault(fields[0], len(fields[4])) != len(fields[4]):
            raise ValueError('read {} has sequences of two lengths'.format(fields[0]))
    return targets, lengths


def count(names, hits):
    """Reads per spike-in from bowtie's default output; a read matching several spike-ins counts as ambiguous."""
    return tally(names, alignments(hits)[0])


def tally(names, targets):
    counts = collections.Counter()
    for read, spikeins in targets.items():
        if len(spikeins) > 1:
            counts[AMBIGUOUS] += 1
            continue
        name = next(iter(spikeins))
        if name not in names:
            raise ValueError('read {} matches {!r}, which is not in the spike-in reference'.format(read, name))
        counts[name] += 1
    return [(name, counts[name]) for name in list(names) + [AMBIGUOUS]]


def length_counts(lengths):
    """[(length, reads)] of {read: length}, ascending."""
    return sorted(collections.Counter(lengths.values()).items())


def read_lengths(path):
    with open(path) as fh:
        if fh.readline().rstrip('\n').split('\t') != ['length', 'reads']:
            raise ValueError('{}: not a spike-in length table'.format(path))
        return [(int(length), int(reads)) for length, reads in (line.rstrip('\n').split('\t') for line in fh)]


def length_table(paths):
    """The samples' length tables (named by file name without .tsv) as rows of LENGTH_COLUMNS."""
    lines = ['\t'.join(LENGTH_COLUMNS)]
    seen = set()
    for path in paths:
        name = Path(path).name
        if not name.endswith('.tsv'):
            raise ValueError('{}: a length table is named <sample>.tsv'.format(path))
        sample = name[:-len('.tsv')]
        if sample in seen:
            raise ValueError('sample {} twice'.format(sample))
        seen.add(sample)
        lines += ['\t'.join([sample, 'class', SPIKEIN_ROW, str(length), str(reads)]) for length, reads in read_lengths(path) if reads]
    return '\n'.join(lines) + '\n'


def aligned_reads(path):
    """The reads bowtie reports with at least one alignment, from its log; 0 for a sample without reads, where the
    rule did not run bowtie and the log says 0 reads processed (#637)."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    for line in lines:
        if line.startswith('# reads with at least one reported alignment:'):
            return int(line.split(':', 1)[1].split()[0])
    if '# reads processed: 0' in lines:
        return 0
    raise ValueError('{}: not a bowtie log (no line with the reads that have an alignment)'.format(path))


def read_table(path):
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        if header != ['spikein', 'count']:
            raise ValueError('{}: not a spike-in count table'.format(path))
        return [(name, int(value)) for name, value in (line.rstrip('\n').split('\t') for line in fh)]


def matrix(paths):
    tables = {Path(p).name[:-len('.tsv')] if p.endswith('.tsv') else Path(p).name: read_table(p) for p in paths}
    rows = [name for name, _ in next(iter(tables.values()))]
    for sample, table in tables.items():
        if [name for name, _ in table] != rows:
            raise ValueError('{}: its spike-ins differ from the other samples\''.format(sample))
    lines = ['\t'.join(['spikein'] + list(tables))]
    for i, name in enumerate(rows):
        lines.append('\t'.join([name] + [str(table[i][1]) for table in tables.values()]))
    return '\n'.join(lines) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('dna').add_argument('fasta')
    sub.add_parser('fasta').add_argument('fasta', nargs='+')
    counts_parser = sub.add_parser('counts')
    counts_parser.add_argument('--fasta', required=True)
    counts_parser.add_argument('--hits', required=True)
    counts_parser.add_argument('--log', required=True, help="bowtie's log, for the reads it reports with an alignment")
    counts_parser.add_argument('--lengths', help='the same reads by length (#666)')
    sub.add_parser('matrix').add_argument('tables', nargs='+')
    sub.add_parser('lengths').add_argument('tables', nargs='+')
    args = parser.parse_args()
    try:
        if args.command == 'dna':
            sys.stdout.write(dna(args.fasta))
        elif args.command == 'fasta':
            sys.stdout.write(''.join('>{}\n{}\n'.format(name, sequence) for name, sequence in combine(args.fasta)))
        elif args.command == 'counts':
            names = [name for name, _ in read_fasta(args.fasta)]
            with open(args.hits) as fh:
                targets, lengths = alignments(fh)
            rows = tally(names, targets)
            counted, aligned = sum(n for _, n in rows), aligned_reads(args.log)
            if counted != aligned:
                raise ValueError('{}: {} reads counted, but bowtie reports {} with an alignment ({}); does the FASTQ repeat '
                                 'a read name?'.format(args.hits, counted, aligned, args.log))
            if args.lengths:
                with open(args.lengths + '.tmp', 'w') as out:
                    out.write('length\treads\n' + ''.join('{}\t{}\n'.format(length, n) for length, n in length_counts(lengths)))
                os.replace(args.lengths + '.tmp', args.lengths)
            sys.stdout.write('spikein\tcount\n' + ''.join('{}\t{}\n'.format(name, n) for name, n in rows))
        elif args.command == 'lengths':
            sys.stdout.write(length_table(args.tables))
        else:
            sys.stdout.write(matrix(args.tables))
    except (OSError, ValueError, IndexError) as error:
        sys.exit('spikein_bowtie.py: {}'.format(error))


if __name__ == '__main__':
    main()
