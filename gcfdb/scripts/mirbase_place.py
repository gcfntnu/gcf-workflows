#!/usr/bin/env python
"""Place one species' miRBase hairpins on a genome by sequence, and their mature miRNAs by position in the hairpin
(#587): the miRBase annotation on a genome of another assembly than miRBase's own GFF3 (rat: miRBase 23.1 on
Rnor_6.0, smallrna's genome mRatBN7.2).

Hairpins. Bowtie 1 (`-f -v 2 -a --best --strata`) gives every full-length, ungapped locus of a hairpin in its best
class: exact, else with 1 mismatch, else with 2. Every locus is written, in genome order, with miRBase's IDs for
further rows (22.1): a hairpin's further loci <accession>_2, _3, ...; a mature accession's rows, over the file in
genome order, <accession>, <accession>_1, _2, ... (so also a mature shared by several hairpins); Alias and
Derives_from the bare accessions. A hairpin placed only with mismatches is written with them
recorded (`mismatches=`); a hairpin without a locus is left out and recorded.

Mature miRNAs. A mature's position in its hairpin comes from gcfdb's corrected GFF3 of miRBase (gcfdb/mirbase.db,
#429), as for the miraligner database (miraligner_db.positions: the GFF offset, else the nearest occurrence of its
sequence). A mature that function leaves out, as its sequence is in the hairpin neither at the GFF offset nor
elsewhere (the corrections' placement-only rows: a paralog's mature, 1 nt off), keeps the GFF offset when that lies
in the hairpin with the mature's length, else stops; the record lists it (mature_differs). A hairpin without rows there (miRBase 23.1: 10 rat hairpins without a locus on Rnor_6.0) gets the mature
miRNAs named after it (rno-mir-30b: rno-miR-30b-5p and -3p; also the name without a trailing -<n>) that occur once in
its sequence; one that occurs twice, or not at all, stops. Each mature row is written at every locus of its hairpin.

Checks that stop the build:
- the genome at every placed hairpin, on its strand, equals the hairpin sequence except at exactly the mismatches
  Bowtie reports, and the genome at every mature row equals the genome at the mature's position in the placed hairpin
  (the coordinates). A mature row of a mismatch locus can therefore differ from miRBase's sequence at those
  mismatches; the record lists such matures (mature_mismatches);
- chain check: a hairpin with exactly one locus in the corrected GFF3 has that locus lifted by the UCSC chain from
  miRBase's assembly to the genome's (both ends in one chain, length kept). A lifted locus that is not one of the
  hairpin's placed loci is recorded with its differences from the hairpin ('lifted elsewhere', e.g. an identical
  paralog whose own copy diverged in the new assembly; 'lifted, hairpin not placed'), and stops the build when it
  holds the hairpin with no more mismatches than the placed loci, as Bowtie then missed it. A locus the chain does not
  lift cleanly is recorded, not checked;
- a UCSC sequence name of a lifted locus must map to exactly one sequence of the genome through the UCSC alias table.

Writes the GFF3 (miRBase's layout: miRNA_primary_transcript and miRNA rows; `# microRNAs: miRBase v<release>` with a
`# genome-build-id` of the genome and a `# placement` line) and a TSV record, one row per hairpin: its class
(exact, several, mismatch, not found), loci, mismatches, mature miRNAs and where their positions came from, the
matures at a GFF offset that differs from them and those covering a locus's mismatch, the chain check, and a lifted
locus that is not placed with its number of differences. A summary is printed.

Usage: mirbase_place.py --species CODE --hairpins FASTA --matures FASTA --gff GFF3 --hits BOWTIE --genome FASTA
                        --chain CHAIN.gz --alias TSV --assembly NAME --release LABEL --output GFF3 --record TSV
"""
import argparse
import collections
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from miraligner_db import positions, read_fasta, read_gff  # noqa: E402  (the same mature positions as the miraligner database)

COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def fail(message):
    sys.exit('mirbase_place.py: ' + message)


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def read_hits(path):
    """{hairpin name: [(seqid, start, end, strand, {offset: (base, base)})]} from Bowtie 1's default output; start
    and end are 1-based, inclusive. Mismatch offsets are 0-based from the hairpin's 5' end on either strand (Bowtie
    1.1.2; its bases are given on the reference's forward strand, and only the offsets are used)."""
    hits = collections.defaultdict(list)
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 7:
                fail('{}:{}: not Bowtie output ({} columns)'.format(path, i, len(fields)))
            # Bowtie 1 keeps the whole FASTA header as the read name; the hairpin is its first word.
            name, strand, seqid, offset, read = fields[0].split()[0], fields[1], fields[2], int(fields[3]), fields[4]
            mismatches = {}
            for item in filter(None, (fields[7] if len(fields) > 7 else '').split(',')):
                match = re.fullmatch(r'(\d+):([ACGTN])>([ACGTN])', item)
                if not match:
                    fail('{}:{}: mismatch descriptor {!r}'.format(path, i, item))
                mismatches[int(match.group(1))] = (match.group(2), match.group(3))
            hits[name].append((seqid, offset + 1, offset + len(read), strand, mismatches))
    return hits


def best_loci(loci):
    """The loci of the fewest mismatches (Bowtie's --best --strata already keeps one class), sorted and distinct."""
    fewest = min(len(m) for *_, m in loci)
    return sorted({(s, b, e, st): m for s, b, e, st, m in loci if len(m) == fewest}.items())


def read_genome(path, wanted, optional=()):
    """({(seqid, start, end, strand): sequence on that strand}, [seqids in file order]) for the wanted intervals and
    those optional ones whose sequence the genome has, reading the FASTA once, one sequence at a time; the name is the
    header's first word, as Bowtie reports it."""
    by_seqid = collections.defaultdict(set)
    for seqid, start, end, strand in list(wanted) + list(optional):
        by_seqid[seqid].add((start, end, strand))
    found, order = {}, []
    opener = gzip.open if path.endswith('.gz') else open

    def flush(seqid, chunks):
        if seqid is None or seqid not in by_seqid:
            return
        sequence = ''.join(chunks).upper()
        for start, end, strand in by_seqid[seqid]:
            if end > len(sequence):
                fail('{}:{}-{} lies outside {} ({} nt)'.format(seqid, start, end, seqid, len(sequence)))
            piece = sequence[start - 1:end]
            found[(seqid, start, end, strand)] = piece if strand == '+' else revcomp(piece)

    seqid, chunks = None, []
    with opener(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                flush(seqid, chunks)
                seqid, chunks = line[1:].split()[0], []
                order.append(seqid)
            elif seqid in by_seqid:
                chunks.append(line.strip())
    flush(seqid, chunks)
    missing = sorted({seqid for seqid, *_ in wanted} - set(order))
    if missing:
        fail('the genome has no sequence {}'.format(', '.join(missing)))
    return found, order


def read_chains(path, sources):
    """{source name: [(tStart, tEnd, qName, qSize, qStrand, [(tBlock, qBlock, size)], score)]} for the source names
    needed, from a UCSC chain file (t: the source assembly, q: the target)."""
    chains = collections.defaultdict(list)
    current = None
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            fields = line.split()
            if not fields:
                current = None
                continue
            if fields[0] == 'chain':
                score, t_name, t_start, q_name, q_size, q_strand, q_start = (
                    int(fields[1]), fields[2], int(fields[5]), fields[7], int(fields[8]), fields[9], int(fields[10]))
                if fields[4] != '+':
                    fail('{}: chain {} is on the source minus strand'.format(path, fields[12]))
                current = None
                if t_name in sources:
                    current = [t_start, int(fields[6]), q_name, q_size, q_strand, [], score]
                    chains[t_name].append(current)
                    cursor = [t_start, q_start]
                continue
            if current is None:
                continue
            size = int(fields[0])
            current[5].append((cursor[0], cursor[1], size))
            if len(fields) == 3:
                cursor[0] += size + int(fields[1])
                cursor[1] += size + int(fields[2])
    return chains


def lift(chains, seqid, start, end, strand):
    """(target name, start, end, strand) of the 1-based interval, when both ends lie in ungapped blocks of one chain
    and the lifted interval keeps its length; the highest-scoring such chain. None otherwise."""
    best = None
    for t_start, t_end, q_name, q_size, q_strand, blocks, score in chains.get(seqid, ()):
        if not (t_start < start and end <= t_end):
            continue
        ends = []
        for position in (start - 1, end - 1):  # 0-based
            for t_block, q_block, size in blocks:
                if t_block <= position < t_block + size:
                    ends.append(q_block + position - t_block)
                    break
        if len(ends) != 2 or ends[1] - ends[0] != end - start:
            continue
        if q_strand == '+':
            lifted = (q_name, ends[0] + 1, ends[1] + 1, strand)
        else:  # positions on the target's reverse strand
            lifted = (q_name, q_size - ends[1], q_size - ends[0], '-' if strand == '+' else '+')
        if best is None or score > best[0]:
            best = (score, lifted)
    return best[1] if best else None


def read_alias(path):
    """[set of names of one sequence] from a UCSC chromAlias table (every column names the same sequence)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            rows.append({name for name in line.rstrip('\n').split('\t') if name})
    return rows


def genome_name(alias_rows, genome_names, ucsc):
    """The genome's name for a UCSC sequence name: the one name of its alias row that the genome has."""
    rows = [row for row in alias_rows if ucsc in row]
    names = {name for row in rows for name in row} & genome_names
    if len(names) != 1:
        fail('UCSC sequence {} maps to {} genome sequences through the alias table: {}'.format(
            ucsc, len(names), ', '.join(sorted(names)) or 'none'))
    return names.pop()


def matures_by_name(species, hairpin, sequence, mature_seqs):
    """{mature name: (start, end)} for a hairpin without GFF rows: mature miRNAs named after it that occur in its
    sequence, each exactly once (else stop)."""
    stem = re.sub(r'^{}-(mir|let)-'.format(re.escape(species)), '', hairpin)
    stems = {stem, re.sub(r'-\d+$', '', stem)}
    found = {}
    for header, seq in mature_seqs.values():
        name = header[1:].split()[0]
        own = re.sub(r'^{}-(miR|let)-'.format(re.escape(species)), '', name)
        if own == name or re.sub(r'-[35]p$', '', own) not in stems:
            continue
        hits = [m.start() + 1 for m in re.finditer('(?={})'.format(re.escape(seq)), sequence)]
        if len(hits) != 1:
            fail('mature miRNA {} occurs {} times in hairpin {}, which has no GFF rows'.format(name, len(hits), hairpin))
        found[name] = (hits[0], hits[0] + len(seq) - 1)
    return found


def gff_offsets(species, hairpin_seqs, mature_seqs, gff_hairpins, gff_matures, in_hairpin):
    """{hairpin: [mature]} for the GFF mature rows that miraligner_db.positions left out, added to in_hairpin at their
    offset in the hairpin's containing locus (stop when none contains the row, or the offset leaves the hairpin or has
    another length than the mature)."""
    differs = collections.defaultdict(list)
    for name, mature_id, chrom, start, end, strand, parent in gff_matures:
        hairpin, loci = gff_hairpins[parent]
        if not hairpin.startswith(species + '-') or name in in_hairpin.get(hairpin, {}) or name in differs.get(hairpin, ()):
            continue
        containing = [(s, e) for c, s, e, st in loci if c == chrom and st == strand and st in '+-' and s <= start and end <= e]
        if not containing:
            fail('mature miRNA {} of hairpin {} at {}:{}-{} is in none of its GFF loci'.format(name, hairpin, chrom, start, end))
        h_start, h_end = containing[0]
        offset = (start - h_start + 1, end - h_start + 1) if strand == '+' else (h_end - end + 1, h_end - start + 1)
        if offset[1] > len(hairpin_seqs[hairpin][1]) or offset[1] - offset[0] + 1 != len(mature_seqs[mature_id][1]):
            fail('mature miRNA {} at its GFF offset {}-{} does not fit hairpin {}'.format(name, *offset, hairpin))
        in_hairpin.setdefault(hairpin, {})[name] = offset
        differs[hairpin].append(name)
    return differs


def mature_locus(hairpin_locus, position):
    seqid, start, end, strand = hairpin_locus
    if strand == '+':
        return seqid, start + position[0] - 1, start + position[1] - 1, strand
    return seqid, end - position[1] + 1, end - position[0] + 1, strand


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    for option in ('species', 'hairpins', 'matures', 'gff', 'hits', 'genome', 'chain', 'alias', 'assembly', 'release',
                   'output', 'record'):
        parser.add_argument('--' + option, required=True)
    args = parser.parse_args(argv)

    hairpin_seqs = read_fasta(args.hairpins, args.species)
    mature_seqs = read_fasta(args.matures, args.species, by_accession=True)
    gff_hairpins, gff_matures = read_gff(args.gff)
    in_hairpin, notes = positions(args.species, hairpin_seqs, mature_seqs, gff_hairpins, gff_matures)
    differs = gff_offsets(args.species, hairpin_seqs, mature_seqs, gff_hairpins, gff_matures, in_hairpin)
    accession_of = {name: header[1:].split()[1] for name, (header, _) in hairpin_seqs.items()}
    mature_accession = {header[1:].split()[0]: acc for acc, (header, _) in mature_seqs.items()}
    gff_names = {name for name, _ in gff_hairpins.values()}
    source = {}
    for hairpin in hairpin_seqs:
        if hairpin in gff_names:
            source[hairpin] = 'gff'
        else:
            in_hairpin[hairpin] = matures_by_name(args.species, hairpin, hairpin_seqs[hairpin][1], mature_seqs)
            source[hairpin] = 'name' if in_hairpin[hairpin] else 'none'

    hits = read_hits(args.hits)
    unknown = sorted(set(hits) - set(hairpin_seqs))
    if unknown:
        fail('Bowtie hits for hairpins not in the FASTA: {}'.format(', '.join(unknown[:5])))
    placed = {hairpin: best_loci(hits[hairpin]) for hairpin in hairpin_seqs if hits.get(hairpin)}

    # Chain check: the one Rnor_6.0 locus of the corrected GFF, lifted to the genome's assembly.
    single = {name: loci[0] for name, loci in gff_hairpins.values() if len(loci) == 1 and loci[0][3] in '+-'}
    chains = read_chains(args.chain, {locus[0] for locus in single.values()})
    lifted = {name: lift(chains, *locus) for name, locus in single.items()}

    wanted = [locus for loci in placed.values() for locus, _ in loci]
    wanted += [mature_locus(locus, position) for hairpin, loci in placed.items() for locus, _ in loci
               for position in in_hairpin.get(hairpin, {}).values()]
    alias_rows = read_alias(args.alias)
    # A lifted locus under each name its UCSC sequence has; the genome has one of them (genome_name checks).
    candidates = [(name,) + target[1:] for target in lifted.values() if target
                  for row in alias_rows if target[0] in row for name in row]
    genome, order = read_genome(args.genome, wanted, candidates)
    genome_names = set(order)
    rank = {seqid: i for i, seqid in enumerate(order)}

    record, rows, chain_counts = [], [], collections.Counter()
    for hairpin in sorted(hairpin_seqs):
        sequence = hairpin_seqs[hairpin][1]
        loci = sorted(placed.get(hairpin, []), key=lambda item: (rank[item[0][0]], item[0][1]))
        for locus, mismatches in loci:
            observed = genome[locus]
            differ = {i for i, (a, b) in enumerate(zip(observed, sequence)) if a != b}
            if len(observed) != len(sequence) or differ != set(mismatches):
                fail('hairpin {} at {}:{}-{} ({}): the genome differs at {}, Bowtie reports {}'.format(
                    hairpin, *locus, sorted(differ), sorted(mismatches)))
            for mature, position in in_hairpin.get(hairpin, {}).items():
                if genome[mature_locus(locus, position)] != observed[position[0] - 1:position[1]]:
                    fail('mature miRNA {} at {} of hairpin {}: the genome there is not the hairpin sequence'.format(
                        mature, position, hairpin))
        check, elsewhere = 'no single locus in the GFF3', 'NA'
        if hairpin in lifted:
            target = lifted[hairpin]
            if target is None:
                check = 'not lifted'
            else:
                target = (genome_name(alias_rows, genome_names, target[0]),) + target[1:]
                if target in [locus for locus, _ in loci]:
                    check = 'agrees'
                else:
                    check = 'lifted elsewhere' if loci else 'lifted, hairpin not placed'
                    differ = sum(a != b for a, b in zip(genome[target], sequence))
                    elsewhere = '{}:{}-{}{} ({} differences)'.format(*target, differ)
                    if loci and differ <= len(loci[0][1]):
                        fail('hairpin {}: the chain lifts its {} locus to {}, which holds the hairpin with no more mismatches '
                             'than its placed loci ({}), but Bowtie did not report it'.format(
                                 hairpin, '{}:{}-{} ({})'.format(*single[hairpin]), elsewhere,
                                 '; '.join('{}:{}-{} ({})'.format(*locus) for locus, _ in loci)))
        chain_counts[check] += 1
        n_mismatches = len(loci[0][1]) if loci else 'NA'
        kind = 'not found' if not loci else 'mismatch' if n_mismatches else 'several' if len(loci) > 1 else 'exact'
        covering = sorted({mature for _, mismatches in loci for mature, (b, e) in in_hairpin.get(hairpin, {}).items()
                           if any(b - 1 <= offset <= e - 1 for offset in mismatches)})
        record.append((hairpin, accession_of[hairpin], kind, len(loci), n_mismatches,
                       '; '.join('{}:{}-{}{}'.format(*locus) for locus, _ in loci) or 'NA',
                       len(in_hairpin.get(hairpin, {})), source[hairpin], '; '.join(differs.get(hairpin, [])) or 'NA',
                       '; '.join(covering) or 'NA', check, elsewhere))
        for n, (locus, mismatches) in enumerate(loci, 1):
            identifier = accession_of[hairpin] + ('_{}'.format(n) if n > 1 else '')
            extra = ';placement={}'.format('mismatch;mismatches={}'.format(len(mismatches)) if mismatches else 'exact')
            rows.append((locus, 0, 'miRNA_primary_transcript', identifier, 'Alias={0};Name={1}{2}'.format(
                accession_of[hairpin], hairpin, extra)))
            for mature, position in sorted(in_hairpin.get(hairpin, {}).items(), key=lambda item: item[1]):
                accession = mature_accession[mature]
                rows.append((mature_locus(locus, position), 1, 'miRNA', accession, 'Alias={0};Name={1};Derives_from={2}'.format(
                    accession, mature, accession_of[hairpin])))

    # Mature IDs as in miRBase 22.1: an accession's rows numbered over the file in genome order, the first bare.
    rows.sort(key=lambda row: (rank[row[0][0]], row[0][1], row[1], -row[0][2]))
    seen = collections.Counter()
    with open(args.output + '.tmp', 'w') as out:
        out.write('##gff-version 3\n# microRNAs:               miRBase v{}\n# genome-build-id:         {}\n'
                  '# placement:               by sequence (gcf-workflows gcfdb/scripts/mirbase_place.py, #587); '
                  "miRBase's own GFF3 is on another assembly\n".format(args.release, args.assembly))
        for (seqid, start, end, strand), _, kind, identifier, attrs in rows:
            if kind == 'miRNA':
                n, seen[identifier] = seen[identifier], seen[identifier] + 1
                identifier += '_{}'.format(n) if n else ''
            out.write('\t'.join((seqid, '.', kind, str(start), str(end), '.', strand, '.', 'ID={};{}'.format(identifier, attrs))) + '\n')
    with open(args.record + '.tmp', 'w') as out:
        out.write('hairpin\taccession\tclass\tloci\tmismatches\tplaced\tmature_mirnas\tmature_positions\tmature_differs\t'
                  'mature_mismatches\tchain_check\tlifted_locus\n')
        for row in record:
            out.write('\t'.join(map(str, row)) + '\n')
    os.replace(args.output + '.tmp', args.output)
    os.replace(args.record + '.tmp', args.record)
    classes = collections.Counter(row[2] for row in record)
    print('mirbase_place.py: {} hairpins: {}; chain check: {}; mature positions not from the GFF offset: {}; '
          'at a GFF offset that differs from the mature: {}'.format(
              len(record), ', '.join('{} {}'.format(n, k) for k, n in sorted(classes.items())),
              ', '.join('{} {}'.format(n, k) for k, n in sorted(chain_counts.items())),
              ', '.join('{} {}'.format(len(v), k) for k, v in notes.items() if k != 'left out'),
              sum(len(v) for v in differs.values())))


if __name__ == '__main__':
    main()
