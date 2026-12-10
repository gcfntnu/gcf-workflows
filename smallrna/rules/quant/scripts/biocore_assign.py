#!/usr/bin/env python
"""biocore 2.0's assignment of a sample's reads (#624, plan in #526): each collapsed sequence once, from its Bowtie 2
alignments to the extended genome (#585) as featureCounts annotated them with the route's features (#620).

Input: featureCounts' per-alignment SAM (--sam; -R SAM, -T 1, so a read's records stay together, in the order of the
collapsed FASTA), the sample's collapsed counts (--counts, sequence and reads, in the same order; a read is named by
its sequence), the feature table and SAF of #620 (--features, --saf) and the class map (--classes,
rna_classes.tsv via rna_classes.py, #623), and featureCounts' SAM of the same reads aligned to the priority reference
(--priority-sam; biocore_priority.py: the added sequences and windows around the arms). The reads come after the
spike-in filter (filter/spikein_bowtie.smk), which counts and removes the spike-in reads: the extended genome has none.

Bowtie 2 reports at most 100 alignments, an arbitrary choice among more equally good ones, so a repeat-derived read
can lack its arm or added sequence in the genome alignment. The priority alignment, without a cap, adds them: its
records that carry an arm or lie on an added sequence join the read's genome records, a window's record at its genome
position with every feature there (biocore_priority.py), unless the genome alignment already has that alignment. Its
other records take no part, so a read without an arm or added sequence is assigned from its genome alignment alone.

A nuclear tRNA gene's feature covers its leader and trailer as well (#679; their SAF rows are the feature table's
leader and trailer). A record that overlaps the gene only there keeps the feature only when the gene's rows hold the
whole read (a tRF-1 or leader read), so a read that merely touches a flank stays with its own features.

Per read:
1. Usable records: the read's best-scoring alignments (AS) without indels or clipping that are templated (no
   mismatch) or have at most TAIL_MAX mismatches, all in the read's last TAIL bases (tails). When none is, the tRNA
   rule: a record on a tRNA feature (on a nuclear gene's body: modified bases are the mature tRNA's, so a mismatch in a
   leader or trailer is a sequencing error, #679), best-scoring, without indels, whose mismatches, after setting aside those in the
   last 3 bases of a read ending in CCA (the non-templated CCA), number at most TRNA_MAX (modified bases read as
   mismatches). The read's form is the test that passed: templated, tails or trna. When none of the best-scoring
   records passes a test, the read's best-scoring tail records whose read fits a mature arm (step 2's fit, the tail
   set aside) are its usable records, form tails (#678): a miRNA read with a non-templated tail on its arm, whose best
   record lies elsewhere with a mismatch outside the tail, keeps its arm. A record that only touches an arm, or whose
   arm overlap is its tail alone, does not fit and takes no part. Non-templated 3' additions are a miRNA's; other reads keep only their best records, as a
   mismatch outside the tail there is more often a sequencing error at the read's own locus than a sign of another.
   A read whose best records pass a test is judged on them alone, so a genome-templated record still outranks a tail
   record. Only the records Bowtie 2 reports take part (-k 100 and the priority alignment).
2. miRNA first: a read with a usable record on a mature arm (biotype mature_miRNA) is a miRNA read, its candidates
   the mature accessions of those arms (miRBase reuses an accession across hairpins and loci; the rat placement has
   two hairpins at one place), and nothing else. featureCounts gives a record every arm it overlaps, so the arms are
   narrowed to the matures the read fits (#677): at a locus of the arm (the SAF's rows), the read starts and its
   templated part ends within mirgff3.MAX_OFFSET bases of the mature's ends, the window of the isomiR layers; the
   read's non-templated 3' bases (from its first mismatch among the last TAIL bases) are not part of the 3' offset.
   The arms with the smallest sum of the two offsets remain, ties all of them, over all the read's usable records: the
   choice is between the read's loci as well as between the arms one record overlaps. When no arm fits, every
   overlapped arm remains (the read lies beyond the window of each). A mature whose sequence lies inside another's at
   another locus (miR-550b-3p in miR-550a-3p) or at a neighbouring tandem copy's other arm (miR-941) thus keeps its
   own reads, which the project's split would otherwise give to the mature with reads of its own.
3. Otherwise, among the usable records with a feature, the extended genome's added sequences (the 45S unit, the mature
   tRNAs) win: when one of these records lies on an added sequence, the genomic ones are set aside (#585: rRNA reads
   tie with short genomic fragments that no mask reaches). Records without a feature take no part (an antisense
   alignment to an added tRNA has none).
4. Each remaining record is a locus. On the mitochondrial sequence (--mt-sequence), where genes abut, a record's
   features are narrowed to those covering most of the read (an MT-RNR2 5' end read that touches MT-TV stays rRNA);
   nuclear records keep every feature. A locus's classes are those of its features on the lowest level of the class
   map; each locus votes for them. Structured classes (levels above mRNA's) outvote host classes whatever their number;
   the class with the most votes wins, ties go to the lower level and then share. The candidates are the winning
   classes' features at the loci that voted for them.
Reads on an Ensembl miRNA gene but on no arm are class `hairpin` (the class map), apart from the miRNA total.

Output (--output, gzipped TSV, one row per sequence of the sample): sequence, reads, status (assigned, no feature: a
usable record but none with a feature, unusable: aligned without a usable record, unaligned), form, records (the
read's alignments; Bowtie 2 reports at most 100), candidates and candidate_classes (comma-separated, in step: mature
accessions and `miRNA`, or features and their classes), arms (a miRNA read's arm features, for its hairpins),
priority_records (the records the priority alignment added). The
project step shares a read with several candidates (biocore_tables.py).

Loci (--loci, gzipped TSV): the records behind an assigned read's candidates (a miRNA read's: those of its remaining arms),
one row per candidate and record:
sequence, class, candidate, reference, start, end (1-based, inclusive; the read's span, its tail included), strand and
arms (a miRNA candidate's arm features that remain at that record, comma-separated; empty for other classes): which arm
won at which alignment, since a read's arms column joins them over all its alignments (#700 review).
A record on an added sequence has that sequence's coordinates, not the genome's.

Stops: a SAM record of a read that is not next in the counts, a priority SAM out of step with it, a read whose records are not together, a count without
records, a feature the table lacks, an arm without rows in the SAF, a biotype without a row in the class map (rna_classes.py).

Usage: biocore_assign.py --sam FC.sam --priority-sam FC.priority.sam --counts collapsed.tsv --features features.tsv
                         --saf features.saf --classes rna_classes.tsv --mt-sequence MT
                         --output assigned.tsv.gz --loci loci.tsv.gz
"""
import argparse
import collections
import csv
import gzip
import os
import re
import sys

import mirgff3
import rna_classes

TAIL, TAIL_MAX = 3, 2
TRNA_MAX = 1
ARM_BIOTYPE = 'mature_miRNA'
COLUMNS = ('sequence', 'reads', 'status', 'form', 'records', 'candidates', 'candidate_classes', 'arms', 'priority_records')
LOCI_COLUMNS = ('sequence', 'class', 'candidate', 'reference', 'start', 'end', 'strand', 'arms')
MD_PART = re.compile(r'(\d+)|([A-Z])|(\^[A-Z]+)')
ALL_MATCH = re.compile(r'\d+M')
Feature = collections.namedtuple('Feature', 'biotype cls level accession added')


def fail(message):
    sys.exit('biocore_assign.py: ' + message)


class Record:
    """One alignment of featureCounts' SAM: the aligner's fields, its AS and MD, and featureCounts' features (XT)."""
    __slots__ = ('read', 'flag', 'reference', 'position', 'cigar', 'score', 'md', 'features')

    def __init__(self, line):
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 11:
            fail('not a SAM record: {!r}'.format(line[:200]))
        self.read, self.flag, self.reference, self.position, self.cigar = (fields[0], int(fields[1]), fields[2],
                                                                           int(fields[3]), fields[5])
        tags = fields[11:]
        # featureCounts appends XS:Z (status), XN:i and XT:Z after the aligner's tags; Bowtie 2 has XS:i and XN:i of its own
        cut = next((i for i, tag in enumerate(tags) if tag.startswith('XS:Z:')), len(tags))
        self.features = next((tag[5:].split(',') for tag in tags[cut:] if tag.startswith('XT:Z:')), [])
        self.score = self.md = None
        for tag in tags[:cut]:
            if tag.startswith('AS:i:'):
                value = int(tag[5:])
                self.score = value - 2 ** 32 if value >= 2 ** 31 else value  # featureCounts writes it unsigned
            elif tag.startswith('MD:Z:'):
                self.md = tag[5:]

    @property
    def mapped(self):
        return not self.flag & 4

    def mismatches_from_3p(self):
        """Distances of the mismatches from the read's 3' end (0 = last base), or None for indels or clipping."""
        if not ALL_MATCH.fullmatch(self.cigar) or self.md is None:
            return None
        offsets, i = [], 0
        for number, base, deletion in MD_PART.findall(self.md):
            if number:
                i += int(number)
            elif base:
                offsets.append(i)
                i += 1
            else:
                return None
        length = len(self.read)
        return [o if self.flag & 16 else length - 1 - o for o in offsets]


def groups(path):
    """(read, [Record]) per read, in file order; a read whose records are not together stops."""
    seen, current, records = set(), None, []
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as fh:
        for line in fh:
            if line.startswith('@'):
                continue
            record = Record(line)
            if record.read != current:
                if current is not None:
                    yield current, records
                if record.read in seen:
                    fail('{}: the records of read {} are not together (featureCounts must run with -T 1)'.format(path, record.read))
                seen.add(record.read)
                current, records = record.read, []
            records.append(record)
    if current is not None:
        yield current, records


def with_priority(records, priority, features, added_references):
    """(the read's records with the priority alignment's, the number added): a priority record joins when it carries an
    arm or lies on an added sequence and the genome records lack that alignment (reference, position, strand, CIGAR); a
    window's record (<sequence>@<start>, biocore_priority.py) is moved to its genome position first. A gapped genome
    record at the same start does not hide an ungapped priority record; step 1 keeps the best-scoring."""
    loci = {(r.reference, r.position, r.flag & 16, r.cigar) for r in records if r.mapped}
    joined = []
    for r in priority:
        if not r.mapped:
            continue
        if r.reference not in added_references:
            if not any(f in features and features[f].biotype == ARM_BIOTYPE for f in r.features):
                continue
            sequence, start = r.reference.rsplit('@', 1)
            r.reference, r.position = sequence, int(start) + r.position - 1
        locus = (r.reference, r.position, r.flag & 16, r.cigar)
        if locus not in loci:
            loci.add(locus)
            joined.append(r)
    return records + joined, len(joined)


def tailed(mismatches):
    """Whether a record's mismatches (mismatches_from_3p()) are tails: at most TAIL_MAX, all in the read's last TAIL bases."""
    return bool(mismatches) and len(mismatches) <= TAIL_MAX and all(x < TAIL for x in mismatches)


def usable(records, is_trna, fits_arm):
    """(form, [Record]): the read's usable records and the test they passed (module text, step 1): the best-scoring
    records' first passing test, else (#678) the best-scoring tail records whose read fits a mature arm (fits_arm(record))."""
    mapped = [r for r in records if r.mapped and r.score is not None]
    if not mapped:
        return None, []
    best = max(r.score for r in mapped)
    top = [(r, r.mismatches_from_3p()) for r in mapped if r.score == best]
    templated = [r for r, d in top if d == []]
    if templated:
        return 'templated', templated
    tails = [r for r, d in top if tailed(d)]
    if tails:
        return 'tails', tails
    cca = records[0].read.endswith('CCA')
    trna = [r for r, d in top if d is not None and any(is_trna(r, f) for f in r.features)
            and len([x for x in d if not (cca and x < 3)]) <= TRNA_MAX]
    if trna:
        return 'trna', trna
    on_arms = [r for r in mapped if tailed(r.mismatches_from_3p()) and fits_arm(r)]
    if not on_arms:
        return None, []
    best = max(r.score for r in on_arms)
    return 'tails', [r for r in on_arms if r.score == best]


def overlap(start, end, record):
    stop = record.position + len(record.read) - 1
    return max(0, min(end, stop) - max(start, record.position) + 1)


def fit(record, spans):
    """How far the read is from fitting an arm's mature (module text, step 2): the smallest sum of the 5' and 3'
    offsets over the arm's loci (spans: (reference, start, end, strand)) that the record overlaps on its strand (genome
    coordinates: with_priority moves a window's record to its genome position), or
    None when no locus has the read within mirgff3.MAX_OFFSET of both ends. Non-templated 3' bases (from the record's
    first mismatch among the read's last TAIL bases) are not part of the 3' offset."""
    tail = [x for x in record.mismatches_from_3p() or [] if x < TAIL]
    added = max(tail) + 1 if tail else 0
    first, last = record.position, record.position + len(record.read) - 1
    strand = '-' if record.flag & 16 else '+'
    best = None
    for reference, start, end, arm_strand in spans:
        if reference != record.reference or arm_strand != strand or last < start or first > end:
            continue
        if strand == '+':
            offsets = (first - start, last - added - end)
        else:
            offsets = (end - last, start - (first + added))
        if all(abs(o) <= mirgff3.MAX_OFFSET for o in offsets):
            distance = sum(abs(o) for o in offsets)
            best = distance if best is None else min(best, distance)
    return best


def assign(records, features, structured, mt_sequence, mt_spans, added_references, arm_spans, trna_parts):
    """(status, form, candidates, candidate classes, arms, loci) of one read (module text, steps 1-4): features is
    {feature: Feature}, structured the level of the first host class (mRNA), arm_spans {arm feature: [(reference,
    start, end, strand)]} and trna_parts {nuclear tRNA feature: (reference, [body (start, end)], [every row])}
    (read_saf); loci are (candidate, Record, arms) for the records behind each candidate, arms the candidate's arm
    features that remain at that record (comma-separated; empty for other classes). A record that overlaps a tRNA gene
    only in its flanks loses that feature unless the gene's rows hold the whole read (module text)."""
    def on_body(record, feature):
        reference, body, _ = trna_parts[feature]
        return record.reference == reference and any(overlap(s, e, record) for s, e in body)

    def held(record, feature):
        reference, _, rows = trna_parts[feature]
        return record.reference == reference and sum(overlap(s, e, record) for s, e in rows) == len(record.read)

    def is_trna(record, feature):
        return features[feature].cls == 'tRNA' and (feature not in trna_parts or on_body(record, feature))
    for r in records:
        r.features = [f for f in r.features if f not in trna_parts or on_body(r, f) or held(r, f)]
    if not any(r.mapped for r in records):
        return 'unaligned', '', [], [], [], []
    for r in records:
        missing = [f for f in r.features if f not in features]
        if missing:
            fail('read {}: features not in the feature table: {}'.format(r.read, ', '.join(missing)))
    def fits_arm(record):
        return any(fit(record, arm_spans.get(f, ())) is not None for f in record.features if features[f].biotype == ARM_BIOTYPE)
    form, kept = usable(records, is_trna, fits_arm)
    if not kept:
        return 'unusable', '', [], [], [], []
    kept = [r for r in kept if r.features]
    if not kept:
        return 'no feature', form, [], [], [], []
    on_arms = [(f, r) for r in kept for f in r.features if features[f].biotype == ARM_BIOTYPE]
    if on_arms:
        missing = sorted({f for f, _ in on_arms if not arm_spans.get(f)})
        if missing:
            fail('read {}: arms without rows in the SAF: {}'.format(kept[0].read, ', '.join(missing)))
        fits = [(fit(r, arm_spans[f]), f, r) for f, r in on_arms]
        closest = min((d for d, _, _ in fits if d is not None), default=None)
        if closest is not None:
            on_arms = [(f, r) for d, f, r in fits if d == closest]
        arms = sorted({f for f, _ in on_arms})
        accessions = sorted({features[f].accession for f in arms})
        loci, at = {}, collections.defaultdict(set)
        for f, r in on_arms:
            loci.setdefault((features[f].accession, id(r)), r)
            at[(features[f].accession, id(r))].add(f)
        return 'assigned', form, accessions, ['miRNA'] * len(accessions), arms, [(a, r, ','.join(sorted(at[(a, i)]))) for (a, i), r in loci.items()]
    if any(r.reference in added_references for r in kept):
        kept = [r for r in kept if r.reference in added_references]
    votes, voters, level_of, at = {}, {}, {}, []
    for r in kept:
        on_locus = r.features
        if r.reference == mt_sequence and len(on_locus) > 1:
            cover = {f: max(overlap(s, e, r) for s, e in mt_spans[f]) for f in on_locus}
            most = max(cover.values())
            on_locus = [f for f in on_locus if cover[f] == most]
        top = min(features[f].level for f in on_locus)
        for cls in {features[f].cls for f in on_locus if features[f].level == top}:
            votes[cls] = votes.get(cls, 0) + 1
            level_of[cls] = top
            voters.setdefault(cls, set()).update(f for f in on_locus if features[f].cls == cls)
            at.extend((cls, f, r) for f in on_locus if features[f].cls == cls)
    if any(level_of[c] < structured for c in votes):
        votes = {c: v for c, v in votes.items() if level_of[c] < structured}
    most = max(votes.values())
    tied = [c for c, v in votes.items() if v == most]
    lowest = min(level_of[c] for c in tied)
    winners = sorted(c for c in tied if level_of[c] == lowest)
    candidates = sorted((f, c) for c in winners for f in voters[c])
    return ('assigned', form, [f for f, _ in candidates], [c for _, c in candidates], [],
            [(f, r, '') for c, f, r in at if c in winners])


def read_features(path, classes):
    """{feature: Feature} of #620's feature table, each feature's class and level from the class map."""
    out = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            cls, level = rna_classes.classify(row['biotype'], row['feature'], classes)
            out[row['feature']] = Feature(row['biotype'], cls, level, row['mirbase_accession'], row['added'] == '1')
    return out


def read_flanks(path):
    """{nuclear tRNA feature: {(start, end)}}: its leader and trailer rows (#679), from the feature table's leader and
    trailer columns."""
    out = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        if not {'leader', 'trailer'} <= set(reader.fieldnames or ()):
            fail('{}: no leader and trailer columns: features from an extended_features.py before #679'.format(path))
        for row in reader:
            for part in (row['leader'], row['trailer']):
                if part:
                    start, end = part.split('-')
                    out.setdefault(row['feature'], set()).add((int(start), int(end)))
    return out


def read_saf(path, features, mt_sequence, flanks):
    """({mitochondrial feature: [(start, end)]}, the references of the added features, {arm feature: [(reference,
    start, end, strand)]}, {nuclear tRNA feature: (reference, [body (start, end)], [every row])}, flanks read_flanks'):
    a flank that is not a row of its feature, or a feature with flanks and no other row, stops."""
    mt_spans, references, arm_spans, rows = {}, set(), {}, {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            if row['Chr'] == mt_sequence:
                mt_spans.setdefault(row['GeneID'], []).append((int(row['Start']), int(row['End'])))
            if row['GeneID'] in features and features[row['GeneID']].added:
                references.add(row['Chr'])
            if row['GeneID'] in features and features[row['GeneID']].biotype == ARM_BIOTYPE:
                arm_spans.setdefault(row['GeneID'], []).append((row['Chr'], int(row['Start']), int(row['End']), row['Strand']))
            if row['GeneID'] in flanks:
                rows.setdefault(row['GeneID'], []).append((row['Chr'], int(row['Start']), int(row['End'])))
    trna_parts = {}
    for feature, parts in flanks.items():
        found = rows.get(feature, [])
        body = [(s, e) for _, s, e in found if (s, e) not in parts]
        if not parts <= {(s, e) for _, s, e in found} or not body or len({c for c, _, _ in found}) != 1:
            fail('{}: the rows of {} are not its gene and its flanks {} on one sequence'.format(path, feature, sorted(parts)))
        trna_parts[feature] = (found[0][0], sorted(body), sorted((s, e) for _, s, e in found))
    return mt_spans, references, arm_spans, trna_parts


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--sam', '--priority-sam', '--counts', '--features', '--saf', '--classes', '--mt-sequence', '--output',
                   '--loci'):
        parser.add_argument(option, required=True)
    args = parser.parse_args()
    features = read_features(args.features, args.classes)
    structured = rna_classes.level('mRNA', args.classes)
    mt_spans, added_references, arm_spans, trna_parts = read_saf(args.saf, features, args.mt_sequence, read_flanks(args.features))
    tmp, loci_tmp = args.output + '.tmp', args.loci + '.tmp'
    with open(args.counts, newline='') as counts_fh, gzip.open(tmp, 'wt') as out, gzip.open(loci_tmp, 'wt') as loci_out:
        counts = csv.reader(counts_fh, delimiter='\t')
        if next(counts, None) != ['sequence', 'reads']:
            fail('{}: header must be sequence, reads'.format(args.counts))
        out.write('\t'.join(COLUMNS) + '\n')
        loci_out.write('\t'.join(LOCI_COLUMNS) + '\n')
        # an empty SAM has no reads, so a truncated one is out of step with the counts
        priority = groups(args.priority_sam)
        for read, records in groups(args.sam):
            row = next(counts, None)
            if row is None or row[0] != read:
                fail('{}: read {} is not the next sequence of {} ({})'.format(args.sam, read, args.counts, row and row[0]))
            name, on_priority = next(priority, (None, ()))
            if name != read:
                fail('{}: read {} is not the next read of {} ({})'.format(args.priority_sam, read, args.sam, name))
            mapped = sum(r.mapped for r in records)
            records, joined = with_priority(records, on_priority, features, added_references)
            status, form, candidates, classes, arms, loci = assign(records, features, structured, args.mt_sequence, mt_spans,
                                                                   added_references, arm_spans, trna_parts)
            out.write('\t'.join((read, row[1], status, form, str(mapped), ','.join(candidates), ','.join(classes),
                                 ','.join(arms), str(joined))) + '\n')
            class_of = dict(zip(candidates, classes))
            for candidate, r, at_arms in sorted(loci, key=lambda item: (item[0], item[1].reference, item[1].position, item[1].flag & 16)):
                loci_out.write('\t'.join((read, class_of[candidate], candidate, r.reference, str(r.position),
                                           str(r.position + len(read) - 1), '-' if r.flag & 16 else '+', at_arms)) + '\n')
        rest = next(counts, None)
        if rest is not None:
            fail('{}: sequence {} has no records in {}'.format(args.counts, rest[0], args.sam))
        extra = next(priority, None)
        if extra is not None:
            fail('{}: read {} is not in {}'.format(args.priority_sam, extra[0], args.sam))
    os.replace(loci_tmp, args.loci)
    os.replace(tmp, args.output)


if __name__ == '__main__':
    main()
