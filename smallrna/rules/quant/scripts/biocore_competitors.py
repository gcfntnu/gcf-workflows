#!/usr/bin/env python
"""Competing-origin evidence of biocore 2.0's miRNA-compatible reads (#693): the structured features that a read's
alignments also carry, taken before the assignment's precedence and apart from its outcome (biocore_assign.py), and the
project's read-weighted summary per mature, sample and layer. These describe compatibility, not origin: they change no
count, and a read with a competitor is not thereby misassigned.

evidence (per sample) reads featureCounts' SAMs of the genome and priority alignments as biocore_assign.py does: the
priority records that carry an arm or lie on an added sequence join the genome records, a window's record at its genome
position. A read's qualifying records are its usable records (biocore_assign.usable, step 1) with all their features, and
its other ungapped, unclipped records that are exact, pass the tail rule (at most TAIL_MAX mismatches, all in the read's
last TAIL bases) or the tRNA rule (at most TRNA_MAX mismatches on a tRNA body, a CCA end aside). A read is in scope
when a qualifying record carries a miRNA arm or an Ensembl miRNA gene (class `hairpin`), whatever its assignment
(miRNA, hairpin or another class). Its competitors are the features of the structured classes below the host classes
(class map levels above miRNA's and below mRNA's: tRNA, rRNA, snoRNA, snRNA, misc ncRNA) on its qualifying records; on
a record that qualifies by the tRNA rule alone, only its tRNA features, though its arm or miRNA gene still brings the
read into scope and marks its locus. One row per read, competing feature and record:

- sequence, feature, class
- source: `added` (the record lies on an added sequence, the 45S unit or a mature tRNA, which the uncapped priority
  alignment reaches) or `genomic`
- locus: `same` (the record carries an arm or miRNA gene, or overlaps such a qualifying record on its strand) or
  `distinct`
- contained: 1 when the feature's SAF rows hold the whole read, 0 for a partial overlap
- trna_part: `body` or `flank` (only the leader or trailer, #679) for a nuclear tRNA gene with flanks; else empty
- rule: `usable` (in the read's usable set; its match is the read's form in assigned.tsv.gz), else the test the record
  passed: `exact`, `tails` or `trna`
- reference, start, end, strand: the record's span (1-based, inclusive; an added sequence's own coordinates), as in
  loci.tsv.gz

A read without rows has no competitor reported, which does not make its origin unique. Bowtie 2 reports at most
-k genome alignments (assigned.tsv.gz's `records`; summary --max-records) and, below that, not necessarily every one.
The evidence holds the features on the reported qualifying records: the priority alignment reports every alignment to
an added sequence and every one that carries an arm, with the features at that place; other genomic alignments can be
missing, also one that overlaps an arm's alignment without carrying the arm. Competitor presence and the cap are
independent properties.

summary (per project) gives the mirGFF3's reads (with the project's shares, biocore_mirgff3.py) per mature, sample and
layer (mirgff3.LAYER_RULES), and how many of those reads have competitors, written as the mirGFF3 writes counts
(mirgff3.number: whole numbers, else exact). Columns: mirna, sample, layer, reads;
competitor (a competitor in the usable set); added, same_locus and distinct_locus (a usable competitor on an added
sequence, or genomic at the same or at a distinct locus); outside_usable (competitors only outside the usable set);
capped (the genome alignment reached the cap, whatever the competitors); classes (the usable competitors' classes).
A read counts once in a column whatever its number of competitors, so the columns overlap. Only rows with reads.

Stops: a priority SAM out of step with the genome SAM, a feature the table lacks, a summary sample list unlike the
mirGFF3's, a file with another header.

Usage: biocore_competitors.py evidence --sam FC.sam --priority-sam FC.priority.sam --features features.tsv
                                       --saf features.saf --classes rna_classes.tsv --mt-sequence MT --output competitors.tsv.gz
       biocore_competitors.py summary --gff biocore.mirgff3.gff --assigned S1/assigned.tsv.gz ... --competitors
                                      S1/competitors.tsv.gz ... --samples S1 ... --max-records 100 --output competitors.tsv
"""
import argparse
import collections
import csv
import gzip
import os
import sys

import biocore_assign as ba
import mirgff3
import rna_classes

COLUMNS = ('sequence', 'feature', 'class', 'source', 'locus', 'contained', 'trna_part', 'rule', 'reference', 'start', 'end', 'strand')
SUMMARY_COLUMNS = ('mirna', 'sample', 'layer', 'reads', 'competitor', 'added', 'same_locus', 'distinct_locus',
                   'outside_usable', 'capped', 'classes')
FLAGS = ('competitor', 'added', 'same_locus', 'distinct_locus', 'outside_usable', 'capped')
MIRNA_CLASSES = ('miRNA', 'hairpin')

# The reference a sample's evidence is read against: {feature: biocore_assign.Feature}, the level of the first host
# class (mRNA), the added sequences' names, read_saf()'s arm spans and tRNA parts, and every SAF row by (feature,
# reference) as [(start, end)].
Reference = collections.namedtuple('Reference', 'features structured added arm_spans trna_parts rows')


def fail(message):
    sys.exit('biocore_competitors.py: ' + message)


def load(features_path, saf_path, classes_path, mt_sequence):
    features = ba.read_features(features_path, classes_path)
    _, added, arm_spans, trna_parts = ba.read_saf(saf_path, features, mt_sequence, ba.read_flanks(features_path))
    rows = {}
    with open(saf_path, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            rows.setdefault((row['GeneID'], row['Chr']), []).append((int(row['Start']), int(row['End'])))
    return Reference(features, rna_classes.level('mRNA', classes_path), added, arm_spans, trna_parts, rows)


def covered(spans, first, last):
    """The bases of first..last that the spans (start, end) cover, each base once."""
    total, reach = 0, first - 1
    for start, end in sorted(spans):
        low, high = max(start, reach + 1), min(end, last)
        if low <= high:
            total += high - low + 1
        reach = max(reach, min(end, last))
    return total


def competitors(records, ref):
    """The competitor rows (COLUMNS without the sequence) of one read's records, the priority alignment's joined
    (biocore_assign.with_priority); empty when the read is out of scope (module text)."""
    features = ref.features
    for r in records:
        missing = [f for f in r.features if f not in features]
        if r.mapped and missing:
            fail('read {}: features not in the feature table: {}'.format(r.read, ', '.join(missing)))

    def on_body(record, feature):
        reference, body, _ = ref.trna_parts[feature]
        return record.reference == reference and any(ba.overlap(s, e, record) for s, e in body)

    def is_trna(record, feature):
        return features[feature].cls == 'tRNA' and (feature not in ref.trna_parts or on_body(record, feature))

    def fits_arm(record):
        return any(ba.fit(record, ref.arm_spans.get(f, ())) is not None for f in record.features if features[f].biotype == ba.ARM_BIOTYPE)

    _, usable = ba.usable(records, is_trna, fits_arm)
    usable_ids = {id(r) for r in usable}
    cca = bool(records) and records[0].read.endswith('CCA')
    qualifying = []
    for r in records:
        if not r.mapped or r.score is None:
            continue
        mismatches = r.mismatches_from_3p()
        if mismatches is None:
            continue
        if id(r) in usable_ids:
            qualifying.append((r, 'usable', r.features))
        elif mismatches == []:
            qualifying.append((r, 'exact', r.features))
        elif ba.tailed(mismatches):
            qualifying.append((r, 'tails', r.features))
        elif len([x for x in mismatches if not (cca and x < 3)]) <= ba.TRNA_MAX:
            trna = [f for f in r.features if is_trna(r, f)]
            if trna:
                qualifying.append((r, 'trna', trna))  # competitors: its tRNA features only
    # scope and locus from every feature of a qualifying record, a tRNA-rule record's arm included
    on_mirna = [r for r, _, _ in qualifying if any(features[f].cls in MIRNA_CLASSES for f in r.features)]
    if not on_mirna:
        return []
    spans = [(r.reference, r.flag & 16, r.position, r.position + len(r.read) - 1) for r in on_mirna]
    out = []
    for r, rule, found in qualifying:
        rivals = [f for f in found if features[f].cls not in MIRNA_CLASSES and features[f].level < ref.structured]
        if not rivals:
            continue
        first, last = r.position, r.position + len(r.read) - 1
        same = any(r is m for m in on_mirna) or any(reference == r.reference and strand == r.flag & 16 and first <= end and last >= start
                                                     for reference, strand, start, end in spans)
        for f in rivals:
            part = ('body' if on_body(r, f) else 'flank') if f in ref.trna_parts else ''
            whole = covered(ref.rows.get((f, r.reference), ()), first, last) == len(r.read)
            out.append((f, features[f].cls, 'added' if r.reference in ref.added else 'genomic', 'same' if same else 'distinct',
                        str(int(whole)), part, rule, r.reference, str(first), str(last), '-' if r.flag & 16 else '+'))
    return out


def evidence(args):
    ref = load(args.features, args.saf, args.classes, args.mt_sequence)
    tmp = args.output + '.tmp'
    with gzip.open(tmp, 'wt') as out:
        out.write('\t'.join(COLUMNS) + '\n')
        priority = ba.groups(args.priority_sam)
        for read, records in ba.groups(args.sam):
            name, on_priority = next(priority, (None, ()))
            if name != read:
                fail('{}: read {} is not next in step with {} (found {})'.format(args.priority_sam, read, args.sam, name))
            records, _ = ba.with_priority(records, on_priority, ref.features, ref.added)
            for row in competitors(records, ref):
                out.write(read + '\t' + '\t'.join(row) + '\n')
        extra = next(priority, None)
        if extra is not None:
            fail('{}: read {} is not in {}'.format(args.priority_sam, extra[0], args.sam))
    os.replace(tmp, args.output)


def table(path, columns):
    """The rows of a gzipped TSV with at least `columns`."""
    with gzip.open(path, 'rt', newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)
        missing = [c for c in columns if c not in (reader.fieldnames or ())]
        if missing:
            fail('{}: no column {}'.format(path, ', '.join(missing)))
        yield from reader


def read_flags(path, reads):
    """{sequence: (flags, classes)} of one sample's evidence for the sequences in `reads` (module text)."""
    rows = collections.defaultdict(list)
    for row in table(path, COLUMNS):
        if row['sequence'] in reads:
            rows[row['sequence']].append(row)
    out = {}
    for sequence, found in rows.items():
        usable = [r for r in found if r['rule'] == 'usable']
        flags = set()
        if usable:
            flags.add('competitor')
            for r in usable:
                flags.add('added' if r['source'] == 'added' else 'same_locus' if r['locus'] == 'same' else 'distinct_locus')
        else:
            flags.add('outside_usable')
        out[sequence] = (flags, {r['class'] for r in usable})
    return out


def read_capped(path, reads, max_records):
    """The sequences in `reads` whose genome alignment reached the cap, from one sample's assignment."""
    return {row['sequence'] for row in table(path, ('sequence', 'records')) if row['sequence'] in reads and int(row['records']) >= max_records}


def summary(args):
    if len(args.samples) != len(args.assigned) or len(args.samples) != len(args.competitors):
        fail('give one sample name per assignment and evidence file ({} names, {} and {} files)'.format(
            len(args.samples), len(args.assigned), len(args.competitors)))
    _, samples, rows = mirgff3.read(args.gff)
    if samples != args.samples:
        fail('{}: samples {} are not --samples {}'.format(args.gff, ','.join(samples), ','.join(args.samples)))
    reads = {row['read'] for row in rows}
    flags = [read_flags(path, reads) for path in args.competitors]
    capped = [read_capped(path, reads, args.max_records) for path in args.assigned]
    layers = list(mirgff3.LAYER_RULES)
    sums = collections.defaultdict(collections.Counter)
    classes = collections.defaultdict(set)
    for row in rows:
        in_layers = [layer for layer in layers if mirgff3.in_layer(layer, row)]
        for j, n in row['counts'].items():
            found, found_classes = flags[j].get(row['read'], (set(), set()))
            if row['read'] in capped[j]:
                found = found | {'capped'}
            for layer in in_layers:
                key = (row['mirna'], j, layer)
                sums[key]['reads'] += n
                for flag in found:
                    sums[key][flag] += n
                classes[key] |= found_classes
    tmp = args.output + '.tmp'
    with open(tmp, 'w') as out:
        out.write('\t'.join(SUMMARY_COLUMNS) + '\n')
        for key in sorted(sums, key=lambda k: (k[0], k[1], layers.index(k[2]))):
            mirna, j, layer = key
            c = sums[key]
            out.write('\t'.join([mirna, samples[j], layer, mirgff3.number(c['reads'])] +
                                [mirgff3.number(c[f]) for f in FLAGS] + [','.join(sorted(classes[key]))]) + '\n')
    os.replace(tmp, args.output)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    e = sub.add_parser('evidence')
    for option in ('--sam', '--priority-sam', '--features', '--saf', '--classes', '--mt-sequence', '--output'):
        e.add_argument(option, required=True)
    s = sub.add_parser('summary')
    s.add_argument('--gff', required=True)
    for option in ('--assigned', '--competitors', '--samples'):
        s.add_argument(option, nargs='+', required=True)
    s.add_argument('--max-records', type=int, required=True)
    s.add_argument('--output', required=True)
    args = parser.parse_args()
    {'evidence': evidence, 'summary': summary}[args.command](args)


if __name__ == '__main__':
    main()
