#!/usr/bin/env python
"""biocore 2.0's miRNA reads as mirGFF3, and the miRNA features of the route (#628, #526 part 3); the UNITAS route's
counterpart is unitas_mirgff3.py.

Reads the samples' assignments (biocore_assign.py, one file per sample, in the order of --samples), the route's
feature table (#620) and the miRBase release's mature and hairpin sequences of the organism, and writes:
- --gff, the mirGFF3 (mirgff3.py): one line per read sequence and mature miRNA. A read's reads are shared over its
  matures as in mir_counts.tsv (biocore_tables.shares(), #554), so its shares (`weight`) are the same in every sample,
  and it is placed on the mature's miRBase hairpins by mirgff3.place(); `route_name` is the mature accession and
  `route_hits` the read's number of matures. A mature whose share is zero (no reads of its own beside one with some)
  gets no line, as in the tables;
- --mirna-features, the feature table of the `mirna` modality (unitas_mirgff3.FEATURE_COLUMNS): every mature of the
  feature table (biotype mature_miRNA), keyed as in mir_counts.tsv (biocore_tables.mirna_ids()), with the miRBase
  hairpins that hold its sequence (as the UNITAS route's; the feature table also places a few matures on a paralogous
  hairpin that differs, e.g. mmu-let-7f-5p on mmu-let-7f-2) and their MI accessions, its arm by position
  (unitas_mirgff3.arm_of()) and the
  matures of the same sequence. The route counts every mature apart, matures of one sequence too (their reads shared
  by the #554 rule), so every feature has reads in every layer (`route_reads` True);
- --reference, the miRNA reference of the object (field, value, source, as the UNITAS route's reference.tsv):
  mirna_database, mirna_release, and the checksums of the mature and hairpin files;
- --isomir-loci, where the mirGFF3's reads lie (the isomir modality's uns['loci'], smallrna_mudata.LOCI_COLUMNS; plain
  TSV): from the project's loci table (--loci, biocore_tables.py), the miRNA rows of each read and mature with a
  mirGFF3 line, the accession given as the feature ID. A read and mature have a row per locus (a mature of two hairpins);
- --hairpin-table, the hairpins the features name (mirgff3.HAIRPIN_COLUMNS, #556): the release's hairpin sequence the
  reads are placed on, with its ID and MI accession.

A read without placement gets its hairpin coordinates from mirgff3.locate(), unless its genome locus runs past the end
of a hairpin of its mature there (#700): such a read, which the route counts because it overlaps the arm, spans its
bases on the hairpin, and its Cigar soft-clips the others (crossings()). The hairpin is that of an arm the read was
assigned by at that locus (the assignment's arms column), at its annotated locus in the miRBase GFF3 the feature
table's arms come from (--mirbase-gff, arm_loci()).

A miRNA read is one with a usable alignment that overlaps an arm (biocore_assign.py, step 2), wherever on the arm. A
read outside mirgff3's window is counted on the mature without variant fields (placement `beyond_limits`), in the
`all_forms` layer only. The route's own form (templated, tails, trna; isomir_counts.tsv) is about mismatches to the
genome, the variant fields about the read against the mature on miRBase's hairpin: where a hairpin ends at its mature,
a templated extension past the end is an addition, and a read starting before the hairpin is beyond_limits
(mirgff3.place()).

Stops: an empty sequence in --mature or --hairpins, a mature without a sequence in --mature or with another name
there, a hairpin missing from --hairpins or with another accession there, a mature on none of its hairpins, a read's
accession the feature table lacks, a sample whose mirGFF3 reads differ from its miRNA reads in the assignment, a
mirGFF3 read and mature without a locus in --loci, an assignment without an arms column, and a hairpin or mature row of
--mirbase-gff without ID or Alias.

Usage: biocore_mirgff3.py --assigned S1/assigned.tsv.gz ... --samples S1 ... --features features.tsv --mirbase-gff mirbase.gff3
                          --mature mature.fa --hairpins hairpin.fa --release 23.1 --tool LABEL [--tool LABEL ...]
                          --loci loci.tsv.gz --gff biocore.mirgff3.gff --mirna-features biocore_mirna_features.tsv
                          --reference reference.tsv --isomir-loci isomir_loci.tsv --hairpin-table hairpins.tsv
"""
import argparse
import collections
import csv
import gzip
import hashlib
import math
import os
import sys

import biocore_tables
import mirgff3
import unitas_mirgff3

ARM_BIOTYPE = 'mature_miRNA'
# smallrna_mudata.LOCI_COLUMNS, the columns of the isomir modality's uns['loci']
LOCI_COLUMNS = ('read', 'mirna', 'reference', 'start', 'end', 'strand')
MIRNA = 'miRNA'
DATABASE = 'mirbase'


def fail(message):
    sys.exit('biocore_mirgff3.py: ' + message)


def records(path, key):
    """{ID or accession (key 0 or 1): (ID, accession, DNA sequence)} of a miRBase FASTA (headers `ID ACCESSION Genus
    species ...`). Matures are keyed by accession: a name can have two (rat rno-miR-3084b-3p)."""
    out = {}
    for header, sequence in unitas_mirgff3.fasta(path):
        head = header.split()
        if len(head) < 2 or head[key] in out:
            fail('{}: a header without ID and accession, or {} twice: {}'.format(path, ('an ID', 'an accession')[key], header))
        if not sequence:
            fail('{}: {} has no sequence'.format(path, head[0]))
        out[head[key]] = (head[0], head[1], sequence)
    return out


def matures(path):
    """{accession: (name, {hairpin: MI accession})} of the feature table's mature arms."""
    out = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            if row['biotype'] != ARM_BIOTYPE:
                continue
            if not (row['mirbase_accession'] and row['mirbase_hairpin'] and row['mirbase_hairpin_accession']):
                fail('{}: arm {} without its miRBase accession or hairpin'.format(path, row['feature']))
            name, hairpins = out.setdefault(row['mirbase_accession'], (row['name'], {}))
            if name != row['name'] or hairpins.get(row['mirbase_hairpin'], row['mirbase_hairpin_accession']) != row['mirbase_hairpin_accession']:
                fail('{}: arms of {} with other names or hairpin accessions'.format(path, row['mirbase_accession']))
            hairpins[row['mirbase_hairpin']] = row['mirbase_hairpin_accession']
    return out


def arm_hairpins(path):
    """{arm feature: (mature accession, miRBase hairpin)} of the feature table's mature arms."""
    with open(path, newline='') as fh:
        return {row['feature']: (row['mirbase_accession'], row['mirbase_hairpin'])
                for row in csv.DictReader(fh, delimiter='\t') if row['biotype'] == ARM_BIOTYPE}


def mirna_features(ids, arms, mature, hairpin):
    """{feature ID: feature} (FEATURE_COLUMNS, hairpins as a list) and {hairpin: sequence} of the matures' hairpins;
    mature is records(mature.fa, 1), hairpin records(hairpin.fa, 0)."""
    sequences, out, by_sequence = {}, {}, collections.defaultdict(list)
    for accession, (name, holders) in sorted(arms.items(), key=lambda item: ids[item[0]]):
        if accession not in mature or mature[accession][0] != name:
            fail('mature {} ({}) is not in the mature FASTA under that name'.format(name, accession))
        sequence = mature[accession][2]
        for h, mi in holders.items():
            if h not in hairpin or hairpin[h][1] != mi:
                fail('hairpin {} ({}) is not in the hairpin FASTA under that accession'.format(h, mi))
        on = sorted(h for h in holders if sequence in hairpin[h][2])  # only these place its reads
        if not on:
            fail('mature {} ({}) is on none of its hairpins {}'.format(name, accession, sorted(holders)))
        sequences.update((h, hairpin[h][2]) for h in on)
        arm = sorted({unitas_mirgff3.arm_of(sequences[h].find(sequence), len(sequence), len(sequences[h])) for h in on})
        key = ids[accession]
        by_sequence[sequence].append(key)
        out[key] = {'mirna_id': key, 'kind': 'mature', 'name': name, 'accession': accession, 'mirbase_name': name,
                    'mirbase_accession': accession, 'sequence': sequence, 'hairpins': on,
                    'mirbase_hairpins': ','.join(on), 'hairpin_accessions': ','.join(holders[h] for h in on),
                    'arm': ','.join(arm), 'route_reads': True}
    for key, feature in out.items():
        feature['same_sequence'] = ','.join(k for k in by_sequence[feature['sequence']] if k != key)
    return out, sequences


def counted(paths, alone, ids, totals):
    """mirgff3.isomir_rows()'s input from the assignments: (read, feature ID, {sample index: reads}, accession, matures)
    per miRNA read and mature; adds each sample's miRNA reads to totals."""
    for j, path in enumerate(paths):
        for row in biocore_tables.rows(path):
            if row['status'] != 'assigned' or set(row['candidate_classes'].split(',')) != {MIRNA}:
                continue
            totals[j] += float(row['reads'])
            parts = biocore_tables.shares(row, alone)
            for accession, _, reads in parts:
                if accession not in ids:
                    fail('{}: mature accession {} is not in the feature table'.format(path, accession))
                if reads:
                    yield row['sequence'], ids[accession], {j: reads}, accession, len(parts)


def isomir_loci(path, ids, pairs):
    """[LOCI_COLUMNS row] of the mirGFF3's (read, feature ID) pairs from the project's loci table (biocore_tables.py),
    in its order; stops on another header than that table's, a line with another number of fields, and a pair without
    a locus."""
    out, found = [], set()
    with gzip.open(path, 'rt', newline='') as fh:
        lines = csv.reader(fh, delimiter='\t')
        header = next(lines, None)
        if header != list(biocore_tables.LOCI_COLUMNS):
            fail('{}: the header is {}, not the loci table\'s {}'.format(path, header, list(biocore_tables.LOCI_COLUMNS)))
        for number, fields in enumerate(lines, 2):
            if len(fields) != len(header):
                fail('{}: line {} has {} fields, the header has {}'.format(path, number, len(fields), len(header)))
            row = dict(zip(header, fields))
            if row['class'] != MIRNA:
                continue
            key = (row['sequence'], ids.get(row['candidate']))
            if key in pairs:
                out.append(key + (row['reference'], row['start'], row['end'], row['strand']))
                found.add(key)
    missing = sorted(pairs - found)
    if missing:
        fail('{}: {} mirGFF3 reads and matures have no locus, e.g. {}'.format(path, len(missing), missing[0]))
    return out


def arm_loci(path):
    """{arm feature: [(seqid, start, end, strand, hairpin start, hairpin end)]}: each locus of a mature arm in the
    miRBase GFF3 the feature table's arms come from (--mirbase-gff; extended_features.py names an arm `<mature
    accession>@<hairpin accession>`, the hairpin as its Derives_from names it), with its hairpin's annotated locus there:
    the hairpin's miRNA_primary_transcript rows (by accession) on the arm's sequence and strand that hold the arm.
    Containment, not Derives_from, links an arm to its locus: the rat placement names every locus of a hairpin by its
    bare accession. An arm in no row of its hairpin gets no hairpin locus there; in two (a repeat's overlapping loci),
    both."""
    accession_of, hairpins, arms = {}, collections.defaultdict(list), []
    with open(path) as fh:
        for number, line in enumerate(fh, 1):
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                fail('{} line {}: not a GFF3 row'.format(path, number))
            attributes = dict(part.split('=', 1) for part in fields[8].strip().rstrip(';').split(';') if '=' in part)
            if fields[2] in ('miRNA_primary_transcript', 'miRNA') and not all(attributes.get(k) for k in ('ID', 'Alias')):
                fail('{} line {}: no ID or Alias'.format(path, number))
            if fields[2] == 'miRNA_primary_transcript':
                accession_of[attributes['ID']] = accession_of[attributes['Alias']] = attributes['Alias']
                hairpins[attributes['Alias']].append((fields[0], int(fields[3]), int(fields[4]), fields[6]))
            elif fields[2] == 'miRNA':
                arms.append((attributes['Alias'], attributes.get('Derives_from', ''), fields[0], int(fields[3]), int(fields[4]), fields[6]))
    out = collections.defaultdict(list)
    for mature, parent, seqid, start, end, strand in arms:
        hairpin = accession_of.get(parent, parent)
        out['{}@{}'.format(mature, hairpin)] += [(seqid, start, end, strand, first, last) for ref, first, last, on in hairpins[hairpin]
                                                 if (ref, on) == (seqid, strand) and first <= start and end <= last]
    return out


def read_arms(paths, reads):
    """{read: {arm feature}} of `reads` from the assignments' arms column: a miRNA read's arms that remain after
    biocore_assign.py's narrowing (step 2), the arms its loci (--loci) are on."""
    out = collections.defaultdict(set)
    for path in paths:
        with gzip.open(path, 'rt', newline='') as fh:
            reader = csv.DictReader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)
            if 'arms' not in (reader.fieldnames or ()):
                fail('{}: no arms column'.format(path))
            for row in reader:
                if row['sequence'] in reads and row['arms']:
                    out[row['sequence']].update(row['arms'].split(','))
    return out


def same_sequence(reference, seqid):
    """Whether a GFF3 sequence is the genome's `reference`, as extended_features.py names the arms' sequences: its own
    name, with `chr`, or `chrM` for MT."""
    return seqid in (reference, 'chr' + reference) or (reference == 'MT' and seqid == 'chrM')


def crossing(length, locus, span, hairpin_length):
    """(start, end, cigar) on the hairpin of a read of `length` at `locus` (start, end, strand) that runs past an end of
    the hairpin at `span` (start, end): its bases on the hairpin and the others soft-clipped; None when the read lies
    within the hairpin, misses it, or its locus is not ungapped (another length than the read's)."""
    (start, end, strand), (first, last) = locus, span
    if end - start + 1 != length or end < first or start > last or (start >= first and end <= last):
        return None
    a, b = (start - first + 1, end - first + 1) if strand == '+' else (last - end + 1, last - start + 1)
    on_start, on_end = max(a, 1), min(b, hairpin_length)
    return on_start, on_end, mirgff3.clipped(on_start - a, on_end - on_start + 1, b - on_end)


def crossings(rows, loci, arms_of, arms, at_arms, features, sequences):
    """Replaces the hairpin coordinates of the rows without placement whose read runs past the end of a hairpin of its
    mature (#700), by the read's genome loci (`loci`, isomir_loci()'s rows) against the annotated hairpin loci of the
    arms it was assigned by there: the read's arms (`arms_of`, read_arms()) of the row's mature (`arms`, arm_hairpins())
    whose locus (`at_arms`, arm_loci()) the read's locus overlaps on its strand, on a hairpin of the feature (`features`,
    mirna_features(): the hairpins that hold its sequence). A hairpin locus of another length than the hairpin's
    sequence (`sequences`) takes no part. A read that lies within such a hairpin locus at any of its loci keeps
    mirgff3.locate()'s position; of several crossings, the one with the most bases on the hairpin, then by hairpin and
    start. Returns the rows replaced."""
    at = collections.defaultdict(list)
    for read, mirna, reference, start, end, strand in loci:
        at[(read, mirna)].append((reference, int(start), int(end), strand))
    replaced = 0
    for row in rows:
        if row['placement'] == mirgff3.PLACED:
            continue
        feature = features[row['mirna']]
        on = [(hairpin, at_arms.get(arm, ())) for arm in sorted(arms_of.get(row['read'], ()))
              for accession, hairpin in [arms[arm]] if accession == feature['accession'] and hairpin in feature['hairpins']]
        found, inside = [], False
        for reference, start, end, strand in at[(row['read'], row['mirna'])]:
            for hairpin, places in on:
                for seqid, arm_start, arm_end, arm_strand, first, last in places:
                    if arm_strand != strand or not same_sequence(reference, seqid) or end < arm_start or start > arm_end or \
                            last - first + 1 != len(sequences[hairpin]):
                        continue
                    if first <= start and end <= last:
                        inside = True
                        continue
                    clip = crossing(len(row['read']), (start, end, strand), (first, last), len(sequences[hairpin]))
                    if clip:
                        found.append((-(clip[1] - clip[0] + 1), hairpin) + clip)
        if found and not inside:
            _, row['hairpin'], row['start'], row['end'], row['cigar'] = min(found)
            replaced += 1
    return replaced


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--assigned', nargs='+', required=True)
    parser.add_argument('--samples', nargs='+', required=True)
    parser.add_argument('--tool', action='append', required=True)
    for option in ('--features', '--mirbase-gff', '--mature', '--hairpins', '--release', '--loci', '--gff', '--mirna-features',
                   '--reference', '--isomir-loci', '--hairpin-table'):
        parser.add_argument(option, required=True)
    args = parser.parse_args(argv)
    if len(args.samples) != len(args.assigned) or len(set(args.samples)) != len(args.samples):
        fail('give one distinct sample name per assignment file ({} names, {} files)'.format(len(args.samples), len(args.assigned)))
    ids = biocore_tables.mirna_ids(args.features)
    hairpin_records = records(args.hairpins, 0)
    features, hairpins = mirna_features(ids, matures(args.features), records(args.mature, 1), hairpin_records)
    placing = {k: {'kind': f['kind'], 'sequence': f['sequence'], 'hairpins': f['hairpins']} for k, f in features.items()}
    totals = [0.0] * len(args.samples)
    try:
        rows = mirgff3.isomir_rows(counted(args.assigned, biocore_tables.alone_reads(args.assigned), ids, totals), placing, hairpins)
    except ValueError as error:
        fail(str(error))
    written = [0.0] * len(args.samples)
    for row in rows:
        for j, reads in row['counts'].items():
            written[j] += reads
    for sample, a, b in zip(args.samples, totals, written):
        if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-6):
            fail('sample {}: {!r} miRNA reads in the assignment, {!r} in the mirGFF3'.format(sample, a, b))
    loci = isomir_loci(args.loci, ids, {(row['read'], row['mirna']) for row in rows})
    unplaced = {row['read'] for row in rows if row['placement'] != mirgff3.PLACED}
    crossings(rows, loci, read_arms(args.assigned, unplaced), arm_hairpins(args.features), arm_loci(args.mirbase_gff), features, hairpins)
    header = ['REFERENCE: {} sha256 {}; {} sha256 {}'.format(os.path.basename(args.mature), sha256(args.mature),
                                                            os.path.basename(args.hairpins), sha256(args.hairpins)),
              mirgff3.window_header()]
    mirgff3.write(args.gff + '.tmp', rows, args.samples, DATABASE, args.release, args.tool, header)
    with open(args.mirna_features + '.tmp', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(unitas_mirgff3.FEATURE_COLUMNS)
        for f in features.values():
            writer.writerow([f['mirna_id'], f['kind'], f['name'], f['accession'], f['mirbase_name'], f['mirbase_accession'],
                             f['sequence'], ','.join(f['hairpins']), f['mirbase_hairpins'], f['hairpin_accessions'], f['arm'],
                             f['same_sequence'], str(f['route_reads'])])
    with open(args.reference + '.tmp', 'w', newline='') as out:
        out.write('field\tvalue\tsource\n')
        for row in (('mirna_database', DATABASE, 'fixed'), ('mirna_release', args.release, 'db.mirbase.release'),
                    ('mature_sha256', sha256(args.mature), os.path.basename(args.mature)),
                    ('hairpin_sha256', sha256(args.hairpins), os.path.basename(args.hairpins))):
            out.write('\t'.join(row) + '\n')
    with open(args.isomir_loci + '.tmp', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(LOCI_COLUMNS)
        writer.writerows(loci)
    try:
        mirgff3.write_hairpins(args.hairpin_table + '.tmp', features, hairpins, {h: [hairpin_records[h][:2]] for h in hairpins})
    except ValueError as error:
        fail(str(error))
    for path in (args.gff, args.mirna_features, args.reference, args.isomir_loci, args.hairpin_table):
        os.replace(path + '.tmp', path)


if __name__ == '__main__':
    main()
