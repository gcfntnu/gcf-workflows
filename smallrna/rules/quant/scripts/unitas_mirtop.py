#!/usr/bin/env python
"""The route's mirGFF3 as mirtop reads it (#549): miRBase IDs, whole read counts and UIDs.

The workflow's mirGFF3 (unitas_mirgff3.py) names reads by the route's features and hairpins, and gives each row the
read's share of its counts (`weight`), so mirtop's database-dependent commands (`mirtop export`, which isomiRs reads,
and `mirtop counts --add-extra`) find none of its rows. This writes a copy for mirtop from it, for a miRBase dump:
- seqid and Parent are the miRBase hairpin the read is on: of the release's hairpins with the sequence of the route's
  hairpin (hairpin.fa, joined by sequence as unitas_mirgff3.py joins them), the first by ID whose miRNA lines in the
  miRBase GFF3 name the feature's mature (`mirbase_name`); else the first that names a mature of the same sequence; a
  hairpin that annotates the mature where the read's mature starts (read start minus iso_5p) first, #579. Name
  is that mature's miRBase ID: miRBase annotates identical matures (hsa-miR-199a-3p and hsa-miR-199b-3p) each on its
  own hairpins, while the route counts the sequence under one of them wherever the read lies. Start and end stay, as
  the sequences are the same;
- Expression is the read's whole count in each sample, on every miRNA it is on (mirtop's convention; `Hits` says on
  how many, and `weight` keeps the read's share on this one), so mirtop's per-miRNA sums count a multi-hit read
  fully on each: its shares summed over its rows, which follow each other in the input (one read is held at a time,
  #579; two passes, the first for the header's counts, #581 review);
- UID is mirtop's sequence code (mirtop.mirna.realign.make_id, after MINTplates), checked to decode to the read.
The route's own feature and hairpin stay as `mirna_id` and `hairpin_id`. Rows mirtop cannot take are left out, and
counted in the header (`## MIRTOP:`): reads with a base other than A, C, G or T (no UID; mirtop stops on them), features
without a miRBase name (hairpin arms without a mature), and matures the miRBase GFF3 does not annotate on the read's
hairpin, under their name or another of their sequence (a mature that lies inside, or overlaps, another one annotated
there, or that the GFF3 annotates on no hairpin), and placed reads whose mature lies elsewhere on the hairpin than
miRBase annotates it (a hairpin that holds the sequence twice). A read count that is not a whole number stops the
script.

Usage: unitas_mirtop.py --gff unitas.mirgff3.gff --features unitas_mirna_features.tsv --dump DIR --organism ORG
                        --mirbase-hairpins hairpin.fa --mirbase-gff genes.gff3 --output OUT.gff
"""
import argparse
import collections
import csv
import math
import os
import re
import sys
from urllib.parse import unquote

import mirgff3
import unitas_mirgff3

ACGT = frozenset('ACGT')


def fail(message):
    unitas_mirgff3.fail(message)


def matures_on_hairpins(path):
    """{hairpin Name: {(mature Name, MIMAT accession): {1-based start on the hairpin}}} of a miRBase GFF3: miRNA lines
    by their Derives_from primary transcript, with the mature's start counted from the hairpin's 5' end (strand-aware).
    A name can stand for matures of several accessions, so a mature is matched by both. A hairpin at several loci can
    have primary transcripts with suffixed IDs (MI0000001_2, Alias MI0000001), and a mature can name either ID: it takes
    every locus of that accession (the named record's Alias) on its chromosome and strand that contains it (#579, #581
    review). A mature no such locus contains gets no start, so the start of its reads is not checked."""
    primary, derived, accession_of = {}, collections.defaultdict(lambda: collections.defaultdict(set)), {}
    loci = collections.defaultdict(list)   # accession -> primary IDs
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(cols) != 9:
                continue
            attrs = dict(a.split('=', 1) for a in cols[8].split(';') if '=' in a)
            if cols[2] == 'miRNA_primary_transcript':
                primary[attrs['ID']] = (attrs['Name'], cols[0], int(cols[3]), int(cols[4]), cols[6])
                accession_of[attrs['ID']] = attrs.get('Alias') or attrs['ID'].split('_')[0]
                for accession in {attrs['ID'], attrs['ID'].split('_')[0], attrs.get('Alias', attrs['ID'])}:
                    loci[accession].append(attrs['ID'])
            elif cols[2] == 'miRNA' and 'Derives_from' in attrs:
                accession = attrs.get('Alias') or attrs['ID'].split('_')[0]  # ID: MIMAT..._1 on a second locus
                derived[attrs['Derives_from']][(attrs['Name'], accession)].add((cols[0], int(cols[3]), int(cols[4]), cols[6]))
    out = collections.defaultdict(lambda: collections.defaultdict(set))
    for parent, matures in derived.items():
        for key, spans in matures.items():
            siblings = list(dict.fromkeys(loci.get(accession_of.get(parent, parent), [])))   # the named record's Alias
            for chrom, s, e, strand in spans:
                held = [p for p in siblings if primary[p][1:2] == (chrom,) and primary[p][4] == strand
                        and primary[p][2] <= s and e <= primary[p][3]]
                name = primary[held[0]][0] if held else primary[parent][0] if parent in primary else primary[siblings[0]][0] if siblings else None
                if name is None:
                    continue
                starts = out[name][key]   # the mature is on the hairpin even when no locus gives its start
                for p in held:   # every locus that holds it, whatever the GFF's row order (#581 review)
                    _, _, start, end, _ = primary[p]
                    starts.add(s - start + 1 if strand != '-' else end - e + 1)
    return out


def choose_parent(candidates, matures, feature, sequence_of, at=None):
    """(miRBase hairpin, mature name, mature accession) for a read of `feature` on the route hairpin whose release
    hairpins are `candidates` (in order): the first that the GFF3 (`matures`, from matures_on_hairpins) gives the
    feature's mature, by name and accession; else the first that it gives a mature of the feature's sequence
    (`sequence_of` {MIMAT accession: sequence}), named after that mature. None when there is neither. With `at`, the
    read's mature start on the hairpin, a hairpin that annotates the mature there (or at no known start) comes first,
    in that same order (#579: release hairpins of one sequence can annotate the mature at different places)."""
    own = (feature['mirbase_name'], feature['mirbase_accession'])

    def rank(hairpin, key):   # 0: the mature starts where the read's does; 1: no start known; 2: it starts elsewhere
        starts = matures[hairpin][key]
        return 0 if at is None or at in starts else 1 if not starts else 2

    for tier in (0, 1, 2):   # an exact start on any candidate before an unknown one (#581 review)
        for hairpin in candidates:
            if own in matures.get(hairpin, ()) and rank(hairpin, own) <= tier:
                return hairpin, own[0], own[1]
        for hairpin in candidates:
            same = sorted((name, accession) for name, accession in matures.get(hairpin, ())
                          if feature['sequence'] and sequence_of.get(accession) == feature['sequence']
                          and rank(hairpin, (name, accession)) <= tier)
            if same:
                return (hairpin,) + same[0]
    return None


def mature_start(cols, values):
    """The 1-based start on the hairpin of the mature a placed read was placed on (read start minus iso_5p), or None
    for a read without placement."""
    if values.get('placement', mirgff3.PLACED) != mirgff3.PLACED:
        return None
    shift = re.search(r'iso_5p:([+-]?\d+)', values.get('Variant', ''))
    return int(cols[3]) - (int(shift.group(1)) if shift else 0)


def attributes(text):
    return [(k, unquote(v)) for k, _, v in (a.partition('=') for a in text.split(';') if a)]


def whole_counts(totals, rows, where):
    """The read's whole count per sample from its shares summed over its `rows`; stops unless whole. The shares are
    written exactly (repr), so the only error is the roundoff of `rows` products and sums: a few ulps per row, whatever
    the number of samples."""
    ulps = 16 * (rows + 2) * sys.float_info.epsilon
    out = []
    for count in totals:
        if not math.isclose(count, round(count), rel_tol=0, abs_tol=ulps * max(1.0, abs(count))):
            fail('{}: the read count {!r} is not a whole number; mirtop needs whole read counts'.format(where, count))
        out.append(str(int(round(count))))
    return ','.join(out)


def convert(lines, features, parent_of, uid, emit=None):
    """(header lines, body lines, left-out counts) for mirtop from the lines of the route's mirGFF3. `features` is
    {mirna_id: feature row}, `parent_of(route hairpin, feature row, mature start)` the miRBase hairpin, the mature's name
    on it and the starts on the hairpin miRBase annotates it at (empty: not known), or None; `uid(read)` the UID. A
    placed read whose mature lies elsewhere on the hairpin than miRBase annotates it (a hairpin that holds the sequence
    twice) is left out: renaming it would put the named mature at the wrong offset (#575 review).

    A read's whole count per sample is its shares summed over its rows, those left out included (#575 review): the rows
    of a read follow each other (mirgff3.write sorts them by read), so one read is held at a time (#579), and the input
    stops if a read comes back. With `emit`, body lines go to emit(line) as they are made, and the body returned is
    empty; else it is the list of them."""
    header, body = [], []
    emit = emit or body.append
    left_out = collections.Counter()
    seen, group = set(), []

    def flush():
        if not group:
            return
        read = group[0][2]['Read']
        totals, whole = None, None
        for number, cols, values, attrs in group:
            totals = [a + float(b) for a, b in zip(totals, values['Expression'].split(','))] if totals else \
                [float(b) for b in values['Expression'].split(',')]
        for number, cols, values, attrs in group:
            mirna_id, hairpin = values['Name'], values['Parent']
            feature = features.get(mirna_id)
            if feature is None:
                fail('line {}: {} is not in the feature table'.format(number, mirna_id))
            if not set(read) <= ACGT:
                left_out['reads with a base other than A, C, G or T'] += 1
                continue
            if not feature['mirbase_name']:
                left_out['features without a miRBase name'] += 1
                continue
            at = mature_start(cols, values)
            found = parent_of(hairpin, feature, at)
            if found is None:
                left_out['matures miRBase does not annotate on the read\'s hairpin'] += 1
                continue
            parent, name, starts = found
            if starts and at is not None and at not in starts:
                left_out['reads placed on a copy of the mature miRBase does not annotate on the hairpin'] += 1
                continue
            if whole is None:
                whole = whole_counts(totals, len(group), 'line {} ({}, {})'.format(number, read, mirna_id))
            out = [('UID', uid(read))]
            for key, value in attrs:
                out.append((key, name if key == 'Name' else parent if key == 'Parent' else whole if key == 'Expression' else value))
            out += [('mirna_id', mirna_id), ('hairpin_id', hairpin)]
            cols = [mirgff3.escape(parent)] + cols[1:8] + [';'.join('{}={}'.format(k, mirgff3.escape(v)) for k, v in out)]
            emit('\t'.join(cols))
        group.clear()

    for number, line in enumerate(lines, 1):
        line = line.rstrip('\n')
        if line.startswith('#'):
            header.append(line)
            continue
        if not line:
            continue
        cols = line.split('\t')
        attrs = attributes(cols[8])
        values = dict(attrs)
        if group and values['Read'] != group[0][2]['Read']:
            flush()
        if not group:
            if values['Read'] in seen:
                fail('line {}: {} comes back after other reads; the mirGFF3 must have the rows of a read together'.format(number, values['Read']))
            seen.add(values['Read'])
        group.append((number, cols, values, attrs))
    flush()
    return header, body, left_out


def mirtop_uid():
    """mirtop's UID for a read, checked to decode back to it."""
    try:
        from mirtop.mirna.realign import make_id, read_id
    except ImportError:
        fail('mirtop is not installed: its UIDs (mirtop.mirna.realign.make_id) are required')

    def uid(read):
        code = make_id(read)
        if not code or read_id(code) != read:
            fail('{}: mirtop UID {!r} does not decode to the read'.format(read, code))
        return code
    return uid


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    for name in ('gff', 'features', 'dump', 'organism', 'mirbase-hairpins', 'mirbase-gff', 'output'):
        parser.add_argument('--' + name, required=True)
    args = parser.parse_args(argv)

    with open(args.features, newline='') as fh:
        features = {row['mirna_id']: row for row in csv.DictReader(fh, delimiter='\t')}
    _, hairpins = unitas_mirgff3.dump_hairpins(args.dump)
    on_release = unitas_mirgff3.release_hairpins(args.mirbase_hairpins, args.organism.lower(), hairpins)
    matures = matures_on_hairpins(args.mirbase_gff)
    sequence_of = {f['mirbase_accession']: f['sequence'] for f in features.values() if f['mirbase_accession']}

    def parent_of(hairpin, feature, at=None):
        chosen = choose_parent([mirbase_id for mirbase_id, _ in on_release.get(hairpin, [])], matures, feature, sequence_of, at)
        if chosen is None:
            return None
        parent, name, accession = chosen
        return parent, name, matures[parent].get((name, accession), set())

    # two passes over the route's mirGFF3 (#579, #581 review): the first counts the rows and those left out, for the
    # header; the second writes the header and the body into a temporary file beside the output, renamed over it when
    # complete, so one copy is on disk at a time and a failure leaves no partial output. The second pass must find the
    # header, rows and omissions of the first: an input changed in between stops the run
    written = [0, 0]

    def count(line, which=0):
        written[which] += 1
    with open(args.gff) as fh:
        header, _, left_out = convert(fh, features, parent_of, lambda read: '', count)
    if not any(h.startswith('## source-ontology: miRBase') for h in header):
        fail('{}: not from a miRBase dump; the mirtop copy needs miRBase names'.format(args.gff))
    note = '## MIRTOP: for mirtop (miRBase Name and Parent, whole read counts, UID); {} rows; left out: {}'.format(
        written[0], ', '.join('{} rows of {}'.format(n, k) for k, n in sorted(left_out.items())) or 'none')
    extra = '## MIRTOP_REFERENCE: {} sha256 {}; {} sha256 {}'.format(
        args.mirbase_hairpins.split('/')[-1], unitas_mirgff3.sha256(args.mirbase_hairpins),
        args.mirbase_gff.split('/')[-1], unitas_mirgff3.sha256(args.mirbase_gff))
    coldata = [h for h in header if h.startswith('## COLDATA')]
    output = os.path.abspath(args.output)
    partial = os.path.join(os.path.dirname(output), '.{}.{}.partial'.format(os.path.basename(output), os.getpid()))
    try:
        # mode 0666 less the umask, as for any output (mkstemp's 0600 would make a shared export owner-only; #581 review)
        with os.fdopen(os.open(partial, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666), 'w') as out, open(args.gff) as fh:
            for line in [h for h in header if not h.startswith('## COLDATA')] + [note, extra] + coldata:
                out.write(line + '\n')

            def write(line):
                count(line, 1)
                out.write(line + '\n')
            again, _, left_again = convert(fh, features, parent_of, mirtop_uid(), write)
        if (again, written[1], left_again) != (header, written[0], left_out):
            fail('{}: changed while it was converted (header, rows or rows left out differ between the two passes)'.format(args.gff))
        os.replace(partial, output)
    finally:
        if os.path.exists(partial):
            os.remove(partial)


if __name__ == '__main__':
    sys.exit(main())
