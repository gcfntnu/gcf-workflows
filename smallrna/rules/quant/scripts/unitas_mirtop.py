#!/usr/bin/env python
"""The route's mirGFF3 as mirtop reads it (#549): miRBase IDs, whole read counts and UIDs.

The workflow's mirGFF3 (unitas_mirgff3.py) names reads by the route's features and hairpins, and gives each row the
read's share of its counts (`weight`), so mirtop's database-dependent commands (`mirtop export`, which isomiRs reads,
and `mirtop counts --add-extra`) find none of its rows. This writes a copy for mirtop from it, for a miRBase dump:
- seqid and Parent are the miRBase hairpin the read is on: of the release's hairpins with the sequence of the route's
  hairpin (hairpin.fa, joined by sequence as unitas_mirgff3.py joins them), the first by ID whose miRNA lines in the
  miRBase GFF3 name the feature's mature (`mirbase_name`); else the first that names a mature of the same sequence. Name
  is that mature's miRBase ID: miRBase annotates identical matures (hsa-miR-199a-3p and hsa-miR-199b-3p) each on its
  own hairpins, while the route counts the sequence under one of them wherever the read lies. Start and end stay, as
  the sequences are the same;
- Expression is the read's whole count in each sample, on every miRNA it is on (mirtop's convention; `Hits` says on
  how many, and `weight` keeps the read's share on this one), so mirtop's per-miRNA sums count a multi-hit read
  fully on each;
- UID is mirtop's sequence code (mirtop.mirna.realign.make_id, after MINTplates), checked to decode to the read.
The route's own feature and hairpin stay as `mirna_id` and `hairpin_id`. Rows mirtop cannot take are left out, and
counted in the header (`## MIRTOP:`): reads with a base other than A, C, G or T (no UID; mirtop stops on them), features
without a miRBase name (hairpin arms without a mature), and matures the miRBase GFF3 does not annotate on the read's
hairpin, under their name or another of their sequence (a mature that lies inside, or overlaps, another one annotated
there, or that the GFF3 annotates on no hairpin). A read
count that is not a whole number stops the script.

Usage: unitas_mirtop.py --gff unitas.mirgff3.gff --features unitas_mirna_features.tsv --dump DIR --organism ORG
                        --mirbase-hairpins hairpin.fa --mirbase-gff genes.gff3 --output OUT.gff
"""
import argparse
import collections
import csv
import math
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
    A name can stand for matures of several accessions, so a mature is matched by both."""
    primary, derived = {}, collections.defaultdict(lambda: collections.defaultdict(set))
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(cols) != 9:
                continue
            attrs = dict(a.split('=', 1) for a in cols[8].split(';') if '=' in a)
            if cols[2] == 'miRNA_primary_transcript':
                primary[attrs['ID']] = (attrs['Name'], int(cols[3]), int(cols[4]))
            elif cols[2] == 'miRNA' and 'Derives_from' in attrs:
                accession = attrs.get('Alias') or attrs['ID'].split('_')[0]  # ID: MIMAT..._1 on a second locus
                derived[attrs['Derives_from']][(attrs['Name'], accession)].add((int(cols[3]), int(cols[4]), cols[6]))
    out = collections.defaultdict(lambda: collections.defaultdict(set))
    for parent, matures in derived.items():
        if parent in primary:
            name, start, end = primary[parent]
            for key, spans in matures.items():
                out[name][key] |= {s - start + 1 if strand != '-' else end - e + 1 for s, e, strand in spans}
    return out


def choose_parent(candidates, matures, feature, sequence_of):
    """(miRBase hairpin, mature name, mature accession) for a read of `feature` on the route hairpin whose release
    hairpins are `candidates` (in order): the first that the GFF3 (`matures`, from matures_on_hairpins) gives the
    feature's mature, by name and accession; else the first that it gives a mature of the feature's sequence
    (`sequence_of` {MIMAT accession: sequence}), named after that mature. None when there is neither."""
    own = (feature['mirbase_name'], feature['mirbase_accession'])
    for hairpin in candidates:
        if own in matures.get(hairpin, ()):
            return hairpin, own[0], own[1]
    for hairpin in candidates:
        same = sorted((name, accession) for name, accession in matures.get(hairpin, ())
                      if feature['sequence'] and sequence_of.get(accession) == feature['sequence'])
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


def read_totals(lines):
    """{read: ([count per sample], rows)}: each read's counts summed over its rows in the route's mirGFF3, the rows
    mirtop leaves out included. A read's rows share its reads between its miRNAs (unitas_mirgff3.assign), so the sums
    are its whole counts per sample, in every sample independently (#575 review)."""
    out = {}
    for line in lines:
        if line.startswith('#') or not line.strip():
            continue
        values = dict(attributes(line.rstrip('\n').split('\t')[8]))
        counts = [float(v) for v in values['Expression'].split(',')]
        total, rows = out.get(values['Read'], ([0.0] * len(counts), 0))
        out[values['Read']] = ([a + b for a, b in zip(total, counts)], rows + 1)
    return out


def whole_counts(totals, rows, where):
    """The read's whole count per sample from its summed shares (read_totals); stops unless whole. The shares are
    written exactly (repr), so the only error is the roundoff of `rows` products and sums: a few ulps per row, whatever
    the number of samples."""
    ulps = 16 * (rows + 2) * sys.float_info.epsilon
    out = []
    for count in totals:
        if not math.isclose(count, round(count), rel_tol=0, abs_tol=ulps * max(1.0, abs(count))):
            fail('{}: the read count {!r} is not a whole number; mirtop needs whole read counts'.format(where, count))
        out.append(str(int(round(count))))
    return ','.join(out)


def convert(lines, features, parent_of, uid):
    """(header lines, body lines, left-out counts) for mirtop from the lines of the route's mirGFF3. `features` is
    {mirna_id: feature row}, `parent_of(route hairpin, feature row)` the miRBase hairpin, the mature's name on it and
    the starts on the hairpin miRBase annotates it at (empty: not known), or None; `uid(read)` the UID. A placed read
    whose mature lies elsewhere on the hairpin than miRBase annotates it (a hairpin that holds the sequence twice) is
    left out: renaming it would put the named mature at the wrong offset (#575 review)."""
    header, body = [], []
    left_out = collections.Counter()
    lines = list(lines)
    totals = read_totals(lines)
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
        read, mirna_id, hairpin = values['Read'], values['Name'], values['Parent']
        feature = features.get(mirna_id)
        if feature is None:
            fail('line {}: {} is not in the feature table'.format(number, mirna_id))
        if not set(read) <= ACGT:
            left_out['reads with a base other than A, C, G or T'] += 1
            continue
        name = feature['mirbase_name']
        if not name:
            left_out['features without a miRBase name'] += 1
            continue
        found = parent_of(hairpin, feature)
        if found is None:
            left_out['matures miRBase does not annotate on the read\'s hairpin'] += 1
            continue
        parent, name, starts = found
        at = mature_start(cols, values)
        if starts and at is not None and at not in starts:
            left_out['reads placed on a copy of the mature miRBase does not annotate on the hairpin'] += 1
            continue
        expression = whole_counts(*totals[read], 'line {} ({}, {})'.format(number, read, mirna_id))
        out = [('UID', uid(read))]
        for key, value in attrs:
            if key == 'Name':
                value = name
            elif key == 'Parent':
                value = parent
            elif key == 'Expression':
                value = expression
            out.append((key, value))
        out += [('mirna_id', mirna_id), ('hairpin_id', hairpin)]
        cols[0] = mirgff3.escape(parent)
        cols[8] = ';'.join('{}={}'.format(k, mirgff3.escape(v)) for k, v in out)
        body.append('\t'.join(cols))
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

    def parent_of(hairpin, feature):
        chosen = choose_parent([mirbase_id for mirbase_id, _ in on_release.get(hairpin, [])], matures, feature, sequence_of)
        if chosen is None:
            return None
        parent, name, accession = chosen
        return parent, name, matures[parent].get((name, accession), set())

    with open(args.gff) as fh:
        header, body, left_out = convert(fh, features, parent_of, mirtop_uid())
    if not any(h.startswith('## source-ontology: miRBase') for h in header):
        fail('{}: not from a miRBase dump; the mirtop copy needs miRBase names'.format(args.gff))
    note = '## MIRTOP: for mirtop (miRBase Name and Parent, whole read counts, UID); {} rows; left out: {}'.format(
        len(body), ', '.join('{} rows of {}'.format(n, k) for k, n in sorted(left_out.items())) or 'none')
    extra = '## MIRTOP_REFERENCE: {} sha256 {}; {} sha256 {}'.format(
        args.mirbase_hairpins.split('/')[-1], unitas_mirgff3.sha256(args.mirbase_hairpins),
        args.mirbase_gff.split('/')[-1], unitas_mirgff3.sha256(args.mirbase_gff))
    coldata = [h for h in header if h.startswith('## COLDATA')]
    with open(args.output, 'w') as out:
        for line in [h for h in header if not h.startswith('## COLDATA')] + [note, extra] + coldata + body:
            out.write(line + '\n')


if __name__ == '__main__':
    sys.exit(main())
