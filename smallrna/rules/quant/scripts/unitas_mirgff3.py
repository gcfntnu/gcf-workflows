#!/usr/bin/env python
"""UNITAS's species miRNA reads as mirGFF3, and the miRNA features of its reference (#549).

Reads each sample's unitas.miR-table_<Species>.txt (the directory name is the sample) and the reference dump the run
used, and writes:
- the mirGFF3 (mirgff3.py): one line per read sequence and miRNA feature. UNITAS lists the read without its
  non-templated 3' tail, with the reads split by tail (`+N0-3'` none, `A-tailed_reads`, ...); each read is rebuilt as
  the sequence plus its tail, as the benchmark's adapters.unitas_isomirs does, and placed by mirgff3.place();
- the feature table of the `mirna` modality: every mature miRNA of the organism in the dump (miRBase_mature, or
  MirGeneDB's mature and star sequences in a MirGeneDB dump), with the hairpins that hold it, and a feature for each
  hairpin arm (`<hairpin>-5p`, `<hairpin>-3p`) without exactly one mature sequence (by position, as UNITAS tells the
  arms apart), unless a mature has that name.

Which reads count, and on which miRNA, stays UNITAS's decision. UNITAS names a read that is a mature sequence (or one
with a 3' tail) after that mature, and any other read after the hairpin and arm it placed it on (`<hairpin>-5p`, with
`(<position><ref>-><alt>)` for internal mismatches). Both are taken as its simplified table takes them (unitas.pl: the
name up to its arm), and a hairpin-arm name goes to the mature on that arm: the only one; of several, the one the read
places on best; with none (or none that the read places on), the arm feature. A name that is neither stops the script.

UNITAS gives a read with several best hairpin hits to its first target, its count divided over the hits but listed
under one name, so the hits are not in its table. A read equal to several mature sequences (miRNAs with identical
mature sequences) goes to the last of them in the dump's mature file: `route_reads` is false for the others, whose
own sequence's reads are counted under that name, and a hairpin arm resolves to it as well; a row that UNITAS names
after one of the others (its hairpin arm's name can be that mature's name) still counts there.

The script stops when a row's tail columns do not add up to its total, or when the reads per name and sample differ
from UNITAS's simplified table (mir_counts.tsv).

Usage: unitas_mirgff3.py --dump DIR --organism homo_sapiens --reference reference.tsv --mir-counts mir_counts.tsv
                         --tool LABEL --gff OUT.gff --features OUT.tsv miR-table...
"""
import argparse
import collections
import csv
import hashlib
import math
import os
from pathlib import Path
import re
import sys

import mirgff3

FEATURE_COLUMNS = ['mirna_id', 'kind', 'name', 'accession', 'sequence', 'hairpins', 'arm', 'same_sequence', 'route_reads']
ARM_NAME = re.compile(r'(.+)-([35]p)')


def fail(message):
    sys.exit('unitas_mirgff3.py: ' + message)


def fasta(path):
    """[(header, DNA sequence)] in file order."""
    records, header, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                if header is not None:
                    records.append((header, ''.join(seq).upper().replace('U', 'T')))
                header, seq = line[1:], []
            elif line:
                seq.append(line)
    if header is not None:
        records.append((header, ''.join(seq).upper().replace('U', 'T')))
    return records


def dump_matures(dump, organism):
    """[(name, accession, sequence)] of the organism in the dump's miRBase_mature, in file order, as unitas.pl reads it:
    header fields `ID ACCESSION Genus species NAME`, the species from fields 3-4."""
    out = []
    for header, seq in fasta(Path(dump) / 'miRBase_mature'):
        head = header.split()
        if len(head) >= 5 and '{}_{}'.format(head[2], head[3]).lower() == organism:
            out.append((head[4], head[1], seq))
    if not out:
        fail('{}/miRBase_mature has no {} sequences'.format(dump, organism))
    return out


def dump_hairpins(dump):
    """{hairpin name: sequence} of the dump's species hairpins (`miRBase_hairpin_<Species>.fas`, `<name>_stem-loop`)."""
    found = [p for p in Path(dump).glob('miRBase_hairpin_*.fas') if not p.name.startswith('miRBase_hairpin_non-')]
    if len(found) != 1:
        fail('{}: expected one miRBase_hairpin_<Species>.fas, found {}'.format(dump, len(found)))
    hairpins = {}
    for header, seq in fasta(found[0]):
        name = header.split()[0].replace('_stem-loop', '')
        if name in hairpins:
            fail('{}: hairpin {} twice'.format(found[0], name))
        hairpins[name] = seq
    return found[0], hairpins


def arm_of(start, length, hairpin_length):
    """5p or 3p, as unitas.pl names a hit (its start plus half its length in the hairpin's first half: 5p)."""
    return '5p' if start + length / 2 <= hairpin_length / 2 else '3p'


def features(matures, hairpins):
    """{feature id: feature} of the mirna modality (FEATURE_COLUMNS, hairpins as a list), and {(hairpin, arm):
    [mature names]}, one name per mature sequence."""
    out, on_arm, by_seq = collections.OrderedDict(), collections.defaultdict(list), collections.defaultdict(list)
    for name, accession, seq in matures:
        if name in out:
            fail('mature {} twice in the dump'.format(name))
        holders = sorted(h for h, hseq in hairpins.items() if seq in hseq)
        if not holders:
            fail('mature {} ({}) is in no hairpin of the dump'.format(name, accession))
        arms = set()
        for h in holders:
            arm = arm_of(hairpins[h].find(seq), len(seq), len(hairpins[h]))
            on_arm[(h, arm)].append(name)
            arms.add(arm)
        by_seq[seq].append(name)
        out[name] = {'mirna_id': name, 'kind': 'mature', 'name': name, 'accession': accession, 'sequence': seq,
                     'hairpins': holders, 'arm': ','.join(sorted(arms))}
    for name, feature in out.items():
        same = by_seq[feature['sequence']]
        feature['same_sequence'] = ','.join(n for n in same if n != name)
        feature['route_reads'] = name == same[-1]  # unitas.pl keeps the last name of a sequence
    # Matures of one sequence count once on an arm, as the name UNITAS gives that sequence's reads.
    on_arm = {key: sorted({by_seq[out[n]['sequence']][-1] for n in names}) for key, names in on_arm.items()}
    for h in sorted(hairpins):
        for arm in ('5p', '3p'):
            if len(on_arm.get((h, arm), [])) != 1:
                name = '{}-{}'.format(h, arm)
                if name in out:
                    # A mature has the arm's name (its own label disagrees with the arm by position): rows of that
                    # name resolve to the mature first, so the arm feature could never get reads.
                    continue
                out[name] = {'mirna_id': name, 'kind': 'arm', 'name': name, 'accession': '', 'sequence': '',
                             'hairpins': [h], 'arm': arm, 'same_sequence': '', 'route_reads': True}
    return out, on_arm


def simplified(name):
    """The name as UNITAS's simplified table keys it (unitas.pl: s/3p.*$/3p/, then s/5p.*$/5p/)."""
    return re.sub(r'5p.*$', '5p', re.sub(r'3p.*$', '3p', name, count=1), count=1)


def resolve(name, read, feats, on_arm, hairpins):
    """The miRNA feature of a row named `name` (simplified, stripped) for its read."""
    if name in feats and feats[name]['kind'] == 'mature':
        return name
    match = ARM_NAME.fullmatch(name)
    if not match or match.group(1) not in hairpins:
        fail('{!r} is neither a mature miRNA nor a hairpin arm of the dump'.format(name))
    hairpin, arm = match.groups()
    candidates = on_arm.get((hairpin, arm), [])
    if len(candidates) == 1:
        return candidates[0]
    ranked = []
    for mature in candidates:
        p = mirgff3.place(read, feats[mature]['sequence'], {hairpin: hairpins[hairpin]})
        if p:
            ranked.append(((1 if p.snv_pos else 0, len(p.add), abs(p.iso_5p) + abs(p.iso_3p), mature), mature))
    return min(ranked)[1] if ranked else name


ROUTE_ROW_COLUMNS = ['route_name', 'route_sequence']  # the route-rows table: then one column of reads per sample

def table_rows(path):
    """[(route name, route sequence, [(read, count)], total_reads)] of a unitas.miR-table, each read rebuilt as the
    sequence plus its tail (reads with a count only); the reads add up to total_reads."""
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = next(reader, [])
        tails = [(c, c[:-len('-tailed_reads')]) for c in header if c.endswith('-tailed_reads')]
        if header[:4] != ['miR-name', 'sequence', 'total_reads', "+N0-3'"] or not tails:
            fail("{}: expected miR-name, sequence, total_reads, +N0-3' and the tail columns, got {}".format(path, header))
        col = {c: i for i, c in enumerate(header)}
        out = []
        for i, row in enumerate(reader, 2):
            if not row or not ''.join(row).strip():
                continue
            values = {c: float(row[col[c]] or 0) for c in ['total_reads', "+N0-3'"] + [c for c, _ in tails]}
            reads = [(row[1], values["+N0-3'"])] + [(row[1] + tail, values[c]) for c, tail in tails]
            total = sum(c for _, c in reads)
            if not math.isclose(total, values['total_reads'], rel_tol=1e-9, abs_tol=1e-6):
                fail("{}:{}: total_reads {!r}, but +N0-3' and the tails add up to {!r}".format(path, i, values['total_reads'], total))
            out.append((row[0], row[1], [(r, c) for r, c in reads if c], values['total_reads']))
    return out


def check_simplified(per_name, samples, path):
    """Stop unless the reads per simplified name and sample equal UNITAS's simplified table (mir_counts.tsv)."""
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    if rows[0][1:] != samples:
        fail('{}: samples {}, but the miR tables are {}'.format(path, rows[0][1:], samples))
    table = {row[0]: [float(v) for v in row[1:]] for row in rows[1:] if row}
    if set(table) != set(per_name):
        fail('{}: names differ from the miR tables: only in the table {}, only in the miR tables {}'.format(
            path, sorted(set(table) - set(per_name))[:5], sorted(set(per_name) - set(table))[:5]))
    for name, counts in per_name.items():
        for sample, a, b in zip(samples, counts, table[name]):
            if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-6):
                fail('{} in {}: the miR table rows add up to {!r}, the simplified table has {!r}'.format(name, sample, a, b))


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--dump', required=True, type=Path)
    parser.add_argument('--organism', required=True)
    parser.add_argument('--reference', required=True, help="unitas_reference.py's reference.tsv (miRNA database and release)")
    parser.add_argument('--mir-counts', required=True, help="mir_counts.tsv (unitas_mirtable.py), checked against the rows")
    parser.add_argument('--tool', required=True, help='the UNITAS image')
    parser.add_argument('--gff', required=True)
    parser.add_argument('--features', required=True)
    parser.add_argument('--route-rows', required=True, help="the route's own rows (name, sequence) with their reads per sample")
    parser.add_argument('tables', nargs='+')
    args = parser.parse_args(argv)

    with open(args.reference, newline='') as fh:
        reference = {row['field']: row['value'] for row in csv.DictReader(fh, delimiter='\t')}
    if reference.get('mirna_database') not in mirgff3.SOURCE_ONTOLOGY or not reference.get('mirna_release'):
        fail('{}: no mirna_database (mirbase or mirgenedb) and mirna_release'.format(args.reference))
    matures = dump_matures(args.dump, args.organism.lower())
    hairpin_file, hairpins = dump_hairpins(args.dump)
    feats, on_arm = features(matures, hairpins)

    samples = [os.path.basename(os.path.dirname(t)) for t in args.tables]
    if len(set(samples)) != len(samples):
        fail('sample directories are not unique: {}'.format(samples))
    # Counts per (read, miRNA, route row) as {sample index: count}: memory follows the reads, not reads by samples.
    counted, per_name, resolved = {}, collections.OrderedDict(), {}
    route_rows = collections.OrderedDict()  # (UNITAS name, sequence) -> reads per sample, the rows of its own tables
    for j, table in enumerate(args.tables):
        for route_name, route_sequence, reads, total in table_rows(table):
            key = simplified(route_name)
            per_name.setdefault(key, [0.0] * len(samples))[j] += total
            route_rows.setdefault((route_name, route_sequence), [0.0] * len(samples))[j] += total
            for read, count in reads:
                if (key, read) not in resolved:
                    resolved[(key, read)] = resolve(key.strip(), read, feats, on_arm, hairpins)
                counts = counted.setdefault((read, resolved[(key, read)], route_name, route_sequence), {})
                counts[j] = counts.get(j, 0.0) + count
    check_simplified(per_name, samples, args.mir_counts)
    placing = {k: {'kind': f['kind'], 'sequence': f['sequence'], 'hairpins': f['hairpins']} for k, f in feats.items()}
    rows = mirgff3.isomir_rows(((r, m, c, n, s) for (r, m, n, s), c in counted.items()), placing, hairpins)
    header = ['REFERENCE: miRBase_mature sha256 {}; {} sha256 {}'.format(sha256(args.dump / 'miRBase_mature'), hairpin_file.name, sha256(hairpin_file)),
              'PLACEMENT: gcf-workflows mirgff3.py, MAX_OFFSET {}, MAX_ADDED {}, MAX_SUBSTITUTIONS {}'.format(
                  mirgff3.MAX_OFFSET, mirgff3.MAX_ADDED, mirgff3.MAX_SUBSTITUTIONS)]
    mirgff3.write(args.gff, rows, samples, reference['mirna_database'], reference['mirna_release'], ['unitas ' + args.tool], header)
    with open(args.route_rows, 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(ROUTE_ROW_COLUMNS + samples)
        for (name, sequence), counts in route_rows.items():
            writer.writerow([name, sequence] + [repr(c) for c in counts])
    with open(args.features, 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(FEATURE_COLUMNS)
        for f in feats.values():
            writer.writerow([f['mirna_id'], f['kind'], f['name'], f['accession'], f['sequence'], ','.join(f['hairpins']),
                             f['arm'], f['same_sequence'], str(f['route_reads'])])


if __name__ == '__main__':
    main()
