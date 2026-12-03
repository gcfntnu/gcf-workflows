#!/usr/bin/env python
"""UNITAS's species miRNA reads as mirGFF3, and the miRNA features of its reference (#549).

Reads each sample's unitas.full_annotation_matrix.txt and unitas.miR-table_<Species>.txt (the directory name is the
sample) and the reference dump the run used, and writes:
- the mirGFF3 (mirgff3.py): one line per read sequence and miRNA feature, the read placed by mirgff3.place();
- the feature table of the `mirna` modality: every mature miRNA of the organism in the dump (miRBase_mature, or
  MirGeneDB's mature and star sequences in a MirGeneDB dump), with the hairpins that hold it, and a feature for each
  hairpin arm (`<hairpin>-5p`, `<hairpin>-3p`) without exactly one mature sequence (by position, as UNITAS tells the
  arms apart), unless a mature has that name.

Which reads are miRNA reads, and their best hits, stay UNITAS's decision; which miRNA a read is counted on is
derived here, by one rule for every sample (#554). UNITAS's miR table files each hit under the read's tail-trimmed
sequence and names that row after the first hit recorded for it (unitas.pl `targets_per_miRspecies`), in the order of
SeqMap's output, which follows the hairpin reference: reads of different miRNAs that trim to one sequence are pooled
under the miRNA whose hairpin comes first in the reference file, and whether such reads occur differs between samples. Its annotation matrix lists each read
sequence with its count and all its best hits, the same in every sample, and is used instead:
- a read's miRNA labels are its targets that name a mature of the dump or a hairpin arm (`<hairpin>-5p`, with
  `(<position><ref>-><alt>)` for internal mismatches); other classes' labels are ignored;
- each label goes to a feature: a label is taken as the simplified table takes names (unitas.pl: the name up to its
  arm); a mature name goes to that mature, a hairpin-arm name to the mature on that arm (the only one; of several, the
  one the read places on best; with none, or none that the read places on, the arm feature). A label that resolves to
  nothing stops the script;
- a read whose labels go to one feature is counted there whole; a read on several features is shared in proportion
  to each feature's reads from reads on that feature alone, summed over all samples (when none has any, each label
  takes an equal share, UNITAS's own division);
- matures that share a name with different sequences (miRBase 23.1: rat miR-3084b-3p, #571) are features of their
  own, with the ID `<name>_<accession>`; UNITAS names both sequences' reads by that name, and such a label goes to the
  one the read places on best (of none that it places on: the first by ID);
- miRNAs with identical mature sequences count as one: their reads go to the last of them in the dump's mature file,
  the name UNITAS keeps for that sequence (`route_reads` true), whichever member a label names.
So a read's shares (`weight`) are the same in every sample, and `route_hits` is its number of labels.

Each feature also gets its miRBase identifiers. From a miRBase dump: the mature's miRBase ID and accession (MIMAT) from
the dump's own mature headers, and the miRBase hairpins (ID and MI accession) of the release's hairpin.fa whose sequence
is one of the feature's hairpins. The dump keeps one of several identical hairpins, under a name of its own (e.g.
miR-376a for hsa-mir-376d), so hairpins are joined by sequence, never by name; a dump hairpin the release lacks stops
the script. From a MirGeneDB dump: only the mature's MIMAT accession, the Alias of its line in the dump's
gcf_mirgenedb.gff3; MirGeneDB records no miRBase names, and its hairpins stay MirGeneDB's.

The miR tables are still read: UNITAS's own rows go to the route-rows table, and the script stops when a row's tail
columns do not add up to its total, when the reads per name and sample differ from UNITAS's simplified table
(mir_counts.tsv), or when a sample's miRNA reads in the annotation matrix differ, read by read, from its miR table.

Usage: unitas_mirgff3.py --dump DIR --organism homo_sapiens --reference reference.tsv --mir-counts mir_counts.tsv
                         --tool LABEL --gff OUT.gff --features OUT.tsv --route-rows OUT.tsv
                         --tables miR-table... --annotation-matrices full_annotation_matrix...
                         [--mirbase-hairpins hairpin.fa (a miRBase dump: the release's hairpins of the organism)]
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

FEATURE_COLUMNS = ['mirna_id', 'kind', 'name', 'accession', 'mirbase_name', 'mirbase_accession', 'sequence', 'hairpins',
                   'mirbase_hairpins', 'hairpin_accessions', 'arm', 'same_sequence', 'route_reads']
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
    """[(name, accession, sequence, ID)] of the organism in the dump's miRBase_mature, in file order, as unitas.pl reads
    it: header fields `ID ACCESSION Genus species NAME`, the species from fields 3-4."""
    out = []
    for header, seq in fasta(Path(dump) / 'miRBase_mature'):
        head = header.split()
        if len(head) >= 5 and '{}_{}'.format(head[2], head[3]).lower() == organism:
            out.append((head[4], head[1], seq, head[0]))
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


def mature_ids(matures):
    """The feature ID of each mature, in order: its name, or `<name>_<accession>` for names more than one mature has."""
    counts = collections.Counter(m[0] for m in matures)
    ids = [m[0] if counts[m[0]] == 1 else '{}_{}'.format(m[0], m[1]) for m in matures]
    if len(set(ids)) != len(ids):
        fail('matures with one name and one accession in the dump: {}'.format(sorted(i for i, n in collections.Counter(ids).items() if n > 1)[:5]))
    return ids


def named(feats):
    """{name: [feature IDs]} of the mature features, the IDs a mature label can mean."""
    out = collections.defaultdict(list)
    for key, f in feats.items():
        if f['kind'] == 'mature':
            out[f['name']].append(key)
    return dict(out)


def features(matures, hairpins):
    """{feature id: feature} of the mirna modality (FEATURE_COLUMNS, hairpins as a list), and {(hairpin, arm):
    [mature IDs]}, one ID per mature sequence."""
    out, on_arm, by_seq = collections.OrderedDict(), collections.defaultdict(list), collections.defaultdict(list)
    for key, (name, accession, seq, *_) in zip(mature_ids(matures), matures):
        holders = sorted(h for h, hseq in hairpins.items() if seq in hseq)
        if not holders:
            fail('mature {} ({}) is in no hairpin of the dump'.format(name, accession))
        arms = set()
        for h in holders:
            arm = arm_of(hairpins[h].find(seq), len(seq), len(hairpins[h]))
            on_arm[(h, arm)].append(key)
            arms.add(arm)
        by_seq[seq].append(key)
        out[key] = {'mirna_id': key, 'kind': 'mature', 'name': name, 'accession': accession, 'sequence': seq,
                    'hairpins': holders, 'arm': ','.join(sorted(arms))}
    for key, feature in out.items():
        same = by_seq[feature['sequence']]
        feature['same_sequence'] = ','.join(n for n in same if n != key)
        feature['route_reads'] = key == same[-1]  # unitas.pl keeps the last name of a sequence
    # Matures of one sequence count once on an arm, as the name UNITAS gives that sequence's reads.
    on_arm = {key: sorted({by_seq[out[n]['sequence']][-1] for n in names}) for key, names in on_arm.items()}
    for h in sorted(hairpins):
        for arm in ('5p', '3p'):
            if len(on_arm.get((h, arm), [])) != 1:
                name = '{}-{}'.format(h, arm)
                if name in out or any(f['name'] == name for f in out.values()):
                    # A mature has the arm's name (its own label disagrees with the arm by position): rows of that
                    # name resolve to the mature first, so the arm feature could never get reads.
                    continue
                out[name] = {'mirna_id': name, 'kind': 'arm', 'name': name, 'accession': '', 'sequence': '',
                             'hairpins': [h], 'arm': arm, 'same_sequence': '', 'route_reads': True}
    return out, on_arm


def release_hairpins(path, organism, hairpins):
    """{dump hairpin: [(miRBase ID, MI accession)]}: the hairpins of the organism in the release's hairpin.fa (header
    `ID ACCESSION Genus species ...`) with the dump hairpin's sequence, sorted by ID. Stops on a dump hairpin the
    release lacks."""
    by_seq = collections.defaultdict(list)
    for header, seq in fasta(path):
        head = header.split()
        if len(head) >= 4 and '{}_{}'.format(head[2], head[3]).lower() == organism:
            by_seq[seq].append((head[0], head[1]))
    missing = sorted(h for h, seq in hairpins.items() if seq not in by_seq)
    if missing:
        fail('{}: no {} hairpin with the sequence of dump hairpins {}; the dump is not from this miRBase release'.format(
            path, organism, missing[:5]))
    return {h: sorted(by_seq[seq]) for h, seq in hairpins.items()}


def mirgenedb_aliases(dump):
    """{ID: Alias} of the miRNA lines of the dump's gcf_mirgenedb.gff3 (the mature's miRBase accession, where it has one)."""
    out = {}
    with open(Path(dump) / 'gcf_mirgenedb.gff3') as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if len(fields) == 9 and fields[2] == 'miRNA':
                attributes = dict(a.split('=', 1) for a in fields[8].split(';') if '=' in a)
                mimat = sorted({a for a in attributes.get('Alias', '').split(',') if a.startswith('MIMAT')})
                if len(mimat) == 1:
                    out[attributes['ID']] = mimat[0]
    return out


def add_identifiers(feats, matures, database, on_release=None, aliases=None):
    """The miRBase columns of each feature (module docstring): from the dump's mature IDs and the release's hairpins
    (`on_release`, release_hairpins()) for a miRBase dump, from the GFF's aliases for a MirGeneDB dump."""
    ids = {(m[0], m[1]): m[3] for m in matures}  # by name and accession: each record's own header ID
    for f in feats.values():
        mature = f['kind'] == 'mature'
        if database == 'mirbase':
            f['mirbase_name'] = ids[(f['name'], f['accession'])] if mature else ''
            f['mirbase_accession'] = f['accession'] if mature else ''
            pairs = sorted({p for h in f['hairpins'] for p in on_release[h]})
        else:
            f['mirbase_name'] = ''
            f['mirbase_accession'] = aliases.get(f['accession'], '') if mature else ''
            pairs = []
        f['mirbase_hairpins'] = ','.join(p[0] for p in pairs)
        f['hairpin_accessions'] = ','.join(p[1] for p in pairs)


def simplified(name):
    """The name as UNITAS's simplified table keys it (unitas.pl: s/3p.*$/3p/, then s/5p.*$/5p/)."""
    return re.sub(r'5p.*$', '5p', re.sub(r'3p.*$', '3p', name, count=1), count=1)


def kept(name, feats):
    """The mature UNITAS keeps for `name`'s sequence: `name`, or the member of its identical-sequence group with
    `route_reads` true."""
    if feats[name]['route_reads']:
        return name
    keep = [n for n in feats[name]['same_sequence'].split(',') if n and feats[n]['route_reads']]
    if len(keep) != 1:
        fail('{}: expected one kept mature among {}'.format(name, feats[name]['same_sequence']))
    return keep[0]


def is_mirna_label(label, feats, hairpins, names=None):
    """Whether an annotation-matrix label names a miRNA: a mature of the dump or an arm of one of its hairpins. Other
    classes' labels are `<class>|<target>`; a miRNA label's mismatches, in parentheses, can also hold `|`
    (`miR-668-3p(22A->T|23C->A)`)."""
    if '|' in label.split('(', 1)[0]:
        return False
    name = simplified(label).strip()
    if name in (named(feats) if names is None else names):
        return True
    match = ARM_NAME.fullmatch(name)
    return bool(match) and match.group(1) in hairpins


def best_placed(read, candidates, feats, hairpins):
    """Of the mature features `candidates`, the one the read places on best (no substitution, fewest added bases, ends
    closest), or None."""
    ranked = []
    for mature in candidates:
        p = mirgff3.place(read, feats[mature]['sequence'], {h: hairpins[h] for h in feats[mature]['hairpins']})
        if p:
            ranked.append(((1 if p.snv_pos else 0, len(p.add), abs(p.iso_5p) + abs(p.iso_3p), mature), mature))
    return min(ranked)[1] if ranked else None


def resolve(name, read, feats, on_arm, hairpins, names=None):
    """The miRNA feature of a label `name` (simplified, stripped) for its read."""
    ids = (named(feats) if names is None else names).get(name, [])
    if len(ids) == 1:
        return kept(ids[0], feats)
    if ids:  # matures that share the name (#571)
        return kept(best_placed(read, ids, feats, hairpins) or sorted(ids)[0], feats)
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


def matrix_reads(path, feats, hairpins, names=None):
    """{read: (count, [miRNA labels])} of a unitas.full_annotation_matrix.txt, for the reads with a miRNA label."""
    out = {}
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = next(reader, [])
        if header[:3] != ['sequence', 'reads', 'annotation(s)']:
            fail('{}: expected sequence, reads, annotation(s), got {}'.format(path, header[:3]))
        for i, row in enumerate(reader, 2):
            if not row:
                continue
            labels = [a for a in row[2:] if a and is_mirna_label(a, feats, hairpins, names)]
            if not labels:
                continue
            if row[0] in out:
                fail('{}:{}: {} twice'.format(path, i, row[0]))
            out[row[0]] = (float(row[1]), list(dict.fromkeys(labels)))
    return out


def assign(read_counts, read_features):
    """[(read, feature, {sample index: count}, labels, number of labels)]: each read on the features its labels go to.

    A read on one feature goes there whole. A read on several features is shared in proportion to their reads from
    reads on that feature alone, summed over all samples, so the shares are the same in every sample; when none of its
    features has such reads, each label takes an equal share (UNITAS's own division over the hits)."""
    alone = collections.defaultdict(float)
    for read, by_feature in read_features.items():
        if len(by_feature) == 1:
            alone[next(iter(by_feature))] += sum(read_counts[read].values())
    out = []
    for read, by_feature in read_features.items():
        n = sum(len(labels) for labels in by_feature.values())
        evidence = {f: alone.get(f, 0.0) for f in by_feature}
        total = sum(evidence.values())
        for feature, labels in by_feature.items():
            share = evidence[feature] / total if total else len(labels) / n
            if share:
                out.append((read, feature, {j: c * share for j, c in read_counts[read].items()}, ','.join(labels), n))
    return out


def check_reads(matrix, table, sample):
    """Stop unless a sample's miRNA reads in the annotation matrix equal its miR table's, read by read."""
    table = {r: c for r, c in table.items() if c}
    if set(matrix) != set(table):
        fail('{}: miRNA reads differ between the annotation matrix and the miR table: only in the matrix {}, only in '
             'the table {}'.format(sample, sorted(set(matrix) - set(table))[:5], sorted(set(table) - set(matrix))[:5]))
    for read, (count, _) in matrix.items():
        if not math.isclose(count, table[read], rel_tol=1e-9, abs_tol=1e-6):
            fail('{}: {} has {!r} reads in the annotation matrix, {!r} in the miR table'.format(sample, read, count, table[read]))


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
    parser.add_argument('--tables', nargs='+', required=True, help='unitas.miR-table_<Species>.txt, one per sample')
    parser.add_argument('--annotation-matrices', nargs='+', required=True,
                        help='unitas.full_annotation_matrix.txt, one per sample, in the order of --tables')
    parser.add_argument('--mirbase-hairpins', nargs='*', default=[],
                        help="a miRBase dump: the release's hairpin.fa of the organism, for the hairpins' miRBase IDs and MI accessions")
    args = parser.parse_args(argv)

    with open(args.reference, newline='') as fh:
        reference = {row['field']: row['value'] for row in csv.DictReader(fh, delimiter='\t')}
    if reference.get('mirna_database') not in mirgff3.SOURCE_ONTOLOGY or not reference.get('mirna_release'):
        fail('{}: no mirna_database (mirbase or mirgenedb) and mirna_release'.format(args.reference))
    matures = dump_matures(args.dump, args.organism.lower())
    hairpin_file, hairpins = dump_hairpins(args.dump)
    feats, on_arm = features(matures, hairpins)
    names = named(feats)
    database = reference['mirna_database']
    if database == 'mirbase':
        if len(args.mirbase_hairpins) != 1:
            fail("a miRBase dump needs the release's hairpin.fa (--mirbase-hairpins), got {}".format(len(args.mirbase_hairpins)))
        add_identifiers(feats, matures, database, on_release=release_hairpins(args.mirbase_hairpins[0], args.organism.lower(), hairpins))
    else:
        if args.mirbase_hairpins:
            fail('--mirbase-hairpins is for a miRBase dump; this one is {}'.format(database))
        add_identifiers(feats, matures, database, aliases=mirgenedb_aliases(args.dump))

    samples = [os.path.basename(os.path.dirname(t)) for t in args.tables]
    if len(set(samples)) != len(samples):
        fail('sample directories are not unique: {}'.format(samples))
    if [os.path.basename(os.path.dirname(m)) for m in args.annotation_matrices] != samples:
        fail('the annotation matrices are not the samples of the miR tables, in their order')
    # Counts per (read, miRNA, label, labels of the read) as {sample index: count}: memory follows the reads.
    # Per read: its counts {sample index: count} and its labels by feature; the assignment follows all samples.
    read_counts, read_features, per_name, resolved, read_labels = {}, {}, collections.OrderedDict(), {}, {}
    route_rows = collections.OrderedDict()  # (UNITAS name, sequence) -> reads per sample, the rows of its own tables
    for j, (table, matrix_path) in enumerate(zip(args.tables, args.annotation_matrices)):
        table_reads = collections.defaultdict(float)
        for route_name, route_sequence, reads, total in table_rows(table):
            per_name.setdefault(simplified(route_name), [0.0] * len(samples))[j] += total
            route_rows.setdefault((route_name, route_sequence), [0.0] * len(samples))[j] += total
            for read, count in reads:
                table_reads[read] += count
        matrix = matrix_reads(matrix_path, feats, hairpins, names)
        check_reads(matrix, table_reads, samples[j])
        for read, (count, labels) in matrix.items():
            if read_labels.setdefault(read, frozenset(labels)) != frozenset(labels):
                fail('{}: its labels in {} ({}) differ from another sample ({})'.format(
                    read, samples[j], sorted(labels), sorted(read_labels[read])))
            read_counts.setdefault(read, {})[j] = count
            if read not in read_features:
                by_feature = collections.OrderedDict()
                for label in labels:
                    key = simplified(label).strip()
                    if (key, read) not in resolved:
                        resolved[(key, read)] = resolve(key, read, feats, on_arm, hairpins, names)
                    by_feature.setdefault(resolved[(key, read)], []).append(label)
                read_features[read] = by_feature
    check_simplified(per_name, samples, args.mir_counts)
    counted = assign(read_counts, read_features)
    placing = {k: {'kind': f['kind'], 'sequence': f['sequence'], 'hairpins': f['hairpins']} for k, f in feats.items()}
    rows = mirgff3.isomir_rows(counted, placing, hairpins)
    identifiers = '; {} sha256 {}'.format(os.path.basename(args.mirbase_hairpins[0]), sha256(args.mirbase_hairpins[0])) if args.mirbase_hairpins else ''
    header = ['REFERENCE: miRBase_mature sha256 {}; {} sha256 {}{}'.format(sha256(args.dump / 'miRBase_mature'), hairpin_file.name,
                                                                         sha256(hairpin_file), identifiers),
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
            writer.writerow([f['mirna_id'], f['kind'], f['name'], f['accession'], f['mirbase_name'], f['mirbase_accession'], f['sequence'],
                             ','.join(f['hairpins']), f['mirbase_hairpins'], f['hairpin_accessions'], f['arm'], f['same_sequence'],
                             str(f['route_reads'])])


if __name__ == '__main__':
    main()
