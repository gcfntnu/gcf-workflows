#!/usr/bin/env python
"""miRPathDB's pathway sets (#582, smallrna/docs/knowledge-resources.md): the GO, Reactome and WikiPathways terms the
miRNAs of one organism are associated with, written as a knowledge resource with mirna_knowledge.write.

    mirpathdb.py --release 2027.1 --organism homo_sapiens --archive enrichment_retained.tar.gz \\
        --labels pathway_labels.tsv --names mirbase_names.<id>.tsv --links mirbase_hairpin_matures.<id>.tsv \\
        --output <directory> --record record.tsv

The archive holds one table per organism, pathway family and evidence tier,
`enrichment_significant/<code>/<FAMILY>_<TIER>.tsv`, with the eight columns of COLUMNS: an over-representation test of
the miRNA's target genes in the term, `p_adjust` adjusted (Benjamini–Hochberg) over every eligible term of the family.
It is read as a stream; nothing is extracted.

- One collection per family (FAMILIES), from the table of TIER: the targets of miRTarBase's strong and functional and
  DIANA-TarBase's verified-strong interactions. A set is a term, by its ID; its members are the miRNAs with `p_adjust`
  at or below MAX_P_ADJUST, one member per term and mature. A family without such rows, or whose names all stay
  unresolved, is left out.
- Names are mature names, resolved exactly in the release NAMES_RELEASE gives the tier. miRPathDB states no miRBase
  release; 21 is the release that resolves the most names of the High tier (its lower tiers fit 22 better). Names
  not resolved are listed in unresolved.tsv per collection; a share of the organism's names above LIMIT stops the build.
- Every term must have a label, not blank, of its family in pathway_labels.tsv, which readers use to name the sets.
- A table with other columns, a missing table or one in the archive twice, a pair of miRNA and term listed twice, a `p_adjust` that is not a number
  from 0 to 1, or no row passing in any family stops the build.

The record (`--record`) counts rows, names, sets and members per collection. UTF-8 throughout; standard library only.
"""
import argparse
import collections
import csv
import hashlib
import math
import os
import re
import sys
import tarfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mirbase_names import NameTable, NamesError  # noqa: E402
from mirna_knowledge import ContractError, write  # noqa: E402

COLUMNS = ('mirna', 'pathway_id', 'p_value', 'p_adjust', 'overlap', 'p_adjust_overlap', 'm_overlap', 'm_family')
LABEL_COLUMNS = ('pathway_id', 'display_name', 'source_db', 'family', 'source_version', 'inferred')
FAMILIES = {'GO_BP': ('mirpathdb_go_bp', 'GO biological process'), 'GO_CC': ('mirpathdb_go_cc', 'GO cellular component'),
            'GO_MF': ('mirpathdb_go_mf', 'GO molecular function'), 'REACTOME': ('mirpathdb_reactome', 'Reactome pathway'),
            'WIKIPATHWAYS': ('mirpathdb_wikipathways', 'WikiPathways pathway')}
TIER = 'HIGH'
MAX_P_ADJUST = 0.05  # the release's own threshold of significance
# The miRBase release of the names, per release and tier: measured, as miRPathDB states none
NAMES_RELEASE = {('2027.1', 'HIGH'): '21'}
SPECIES = {'homo_sapiens': 'hsa', 'mus_musculus': 'mmu', 'rattus_norvegicus': 'rno'}
# The share of an organism's names that may stay unresolved: 0.8 % for human in 2027.1, 15.1 % if read as 23.1
LIMIT = 0.05
TERMS, TERMS_URL = 'none stated', ''

Row = collections.namedtuple('Row', 'mirna term p_adjust')


class MirpathdbError(ValueError):
    pass


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def read_table(fh, where):
    """[Row] of one table: every row checked, the pairs of miRNA and term unique."""
    # a member of a streamed archive is not seekable, so lines are decoded one by one
    reader = csv.reader((line.decode('utf-8') for line in fh), delimiter='\t', quoting=csv.QUOTE_NONE)
    header = tuple(next(reader, ()))
    if header != COLUMNS:
        raise MirpathdbError('{}: the header must be {}, not {}'.format(where, '\t'.join(COLUMNS), '\t'.join(header)))
    rows, seen = [], set()
    for number, fields in enumerate(reader, 2):
        if len(fields) != len(COLUMNS) or not fields[0] or not fields[1]:
            raise MirpathdbError('{}: line {}: {} fields with a miRNA and a term expected'.format(where, number, len(COLUMNS)))
        try:
            p_adjust = float(fields[3])
        except ValueError:
            p_adjust = math.nan
        if not 0 <= p_adjust <= 1:
            raise MirpathdbError('{}: line {}: p_adjust is a number from 0 to 1, not {!r}'.format(where, number, fields[3]))
        if (fields[0], fields[1]) in seen:
            raise MirpathdbError('{}: line {}: {} and {} listed twice'.format(where, number, fields[0], fields[1]))
        seen.add((fields[0], fields[1]))
        rows.append(Row(fields[0], fields[1], p_adjust))
    return rows


def read_archive(path, code, tier=TIER):
    """{family: [Row]} of the organism's tables of `tier`, every family required."""
    wanted = {'enrichment_significant/{}/{}_{}.tsv'.format(code, family, tier): family for family in FAMILIES}
    tables = {}
    with tarfile.open(path, 'r|gz') as archive:
        for member in archive:
            name = re.sub(r'^\./', '', member.name)
            if name in wanted and member.isfile():
                if wanted[name] in tables:
                    raise MirpathdbError('{}: {} is in the archive twice'.format(path, name))
                tables[wanted[name]] = read_table(archive.extractfile(member), '{}: {}'.format(os.path.basename(path), name))
    missing = sorted(n for n, family in wanted.items() if family not in tables)
    if missing:
        raise MirpathdbError('{}: no table {}'.format(path, ', '.join(missing)))
    return tables


def read_labels(path):
    """{term: (family, label)} of pathway_labels.tsv."""
    labels = {}
    with open(path, encoding='utf-8', newline='') as fh:
        reader = csv.reader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)
        if tuple(next(reader, ())) != LABEL_COLUMNS:
            raise MirpathdbError('{}: the header must be {}'.format(path, '\t'.join(LABEL_COLUMNS)))
        for number, fields in enumerate(reader, 2):
            if len(fields) != len(LABEL_COLUMNS):
                raise MirpathdbError('{}: line {}: {} fields expected, not {}'.format(path, number, len(LABEL_COLUMNS), len(fields)))
            labels[fields[0]] = (fields[3], fields[1].strip())
    return labels


RULE = ('the rows of miRPathDB\'s {tier} tier (targets of miRTarBase strong and functional and DIANA-TarBase '
        'verified-strong interactions) for the family, with p_adjust (Benjamini-Hochberg over the family\'s eligible '
        'terms) at or below {threshold}; names resolved as miRBase {names_release} mature names, the release that '
        'resolves the most names of the tier (miRPathDB states none); one member per term and mature')


def build(release, organism, archive, labels_path, names_path, links_path, output, record_path):
    if (release, TIER) not in NAMES_RELEASE:
        raise MirpathdbError('miRPathDB release {} is not known here (releases {})'.format(
            release, ', '.join(sorted({r for r, _ in NAMES_RELEASE}))))
    if organism not in SPECIES:
        raise MirpathdbError('miRPathDB has no tables for {} here (organisms {})'.format(organism, ', '.join(SPECIES)))
    names_release = NAMES_RELEASE[(release, TIER)]
    tables = read_archive(archive, SPECIES[organism])
    passing = {family: [r for r in rows if r.p_adjust <= MAX_P_ADJUST] for family, rows in tables.items()}
    if not any(passing.values()):
        raise MirpathdbError('{}: no row of the {} tier at p_adjust <= {} for {}'.format(archive, TIER, MAX_P_ADJUST, organism))
    labels = read_labels(labels_path)
    unlabelled = sorted({'{} ({})'.format(r.term, family) for family, rows in passing.items() for r in rows
                         if labels.get(r.term, ('', ''))[0] != family or not labels[r.term][1]})
    if unlabelled:
        raise MirpathdbError('{}: terms without a label, or without one of their family: {}{}'.format(
            labels_path, ', '.join(unlabelled[:5]), ' ... ({} in all)'.format(len(unlabelled)) if len(unlabelled) > 5 else ''))
    table = NameTable(names_path, links_path)  # the links are not used: the members are matures
    every = table.resolve({r.mirna for rows in passing.values() for r in rows}, names_release, 'mature')
    every.check(LIMIT)
    files = ','.join('{}={}'.format(os.path.basename(p), sha256(p)) for p in (archive, labels_path, names_path))
    records, sets, unresolved, counts = [], [], [], []
    for family, (collection, what) in FAMILIES.items():
        rows = passing[family]
        counts += [(collection, 'rows of the tier', len(tables[family])), (collection, 'rows at or below the threshold', len(rows))]
        if not rows:
            counts.append((collection, 'sets', 0))
            continue
        resolution = table.resolve({r.mirna for r in rows}, names_release, 'mature')
        members = collections.defaultdict(set)
        for r in rows:
            if r.mirna in resolution.resolved:
                members[r.term].add(resolution.resolved[r.mirna])
        counts += [(collection, 'names', resolution.counts()['names']),
                   (collection, 'names not resolved', resolution.counts()['unresolved'] + resolution.counts()['ambiguous'])]
        if not members:  # every name of the family unresolved: left out, as a family without passing rows
            counts.append((collection, 'sets', 0))
            continue
        sets += [dict(collection=collection, source=term, target=m, weight=1) for term, found in members.items() for m in found]
        records.append(dict(collection=collection, resource='miRPathDB', release=release, organism=organism, level='mature',
                            set='a {} term, by its ID: the matures whose targets are over-represented in it'.format(what),
                            rule=RULE.format(tier=TIER, threshold=MAX_P_ADJUST, names_release=names_release), signed='no',
                            names_release=names_release, **resolution.counts(), sources=files, terms=TERMS, terms_url=TERMS_URL))
        unresolved += resolution.record_rows(collection)
        sizes = [len(found) for found in members.values()]
        counts += [(collection, 'sets', len(members)), (collection, 'sets of one mature', sum(1 for n in sizes if n == 1)),
                   (collection, 'sets of 5 or more', sum(1 for n in sizes if n >= 5)), (collection, 'largest set', max(sizes)),
                   (collection, 'matures in a set', len({m for found in members.values() for m in found}))]
    write(output, records, sets, unresolved=unresolved)
    with open(record_path, 'w', encoding='utf-8') as fh:
        fh.write('collection\twhat\tcount\n')
        fh.writelines('{}\t{}\t{}\n'.format(*row) for row in counts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for name, help_text in (('release', 'the miRPathDB release, e.g. 2027.1'), ('organism', 'as in the workflow configuration, e.g. homo_sapiens'),
                            ('archive', 'enrichment_retained.tar.gz, as downloaded'), ('labels', 'pathway_labels.tsv, as downloaded'),
                            ('names', 'the miRBase name table'), ('links', "the name table's hairpin links"),
                            ('output', 'the directory of the tables'), ('record', 'the counts')):
        parser.add_argument('--' + name, required=True, help=help_text)
    args = parser.parse_args(argv)
    try:
        build(args.release, args.organism, args.archive, args.labels, args.names, args.links, args.output, args.record)
    except (MirpathdbError, NamesError, ContractError, OSError, UnicodeDecodeError, tarfile.TarError, csv.Error) as error:
        sys.exit('mirpathdb.py: {}'.format(error))


if __name__ == '__main__':
    main()
