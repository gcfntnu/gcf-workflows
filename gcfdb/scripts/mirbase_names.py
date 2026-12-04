#!/usr/bin/env python
"""The miRBase name table (#582; smallrna/docs/knowledge-resources.md): every name and accession of one species'
matures and hairpins in each miRBase release, and the matures of each hairpin. Knowledge resources name miRNAs as one
miRBase release did; with this table their names are resolved to accessions in that release only, and their hairpins
to the hairpins' matures.

    mirbase_names.py build --species hsa --releases 22 23.1 --matures 22/mature.fa 23.1/mature.fa \\
        --hairpins 22/hairpin.fa 23.1/hairpin.fa --gff3 22/hsa.gff3 23.1/hsa.gff3 \\
        --names mirbase_names.tsv --links mirbase_hairpin_matures.tsv --record record.tsv

Writes, in text order:

- `--names`: `release`, `level` (`mature` or `hairpin`), `name`, `accession`; one row per record of the species in the
  release's mature.fa and hairpin.fa. A name with two accessions in one release has two rows.
- `--links`: `release`, `hairpin`, `mature` (accessions), `basis`. `gff3`: the mature's GFF3 row derives from the
  hairpin, miRBase's own annotation (positions are not used, so the corrections of #429 do not apply). `sequence`: the
  mature has no GFF3 row in the release (its hairpin is not on the genome), and is linked to every hairpin of the species
  whose sequence holds its sequence. A GFF3 link to an accession that is not in the release's FASTA files is left out;
  its mature, if in the FASTA, is not linked by sequence instead.
- `--record`: `release`, `what`, `count`, including the links left out and any hairpin left without a mature.

A GFF3 file of another release, or a FASTA record whose accession does not fit its file, stops the build. Prepare
scripts use NameTable: resolve() and matures(). UTF-8 throughout; standard library only.
"""
import argparse
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mirbase_species_fasta import species_records  # noqa: E402

LEVELS = ('mature', 'hairpin')
ACCESSION = {'mature': re.compile(r'MIMAT[0-9]{7}'), 'hairpin': re.compile(r'MI[0-9]{7}')}
NAMES = ('release', 'level', 'name', 'accession')
LINKS = ('release', 'hairpin', 'mature', 'basis')
RECORD = ('release', 'what', 'count')
SHOWN = 5


class NamesError(ValueError):
    pass


def _shown(items):
    items = sorted(set(items))
    return ', '.join(items[:SHOWN]) + (' ... ({} in all)'.format(len(items)) if len(items) > SHOWN else '')


# Building

def read_fasta(path, species, level):
    """[(name, accession, sequence)] of the species' records in a miRBase FASTA file."""
    records = []
    with open(path, encoding='utf-8') as fh:
        for header, sequence in species_records(fh, species):
            fields = header[1:].split()
            if len(fields) < 2 or not ACCESSION[level].fullmatch(fields[1]):
                raise NamesError('{}: {!r} has no {} accession'.format(path, header, level))
            records.append((fields[0], fields[1], sequence))
    if not records:
        raise NamesError('{}: no {} records'.format(path, species))
    return records


def read_gff3_links(path, release):
    """{(hairpin, mature)} of a miRBase GFF3: each miRNA row's accession and the hairpin it derives from."""
    links, stated = set(), None
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('#'):
                match = re.match(r'# microRNAs:\s+miRBase v(\S+)\s*$', line)
                stated = match.group(1) if match else stated
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 9 or fields[2] != 'miRNA':
                continue
            attributes = dict(kv.split('=', 1) for kv in fields[8].split(';') if '=' in kv)
            # 22 and later name repeated rows MIMAT0000001_1, deriving from MI0000001 or MI0000001_2: the accession leads
            hairpin = ACCESSION['hairpin'].match(attributes.get('Derives_from', ''))
            mature = ACCESSION['mature'].match(attributes.get('Alias', attributes.get('ID', '')))
            if not hairpin or not mature:
                raise NamesError('{}: a miRNA row without its accession or Derives_from: {}'.format(path, line.strip()))
            links.add((hairpin.group(0), mature.group(0)))
    if stated != release:
        raise NamesError('{}: not miRBase release {} (its header says {})'.format(path, release, stated or 'nothing'))
    return links


def build_release(release, species, matures_path, hairpins_path, gff3_path):
    """(name rows, link rows, record rows) of one release."""
    matures, hairpins = read_fasta(matures_path, species, 'mature'), read_fasta(hairpins_path, species, 'hairpin')
    names = {(release, 'mature', n, a) for n, a, _ in matures} | {(release, 'hairpin', n, a) for n, a, _ in hairpins}
    mature_sequences = {a: s for _, a, s in matures}
    hairpin_sequences = {a: s for _, a, s in hairpins}
    stated = read_gff3_links(gff3_path, release)
    gff3 = {(h, m) for h, m in stated if h in hairpin_sequences and m in mature_sequences}
    with_row = {m for _, m in stated}  # a mature with a GFF3 row is never linked by sequence, even if its row is left out
    sequence = {(h, m) for m, s in mature_sequences.items() if m not in with_row
                for h, hs in hairpin_sequences.items() if s and s in hs}
    links = {(release, h, m, 'gff3') for h, m in gff3} | {(release, h, m, 'sequence') for h, m in sequence}
    linked = {h for h, _ in gff3 | sequence}
    accessions = collections.Counter((level, name) for _, level, name, _ in names)
    repeated = lambda level: sum(1 for (lv, _), n in accessions.items() if lv == level and n > 1)
    record = [(release, 'matures', len(mature_sequences)), (release, 'hairpins', len(hairpin_sequences)),
              (release, 'links from the GFF3', len(gff3)), (release, 'links by sequence', len(sequence)),
              (release, 'GFF3 links left out: accession not in the FASTA', len(stated - gff3)),
              (release, 'hairpins without a mature', len(set(hairpin_sequences) - linked)),
              (release, 'mature names with more than one accession', repeated('mature')),
              (release, 'hairpin names with more than one accession', repeated('hairpin'))]
    return names, links, record


def write_tsv(path, columns, rows):
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t', quoting=csv.QUOTE_NONE, lineterminator='\n', quotechar=None)
        writer.writerow(columns)
        writer.writerows(rows)


def build(species, releases, matures, hairpins, gff3, names_path, links_path, record_path):
    if not releases or len(set(releases)) != len(releases) or not len(releases) == len(matures) == len(hairpins) == len(gff3):
        raise NamesError('one --matures, --hairpins and --gff3 file per release, each release once')
    names, links, record = set(), set(), []
    for release, m, h, g in zip(releases, matures, hairpins, gff3):
        n, lk, rc = build_release(release, species, m, h, g)
        names, links, record = names | n, links | lk, record + rc
    write_tsv(names_path, NAMES, sorted(names))
    write_tsv(links_path, LINKS, sorted(links))
    write_tsv(record_path, RECORD, record)


# Using the table

class Resolution:
    """Names of a resource resolved in one release and level: `resolved` {name: accession}, `unresolved` [names not in
    the release], `ambiguous` {name: [accessions]} (more than one accession in the release; not resolved)."""

    def __init__(self, release, level, resolved, unresolved, ambiguous):
        self.release, self.level = release, level
        self.resolved, self.unresolved, self.ambiguous = resolved, unresolved, ambiguous

    def counts(self):
        """The name counts of a collection record (collections.tsv)."""
        resolved, unresolved, ambiguous = len(self.resolved), len(self.unresolved), len(self.ambiguous)
        return {'names': resolved + unresolved + ambiguous, 'resolved': resolved, 'unresolved': unresolved, 'ambiguous': ambiguous}

    def not_resolved(self):
        """The share of the names that were not resolved (unresolved or ambiguous)."""
        counts = self.counts()
        return (counts['unresolved'] + counts['ambiguous']) / counts['names']

    def check(self, limit):
        """Stop when the share not resolved is above `limit` (0 to 1): the resource's names are likely of another release."""
        if not 0 <= limit <= 1:
            raise NamesError('the limit is a share from 0 to 1, not {}'.format(limit))
        if self.not_resolved() > limit:
            counts = self.counts()
            raise NamesError('{} of {} {} names are not miRBase {} names (limit {:.0%}): {}; check the release the resource uses'.format(
                counts['unresolved'] + counts['ambiguous'], counts['names'], self.level, self.release, limit,
                _shown(self.unresolved + list(self.ambiguous))))

    def record_rows(self, collection):
        """The rows of unresolved.tsv for a collection whose members come from these names."""
        return [dict(collection=collection, name=n, status='unresolved', accessions='') for n in self.unresolved] + \
               [dict(collection=collection, name=n, status='ambiguous', accessions=','.join(a)) for n, a in sorted(self.ambiguous.items())]


class NameTable:
    """The name table and the hairpin links of a build, for resolving a resource's names."""

    def __init__(self, names_path, links_path):
        self.names, self.links = {}, {}
        for row in _read(names_path, NAMES):
            if row['level'] not in LEVELS or not ACCESSION[row['level']].fullmatch(row['accession']):
                raise NamesError('{}: not a name row: {}'.format(names_path, row))
            self.names.setdefault((row['release'], row['level']), {}).setdefault(row['name'], set()).add(row['accession'])
        for row in _read(links_path, LINKS):
            self.links.setdefault(row['release'], {}).setdefault(row['hairpin'], set()).add(row['mature'])

    def releases(self):
        return sorted({release for release, _ in self.names})

    def resolve(self, names, release, level):
        """A Resolution of `names` (as the resource writes them, matched exactly) in `release` at `level`."""
        if (release, level) not in self.names:
            raise NamesError('no miRBase release {} at level {} in the name table (releases {}; levels {})'.format(
                release, level, ', '.join(self.releases()), ', '.join(LEVELS)))
        names = sorted(set(names))
        if not names:
            raise NamesError('no names to resolve')
        table = self.names[(release, level)]
        resolved = {n: next(iter(table[n])) for n in names if len(table.get(n, ())) == 1}
        ambiguous = {n: sorted(table[n]) for n in names if len(table.get(n, ())) > 1}
        return Resolution(release, level, resolved, [n for n in names if n not in table], ambiguous)

    def matures(self, hairpins, release):
        """{hairpin accession: sorted mature accessions} in `release`; every hairpin of the release has at least one."""
        links = self.links.get(release)
        if links is None:
            raise NamesError('no miRBase release {} in the hairpin links'.format(release))
        hairpins = sorted(set(hairpins))
        unknown = [h for h in hairpins if h not in links]
        if unknown:
            raise NamesError('hairpins without matures in miRBase {}: {}'.format(release, _shown(unknown)))
        return {h: sorted(links[h]) for h in hairpins}


def _read(path, columns):
    with open(path, encoding='utf-8', newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)
        if tuple(reader.fieldnames or ()) != columns:
            raise NamesError('{}: the header must be {}'.format(path, '\t'.join(columns)))
        return list(reader)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    b = sub.add_parser('build', help='the name table and the hairpin links of one species')
    b.add_argument('--species', required=True, help='miRBase species code, e.g. hsa')
    b.add_argument('--releases', nargs='+', required=True)
    for name in ('matures', 'hairpins', 'gff3'):
        b.add_argument('--' + name, nargs='+', required=True, help='one file per release, in the order of --releases')
    for name in ('names', 'links', 'record'):
        b.add_argument('--' + name, required=True)
    args = parser.parse_args(argv)
    try:
        build(args.species, args.releases, args.matures, args.hairpins, args.gff3, args.names, args.links, args.record)
    except (NamesError, OSError) as error:
        sys.exit('mirbase_names.py: {}'.format(error))


if __name__ == '__main__':
    main()
