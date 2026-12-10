#!/usr/bin/env python
"""miRBase's confidence class of each hairpin of one species (#694), from an archived browse page, checked against the
release's hairpin FASTA.

    mirbase_confidence.py --release 23.1 --species hsa --retrieved 2026-12-10 --page browse_hsa_2026-12-10.html \\
        --current download_CURRENT_2026-12-10.html --hairpins hairpin.fa --output confidence.tsv --record record.tsv

miRBase publishes the class of a hairpin locus (High, Medium, Low, or "-", which its hairpin pages call "Not enough
data") on its website only: the browse page of a species (mirbase.org/browse/results/?organism=<species>), a table with
the columns Name, Accession, ..., Confidence, shows the current release. The page names no release, so the release is
the one the download area's CURRENT page states in its visible text ("THIS IS RELEASE 23.1") on the same day, and the page must list exactly
the hairpins of that release's FASTA (`--hairpins`, the species' records as mirbase_species_fasta.py writes them): the
same accessions, each with the FASTA's name. Anything else stops the script before it writes: another release on the
CURRENT page, a page without that table or with a row of more or fewer cells, a name of another species, an accession
twice, a class outside CLASSES, or an accession or name that differs from the FASTA.

The output is tab-separated with a header (COLUMNS), one row per hairpin in the FASTA's order: its accession, name and
class (LABELS: "-" as "Not enough data"), and the release and retrieval date of the source on every row. The record
(`--record`) gives the inputs' SHA-256 and the hairpins per class. Standard library only.
"""
import argparse
import collections
import hashlib
import html.parser
import os
import re
import sys

COLUMNS = ('accession', 'name', 'confidence', 'release', 'retrieved')
# The browse page's classes and the names the output gives them: miRBase's own words ("Not enough data" on its hairpin
# pages, for the browse page's "-")
LABELS = {'High': 'High', 'Medium': 'Medium', 'Low': 'Low', '-': 'Not enough data'}
CLASSES = tuple(LABELS)
TABLE_ID = 'results-table'
HEADER = ('Name', 'Accession', 'Confidence')  # the columns read; the page has more
ACCESSION = re.compile(r'MI\d{7}')
RELEASE = re.compile(r'THIS IS RELEASE\s+(\S+)')
DATE = re.compile(r'\d{4}-\d{2}-\d{2}')


class ConfidenceError(Exception):
    pass


class TableParser(html.parser.HTMLParser):
    """The header cells and the body rows (lists of cell texts, blanks collapsed) of the table with id TABLE_ID."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tables, self.depth, self.header, self.rows = 0, 0, [], []
        self.cell, self.row, self.in_head = None, None, False

    def handle_starttag(self, tag, attrs):
        if tag == 'table':
            if self.depth:
                self.depth += 1
            elif dict(attrs).get('id') == TABLE_ID:
                self.tables += 1
                self.depth = 1
            return
        if not self.depth:
            return
        if tag == 'thead':
            self.in_head = True
        elif tag == 'tr':
            self.row = []
        elif tag in ('td', 'th') and self.row is not None:
            self.cell = []

    def handle_endtag(self, tag):
        if not self.depth:
            return
        if tag == 'table':
            self.depth -= 1
        elif tag == 'thead':
            self.in_head = False
        elif tag in ('td', 'th') and self.cell is not None:
            self.row.append(' '.join(''.join(self.cell).split()))
            self.cell = None
        elif tag == 'tr' and self.row is not None:
            if self.in_head:
                self.header = self.row
            else:
                self.rows.append(self.row)
            self.row = None

    def handle_data(self, data):
        if self.depth and self.cell is not None:
            self.cell.append(data)


def read_page(text):
    """[(name, accession, class)] of a browse page's table, in the page's order."""
    parser = TableParser()
    parser.feed(text)
    parser.close()
    if parser.tables != 1:
        raise ConfidenceError('the page has {} tables with id {!r}, not one'.format(parser.tables, TABLE_ID))
    missing = [c for c in HEADER if c not in parser.header]
    if missing:
        raise ConfidenceError('the table has no columns {} (header {})'.format(missing, parser.header))
    ragged = [n for n, row in enumerate(parser.rows, 1) if len(row) != len(parser.header)]
    if ragged:
        raise ConfidenceError('rows {} of the table do not have the {} cells of its header'.format(ragged[:5], len(parser.header)))
    index = [parser.header.index(c) for c in HEADER]
    return [tuple(row[i] for i in index) for row in parser.rows]


class TextParser(html.parser.HTMLParser):
    """The text a page shows: not its comments, scripts or styles."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.text, self.hidden = [], 0

    def handle_starttag(self, tag, attrs):
        self.hidden += tag in ('script', 'style')

    def handle_endtag(self, tag):
        self.hidden -= tag in ('script', 'style') and self.hidden > 0

    def handle_data(self, data):
        if not self.hidden:
            self.text.append(data)


def read_release(text):
    """The release a CURRENT page states in the text it shows."""
    parser = TextParser()
    parser.feed(text)
    parser.close()
    found = set(RELEASE.findall(' '.join(parser.text)))
    if len(found) != 1:
        raise ConfidenceError('the CURRENT page states {} releases ("THIS IS RELEASE ..."), not one: {}'.format(len(found), sorted(found)))
    return found.pop()


def read_hairpins(lines):
    """{accession: name} of a species FASTA, in its order (`>name accession ...` headers)."""
    hairpins = {}
    for line in lines:
        if line.startswith('>'):
            fields = line[1:].split()
            if len(fields) < 2 or not ACCESSION.fullmatch(fields[1]):
                raise ConfidenceError('a FASTA header without a name and an MI accession: {!r}'.format(line.rstrip()))
            if fields[1] in hairpins:
                raise ConfidenceError('the FASTA has {} twice'.format(fields[1]))
            hairpins[fields[1]] = fields[0]
    if not hairpins:
        raise ConfidenceError('the FASTA has no records')
    return hairpins


def confidence(rows, hairpins, species):
    """{accession: class label} for the hairpins, from the page's rows; ConfidenceError unless the page lists exactly the
    FASTA's hairpins under their names, each once, with a class of CLASSES."""
    other = [name for name, _, _ in rows if not name.startswith(species + '-')]
    if other:
        raise ConfidenceError('the page lists names of another species than {}: {}'.format(species, other[:5]))
    counts = collections.Counter(accession for _, accession, _ in rows)
    twice = sorted(a for a, n in counts.items() if n > 1)
    if twice:
        raise ConfidenceError('the page lists accessions twice: {}'.format(twice[:5]))
    unknown = sorted({c for _, _, c in rows} - set(CLASSES))
    if unknown:
        raise ConfidenceError('the page has classes other than {}: {}'.format(', '.join(CLASSES), unknown))
    page = {accession: (name, c) for name, accession, c in rows}
    only_page, only_fasta = sorted(set(page) - set(hairpins)), sorted(set(hairpins) - set(page))
    if only_page or only_fasta:
        raise ConfidenceError('the page and the FASTA list different hairpins: {} only on the page {}, {} only in the FASTA {}'.format(
            len(only_page), only_page[:5], len(only_fasta), only_fasta[:5]))
    renamed = ['{} ({} on the page, {} in the FASTA)'.format(a, page[a][0], name) for a, name in hairpins.items() if page[a][0] != name]
    if renamed:
        raise ConfidenceError('the page and the FASTA name {} hairpins differently: {}'.format(len(renamed), renamed[:5]))
    return {accession: LABELS[page[accession][1]] for accession in hairpins}


def sha256(path):
    with open(path, 'rb') as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def run(args):
    if not DATE.fullmatch(args.retrieved):
        raise ConfidenceError('--retrieved must be a date as YYYY-MM-DD, got {!r}'.format(args.retrieved))
    with open(args.current, encoding='utf-8') as fh:
        shown = read_release(fh.read())
    if shown != args.release:
        raise ConfidenceError('the CURRENT page states release {}, not {}: the page is not a capture of that release'.format(shown, args.release))
    with open(args.page, encoding='utf-8') as fh:
        rows = read_page(fh.read())
    with open(args.hairpins) as fh:
        hairpins = read_hairpins(fh)
    classes = confidence(rows, hairpins, args.species)
    temporary = args.output + '.tmp'
    with open(temporary, 'w', encoding='utf-8') as out:
        out.write('\t'.join(COLUMNS) + '\n')
        for accession, name in hairpins.items():
            out.write('\t'.join((accession, name, classes[accession], args.release, args.retrieved)) + '\n')
    os.replace(temporary, args.output)
    if args.record:
        counts = collections.Counter(classes.values())
        with open(args.record, 'w', encoding='utf-8') as out:
            out.write('key\tvalue\n')
            for key, value in (('release', args.release), ('species', args.species), ('retrieved', args.retrieved),
                               ('page_sha256', sha256(args.page)), ('current_sha256', sha256(args.current)),
                               ('hairpins', len(classes)), *((label, counts[label]) for label in LABELS.values())):
                out.write('{}\t{}\n'.format(key, value))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--release', required=True, help='the miRBase release of the capture, e.g. 23.1')
    parser.add_argument('--species', required=True, help='the miRBase species code, e.g. hsa')
    parser.add_argument('--retrieved', required=True, help='the date the pages were retrieved, YYYY-MM-DD')
    parser.add_argument('--page', required=True, help="the species' browse page (HTML)")
    parser.add_argument('--current', required=True, help="the download area's CURRENT page of the same day (HTML)")
    parser.add_argument('--hairpins', required=True, help="the release's hairpin FASTA of the species")
    parser.add_argument('--output', required=True, help='the table to write (COLUMNS)')
    parser.add_argument('--record', help='a record of the inputs and the hairpins per class')
    args = parser.parse_args(argv)
    try:
        run(args)
    except (ConfidenceError, OSError, UnicodeDecodeError) as error:
        sys.exit('mirbase_confidence.py: {}'.format(error))


if __name__ == '__main__':
    main()
