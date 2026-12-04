#!/usr/bin/env python
"""The prepared tables of a miRNA knowledge resource (#582; smallrna/docs/knowledge-resources.md): what they must hold
(validate), and the one way to write them (write), so every prepare script gives the same files for the same content.

    mirna_knowledge.py validate <directory>

A prepared directory holds `collections.tsv` (one row per collection), `sets.tsv` (one row per set member, keyed by the
mature's miRBase accession), for a resource that states regulator-target relations `interactions.tsv` (one row per
statement of the source), and for collections with names that could not be resolved `unresolved.tsv` (one row per
name, scripts/mirbase_names.py). The tables are UTF-8 text. `validate` lists every failed rule of the tables, once each table
can be read; a table it cannot read (missing, header, line ends, field count, encoding) stops it with that error. `write`
sorts the rows, writes them into a staged directory, validates them as read back, and only then replaces the previous
tables as a whole, so a failed write changes nothing. Standard library only: the getters run it where Snakemake runs.
"""
import argparse
import collections
import csv
import os
import re
import shutil
import sys
import tempfile

SETS = ('collection', 'source', 'target', 'weight')
COLLECTIONS = ('collection', 'resource', 'release', 'organism', 'level', 'set', 'rule', 'signed', 'names_release', 'names',
               'resolved', 'unresolved', 'ambiguous', 'sources', 'terms', 'terms_url')
INTERACTIONS = ('regulator', 'regulator_type', 'target', 'target_level', 'direction', 'evidence', 'reference', 'context')
UNRESOLVED = ('collection', 'name', 'status', 'accessions')
TABLES = {'collections.tsv': COLLECTIONS, 'sets.tsv': SETS, 'interactions.tsv': INTERACTIONS, 'unresolved.tsv': UNRESOLVED}
OPTIONAL = ('interactions.tsv', 'unresolved.tsv')
# Fields that may be empty; every other field of every table has a value.
MAY_BE_EMPTY = {'collections.tsv': ('names_release', 'terms_url'), 'sets.tsv': (),
                'interactions.tsv': ('evidence', 'reference', 'context'), 'unresolved.tsv': ('accessions',)}
ACCESSION = {'mature': re.compile(r'MIMAT[0-9]{7}'), 'hairpin': re.compile(r'MI[0-9]{7}')}  # ASCII digits, as in the object
COLLECTION_ID = re.compile(r'[a-z0-9_]+')
ORGANISM = re.compile(r'[a-z]+(_[a-z]+)+')
SOURCE_FILE = re.compile(r'[^,=\s]+=[0-9a-f]{64}')
COUNT = re.compile(r'0|[1-9][0-9]*')
# A weight is membership (1) or the direction the resource states (1, -1): one text form each, so files compare equal.
WEIGHTS = {'no': ('1',), 'yes': ('1', '-1')}
DIRECTIONS = ('1', '-1', '0')  # activation, repression, stated without a direction
NO_TERMS = 'none stated'
SHOWN = 5


class ContractError(ValueError):
    pass


def read_table(path, columns):
    """The rows of a prepared table as dicts of strings: UTF-8, a line feed after every line, the header exactly `columns`."""
    try:
        with open(path, encoding='utf-8', newline='') as fh:
            text = fh.read()
    except UnicodeDecodeError as error:
        raise ContractError('{}: not UTF-8 ({})'.format(path, error))
    if text and ('\r' in text or not text.endswith('\n')):
        raise ContractError('{}: every line, the last too, ends with a line feed only'.format(path))
    rows = list(csv.reader(text.split('\n')[:-1], delimiter='\t', quoting=csv.QUOTE_NONE))
    if not rows or tuple(rows[0]) != tuple(columns):
        raise ContractError('{}: the header must be {}'.format(path, '\t'.join(columns)))
    short = [n for n, row in enumerate(rows[1:], 2) if len(row) != len(columns)]
    if short:
        raise ContractError('{}: {} fields expected on every line, not on lines {}'.format(path, len(columns), _shown(short)))
    return [dict(zip(columns, row)) for row in rows[1:]]


def _key(columns):
    return lambda row: tuple(row[c] for c in columns)


def _shown(items):
    items = sorted(set(items))
    return ', '.join(str(i) for i in items[:SHOWN]) + (' ... ({} in all)'.format(len(items)) if len(items) > SHOWN else '')


def _repeated(items):
    return [item for item, n in collections.Counter(items).items() if n > 1]


def field_errors(name, rows):
    """Rules every table shares: a value where one is required, no surrounding blanks, no characters that break a line or
    a field, and rows in text order."""
    columns, errors = TABLES[name], []
    required = [c for c in columns if c not in MAY_BE_EMPTY[name]]
    if any(row[c] == '' for row in rows for c in required):
        errors.append('{}: empty {}'.format(name, _shown(c for row in rows for c in required if row[c] == '')))
    if any(v != v.strip() or re.search(r'[\t\r\n]', v) for row in rows for v in row.values()):
        errors.append('{}: a field starts or ends with a blank, or holds a tab or line break'.format(name))
    if [_key(columns)(r) for r in rows] != sorted(_key(columns)(r) for r in rows):
        errors.append('{}: the rows are not in text order'.format(name))
    return errors


def _file_name(source):
    return source.split('=', 1)[0]


def collection_errors(records):
    errors = []
    repeated = _repeated(c['collection'] for c in records)
    if repeated:
        errors.append('collections.tsv: repeated collection {}'.format(_shown(repeated)))
    for c in records:
        where, problems = 'collections.tsv, {}'.format(c['collection'] or '(no name)'), []
        if not COLLECTION_ID.fullmatch(c['collection']):
            problems.append('collection is lower-case letters, digits and _')
        if not ORGANISM.fullmatch(c['organism']):
            problems.append('organism is a name as homo_sapiens')
        if c['level'] not in ACCESSION:
            problems.append('level is mature or hairpin')
        if c['signed'] not in WEIGHTS:
            problems.append('signed is yes or no')
        counts = [c[k] for k in ('names', 'resolved', 'unresolved', 'ambiguous')]
        if not all(COUNT.fullmatch(n) for n in counts):
            problems.append('names, resolved, unresolved and ambiguous are counts')
        elif c['names_release'] == '' and any(n != '0' for n in counts):
            problems.append('a collection without names_release has no name counts')
        elif int(counts[0]) != sum(int(n) for n in counts[1:]):
            problems.append('names is resolved + unresolved + ambiguous')
        files = c['sources'].split(',')
        if not all(SOURCE_FILE.fullmatch(f) for f in files) or len({f.split('=')[0] for f in files}) != len(files) or \
                files != sorted(files, key=_file_name):
            problems.append('sources is one or more <file>=<SHA-256>, comma-separated, each file once, in file-name order')
        errors += ['{}: {}'.format(where, p) for p in problems]
    return errors


def set_errors(records, sets):
    errors = []
    signed = {c['collection']: c['signed'] for c in records}
    in_sets = {s['collection'] for s in sets}
    if in_sets - set(signed):
        errors.append('sets.tsv: no record in collections.tsv for {}'.format(_shown(in_sets - set(signed))))
    if set(signed) - in_sets:
        errors.append('collections.tsv: no sets for {}'.format(_shown(set(signed) - in_sets)))
    bad = [s['target'] for s in sets if not ACCESSION['mature'].fullmatch(s['target'])]
    if bad:
        errors.append('sets.tsv: target is the accession of a mature (MIMAT and seven digits), not {}'.format(_shown(bad)))
    repeated = _repeated(_key(SETS[:3])(s) for s in sets)
    if repeated:
        errors.append('sets.tsv: a member is listed more than once in its set: {}'.format(_shown(' '.join(k) for k in repeated)))
    wrong = {s['collection'] for s in sets if s['weight'] not in WEIGHTS.get(signed.get(s['collection']), (s['weight'],))}
    for name in sorted(wrong):
        errors.append('sets.tsv, {}: weight is {} in a{} collection'.format(
            name, ' or '.join(WEIGHTS[signed[name]]), ' signed' if signed[name] == 'yes' else 'n unsigned'))
    return errors


def interaction_errors(interactions):
    errors = []
    if any(i['target_level'] not in ACCESSION for i in interactions):
        errors.append('interactions.tsv: target_level is mature or hairpin')
    bad = [i['target'] for i in interactions if i['target_level'] in ACCESSION and not ACCESSION[i['target_level']].fullmatch(i['target'])]
    if bad:
        errors.append("interactions.tsv: target is the accession of its level (MIMAT or MI and seven digits), not {}".format(_shown(bad)))
    if any(i['direction'] not in DIRECTIONS for i in interactions):
        errors.append('interactions.tsv: direction is 1, -1 or 0')
    return errors


def unresolved_errors(records, unresolved):
    """unresolved.tsv lists exactly the names each collection record counts as unresolved and ambiguous."""
    errors, unresolved = [], unresolved or []
    by_name = {c['collection']: c for c in records}
    unknown = {u['collection'] for u in unresolved} - set(by_name)
    if unknown:
        errors.append('unresolved.tsv: no record in collections.tsv for {}'.format(_shown(unknown)))
    repeated = _repeated((u['collection'], u['name']) for u in unresolved)
    if repeated:
        errors.append('unresolved.tsv: a name is listed more than once for its collection: {}'.format(_shown(' '.join(k) for k in repeated)))
    for u in unresolved:
        level = by_name.get(u['collection'], {}).get('level')
        accessions = u['accessions'].split(',') if u['accessions'] else []
        if u['status'] not in ('unresolved', 'ambiguous'):
            errors.append('unresolved.tsv, {} {}: status is unresolved or ambiguous'.format(u['collection'], u['name']))
        elif u['status'] == 'unresolved' and accessions:
            errors.append('unresolved.tsv, {} {}: an unresolved name has no accessions'.format(u['collection'], u['name']))
        elif u['status'] == 'ambiguous' and level in ACCESSION and (
                len(accessions) < 2 or accessions != sorted(set(accessions)) or not all(ACCESSION[level].fullmatch(a) for a in accessions)):
            errors.append('unresolved.tsv, {} {}: an ambiguous name has two or more {} accessions, sorted, comma-separated'.format(
                u['collection'], u['name'], level))
    for c in records:
        listed = collections.Counter(u['status'] for u in unresolved if u['collection'] == c['collection'])
        if set(listed) - {'unresolved', 'ambiguous'}:
            continue  # reported as a wrong status
        if COUNT.fullmatch(c['unresolved']) and COUNT.fullmatch(c['ambiguous']) and \
                (listed['unresolved'], listed['ambiguous']) != (int(c['unresolved']), int(c['ambiguous'])):
            errors.append('unresolved.tsv: {} lists {} unresolved and {} ambiguous names, collections.tsv counts {} and {}'.format(
                c['collection'], listed['unresolved'], listed['ambiguous'], c['unresolved'], c['ambiguous']))
    return errors


def check(records, sets, interactions=None, unresolved=None):
    """The failed rules of a resource's tables (lists of dicts of strings), as messages; none when they are valid.
    Without `unresolved` no collection may count unresolved or ambiguous names."""
    tables = [('collections.tsv', records), ('sets.tsv', sets)] + \
             [(name, rows) for name, rows in (('interactions.tsv', interactions), ('unresolved.tsv', unresolved)) if rows is not None]
    errors = [e for name, rows in tables for e in field_errors(name, rows)]
    if not records:
        errors.append('collections.tsv: no collection')
    errors += collection_errors(records) + set_errors(records, sets) + unresolved_errors(records, unresolved)
    if interactions is not None:
        errors += interaction_errors(interactions)
    return errors


def read(directory):
    """(collection records, sets, interactions or None, unresolved or None) of a prepared directory."""
    tables = []
    for name, columns in TABLES.items():
        path = os.path.join(directory, name)
        if name in OPTIONAL and not os.path.exists(path):
            tables.append(None)
        else:
            tables.append(read_table(path, columns))
    return tuple(tables)


def validate(directory):
    """Stop with every failed rule of the prepared directory."""
    errors = check(*read(directory))
    if errors:
        raise ContractError('{}:\n  {}'.format(directory, '\n  '.join(errors)))


def _rows(name, rows):
    columns = TABLES[name]
    out = []
    for row in rows:
        if set(row) != set(columns):
            raise ContractError('{}: a row has the fields {}, not {}'.format(name, sorted(row), list(columns)))
        row = {c: str(row[c]) for c in columns}
        if name == 'collections.tsv':  # one order of the source files, whatever order the caller gives
            row['sources'] = ','.join(sorted(row['sources'].split(','), key=_file_name))
        out.append(row)
    return sorted(out, key=_key(columns))


def write(directory, records, sets, interactions=None, unresolved=None):
    """Write a resource's tables as `directory`: rows sorted, every value as text, checked first, then staged beside it,
    validated as read back and put in place of the previous tables as a whole (an optional table not given is gone).
    Nothing changes when a rule fails, or when the directory holds other files than the tables. `unresolved` is written
    when a collection has names that were not resolved."""
    tables = {'collections.tsv': _rows('collections.tsv', records), 'sets.tsv': _rows('sets.tsv', sets)}
    if interactions is not None:
        tables['interactions.tsv'] = _rows('interactions.tsv', interactions)
    unresolved = list(unresolved or ())  # an empty iterator writes no table, as an empty list does
    if unresolved:
        tables['unresolved.tsv'] = _rows('unresolved.tsv', unresolved)
    errors = check(tables['collections.tsv'], tables['sets.tsv'], tables.get('interactions.tsv'), tables.get('unresolved.tsv'))
    if errors:
        raise ContractError('not written, {}:\n  {}'.format(directory, '\n  '.join(errors)))
    directory = os.path.abspath(directory)
    if os.path.exists(directory):
        other = set(os.listdir(directory)) - set(TABLES)
        if other:
            raise ContractError('not written, {} holds other files than the tables: {}'.format(directory, _shown(other)))
    parent, base = os.path.split(directory)
    os.makedirs(parent, exist_ok=True)
    staged = tempfile.mkdtemp(prefix='.{}.new.'.format(base), dir=parent)
    try:
        os.chmod(staged, 0o777 & ~_umask())  # as os.makedirs would make it: mkdtemp's 0700 would hide the tables
        for name, rows in tables.items():
            with open(os.path.join(staged, name), 'w', encoding='utf-8', newline='') as fh:
                writer = csv.writer(fh, delimiter='\t', quoting=csv.QUOTE_NONE, lineterminator='\n', quotechar=None)
                writer.writerow(TABLES[name])
                writer.writerows([row[c] for c in TABLES[name]] for row in rows)
        validate(staged)  # as a reader reads it
        _replace(staged, directory)
    finally:
        shutil.rmtree(staged, ignore_errors=True)


def _umask():
    mask = os.umask(0)
    os.umask(mask)
    return mask


def _replace(staged, directory):
    """Put the staged directory in place of `directory` as a whole: a reader finds the old tables or the new ones."""
    if not os.path.exists(directory):
        os.rename(staged, directory)
        return
    old = tempfile.mkdtemp(prefix='.{}.old.'.format(os.path.basename(directory)), dir=os.path.dirname(directory))
    os.rmdir(old)
    os.rename(directory, old)
    try:
        os.rename(staged, directory)
    except OSError:
        os.rename(old, directory)
        raise
    shutil.rmtree(old)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    v = sub.add_parser('validate', help='check a prepared directory against the contract')
    v.add_argument('directory')
    args = parser.parse_args(argv)
    try:
        validate(args.directory)
    except (ContractError, OSError) as error:
        sys.exit('mirna_knowledge.py: {}'.format(error))
    print('{}: valid'.format(args.directory))


if __name__ == '__main__':
    main()
