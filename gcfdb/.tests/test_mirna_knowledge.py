"""The prepared tables of a miRNA knowledge resource (#582, smallrna/docs/knowledge-resources.md): one way to write
them, and every rule of the validator failing on its own."""
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb/scripts/mirna_knowledge.py'
sys.path.insert(0, str(SCRIPT.parent))
import mirna_knowledge  # noqa: E402

SHA = 'a' * 64


def record(collection, **change):
    """A collection record: by default one computed from the reference (no names to resolve), unsigned."""
    row = dict(collection=collection, resource='miRBase', release='23.1', organism='homo_sapiens', level='mature',
               set='matures with one seed', rule='positions 2 to 8 of the mature sequence', signed='no', names_release='',
               names=0, resolved=0, unresolved=0, ambiguous=0, sources='mature.fa=' + SHA, terms='public domain',
               terms_url='https://example.org/LICENSE')
    row.update(change)
    return row


def member(collection, source, target, weight=1):
    return dict(collection=collection, source=source, target=target, weight=weight)


def statement(regulator, target, level='hairpin', direction=1, **change):
    row = dict(regulator=regulator, regulator_type='tf', target=target, target_level=level, direction=direction,
               evidence='literature', reference='10000001', context='')
    row.update(change)
    return row


def unresolved(collection, name, status='unresolved', accessions=''):
    return dict(collection=collection, name=name, status=status, accessions=accessions)


def resource():
    """Two collections of one resource: a transcription factor's miRNAs, unsigned and with the stated direction; one of
    the resource's four hairpin names is not a miRBase 22 name."""
    signed = dict(resource='TransmiR', release='3.0', level='hairpin', set='transcription factor: the miRNAs it regulates',
                  names_release='22', names=4, resolved=3, unresolved=1, ambiguous=0, sources='db_literaturev3.txt=' + SHA,
                  terms='freely available for academic usage', terms_url='')
    records = [record('tf', rule='every pair', **signed), record('tf_signed', rule='pairs with one direction', signed='yes', **signed)]
    sets = [member('tf', 'TF2', 'MIMAT0000002'), member('tf', 'TF1', 'MIMAT0000002'), member('tf', 'TF1', 'MIMAT0000001'),
            member('tf_signed', 'TF1', 'MIMAT0000001', -1), member('tf_signed', 'TF2', 'MIMAT0000002')]
    interactions = [statement('TF2', 'MI0000002'), statement('TF1', 'MI0000001', direction=-1), statement('TF1', 'MI0000002', direction=0),
                    statement('TF1', 'MI0000001', direction=-1, reference='10000002')]
    return records, sets, interactions, [unresolved('tf', 'hsa-mir-9999'), unresolved('tf_signed', 'hsa-mir-9999')]


def text_rows(name, table):
    """Rows as the validator reads them from a file: every value as text, in text order, nothing else changed."""
    columns = mirna_knowledge.TABLES[name]
    return sorted(({c: str(row[c]) for c in columns} for row in table), key=lambda row: tuple(row[c] for c in columns))


class WriteTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def test_written_tables_are_valid_and_the_same_whatever_the_order_of_the_rows(self):
        records, sets, interactions, names = resource()
        mirna_knowledge.write(self.base / 'a', records, sets, interactions, names)
        mirna_knowledge.write(self.base / 'b', records[::-1], sets[::-1], interactions[::-1], names[::-1])
        mirna_knowledge.validate(self.base / 'a')
        for name in ('collections.tsv', 'sets.tsv', 'interactions.tsv', 'unresolved.tsv'):
            self.assertEqual((self.base / 'a' / name).read_bytes(), (self.base / 'b' / name).read_bytes(), name)
        lines = (self.base / 'a/sets.tsv').read_text().splitlines()
        self.assertEqual(lines[0], 'collection\tsource\ttarget\tweight')
        self.assertEqual(lines[1:], ['tf\tTF1\tMIMAT0000001\t1', 'tf\tTF1\tMIMAT0000002\t1', 'tf\tTF2\tMIMAT0000002\t1',
                                     'tf_signed\tTF1\tMIMAT0000001\t-1', 'tf_signed\tTF2\tMIMAT0000002\t1'])
        self.assertEqual((self.base / 'a/interactions.tsv').read_text().splitlines()[1],
                         'TF1\ttf\tMI0000001\thairpin\t-1\tliterature\t10000001\t')

    def test_a_resource_without_relations_has_no_interactions_table(self):
        mirna_knowledge.write(self.base, [record('seed_family')], [member('seed_family', 'GAGGTAG', 'MIMAT0000001')])
        self.assertEqual(sorted(p.name for p in self.base.iterdir()), ['collections.tsv', 'sets.tsv'])
        mirna_knowledge.validate(self.base)
        self.assertEqual(mirna_knowledge.read(self.base)[2:], (None, None))

    def test_a_collection_of_several_source_files_is_valid(self):
        records = [record('go_bp', resource='miRPathDB', release='2027.1', names_release='21', names=3, resolved=2, ambiguous=1,
                          sources='enrichment_retained.tar.gz={0},pathway_labels.tsv={0}'.format(SHA), terms=mirna_knowledge.NO_TERMS, terms_url='')]
        mirna_knowledge.write(self.base, records, [member('go_bp', 'GO:0000001', 'MIMAT0000001')], None,
                              [unresolved('go_bp', 'hsa-miR-9999', 'ambiguous', 'MIMAT0000001,MIMAT0000002')])
        mirna_knowledge.validate(self.base)

    def test_a_rewrite_replaces_the_tables_as_a_whole(self):
        records, sets, interactions, names = resource()
        mirna_knowledge.write(self.base / 'out', records, sets, interactions, names)
        mirna_knowledge.write(self.base / 'out', [record('seed_family')], [member('seed_family', 'GAGGTAG', 'MIMAT0000001')])
        self.assertEqual(sorted(p.name for p in (self.base / 'out').iterdir()), ['collections.tsv', 'sets.tsv'])  # no old optional tables
        self.assertEqual([p.name for p in self.base.iterdir()], ['out'])  # nothing staged is left
        before = {p.name: p.read_bytes() for p in (self.base / 'out').iterdir()}
        with self.assertRaisesRegex(mirna_knowledge.ContractError, 'not written'):
            mirna_knowledge.write(self.base / 'out', records, sets + [member('tf', 'TF3', 'miR-21')], interactions, names)
        self.assertEqual({p.name: p.read_bytes() for p in (self.base / 'out').iterdir()}, before)

    def test_a_directory_with_other_files_is_not_replaced(self):
        (self.base / 'out').mkdir()
        (self.base / 'out' / 'notes.txt').write_text('kept\n')
        with self.assertRaisesRegex(mirna_knowledge.ContractError, 'holds other files than the tables: notes.txt'):
            mirna_knowledge.write(self.base / 'out', *resource())
        self.assertEqual([p.name for p in (self.base / 'out').iterdir()], ['notes.txt'])

    def test_the_tables_get_the_mode_of_a_new_directory(self):
        mask = os.umask(0o022)
        try:
            mirna_knowledge.write(self.base / 'out', *resource())
        finally:
            os.umask(mask)
        self.assertEqual(stat.S_IMODE((self.base / 'out').stat().st_mode), 0o755)
        self.assertEqual(stat.S_IMODE((self.base / 'out' / 'sets.tsv').stat().st_mode), 0o644)

    def test_an_empty_iterator_of_unresolved_names_writes_no_table(self):
        mirna_knowledge.write(self.base / 'out', [record('seed_family')], [member('seed_family', 'GAGGTAG', 'MIMAT0000001')], None, iter([]))
        self.assertEqual(sorted(p.name for p in (self.base / 'out').iterdir()), ['collections.tsv', 'sets.tsv'])

    def test_the_source_files_are_written_in_one_order(self):
        sources = ['pathway_labels.tsv=' + SHA, 'enrichment_retained.tar.gz=' + 'b' * 64]
        for name, order in (('a', sources), ('b', sources[::-1])):
            mirna_knowledge.write(self.base / name, [record('go_bp', sources=','.join(order))], [member('go_bp', 'GO:0000001', 'MIMAT0000001')])
        self.assertEqual((self.base / 'a/collections.tsv').read_bytes(), (self.base / 'b/collections.tsv').read_bytes())
        self.assertIn('enrichment_retained.tar.gz={},pathway_labels.tsv={}'.format('b' * 64, SHA), (self.base / 'a/collections.tsv').read_text())

    def test_nothing_is_written_when_a_rule_fails(self):
        records, sets, interactions, names = resource()
        with self.assertRaisesRegex(mirna_knowledge.ContractError, 'not written'):
            mirna_knowledge.write(self.base / 'out', records, sets + [member('tf', 'TF3', 'hsa-miR-21-5p')], interactions, names)
        self.assertFalse((self.base / 'out').exists())
        with self.assertRaisesRegex(mirna_knowledge.ContractError, 'a row has the fields'):
            mirna_knowledge.write(self.base / 'out', records, [dict(member('tf', 'TF1', 'MIMAT0000001'), label='x')])
        self.assertFalse((self.base / 'out').exists())


class RuleTests(unittest.TestCase):
    """Each rule fails alone: the valid resource with one change gives that rule's message, and only it."""

    def failed(self, change):
        records, sets, interactions, names = resource()
        change(records, sets, interactions, names)
        rows = [text_rows(name, table) for name, table in
                (('collections.tsv', records), ('sets.tsv', sets), ('interactions.tsv', interactions), ('unresolved.tsv', names))]
        return mirna_knowledge.check(*rows)

    def test_the_valid_resource_fails_no_rule(self):
        self.assertEqual(self.failed(lambda r, s, i, u: None), [])

    def test_each_rule(self):
        def setting(table, index, **values):
            def change(records, sets, interactions, names):
                {'records': records, 'sets': sets, 'interactions': interactions, 'unresolved': names}[table][index].update(values)
            return change

        def rename(old, new):  # in the record and in its sets, so only the name's own rule fails
            def change(records, sets, interactions, names):
                for row in records + sets + names:
                    if row['collection'] == old:
                        row['collection'] = new
            return change
        cases = [
            (setting('sets', 0, target='hsa-miR-21-5p'), 'target is the accession of a mature'),
            (setting('sets', 0, target='MI0000002'), 'target is the accession of a mature'),
            (setting('sets', 0, weight=-1), 'sets.tsv, tf: weight is 1 in an unsigned collection'),
            (setting('sets', 3, weight=0.5), 'sets.tsv, tf_signed: weight is 1 or -1 in a signed collection'),
            (setting('sets', 0, weight='1.0'), 'sets.tsv, tf: weight is 1 in an unsigned collection'),
            (setting('sets', 0, source=''), 'sets.tsv: empty source'),
            (setting('sets', 0, source='TF2 '), 'sets.tsv: a field starts or ends with a blank'),
            (lambda r, s, i, u: s.append(member('tf', 'TF1', 'MIMAT0000001')), 'a member is listed more than once in its set: tf TF1 MIMAT0000001'),
            (lambda r, s, i, u: s.append(member('other', 'TF1', 'MIMAT0000001')), 'sets.tsv: no record in collections.tsv for other'),
            (lambda r, s, i, u: r.append(record('empty')), 'collections.tsv: no sets for empty'),
            (rename('tf', 'TF sets'), 'collection is lower-case letters, digits and _'),
            (setting('records', 0, organism='human'), 'organism is a name as homo_sapiens'),
            (setting('records', 0, level='precursor'), 'level is mature or hairpin'),
            (setting('records', 0, signed='true'), 'signed is yes or no'),
            (setting('records', 0, resolved=2), 'names is resolved + unresolved + ambiguous'),
            (setting('records', 0, resolved=2, ambiguous=1), 'unresolved.tsv: tf lists 1 unresolved and 0 ambiguous names, collections.tsv counts 1 and 1'),
            (lambda r, s, i, u: u.pop(0), 'unresolved.tsv: tf lists 0 unresolved and 0 ambiguous names, collections.tsv counts 1 and 0'),
            (lambda r, s, i, u: u.append(unresolved('other', 'x')), 'unresolved.tsv: no record in collections.tsv for other'),
            (setting('unresolved', 0, status='renamed'), 'unresolved.tsv, tf hsa-mir-9999: status is unresolved or ambiguous'),
            (setting('unresolved', 0, accessions='MI0000003'), 'unresolved.tsv, tf hsa-mir-9999: an unresolved name has no accessions'),
            (setting('unresolved', 0, name=''), 'unresolved.tsv: empty name'),
            (setting('records', 0, names='many'), 'names, resolved, unresolved and ambiguous are counts'),
            (setting('records', 0, names_release=''), 'a collection without names_release has no name counts'),
            (setting('records', 0, sources='db.txt'), 'sources is one or more <file>=<SHA-256>'),
            (setting('records', 0, sources='db.txt={0},db.txt={0}'.format(SHA)), 'sources is one or more <file>=<SHA-256>'),
            (setting('records', 0, sources='db.txt=' + SHA.upper()), 'sources is one or more <file>=<SHA-256>'),
            (setting('records', 0, sources='z.txt={0},a.txt={0}'.format(SHA)), 'each file once, in file-name order'),
            (setting('sets', 0, target='MIMAT\uff10\uff10\uff10\uff10\uff10\uff10\uff12'), 'target is the accession of a mature'),
            (setting('records', 0, terms=''), 'collections.tsv: empty terms'),
            (setting('records', 0, release=''), 'collections.tsv: empty release'),
            (setting('interactions', 0, target='MIMAT0000002'), 'interactions.tsv: target is the accession of its level'),
            (setting('interactions', 0, target_level='gene'), 'interactions.tsv: target_level is mature or hairpin'),
            (setting('interactions', 0, direction='+'), 'interactions.tsv: direction is 1, -1 or 0'),
            (setting('interactions', 0, regulator=''), 'interactions.tsv: empty regulator'),
        ]
        for change, message in cases:
            with self.subTest(message=message):
                errors = self.failed(change)
                self.assertEqual(len(errors), 1, errors)
                self.assertIn(message, errors[0])

    def test_a_repeated_collection_is_named(self):
        errors = self.failed(lambda r, s, i, u: r.append(dict(r[0])))
        self.assertTrue(any('collections.tsv: repeated collection tf' in e for e in errors), errors)

    def test_an_ambiguous_name_lists_its_accessions_of_the_collection_level(self):
        def ambiguous(accessions):
            def change(records, sets, interactions, names):
                records[0].update(unresolved=0, ambiguous=1)
                names[0].update(status='ambiguous', accessions=accessions)
            return change
        self.assertEqual(self.failed(ambiguous('MI0000003,MI0000004')), [])
        for accessions in ('MI0000003', 'MI0000004,MI0000003', 'MIMAT0000003,MIMAT0000004', 'MI0000003,MI0000003'):
            with self.subTest(accessions=accessions):
                errors = self.failed(ambiguous(accessions))
                self.assertEqual(len(errors), 1, errors)
                self.assertIn('an ambiguous name has two or more hairpin accessions, sorted', errors[0])

    def test_a_repeated_name_is_named(self):
        errors = self.failed(lambda r, s, i, u: (r[0].update(names=5, unresolved=2), u.append(dict(u[0]))))
        self.assertTrue(any('a name is listed more than once for its collection: tf hsa-mir-9999' in e for e in errors), errors)

    def test_without_the_record_no_collection_counts_unresolved_names(self):
        records, sets, interactions, _ = resource()
        rows = [text_rows(n, t) for n, t in (('collections.tsv', records), ('sets.tsv', sets), ('interactions.tsv', interactions))]
        self.assertEqual(sorted(e for e in mirna_knowledge.check(*rows) if 'unresolved.tsv' in e), [
            'unresolved.tsv: tf lists 0 unresolved and 0 ambiguous names, collections.tsv counts 1 and 0',
            'unresolved.tsv: tf_signed lists 0 unresolved and 0 ambiguous names, collections.tsv counts 1 and 0'])

    def test_a_resource_needs_a_collection(self):
        self.assertIn('collections.tsv: no collection', mirna_knowledge.check([], []))


class FileTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        mirna_knowledge.write(self.base, *resource())

    def run_cli(self):
        return subprocess.run([sys.executable, str(SCRIPT), 'validate', str(self.base)], capture_output=True, text=True)

    def rewrite(self, name, change):
        path = self.base / name
        path.write_text(change(path.read_text()))

    def test_validate_accepts_the_written_directory(self):
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('valid', result.stdout)

    def test_validate_lists_every_failed_rule(self):
        self.rewrite('sets.tsv', lambda text: text.replace('tf\tTF1\tMIMAT0000001\t1', 'tf\tTF1\tmiR-1\t2'))
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('target is the accession of a mature', result.stderr)
        self.assertIn('weight is 1 in an unsigned collection', result.stderr)

    def test_rows_out_of_text_order_fail(self):
        def swap(text):
            lines = text.splitlines()
            return '\n'.join([lines[0], lines[2], lines[1]] + lines[3:]) + '\n'
        self.rewrite('sets.tsv', swap)
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('sets.tsv: the rows are not in text order', result.stderr)

    def test_another_header_or_a_short_line_fails(self):
        self.rewrite('collections.tsv', lambda text: text.replace('terms_url', 'url', 1))
        self.assertIn('the header must be', self.run_cli().stderr)
        mirna_knowledge.write(self.base, *resource())
        self.rewrite('sets.tsv', lambda text: text + 'tf_signed\tTF3\n')
        self.assertIn('4 fields expected on every line, not on lines 7', self.run_cli().stderr)

    def test_line_ends_other_than_a_line_feed_fail(self):
        for change in (lambda text: text.replace('\n', '\r\n'), lambda text: text.rstrip('\n')):
            mirna_knowledge.write(self.base, *resource())
            self.rewrite('sets.tsv', change)
            with self.subTest(change=change):
                self.assertIn('every line, the last too, ends with a line feed only', self.run_cli().stderr)

    def test_a_table_that_is_not_utf8_fails(self):
        (self.base / 'sets.tsv').write_bytes((self.base / 'sets.tsv').read_bytes().replace(b'TF1', b'TF\xe91', 1))
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('sets.tsv: not UTF-8', result.stderr)

    def test_a_missing_table_fails(self):
        (self.base / 'sets.tsv').unlink()
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('sets.tsv', result.stderr)


if __name__ == '__main__':
    unittest.main()
