"""miRPathDB's pathway sets as a knowledge resource (#582, task 5): one collection per family from the High tier at
p_adjust <= 0.05, names resolved as miRBase 21, the build's stops, and the getter (a dry run, and a real run that a
stale download stops)."""
import io
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb/scripts/mirpathdb.py'
sys.path.insert(0, str(SCRIPT.parent))
import mirna_knowledge  # noqa: E402
import mirpathdb  # noqa: E402

HEADER = '\t'.join(mirpathdb.COLUMNS)


def mature(number):
    return 'MIMAT{:07d}'.format(9000000 + number)


def row(mirna, term, p_adjust):
    return '\t'.join((mirna, term, '1e-05', str(p_adjust), '3', '0.001', '10', '100'))


FILLERS = ['hsa-miR-90{:02d}'.format(n) for n in range(4, 21)]  # 17 names of 21, all in one GO BP term
TABLES = {
    'hsa/GO_BP_HIGH.tsv': [row('hsa-miR-9001', 'GO:0000001', 0.01), row('hsa-miR-9002', 'GO:0000001', 0.05),  # at the threshold
                           row('hsa-miR-9003', 'GO:0000001', 0.06), row('hsa-miR-9001', 'GO:0000002', 0.2),  # above it
                           row('hsa-miR-9099', 'GO:0000003', 0.01),  # a name of 22 only: its term gets no member
                           *(row(name, 'GO:0000004', 0.001) for name in FILLERS)],
    'hsa/GO_CC_HIGH.tsv': [row('hsa-miR-9001', 'GO:0000005', 0.04)],
    'hsa/GO_MF_HIGH.tsv': [row('hsa-miR-9002', 'GO:0000006', 0.03)],
    'hsa/REACTOME_HIGH.tsv': [row('hsa-miR-9001', 'R-HSA-1', 0.001), row('hsa-miR-9002', 'R-HSA-1', 0.002)],
    'hsa/WIKIPATHWAYS_HIGH.tsv': [row('hsa-miR-9001', 'WP1', 0.2)],  # nothing passes: no collection
    'hsa/GO_BP_MEDIUM.tsv': [row('hsa-miR-9005', 'GO:0000001', 0.001)],  # another tier
    **{'mmu/{}_HIGH.tsv'.format(f): [row('mmu-miR-9001', term, 0.001)] for f, term in
       (('GO_BP', 'GO:0000001'), ('GO_CC', 'GO:0000005'), ('GO_MF', 'GO:0000006'), ('REACTOME', 'R-HSA-1'), ('WIKIPATHWAYS', 'WP1'))},
}
LABELS = {'GO:0000001': 'GO_BP', 'GO:0000002': 'GO_BP', 'GO:0000003': 'GO_BP', 'GO:0000004': 'GO_BP', 'GO:0000005': 'GO_CC',
          'GO:0000006': 'GO_MF', 'R-HSA-1': 'REACTOME', 'WP1': 'WIKIPATHWAYS'}


def write_inputs(base, tables=TABLES, labels=LABELS, header=HEADER, blank_label=None, repeated=None):
    with tarfile.open(base / 'enrichment_retained.tar.gz', 'w:gz') as archive:
        for name, rows in list(tables.items()) + ([(repeated, tables[repeated])] if repeated else []):
            data = ''.join(line + '\n' for line in [header, *rows]).encode()
            info = tarfile.TarInfo('enrichment_significant/' + name)
            info.size = len(data)
            archive.addfile(info, io.BytesIO(data))
    with open(base / 'pathway_labels.tsv', 'w') as fh:
        fh.write('\t'.join(mirpathdb.LABEL_COLUMNS) + '\n')
        fh.writelines('{}\t{}\tsource\t{}\tversion\tfalse\n'.format(term, '' if term == blank_label else 'term ' + term, family)
                      for term, family in labels.items())
    with open(base / 'names.tsv', 'w') as fh:
        fh.write('release\tlevel\tname\taccession\n')
        fh.writelines('21\tmature\thsa-miR-90{:02d}\t{}\n'.format(n, mature(n)) for n in range(1, 21))
        fh.write('22\tmature\thsa-miR-9001-5p\t{}\n22\tmature\thsa-miR-9099\t{}\n'.format(mature(1), mature(99)))
    (base / 'links.tsv').write_text('release\thairpin\tmature\tbasis\n21\tMI9000001\t{}\tgff3\n'.format(mature(1)))


def build_args(base, release='2027.1', organism='homo_sapiens'):
    return ['--release', release, '--organism', organism, '--archive', str(base / 'enrichment_retained.tar.gz'),
            '--labels', str(base / 'pathway_labels.tsv'), '--names', str(base / 'names.tsv'), '--links', str(base / 'links.tsv'),
            '--output', str(base / 'out'), '--record', str(base / 'record.tsv')]


def sets_of(sets, collection):
    found = {}
    for r in sets:
        if r['collection'] == collection:
            found.setdefault(r['source'], []).append(r['target'])
    return found


class BuildTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_inputs(self.base)

    def build(self, **kwargs):
        return subprocess.run([sys.executable, str(SCRIPT), *build_args(self.base, **kwargs)], capture_output=True, text=True)

    def built(self):
        result = self.build()
        self.assertEqual(result.returncode, 0, result.stderr)
        return mirna_knowledge.read(self.base / 'out')

    def test_one_collection_per_family_of_terms_at_the_threshold(self):
        _, sets, interactions, _ = self.built()
        self.assertIsNone(interactions)
        self.assertEqual(sets_of(sets, 'mirpathdb_go_bp'), {'GO:0000001': [mature(1), mature(2)], 'GO:0000004': [mature(n) for n in range(4, 21)]})
        self.assertEqual(sets_of(sets, 'mirpathdb_go_cc'), {'GO:0000005': [mature(1)]})
        self.assertEqual(sets_of(sets, 'mirpathdb_go_mf'), {'GO:0000006': [mature(2)]})
        self.assertEqual(sets_of(sets, 'mirpathdb_reactome'), {'R-HSA-1': [mature(1), mature(2)]})
        self.assertEqual({r['collection'] for r in sets}, {'mirpathdb_go_bp', 'mirpathdb_go_cc', 'mirpathdb_go_mf', 'mirpathdb_reactome'})
        self.assertEqual({r['weight'] for r in sets}, {'1'})

    def test_the_collection_records_and_unresolved_names(self):
        records, _, _, unresolved = self.built()
        by_name = {r['collection']: r for r in records}
        self.assertEqual(sorted(by_name), ['mirpathdb_go_bp', 'mirpathdb_go_cc', 'mirpathdb_go_mf', 'mirpathdb_reactome'])
        for record in records:
            self.assertEqual((record['resource'], record['release'], record['organism'], record['level'], record['signed'], record['names_release']),
                             ('miRPathDB', '2027.1', 'homo_sapiens', 'mature', 'no', '21'))
            self.assertRegex(record['sources'], r'^enrichment_retained\.tar\.gz=[0-9a-f]{64},names\.tsv=[0-9a-f]{64},pathway_labels\.tsv=[0-9a-f]{64}$')
            self.assertEqual((record['terms'], record['terms_url']), ('none stated', ''))
            self.assertIn('HIGH tier', record['rule'])
            self.assertIn('at or below 0.05', record['rule'])
        # GO BP: 20 names, hsa-miR-9099 (a name of 22) not resolved as 21
        self.assertEqual([by_name['mirpathdb_go_bp'][k] for k in ('names', 'resolved', 'unresolved', 'ambiguous')], ['20', '19', '1', '0'])
        self.assertEqual([by_name['mirpathdb_reactome'][k] for k in ('names', 'resolved', 'unresolved')], ['2', '2', '0'])
        self.assertEqual([(u['collection'], u['name'], u['status']) for u in unresolved], [('mirpathdb_go_bp', 'hsa-miR-9099', 'unresolved')])

    def test_the_record_counts_rows_and_sets(self):
        self.built()
        counts = {tuple(line.split('\t')[:2]): line.split('\t')[2] for line in (self.base / 'record.tsv').read_text().splitlines()[1:]}
        self.assertEqual((counts[('mirpathdb_go_bp', 'rows of the tier')], counts[('mirpathdb_go_bp', 'rows at or below the threshold')]), ('22', '20'))
        self.assertEqual((counts[('mirpathdb_go_bp', 'sets')], counts[('mirpathdb_go_bp', 'sets of one mature')], counts[('mirpathdb_go_bp', 'largest set')]),
                         ('2', '0', '17'))
        self.assertEqual((counts[('mirpathdb_wikipathways', 'rows at or below the threshold')], counts[('mirpathdb_wikipathways', 'sets')]), ('0', '0'))

    def test_a_family_whose_names_all_stay_unresolved_is_left_out(self):
        """Its only passing name is a name of 22; the organism stays under the limit through the other families."""
        write_inputs(self.base, tables={**TABLES, 'hsa/GO_CC_HIGH.tsv': [row('hsa-miR-9099', 'GO:0000005', 0.01)]})
        records, sets, _, unresolved = self.built()
        self.assertEqual([r['collection'] for r in records], ['mirpathdb_go_bp', 'mirpathdb_go_mf', 'mirpathdb_reactome'])
        self.assertNotIn('mirpathdb_go_cc', {r['collection'] for r in sets} | {u['collection'] for u in unresolved})
        self.assertIn('mirpathdb_go_cc\tnames not resolved\t1\nmirpathdb_go_cc\tsets\t0\n', (self.base / 'record.tsv').read_text())

    def test_mouse_reads_its_own_tables(self):
        with open(self.base / 'names.tsv', 'a') as fh:
            fh.write('21\tmature\tmmu-miR-9001\t{}\n'.format(mature(50)))
        result = self.build(organism='mus_musculus')
        self.assertEqual(result.returncode, 0, result.stderr)
        records, sets, _, _ = mirna_knowledge.read(self.base / 'out')
        self.assertEqual(len(records), 5)
        self.assertEqual({(r['source'], r['target']) for r in sets}, {(t, mature(50)) for t in ('GO:0000001', 'GO:0000005', 'GO:0000006', 'R-HSA-1', 'WP1')})

    def test_what_stops_the_build(self):
        bp = TABLES['hsa/GO_BP_HIGH.tsv']
        cases = [
            (dict(header='\t'.join(mirpathdb.COLUMNS[:5])), {}, 'the header must be mirna\tpathway_id'),
            (dict(tables={k: v for k, v in TABLES.items() if k != 'hsa/REACTOME_HIGH.tsv'}), {}, 'no table enrichment_significant/hsa/REACTOME_HIGH.tsv'),
            (dict(tables={**TABLES, 'hsa/GO_BP_HIGH.tsv': bp + [row('hsa-miR-9001', 'GO:0000001', 0.02)]}), {}, 'hsa-miR-9001 and GO:0000001 listed twice'),
            (dict(tables={**TABLES, 'hsa/GO_BP_HIGH.tsv': bp + [row('hsa-miR-9001', 'GO:0000009', 'NA')]}), {}, "p_adjust is a number from 0 to 1, not 'NA'"),
            (dict(tables={**TABLES, 'hsa/GO_BP_HIGH.tsv': bp + ['hsa-miR-9001\tGO:0000009\t1e-05']}), {}, '8 fields with a miRNA and a term expected'),
            (dict(tables={k: [r.replace('\t0.0', '\t0.9') for r in v] if k.startswith('hsa/') else v for k, v in TABLES.items()}), {},
             'no row of the HIGH tier at p_adjust <= 0.05 for homo_sapiens'),
            (dict(labels={k: v for k, v in LABELS.items() if k != 'R-HSA-1'}), {}, 'terms without a label, or without one of their family: R-HSA-1 (REACTOME)'),
            (dict(labels={**LABELS, 'GO:0000005': 'GO_BP'}), {}, 'terms without a label, or without one of their family: GO:0000005 (GO_CC)'),
            (dict(blank_label='GO:0000006'), {}, 'terms without a label, or without one of their family: GO:0000006 (GO_MF)'),
            (dict(tables={**TABLES, 'hsa/GO_CC_HIGH.tsv': TABLES['hsa/GO_CC_HIGH.tsv']}, repeated='hsa/GO_CC_HIGH.tsv'), {},
             'enrichment_significant/hsa/GO_CC_HIGH.tsv is in the archive twice'),
            (dict(tables={**TABLES, 'hsa/GO_BP_HIGH.tsv': bp + [row('hsa-miR-9098', 'GO:0000001', 0.01)]}), {},
             '2 of 21 mature names are not miRBase 21 names (limit 5%)'),
            ({}, dict(release='2.0'), 'miRPathDB release 2.0 is not known here'),
            ({}, dict(organism='danio_rerio'), 'miRPathDB has no tables for danio_rerio here'),
        ]
        for change, arguments, message in cases:
            with self.subTest(message=message):
                write_inputs(self.base, **change)
                result = self.build(**arguments)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse((self.base / 'out').exists())


def snakemake_run(work, organism='homo_sapiens', dry_run=True, ext='ext', allowed_rules=(), release='2027.1', store='https://wine.example/gcf'):
    settings = {'read_geometry': [50], 'organism': organism, 'ext_dir': str(work / ext),
                'db': {'mirbase': {'release': '23.1'}, 'mirpathdb': {'release': release}}, 'docker': {'default': 'example/default:1'},
                'winecellar': {'url': store}}
    (work / 'Snakefile').write_text(f'config.update({settings!r})\n'
                                    f'include: {str(ROOT / "utils.py")!r}\n'
                                    f'include: {str(ROOT / "gcfdb/mirpathdb.db")!r}\n'
                                    "print('INPUTS', *rules.mirpathdb.input, sep='\\t')\n"
                                    'rule mirpathdb_all:\n    input: rules.mirpathdb.output\n')
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    allowed = ['--allowed-rules', *allowed_rules] if allowed_rules else []
    result = subprocess.run([sys.executable, '-m', 'snakemake', *(['-n'] if dry_run else []), *allowed, '-p', '--cores', '1', 'mirpathdb_all'],
                            cwd=work, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


class GetterTests(unittest.TestCase):
    def test_the_tables_are_built_from_the_pinned_downloads_and_the_name_table(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work)
            self.assertEqual(returncode, 0, output)
            for job, count in (('mirpathdb', 1), ('mirpathdb_download', 2), ('mirbase_names', 1), ('mirbase_names_download', 12)):
                self.assertRegex(output, r'\b{}\s+{}\b'.format(job, count))
            for name in ('enrichment_retained.tar.gz', 'pathway_labels.tsv'):
                self.assertIn('wget  -q -O {}.download https://wine.example/gcf/mirpathdb/2027.1/{}'.format(
                    work / 'ext/mirpathdb/2027.1' / name, name), output)
            self.assertIn('f9dd95e7e388bbbafaf4ada00b5427fe889bca2017ac57eaee2bb6f0478c5e9c', output)
            self.assertRegex(output, re.escape(str(work / 'ext/mirpathdb/2027.1/homo_sapiens')) + r'/mirpathdb\.[0-9a-f]{12}/sets\.tsv')
            self.assertIn('--release 2027.1 --organism homo_sapiens', output)

    def test_a_source_that_is_not_the_pinned_download_stops_the_build(self):
        """A real run with every input in place but stale sources (the reference root has a blank in its name)."""
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work, ext='ext root')
            self.assertEqual(returncode, 0, output)
            inputs = [Path(p) for p in next(line for line in output.splitlines() if line.startswith('INPUTS\t')).split('\t')[1:]]
            write_inputs(work)
            for path, name in zip(inputs, ('enrichment_retained.tar.gz', 'pathway_labels.tsv', 'names.tsv', 'links.tsv')):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes((work / name).read_bytes())
            # only the build may run: a test that went wrong must not download
            returncode, output = snakemake_run(work, dry_run=False, ext='ext root', allowed_rules=('mirpathdb', 'mirpathdb_all'))
            self.assertNotEqual(returncode, 0, output)
            self.assertIn('mirpathdb: a source is not the download pinned in gcfdb/checksums/mirpathdb.sha256', output)
            self.assertRegex(output, r"mirpathdb/2027\.1/enrichment_retained\.tar\.gz'?: FAILED")
            self.assertRegex(output, r"mirpathdb/2027\.1/pathway_labels\.tsv'?: FAILED")
            self.assertRegex(output, r'\bmirpathdb\s+1\b')
            self.assertNotRegex(output, r'mirpathdb_download|mirbase_names_download')
            self.assertEqual(list((work / 'ext root/mirpathdb/2027.1/homo_sapiens').glob('mirpathdb.*/*.tsv')), [])

    def test_mouse_builds_its_own(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), 'mus_musculus')
            self.assertEqual(returncode, 0, output)
            self.assertIn('--organism mus_musculus', output)
            self.assertIn('mirpathdb/2027.1/mus_musculus/mirpathdb.', output)
            self.assertRegex(output, r'\bmirpathdb_download\s+2\b')

    def test_the_store_url_is_one_shell_argument(self):
        """A store URL with a shell metacharacter reaches wget, the error message and the log quoted, as one argument."""
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), store='https://wine.example/a&b')
            self.assertEqual(returncode, 0, output)
            self.assertIn(".download 'https://wine.example/a&b/mirpathdb/2027.1/enrichment_retained.tar.gz'", output)
            self.assertNotRegex(output, r"[^']https://wine\.example/a&b")

    def test_a_release_that_is_not_served_stops_the_workflow(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), release='2.0')
            self.assertNotEqual(returncode, 0)
            self.assertIn("db.mirpathdb.release: one of 2027.1, got '2.0'", output)


if __name__ == '__main__':
    unittest.main()
