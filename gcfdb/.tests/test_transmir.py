"""TransmiR's literature set as a knowledge resource (#582, task 4): statements, name resolution with numbered loci, the
unsigned and signed sets, the build's stops, and the getter (a dry run, and a real run that a stale download stops)."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb/scripts/transmir.py'
sys.path.insert(0, str(SCRIPT.parent))
import mirna_knowledge  # noqa: E402
import transmir  # noqa: E402

# The miRBase 22 name table of a synthetic human release: hairpin number → (name, mature numbers). 9002 has two numbered
# loci that share mature 3, and mature 4 is of locus 2 only; mature 5 comes from hairpins 4 and 5; hsa-mir-9006 is a name
# of 23.1 only.
HAIRPINS = {1: ('hsa-mir-9001', (1, 2)), 2: ('hsa-mir-9002-1', (3,)), 3: ('hsa-mir-9002-2', (3, 4)), 4: ('hsa-mir-9003', (5,)),
            5: ('hsa-mir-9004', (5, 6)), 6: ('hsa-mir-9005', (7,)),
            **{n: ('hsa-mir-90{}'.format(n), (n,)) for n in range(10, 22)}}  # 12 more, each named once below


def hairpin(number):
    return 'MI{:07d}'.format(9000000 + number)


def mature(number):
    return 'MIMAT{:07d}'.format(9000000 + number)


def line(tf, mir, action, pmid, species='H.sapiens', tissue='', evidence='literature'):
    return '\t'.join((tf, mir, '', '', action, str(pmid), evidence, tissue, species)) + '\n'


LINES = [
    line('TFA', 'hsa-mir-9001', 'Activation', 1, tissue='liver'), line('TFA', 'hsa-mir-9001', 'Activation(feedback)', 2),
    line('TFB', 'hsa-mir-9001', 'Activation', 3), line('TFB', 'hsa-mir-9001', 'Repression', 4),  # both directions
    line('TFC', 'hsa-mir-9002', 'Regulation', 5),  # the stem of hsa-mir-9002-1 and -2, without a direction
    line('TFI', 'hsa-mir-9002', 'Activation', 13), line('TFI', 'hsa-mir-9002-2', 'Repression', 14),  # the stem and its locus 2
    line('TFD', 'hsa-mir-9003', 'Repression', 6), line('TFD', 'hsa-mir-9004', 'regulatory network', 7),  # mature 5 twice
    line('TFE ', ' hsa-mir-9005 ', 'Activation', 8),  # blanks as in the source
    line('TFE', 'mmu-mir-9005', 'Activation', 9),  # a mouse name in a human line
    line('TFF', 'hsa-mir-9006', 'Activation', 10),  # not a name of 22
    line('Tfa', 'mmu-mir-9001', 'Repression', 11, 'M.musculus'), line('PHR1', 'fve-MIR9001', 'A negative regulatory loop(feedback)', 12, 'F.vesca'),
    *(line('TFG', 'hsa-mir-90{}'.format(n), 'Activation', 100 + n) for n in range(10, 22)),
]


def write_inputs(base, lines=LINES, hairpins=HAIRPINS, extra_names=()):
    (base / 'db_literaturev3.txt').write_text(''.join(lines), encoding='utf-8')
    with open(base / 'names.tsv', 'w') as fh:
        fh.write('release\tlevel\tname\taccession\n')
        fh.writelines('22\thairpin\t{}\t{}\n'.format(name, hairpin(n)) for n, (name, _) in hairpins.items())
        fh.write('23.1\thairpin\thsa-mir-9006\tMI9000099\n')
        fh.writelines('22\thairpin\t{}\t{}\n'.format(name, accession) for name, accession in extra_names)
    with open(base / 'links.tsv', 'w') as fh:
        fh.write('release\thairpin\tmature\tbasis\n')
        fh.writelines('22\t{}\t{}\tgff3\n'.format(hairpin(n), mature(m)) for n, (_, ms) in hairpins.items() for m in ms)


def build_args(base, release='3.0', organism='homo_sapiens'):
    return ['--release', release, '--organism', organism, '--source', str(base / 'db_literaturev3.txt'), '--names', str(base / 'names.tsv'),
            '--links', str(base / 'links.tsv'), '--output', str(base / 'out'), '--record', str(base / 'record.tsv')]


def sets_of(sets, collection):
    found = {}
    for row in sets:
        if row['collection'] == collection:
            found.setdefault(row['source'], {})[row['target']] = row['weight']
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

    def test_one_interaction_per_statement_and_target(self):
        _, _, interactions, _ = self.built()
        rows = [(i['regulator'], i['target'], i['direction'], i['reference']) for i in interactions if i['regulator'] != 'TFG']
        self.assertEqual(rows, [
            ('TFA', hairpin(1), '1', '1'), ('TFA', hairpin(1), '1', '2'), ('TFB', hairpin(1), '-1', '4'), ('TFB', hairpin(1), '1', '3'),
            ('TFC', mature(3), '0', '5'),  # the stem: the mature both loci share, not mature 4 of locus 2 only
            ('TFD', hairpin(4), '-1', '6'), ('TFD', hairpin(5), '0', '7'), ('TFE', hairpin(6), '1', '8'),
            ('TFI', hairpin(3), '-1', '14'), ('TFI', mature(3), '1', '13')])
        first = interactions[0]
        self.assertEqual((first['regulator_type'], first['target_level'], first['evidence'], first['context']), ('tf', 'hairpin', 'literature', 'liver'))
        self.assertEqual({i['target_level'] for i in interactions if i['regulator'] == 'TFC'}, {'mature'})
        self.assertEqual(len(interactions), 10 + 12)

    def test_the_sets_by_tf(self):
        _, sets, _, _ = self.built()
        unsigned, signed = sets_of(sets, 'transmir_literature'), sets_of(sets, 'transmir_literature_signed')
        self.assertEqual(unsigned['TFA'], {mature(1): '1', mature(2): '1'})  # both arms
        self.assertEqual(unsigned['TFC'], {mature(3): '1'})  # the shared mature only
        self.assertEqual(unsigned['TFI'], {mature(3): '1', mature(4): '1'})
        self.assertEqual(unsigned['TFD'], {mature(5): '1', mature(6): '1'})
        self.assertEqual(sorted(unsigned), ['TFA', 'TFB', 'TFC', 'TFD', 'TFE', 'TFG', 'TFI'])  # no mouse or other species
        self.assertEqual(signed['TFA'], {mature(1): '1', mature(2): '1'})
        self.assertNotIn('TFB', signed)  # activation and repression
        self.assertNotIn('TFC', signed)  # no direction
        self.assertEqual(signed['TFD'], {mature(5): '-1'})  # repression through 9003, none through 9004; mature 6 has none
        self.assertEqual(signed['TFE'], {mature(7): '1'})
        # the stem's activation reaches the shared mature 3 only: locus 2's repression keeps mature 4 signed
        self.assertEqual(signed['TFI'], {mature(4): '-1'})

    def test_the_collection_records_and_unresolved_names(self):
        records, _, _, unresolved = self.built()
        self.assertEqual([r['collection'] for r in records], ['transmir_literature', 'transmir_literature_signed'])
        for record in records:
            self.assertEqual((record['resource'], record['release'], record['organism'], record['level'], record['names_release']),
                             ('TransmiR', '3.0', 'homo_sapiens', 'hairpin', '22'))
            # 20 names: 17 exact, hsa-mir-9002 by its loci, mmu-mir-9005 and hsa-mir-9006 not resolved
            self.assertEqual([record[k] for k in ('names', 'resolved', 'unresolved', 'ambiguous')], ['20', '18', '2', '0'])
            self.assertRegex(record['sources'], r'^db_literaturev3\.txt=[0-9a-f]{64},links\.tsv=[0-9a-f]{64},names\.tsv=[0-9a-f]{64}$')
            self.assertEqual((record['terms'], record['terms_url']), (transmir.TERMS, 'http://www.cuilab.cn/transmir'))
        self.assertEqual([r['signed'] for r in records], ['no', 'yes'])
        self.assertIn('numbered loci', records[0]['rule'])
        self.assertIn('one direction and none the other', records[1]['rule'])
        self.assertEqual(sorted((u['collection'], u['name'], u['status']) for u in unresolved),
                         [(c, n, 'unresolved') for c in ('transmir_literature', 'transmir_literature_signed') for n in ('hsa-mir-9006', 'mmu-mir-9005')])

    def test_the_record_counts_and_lists_the_loci(self):
        self.built()
        record = dict(line.split('\t') for line in (self.base / 'record.tsv').read_text().splitlines()[1:])
        self.assertEqual((record['statements'], record['statements resolved'], record['statements not resolved']), ('24', '22', '2'))
        # TFB on both arms, TFI on mature 3
        self.assertEqual((record['names resolved by their numbered loci'], record['pairs with both directions']), ('1', '3'))
        self.assertEqual(record['numbered loci of hsa-mir-9002'], 'hsa-mir-9002-1,hsa-mir-9002-2')

    def test_what_stops_the_build(self):
        unknown = [line('TFH', 'hsa-mir-77{}'.format(n), 'Activation', 200 + n) for n in range(2)]  # 4 of 22 names: above 15 %
        cases = [
            (dict(lines=LINES + [line('TFH', 'hsa-mir-9001', 'Induction', 13)]), {}, "an action not in ACTIONS: 'Induction'"),
            (dict(lines=LINES + ['TFH\thsa-mir-9001\tActivation\n']), {}, 'line 27: 3 fields, not 9'),
            (dict(lines=LINES + [line('TFH', 'hsa-mir-9001', 'Activation', 'PMC1')]), {}, "a PubMed ID of digits, not 'PMC1'"),
            (dict(lines=LINES + unknown), {}, '4 of 22 hairpin names are not miRBase 22 names (limit 15%)'),
            (dict(hairpins={**HAIRPINS, 3: ('hsa-mir-9002-2', (4,))}), {}, 'hsa-mir-9002: its loci hsa-mir-9002-1, hsa-mir-9002-2 share no mature'),
            (dict(extra_names=[('hsa-mir-9002-2', 'MI9000098')]), {}, 'hsa-mir-9002: its loci hsa-mir-9002-2 have more than one accession'),
            ({}, dict(release='2.0'), 'TransmiR release 2.0 is not known here'),
            ({}, dict(organism='danio_rerio'), 'TransmiR has no statements for danio_rerio here'),
            ({}, dict(organism='rattus_norvegicus'), 'no statement for R.norvegicus'),
        ]
        for change, arguments, message in cases:
            with self.subTest(message=message):
                write_inputs(self.base, **change)
                result = self.build(**arguments)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse((self.base / 'out').exists())


def snakemake_run(work, organism='homo_sapiens', dry_run=True, ext='ext', allowed_rules=(), release='3.0', store='https://wine.example/gcf'):
    settings = {'read_geometry': [50], 'organism': organism, 'ext_dir': str(work / ext),
                'db': {'mirbase': {'release': '23.1'}, 'transmir': {'release': release}}, 'docker': {'default': 'example/default:1'},
                'winecellar': {'url': store}}
    (work / 'Snakefile').write_text(f'config.update({settings!r})\n'
                                    f'include: {str(ROOT / "utils.py")!r}\n'
                                    f'include: {str(ROOT / "gcfdb/transmir.db")!r}\n'
                                    "print('INPUTS', TRANSMIR_SOURCE, MIRBASE_NAMES, MIRBASE_HAIRPIN_MATURES, sep='\\t')\n"
                                    'rule transmir_all:\n    input: rules.transmir.output\n')
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    allowed = ['--allowed-rules', *allowed_rules] if allowed_rules else []
    result = subprocess.run([sys.executable, '-m', 'snakemake', *(['-n'] if dry_run else []), *allowed, '-p', '--cores', '1', 'transmir_all'],
                            cwd=work, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


class GetterTests(unittest.TestCase):
    def test_the_tables_are_built_from_the_pinned_download_and_the_name_table(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work)
            self.assertEqual(returncode, 0, output)
            for job, count in (('transmir', 1), ('transmir_download', 1), ('mirbase_names', 1), ('mirbase_names_download', 12)):
                self.assertRegex(output, r'\b{}\s+{}\b'.format(job, count))
            self.assertIn('wget  -q -O {}.download https://wine.example/gcf/transmir/3.0/db_literaturev3.txt'.format(
                work / 'ext/transmir/3.0/db_literaturev3.txt'), output)
            self.assertIn('2755c291876569e5f17f0fd0593b2d593dd01fd964094e4c18acb873d982e79f', output)
            self.assertRegex(output, re.escape(str(work / 'ext/transmir/3.0/homo_sapiens')) + r'/transmir\.[0-9a-f]{12}/interactions\.tsv')
            self.assertIn('--release 3.0 --organism homo_sapiens', output)

    def test_a_source_that_is_not_the_pinned_download_stops_the_build(self):
        """A real run with every input in place but a stale source (the reference root has a blank in its name)."""
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work, ext='ext root')
            self.assertEqual(returncode, 0, output)
            source, names, links = (Path(p) for p in next(line for line in output.splitlines() if line.startswith('INPUTS\t')).split('\t')[1:])
            for path in (source, names, links):
                path.parent.mkdir(parents=True, exist_ok=True)
            write_inputs(work)
            for path, name in ((source, 'db_literaturev3.txt'), (names, 'names.tsv'), (links, 'links.tsv')):
                path.write_text((work / name).read_text())
            # only the build may run: a test that went wrong must not download
            returncode, output = snakemake_run(work, dry_run=False, ext='ext root', allowed_rules=('transmir', 'transmir_all'))
            self.assertNotEqual(returncode, 0, output)
            self.assertIn('transmir: the source is not the download pinned in gcfdb/checksums/transmir.sha256', output)
            self.assertRegex(output, r"transmir/3\.0/db_literaturev3\.txt'?: FAILED")
            self.assertRegex(output, r'\btransmir\s+1\b')
            self.assertNotRegex(output, r'transmir_download|mirbase_names_download')
            self.assertEqual(list((work / 'ext root/transmir/3.0/homo_sapiens').glob('transmir.*/*.tsv')), [])

    def test_mouse_builds_its_own(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), 'mus_musculus')
            self.assertEqual(returncode, 0, output)
            self.assertIn('--organism mus_musculus', output)
            self.assertIn('transmir/3.0/mus_musculus/transmir.', output)
            self.assertRegex(output, r'\btransmir_download\s+1\b')

    def test_the_store_url_is_one_shell_argument(self):
        """A store URL with a shell metacharacter reaches wget, the error message and the log quoted, as one argument."""
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), store='https://wine.example/a&b')
            self.assertEqual(returncode, 0, output)
            self.assertIn(".download 'https://wine.example/a&b/transmir/3.0/db_literaturev3.txt'", output)
            self.assertNotRegex(output, r"[^']https://wine\.example/a&b")

    def test_a_release_that_is_not_served_stops_the_workflow(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), release='2.0')
            self.assertNotEqual(returncode, 0)
            self.assertIn("db.transmir.release: one of 3.0, got '2.0'", output)


if __name__ == '__main__':
    unittest.main()
