"""miRBase's hairpin confidence classes (#694): the browse page read against the release's hairpin FASTA, what stops the
build, and the getter (dry runs, a release without a capture, and a real run that a stale download stops)."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb/scripts/mirbase_confidence.py'

# A synthetic human release: (name, accession, class on the page)
HAIRPINS = [('hsa-mir-9001', 'MI9000001', 'High'), ('hsa-mir-9002-1', 'MI9000002', 'Medium'),
            ('hsa-mir-9002-2', 'MI9000003', 'Low'), ('hsa-mir-9003', 'MI9000004', '-')]


def page(rows=HAIRPINS, header=('Name', 'Accession', 'RPM', 'Chromosome', 'Start', 'End', 'Strand', 'Confidence'), table_id='results-table'):
    """A browse page as miRBase serves it: the results table with a commented-out column and the name as a link."""
    cells = ''.join('<th style="text-align:center">{}</th>'.format(h) for h in header)
    body = []
    for name, accession, c in rows:
        body.append('<tr name="entry_row" value="{a}">\n<!--<td><input type="checkbox"></td>-->\n'
                    '<td>\n  <a href="/hairpin/{a}">\n    {n}\n  </a>\n</td>\n<td>{a}</td>\n<td> 12 </td>\n'
                    '<td>chr1</td><td>100</td><td>180</td><td>+</td>\n<td>\n  {c}\n</td>\n</tr>\n'.format(a=accession, n=name, c=c))
    return ('<!DOCTYPE html><html><body><table class="other"><tr><td>menu</td></tr></table>\n'
            '<table id="{}" class="tablef">\n<thead><tr>\n<!--<th></th>-->\n{}\n</tr></thead>\n<tbody>\n'
            '<input type="hidden" name="csrfmiddlewaretoken" value="x">\n{}</tbody></table></body></html>\n').format(table_id, cells, ''.join(body))


CURRENT = '\n<h3>/CURRENT</h3>\n<h4>THIS IS RELEASE 23.1</h4>\n<a href = README>README</a><br>\n'


def fasta(rows=HAIRPINS):
    return ''.join('>{} {} Homo sapiens {} stem-loop\nACGU\n'.format(name, accession, name[4:]) for name, accession, _ in rows)


class BuildTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.base = Path(self.directory.name)

    def tearDown(self):
        self.directory.cleanup()

    def build(self, page_text=None, current=CURRENT, fasta_text=None, release='23.1', species='hsa', retrieved='2026-12-10'):
        (self.base / 'page.html').write_text(page() if page_text is None else page_text, encoding='utf-8')
        (self.base / 'current.html').write_text(current, encoding='utf-8')
        (self.base / 'hairpin.fa').write_text(fasta() if fasta_text is None else fasta_text)
        return subprocess.run([sys.executable, str(SCRIPT), '--release', release, '--species', species, '--retrieved', retrieved,
                               '--page', str(self.base / 'page.html'), '--current', str(self.base / 'current.html'),
                               '--hairpins', str(self.base / 'hairpin.fa'), '--output', str(self.base / 'out.tsv'),
                               '--record', str(self.base / 'record.tsv')], capture_output=True, text=True)

    def test_one_row_per_hairpin_with_miRBase_words(self):
        result = self.build()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.base / 'out.tsv').read_text().splitlines(), [
            'accession\tname\tconfidence\trelease\tretrieved',
            'MI9000001\thsa-mir-9001\tHigh\t23.1\t2026-12-10', 'MI9000002\thsa-mir-9002-1\tMedium\t23.1\t2026-12-10',
            'MI9000003\thsa-mir-9002-2\tLow\t23.1\t2026-12-10', 'MI9000004\thsa-mir-9003\tNot enough data\t23.1\t2026-12-10'])
        record = dict(line.split('\t') for line in (self.base / 'record.tsv').read_text().splitlines()[1:])
        self.assertEqual((record['hairpins'], record['High'], record['Not enough data'], record['species']), ('4', '1', '1', 'hsa'))
        self.assertRegex(record['page_sha256'], '^[0-9a-f]{64}$')

    def test_the_fasta_order_not_the_page_order(self):
        result = self.build(page_text=page(HAIRPINS[::-1]))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([line.split('\t')[0] for line in (self.base / 'out.tsv').read_text().splitlines()[1:]],
                         ['MI9000001', 'MI9000002', 'MI9000003', 'MI9000004'])

    def test_what_stops_the_build(self):
        cases = {
            'another release': ({'release': '22'}, 'the CURRENT page states release 23.1, not 22'),
            'a CURRENT page without a release': ({'current': '<h3>/CURRENT</h3>'}, 'states 0 releases'),
            'the release only in a comment or a script': ({'current': '<!-- THIS IS RELEASE 23.1 --><script>"THIS IS RELEASE 23.1"</script><h3>/CURRENT</h3>'},
                                                          'states 0 releases'),
            'an accession twice': ({'page_text': page(HAIRPINS + [('hsa-mir-9004', 'MI9000004', 'High')])}, 'the page lists accessions twice: [\'MI9000004\']'),
            'an accession absent from the page': ({'page_text': page(HAIRPINS[:3])}, '1 only in the FASTA [\'MI9000004\']'),
            'an accession absent from the FASTA': ({'fasta_text': fasta(HAIRPINS[:3])}, '1 only on the page [\'MI9000004\']'),
            'a class outside the four': ({'page_text': page(HAIRPINS[:3] + [('hsa-mir-9003', 'MI9000004', 'Unknown')])},
                                         "the page has classes other than High, Medium, Low, -: ['Unknown']"),
            'a name that differs': ({'page_text': page(HAIRPINS[:3] + [('hsa-mir-9003b', 'MI9000004', '-')])},
                                    'MI9000004 (hsa-mir-9003b on the page, hsa-mir-9003 in the FASTA)'),
            'another species': ({'species': 'mmu'}, 'names of another species than mmu'),
            'no results table': ({'page_text': page(table_id='other')}, "0 tables with id 'results-table'"),
            'no Confidence column': ({'page_text': page(header=('Name', 'Accession', 'RPM', 'Chromosome', 'Start', 'End', 'Strand', 'Class'))},
                                     "no columns ['Confidence']"),
            'a row with fewer cells': ({'page_text': page(header=('Name', 'Accession', 'RPM', 'Chromosome', 'Start', 'End', 'Strand', 'Confidence', 'Extra'))},
                                       'do not have the 9 cells of its header'),
            'a date in another form': ({'retrieved': '10-12-2026'}, '--retrieved must be a date as YYYY-MM-DD'),
        }
        for case, (arguments, message) in cases.items():
            with self.subTest(case):
                result = self.build(**arguments)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse((self.base / 'out.tsv').exists())


def snakemake_run(work, organism='homo_sapiens', dry_run=True, ext='ext', allowed_rules=(), release='23.1', store='https://wine.example/gcf'):
    settings = {'read_geometry': [50], 'organism': organism, 'ext_dir': str(work / ext), 'db': {'mirbase': {'release': release}},
                'docker': {'default': 'example/default:1'}, 'winecellar': {'url': store}}
    (work / 'Snakefile').write_text(f'config.update({settings!r})\n'
                                    f'include: {str(ROOT / "utils.py")!r}\n'
                                    f'include: {str(ROOT / "gcfdb/mirbase_confidence.db")!r}\n'
                                    "print('CONFIDENCE', MIRBASE_CONFIDENCE, sep='\\t')\n"
                                    'if MIRBASE_CONFIDENCE:\n'
                                    "    print('INPUTS', *rules.mirbase_confidence.input, sep='\\t')\n"
                                    'rule confidence_all:\n    input: [MIRBASE_CONFIDENCE] if MIRBASE_CONFIDENCE else []\n')
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    allowed = ['--allowed-rules', *allowed_rules] if allowed_rules else []
    result = subprocess.run([sys.executable, '-m', 'snakemake', *(['-n'] if dry_run else []), *allowed, '-p', '--cores', '1', 'confidence_all'],
                            cwd=work, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


class GetterTests(unittest.TestCase):
    def test_the_table_is_built_from_the_pinned_pages_and_the_hairpin_fasta(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work)
            self.assertEqual(returncode, 0, output)
            for job, count in (('mirbase_confidence', 1), ('mirbase_confidence_download', 2), ('mirbase_hairpin_fasta', 1)):
                self.assertRegex(output, r'\b{}\s+{}\b'.format(job, count))
            for name, digest in (('browse_hsa_2026-12-10.html', 'f34d9ae72dffa8044c8bf26fd2b0797634a50ddece28d4e39b5c4339fad2f8d0'),
                                 ('download_CURRENT_2026-12-10.html', 'c16652e97db27ed41bcb32fe5d81b0dd6abe7071b3bbe31749be84dd5db545e2')):
                self.assertIn('wget  -q -O {}.download https://wine.example/gcf/mirbase_confidence/23.1/{}'.format(
                    work / 'ext/mirbase_confidence/23.1' / name, name), output)
                self.assertIn(digest, output)
            self.assertRegex(output, re.escape(str(work / 'ext/mirbase/homo_sapiens/release-23.1/anno')) + r'/confidence\.[0-9a-f]{12}\.tsv')
            self.assertIn('--release 23.1 --species hsa --retrieved 2026-12-10', output)

    def test_mouse_and_rat_read_their_own_page(self):
        for organism, code in (('mus_musculus', 'mmu'), ('rattus_norvegicus', 'rno')):
            with self.subTest(organism), tempfile.TemporaryDirectory() as directory:
                returncode, output = snakemake_run(Path(directory), organism)
                self.assertEqual(returncode, 0, output)
                self.assertIn('mirbase_confidence/23.1/browse_{}_2026-12-10.html'.format(code), output)
                self.assertIn('--species {}'.format(code), output)
                self.assertNotIn('browse_hsa', output)

    def test_a_release_without_a_capture_has_no_table_and_no_error(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), release='22')
            self.assertEqual(returncode, 0, output)
            self.assertIn('CONFIDENCE\tNone', output)
            self.assertNotIn('mirbase_confidence', output)

    def test_every_capture_is_pinned_for_every_organism(self):
        pinned = {line.split()[1] for line in (ROOT / 'gcfdb/checksums/mirbase_confidence.sha256').read_text().splitlines()
                  if line.strip() and not line.startswith('#')}
        self.assertEqual(pinned, {'23.1/browse_{}_2026-12-10.html'.format(c) for c in ('hsa', 'mmu', 'rno')} | {'23.1/download_CURRENT_2026-12-10.html'})

    def test_the_store_url_is_one_shell_argument(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), store='https://wine.example/a&b')
            self.assertEqual(returncode, 0, output)
            self.assertIn(".download 'https://wine.example/a&b/mirbase_confidence/23.1/browse_hsa_2026-12-10.html'", output)
            self.assertNotRegex(output, r"[^']https://wine\.example/a&b")

    def test_pages_that_are_not_the_pinned_downloads_stop_the_build(self):
        """A real run with every input in place but stale pages (the reference root has a blank in its name)."""
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work, ext='ext root')
            self.assertEqual(returncode, 0, output)
            page_path, current_path, hairpins = (Path(p) for p in next(line for line in output.splitlines() if line.startswith('INPUTS\t')).split('\t')[1:])
            for path, text in ((page_path, page()), (current_path, CURRENT), (hairpins, fasta())):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text)
            # only the build may run: a test that went wrong must not download
            returncode, output = snakemake_run(work, dry_run=False, ext='ext root', allowed_rules=('mirbase_confidence', 'confidence_all'))
            self.assertNotEqual(returncode, 0, output)
            self.assertIn('mirbase_confidence: the pages are not the downloads pinned in gcfdb/checksums/mirbase_confidence.sha256', output)
            self.assertRegex(output, r"browse_hsa_2026-12-10\.html'?: FAILED")
            self.assertNotRegex(output, r'mirbase_confidence_download|mirbase_hairpin_fasta\s')
            self.assertEqual(list((work / 'ext root/mirbase/homo_sapiens/release-23.1/anno').glob('confidence.*.tsv')), [])

    def test_a_download_without_the_release_store_stops(self):
        """A real run without winecellar.url: the download job stops before fetching anything."""
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work, store='')
            self.assertEqual(returncode, 0, output)
            hairpins = Path(next(line for line in output.splitlines() if line.startswith('INPUTS\t')).split('\t')[3])
            hairpins.parent.mkdir(parents=True)
            hairpins.write_text(fasta())
            returncode, output = snakemake_run(work, dry_run=False, store='', allowed_rules=('mirbase_confidence_download', 'mirbase_confidence', 'confidence_all'))
            self.assertNotEqual(returncode, 0, output)
            self.assertIn('mirbase_confidence_download: winecellar.url is not a URL: the pages come from the release store', output)
            self.assertEqual(list((work / 'ext/mirbase_confidence/23.1').glob('*.html*')), [])


if __name__ == '__main__':
    unittest.main()
