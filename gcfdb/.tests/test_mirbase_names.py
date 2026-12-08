"""The miRBase name table (#582): names and accessions per release, hairpin links from the GFF3 and by sequence,
resolution in one release only with its limit, and the getter's downloads pinned by checksum (dry runs only)."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb/scripts/mirbase_names.py'
CHECKSUMS = ROOT / 'gcfdb/checksums/mirbase_names.sha256'
sys.path.insert(0, str(SCRIPT.parent))
import mirbase_names  # noqa: E402

H1 = 'TTGGATGTTGGCCTAGTTCTGTGTGGAAGACTAGTGATTTTGTTGTTTTTAGATAACTAAATCGACAACAAATCACAGTCTGCCATATGGCACAGGCCATGCCTCTACAG'
H2 = 'CCTGGAAGCTTTCAGTTCAGATGGTACATCTTTCCAGGAAGAAAGGTGGTCAGCTACCACAGAGCCCCTAGGT'
H3 = 'AAAAAAACATGGCACAGGCCATGCCTCTACAGTTTTTTTTT'  # holds miR-1-3p's sequence, but miR-1-3p has a GFF3 row elsewhere
M1_5P, M1_3P, M2 = H1[2:24], H1[83:105], H2[4:26]
FASTA = {  # release: (matures, hairpins), as miRBase writes them: U for T, wrapped hairpins, other species mixed in
    '22': ('>mmu-miR-1-5p MIMAT0000101 Mus musculus miR-1-5p\nUUUU\n'
           '>hsa-miR-1-5p MIMAT0000001 Homo sapiens miR-1-5p\n{}\n'
           '>hsa-miR-1-3p MIMAT0000002 Homo sapiens miR-1-3p\n{}\n'
           '>hsa-miR-2 MIMAT0000003 Homo sapiens miR-2\n{}\n'.format(*(m.replace('T', 'U') for m in (M1_5P, M1_3P, M2))),
           '>hsa-mir-1 MI0000001 Homo sapiens mir-1 stem-loop\n{}\n{}\n'
           '>hsa-mir-2 MI0000002 Homo sapiens mir-2 stem-loop\n{}\n'
           '>hsa-mir-3 MI0000003 Homo sapiens mir-3 stem-loop\n{}\n'.format(H1[:60], H1[60:], H2, H3)),
    # 23.1: miR-1-5p renamed to miR-1a-5p (same accession), one name with two accessions, mir-2 still off the genome
    '23.1': ('>hsa-miR-1a-5p MIMAT0000001 Homo sapiens miR-1a-5p\n{}\n'
             '>hsa-miR-1-3p MIMAT0000002 Homo sapiens miR-1-3p\n{}\n'
             '>hsa-miR-2 MIMAT0000003 Homo sapiens miR-2\n{}\n'
             '>hsa-miR-2 MIMAT0000004 Homo sapiens miR-2\n{}\n'.format(M1_5P, M1_3P, M2, M2),
             '>hsa-mir-1 MI0000001 Homo sapiens mir-1 stem-loop\n{}\n'
             '>hsa-mir-2 MI0000002 Homo sapiens mir-2 stem-loop\n{}\n'.format(H1, H2)),
}
GFF3 = {
    '22': ['chr1\t.\tmiRNA_primary_transcript\t1\t110\t.\t+\t.\tID=MI0000001;Alias=MI0000001;Name=hsa-mir-1',
           'chr1\t.\tmiRNA\t3\t24\t.\t+\t.\tID=MIMAT0000001;Alias=MIMAT0000001;Name=hsa-miR-1-5p;Derives_from=MI0000001',
           'chr1\t.\tmiRNA\t84\t105\t.\t+\t.\tID=MIMAT0000002;Alias=MIMAT0000002;Name=hsa-miR-1-3p;Derives_from=MI0000001',
           # a second locus as miRBase names it, and a link to an accession the release's FASTA does not have
           'chr5\t.\tmiRNA_primary_transcript\t1\t110\t.\t-\t.\tID=MI0000001_2;Alias=MI0000001;Name=hsa-mir-1',
           'chr5\t.\tmiRNA\t84\t105\t.\t-\t.\tID=MIMAT0000002_1;Alias=MIMAT0000002;Name=hsa-miR-1-3p;Derives_from=MI0000001_2',
           'chr5\t.\tmiRNA\t3\t24\t.\t-\t.\tID=MIMAT0000099_1;Alias=MIMAT0000099;Name=hsa-miR-gone;Derives_from=MI0000001_2'],
    '23.1': ['chr1\t.\tmiRNA\t3\t24\t.\t+\t.\tID=MIMAT0000001;Alias=MIMAT0000001;Name=hsa-miR-1a-5p;Derives_from=MI0000001',
             'chr1\t.\tmiRNA\t84\t105\t.\t+\t.\tID=MIMAT0000002;Alias=MIMAT0000002;Name=hsa-miR-1-3p;Derives_from=MI0000001'],
}


def write_sources(base, release, gff3_release=None):
    matures, hairpins = FASTA[release]
    (base / release).mkdir(parents=True, exist_ok=True)
    (base / release / 'mature.fa').write_text(matures)
    (base / release / 'hairpin.fa').write_text(hairpins)
    header = '##gff-version 3\n# microRNAs:               miRBase v{}\n'.format(gff3_release or release)
    (base / release / 'hsa.gff3').write_text(header + '\n'.join(GFF3[release]) + '\n')


def build_args(base, releases, out):
    return ['build', '--species', 'hsa', '--releases', *releases,
            '--matures', *(str(base / r / 'mature.fa') for r in releases),
            '--hairpins', *(str(base / r / 'hairpin.fa') for r in releases),
            '--gff3', *(str(base / r / 'hsa.gff3') for r in releases),
            '--names', str(out / 'names.tsv'), '--links', str(out / 'links.tsv'), '--record', str(out / 'record.tsv')]


def rows(path):
    return [line.split('\t') for line in path.read_text().splitlines()]


class BuildTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        for release in FASTA:
            write_sources(self.base, release)

    def build(self, releases=('22', '23.1'), out=None):
        out = out or self.base
        return subprocess.run([sys.executable, str(SCRIPT), *build_args(self.base, list(releases), out)], capture_output=True, text=True)

    def test_names_of_the_species_per_release(self):
        result = self.build()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(rows(self.base / 'names.tsv'), [
            ['release', 'level', 'name', 'accession'],
            ['22', 'hairpin', 'hsa-mir-1', 'MI0000001'], ['22', 'hairpin', 'hsa-mir-2', 'MI0000002'], ['22', 'hairpin', 'hsa-mir-3', 'MI0000003'],
            ['22', 'mature', 'hsa-miR-1-3p', 'MIMAT0000002'], ['22', 'mature', 'hsa-miR-1-5p', 'MIMAT0000001'], ['22', 'mature', 'hsa-miR-2', 'MIMAT0000003'],
            ['23.1', 'hairpin', 'hsa-mir-1', 'MI0000001'], ['23.1', 'hairpin', 'hsa-mir-2', 'MI0000002'],
            ['23.1', 'mature', 'hsa-miR-1-3p', 'MIMAT0000002'], ['23.1', 'mature', 'hsa-miR-1a-5p', 'MIMAT0000001'],
            ['23.1', 'mature', 'hsa-miR-2', 'MIMAT0000003'], ['23.1', 'mature', 'hsa-miR-2', 'MIMAT0000004']])

    def test_links_from_the_gff3_and_by_sequence_for_matures_without_a_row(self):
        self.assertEqual(self.build().returncode, 0)
        # miR-2 has no GFF3 row: linked to mir-2, which holds its sequence. miR-1-3p lies in mir-3 too, but has a row.
        # The 22 link to MIMAT0000099 (not in the FASTA) is left out.
        self.assertEqual(rows(self.base / 'links.tsv'), [
            ['release', 'hairpin', 'mature', 'basis'],
            ['22', 'MI0000001', 'MIMAT0000001', 'gff3'], ['22', 'MI0000001', 'MIMAT0000002', 'gff3'], ['22', 'MI0000002', 'MIMAT0000003', 'sequence'],
            ['23.1', 'MI0000001', 'MIMAT0000001', 'gff3'], ['23.1', 'MI0000001', 'MIMAT0000002', 'gff3'],
            ['23.1', 'MI0000002', 'MIMAT0000003', 'sequence'], ['23.1', 'MI0000002', 'MIMAT0000004', 'sequence']])
        record = {(r[0], r[1]): r[2] for r in rows(self.base / 'record.tsv')[1:]}
        self.assertEqual(record[('22', 'GFF3 links left out: accession not in the FASTA')], '1')
        self.assertEqual(record[('22', 'links by sequence')], '1')
        self.assertEqual(record[('22', 'hairpins without a mature')], '1')  # mir-3: no mature is annotated on it
        self.assertEqual(record[('23.1', 'mature names with more than one accession')], '1')

    def test_a_mature_with_a_gff3_row_is_not_linked_by_sequence_when_its_row_is_left_out(self):
        # miR-4's only GFF3 row derives from a hairpin the FASTA does not have; mir-3 holds its sequence by chance
        with open(self.base / '22' / 'mature.fa', 'a') as fh:
            fh.write('>hsa-miR-4 MIMAT0000005 Homo sapiens miR-4\n{}\n'.format(H3[:20].replace('T', 'U')))
        with open(self.base / '22' / 'hsa.gff3', 'a') as fh:
            fh.write('chr9\t.\tmiRNA\t1\t20\t.\t+\t.\tID=MIMAT0000005;Alias=MIMAT0000005;Name=hsa-miR-4;Derives_from=MI0000098\n')
        result = self.build(('22',))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn('MIMAT0000005', (self.base / 'links.tsv').read_text())
        record = {(r[0], r[1]): r[2] for r in rows(self.base / 'record.tsv')[1:]}
        self.assertEqual((record[('22', 'GFF3 links left out: accession not in the FASTA')], record[('22', 'links by sequence')]), ('2', '1'))

    def test_the_tables_do_not_depend_on_the_order_of_the_releases(self):
        (self.base / 'a').mkdir()
        (self.base / 'b').mkdir()
        self.assertEqual(self.build(('22', '23.1'), self.base / 'a').returncode, 0)
        self.assertEqual(self.build(('23.1', '22'), self.base / 'b').returncode, 0)
        for name in ('names.tsv', 'links.tsv'):
            self.assertEqual((self.base / 'a' / name).read_bytes(), (self.base / 'b' / name).read_bytes())

    def test_a_gff3_of_another_release_stops_the_build(self):
        write_sources(self.base, '22', gff3_release='21')
        result = self.build()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('not miRBase release 22 (its header says 21)', result.stderr)

    def test_a_record_without_the_accession_of_its_file_stops_the_build(self):
        (self.base / '22' / 'mature.fa').write_text('>hsa-miR-1-5p MI0000001 Homo sapiens miR-1-5p\nACGT\n')
        result = self.build()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('has no mature accession', result.stderr)

    def test_one_file_of_each_kind_per_release(self):
        files = [str(self.base / r / 'mature.fa') for r in ('22', '23.1')]
        for releases, gff3 in ((['22', '23.1'], files[:1]), (['22', '22'], files)):
            with self.subTest(releases=releases, gff3=len(gff3)):
                with self.assertRaisesRegex(mirbase_names.NamesError, 'one --matures, --hairpins and --gff3 file per release, each release once'):
                    mirbase_names.build('hsa', releases, files, files, gff3, *(str(self.base / n) for n in ('n.tsv', 'l.tsv', 'r.tsv')))


class ResolveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        base = Path(cls.tmp.name)
        for release in FASTA:
            write_sources(base, release)
        mirbase_names.main(build_args(base, ['22', '23.1'], base))
        cls.table = mirbase_names.NameTable(base / 'names.tsv', base / 'links.tsv')

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_a_name_is_resolved_in_the_release_it_is_declared_in_only(self):
        r22 = self.table.resolve(['hsa-miR-1-5p', 'hsa-miR-1a-5p', 'hsa-miR-1-3p'], '22', 'mature')
        self.assertEqual((r22.resolved, r22.unresolved), ({'hsa-miR-1-3p': 'MIMAT0000002', 'hsa-miR-1-5p': 'MIMAT0000001'}, ['hsa-miR-1a-5p']))
        r23 = self.table.resolve(['hsa-miR-1-5p', 'hsa-miR-1a-5p', 'hsa-miR-1-3p'], '23.1', 'mature')
        self.assertEqual((r23.resolved, r23.unresolved), ({'hsa-miR-1-3p': 'MIMAT0000002', 'hsa-miR-1a-5p': 'MIMAT0000001'}, ['hsa-miR-1-5p']))
        self.assertEqual(r23.counts(), {'names': 3, 'resolved': 2, 'unresolved': 1, 'ambiguous': 0})

    def test_a_name_with_two_accessions_in_the_release_is_ambiguous(self):
        r = self.table.resolve(['hsa-miR-2', 'hsa-miR-2', 'hsa-miR-x'], '23.1', 'mature')
        self.assertEqual((r.resolved, r.ambiguous, r.unresolved), ({}, {'hsa-miR-2': ['MIMAT0000003', 'MIMAT0000004']}, ['hsa-miR-x']))
        self.assertEqual(r.record_rows('tf'), [
            {'collection': 'tf', 'name': 'hsa-miR-x', 'status': 'unresolved', 'accessions': ''},
            {'collection': 'tf', 'name': 'hsa-miR-2', 'status': 'ambiguous', 'accessions': 'MIMAT0000003,MIMAT0000004'}])
        self.assertEqual(self.table.resolve(['hsa-miR-2'], '22', 'mature').resolved, {'hsa-miR-2': 'MIMAT0000003'})

    def test_hairpin_names_and_their_matures(self):
        r = self.table.resolve(['hsa-mir-1', 'hsa-mir-2'], '22', 'hairpin')
        self.assertEqual(r.resolved, {'hsa-mir-1': 'MI0000001', 'hsa-mir-2': 'MI0000002'})
        self.assertEqual(self.table.matures(['MI0000002', 'MI0000001'], '22'), {'MI0000001': ['MIMAT0000001', 'MIMAT0000002'], 'MI0000002': ['MIMAT0000003']})
        with self.assertRaisesRegex(mirbase_names.NamesError, 'hairpins without matures in miRBase 22: MI0000003'):
            self.table.matures(['MI0000003'], '22')

    def test_matures_of_hairpins_given_as_any_iterable(self):
        self.assertEqual(self.table.matures(iter(['MI0000002', 'MI0000001', 'MI0000002']), '22'),
                         {'MI0000001': ['MIMAT0000001', 'MIMAT0000002'], 'MI0000002': ['MIMAT0000003']})

    def test_the_limit_on_names_not_resolved(self):
        r = self.table.resolve(['hsa-miR-1-5p', 'hsa-miR-1-3p', 'hsa-miR-2', 'hsa-miR-x'], '22', 'mature')
        r.check(0.25)  # one of four
        with self.assertRaisesRegex(mirbase_names.NamesError, r'1 of 4 mature names are not miRBase 22 names \(limit 20%\): hsa-miR-x; check the release'):
            r.check(0.2)
        with self.assertRaisesRegex(mirbase_names.NamesError, 'a share from 0 to 1'):
            r.check(5)

    def test_unknown_release_level_or_no_names_stop(self):
        with self.assertRaisesRegex(mirbase_names.NamesError, r'no miRBase release 21 at level mature in the name table \(releases 22, 23.1'):
            self.table.resolve(['hsa-miR-1-3p'], '21', 'mature')
        with self.assertRaisesRegex(mirbase_names.NamesError, 'levels mature, hairpin'):
            self.table.resolve(['hsa-miR-1-3p'], '22', 'gene')
        with self.assertRaisesRegex(mirbase_names.NamesError, 'no names to resolve'):
            self.table.resolve([], '22', 'mature')


def snakemake_run(work, organism='homo_sapiens', dry_run=True, ext='ext'):
    settings = {'read_geometry': [50], 'organism': organism, 'ext_dir': str(work / ext), 'db': {'mirbase': {'release': '23.1'}},
                'docker': {'default': 'example/default:1'}}
    (work / 'Snakefile').write_text(f'config.update({settings!r})\n'
                                    f'include: {str(ROOT / "utils.py")!r}\n'
                                    f'include: {str(ROOT / "gcfdb/mirbase_names.db")!r}\n'
                                    'rule names_all:\n    input: MIRBASE_NAMES, MIRBASE_HAIRPIN_MATURES\n')
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    result = subprocess.run([sys.executable, '-m', 'snakemake', *(['-n'] if dry_run else []), '-p', '--cores', '1', 'names_all'],
                            cwd=work, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


def checksums():
    return dict(reversed(line.split()) for line in CHECKSUMS.read_text().splitlines() if line.strip() and not line.startswith('#'))


def names_id():
    digest = hashlib.sha256()
    for path in (CHECKSUMS, SCRIPT, SCRIPT.parent / 'mirbase_species_fasta.py'):
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    return digest.hexdigest()[:12]


class GetterTests(unittest.TestCase):
    def test_every_served_release_has_its_sources_pinned(self):
        getter = (ROOT / 'gcfdb/mirbase.db').read_text()
        releases = re.findall(r"'([^']+)'", re.search(r"MIRBASE_RELEASES = \(([^)]*)\)", getter).group(1))
        species = re.findall(r":\s*'([a-z]+)'", re.search(r"MIR_ORG = \{([^}]*)\}", getter).group(1))
        self.assertEqual(sorted(species), ['hsa', 'mmu', 'rno'])
        expected = {'release-{}/{}'.format(r, f) for r in releases for f in ['mature.fa', 'hairpin.fa'] + [s + '.gff3' for s in species]}
        self.assertEqual(set(checksums()), expected)
        self.assertTrue(all(re.fullmatch(r'[0-9a-f]{64}', s) for s in checksums().values()))

    def test_the_table_is_built_from_the_pinned_downloads_of_every_release(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work)
            self.assertEqual(returncode, 0, output)
            downloads = work / 'ext/mirbase/downloads'
            for release in ('20', '21', '22', '23.1'):
                for name, kind in (('mature.fa', 'download_version_files'), ('hsa.gff3', 'download_version_genome_files')):
                    self.assertIn(str(downloads / 'release-{}'.format(release) / name), output)
                    self.assertIn('https://www.mirbase.org/{}/{}/{}'.format(kind, release, name), output)
                    self.assertIn(checksums()['release-{}/{}'.format(release, name)], output)
            self.assertRegex(output, r'mirbase_names_download\s+12\b')
            self.assertIn(str(work / 'ext/mirbase/homo_sapiens/names/mirbase_names.{}.tsv'.format(names_id())), output)
            self.assertIn('--species hsa --releases 20 21 22 23.1', output)
            self.assertNotIn('mmu.gff3', output)

    def test_a_source_that_is_not_the_pinned_download_stops_the_build(self):
        """A download kept from an earlier pin is not used: the build checks every source first (a real run, nothing
        downloaded; the reference root has a blank in its name)."""
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            for release in ('20', '21', '22', '23.1'):
                for name in ('mature.fa', 'hairpin.fa', 'hsa.gff3'):
                    path = work / 'ext root/mirbase/downloads' / 'release-{}'.format(release) / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text('a download of an earlier pin\n')
            returncode, output = snakemake_run(work, dry_run=False, ext='ext root')
            self.assertNotEqual(returncode, 0, output)
            self.assertIn('a source is not the download pinned in gcfdb/checksums/mirbase_names.sha256', output)
            self.assertRegex(output, r"ext root/mirbase/downloads/release-20/mature\.fa'?: FAILED")  # sha256sum quotes a name with a blank
            self.assertNotIn('mirbase_names_download', output)
            self.assertEqual(list((work / 'ext root/mirbase/homo_sapiens/names').glob('mirbase_names.*.tsv')), [])

    def test_mouse_reads_its_own_gff3(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), 'mus_musculus')
            self.assertEqual(returncode, 0, output)
            self.assertIn('--species mmu', output)
            self.assertIn('release-22/mmu.gff3', output)
            self.assertNotIn('hsa.gff3', output)


if __name__ == '__main__':
    unittest.main()
