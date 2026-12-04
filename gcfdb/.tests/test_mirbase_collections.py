"""miRNA collections computed from one miRBase release (#582, task 3): seed families and genomic clusters on a synthetic
release, the build's stops, and the getter (a dry run, and a real run that a stale download stops)."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb/scripts/mirbase_collections.py'
sys.path.insert(0, str(SCRIPT.parent))
import mirbase_collections  # noqa: E402
import mirna_knowledge  # noqa: E402

# mature.fa as miRBase serves it: U for T, other species mixed in. Seeds (positions 2 to 8, DNA): GAGGTAG for the first
# three, GGAATGT for the fourth alone.
MATURES = ('>hsa-let-9001a-5p MIMAT9000101 Homo sapiens let-9001a-5p\nUGAGGUAGUAGGUUGUAUAGUU\n'
           '>mmu-let-9001a-5p MIMAT9000901 Mus musculus let-9001a-5p\nUGAGGUAGUAGGUUGUAUAGUU\n'
           '>hsa-let-9001b-5p MIMAT9000102 Homo sapiens let-9001b-5p\nUGAGGUAGUAGGUUGUGUGGUU\n'
           '>hsa-miR-9098-5p MIMAT9000103 Homo sapiens miR-9098-5p\nUGAGGUAGUAAGUUGUAUUGUU\n'
           '>hsa-miR-9100-3p MIMAT9000104 Homo sapiens miR-9100-3p\nUGGAAUGUAAAGAAGUAUGUAU\n')


def hairpin(chrom, start, end, number, strand='+', locus=''):
    accession = 'MI{:07d}'.format(9000000 + number)
    return '{}\t.\tmiRNA_primary_transcript\t{}\t{}\t.\t{}\t.\tID={}{};Alias={};Name=hsa-mir-{}'.format(
        chrom, start, end, strand, accession, locus, accession, 9000 + number)


LOCI = [
    # chr1 +: 1, 2, 3 chained (gaps 7,900 and 8,900; 1 to 3 is 16,900), 4 joins at a gap of exactly 10,000;
    # 5 starts a new cluster at 10,001 and 6 joins it
    hairpin('chr1', 1000, 1100, 1), hairpin('chr1', 9000, 9100, 2), hairpin('chr1', 18000, 18100, 3), hairpin('chr1', 28100, 28200, 4),
    hairpin('chr1', 38201, 38300, 5), hairpin('chr1', 39000, 39100, 6),
    # chr1 -: next to 1, on the other strand: alone
    hairpin('chr1', 1200, 1300, 10, '-'),
    # chr2 +: 8 lies in the long 7; 9 is 9,000 after the end of 7 and 18,400 after the end of 8
    hairpin('chr2', 50000, 60000, 7), hairpin('chr2', 50500, 50600, 8), hairpin('chr2', 69000, 69100, 9),
    # chr3 -: transcribed from 12 to 11
    hairpin('chr3', 5000, 5100, 11, '-'), hairpin('chr3', 7000, 7100, 12, '-'),
    # chr4 +: two loci of one hairpin are not a cluster
    hairpin('chr4', 1000, 1100, 13, locus='_1'), hairpin('chr4', 3000, 3100, 13, locus='_2'),
]
HEADER = '##gff-version 3\n# microRNAs:               miRBase v23.1\n'
# The name table's links of 23.1: hairpin 1 has two matures, mature 3 comes from hairpins 2 and 4
LINKS = {1: (1, 2), 2: (3,), 3: (4,), 4: (3,), 5: (5,), 6: (6,), 7: (7,), 8: (8,), 9: (9,), 10: (10,), 11: (11,), 12: (12,), 13: (13,)}


def mature(number):
    return 'MIMAT{:07d}'.format(9000000 + number)


def write_release(base, loci=LOCI, links=LINKS, matures=MATURES, header=HEADER):
    (base / 'mature.fa').write_text(matures)
    (base / 'genes.test.gff3').write_text(header + ''.join(line + '\n' for line in loci))
    with open(base / 'names.tsv', 'w') as fh:
        fh.write('release\tlevel\tname\taccession\n')
        fh.writelines('23.1\thairpin\thsa-mir-{}\tMI{:07d}\n'.format(9000 + n, 9000000 + n) for n in links)
    with open(base / 'links.tsv', 'w') as fh:
        fh.write('release\thairpin\tmature\tbasis\n')
        fh.writelines('23.1\tMI{:07d}\t{}\tgff3\n'.format(9000000 + h, mature(m)) for h, ms in links.items() for m in ms)


def build_args(base):
    return ['--release', '23.1', '--organism', 'homo_sapiens', '--species', 'hsa', '--matures', str(base / 'mature.fa'),
            '--gff3', str(base / 'genes.test.gff3'), '--names', str(base / 'names.tsv'), '--links', str(base / 'links.tsv'),
            '--output', str(base / 'out'), '--record', str(base / 'record.tsv')]


def sets_of(sets, collection):
    found = {}
    for row in sets:
        if row['collection'] == collection:
            found.setdefault(row['source'], []).append(row['target'])
    return found


class BuildTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_release(self.base)

    def build(self):
        return subprocess.run([sys.executable, str(SCRIPT), *build_args(self.base)], capture_output=True, text=True)

    def built(self):
        result = self.build()
        self.assertEqual(result.returncode, 0, result.stderr)
        return mirna_knowledge.read(self.base / 'out')

    def test_seed_families_hold_every_mature_of_the_organism(self):
        _, sets, _, _ = self.built()
        self.assertEqual(sets_of(sets, 'seed_family'), {'GAGGTAG': ['MIMAT9000101', 'MIMAT9000102', 'MIMAT9000103'], 'GGAATGT': ['MIMAT9000104']})

    def test_clusters_are_chained_within_the_gap_on_one_strand(self):
        _, sets, _, _ = self.built()
        self.assertEqual(sets_of(sets, 'genomic_cluster'), {
            'hsa-mir-9001~hsa-mir-9004': [mature(n) for n in (1, 2, 3, 4)],  # mature 3 once, from hairpins 2 and 4
            'hsa-mir-9005~hsa-mir-9006': [mature(n) for n in (5, 6)],
            'hsa-mir-9007~hsa-mir-9009': [mature(n) for n in (7, 8, 9)],
            'hsa-mir-9012~hsa-mir-9011': [mature(n) for n in (11, 12)]})

    def test_the_collection_records(self):
        records, _, interactions, unresolved = self.built()
        self.assertEqual((interactions, unresolved), (None, None))
        by_name = {r['collection']: r for r in records}
        self.assertEqual(sorted(by_name), ['genomic_cluster', 'seed_family'])
        for record in records:
            self.assertEqual((record['resource'], record['release'], record['organism'], record['signed'], record['names_release'], record['names']),
                             ('miRBase', '23.1', 'homo_sapiens', 'no', '', '0'))
            self.assertEqual((record['terms'], record['terms_url']), (mirbase_collections.TERMS, 'https://mirbase.org/download/LICENSE'))
        self.assertEqual(by_name['seed_family']['level'], 'mature')
        self.assertRegex(by_name['seed_family']['sources'], r'^mature\.fa=[0-9a-f]{64}$')
        self.assertEqual(by_name['genomic_cluster']['level'], 'hairpin')
        self.assertRegex(by_name['genomic_cluster']['sources'], r'^genes\.test\.gff3=[0-9a-f]{64},links\.tsv=[0-9a-f]{64}$')
        self.assertIn('at most 10000 bp', by_name['genomic_cluster']['rule'])

    def test_the_record_counts_the_sets(self):
        self.built()
        counts = {tuple(line.split('\t')[:2]): line.split('\t')[2] for line in (self.base / 'record.tsv').read_text().splitlines()[1:]}
        self.assertEqual(counts[('seed_family', 'matures')], '4')
        self.assertEqual(counts[('seed_family', 'sets of two or more matures')], '1')
        self.assertEqual((counts[('genomic_cluster', 'hairpin loci')], counts[('genomic_cluster', 'sets')]), ('14', '4'))
        self.assertEqual((counts[('genomic_cluster', 'hairpins in a set')], counts[('genomic_cluster', 'matures in a set')]), ('11', '11'))

    def test_without_clusters_only_the_seed_families_are_written(self):
        write_release(self.base, loci=[hairpin('chr4', 1000, 1100, 13, locus='_1'), hairpin('chr4', 3000, 3100, 13, locus='_2')])
        records, sets, _, _ = self.built()
        self.assertEqual([r['collection'] for r in records], ['seed_family'])
        self.assertEqual({r['collection'] for r in sets}, {'seed_family'})
        self.assertIn('genomic_cluster\tsets\t0\n', (self.base / 'record.tsv').read_text())

    def test_what_stops_the_build(self):
        cases = [
            (dict(matures=MATURES.replace('UGGAAUGUAAAGAAGUAUGUAU', 'UGGAAUG')), 'a seed needs a mature of 8 nt or more'),
            (dict(matures=MATURES.replace('UGGAAUGUAAAGAAGUAUGUAU', 'UGGAAUGUANAGAAGUAUGUAU')), 'of A, C, G and T'),
            (dict(loci=LOCI + [hairpin('chr9', 1, 100, 14, '.')]), 'hairpin hsa-mir-9014 has no strand'),
            (dict(header=HEADER.replace('v23.1', 'v22')), 'not miRBase release 23.1 (its header says 22)'),
            (dict(links={h: m for h, m in LINKS.items() if h != 6}), 'hairpins without matures in miRBase 23.1: MI9000006'),
            (dict(loci=LOCI + [hairpin('chr5', 1000, 1100, 1, locus='_2'), hairpin('chr5', 2000, 2100, 4, locus='_2')]),
             'two clusters are named hsa-mir-9001~hsa-mir-9004'),
        ]
        for change, message in cases:
            with self.subTest(message=message):
                write_release(self.base, **change)
                result = self.build()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse((self.base / 'out').exists())


def snakemake_run(work, organism='homo_sapiens', dry_run=True, ext='ext', allowed_rules=()):
    settings = {'read_geometry': [50], 'organism': organism, 'ext_dir': str(work / ext), 'db': {'mirbase': {'release': '23.1'}},
                'docker': {'default': 'example/default:1'}}
    (work / 'Snakefile').write_text(f'config.update({settings!r})\n'
                                    f'include: {str(ROOT / "utils.py")!r}\n'
                                    f'include: {str(ROOT / "gcfdb/mirbase_collections.db")!r}\n'
                                    "print('INPUTS', MIRBASE_GFF, MIRBASE_NAMES, MIRBASE_HAIRPIN_MATURES, *rules.mirbase_gff_download.output, sep='\\t')\n"
                                    'rule collections_all:\n    input: rules.mirbase_collections.output\n')
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    allowed = ['--allowed-rules', *allowed_rules] if allowed_rules else []
    result = subprocess.run([sys.executable, '-m', 'snakemake', *(['-n'] if dry_run else []), *allowed, '-p', '--cores', '1', 'collections_all'],
                            cwd=work, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


class GetterTests(unittest.TestCase):
    def test_the_collections_are_built_from_the_release_and_the_name_table(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work)
            self.assertEqual(returncode, 0, output)
            for job, count in (('mirbase_collections', 1), ('mirbase_names', 1), ('mirbase_gff', 1), ('mirbase_names_download', 12)):
                self.assertRegex(output, r'\b{}\s+{}\b'.format(job, count))
            self.assertRegex(output, re.escape(str(work / 'ext/mirbase/homo_sapiens/release-23.1/collections')) + r'/mirbase\.[0-9a-f]{12}/sets\.tsv')
            self.assertIn(str(work / 'ext/mirbase/downloads/release-23.1/mature.fa'), output)
            self.assertIn(str(work / 'ext/mirbase/homo_sapiens/release-23.1/sources/hsa.gff3'), output)  # checked against its pin
            self.assertIn('--release 23.1 --organism homo_sapiens --species hsa', output)

    def test_a_mature_fa_that_is_not_the_pinned_download_stops_the_build(self):
        """A real run with every input in place but a stale mature.fa (the reference root has a blank in its name)."""
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            returncode, output = snakemake_run(work, ext='ext root')
            self.assertEqual(returncode, 0, output)
            gff3, names, links, downloaded = next(line for line in output.splitlines() if line.startswith('INPUTS\t')).split('\t')[1:]
            matures = work / 'ext root/mirbase/downloads/release-23.1/mature.fa'
            for path in (Path(gff3), Path(names), Path(links), Path(downloaded), matures):
                path.parent.mkdir(parents=True, exist_ok=True)
            write_release(work)
            matures.write_text(MATURES)  # also an input of the name table: older than it, so the table is not rebuilt
            Path(downloaded).write_text(HEADER)  # the GFF3 as mirbase.db downloaded it: not the pinned bytes either
            for path, source in ((gff3, 'genes.test.gff3'), (names, 'names.tsv'), (links, 'links.tsv')):
                Path(path).write_text((work / source).read_text())
                os.utime(path, (matures.stat().st_mtime + 10,) * 2)
            # only the build may run: a test that went wrong must not download
            returncode, output = snakemake_run(work, dry_run=False, ext='ext root', allowed_rules=('mirbase_collections', 'collections_all'))
            self.assertNotEqual(returncode, 0, output)
            self.assertIn('mature.fa or the GFF3 is not the download pinned in gcfdb/checksums/mirbase_names.sha256', output)
            self.assertRegex(output, r"release-23\.1/mature\.fa'?: FAILED")
            self.assertRegex(output, r"release-23\.1/sources/hsa\.gff3'?: FAILED")
            self.assertRegex(output, r'\bmirbase_collections\s+1\b')
            self.assertNotRegex(output, r'mirbase_names_download|mirbase_gff\b')
            self.assertEqual(list((work / 'ext root/mirbase/homo_sapiens/release-23.1/collections').rglob('*.tsv')), [])

    def test_mouse_builds_its_own(self):
        with tempfile.TemporaryDirectory() as directory:
            returncode, output = snakemake_run(Path(directory), 'mus_musculus')
            self.assertEqual(returncode, 0, output)
            self.assertIn('--organism mus_musculus --species mmu', output)
            self.assertIn('mus_musculus/release-23.1/collections/mirbase.', output)


if __name__ == '__main__':
    unittest.main()
