"""rdna_unit.py and rdna_mask.py (#585): the 45S rDNA unit cut from a record or the genome and checked against its
pinned SHA-256, and the genome's copies of it as a mask, with the genes the mask covers."""
from pathlib import Path
import gzip
import hashlib
import random
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
RNG = random.Random(5850)


def seq(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def revcomp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def run(script, args):
    return subprocess.run([sys.executable, str(SCRIPTS / script)] + [str(a) for a in args], capture_output=True, text=True)


RECORD = seq(500)
UNIT_PLUS = RECORD[10:410]  # 11-410, 400 nt
PARTS = '5ETS:1-100,18S:101-250,28S:251-400'


class RdnaUnitTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        (self.tmp / 'record.fa').write_text('>KY000001.1 synthetic rDNA\n{}\n>other\nACGT\n'.format(
            '\n'.join(RECORD[i:i + 70] for i in range(0, len(RECORD), 70))))

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def cut(self, source='record.fa', strand='+', sha256=None, parts=PARTS, seqid='KY000001.1', end=410):
        unit = UNIT_PLUS if strand == '+' else revcomp(UNIT_PLUS)
        return run('rdna_unit.py', ['--source', self.tmp / source, '--seqid', seqid, '--start', 11, '--end', end,
                                    '--strand', strand, '--sha256', sha256 or hashlib.sha256(unit.encode()).hexdigest(),
                                    '--parts', parts, '--name', 'rDNA_45S', '--label', 'GenBank KY000001.1:11-410',
                                    '--out-fasta', self.tmp / 'unit.fa', '--out-gtf', self.tmp / 'unit.gtf'])

    def test_the_unit_and_its_parts(self):
        result = self.cut()
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = (self.tmp / 'unit.fa').read_text().splitlines()
        self.assertEqual(lines[0], '>rDNA_45S')
        self.assertEqual(''.join(lines[1:]), UNIT_PLUS)
        rows = [line.split('\t') for line in (self.tmp / 'unit.gtf').read_text().splitlines()]
        self.assertEqual([(r[0], r[2], r[3], r[4], r[6]) for r in rows],
                         [('rDNA_45S', 'exon', '1', '100', '+'), ('rDNA_45S', 'exon', '101', '250', '+'),
                          ('rDNA_45S', 'exon', '251', '400', '+')])
        self.assertEqual(rows[1][8], 'gene_id "45S-18S"; transcript_id "45S-18S"; gene_name "45S-18S"; '
                                     'gene_biotype "rRNA"; compartment "nuclear"; source "GenBank KY000001.1:11-410";')

    def test_a_unit_on_the_minus_strand_of_a_gzipped_genome(self):
        with gzip.open(self.tmp / 'genome.fa.gz', 'wt') as fh:
            fh.write('>1 chromosome\nACGT\n>3 chromosome\n{}\n'.format(RECORD))
        result = self.cut(source='genome.fa.gz', strand='-', seqid='3')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(''.join((self.tmp / 'unit.fa').read_text().splitlines()[1:]), revcomp(UNIT_PLUS))

    def test_a_unit_that_differs_from_its_pinned_checksum_stops(self):
        result = self.cut(sha256='0' * 64)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('expected ' + '0' * 64 + ': another record version or genome?', result.stderr)
        self.assertFalse((self.tmp / 'unit.fa').exists())

    def test_parts_must_tile_the_unit(self):
        for parts, message in (('5ETS:1-100,18S:102-250,28S:251-400', '18S is 102-250, but the parts must tile the unit in order from 101'),
                               ('5ETS:1-100,18S:101-250', '--parts end at 250, but the unit is 400 nt'),
                               ('5ETS:1-100,18S:101-250,18S:251-400', 'a part is named twice')):
            result = self.cut(parts=parts)
            self.assertNotEqual(result.returncode, 0, parts)
            self.assertIn(message, result.stderr)

    def test_a_missing_sequence_or_a_region_beyond_it_stops(self):
        self.assertIn('no sequence KY000002.1', self.cut(seqid='KY000002.1').stderr)
        self.assertIn('KY000001.1:11-600 lies outside KY000001.1 (500 nt)', self.cut(end=600).stderr)


def paf(sequence, start, end, strand, unit_start, unit_end, matches, block, kind='S'):
    return '\t'.join(str(x) for x in ('rDNA_45S', 13000, unit_start, unit_end, strand, sequence, 10 ** 7, start, end,
                                      matches, block, 60, 'tp:A:' + kind, 'cg:Z:{}M'.format(block)))


# Two copies that overlap on chromosome 21 (merged), a third on a scaffold, and alignments the mask leaves out: a
# 500-bp fragment at 99% and a 1500-bp copy at 85% identity.
PAF = [paf('21', 1000, 14000, '+', 0, 13000, 12900, 13000, 'P'), paf('21', 13500, 16000, '+', 0, 2500, 2490, 2500),
       paf('GL000220.1', 100, 1300, '-', 11800, 13000, 1190, 1200), paf('5', 5000, 5500, '+', 9000, 9500, 495, 500),
       paf('5', 9000, 10500, '+', 9000, 10500, 1275, 1500)]
GTF = ['#!genome-build test',
       '21\tensembl\tgene\t2001\t3000\t.\t+\t.\tgene_id "G1"; gene_name "LNC1"; gene_biotype "lncRNA";',
       '21\tensembl\ttranscript\t2001\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
       '21\tensembl\tgene\t15501\t17000\t.\t-\t.\tgene_id "G2"; gene_name "MIR1"; gene_biotype "miRNA";',
       '21\tensembl\tgene\t20001\t21000\t.\t+\t.\tgene_id "G3"; gene_name "OUT"; gene_biotype "protein_coding";',
       '5\tensembl\tgene\t5001\t5400\t.\t+\t.\tgene_id "G4"; gene_name "FRAG"; gene_biotype "lncRNA";']


class RdnaMaskTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        (self.tmp / 'gtf').write_text('\n'.join(GTF) + '\n')

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def mask(self, lines):
        (self.tmp / 'hits.paf').write_text(''.join(line + '\n' for line in lines))
        return run('rdna_mask.py', ['--paf', self.tmp / 'hits.paf', '--gtf', self.tmp / 'gtf', '--min-length', 1000,
                                    '--min-identity', 0.9, '--out-bed', self.tmp / 'mask.bed', '--out-alignments',
                                    self.tmp / 'alignments.tsv', '--out-overlaps', self.tmp / 'overlaps.tsv'])

    def table(self, name):
        lines = (self.tmp / name).read_text().splitlines()
        return [dict(zip(lines[0].split('\t'), line.split('\t'))) for line in lines[1:]]

    def test_copies_long_and_close_enough_make_the_mask(self):
        result = self.mask(PAF)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.tmp / 'mask.bed').read_text(), '21\t1000\t16000\nGL000220.1\t100\t1300\n')
        alignments = self.table('alignments.tsv')
        self.assertEqual([(a['sequence'], a['start'], a['masked']) for a in alignments],
                         [('21', '1000', 'yes'), ('21', '13500', 'yes'), ('5', '5000', 'no'), ('5', '9000', 'no'),
                          ('GL000220.1', '100', 'yes')])
        self.assertEqual(alignments[3]['identity'], '0.8500')
        overlaps = self.table('overlaps.tsv')
        self.assertEqual([(o['gene_id'], o['gene_biotype'], o['masked_bases'], o['masked_fraction']) for o in overlaps],
                         [('G1', 'lncRNA', '1000', '1.000'), ('G2', 'miRNA', '500', '0.333')])
        self.assertIn('5 alignments, 3 in the mask: 2 regions, 16200 bases on 2 sequences', result.stdout)

    def test_no_alignment_stops(self):
        result = self.mask([])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('no alignments', result.stderr)


@unittest.skipUnless(shutil.which('minimap2'), 'needs minimap2')
class MinimapTest(unittest.TestCase):
    """The module's minimap2 options (RDNA_MASK) report a complete copy of a unit, a reverse partial one and a 1-kb one at
    95% identity (random substitutions), which scores under 10% of the complete copy: minimap2's -p 0.1 drops it."""

    def test_every_copy_is_reported(self):
        options = re.search(r"'minimap2': '([^']+)'", (SCRIPTS.parent / 'rdna_genome.db').read_text()).group(1).split()
        unit = seq(8000)
        part = ''.join(b if RNG.random() > 0.05 else {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[b] for b in unit[3000:4000])
        genome = {'1': seq(5000) + unit + seq(5000), '2': seq(4000) + revcomp(unit[:1500]) + seq(4000),
                  '3': seq(3000) + part + seq(3000)}
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, 'genome.fa').write_text(''.join('>{}\n{}\n'.format(k, v) for k, v in genome.items()))
            Path(tmp, 'unit.fa').write_text('>rDNA_45S\n{}\n'.format(unit))
            out = subprocess.run(['minimap2', '-t', '1'] + options + [str(Path(tmp, 'genome.fa')), str(Path(tmp, 'unit.fa'))],
                                 capture_output=True, text=True, check=True).stdout
        hits = sorted((f[5], f[4], int(f[7]), int(f[8])) for f in (line.split('\t') for line in out.splitlines()))
        self.assertEqual([h[:2] for h in hits], [('1', '+'), ('2', '-'), ('3', '+')])
        self.assertGreater(hits[2][3] - hits[2][2], 950)


if __name__ == '__main__':
    unittest.main()
