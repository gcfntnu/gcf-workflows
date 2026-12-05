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

    def test_ambiguity_codes_are_complemented_on_the_minus_strand(self):
        record = RECORD[:200] + 'RYKMBDHV' + RECORD[208:]
        (self.tmp / 'genome.fa').write_text('>3\n{}\n'.format(record))
        expected = record[208:410].translate(str.maketrans('ACGT', 'TGCA'))[::-1] + 'BDHVKMRY' + revcomp(record[10:200])
        result = run('rdna_unit.py', ['--source', self.tmp / 'genome.fa', '--seqid', '3', '--start', 11, '--end', 410,
                                      '--strand', '-', '--sha256', hashlib.sha256(expected.encode()).hexdigest(),
                                      '--parts', PARTS, '--name', 'rDNA_45S', '--label', 'test',
                                      '--out-fasta', self.tmp / 'unit.fa', '--out-gtf', self.tmp / 'unit.gtf'])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(''.join((self.tmp / 'unit.fa').read_text().splitlines()[1:]), expected)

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


# Pass 1: two copies that overlap on chromosome 21 (merged), a third on a scaffold, and alignments that are no copies:
# a 500-bp fragment at 99% and a 1500-bp one at 85% identity. Pass 2 (the genome with those copies replaced by N):
# a 1.8-kb copy at 90.5% that pass 1 missed. Pass 3: nothing new.
PASSES = [[paf('21', 1000, 14000, '+', 0, 13000, 12900, 13000, 'P'), paf('21', 13500, 16000, '+', 0, 2500, 2490, 2500),
           paf('GL000220.1', 100, 1300, '-', 11800, 13000, 1190, 1200), paf('5', 5000, 5500, '+', 9000, 9500, 495, 500),
           paf('5', 9000, 10500, '+', 9000, 10500, 1275, 1500)],
          [paf('14', 2000, 3800, '+', 3650, 5450, 1629, 1800, 'P'), paf('5', 5000, 5500, '+', 9000, 9500, 495, 500)],
          [paf('5', 5000, 5500, '+', 9000, 9500, 495, 500, 'P')]]
GTF = ['#!genome-build test',
       '21\tensembl\tgene\t2001\t3000\t.\t+\t.\tgene_id "G1"; gene_name "LNC1"; gene_biotype "lncRNA";',
       '21\tensembl\ttranscript\t2001\t3000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
       '21\tensembl\tgene\t15501\t17000\t.\t-\t.\tgene_id "G2"; gene_name "MIR1"; gene_biotype "miRNA";',
       '21\tensembl\tgene\t20001\t21000\t.\t+\t.\tgene_id "G3"; gene_name "OUT"; gene_biotype "protein_coding";',
       '14\tensembl\tgene\t3001\t3200\t.\t+\t.\tgene_id "G5"; gene_name "PSEUDO18S"; gene_biotype "rRNA_pseudogene";',
       '5\tensembl\tgene\t5001\t5400\t.\t+\t.\tgene_id "G4"; gene_name "FRAG"; gene_biotype "lncRNA";']


class RdnaMaskTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        (self.tmp / 'gtf').write_text('\n'.join(GTF) + '\n')

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def pafs(self, passes):
        paths = []
        for n, lines in enumerate(passes, 1):
            paths.append(self.tmp / 'pass{}.paf'.format(n))
            paths[-1].write_text(''.join(line + '\n' for line in lines))
        return paths

    def mask(self, passes):
        return run('rdna_mask.py', ['mask', '--paf'] + self.pafs(passes) + [
            '--gtf', self.tmp / 'gtf', '--min-length', 1000, '--min-identity', 0.9, '--out-bed', self.tmp / 'mask.bed',
            '--out-alignments', self.tmp / 'alignments.tsv', '--out-overlaps', self.tmp / 'overlaps.tsv'])

    def table(self, name):
        lines = (self.tmp / name).read_text().splitlines()
        return [dict(zip(lines[0].split('\t'), line.split('\t'))) for line in lines[1:]]

    def test_copies_of_every_pass_long_and_close_enough_make_the_mask(self):
        result = self.mask(PASSES)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.tmp / 'mask.bed').read_text(), '14\t2000\t3800\n21\t1000\t16000\nGL000220.1\t100\t1300\n')
        alignments = self.table('alignments.tsv')
        self.assertEqual([(a['pass'], a['sequence'], a['start'], a['masked']) for a in alignments],
                         [('1', '21', '1000', 'yes'), ('1', '21', '13500', 'yes'), ('1', '5', '5000', 'no'),
                          ('1', '5', '9000', 'no'), ('1', 'GL000220.1', '100', 'yes'), ('2', '14', '2000', 'yes'),
                          ('2', '5', '5000', 'no'), ('3', '5', '5000', 'no')])
        self.assertEqual(alignments[3]['identity'], '0.8500')
        overlaps = self.table('overlaps.tsv')
        self.assertEqual([(o['gene_id'], o['gene_biotype'], o['masked_bases'], o['masked_fraction']) for o in overlaps],
                         [('G5', 'rRNA_pseudogene', '200', '1.000'), ('G1', 'lncRNA', '1000', '1.000'),
                          ('G2', 'miRNA', '500', '0.333')])
        self.assertIn('pass 2: 2 alignments, 1 copies', result.stdout)
        self.assertIn('mask: 3 regions, 18000 bases on 3 sequences', result.stdout)

    def test_a_copy_in_the_last_pass_stops(self):
        result = self.mask(PASSES[:2])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('pass 2 still found 1 copies (14:2001-3800): the passes have not converged', result.stderr)
        self.assertFalse((self.tmp / 'mask.bed').exists())

    def test_a_gtf_naming_the_sequences_otherwise_stops(self):
        (self.tmp / 'gtf').write_text(''.join('chr' + line + '\n' for line in GTF[1:]))
        result = self.mask(PASSES)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("none of the 4 sequences the unit aligns to (14, 21, 5, GL000220.1) has a gene in", result.stderr)
        self.assertIn("does it name the genome's sequences differently?", result.stderr)

    def test_no_alignment_stops(self):
        result = self.mask([[], []])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('no alignments', result.stderr)

    def test_the_next_pass_genome_has_the_copies_replaced_by_n(self):
        genome = {'21': seq(16100), '5': seq(11000), 'GL000220.1': seq(1400), '14': seq(4000)}
        (self.tmp / 'genome.fa').write_text(''.join('>{} dna:chromosome\n{}'.format(k, ''.join(
            v[i:i + 70] + '\n' for i in range(0, len(v), 70))) for k, v in genome.items()))
        result = run('rdna_mask.py', ['genome', '--paf'] + self.pafs(PASSES[:1]) + [
            '--min-length', 1000, '--min-identity', 0.9, '--genome', self.tmp / 'genome.fa', '--out-genome', self.tmp / 'masked.fa'])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('1 passes: 3 copies, 16200 bases on 2 sequences replaced by N', result.stdout)
        text = (self.tmp / 'masked.fa').read_text()
        self.assertEqual([len(line) for line in text.splitlines()], [len(line) for line in (self.tmp / 'genome.fa').read_text().splitlines()])
        masked, name = {}, None
        for line in text.splitlines():
            if line.startswith('>'):
                name = line[1:].split()[0]
                masked[name] = ''
            else:
                masked[name] += line
        self.assertEqual(masked['21'], genome['21'][:1000] + 'N' * 15000 + genome['21'][16000:])
        self.assertEqual(masked['GL000220.1'], genome['GL000220.1'][:100] + 'N' * 1200 + genome['GL000220.1'][1300:])
        self.assertEqual(masked['5'], genome['5'])
        self.assertEqual(masked['14'], genome['14'])


@unittest.skipUnless(shutil.which('minimap2'), 'needs minimap2')
class MinimapTest(unittest.TestCase):
    """The module's minimap2 options and passes on a genome with a complete copy of a unit, one at 98% identity, a
    reverse partial one and a 1-kb one at 95% identity (random substitutions). Beside the two near-complete copies,
    minimap2 drops the 1-kb one; the second pass, on the genome with the copies found replaced by N, finds it, and
    the third finds nothing new."""

    def test_the_passes_find_every_copy(self):
        text = (SCRIPTS.parent / 'rdna_genome.db').read_text()
        options = re.search(r"'minimap2': '([^']+)'", text).group(1).split()
        passes = int(re.search(r"'passes': (\d+)", text).group(1))
        unit = seq(8000)
        swap = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
        mutated = ''.join(b if i % 50 else swap[b] for i, b in enumerate(unit))
        part = ''.join(b if RNG.random() > 0.05 else swap[b] for b in unit[3000:4000])
        genome = {'1': seq(5000) + unit + seq(5000) + mutated + seq(5000), '2': seq(4000) + revcomp(unit[:1500]) + seq(4000),
                  '3': seq(3000) + part + seq(3000)}
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / 'genome.fa').write_text(''.join('>{}\n{}\n'.format(k, v) for k, v in genome.items()))
            (tmp / 'unit.fa').write_text('>rDNA_45S\n{}\n'.format(unit))
            target, pafs, hits = tmp / 'genome.fa', [], []
            for n in range(1, passes + 1):
                pafs.append(tmp / 'pass{}.paf'.format(n))
                out = subprocess.run(['minimap2', '-t', '1'] + options + [str(target), str(tmp / 'unit.fa')],
                                     capture_output=True, text=True, check=True).stdout
                pafs[-1].write_text(out)
                hits.append(sorted(line.split('\t')[5] for line in out.splitlines()))
                if n < passes:
                    target = tmp / 'pass{}.fa'.format(n)
                    result = run('rdna_mask.py', ['genome', '--paf'] + pafs + ['--min-length', 1000, '--min-identity', 0.9,
                                                                               '--genome', tmp / 'genome.fa', '--out-genome', target])
                    self.assertEqual(result.returncode, 0, result.stderr)
            (tmp / 'gtf').write_text('1\ttest\tgene\t1\t100\t.\t+\t.\tgene_id "G1";\n')
            result = run('rdna_mask.py', ['mask', '--paf'] + pafs + [
                '--gtf', tmp / 'gtf', '--min-length', 1000, '--min-identity', 0.9, '--out-bed', tmp / 'mask.bed',
                '--out-alignments', tmp / 'alignments.tsv', '--out-overlaps', tmp / 'overlaps.tsv'])
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(hits[:2], [['1', '1', '2'], ['3']])
            self.assertEqual([line.split('\t')[0] for line in (tmp / 'mask.bed').read_text().splitlines()], ['1', '1', '2', '3'])


if __name__ == '__main__':
    unittest.main()
