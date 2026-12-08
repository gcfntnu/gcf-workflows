"""extended_genome.py (#585): the genome with its rDNA copies replaced by N, the 45S unit and the mature tRNAs with CCA
added, and the GTF with the genomic tRNA genes and the added sequences."""
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts' / 'extended_genome.py'
RNG = random.Random(5851)


def seq(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def revcomp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def fasta_text(records, width):
    return ''.join('>{}\n'.format(n) + ''.join(s[i:i + width] + '\n' for i in range(0, len(s), width)) for n, s in records)


def read_fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:]
            records[name] = ''
        else:
            records[name] += line
    return records


def attrs(field):
    return dict(part.strip().split(' ', 1) for part in field.strip().rstrip(';').split(';'))


GENOME = [('1', seq(600)), ('2', seq(500)), ('MT', seq(300))]
ALA, TYR = seq(72), seq(73)
MATURE = [('tRNA-Ala-AGC-7-1', ALA), ('tRNA-Ala-AGC-10-1', ALA), ('tRNA-Tyr-GTA-1-1', TYR), ('tRNA-Ala-AGC-2-1', ALA)]
# BED12, 0-based: Tyr on the minus strand with an intron (exons 301-336 and 355-391).
TRNA_BED = ['1\t100\t172\ttRNA-Ala-AGC-7-1\t1000\t+\t100\t172\t0\t1\t72,\t0,',
            '1\t300\t391\ttRNA-Tyr-GTA-1-1\t1000\t-\t300\t391\t0\t2\t36,37,\t0,54,',
            '1\t450\t522\ttRNA-Ala-AGC-10-1\t1000\t+\t450\t522\t0\t1\t72,\t0,',
            '2\t300\t372\ttRNA-Ala-AGC-2-1\t1000\t-\t300\t372\t0\t1\t72,\t0,']
GTF = ('#!genome-build test\n'
       '1\tensembl\tgene\t10\t90\t.\t+\t.\tgene_id "G1"; gene_name "ABC1"; gene_biotype "protein_coding";\n'
       'MT\tinsdc\tgene\t11\t80\t.\t+\t.\tgene_id "ENSG0001"; gene_name "MT-TF"; gene_biotype "Mt_tRNA";\n'
       'MT\tinsdc\texon\t11\t80\t.\t+\t.\tgene_id "ENSG0001"; transcript_id "ENST0001"; gene_name "MT-TF"; gene_biotype "Mt_tRNA";\n'
       'MT\tinsdc\tgene\t101\t170\t.\t-\t.\tgene_id "ENSG0002"; gene_name "MT-TP"; gene_biotype "Mt_tRNA";\n')
UNIT = seq(300)
UNIT_GTF = ''.join('rDNA_45S\tgcfdb\texon\t{}\t{}\t.\t+\t.\tgene_id "45S-{}"; transcript_id "45S-{}"; gene_name "45S-{}"; '
                   'gene_biotype "rRNA"; compartment "nuclear"; source "GenBank KY000001.1:1-300";\n'.format(s, e, p, p, p)
                   for s, e, p in ((1, 100, '5ETS'), (101, 200, '18S'), (201, 300, '28S')))


class ExtendedGenomeTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.write(genome=GENOME, mature=MATURE, gtf=GTF, mask='2\t100\t250\n')

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write(self, genome=None, mature=None, gtf=None, mask=None):
        if genome is not None:
            (self.tmp / 'genome.fa').write_text(fasta_text(genome, 50))
        if mature is not None:
            (self.tmp / 'mature.fa').write_text(fasta_text(mature, 80))
        if gtf is not None:
            (self.tmp / 'genes.gtf').write_text(gtf)
        if mask is not None:
            (self.tmp / 'mask.bed').write_text(mask)
        (self.tmp / 'trna.bed').write_text('\n'.join(TRNA_BED) + '\n')
        (self.tmp / 'unit.fa').write_text('>rDNA_45S\n{}\n'.format(UNIT))
        (self.tmp / 'unit.gtf').write_text(UNIT_GTF)

    def run_script(self):
        t = self.tmp
        return subprocess.run([sys.executable, str(SCRIPT), '--genome', t / 'genome.fa', '--gtf', t / 'genes.gtf',
                               '--mask', t / 'mask.bed', '--unit-fasta', t / 'unit.fa', '--unit-gtf', t / 'unit.gtf',
                               '--mature', t / 'mature.fa', '--trna-bed', t / 'trna.bed', '--trna-source', 'GtRNAdb hg38',
                               '--mt-source', 'Ensembl 116', '--out-fasta', t / 'out.fa', '--out-gtf', t / 'out.gtf'],
                              capture_output=True, text=True)

    def gtf_rows(self, kind=None):
        rows = [line.split('\t') for line in (self.tmp / 'out.gtf').read_text().splitlines() if not line.startswith('#')]
        return [r for r in rows if kind is None or r[2] == kind]

    def test_masked_genome_then_the_unit_and_the_mature_trnas_with_cca(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        out = read_fasta(self.tmp / 'out.fa')
        self.assertEqual(list(out), ['1', '2', 'MT', 'rDNA_45S', 'tRNA-Ala-AGC-2-1_CCA', 'tRNA-Tyr-GTA-1-1_CCA',
                                     'MT-TF_CCA', 'MT-TP_CCA'])
        genome = dict(GENOME)
        self.assertEqual(out['1'], genome['1'])
        self.assertEqual(out['2'], genome['2'][:100] + 'N' * 150 + genome['2'][250:])
        self.assertEqual(out['rDNA_45S'], UNIT)
        # genes sharing a mature sequence share one sequence, named after the first in natural order (2 < 7 < 10)
        self.assertEqual(out['tRNA-Ala-AGC-2-1_CCA'], ALA + 'CCA')
        self.assertEqual(out['tRNA-Tyr-GTA-1-1_CCA'], TYR + 'CCA')
        self.assertEqual(out['MT-TF_CCA'], genome['MT'][10:80] + 'CCA')
        self.assertEqual(out['MT-TP_CCA'], revcomp(genome['MT'][100:170]) + 'CCA')
        lines = (self.tmp / 'out.fa').read_text().splitlines()
        self.assertEqual([len(x) for x in lines[:lines.index('>rDNA_45S')]],
                         [len(x) for x in (self.tmp / 'genome.fa').read_text().splitlines()])

    def test_the_gtf_keeps_the_genome_rows_and_adds_genes_in_ensembl_layout(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.tmp / 'out.gtf').read_text().startswith(GTF))
        genes = {attrs(r[8])['gene_id'].strip('"'): r for r in self.gtf_rows('gene') if r[1] == 'gcfdb'}
        self.assertEqual(sorted(genes), sorted(['tRNA-Ala-AGC-7-1', 'tRNA-Tyr-GTA-1-1', 'tRNA-Ala-AGC-10-1',
                                                'tRNA-Ala-AGC-2-1', '45S-5ETS', '45S-18S', '45S-28S',
                                                'tRNA-Ala-AGC-2-1_CCA', 'tRNA-Tyr-GTA-1-1_CCA', 'MT-TF_CCA', 'MT-TP_CCA']))
        tyr = attrs(genes['tRNA-Tyr-GTA-1-1'][8])
        self.assertEqual((genes['tRNA-Tyr-GTA-1-1'][0], genes['tRNA-Tyr-GTA-1-1'][3], genes['tRNA-Tyr-GTA-1-1'][4]),
                         ('1', '301', '391'))
        self.assertEqual((tyr['gene_biotype'], tyr['compartment'], tyr['source'], tyr['isotype'], tyr['anticodon'],
                          tyr['mature_sequence']),
                         ('"tRNA"', '"nuclear"', '"GtRNAdb hg38"', '"Tyr"', '"GTA"', '"tRNA-Tyr-GTA-1-1_CCA"'))
        exons = [(r[3], r[4], attrs(r[8])['exon_number']) for r in self.gtf_rows('exon')
                 if attrs(r[8])['transcript_id'] == '"tRNA-Tyr-GTA-1-1.t1"']
        self.assertEqual(exons, [('355', '391', '"1"'), ('301', '336', '"2"')])  # minus strand: in transcript order, as Ensembl
        merged = attrs(genes['tRNA-Ala-AGC-2-1_CCA'][8])
        self.assertEqual(merged['members'], '"tRNA-Ala-AGC-2-1,tRNA-Ala-AGC-7-1,tRNA-Ala-AGC-10-1"')
        self.assertEqual((genes['tRNA-Ala-AGC-2-1_CCA'][3], genes['tRNA-Ala-AGC-2-1_CCA'][4]), ('1', '75'))
        self.assertEqual(attrs(genes['tRNA-Ala-AGC-7-1'][8])['mature_sequence'], '"tRNA-Ala-AGC-2-1_CCA"')
        mt = attrs(genes['MT-TP_CCA'][8])
        self.assertEqual((mt['gene_biotype'], mt['compartment'], mt['source'], mt['ensembl_gene_id']),
                         ('"Mt_tRNA"', '"mitochondrial"', '"Ensembl 116"', '"ENSG0002"'))
        part = attrs(genes['45S-18S'][8])
        self.assertEqual((genes['45S-18S'][0], genes['45S-18S'][3], genes['45S-18S'][4], part['gene_biotype'], part['source']),
                         ('rDNA_45S', '101', '200', '"rRNA"', '"GenBank KY000001.1:1-300"'))
        transcripts = [attrs(r[8]) for r in self.gtf_rows('transcript') if r[1] == 'gcfdb']
        self.assertEqual(len(transcripts), len(genes))
        self.assertTrue(all(t['transcript_id'] == t['gene_id'][:-1] + '.t1"' and t['transcript_biotype'] == t['gene_biotype']
                            for t in transcripts))

    def assert_stops(self, message):
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(message, result.stderr)
        self.assertFalse((self.tmp / 'out.fa').exists() or (self.tmp / 'out.gtf').exists())

    def test_an_added_name_equal_to_a_genome_sequence_stops(self):
        self.write(genome=GENOME + [('rDNA_45S', seq(50))])
        self.assert_stops('added sequences named like a genome sequence or another added one: rDNA_45S')

    def test_genes_of_different_anticodons_sharing_a_mature_sequence_stop(self):
        self.write(mature=MATURE + [('tRNA-Ala-CGC-1-1', ALA)])
        self.assert_stops('genes of different isotype or anticodon share a mature sequence')

    def test_a_name_that_is_not_gtrnadbs_stops(self):
        self.write(mature=MATURE + [('tRNA-Ala-1', seq(70))])
        self.assert_stops('tRNA-Ala-1 is not a GtRNAdb name')

    def test_a_mask_beyond_its_sequence_or_on_a_missing_one_stops(self):
        self.write(mask='2\t400\t600\n')
        self.assert_stops('beyond the end of 2 (500 nt)')
        self.write(mask='chr2\t100\t250\n')
        self.assert_stops('lies on chr2, which the genome lacks')

    def test_a_gtf_without_mitochondrial_trnas_stops(self):
        self.write(gtf=GTF.replace('Mt_tRNA', 'misc_RNA'))
        self.assert_stops('no Mt_tRNA genes')


if __name__ == '__main__':
    unittest.main()
