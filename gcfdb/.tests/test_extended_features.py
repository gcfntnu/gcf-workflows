"""extended_features.py (#620): featureCounts' SAF of the extended genome's genes and miRBase's mature arms, the table
of the features, and the arms' check on the genome."""
import csv
import importlib.util
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts' / 'extended_features.py'
RNG = random.Random(620)


def seq(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def revcomp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


GENOME = {'1': seq(300), '2': seq(200), 'MT': seq(120)}
MATURE = {'hsa-miR-1-5p': GENOME['1'][19:41],                  # chr1:20-41 +
          'hsa-miR-1-3p': revcomp(GENOME['1'][59:81]),         # chr1:60-81 -
          'hsa-miR-2-5p': GENOME['2'][99:121],                 # chr2:100-121 +, also the paralog's arm
          'hsa-miR-3-5p': GENOME['MT'][9:31]}                  # chrM:10-31 +
ACCESSIONS = {'hsa-miR-1-5p': 'MIMAT0000001', 'hsa-miR-1-3p': 'MIMAT0000002', 'hsa-miR-2-5p': 'MIMAT0000003',
              'hsa-miR-3-5p': 'MIMAT0000004'}
PARALOG = GENOME['1'][199:221]                                 # chr1:200-221 +, the paralog's arm in the genome
MATURE['hsa-miR-2-5p'] = PARALOG[:-1] + ('A' if PARALOG[-1] != 'A' else 'C')  # the paralog differs in its last base
GENOME['2'] = GENOME['2'][:99] + MATURE['hsa-miR-2-5p'] + GENOME['2'][121:]   # chr2's copy is exact
# the minus-strand tRNA gene at chr1:250-290: on its strand, 6 bases after its 3' end, then 4 T (AAAA at 240-243 on +)
GENOME['1'] = GENOME['1'][:238] + 'CAAAAGCGCGC' + GENOME['1'][249:]


def gff_row(seqname, kind, start, end, strand, attributes):
    return '\t'.join((seqname, '.', kind, str(start), str(end), '.', strand, '.', attributes)) + '\n'


ARMS = ('##gff-version 3\n'
        + gff_row('chr1', 'miRNA_primary_transcript', 10, 90, '+', 'ID=MI0000001;Alias=MI0000001;Name=hsa-mir-1')
        + gff_row('chr1', 'miRNA', 20, 41, '+', 'ID=MIMAT0000001;Alias=MIMAT0000001;Name=hsa-miR-1-5p;Derives_from=MI0000001')
        + gff_row('chr1', 'miRNA', 60, 81, '-', 'ID=MIMAT0000002;Alias=MIMAT0000002;Name=hsa-miR-1-3p;Derives_from=MI0000001')
        + gff_row('chr2', 'miRNA_primary_transcript', 90, 160, '+', 'ID=MI0000002;Alias=MI0000002;Name=hsa-mir-2-1')
        + gff_row('chr2', 'miRNA', 100, 121, '+', 'ID=MIMAT0000003;Alias=MIMAT0000003;Name=hsa-miR-2-5p;Derives_from=MI0000002')
        + gff_row('chr1', 'miRNA_primary_transcript', 190, 260, '+', 'ID=MI0000003;Alias=MI0000003;Name=hsa-mir-2-2')
        + gff_row('chr1', 'miRNA', 200, 221, '+', 'ID=MIMAT0000003;Alias=MIMAT0000003;Name=hsa-miR-2-5p;Derives_from=MI0000003')
        + gff_row('chrM', 'miRNA_primary_transcript', 5, 60, '+', 'ID=MI0000004;Alias=MI0000004;Name=hsa-mir-3')
        + gff_row('chrM', 'miRNA', 10, 31, '+', 'ID=MIMAT0000004;Alias=MIMAT0000004;Name=hsa-miR-3-5p;Derives_from=MI0000004'))


def gtf_row(seqname, kind, start, end, strand, attributes):
    return '\t'.join((seqname, 'test', kind, str(start), str(end), '.', strand, '.', attributes)) + '\n'


GTF = ('#!genome-build test\n'
       + gtf_row('1', 'gene', 1, 150, '+', 'gene_id "G1"; gene_name "Host1"; gene_biotype "lncRNA";')
       + gtf_row('1', 'transcript', 1, 150, '+', 'gene_id "G1"; transcript_id "T1"; gene_biotype "lncRNA";')
       + gtf_row('1', 'exon', 1, 150, '+', 'gene_id "G1"; transcript_id "T1"; gene_biotype "lncRNA";')
       + gtf_row('2', 'gene', 10, 80, '-', 'gene_id "G2"; gene_biotype "protein_coding";')
       + gtf_row('MT', 'gene', 40, 112, '+', 'gene_id "G9"; gene_name "MT-TF"; gene_biotype "Mt_tRNA";')
       + gtf_row('1', 'gene', 250, 290, '-', 'gene_id "tRNA-Ala-AGC-1-1"; gene_name "tRNA-Ala-AGC-1-1"; gene_biotype "tRNA"; '
                 'compartment "nuclear"; source "GtRNAdb test"; mature_sequence "tRNA-Ala-AGC-1-1_CCA";')
       + gtf_row('rDNA_45S', 'gene', 1, 100, '+', 'gene_id "45S-18S"; gene_name "45S-18S"; gene_biotype "rRNA"; '
                 'compartment "nuclear"; source "GenBank test";')
       + gtf_row('tRNA-Ala-AGC-1-1_CCA', 'gene', 1, 75, '+', 'gene_id "tRNA-Ala-AGC-1-1_CCA"; gene_biotype "tRNA"; '
                 'compartment "nuclear"; source "GtRNAdb test"; members "tRNA-Ala-AGC-1-1,tRNA-Ala-AGC-1-2";')
       + gtf_row('MT-TF_CCA', 'gene', 1, 73, '+', 'gene_id "MT-TF_CCA"; gene_biotype "Mt_tRNA"; compartment "mitochondrial"; '
                 'source "Ensembl 0"; ensembl_gene_id "G9";'))


def fasta_text(records, width=60, accessions=None):
    return ''.join('>{} {}\n'.format(n, (accessions or {}).get(n, 'description')) + ''.join(s[i:i + width] + '\n' for i in range(0, len(s), width))
                   for n, s in records.items())


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


class ExtendedFeaturesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_script(self, arms=ARMS, gtf=GTF, mature=None, genome=None, mask='2\t5\t15\nMT\t25\t40\n', mature_after=''):
        t = self.tmp
        (t / 'arms.gff3').write_text(arms)
        (t / 'genes.gtf').write_text(gtf)
        (t / 'mature.fa').write_text(fasta_text({n: s.replace('T', 'U') for n, s in (mature or MATURE).items()}, width=80,
                                                                accessions={n: a + ' Homo sapiens ' + n[4:] for n, a in ACCESSIONS.items()}) + mature_after)
        (t / 'genome.fa').write_text(fasta_text(genome or GENOME))
        (t / 'mask.bed').write_text(mask)
        return subprocess.run([sys.executable, str(SCRIPT), '--gtf', t / 'genes.gtf', '--arms', t / 'arms.gff3', '--mature',
                               t / 'mature.fa', '--genome', t / 'genome.fa', '--mask', t / 'mask.bed', '--gtf-source',
                               'Ensembl 0', '--release', '23.1', '--out-saf', t / 'out.saf', '--out-features', t / 'out.tsv',
                               '--out-arms', t / 'out.arms.tsv'], capture_output=True, text=True, timeout=60)

    def assert_stops(self, result, message):
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(message, result.stderr)
        self.assertEqual(sorted(p.name for p in self.tmp.glob('out*')), [])

    def test_saf_has_the_genes_then_the_arms_on_the_genomes_names(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(read_tsv(self.tmp / 'out.saf'), [dict(zip(('GeneID', 'Chr', 'Start', 'End', 'Strand'), row)) for row in (
            ('G1', '1', '1', '150', '+'), ('G2', '2', '10', '80', '-'), ('G9', 'MT', '40', '112', '+'), ('tRNA-Ala-AGC-1-1', '1', '250', '290', '-'),
            ('tRNA-Ala-AGC-1-1', '1', '291', '300', '-'), ('tRNA-Ala-AGC-1-1', '1', '240', '249', '-'),  # leader (clipped), trailer
            ('45S-18S', 'rDNA_45S', '1', '100', '+'), ('tRNA-Ala-AGC-1-1_CCA', 'tRNA-Ala-AGC-1-1_CCA', '1', '75', '+'),
            ('MT-TF_CCA', 'MT-TF_CCA', '1', '73', '+'),
            ('MIMAT0000001@MI0000001', '1', '20', '41', '+'), ('MIMAT0000002@MI0000001', '1', '60', '81', '-'),
            ('MIMAT0000003@MI0000002', '2', '100', '121', '+'), ('MIMAT0000003@MI0000003', '1', '200', '221', '+'),
            ('MIMAT0000004@MI0000004', 'MT', '10', '31', '+'))])
        self.assertIn('genes: 7 (3 on added sequences); arms: 5 loci of 5 features, 4 exact, 1 with 1-2 mismatches '
                      '(hsa-miR-2-5p), 1 in masked spans; tRNA flanks of 1 nuclear tRNA genes: 1 leaders, 1 trailers (1 at a '
                      'terminator)', result.stdout)

    def test_features_name_their_biotype_source_added_sequence_and_mirbase_accessions(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {row['feature']: row for row in read_tsv(self.tmp / 'out.tsv')}
        self.assertEqual(rows['G1'], {'feature': 'G1', 'name': 'Host1', 'biotype': 'lncRNA', 'source': 'Ensembl 0', 'added': '0',
                                      'mature_sequence': '', 'copy_of': '', 'mirbase_accession': '', 'mirbase_hairpin': '',
                                      'mirbase_hairpin_accession': '', 'leader': '', 'trailer': ''})
        self.assertEqual(rows['G2']['name'], 'G2')  # a gene without gene_name keeps its id
        self.assertEqual([rows[f]['added'] for f in ('tRNA-Ala-AGC-1-1', '45S-18S', 'tRNA-Ala-AGC-1-1_CCA')], ['0', '1', '1'])
        self.assertEqual(rows['tRNA-Ala-AGC-1-1']['mature_sequence'], 'tRNA-Ala-AGC-1-1_CCA')
        # its flank rows (minus strand: the leader above it, clipped; the trailer below it), for the assignment (#679)
        self.assertEqual((rows['tRNA-Ala-AGC-1-1']['leader'], rows['tRNA-Ala-AGC-1-1']['trailer']), ('291-300', '240-249'))
        self.assertEqual({rows[f][c] for f in ('G1', 'tRNA-Ala-AGC-1-1_CCA', 'MIMAT0000002@MI0000001') for c in ('leader', 'trailer')}, {''})
        self.assertEqual(rows['G9']['mature_sequence'], 'MT-TF_CCA')  # an Ensembl Mt_tRNA gene learns its copy from it
        # an added tRNA names the genome genes it copies: GtRNAdb's members, or the Ensembl gene of a mitochondrial one
        self.assertEqual([rows[f]['copy_of'] for f in ('tRNA-Ala-AGC-1-1_CCA', 'MT-TF_CCA')], ['tRNA-Ala-AGC-1-1,tRNA-Ala-AGC-1-2', 'G9'])
        self.assertEqual(rows['45S-18S']['source'], 'GenBank test')
        # one mature accession in two hairpins: a feature for each, with its own hairpin
        self.assertEqual({f: (rows[f]['name'], rows[f]['mirbase_hairpin']) for f in ('MIMAT0000003@MI0000002', 'MIMAT0000003@MI0000003')},
                         {'MIMAT0000003@MI0000002': ('hsa-miR-2-5p', 'hsa-mir-2-1'), 'MIMAT0000003@MI0000003': ('hsa-miR-2-5p', 'hsa-mir-2-2')})
        self.assertEqual({k: rows['MIMAT0000002@MI0000001'][k] for k in ('biotype', 'source', 'added', 'mirbase_accession', 'mirbase_hairpin_accession')},
                         {'biotype': 'mature_miRNA', 'source': 'miRBase 23.1', 'added': '0', 'mirbase_accession': 'MIMAT0000002',
                          'mirbase_hairpin_accession': 'MI0000001'})

    def test_arms_record_their_mismatches_and_the_mask(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        arms = {row['feature']: (row['sequence'], row['mismatches'], row['masked']) for row in read_tsv(self.tmp / 'out.arms.tsv')}
        self.assertEqual(arms, {'MIMAT0000001@MI0000001': ('1', '0', '0'), 'MIMAT0000002@MI0000001': ('1', '0', '0'),
                                'MIMAT0000003@MI0000002': ('2', '0', '0'), 'MIMAT0000003@MI0000003': ('1', '1', '0'),
                                'MIMAT0000004@MI0000004': ('MT', '0', '1')})

    def test_trna_flanks_are_rows_of_the_gene_and_only_of_nuclear_genomic_trna_genes(self):
        """Leader and trailer (#679) are further SAF rows of the tRNA gene's own feature, with no feature of their own;
        mitochondrial tRNA genes (Ensembl's Mt_tRNA, or compartment mitochondrial) and the added mature tRNAs get none."""
        gtf = (GTF + gtf_row('2', 'gene', 150, 170, '+', 'gene_id "tRNA-Gly-GCC-1-1"; gene_biotype "tRNA"; compartment "nuclear";')
               + gtf_row('MT', 'gene', 1, 20, '+', 'gene_id "tRNA-Phe-GAA-M-1"; gene_biotype "tRNA"; compartment "mitochondrial";'))
        genome = dict(GENOME, **{'2': GENOME['2'][:170] + 'GCGCGTTTTTGC' + GENOME['2'][182:]})  # 5 T from 176
        result = self.run_script(gtf=gtf, genome=genome)
        self.assertEqual(result.returncode, 0, result.stderr)
        saf = [(row['GeneID'], row['Chr'], row['Start'], row['End'], row['Strand']) for row in read_tsv(self.tmp / 'out.saf')]
        self.assertEqual([row for row in saf if row[0] == 'tRNA-Gly-GCC-1-1'],
                         [('tRNA-Gly-GCC-1-1', '2', '150', '170', '+'), ('tRNA-Gly-GCC-1-1', '2', '100', '149', '+'),
                          ('tRNA-Gly-GCC-1-1', '2', '171', '180', '+')])  # the whole run of T
        for gene in ('G9', 'tRNA-Phe-GAA-M-1', 'tRNA-Ala-AGC-1-1_CCA', 'MT-TF_CCA'):
            self.assertEqual(len([row for row in saf if row[0] == gene]), 1, gene)
        features = [row['feature'] for row in read_tsv(self.tmp / 'out.tsv')]
        self.assertEqual(len(features), len(set(features)))
        self.assertFalse([f for f in features if 'leader' in f or 'trailer' in f])

    def test_flanks_follow_the_strand_stop_at_a_terminator_and_are_clipped_to_the_sequence(self):
        spec = importlib.util.spec_from_file_location('extended_features', SCRIPT)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        flanks = module.flanks
        sequence = 'G' * 100 + 'A' * 20 + 'C' * 10 + 'GGTTTTCC' + 'G' * 200  # a gene at 101-120 (+): trailer to the run
        self.assertEqual(flanks(sequence, 101, 120, '+'), [('leader', 51, 100, False), ('trailer', 121, 136, True)])
        # no run of 4 T within 50 bases: 50 bases (a run of 3 is no terminator; a run beyond 50 bases is not reached)
        sequence = 'G' * 100 + 'A' * 20 + 'TTT' + 'G' * 60 + 'TTTT' + 'G' * 100
        self.assertEqual(flanks(sequence, 101, 120, '+')[1], ('trailer', 121, 170, False))
        # a run of 4 T inside the 50 bases that runs on beyond them ends the trailer at the 50th base; with only 3 of its
        # T inside, the run is no terminator there
        sequence = 'G' * 120 + 'C' * 46 + 'TTTTTT' + 'G' * 50
        self.assertEqual(flanks(sequence, 101, 120, '+')[1], ('trailer', 121, 170, True))
        sequence = 'G' * 120 + 'C' * 47 + 'TTTTTT' + 'G' * 50
        self.assertEqual(flanks(sequence, 101, 120, '+')[1], ('trailer', 121, 170, False))
        sequence = 'G' * 120 + 'C' * 46 + 'TTTTTT' + 'G' * 50
        self.assertEqual(flanks(sequence, 101, 120, '+')[1], ('trailer', 121, 170, True))
        # minus strand: the trailer lies before the gene on the genome, its terminator a run of A there
        sequence = 'C' * 60 + 'AAAA' + 'GG' + 'T' * 20 + 'C' * 80
        self.assertEqual(flanks(sequence, 67, 86, '-'), [('leader', 87, 136, False), ('trailer', 61, 66, True)])
        # clipped to the sequence; a gene at its first base has no leader, one at its last no trailer
        self.assertEqual(flanks('G' * 40, 11, 30, '+'), [('leader', 1, 10, False), ('trailer', 31, 40, False)])
        self.assertEqual(flanks('G' * 40, 1, 20, '+'), [('trailer', 21, 40, False)])
        self.assertEqual(flanks('G' * 40, 21, 40, '+'), [('leader', 1, 20, False)])
        self.assertEqual(flanks('G' * 40, 1, 20, '-'), [('leader', 21, 40, False)])

    def test_a_hairpin_at_several_loci_gives_its_arm_one_feature(self):
        """A placed hairpin (#587) can lie at several loci, its further rows with suffixed IDs: its arm's rows share a
        feature named by the accessions, one SAF row per locus."""
        arms = (ARMS + gff_row('chr2', 'miRNA_primary_transcript', 125, 190, '+', 'ID=MI0000001_2;Alias=MI0000001;Name=hsa-mir-1')
                + gff_row('chr2', 'miRNA', 130, 151, '+', 'ID=MIMAT0000001_1;Alias=MIMAT0000001;Name=hsa-miR-1-5p;Derives_from=MI0000001'))
        genome = dict(GENOME, **{'2': GENOME['2'][:129] + MATURE['hsa-miR-1-5p'] + GENOME['2'][151:]})
        result = self.run_script(arms=arms, genome=genome)
        self.assertEqual(result.returncode, 0, result.stderr)
        saf = [(row['GeneID'], row['Chr'], row['Start']) for row in read_tsv(self.tmp / 'out.saf')]
        self.assertEqual([row for row in saf if row[0] == 'MIMAT0000001@MI0000001'],
                         [('MIMAT0000001@MI0000001', '1', '20'), ('MIMAT0000001@MI0000001', '2', '130')])
        self.assertEqual([row['feature'] for row in read_tsv(self.tmp / 'out.tsv')].count('MIMAT0000001@MI0000001'), 1)

    def test_genome_named_arms_need_no_renaming(self):
        result = self.run_script(arms=ARMS.replace('chrM\t', 'MT\t').replace('chr1\t', '1\t').replace('chr2\t', '2\t'))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(read_tsv(self.tmp / 'out.saf')[-1]['Chr'], 'MT')

    def test_an_arm_on_a_sequence_the_genome_lacks_stops(self):
        self.assert_stops(self.run_script(arms=ARMS.replace('chr2\t', 'chrUn_X\t')), 'arms on sequences the genome lacks: chrUn_X (1)')

    def test_an_arm_differing_from_its_mature_sequence_in_more_than_two_positions_stops(self):
        mature = dict(MATURE, **{'hsa-miR-1-5p': revcomp(MATURE['hsa-miR-1-5p'])})
        self.assert_stops(self.run_script(mature=mature), '1 arms differ from their mature sequence in length or in more than 2 positions')

    def test_an_arm_of_another_length_stops(self):
        mature = dict(MATURE, **{'hsa-miR-1-5p': MATURE['hsa-miR-1-5p'] + 'A'})
        self.assert_stops(self.run_script(mature=mature), 'hsa-miR-1-5p at 1:20-41+: the genome reads')

    def test_an_arm_outside_its_sequence_stops(self):
        arms = ARMS.replace('\tmiRNA\t10\t31\t', '\tmiRNA\t110\t131\t')
        self.assert_stops(self.run_script(arms=arms), 'hsa-miR-3-5p at MT:110-131 lies outside MT (120 bases)')
        self.assert_stops(self.run_script(arms=ARMS.replace('\tmiRNA\t10\t31\t', '\tmiRNA\t-9\t12\t')), 'hsa-miR-3-5p at MT:-9-12 lies outside MT')

    def test_an_arm_without_strand_stops(self):
        arms = ARMS.replace('\t20\t41\t.\t+\t', '\t20\t41\t.\t.\t')
        self.assert_stops(self.run_script(arms=arms), "(hsa-miR-1-5p): no strand ('.')")

    def test_an_arm_whose_hairpin_or_mature_sequence_is_missing_stops(self):
        self.assert_stops(self.run_script(arms=ARMS.replace('Derives_from=MI0000004', 'Derives_from=MI0000009')),
                          '(hsa-miR-3-5p): its hairpin MI0000009 is not in the GFF3')
        mature = {n: s for n, s in MATURE.items() if n != 'hsa-miR-3-5p'}
        self.assert_stops(self.run_script(mature=mature), '(hsa-miR-3-5p): no mature sequence of accession MIMAT0000004 in the mature FASTA')

    def test_arms_are_checked_against_their_accessions_sequence(self):
        """miRBase 23.1 gives one name to two rat accessions with different sequences: the arm's accession decides."""
        result = self.run_script(mature_after='>hsa-miR-1-5p MIMAT0000099 Homo sapiens miR-1-5p\nUUUUUUUUUUUUUUUUUUUUUU\n')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('4 exact', result.stdout)

    def test_genes_need_an_id_a_biotype_and_a_strand_once(self):
        self.assert_stops(self.run_script(gtf=GTF.replace(' gene_biotype "protein_coding";', '')),
                          'a gene row needs gene_id, gene_biotype and a strand')
        self.assert_stops(self.run_script(gtf=GTF.replace('gene_id "G2"', 'gene_id "G1"')), 'gene_id G1 is given twice')

    def test_a_mature_row_without_alias_stops(self):
        self.assert_stops(self.run_script(arms=ARMS.replace('ID=MIMAT0000004;Alias=MIMAT0000004;', 'ID=MIMAT0000004;')),
                          '(hsa-miR-3-5p): no Alias (the mature accession)')

    def test_an_arm_feature_named_like_a_gene_stops(self):
        self.assert_stops(self.run_script(gtf=GTF.replace('"G2"', '"MIMAT0000001@MI0000001"')),
                          'arm features named like genes: MIMAT0000001@MI0000001')

    def test_feature_names_with_a_comma_stop(self):
        self.assert_stops(self.run_script(gtf=GTF.replace('"G2"', '"G2,a"')), 'feature names with a comma or whitespace: G2,a')


if __name__ == '__main__':
    unittest.main()
