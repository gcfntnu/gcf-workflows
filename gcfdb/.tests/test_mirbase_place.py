"""mirbase_place.py (#587): miRBase hairpins placed on a genome by sequence, mature miRNAs by position in the hairpin,
checked against the genome and, through a UCSC chain, against miRBase's own loci on its assembly."""
from pathlib import Path
import gzip
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
SCRIPT = SCRIPTS / 'mirbase_place.py'
sys.path.insert(0, str(SCRIPTS))
from miraligner_db import positions, read_fasta, read_gff  # noqa: E402

RNG = random.Random(587)


def seq(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def revcomp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def mutate(s, offset):
    return s[:offset] + {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[offset]] + s[offset + 1:]


# Hairpins (DNA, as gcfdb's species FASTA): mature miRNAs at 1-based positions in the hairpin.
HAIRPINS = {name: seq(n) for name, n in [('rno-mir-1', 80), ('rno-mir-2', 80), ('rno-mir-3', 70), ('rno-mir-4', 80),
                                          ('rno-mir-5', 60), ('rno-mir-30b', 70)]}
HAIRPINS['rno-mir-7'] = seq(7) + HAIRPINS['rno-mir-1'][5:27] + seq(31)  # also carries rno-miR-1-5p, at 8-29
ACCESSION = {name: 'MI000000{}'.format(i) for i, name in enumerate(HAIRPINS, 1)}
MATURES = {  # name: (hairpin, start, end)
    'rno-miR-1-5p': ('rno-mir-1', 6, 27), 'rno-miR-1-3p': ('rno-mir-1', 50, 71),
    'rno-miR-2-5p': ('rno-mir-2', 5, 26),
    'rno-miR-3-5p': ('rno-mir-3', 4, 25),
    'rno-miR-4-5p': ('rno-mir-4', 3, 24), 'rno-miR-4-3p': ('rno-mir-4', 51, 72),
    'rno-miR-5-5p': ('rno-mir-5', 5, 26),
    'rno-miR-30b-5p': ('rno-mir-30b', 3, 24), 'rno-miR-30b-3p': ('rno-mir-30b', 45, 66),
    'rno-miR-7-3p': ('rno-mir-7', 35, 56),
}
SHARED = [('rno-miR-1-5p', 'rno-mir-7', 8, 29)]  # a mature of two hairpins: (name, hairpin, start, end)
# A placement-only row of the corrections (#429): the mature differs from its hairpin at this offset (a paralog's).
DIFFERS = {'rno-miR-4-3p': 10}
MATURE_ACCESSION = {name: 'MIMAT00000{:02d}'.format(i) for i, name in enumerate(MATURES, 1)}
MISMATCH = 7  # rno-mir-4 is in the genome only with a mismatch at this hairpin offset (0-based)

# The genome (Ensembl names) and where each hairpin is on it (1-based, inclusive); rno-mir-5 is not in it.
SIZES = {'1': 3100, '2': 3000, 'JACYVU010000238.1': 500}
PLACED = {
    'rno-mir-1': [('1', 501, 580, '+')],
    'rno-mir-2': [('2', 1001, 1080, '-')],
    'rno-mir-3': [('1', 1201, 1270, '+'), ('2', 2201, 2270, '+')],
    'rno-mir-4': [('1', 1801, 1880, '-')],
    'rno-mir-30b': [('JACYVU010000238.1', 101, 170, '+')],
    'rno-mir-7': [('2', 101, 160, '+')],
}
# miRBase's own loci on its assembly (UCSC names; chr1 lifts to 1 with -100, then -120 after a 20-nt deletion at
# 1500-1520; chr2 lifts to 2 reversed). rno-mir-30b has no rows; rno-mir-7 is on a sequence the chain does not have.
SOURCE = {
    'rno-mir-1': ('chr1', 601, 680, '+'), 'rno-mir-2': ('chr2', 1921, 2000, '+'), 'rno-mir-3': ('chr1', 1301, 1370, '+'),
    'rno-mir-4': ('chr1', 1921, 2000, '-'), 'rno-mir-5': ('chr1', 2521, 2580, '+'), 'rno-mir-7': ('901866519', 11, 70, '+'),
}
CHAIN = ('chain 1000 chr1 3300 + 100 3200 chr1 3100 + 0 3080 1\n1400 20 0\n1680\n\n'
         'chain 900 chr2 3000 + 0 3000 chr2 3000 - 0 3000 2\n3000\n\n')
ALIAS = ('# ucsc\tassembly\tgenbank\trefseq\nchr1\t1\tCM1.1\tNC_1.1\nchr2\t2\tCM2.1\tNC_2.1\n'
         'chrUn_NW_1v1\tscaffold_1\tJACYVU010000238.1\tNW_1.1\n')


def genome_text(placed=PLACED):
    chromosomes = {name: list(seq(size)) for name, size in SIZES.items()}
    for hairpin, loci in placed.items():
        sequence = mutate(HAIRPINS[hairpin], MISMATCH) if hairpin == 'rno-mir-4' else HAIRPINS[hairpin]
        for seqid, start, end, strand in loci:
            chromosomes[seqid][start - 1:end] = list(sequence if strand == '+' else revcomp(sequence))
    return ''.join('>{} dna:chromosome\n{}\n'.format(name, ''.join(s)) for name, s in chromosomes.items())


def hits_text(placed=PLACED):
    lines = []
    for hairpin, loci in placed.items():
        for seqid, start, end, strand in loci:
            read = HAIRPINS[hairpin] if strand == '+' else revcomp(HAIRPINS[hairpin])
            mismatches = '{}:A>C'.format(MISMATCH) if hairpin == 'rno-mir-4' else ''
            lines.append('\t'.join(['{} {}'.format(hairpin, ACCESSION[hairpin]), strand, seqid, str(start - 1), read,
                                    'I' * len(read), '0', mismatches]))
    return ''.join(line + '\n' for line in lines)


def source_gff(source=SOURCE):
    rows = ['##gff-version 3', '# microRNAs:               miRBase v23.1', '# genome-build-id:         Rnor_6.0']
    for hairpin, (seqid, start, end, strand) in source.items():
        rows.append('\t'.join([seqid, '.', 'miRNA_primary_transcript', str(start), str(end), '.', strand, '.',
                               'ID={0};Alias={0};Name={1}'.format(ACCESSION[hairpin], hairpin)]))
        for mature, parent, m_start, m_end in [(m, *p) for m, p in MATURES.items()] + SHARED:
            if parent == hairpin:
                s, e = (start + m_start - 1, start + m_end - 1) if strand == '+' else (end - m_end + 1, end - m_start + 1)
                rows.append('\t'.join([seqid, '.', 'miRNA', str(s), str(e), '.', strand, '.',
                                       'ID={0};Alias={0};Name={1};Derives_from={2}'.format(
                                           MATURE_ACCESSION[mature], mature, ACCESSION[hairpin])]))
    return '\n'.join(rows) + '\n'


def gff_rows(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if not line.startswith('#'):
            f = line.split('\t')
            rows.append((f[0], f[2], int(f[3]), int(f[4]), f[6], dict(a.split('=', 1) for a in f[8].split(';'))))
    return rows


def write_fixture(tmp):
    """The scenario's files in tmp, the Bowtie hits included."""
    (tmp / 'hairpin.fa').write_text(''.join('>{} {} Rattus norvegicus {} stem-loop\n{}\n'.format(
        name, ACCESSION[name], name, s) for name, s in HAIRPINS.items()))
    matures = {name: HAIRPINS[h][s - 1:e] for name, (h, s, e) in MATURES.items()}
    matures.update({name: mutate(matures[name], offset) for name, offset in DIFFERS.items()})
    (tmp / 'mature.fa').write_text(''.join('>{} {} Rattus norvegicus {}\n{}\n'.format(
        name, MATURE_ACCESSION[name], name, s.replace('T', 'U')) for name, s in matures.items()))
    with gzip.open(tmp / 'chain.gz', 'wt') as fh:
        fh.write(CHAIN)
    (tmp / 'alias.txt').write_text(ALIAS)
    for name, text in (('genome.fa', genome_text()), ('hits.tsv', hits_text()), ('genes.gff3', source_gff())):
        (tmp / name).write_text(text)


def run_place(t):
    return subprocess.run([sys.executable, str(SCRIPT), '--species', 'rno', '--hairpins', str(t / 'hairpin.fa'),
                           '--matures', str(t / 'mature.fa'), '--gff', str(t / 'genes.gff3'), '--hits', str(t / 'hits.tsv'),
                           '--genome', str(t / 'genome.fa'), '--chain', str(t / 'chain.gz'), '--alias', str(t / 'alias.txt'),
                           '--assembly', 'mRatBN7.2', '--release', '23.1', '--output', str(t / 'placed.gff3'),
                           '--record', str(t / 'placed.tsv')], capture_output=True, text=True, timeout=60)


def read_record(t):
    lines = (t / 'placed.tsv').read_text().splitlines()
    header = lines[0].split('\t')
    return {row.split('\t')[0]: dict(zip(header, row.split('\t'))) for row in lines[1:]}


CLASSES = {'rno-mir-1': 'exact', 'rno-mir-2': 'exact', 'rno-mir-3': 'several', 'rno-mir-4': 'mismatch',
           'rno-mir-5': 'not found', 'rno-mir-30b': 'exact', 'rno-mir-7': 'exact'}


class MirbasePlaceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        write_fixture(self.tmp)

    def write(self, genome=None, hits=None, gff=None):
        for name, text in (('genome.fa', genome), ('hits.tsv', hits), ('genes.gff3', gff)):
            if text is not None:
                (self.tmp / name).write_text(text)

    def run_script(self):
        return run_place(self.tmp)

    def record(self):
        return read_record(self.tmp)

    def test_every_class_is_placed_and_recorded(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        record = self.record()
        self.assertEqual({h: r['class'] for h, r in record.items()}, CLASSES)
        self.assertEqual(record['rno-mir-4']['mismatches'], '1')
        # miR-4-3p keeps its GFF offset though its sequence differs there; miR-4-5p covers the locus's mismatch.
        self.assertEqual({h: (r['mature_differs'], r['mature_mismatches']) for h, r in record.items() if h == 'rno-mir-4'
                          or r['mature_differs'] != 'NA' or r['mature_mismatches'] != 'NA'},
                         {'rno-mir-4': ('rno-miR-4-3p', 'rno-miR-4-5p')})
        self.assertEqual(record['rno-mir-4']['mature_mirnas'], '2')
        self.assertIn('at a GFF offset that differs from the mature: 1', result.stdout)
        self.assertEqual({h: r['chain_check'] for h, r in record.items()}, {
            'rno-mir-1': 'agrees', 'rno-mir-2': 'agrees', 'rno-mir-3': 'agrees', 'rno-mir-4': 'agrees',
            'rno-mir-5': 'lifted, hairpin not placed', 'rno-mir-30b': 'no single locus in the GFF3', 'rno-mir-7': 'not lifted'})
        self.assertEqual((record['rno-mir-30b']['mature_mirnas'], record['rno-mir-30b']['mature_positions']), ('2', 'name'))
        self.assertIn('7 hairpins: 4 exact, 1 mismatch, 1 not found, 1 several', result.stdout)

    def test_gff_rows_follow_mirbase_ids_and_lie_on_the_hairpin_sequence(self):
        self.assertEqual(self.run_script().returncode, 0)
        text = (self.tmp / 'placed.gff3').read_text()
        self.assertIn('# microRNAs:               miRBase v23.1\n# genome-build-id:         mRatBN7.2\n# placement:', text)
        rows = gff_rows(self.tmp / 'placed.gff3')
        primary = {(r[5]['ID'], r[0], r[2], r[3], r[4]) for r in rows if r[1] == 'miRNA_primary_transcript'}
        self.assertIn(('MI0000003', '1', 1201, 1270, '+'), primary)
        self.assertIn(('MI0000003_2', '2', 2201, 2270, '+'), primary)
        self.assertNotIn('rno-mir-5', text)
        mir4 = [r for r in rows if r[5]['Name'] == 'rno-mir-4'][0]
        self.assertEqual((mir4[5]['placement'], mir4[5]['mismatches']), ('mismatch', '1'))
        lines = (self.tmp / 'genome.fa').read_text().splitlines()
        genome = {lines[i][1:].split()[0]: lines[i + 1] for i in range(0, len(lines), 2)}
        by_accession = {accession: hairpin for hairpin, accession in ACCESSION.items()}
        in_hairpin = {(m, h): (b, e) for m, (h, b, e) in MATURES.items()}
        in_hairpin.update({(m, h): (b, e) for m, h, b, e in SHARED})
        for seqid, kind, start, end, strand, attrs in rows:
            if kind != 'miRNA':
                continue
            hairpin = by_accession[attrs['Derives_from']]
            m_start, m_end = in_hairpin[attrs['Name'], hairpin]
            on_genome = genome[seqid][start - 1:end]
            expected = mutate(HAIRPINS[hairpin], MISMATCH) if hairpin == 'rno-mir-4' else HAIRPINS[hairpin]
            self.assertEqual(on_genome if strand == '+' else revcomp(on_genome), expected[m_start - 1:m_end], attrs)
            self.assertTrue(any(p[0] == seqid and p[2] <= start and end <= p[3] and p[4] == strand
                                and p[5]['Alias'] == attrs['Derives_from'] for p in rows if p[1] == 'miRNA_primary_transcript'), attrs)
        self.assertEqual(len({r[5]['ID'] for r in rows}), len(rows))
        shared = [(r[5]['ID'], r[0], r[5]['Derives_from']) for r in rows if r[5]['Name'] == 'rno-miR-1-5p']
        self.assertEqual(shared, [('MIMAT0000001', '1', 'MI0000001'), ('MIMAT0000001_1', '2', 'MI0000007')])
        second = [r[5] for r in rows if r[1] == 'miRNA' and r[0] == '2' and r[5]['Name'] == 'rno-miR-3-5p']
        self.assertEqual(second, [{'ID': 'MIMAT0000004_1', 'Alias': 'MIMAT0000004', 'Name': 'rno-miR-3-5p',
                                   'Derives_from': 'MI0000003'}])

    def test_existing_readers_give_the_same_positions_in_the_hairpin(self):
        self.assertEqual(self.run_script().returncode, 0)
        hairpins, matures = read_fasta(self.tmp / 'hairpin.fa', 'rno'), read_fasta(self.tmp / 'mature.fa', 'rno', by_accession=True)
        before, _ = positions('rno', hairpins, matures, *read_gff(self.tmp / 'genes.gff3'))
        after, _ = positions('rno', hairpins, matures, *read_gff(self.tmp / 'placed.gff3'))
        self.assertEqual({h: p for h, p in after.items() if h in before}, {h: p for h, p in before.items() if h in after})
        self.assertEqual(after['rno-mir-30b'], {'rno-miR-30b-5p': (3, 24), 'rno-miR-30b-3p': (45, 66)})
        genes = subprocess.run([sys.executable, str(SCRIPTS / 'mirbase_gff2genes.py'), str(self.tmp / 'placed.gff3')],
                               capture_output=True, text=True, timeout=60)
        if 'No module named' not in genes.stderr:  # pandas is in the workflow's image, not always beside the tests
            self.assertEqual(genes.returncode, 0, genes.stderr)
            self.assertIn('miR-30b-5p\tJACYVU010000238.1\t', genes.stdout)  # the reader drops the species prefix

    def test_a_chain_locus_lifted_elsewhere_is_recorded(self):
        """miRBase's locus lifts to a place without the hairpin (an identical paralog whose own copy diverged, as
        rno-mir-344a-2 on mRatBN7.2): the hairpin stays where its sequence is, and the record says where it lifted."""
        self.write(gff=source_gff(dict(SOURCE, **{'rno-mir-1': ('chr1', 701, 780, '+')})))
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        record = self.record()['rno-mir-1']
        self.assertEqual((record['class'], record['placed'], record['chain_check']), ('exact', '1:501-580+', 'lifted elsewhere'))
        self.assertRegex(record['lifted_locus'], r'^1:601-680\+ \([0-9]+ differences\)$')
        self.assertRegex(self.record()['rno-mir-5']['lifted_locus'], r'^1:2401-2460\+ \([0-9]+ differences\)$')
        self.assertEqual(self.record()['rno-mir-2']['lifted_locus'], 'NA')
        self.assertIn('1 lifted elsewhere', result.stdout)

    def test_a_lifted_locus_holding_the_hairpin_that_bowtie_missed_stops(self):
        # rno-mir-1 is also exact at 1:2601-2680, where miRBase's chr1:2721-2800 lifts, but the hits lack it.
        self.write(genome=genome_text(dict(PLACED, **{'rno-mir-1': [('1', 501, 580, '+'), ('1', 2601, 2680, '+')]})),
                   gff=source_gff(dict(SOURCE, **{'rno-mir-1': ('chr1', 2721, 2800, '+')})))
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('hairpin rno-mir-1: the chain lifts its chr1:2721-2800 (+) locus to 1:2601-2680+ (0 differences), which '
                      'holds the hairpin with no more mismatches than its placed loci (1:501-580 (+)), but Bowtie did not report it',
                      result.stderr)

    def test_a_left_out_mature_whose_gff_row_does_not_fit_stops(self):
        rows = source_gff().splitlines()
        i = [n for n, row in enumerate(rows) if 'Name=rno-miR-4-3p;' in row][0]
        f = rows[i].split('\t'); f[3] = str(int(f[3]) - 1); rows[i] = '\t'.join(f)
        self.write(gff='\n'.join(rows) + '\n')
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('mature miRNA rno-miR-4-3p at its GFF offset 51-73 does not fit hairpin rno-mir-4', result.stderr)

    def test_a_hit_the_genome_does_not_hold_stops(self):
        placed = dict(PLACED, **{'rno-mir-1': [('1', 511, 590, '+')]})
        self.write(hits=hits_text(placed))
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('hairpin rno-mir-1 at 1:511-590 (+): the genome differs at', result.stderr)

    def test_mismatches_other_than_reported_stop(self):
        self.write(hits=hits_text().replace('\t{}:A>C'.format(MISMATCH), '\t9:A>C'))
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('hairpin rno-mir-4 at 1:1801-1880 (-): the genome differs at [7], Bowtie reports [9]', result.stderr)

    def test_a_lifted_name_without_one_genome_sequence_stops(self):
        (self.tmp / 'alias.txt').write_text(ALIAS.replace('chr2\t2\t', 'chr2\tII\t'))
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('UCSC sequence chr2 maps to 0 genome sequences through the alias table: none', result.stderr)

    def test_a_named_mature_twice_in_a_hairpin_without_rows_stops(self):
        hairpin = HAIRPINS['rno-mir-30b']
        doubled = hairpin[:45] + hairpin[2:24] + hairpin[67:]
        text = (self.tmp / 'hairpin.fa').read_text().replace(hairpin, doubled)
        (self.tmp / 'hairpin.fa').write_text(text)
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('mature miRNA rno-miR-30b-5p occurs 2 times in hairpin rno-mir-30b, which has no GFF rows', result.stderr)


@unittest.skipUnless(shutil.which('bowtie') and shutil.which('bowtie-build'), 'Bowtie 1 is not installed')
class BowtieTest(unittest.TestCase):
    """The rule's Bowtie 1 call on the scenario's genome finds exactly the scenario's loci, in their best class, with the
    mismatch offset from the hairpin's 5' end on the minus strand; the script places from that output alone."""
    def test_bowtie_output_gives_the_scenario(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp)
        write_fixture(tmp)
        subprocess.run(['bowtie-build', '-q', str(tmp / 'genome.fa'), str(tmp / 'genome')], check=True)
        out = subprocess.run(['bowtie', '-f', '-v', '2', '-a', '--best', '--strata', str(tmp / 'genome'), str(tmp / 'hairpin.fa')],
                             check=True, capture_output=True, text=True).stdout
        (tmp / 'hits.tsv').write_text(out)
        from mirbase_place import best_loci, read_hits
        hits = read_hits(str(tmp / 'hits.tsv'))
        self.assertEqual({h: [locus for locus, _ in best_loci(loci)] for h, loci in hits.items()},
                         {h: sorted(loci) for h, loci in PLACED.items()})
        self.assertEqual([sorted(m) for _, m in best_loci(hits['rno-mir-4'])], [[MISMATCH]])
        result = run_place(tmp)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual({h: r['class'] for h, r in read_record(tmp).items()}, CLASSES)


if __name__ == '__main__':
    unittest.main()
