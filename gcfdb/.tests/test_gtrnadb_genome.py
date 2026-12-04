"""gtrnadb_genome.py and gtrnadb.db (#585): GtRNAdb's high-confidence tRNA genes put on a genome through UCSC's alias
table and checked base by base; an assembly without a GtRNAdb set stops the request."""
from pathlib import Path
import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'gcfdb' / 'scripts' / 'gtrnadb_genome.py'
RNG = random.Random(585)


def seq(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def revcomp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def mutate(s, i):
    return s[:i] + {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[i]] + s[i + 1:]


# The genome (Ensembl names, file order) and UCSC's alias table in hg38's layout (every column names one sequence).
GENOME = {'1': seq(1000), '2': seq(800), 'KI270713.1': seq(400), 'MT': seq(300)}
ALIAS = ['# sequenceName\talias names\tUCSC database: hg38', 'chr1\t1\tCM000663.2\tNC_000001.11', 'chr2\t2\tCM000664.2',
         'chr1_KI270713v1_random\tHSCHR1_CTG8_UNLOCALIZED\tKI270713.1', 'chrM\tJ01415.2\tMT']
UCSC = {'chr1': '1', 'chr2': '2', 'chr1_KI270713v1_random': 'KI270713.1'}
# High-confidence genes: name: (UCSC sequence, start (1-based), end, strand, BED blocks as (offset, size)); the
# minus-strand tRNA-Tyr has a 20-nt intron.
GENES = {'tRNA-Ala-AGC-1-1': ('chr1', 101, 172, '+', [(0, 72)]),
         'tRNA-Tyr-GTA-1-1': ('chr2', 201, 292, '-', [(0, 35), (55, 37)]),
         'tRNA-Glu-TTC-2-1': ('chr1_KI270713v1_random', 51, 122, '+', [(0, 72)]),
         'tRNA-Gly-GCC-1-1': ('chr1', 701, 771, '-', [(0, 71)])}
OTHERS = [('chr2', 500, 580, 'tRX-Ser-NNN-1-1', '+'), ('chr1', 300, 372, 'tRNA-Und-NNN-1-1', '-')]
ORDER = ['tRNA-Ala-AGC-1-1', 'tRNA-Gly-GCC-1-1', 'tRNA-Tyr-GTA-1-1', 'tRNA-Glu-TTC-2-1']  # genome order


def gene_sequence(genome, name):
    chrom, start, end, strand, _ = GENES[name]
    piece = genome[UCSC[chrom]][start - 1:end]
    return piece if strand == '+' else revcomp(piece)


def mature_sequence(genome, name):
    chrom, start, _, strand, blocks = GENES[name]
    piece = ''.join(genome[UCSC[chrom]][start - 1 + o:start - 1 + o + z] for o, z in blocks)
    return piece if strand == '+' else revcomp(piece)


def bed_row(name):
    chrom, start, end, strand, blocks = GENES[name]
    return [chrom, str(start - 1), str(end), name, '1000', strand, str(start - 1), str(end), '0', str(len(blocks)),
            ','.join(str(z) for _, z in blocks) + ',', ','.join(str(o) for o, _ in blocks) + ',']


def header(name, mature=False):
    chrom, start, end, strand, _ = GENES[name]
    amino, codon = name.split('-')[1:3]
    return '>Homo_sapiens_{} (tRNAscan-SE ID: {}.trna1) {} ({}) {} bp {}Sc: 70.1 {}:{}-{} ({})'.format(
        name, chrom, amino, codon, end - start + 1, 'mature sequence ' if mature else '', chrom, start, end, strand)


def write_fixture(folder, genome=None, genes=None, mature=None, bed=None, alias=None, gz=False):
    """The set's files, sources.tsv and the genome in `folder`; returns the script's arguments."""
    genome = genome or GENOME
    genes = genes if genes is not None else {n: (header(n), gene_sequence(GENOME, n)) for n in GENES}
    mature = mature if mature is not None else {
        n: (header(n, mature=True), mature_sequence(GENOME, n).replace('T', 'U')) for n in GENES}
    bed = bed if bed is not None else [bed_row(n) for n in GENES] + [
        [c, str(s - 1), str(e), n, '0', st, str(s - 1), str(e), '0', '1', '{},'.format(e - s + 1), '0,']
        for c, s, e, n, st in OTHERS]
    folder = Path(folder)
    (folder / 'genes.fa').write_text(''.join('{}\n{}\n'.format(h, s) for h, s in genes.values()))
    (folder / 'mature.fa').write_text(''.join('{}\n{}\n'.format(h, s) for h, s in mature.values()))
    (folder / 'set.bed').write_text(''.join('\t'.join(row) + '\n' for row in bed))
    (folder / 'alias.txt').write_text('\n'.join(alias or ALIAS) + '\n')
    (folder / 'sources.tsv').write_text('source\tfile\turl\tsha256\tretrieved\n'
                                        'archive\thg38-tRNAs.tar.gz\thttps://example.org/a.tar.gz\taaaa\t2026-12-05T00:00:00Z\n'
                                        'alias\thg38.chromAlias.txt\thttps://example.org/alias.txt\tbbbb\t2026-12-05T00:00:00Z\n')
    text = ''.join('>{} dna:chromosome\n{}\n'.format(n, '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)))
                   for n, s in genome.items())
    path = folder / ('genome.fa.gz' if gz else 'genome.fa')
    if gz:
        with gzip.open(path, 'wt') as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return ['--set', 'hg38', '--genes', str(folder / 'genes.fa'), '--mature', str(folder / 'mature.fa'),
            '--bed', str(folder / 'set.bed'), '--alias', str(folder / 'alias.txt'), '--sources', str(folder / 'sources.tsv'),
            '--genome', str(path), '--out-bed', str(folder / 'out.bed'), '--out-mature', str(folder / 'out.fa'),
            '--record', str(folder / 'record.tsv')]


def run(args):
    return subprocess.run([sys.executable, str(SCRIPT)] + args, capture_output=True, text=True)


class GtrnadbGenomeTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def stops(self, message, **fixture):
        result = run(write_fixture(self.tmp, **fixture))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(message, result.stderr)
        self.assertFalse((self.tmp / 'out.bed').exists())

    def test_genes_on_the_genome_names_in_genome_order(self):
        for gz in (False, True):
            result = run(write_fixture(self.tmp, gz=gz))
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = [line.split('\t') for line in (self.tmp / 'out.bed').read_text().splitlines()]
            self.assertEqual([r[3] for r in rows], ORDER)
            self.assertEqual([r[0] for r in rows], ['1', '1', '2', 'KI270713.1'])
            self.assertEqual(rows[2][1:], bed_row('tRNA-Tyr-GTA-1-1')[1:])
            mature = (self.tmp / 'out.fa').read_text().split('\n')
            self.assertEqual(mature[0::2][:4], ['>' + n for n in ORDER])
            self.assertEqual(mature[1::2][:4], [mature_sequence(GENOME, n) for n in ORDER])
            record = dict(line.split('\t') for line in (self.tmp / 'record.tsv').read_text().splitlines()[1:])
            self.assertEqual({k: record[k] for k in ('set', 'genes', 'genes_with_introns', 'genome_sequences',
                                                     'bed_rows_left_out', 'archive_sha256', 'alias_url')},
                             {'set': 'hg38', 'genes': '4', 'genes_with_introns': '1', 'genome_sequences': '3',
                              'bed_rows_left_out': '2', 'archive_sha256': 'aaaa', 'alias_url': 'https://example.org/alias.txt'})

    def test_a_gene_that_differs_from_the_genome_stops(self):
        chrom, start, *_ = GENES['tRNA-Tyr-GTA-1-1']
        genome = dict(GENOME, **{UCSC[chrom]: mutate(GENOME[UCSC[chrom]], start + 40)})  # inside the intron
        self.stops('1 of 4 GtRNAdb tRNA genes differ from the genome (another assembly?): tRNA-Tyr-GTA-1-1\n',
                   genome=genome)

    def test_a_mature_sequence_that_differs_from_the_genes_blocks_stops(self):
        mature = {n: (header(n, mature=True), mature_sequence(GENOME, n)) for n in GENES}
        mature['tRNA-Tyr-GTA-1-1'] = (header('tRNA-Tyr-GTA-1-1', mature=True), gene_sequence(GENOME, 'tRNA-Tyr-GTA-1-1'))
        self.stops('the mature sequences of 1 of 4 genes differ from the genome over their BED blocks: tRNA-Tyr-GTA-1-1', mature=mature)

    def test_a_ucsc_sequence_the_genome_lacks_stops(self):
        self.stops('the genome has no sequence for 1 UCSC sequences with tRNA genes', alias=ALIAS[:2] + ALIAS[3:])

    def test_a_ucsc_sequence_with_two_genome_names_stops(self):
        alias = [row if not row.startswith('chr2\t') else row + '\tX2' for row in ALIAS]
        self.stops('chr2: 2, X2', alias=alias, genome=dict(GENOME, X2=GENOME['2']))

    def test_a_name_in_two_alias_rows_stops(self):
        alias = ALIAS + ['chr2_random\tCM000663.2']  # CM000663.2 also names chr1
        self.stops('alias.txt: 1 names are in several rows: CM000663.2', alias=alias)

    def test_bed_blocks_must_tile_the_gene(self):
        rows = [bed_row(n) for n in GENES]
        rows[1][10] = '35,38,'  # tRNA-Tyr's last block runs one base past the gene's end
        self.stops('BED row of tRNA-Tyr-GTA-1-1: blocks [(200, 235), (255, 293)] do not tile 200-292 in order', bed=rows)

    def test_an_unexpected_header_stops(self):
        genes = {n: (header(n), gene_sequence(GENOME, n)) for n in GENES}
        genes['tRNA-Ala-AGC-1-1'] = ('>Homo_sapiens_tRNA-Ala-AGC-1-1 Ala (AGC) 72 bp', genes['tRNA-Ala-AGC-1-1'][1])
        self.stops('unexpected header >Homo_sapiens_tRNA-Ala-AGC-1-1 Ala (AGC) 72 bp', genes=genes)

    def test_bed_rows_must_match_the_headers(self):
        moved = [bed_row(n) for n in GENES]
        moved[0][1:3] = ['101', '173']
        self.stops('1 genes have other coordinates than in their FASTA headers: tRNA-Ala-AGC-1-1', bed=moved)
        self.stops('1 high-confidence genes have no row: tRNA-Glu-TTC-2-1',
                   bed=[bed_row(n) for n in GENES if n != 'tRNA-Glu-TTC-2-1'])

    def test_mature_and_gene_files_name_the_same_trnas(self):
        mature = {n: (header(n, mature=True), mature_sequence(GENOME, n)) for n in GENES if n != 'tRNA-Gly-GCC-1-1'}
        self.stops('name different tRNAs: tRNA-Gly-GCC-1-1', mature=mature)


SNAKEFILE = """
from os.path import join
EXT_DIR = 'ext'
REF_DIR = join('ext', 'ensembl', 'release-116', 'species', {assembly!r})
DB_CONF = {{'assembly': {assembly!r}}}
config.setdefault('docker', {{}})['default'] = 'python'
def src_gcf(path):
    return join({gcfdb!r}, path)
include: {module!r}
"""


@unittest.skipUnless(Path(sys.executable).with_name('snakemake').exists(), 'needs Snakemake beside the Python')
class GtrnadbModuleTest(unittest.TestCase):
    """The module alone, with the globals a workflow's gcfdb gives it."""

    def plan(self, assembly):
        with tempfile.TemporaryDirectory() as tmp:
            genome = Path(tmp, 'ext', 'ensembl', 'release-116', 'species', assembly, 'fasta', 'genome.fa')
            genome.parent.mkdir(parents=True)
            genome.write_text('>1\nACGT\n')  # the module has no rule for the genome
            Path(tmp, 'Snakefile').write_text(SNAKEFILE.format(assembly=assembly, gcfdb=str(ROOT / 'gcfdb'),
                                                               module=str(ROOT / 'gcfdb' / 'gtrnadb.db')))
            env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
            env.update(TMPDIR=tmp, XDG_CACHE_HOME=str(Path(tmp, '.cache')))
            result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-n', '-p', '--cores', '1',
                                     'gtrnadb_all'], cwd=tmp, env=env, capture_output=True, text=True, timeout=120)
            return result.returncode, result.stdout + result.stderr

    def test_the_set_follows_the_genome_assembly(self):
        for assembly, directory, name in (('GRCh38', 'Hsapi38', 'hg38'), ('Rnor_6.0', 'Rnorv6', 'rn6')):
            returncode, output = self.plan(assembly)
            self.assertEqual(returncode, 0, output)
            self.assertIn('https://gtrnadb.ucsc.edu/GtRNAdb2/genomes/eukaryota/{}/{}-tRNAs.tar.gz'.format(directory, name), output)
            self.assertIn('https://hgdownload.soe.ucsc.edu/goldenPath/{0}/bigZips/{0}.chromAlias.txt'.format(name), output)
            self.assertIn('ext/ensembl/release-116/species/{}/anno/gtrnadb-{}/trna_genes.bed'.format(assembly, name), output)

    def test_an_assembly_without_a_set_stops(self):
        returncode, output = self.plan('GRCr8')
        self.assertNotEqual(returncode, 0)
        self.assertIn("GtRNAdb has no tRNA set for genome assembly 'GRCr8'", output)


if __name__ == '__main__':
    unittest.main()
