"""UNITAS reads per RNA class, ncRNA feature and tRNA fragment (#555; smallrna/rules/quant/scripts/unitas_ncrna.py):
class precedence, the #554 sharing, the mitochondrial flank rule, the 45S rDNA unit, the outputs and the checks against
UNITAS's summary. Synthetic UNITAS-style files only; the gene IDs are made up."""
import csv
import re
import subprocess
import sys

import pytest

import unitas_fixture
from unitas_fixture import SCRIPTS

import unitas_ncrna  # noqa: E402  (SCRIPTS is on sys.path through unitas_fixture)

SCRIPT = SCRIPTS / 'unitas_ncrna.py'
CLASSES = SCRIPTS.parent / 'rna_classes.tsv'
G = 'ENSMUSG000000900'  # synthetic gene IDs: G + two digits
NCRNA = ('>Mt_tRNA|mt-Ta-{0}01.1\nACGT\n>Mt_tRNA|tRF-1_mt-Tn\nACGT\n>Mt_tRNA|tRNA-leader_[2]_mt-Tv\nACGT\n'
         '>Mt_tRNA|mt-Tv-{0}02.1\nACGT\n>tRNA|tRNA-Gly-GCC-1-1\nACGT\n>lncRNA|Lnc1-{0}04.1\nACGT\n').format(G)

# (read, {sample: count}, labels). Expected shares are worked out in EXPECTED.
READS = [
    ('A', {'S1': 4, 'S2': 2}, ['snoRNA|ENSMUST00000090010.1-{}05.1 (1-20)'.format(G), 'lncRNA|Lnc1-{}04.1 (5-24)'.format(G)]),  # snoRNA wins
    ('B', {'S1': 2}, ['snoRNA|ENSMUST00000090010.1-{}05.1 (3-22)'.format(G), 'snRNA|Rnu1-{}06.1 (1-20)'.format(G)]),  # one level: 6 : 3
    ('C', {'S2': 3}, ['snRNA|Rnu1-{}06.1 (2-21)'.format(G)]),
    ('D', {'S1': 3}, ['lncRNA|Lnc1-{}04.1 (1-20)'.format(G), 'lncRNA|Lnc1-{}04.1_(2) (1-20)'.format(G)]),  # two transcripts, one gene
    ('E', {'S1': 2, 'S2': 4}, ['protein_coding|Gene1 (1-20)', 'protein_coding|Gene2 (1-20)', 'retained_intron|Gene2 (5-24)']),  # 1/2 each
    ('F', {'S1': 1}, ['lncRNA|Rny1-ENSMUSG00000138036.1 (1-20)', 'lncRNA|Lnc2-{}07.1 (1-20)'.format(G)]),  # Y RNA: misc ncRNA
    ('G', {'S1': 5}, ['tRF-1 from mt-Tn (1-20)', 'misc-tRF from mt-Ta-{}01.1 (6-25)'.format(G)]),  # mt flank gives way
    ('H', {'S1': 2}, ['tRF-leader from mt-Tv (21-40)', 'Mt_rRNA|mt-Rnr2-{}03.1 (1-20)'.format(G)]),  # to mt rRNA as well
    ('I', {'S1': 1}, ['tRF-1 from mt-Tv (1-20)']),  # an mt flank alone stays tRNA, with the dump's gene ID
    ('J', {'S1': 2}, ['tRF-1 from tRNA-Gly-GCC-1-1 (1-20)', 'lncRNA|Lnc1-{}04.1 (30-49)'.format(G)]),  # nuclear flank: tRNA
    ('K', {'S1': 4}, ['rRNA|SSU:AB000001.1.1800 (100-119)', 'rRNA|45S_pre-rRNA-NR_000001.1 (4100-4119)',
                      'rRNA|Rn18s-{}09.1 (100-119)'.format(G)]),  # one 45S rDNA unit
    ('K5', {'S1': 1}, ['rRNA|n-R5s1-{}08.1 (1-20)'.format(G)]),  # 5S keeps its gene
    ('L', {'S1': 6, 'S2': 2}, ['5p-tR-half from tRNA-Gly-GCC-1-1 (1-33)', '5p-tR-half from tRNA-Gly-GCC-1-2 (1-33)']),
    ('M', {'S1': 5, 'S2': 1}, ['let-7z-5p']),
    ('P', {'S1': 3}, ['piR-cluster:Mmus_0001_1:100..9000']),
    ('N', {'S1': 4, 'S2': 1}, []),
]
SUMMARIES = {'S1': ([('miRNA', 5), ('lncRNA', 33), ('no annotation', 7)], 3),
             'S2': ([('miRNA', 1), ('snoRNA', 11), ('no annotation', 1)], 0)}
EXPECTED = {
    'S1': {'snoRNA|{}05'.format(G): 4 + 2 * 6 / 9, 'snRNA|{}06'.format(G): 2 * 3 / 9, 'lncRNA|{}04'.format(G): 3,
           'mRNA|Gene1': 1, 'mRNA|Gene2': 1, 'misc ncRNA|ENSMUSG00000138036': 1, 'tRNA|{}01'.format(G): 5,
           'rRNA|{}03'.format(G): 2, 'tRNA|{}02'.format(G): 1, 'tRNA|tRNA-Gly-GCC-1-1': 2 + 3, 'tRNA|tRNA-Gly-GCC-1-2': 3,
           'rRNA|45S rDNA': 4, 'rRNA|{}08'.format(G): 1},
    'S2': {'snoRNA|{}05'.format(G): 2, 'snRNA|{}06'.format(G): 3, 'mRNA|Gene1': 2, 'mRNA|Gene2': 2,
           'tRNA|tRNA-Gly-GCC-1-1': 1, 'tRNA|tRNA-Gly-GCC-1-2': 1},
}


def write_project(base, reads=READS, summaries=SUMMARIES, samples=('S1', 'S2'), skip_dust=True):
    """UNITAS's files per sample, as it writes them with -skip_dust (#696, #724): a read without labels has no matrix row,
    and the no-annotation file lists it and the piRNA-cluster reads (the reads without annotation before that search).
    With skip_dust False, as with DUST on: every read has a matrix row."""
    dump = base / 'dump'
    unitas_fixture.write_dump(dump)
    (dump / 'ncRNA.fas').write_text(NCRNA)
    for sample in samples:
        folder = base / 'quant' / sample
        (folder / 'fasta').mkdir(parents=True)
        lines = ['sequence\treads\tannotation(s)']
        lines += ['\t'.join([read, repr(float(counts[sample]))] + labels) + '\t' for read, counts, labels in reads
                  if sample in counts and (labels or not skip_dust)]
        (folder / 'unitas.full_annotation_matrix.txt').write_text('\n'.join(lines) + '\n')
        (folder / 'fasta' / 'unitas.no-annotation.fas').write_text(''.join(
            '>{:g}\n{}\n'.format(counts[sample], read) for read, counts, labels in reads
            if sample in counts and all(label.startswith('piR-cluster:') for label in labels)))
        top, pirna = summaries[sample]
        text = ''.join('{}\t{}\n'.format(name, count) + ('   mapped to piRNA producing loci\t{}\n'.format(pirna) if name == 'no annotation' else '')
                       for name, count in top)
        (folder / 'unitas.annotation_summary.txt').write_text(text)
    return dump


def args(base, samples=('S1', 'S2'), summaries=None, no_annotation=None):
    out = base / 'out'
    out.mkdir(exist_ok=True)
    return (['--dump', str(base / 'dump'), '--organism', 'mus_musculus', '--classes', str(CLASSES),
             '--annotation-matrices'] + [str(base / 'quant' / s / 'unitas.full_annotation_matrix.txt') for s in samples] +
            ['--summaries'] + [str(base / 'quant' / s / 'unitas.annotation_summary.txt') for s in (summaries or samples)] +
            ['--no-annotation'] + [str(base / 'quant' / s / 'fasta' / 'unitas.no-annotation.fas') for s in (no_annotation or samples)] +
            ['--features', str(out / 'features.tsv'), '--counts', str(out / 'counts.tsv'), '--trf', str(out / 'trf.tsv'),
             '--totals', str(out / 'totals.tsv'), '--lengths', str(out / 'lengths.tsv')])


def table(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


@pytest.fixture(scope='module')
def project(tmp_path_factory):
    base = tmp_path_factory.mktemp('ncrna')
    write_project(base)
    subprocess.run([sys.executable, str(SCRIPT)] + args(base), check=True)  # as the rule calls it
    return base / 'out'


def test_counts(project):
    counts = {}
    for row in table(project / 'counts.tsv'):
        counts.setdefault(row['sample'], {})[row['feature_id']] = float(row['count'])
    assert counts.keys() == EXPECTED.keys()
    for sample, expected in EXPECTED.items():
        assert counts[sample] == pytest.approx(expected, rel=1e-12)


def test_features(project):
    rows = table(project / 'features.tsv')
    assert [r['feature_id'] for r in rows] == [
        'tRNA|{}01'.format(G), 'tRNA|{}02'.format(G), 'tRNA|tRNA-Gly-GCC-1-1', 'tRNA|tRNA-Gly-GCC-1-2',
        'rRNA|45S rDNA', 'rRNA|{}03'.format(G), 'rRNA|{}08'.format(G), 'misc ncRNA|ENSMUSG00000138036',
        'snRNA|{}06'.format(G), 'snoRNA|{}05'.format(G), 'mRNA|Gene1', 'mRNA|Gene2', 'lncRNA|{}04'.format(G)]
    by_id = {r['feature_id']: r for r in rows}
    assert by_id['tRNA|{}02'.format(G)] == {'feature_id': 'tRNA|{}02'.format(G), 'class': 'tRNA', 'compartment': 'mitochondrial',
                                           'gene_id': G + '02', 'name': 'mt-Tv'}
    assert by_id['rRNA|{}03'.format(G)]['compartment'] == 'mitochondrial'
    assert by_id['rRNA|45S rDNA'] == {'feature_id': 'rRNA|45S rDNA', 'class': 'rRNA', 'compartment': 'nuclear', 'gene_id': '',
                                      'name': '45S rDNA'}
    assert by_id['snoRNA|{}05'.format(G)]['name'] == ''  # a transcript ID is no gene name
    assert by_id['lncRNA|{}04'.format(G)]['name'] == 'Lnc1'
    assert by_id['misc ncRNA|ENSMUSG00000138036']['name'] == 'Rny1'
    assert by_id['mRNA|Gene2']['gene_id'] == ''


def test_trf(project):
    rows = {(r['sample'], r['feature_id'], r['fragment_type']): (float(r['count']), float(r['absolute']))
            for r in table(project / 'trf.tsv')}
    assert rows == {('S1', 'tRNA|{}01'.format(G), 'misc-tRF'): (5, 5), ('S1', 'tRNA|{}02'.format(G), 'tRF-1'): (1, 1),
                    ('S1', 'tRNA|tRNA-Gly-GCC-1-1', '5p-tR-half'): (3, 6), ('S1', 'tRNA|tRNA-Gly-GCC-1-1', 'tRF-1'): (2, 2),
                    ('S1', 'tRNA|tRNA-Gly-GCC-1-2', '5p-tR-half'): (3, 6),
                    ('S2', 'tRNA|tRNA-Gly-GCC-1-1', '5p-tR-half'): (1, 2), ('S2', 'tRNA|tRNA-Gly-GCC-1-2', '5p-tR-half'): (1, 2)}


def test_totals(project):
    rows = table(project / 'totals.tsv')
    layout = [('miRNA', ''), ('tRNA', 'nuclear'), ('tRNA', 'mitochondrial'), ('rRNA', 'nuclear'), ('rRNA', 'mitochondrial'),
              ('misc ncRNA', 'nuclear'), ('snRNA', 'nuclear'), ('snoRNA', 'nuclear'), ('mRNA', 'nuclear'), ('lncRNA', 'nuclear'),
              ('no annotation', 'piRNA cluster'), ('no annotation', 'unannotated')]
    for sample in ('S1', 'S2'):
        assert [(r['class'], r['part']) for r in rows if r['sample'] == sample] == layout
    totals = {(r['sample'], r['class'], r['part']): float(r['count']) for r in rows}
    assert totals[('S1', 'tRNA', 'nuclear')] == 8 and totals[('S1', 'tRNA', 'mitochondrial')] == 6
    assert totals[('S1', 'snoRNA', 'nuclear')] == pytest.approx(4 + 12 / 9)
    assert totals[('S1', 'no annotation', 'piRNA cluster')] == 3 and totals[('S1', 'no annotation', 'unannotated')] == 4
    assert totals[('S2', 'lncRNA', 'nuclear')] == 0 and totals[('S2', 'miRNA', '')] == 1
    for sample, (top, _) in SUMMARIES.items():
        assert sum(c for (s, _, _), c in totals.items() if s == sample) == pytest.approx(sum(c for _, c in top))


def lengths_of(path):
    """{(sample, kind, row): {length: reads}} of a --lengths table, its header checked."""
    out = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        assert reader.fieldnames == unitas_ncrna.LENGTH_COLUMNS
        for row in reader:
            out.setdefault((row['sample'], row['kind'], row['row']), {})[int(row['length'])] = float(row['reads'])
    return out


def assert_lengths_add_up(lengths, totals):
    """Each class row's lengths add up to its totals row, every row of the totals for every sample (#666)."""
    for row in totals:
        key = (row['sample'], 'class', unitas_ncrna.class_id(row['class'], row['part']))
        assert sum(lengths.get(key, {}).values()) == pytest.approx(float(row['count']), rel=1e-12, abs=1e-9), key
    assert {k for k in lengths if k[1] == 'class'} <= {(r['sample'], 'class', unitas_ncrna.class_id(r['class'], r['part'])) for r in totals}


def test_lengths_add_up_to_the_totals(project):
    """The fixture's shared reads, mitochondrial flanks, rDNA, tRNA fragments, piRNA-cluster and unannotated reads:
    by length, every class row adds up to totals.tsv (#666)."""
    lengths = lengths_of(project / 'lengths.tsv')
    assert_lengths_add_up(lengths, table(project / 'totals.tsv'))
    assert lengths[('S1', 'class', 'rRNA|nuclear')] == {1: 4, 2: 1}
    assert lengths[('S1', 'family', 'Y_RNA')] == {1: 1}  # Rny1, filed under lncRNA in Ensembl: Y RNA by its gene ID
    assert not any(k[0] == 'S2' and k[1] == 'family' for k in lengths)


def test_lengths_by_class_and_family(tmp_path):
    """Reads of real lengths: a shared read adds its shares at its length (evidence over both samples: snoRNA 7 reads
    alone, snRNA 3), each part of no annotation by length, and the misc ncRNA features by family
    (rna_families.family: Y RNA by gene ID, 7SK and 7SL by name, the rest other), adding up to the class at each length."""
    seq = lambda n, base: (base * n)[:n]  # noqa: E731
    reads = [(seq(21, 'ACGT'), {'S1': 6, 'S2': 1}, ['snoRNA|ENSMUST00000090010.1-{}05.1 (1-20)'.format(G)]),
             (seq(22, 'ACGT'), {'S1': 3}, ['snRNA|Rnu1-{}06.1 (1-20)'.format(G)]),
             (seq(20, 'ACGT'), {'S1': 3, 'S2': 3}, ['snoRNA|ENSMUST00000090010.1-{}05.1 (3-22)'.format(G), 'snRNA|Rnu1-{}06.1 (1-20)'.format(G)]),
             (seq(30, 'ACGT'), {'S1': 2}, ['lncRNA|Rny1-ENSMUSG00000138036.1 (1-20)']),
             (seq(31, 'ACGT'), {'S1': 4}, ['misc_RNA|Rn7sk-{}11.1 (1-20)'.format(G)]),
             (seq(32, 'ACGT'), {'S1': 5}, ['misc_RNA|Rn7sl1-{}12.1 (1-20)'.format(G)]),
             (seq(33, 'ACGT'), {'S1': 1}, ['vault_RNA|Vaultrc5-{}13.1 (1-20)'.format(G)]),
             (seq(23, 'ACGT'), {'S1': 7}, ['let-7z-5p']),
             (seq(25, 'ACGT'), {'S1': 2}, []),
             (seq(26, 'ACGT'), {'S1': 1}, ['piR-cluster:Mmus_0001_1:100..9000'])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('miRNA', 7), ('ncRNA', 24), ('no annotation', 3)], 1),
                                                    'S2': ([('snoRNA', 4)], 0)})
    unitas_ncrna.main(args(tmp_path))
    out = tmp_path / 'out'
    lengths = lengths_of(out / 'lengths.tsv')
    assert_lengths_add_up(lengths, table(out / 'totals.tsv'))
    expected = {('S1', 'class', 'miRNA'): {23: 7}, ('S1', 'class', 'snoRNA|nuclear'): {20: 2.1, 21: 6},
                ('S1', 'class', 'snRNA|nuclear'): {20: 0.9, 22: 3}, ('S1', 'class', 'misc ncRNA|nuclear'): {30: 2, 31: 4, 32: 5, 33: 1},
                ('S1', 'class', 'no annotation|piRNA cluster'): {26: 1}, ('S1', 'class', 'no annotation|unannotated'): {25: 2},
                ('S1', 'family', 'Y_RNA'): {30: 2}, ('S1', 'family', '7SK'): {31: 4}, ('S1', 'family', '7SL'): {32: 5},
                ('S1', 'family', 'other'): {33: 1},
                ('S2', 'class', 'snoRNA|nuclear'): {20: 2.1, 21: 1}, ('S2', 'class', 'snRNA|nuclear'): {20: 0.9}}
    assert lengths.keys() == expected.keys()
    for key, values in expected.items():
        assert lengths[key] == pytest.approx(values, rel=1e-12), key
    rows = (out / 'lengths.tsv').read_text().splitlines()
    assert [r.split('\t')[:3] for r in rows[1:4]] == [['S1', 'class', 'miRNA'], ['S1', 'class', 'misc ncRNA|nuclear'], ['S1', 'class', 'misc ncRNA|nuclear']]
    assert rows[-2:] == ['S2\tclass\tsnoRNA|nuclear\t20\t' + unitas_ncrna.plain(3 * (7 / 10)), 'S2\tclass\tsnoRNA|nuclear\t21\t1.0']


def test_native_spikein_and_contaminant_lengths(tmp_path):
    """UNITAS's own spike-ins and contaminants (#574) by length, a read on both split evenly at its length."""
    sets = spikein_sets(tmp_path)
    label = unitas_labels(sets)
    reads = [('A' * 22, {'S1': 2}, ['{} (1-20)'.format(label['ERCC-00002'])]),
             ('C' * 24, {'S1': 2}, ['Contaminant|UniVec-0001 (1-20)', '{} (1-20)'.format(label['ERCC-00003'])])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('Spikein', 3), ('Contaminant', 1)], 0)}, samples=('S1',))
    out = tmp_path / 'out'
    unitas_ncrna.main(args(tmp_path, samples=('S1',)) + ['--spikein-sets'] + [str(p) for p in sets] + ['--spikeins', str(out / 'spikeins.tsv')])
    lengths = lengths_of(out / 'lengths.tsv')
    assert lengths == {('S1', 'class', 'spike-in'): {22: 2, 24: 1}, ('S1', 'class', 'contaminant'): {24: 1}}


@pytest.mark.parametrize('lengths, families, message', [
    ({('snRNA', 'nuclear'): {20: 2.0}, ('misc ncRNA', 'nuclear'): {21: 1.0}}, {'Y_RNA': {21: 1.0}},
     'snRNA|nuclear reads by length add up to 2.0, its total is 3.0'),
    ({('snRNA', 'nuclear'): {20: 3}, ('misc ncRNA', 'nuclear'): {21: 1}}, {'Y_RNA': {22: 1}}, 'families have 0.0 reads of length 21'),
    ({('snRNA', 'nuclear'): {20: 3}, ('misc ncRNA', 'nuclear'): {21: 1}}, {'Vault': {21: 1}}, "families ['Vault'] are not"),
    ({('snRNA', 'nuclear'): {20: 3}, ('rRNA', 'nuclear'): {20: 1}}, {}, 'rows the totals lack: rRNA|nuclear')])
def test_length_rows_stop_unless_they_add_up(lengths, families, message):
    totals = {('snRNA', 'nuclear'): 3.0, ('misc ncRNA', 'nuclear'): 1.0}
    rows = [('snRNA', 'nuclear'), ('misc ncRNA', 'nuclear')]
    with pytest.raises(ValueError, match=re.escape(message)):
        unitas_ncrna.length_rows('S1', rows, lengths, families, totals)


@pytest.mark.parametrize('value, text', [(3.0, '3.0'), (1e-05, '0.00001'), (1e16, '10000000000000000.0'), (2 / 3, '0.6666666666666666')])
def test_plain(value, text):
    assert unitas_ncrna.plain(value) == text


def run(base, *extra, **kw):
    with pytest.raises(SystemExit) as stop:
        unitas_ncrna.main(args(base, **kw) + list(extra))
    return str(stop.value)


@pytest.mark.parametrize('labels, message', [
    (['phasiRNA'], "label 'phasiRNA' is none of the forms"),
    (['let-7z-5p', 'snRNA|Rnu1-{}06.1 (1-20)'.format(G)], 'labels of more than one kind'),
    (['low_complexity'], "label 'low_complexity' is none of the forms"),
    (['lncRNA|two words (1-20)'], "reference name 'two words' does not parse"),
    (['novel_biotype|Gene3 (1-20)'], "'novel_biotype' has no row"),
    (['tRF-1 from  (1-20)'], 'no tRNA name'),
    (['tRNA|tRNA-Gly-GCC-1-1 (1-20)'], 'a tRNA record outside the tRNA fragment labels'),
    (['mature_miRNA|Mir1-{}10.1 (1-20)'.format(G)], 'biotype mature_miRNA is miRNA'),
    (['snRNA|Rnu1-{}06.1'.format(G)], 'none of the forms'),  # no position
])
def test_stops_on_a_label(tmp_path, labels, message):
    write_project(tmp_path, reads=[('X', {'S1': 1}, labels)], summaries={'S1': ([('x', 1)], 0)}, samples=('S1',))
    assert message in run(tmp_path, samples=('S1',))


def test_stops_on_a_summary_that_differs(tmp_path):
    summaries = dict(SUMMARIES, S2=([('miRNA', 2), ('snoRNA', 10), ('no annotation', 1)], 0))
    write_project(tmp_path, summaries=summaries)
    assert "S2: miRNA 1.0 in the annotation matrix, 2.0 in" in run(tmp_path)


def test_stops_on_a_piRNA_part_that_differs(tmp_path):
    write_project(tmp_path, summaries=dict(SUMMARIES, S1=(SUMMARIES['S1'][0], 2)))
    assert 'S1: no annotation, piRNA cluster 3.0 in the annotation matrix, 2.0 in' in run(tmp_path)


# UNITAS leaves the rows under a row of 0 reads empty (#644): a sample with tRNA reads but none mitochondrial, and one
# without tRNA reads at all
TRNA_ROWS = ("tRNA\t{0}\n   genomic_tRNA\t{0}\n      5'tR-halves\t{1}\n      tRF-1\t{1}\n   Mt_tRNA\t0\n"
             "      5'tR-halves\t\n      tRF-1\t\n")


@pytest.mark.parametrize('reads, types', [(4, '4'), (0, '')])
def test_empty_rows_under_a_row_without_reads_are_none(tmp_path, reads, types):
    path = tmp_path / 'unitas.annotation_summary.txt'
    path.write_text('miRNA\t5\n   miRNA:mus_musculus\t5\n' + TRNA_ROWS.format(reads, types) +
                    'no annotation\t3\n   mapped to piRNA producing loci\t1\n')
    assert unitas_ncrna.summary(path) == ({'miRNA': 5, 'tRNA': reads, 'no annotation': 3}, 1)


def test_a_sample_without_unannotated_reads_has_no_pirna_row(tmp_path):
    """As UNITAS writes it for a sample of only miRNA reads (#644)."""
    path = tmp_path / 'unitas.annotation_summary.txt'
    path.write_text('miRNA\t5\n   miRNA:mus_musculus\t5\n' + TRNA_ROWS.format(0, '') + 'no annotation\t0\n')
    assert unitas_ncrna.summary(path) == ({'miRNA': 5, 'tRNA': 0, 'no annotation': 0}, 0)


@pytest.mark.parametrize('text, line', [
    ("tRNA\t4\n   genomic_tRNA\t4\n      5'tR-halves\t\n", 3),  # under a row with reads
    ('miRNA\t\n   miRNA:mus_musculus\t\n', 1),  # a class
    ('no annotation\t3\n   mapped to piRNA producing loci\t\n', 2),
    ('no annotation\t0\n   mapped to piRNA producing loci\t\n', 2)])  # checked, so never read as 0 (#645 review)
def test_an_empty_row_elsewhere_stops(tmp_path, text, line):
    path = tmp_path / 'unitas.annotation_summary.txt'
    path.write_text(text)
    with pytest.raises(SystemExit, match=re.escape("{}:{}: '' is not a read count".format(path, line))):
        unitas_ncrna.summary(path)


def test_stops_on_summaries_of_other_samples(tmp_path):
    write_project(tmp_path)
    assert 'the summaries are not the samples of the annotation matrices' in run(tmp_path, summaries=('S2', 'S1'))


def test_a_read_without_any_hit_comes_from_the_no_annotation_file(tmp_path):
    """#724, the issue's reproduction: under -skip_dust UNITAS writes no matrix row for a read without any hit; the summary
    still counts it. Such a read is unannotated, from UNITAS's no-annotation file, and the summary check passes."""
    reads = [('M', {'S1': 5}, ['let-7z-5p']), ('N', {'S1': 1}, [])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('miRNA', 5), ('no annotation', 1)], 0)}, samples=('S1',))
    assert 'N\t' not in (tmp_path / 'quant/S1/unitas.full_annotation_matrix.txt').read_text()
    unitas_ncrna.main(args(tmp_path, samples=('S1',)))
    totals = {(r['class'], r['part']): float(r['count']) for r in table(tmp_path / 'out' / 'totals.tsv')}
    assert totals == {('miRNA', ''): 5, ('no annotation', 'piRNA cluster'): 0, ('no annotation', 'unannotated'): 1}
    assert lengths_of(tmp_path / 'out' / 'lengths.tsv')[('S1', 'class', 'no annotation|unannotated')] == {1: 1}


def test_outputs_are_the_same_whether_unannotated_reads_have_matrix_rows_or_not(tmp_path):
    """The fixture's reads with DUST on (every read a matrix row) and with -skip_dust give the same files: no annotated
    read's count changes."""
    for skip_dust in (True, False):
        base = tmp_path / str(skip_dust)
        write_project(base, skip_dust=skip_dust)
        unitas_ncrna.main(args(base))
    for name in ('features.tsv', 'counts.tsv', 'trf.tsv', 'totals.tsv', 'lengths.tsv'):
        assert (tmp_path / 'True/out' / name).read_text() == (tmp_path / 'False/out' / name).read_text(), name


@pytest.mark.parametrize('change, message', [
    (lambda fas: fas.unlink(), 'No such file or directory'),
    (lambda fas: fas.write_text(fas.read_text() + '>1\nM\n'), "M is without annotation in"),  # a read with a miRNA label
    (lambda fas: fas.write_text(fas.read_text().replace('>3\nP', '>2\nP')), "P is without annotation in"),  # another count
    (lambda fas: fas.write_text(fas.read_text() + '>1\nN\n'), 'a read without its count, or listed twice: N'),
    (lambda fas: fas.write_text(fas.read_text() + 'Q\n'), 'a read without its count, or listed twice: Q'),
    (lambda fas: fas.write_text(fas.read_text() + '>x\nQ\n'), "'x' is not a read count"),
])
def test_stops_on_a_no_annotation_file_that_does_not_fit_the_matrix(tmp_path, change, message):
    write_project(tmp_path)
    change(tmp_path / 'quant/S1/fasta/unitas.no-annotation.fas')
    assert message in run(tmp_path)
    assert not (tmp_path / 'out' / 'totals.tsv').exists()


def test_stops_on_no_annotation_files_of_other_samples(tmp_path):
    write_project(tmp_path)
    assert 'the no-annotation files are not the samples of the annotation matrices' in run(tmp_path, no_annotation=('S2', 'S1'))


def test_the_summary_check_still_guards_a_missing_unannotated_read(tmp_path):
    """A read the summary counts as unannotated but neither the matrix nor the no-annotation file lists still stops the
    script."""
    write_project(tmp_path)
    fas = tmp_path / 'quant/S1/fasta/unitas.no-annotation.fas'
    fas.write_text(fas.read_text().replace('>4\nN\n', ''))
    assert 'S1: reads 41.0 in the annotation matrix' in run(tmp_path)


# Two spike-in sets as gcfdb and a project write them: a calibrator's name has `|`, a project header a description
# with `_`, which spikein_unitas.py turns into `::` and drops in UNITAS's reference (#574).
SPIKEIN_SETS = {'ERCC92.fa': '>ERCC-00002\nACGTACGTACGTACGTACGTAC\n>ERCC-00003\nTTGGTTGGTTGGTTGGTTGGTT\n',
                'calibrators.fa': '>spikeIn|Cal01 spikeIn 01\nGTCCCACTCCGTAGATCTGTTC\n>my_cal_2 added_by the lab\nGATGTAACGAGTTGGAATGCAA\n'}


def spikein_sets(base):
    paths = []
    for name, text in SPIKEIN_SETS.items():
        paths.append(base / name)
        paths[-1].write_text(text)
    return paths


def unitas_labels(paths):
    """{spike-in: its label stem as UNITAS writes it}, from the reference spikein_unitas.py writes, as the rule runs it."""
    out = subprocess.run([sys.executable, str(SCRIPTS / 'spikein_unitas.py')] + [str(p) for p in paths],
                         check=True, capture_output=True, text=True).stdout
    headers = [line[1:].strip() for line in out.splitlines() if line.startswith('>')]
    names = [line[1:].split()[0] for p in paths for line in p.read_text().splitlines() if line.startswith('>')]
    return dict(zip(names, headers))


def test_spikein_and_contaminant(tmp_path):
    """The project's added references take the read in full, whatever else it matches; both on one read split evenly.
    Each spike-in gets its reads, a read on two spike-ins counts as __ambiguous, and the spike-ins add up to the
    spike-in row (#574)."""
    sets = spikein_sets(tmp_path)
    label = unitas_labels(sets)
    assert label['spikeIn|Cal01'] == 'Spikein|spikeIn::Cal01 spikeIn 01' and label['my_cal_2'] == 'Spikein|mycal2 addedby the lab'
    reads = [('SP1', {'S1': 2}, ['{} (1-20)'.format(label['ERCC-00002'])]),
             ('SP2', {'S1': 1}, ['{} (5-24)'.format(label['ERCC-00002']), 'snRNA|Rnu1-{}06.1 (1-20)'.format(G)]),
             ('SP3', {'S1': 3}, ['{} (1-20)'.format(label['ERCC-00002']), '{} (2-21)'.format(label['ERCC-00002'])]),
             ('CT', {'S1': 2}, ['Contaminant|UniVec-0001 (1-20)', '{} (1-20)'.format(label['ERCC-00003'])]),
             ('CL', {'S1': 5}, ['{} (1-22)'.format(label['spikeIn|Cal01'])]),
             ('AM', {'S1': 4}, ['{} (1-20)'.format(label['spikeIn|Cal01']), '{} (1-20)'.format(label['my_cal_2'])]),
             ('C', {'S1': 1}, ['snRNA|Rnu1-{}06.1 (2-21)'.format(G)])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('Spikein', 16), ('Contaminant', 1), ('snRNA', 1)], 0)}, samples=('S1',))
    out = tmp_path / 'out'
    unitas_ncrna.main(args(tmp_path, samples=('S1',)) + ['--spikein-sets'] + [str(p) for p in sets] + ['--spikeins', str(out / 'spikeins.tsv')])
    rows = table(out / 'totals.tsv')
    assert [(r['class'], r['part'], float(r['count'])) for r in rows] == [
        ('miRNA', '', 0), ('snRNA', 'nuclear', 1), ('spike-in', '', 16), ('contaminant', '', 1),
        ('no annotation', 'piRNA cluster', 0), ('no annotation', 'unannotated', 0)]
    assert [r['feature_id'] for r in table(out / 'counts.tsv')] == ['snRNA|{}06'.format(G)]
    assert (out / 'spikeins.tsv').read_text() == ('spikein\tS1\nERCC-00002\t6.0\nERCC-00003\t1.0\nspikeIn|Cal01\t5.0\n'
                                                  'my_cal_2\t0.0\n__ambiguous\t4.0\n')


def test_spikein_sets_without_spikein_reads(tmp_path):
    """With spike-in sets, every sample has the spike-in row and the table every spike-in, zeros included."""
    write_project(tmp_path, reads=[('C', {'S1': 1}, ['snRNA|Rnu1-{}06.1 (2-21)'.format(G)])],
                  summaries={'S1': ([('snRNA', 1)], 0)}, samples=('S1',))
    out = tmp_path / 'out'
    unitas_ncrna.main(args(tmp_path, samples=('S1',)) + ['--spikein-sets', str(spikein_sets(tmp_path)[0]), '--spikeins', str(out / 'spikeins.tsv')])
    assert ('spike-in', '', 0.0) in [(r['class'], r['part'], float(r['count'])) for r in table(out / 'totals.tsv')]
    assert (out / 'spikeins.tsv').read_text() == 'spikein\tS1\nERCC-00002\t0.0\nERCC-00003\t0.0\n__ambiguous\t0.0\n'


@pytest.mark.parametrize('sets, label, extra, message', [
    (None, 'Spikein|ERCC-00002', [], 'a spike-in label, but no spike-in sets'),
    ({'a.fa': '>ERCC-00002\nACGT\n'}, 'Spikein|ERCC-00009', [], "names no record of the spike-in sets"),
    ({'a.fa': '>ERCC-00002\nACGT\n', 'b.fa': '>ERCC-00002 again\nACGT\n'}, 'Spikein|ERCC-00002', [], 'is in the sets twice'),
    ({'a.fa': '>cal_1\nACGT\n>cal1\nACGT\n'}, 'Spikein|cal1', [], "have the same name in UNITAS's reference"),
    ({'a.fa': '>ERCC-00002\nACGT\n'}, 'Spikein|ERCC-00002', ['--no-output'], '--spikein-sets and --spikeins go together')])
def test_spikein_stops(tmp_path, sets, label, extra, message):
    write_project(tmp_path, reads=[('SP', {'S1': 1}, [label + ' (1-4)'])], summaries={'S1': ([('Spikein', 1)], 0)}, samples=('S1',))
    paths = []
    for name, text in (sets or {}).items():
        paths.append(tmp_path / name)
        paths[-1].write_text(text)
    spikein = (['--spikein-sets'] + [str(p) for p in paths] + ([] if extra else ['--spikeins', str(tmp_path / 'spikeins.tsv')])) if paths else []
    assert message in run(tmp_path, *spikein, samples=('S1',))


def test_a_trna_with_an_absolute_count_alone_is_listed(tmp_path):
    """A tRNA that shares reads only with a tRNA that has reads of its own gets no share, but its fragments' absolute
    count names it in trf.tsv, so features.tsv lists it (#625 review)."""
    reads = [('R', {'S1': 1}, ['3p-tRF from tRNA-Gly-GCC-1-1 (40-60)']),
             ('Q', {'S1': 2}, ['3p-tRF from tRNA-Gly-GCC-1-1 (41-61)', '3p-tRF from tRNA-Ala-AGC-1-1 (41-61)'])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('tRNA', 3)], 0)}, samples=('S1',))
    unitas_ncrna.main(args(tmp_path, samples=('S1',)))
    out = tmp_path / 'out'
    assert [(r['feature_id'], float(r['count'])) for r in table(out / 'counts.tsv')] == [('tRNA|tRNA-Gly-GCC-1-1', 3)]
    assert {(r['feature_id'], float(r['count']), float(r['absolute'])) for r in table(out / 'trf.tsv')} == {
        ('tRNA|tRNA-Ala-AGC-1-1', 0, 2), ('tRNA|tRNA-Gly-GCC-1-1', 3, 3)}
    assert [r['feature_id'] for r in table(out / 'features.tsv')] == ['tRNA|tRNA-Ala-AGC-1-1', 'tRNA|tRNA-Gly-GCC-1-1']


def test_a_compartment_whose_only_trna_has_no_share_still_has_its_row(tmp_path):
    """A read on a nuclear and a mitochondrial tRNA goes to the nuclear one, which alone has reads of its own; the
    mitochondrial tRNA is listed for its fragments' absolute count, so its class and compartment get a row, zero
    (#635 review), and the object's validator finds every listed feature's row."""
    reads = [('R', {'S1': 1}, ['3p-tRF from tRNA-Gly-GCC-1-1 (40-60)']),
             ('Q', {'S1': 2}, ['3p-tRF from tRNA-Gly-GCC-1-1 (41-61)', 'misc-tRF from mt-Ta-{}01.1 (6-25)'.format(G)])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('tRNA', 3)], 0)}, samples=('S1',))
    unitas_ncrna.main(args(tmp_path, samples=('S1',)))
    out = tmp_path / 'out'
    assert [(r['feature_id'], r['compartment']) for r in table(out / 'features.tsv')] == [
        ('tRNA|{}01'.format(G), 'mitochondrial'), ('tRNA|tRNA-Gly-GCC-1-1', 'nuclear')]
    assert [(r['class'], r['part'], float(r['count'])) for r in table(out / 'totals.tsv')][:3] == [
        ('miRNA', '', 0), ('tRNA', 'nuclear', 3), ('tRNA', 'mitochondrial', 0)]


def test_stops_on_a_label_without_position_after_the_same_label_with_one(tmp_path):
    reads = [('V', {'S1': 1}, ['snRNA|Rnu1-{}06.1 (1-20)'.format(G)]), ('W', {'S1': 1}, ['snRNA|Rnu1-{}06.1'.format(G)])]
    write_project(tmp_path, reads=reads, summaries={'S1': ([('snRNA', 2)], 0)}, samples=('S1',))
    assert 'none of the forms' in run(tmp_path, samples=('S1',))


def test_keeps_earlier_outputs_when_a_sample_fails(tmp_path):
    """The four files are moved into place only when every sample has passed its checks."""
    write_project(tmp_path, summaries=dict(SUMMARIES, S2=([('miRNA', 2), ('snoRNA', 10), ('no annotation', 1)], 0)))
    out = tmp_path / 'out'
    out.mkdir()
    for name in ('features', 'counts', 'trf', 'totals'):
        (out / (name + '.tsv')).write_text('earlier\n')
    assert 'S2: miRNA' in run(tmp_path)
    assert sorted(p.name for p in out.iterdir()) == ['counts.tsv', 'features.tsv', 'totals.tsv', 'trf.tsv']
    assert {p.read_text() for p in out.iterdir()} == {'earlier\n'}
