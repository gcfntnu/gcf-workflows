"""RNA classes and read lengths across routes (#504, smallrna/benchmark/classes.py): each route's parser on small files
in its own format, the common classes, the baseline and unassigned reads, the states and the report."""
import csv
import gzip
import re
import struct
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / '.tests'))  # unitas_fixture and test_unitas_ncrna's fixture data
import classes  # noqa: E402
import project_files  # noqa: E402
import unitas_fixture  # noqa: E402
from test_unitas_ncrna import G, NCRNA  # noqa: E402

MIR21 = 'TAGCTTATCAGACTGATGTTGA'


def write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def bam(path, reads):
    """A minimal BAM (gzip) with one mapped primary record per (name, length), and an unmapped and a secondary one."""
    records = b''
    for name, length, flag in reads + [('u1', 30, 4), ('s1', 25, 256)]:
        rname = name.encode() + b'\0'
        body = struct.pack('<iiBBHHHiiii', 0, 100, len(rname), 60, 0, 0, flag, length, -1, -1, 0) + rname
        body += b'\0' * ((length + 1) // 2) + b'\xff' * length
        records += struct.pack('<i', len(body)) + body
    header = b'BAM\x01' + struct.pack('<i', 0) + struct.pack('<i', 1) + struct.pack('<i', 5) + b'rDNA\0' + struct.pack('<i', 45000)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, 'wb') as fh:
        fh.write(header + records)
    return path


def test_native_classes_map_to_the_common_set():
    assert classes.common('exact miRNA') == classes.common('isomiR miRNA') == 'miRNA'
    assert classes.common('Mt_tRNA') == classes.common('mature tRNA') == 'tRNA'
    assert classes.common('rRNA (pre-filter)') == classes.common('rRNA_pseudogene') == 'rRNA'
    assert classes.common('scaRNA') == 'snoRNA' and classes.common('Y_RNA') == 'misc ncRNA'
    assert classes.common('ncrna others') == classes.LUMP_MIRGE3 and classes.common('structural_RNA') == classes.LUMP_TESMALL
    assert classes.common('structural_RNA:tRNA') == 'tRNA'  # TEsmall's structural RNA by type
    assert classes.common('transcribed_unprocessed_pseudogene') == 'pseudogene' and classes.common('IG_V_gene') == 'mRNA'
    assert classes.common('something new') == 'unmapped'  # never silently into `other`
    assert classes.common('exon') == classes.LUMP_EXONS  # TEsmall's gene exons include lncRNA and pseudogene exons
    assert classes.common('structural_RNA:7SK') == 'misc ncRNA'


@pytest.mark.parametrize('head, native', [
    ('miR-21-5p', 'miRNA'), ('let-7a-5p', 'miRNA'), ('miR-224-3p(11C->A)', 'miRNA'), ('Let-7-P1b-5p', 'miRNA'),  # #648
    ('mmu-mir-1983-5p(1G->A)', 'mmu-mir-1983-5p(1G->A)'),  # not of the run's dump: its own name, unmapped by common()
    ('tRF-1 from tRNA-Ser-GCT-4-1 (1-17)', 'tRNA'), ('5p-tR-half from tRNA-Lys-CTT-1-2 (1-51)', 'tRNA'),
    ('3p-tR-half from MT-TE-ENSG00000210194.1 (20-70)', 'Mt_tRNA'), ('Mt_rRNA', 'Mt_rRNA'),
    ('piR-cluster:Hsap_0892_11:73927302..73932744', 'piRNA cluster'), ('lncRNA', 'lncRNA'),
    ('tRF-leader from tRNA-Gly-GCC-2-1 (1-20)', 'tRNA'), ('tRF-leader from MT-TW (27-50)', 'Mt_tRNA'),  # #632
    ('Spikein', 'spike-in'), ('Contaminant', 'contaminant')])  # #648
def test_unitas_annotation_heads(head, native):
    names = {'miR-21-5p', 'let-7a-5p', 'miR-224-3p', 'Let-7-P1b-5p'}  # the dump's miRNA labels (classes.mirna_labels)
    mirna = lambda label: label.split('(', 1)[0] in names  # noqa: E731
    assert classes.unitas_native(head, {'lncRNA', 'snoRNA', 'rRNA', 'tRNA', 'miRNA', 'no annotation'}, mirna) == native


def unitas_project(base, matrices, objects):
    """The official UNITAS route's files the class reader reads: the synthetic mouse dump (unitas_fixture, with
    test_unitas_ncrna's ncRNA records) as its reference record names it, each sample's annotation matrix ({sample:
    [(read, count, labels)]}) and the object's class table ({class_id: {sample: count}}, the export's layout)."""
    dump = base / 'ext' / 'UNITAS_refdump_mus_musculus'
    if not dump.is_dir():
        unitas_fixture.write_dump(dump)
        (dump / 'ncRNA.fas').write_text(NCRNA)
    write(base / 'unitas/reference.tsv', 'field\tvalue\tsource\ndump\t{}\tconfiguration\n'.format(dump))
    for sample, rows in matrices.items():
        write(base / 'unitas/unitas' / sample / 'unitas.full_annotation_matrix.txt', 'sequence\treads\tannotation(s)\n' +
              ''.join('\t'.join([read, str(count)] + labels) + '\t\n' for read, count, labels in rows))
    samples = list(matrices)
    write(base / 'unitas/export/class_counts.tsv', '\t'.join(['class_id'] + samples) + '\n' + ''.join(
        '\t'.join([class_id] + [str(counts.get(s, 0)) for s in samples]) + '\n' for class_id, counts in objects.items()))


SNO, LNC, SN = ('{}|ENSMUST00000090010.1-{}05.1'.format('snoRNA', G), 'lncRNA|Lnc1-{}04.1'.format(G), 'snRNA|Rnu1-{}06.1'.format(G))
READ = {n: 'ACGT' * 5 + 'A' * n for n in range(6)}  # reads of lengths 20 to 25


def test_unitas_counts_classes_as_its_object(tmp_path):
    """Class precedence and the #554 share, as unitas_ncrna.py: snoRNA over lncRNA; snoRNA and snRNA, one level, 6 : 3 by
    their reads alone over both samples; piRNA clusters, low complexity; unannotated reads unassigned."""
    unitas_project(tmp_path / 'quant', {
        'S1': [(unitas_fixture.LET7, 10, ['let-7z-5p']), (READ[0], 4, [SNO + ' (1-20)', LNC + ' (5-24)']),
               (READ[1], 2, [SNO + ' (3-22)', SN + ' (1-20)']), (READ[2], 2, ['low_complexity']),
               (READ[3], 3, ['piR-cluster:Mmus_0001_1:100..9000']), (READ[4], 4, [])],
        'S2': [(READ[0], 2, [SNO + ' (1-20)', LNC + ' (5-24)']), (READ[5], 3, [SN + ' (2-21)'])]},
        {'miRNA': {'S1': 10}, 'snoRNA|nuclear': {'S1': 4 + 2 * 6 / 9, 'S2': 2}, 'snRNA|nuclear': {'S1': 2 * 3 / 9, 'S2': 3},
         'no annotation|piRNA cluster': {'S1': 3}, 'no annotation|unannotated': {'S1': 4}, 'low_complexity': {'S1': 2}})
    out = classes.unitas(tmp_path / 'quant', ['S1'])
    assert out.classes['S1'] == {('miRNA', 22): 10, ('snoRNA', 20): 4, ('snoRNA', 21): pytest.approx(4 / 3),
                                 ('snRNA', 21): pytest.approx(2 / 3), ('low_complexity', 22): 2, ('piRNA cluster', 23): 3}
    assert out.assigned['S1'] == {22: 12, 20: 4, 21: 2, 23: 3}  # the unannotated read is left to the baseline
    assert [classes.common(n) for n in ('low_complexity', 'piRNA cluster', 'snoRNA')] == ['low complexity', 'piRNA', 'snoRNA']
    write(tmp_path / 'quant/unitas/export/class_counts.tsv', (tmp_path / 'quant/unitas/export/class_counts.tsv').read_text().replace(
        'snoRNA|nuclear\t{}'.format(4 + 2 * 6 / 9), 'snoRNA|nuclear\t5'))
    with pytest.raises(ValueError, match='S1 snoRNA: 5.333 reads from the read table, 5 in .*class_counts.tsv'):
        classes.unitas(tmp_path / 'quant', ['S1'])
    assert ('snoRNA', 20) not in classes.unitas(tmp_path / 'quant', ['S1'], skip={READ[0]}).classes['S1']  # decoy scoring: no check
    (tmp_path / 'quant/unitas/reference.tsv').write_text('field\tvalue\tsource\ndump\t/nowhere/dump\tconfiguration\n')
    with pytest.raises(ValueError, match='no dump row naming a UNITAS_refdump_<organism> folder'):
        classes.unitas(tmp_path / 'quant', ['S1'], skip={'x'})


@pytest.mark.parametrize('native', [False, True])
def test_unitas_spikein_row_of_the_filter_is_not_unitas_own(tmp_path, native):
    """#574: with the bowtie spike-in filter (the default) the object's spike-in row holds the reads the filter removed
    before UNITAS read the rest, so UNITAS's reads hold none of them and the check leaves that row out; with native
    spike-ins the row is UNITAS's own and is checked. The run's totals tell which (#649 review: not the config)."""
    unitas_project(tmp_path / 'quant', {'S1': [(unitas_fixture.LET7, 10, ['let-7z-5p'])]}, {'miRNA': {'S1': 10}, 'spike-in': {'S1': 7}})
    write(tmp_path / 'quant/unitas/ncrna/totals.tsv', 'sample\tclass\tpart\tcount\nS1\tmiRNA\t\t10\n' + ('S1\tspike-in\t\t0\n' if native else ''))
    if native:
        with pytest.raises(ValueError, match='S1 spike-in: 0 reads from the read table, 7 in'):
            classes.unitas(tmp_path / 'quant', ['S1'])
    else:
        assert classes.unitas(tmp_path / 'quant', ['S1']).classes['S1'] == {('miRNA', 22): 10}
    (tmp_path / 'quant/unitas/ncrna/totals.tsv').unlink()
    with pytest.raises(OSError, match='totals.tsv'):  # summarize notes it; the evaluation goes on
        classes.unitas(tmp_path / 'quant', ['S1'])


def mirge3_tables(tmp_path):
    header = 'Sequence,annotFlag,exact miRNA,hairpin miRNA,mature tRNA,primary tRNA,snoRNA,rRNA,ncrna others,mRNA,isomiR miRNA,S1,S2\n'
    write(tmp_path / 'benchmark/mirge3/mapped.csv', header + f'{MIR21},1,hsa-miR-21-5p,,,,,,,,,10,4\n'
          'GCATTGGTGGTTCAGTGGTAGAATT,1,,,tRNA-Gly,,,,,,,3,0\n'
          'ACGTACGTACGTACGTACGTACGTACGT,1,,,,,,,ENST9,,,0,2\n')
    write(tmp_path / 'benchmark/mirge3/unmapped.csv', header + 'GGGGGGGGGGGGGGGGGG,0,,,,,,,,,,5,1\n')


def test_mirge3_takes_each_sequences_one_class_and_its_tables_give_the_baseline(tmp_path):
    mirge3_tables(tmp_path)
    out = classes.mirge3(tmp_path / 'quant', ['S1', 'S2'])
    assert out.classes['S1'] == {('exact miRNA', 22): 10, ('mature tRNA', 25): 3}
    assert out.classes['S2'] == {('exact miRNA', 22): 4, ('ncrna others', 28): 2}
    base, source = classes.baseline(tmp_path / 'quant', ['S1', 'S2'])
    assert base['S1'] == {22: 10, 25: 3, 18: 5} and base['S2'] == {22: 4, 28: 2, 18: 1} and 'miRge3' in source


def test_tesmall_lengths_the_rrna_filters_reads_and_structural_rna_by_type(tmp_path):
    folder = tmp_path / 'benchmark/tesmall/S1'
    write(folder / 'S1.anno.rlen.info', 'rlen\tmiRNA\tstructural_RNA\texon\n21\t5\t0\t1\n22\t20\t2\t0\n')
    bam(folder / 'S1.rRNA.bam', [('r1', 30, 0), ('r2', 30, 16), ('r1', 30, 0)])  # r1 aligned twice: once
    write(folder / 'count_summary.txt', 'fid\tftype\tS1\ntRNA:tRNA-Gly-1\tstructural_RNA\t1\nsnoRNA\tstructural_RNA\t1\nhsa-miR-21-5p\tmiRNA\t25\n')
    out = classes.tesmall(tmp_path / 'quant', ['S1'])
    c = out.classes['S1']
    assert c[('miRNA', 22)] == 20 and c[('structural_RNA', 22)] == 2 and c[('exon', 21)] == 1
    assert c[('rRNA (pre-filter)', 30)] == 2  # the unmapped and the secondary record left out
    assert c[('structural_RNA:tRNA', None)] == 1 and c[('structural_RNA:snoRNA', None)] == 1  # totals only
    assert out.assigned['S1'] == {21: 6, 22: 22, 30: 2}


def test_tinyrna_assigned_reads_by_length(tmp_path):
    write(tmp_path / 'benchmark/tinyrna/S1/assigned_nt_len_dist.csv', 'Length,A,T,G,C\n21,1.5,2,0,0\n22,0,10,0.5,0\n')
    out = classes.tinyrna(tmp_path / 'quant', ['S1'])
    assert out.classes['S1'] == {('miRNA', 21): 3.5, ('miRNA', 22): 10.5}


MIRTOP = 'UID\tRead\tmiRNA\tVariant\tiso_5p\tiso_3p\tiso_add3p\tiso_snp\tiso_5p_nt\tiso_3p_nt\tiso_add3p_nt\tiso_snp_nt'


def test_smrnaseq_counts_a_read_once_and_falls_back_to_the_samples_tables(tmp_path):
    rows = f'u1\t{MIR21}\thsa-miR-21-5p\tNA\t0\t0\t0\t0\t0\t0\t0\t0\t7\t2\n' \
           f'u1\t{MIR21}\thsa-miR-21-3p\tNA\t0\t0\t0\t0\t0\t0\t0\t0\t7\t2\n'   # the same read again: its first row only
    write(tmp_path / 'joined/benchmark/smrnaseq/joined_samples_mirtop.tsv', MIRTOP + '\tS1\tS2\n' + rows)
    assert classes.smrnaseq(tmp_path / 'joined/quant', ['S1', 'S2']).classes['S1'] == {('miRNA', 22): 7}
    for s, n in (('S1', 7), ('S2', 2)):  # a cleanup removed the joined table: the per-sample tables
        write(tmp_path / f'samples/benchmark/smrnaseq/mirtop/{s}/counts/mirtop.tsv',
              MIRTOP + f'\t{s}\nu1\t{MIR21}\thsa-miR-21-5p\tNA\t0\t0\t0\t0\t0\t0\t0\t0\t{n}\n')
    out = classes.smrnaseq(tmp_path / 'samples/quant', ['S1', 'S2'])
    assert out.classes['S1'] == {('miRNA', 22): 7} and out.classes['S2'] == {('miRNA', 22): 2}


def test_biocore_divides_reads_between_types_and_assigns_a_read_once(tmp_path):
    folder = tmp_path / 'benchmark/biocore_htseq/S1'
    write(folder / 'isomir.tsv', f'isomiR\tcount\nhsa-miR-21-5p_{MIR21}\t10\nhsa-miR-21b_{MIR21}\t10\n')
    write(folder / 'ncrna.tsv', 'feature\tcount\n'
          'URS000082BE64-snoRNA_ACGTACGTACGTACGTACGTAC\t6\nENSG00000207445-snoRNA_ACGTACGTACGTACGTACGTAC\t6\n'
          'URS0000A1B2C3-tRNA_TCCCTGGTGGTCTAGTGGTTAGGATTCG\t4\nENSG00000123456-lncRNA_TCCCTGGTGGTCTAGTGGTTAGGATTCG\t4\n'
          f'URS0000D5E6F7-rRNA_{MIR21}\t10\n')  # a read on a miRNA at one locus and on rRNA at another: in both
    out = classes.biocore_htseq(tmp_path / 'quant', ['S1'])
    assert out.classes['S1'] == {('miRBase miRNA', 22): 10, ('snoRNA', 22): 6, ('tRNA', 28): 2, ('lncRNA', 28): 2, ('rRNA', 22): 10}
    assert out.assigned['S1'] == {22: 16, 28: 4}  # the union: the miRNA read assigned once


BIOCORE_COLUMNS = 'sequence\treads\tstatus\tform\trecords\tcandidates\tcandidate_classes\tarms\tpriority_records\n'
TRNA, SHARED, SNORD = 'GCATTGGTGGTTCAGTGGTAGAATTCTCGC', 'ACGTACGTACGTACGTACGTACGTA', 'TTTTCCCCAAAAGGGGTTTT'


def biocore_assigned(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, 'wt') as fh:
        fh.write(BIOCORE_COLUMNS + ''.join('{}\t{}\t{}\ttemplated\t1\t{}\t{}\t\t0\n'.format(*row) for row in rows))


def test_biocore_shares_a_read_by_the_routes_rule_and_gives_its_class_counts(tmp_path):
    """A read with candidates of two classes is shared as biocore_tables.py shares it: in proportion to each candidate's
    reads alone over the samples the route counted (tRNA-Gly 6 + 2, SNORD1 2), not evenly."""
    folder = tmp_path / 'quant/biocore'
    biocore_assigned(folder / 'S1/assigned.tsv.gz', [
        (MIR21, 10, 'assigned', 'MIMAT0000076', 'miRNA'), (TRNA, 6, 'assigned', 'tRNA-Gly', 'tRNA'),
        (SHARED, 4, 'assigned', 'tRNA-Gly,SNORD1', 'tRNA,snoRNA'), ('G' * 20, 3, 'unaligned', '', '')])
    biocore_assigned(folder / 'S2/assigned.tsv.gz', [(SNORD, 2, 'assigned', 'SNORD1', 'snoRNA'), (TRNA, 2, 'assigned', 'tRNA-Gly', 'tRNA')])
    table = 'class\tS1\tS2\nmiRNA\t10\t0\nhairpin\t0\t0\ntRNA\t{}\t2\nsnoRNA\t0.8\t2\nno feature\t0\t0\nunusable\t0\t0\nunaligned\t3\t0\n'
    write(folder / 'class_counts.tsv', table.format('9.2'))
    out = classes.biocore(tmp_path / 'quant', ['S1'])  # alone reads from both samples, though only S1 is read
    assert out.classes['S1'] == {('miRNA', 22): 10, ('tRNA', 30): 6, ('tRNA', 25): pytest.approx(3.2), ('snoRNA', 25): pytest.approx(0.8)}
    assert out.assigned['S1'] == {22: 10, 30: 6, 25: 4}  # the unaligned read is left to the baseline
    write(folder / 'class_counts.tsv', table.format('9'))
    with pytest.raises(ValueError, match='S1 tRNA: 9.2 reads from the read table, 9 in .*class_counts.tsv'):
        classes.biocore(tmp_path / 'quant', ['S1'])
    assert classes.biocore(tmp_path / 'quant', ['S1'], skip={SHARED}).classes['S1'] == {('miRNA', 22): 10, ('tRNA', 30): 6}  # decoy scoring: no check
    assert {c for (c, _), _ in out.classes['S1'].items()} <= set(classes.STATES['biocore'])
    assert all(classes.common(c) == c for c in classes.STATES['biocore'])  # the route's classes are the common ones


@pytest.mark.parametrize('quantifier', ['native', 'bowtie'])
def test_biocore_takes_the_spikein_filters_reads_by_length_with_native_spikeins(tmp_path, quantifier):
    """#649 review: with native spike-ins the baseline holds the spike-in reads, which the bowtie filter removed before
    biocore 2.0; they are its spike-in class (the filter's counts), by length from bowtie's alignments (one read per
    name), not unassigned. With bowtie spike-ins the baseline has none of them either; nothing is added. Files that
    cannot be read leave biocore's unassigned reads out, with a note (#649 review)."""
    native = quantifier == 'native'  # the caller's reading of the project's config (benchmark.class_summary)
    quant, spike = tmp_path / 'data/tmp/smallrna/quant', 'ACGT' * 6
    biocore_assigned(quant / 'biocore/S1/assigned.tsv.gz', [(MIR21, 10, 'assigned', 'MIMAT0000076', 'miRNA')])
    write(quant / 'biocore/class_counts.tsv', 'class\tS1\nmiRNA\t10\n')
    reads = [MIR21] * 10 + [spike + 'AAAAAA'] * 2 + [spike]  # the trimmed reads: two 30 nt spike-in reads, one of 24 nt
    fastq = write(tmp_path / 'S1.fastq', ''.join('@r{}\n{}\n+\n{}\n'.format(i, r, 'I' * len(r)) for i, r in enumerate(reads)))
    filtered = tmp_path / 'data/tmp/smallrna/filter/spikein'
    matrix = write(filtered / 'spikein_counts.tsv', 'spikein\tS1\nERCC-00002\t2\nERCC-00003\t0\n__ambiguous\t1\n')
    line = '{}\t+\t{}\t0\t{}\tIIII\t0\t\n'
    write(filtered / 'bowtie/S1.hits', line.format('r10', 'ERCC-00002', spike + 'AAAAAA') + line.format('r11', 'ERCC-00002', spike + 'AAAAAA')
          + line.format('r12', 'ERCC-00002', spike) + line.format('r12', 'ERCC-00003', spike))  # r12 on both: one read
    rows, states, counts, base, notes = classes.summarize(quant, ['biocore'], ['S1'], {'S1': fastq}, native)
    spikeins = {(n, length): r for m, s, cls, n, length, r in rows if n == 'spike-in'}
    unassigned = [row for row in rows if row[2] == 'unassigned']
    if not native:
        assert not spikeins and len(unassigned) == 2  # this test's baseline keeps them; a bowtie project's has none
        return
    assert spikeins == {('spike-in', 30): 2, ('spike-in', 24): 1} and not unassigned
    assert ('biocore', 'S1', 'other', 'spike-in', 30, 2) in rows and ('biocore', 'other', 'reported') in states
    good = matrix.read_text()
    for text, message in (('spikein\tS1\nERCC-00002\t3\n__ambiguous\t1\n', '3 reads, 4 in'),  # not this run's alignments
                          ('spikein\tS1\nERCC-00002\t' + '1' * (csv.field_size_limit() + 1) + '\n', 'field larger than field limit'),
                          (None, 'spikein_counts.tsv: missing; run `{}`'.format(project_files.NATIVE_PREFILTER))):
        matrix.unlink()
        if text:
            write(matrix, text)
        rows, states, counts, base, notes = classes.summarize(quant, ['biocore'], ['S1'], {'S1': fastq}, native)
        assert any('spike-in filter: not read' in n and message in n for n in notes), notes
        assert not [row for row in rows if row[2] == 'unassigned' or row[3] == 'spike-in'] and ('miRNA', 22) in counts['biocore'].classes['S1']
        state = dict(((m, c), s) for m, c, s in states)  # `other` lacks the filter's reads too (#654 review)
        assert state[('biocore', 'unassigned')].startswith('not available') and state[('biocore', 'other')].startswith('not available')
    write(matrix, good)
    (filtered / 'bowtie/S1.hits').unlink()  # temporary in the workflow: made again by naming it
    rows, states, counts, base, notes = classes.summarize(quant, ['biocore'], ['S1'], {'S1': fastq}, native)
    assert any('S1.hits: missing' in n and '`{}`'.format(project_files.NATIVE_PREFILTER) in n for n in notes), notes


@pytest.mark.parametrize('quantifier', ['native', 'bowtie'])
def test_the_benchmarks_routes_take_the_spikein_filters_reads_with_native_spikeins(tmp_path, quantifier):
    """#651: tiny-count and biocore_htseq read the spike-in prefilter's reads, as every benchmark route but UNITAS and
    miRge3; with native spike-ins their spike-in reads are the filter's, not unassigned. Neither reports an `other` class
    itself (biocore_htseq without ncRNA tables, #503), so that class's state says it holds only the filter's spike-ins,
    and the report marks it (`‡`) rather than leaving it `n/r`; biocore_htseq's other classes stay `not reported` (#654
    review: decided from the route's own classes, before the filter's are added)."""
    assert set(classes.FILTER_SPIKEIN_ROUTES) == set(classes.ROUTES) - {'unitas', 'mirge3'}
    native = quantifier == 'native'
    quant, spike = tmp_path / 'data/tmp/smallrna/quant', 'ACGT' * 6
    write(quant.parent / 'benchmark/tinyrna/S1/assigned_nt_len_dist.csv', 'Length,A,T,G,C\n22,0,10,0,0\n')
    write(quant.parent / 'benchmark/biocore_htseq/S1/isomir.tsv', f'isomiR\tcount\nhsa-miR-21-5p_{MIR21}\t10\n')
    reads = [MIR21] * 10 + [spike] * 2
    fastq = write(tmp_path / 'S1.fastq', ''.join('@r{}\n{}\n+\n{}\n'.format(i, r, 'I' * len(r)) for i, r in enumerate(reads)))
    filtered = tmp_path / 'data/tmp/smallrna/filter/spikein'
    write(filtered / 'spikein_counts.tsv', 'spikein\tS1\nERCC-00002\t2\n__ambiguous\t0\n')
    line = '{}\t+\tERCC-00002\t0\t{}\tIIII\t0\t\n'
    write(filtered / 'bowtie/S1.hits', line.format('r10', spike) + line.format('r11', spike))
    routes = ['tinyrna', 'biocore_htseq']
    rows, states, counts, base, notes = classes.summarize(quant, routes, ['S1'], {'S1': fastq}, native)
    state = dict(((m, c), s) for m, c, s in states)
    unassigned = [row for row in rows if row[2] == 'unassigned']
    for route in routes:
        assert state[(route, 'tRNA')] == 'not reported' and state[(route, 'miRNA')] == 'reported'
    if not native:
        assert not [row for row in rows if row[3] == 'spike-in'] and len(unassigned) == 2
        assert {state[(r, 'other')] for r in routes} == {'not reported'}
        return
    assert {r for r in routes if (r, 'S1', 'other', 'spike-in', 24, 2) in rows} == set(routes) and not unassigned
    assert {state[(r, 'other')] for r in routes} == {classes.FILTER_SPIKEIN_STATE}
    table = classes.report_lines(rows, states, base, routes, ['S1'], notes)
    assert '| other | 16.67‡ | 16.67‡ |' in table and not any(row.startswith('| tRNA |') for row in table), table
    # ncRNA tables without a read in them: biocore_htseq reports those classes, at 0, and its own `other` (#654 review)
    write(quant.parent / 'benchmark/biocore_htseq/S1/ncrna.tsv', 'feature\tcount\n')
    rows, states, counts, base, notes = classes.summarize(quant, routes, ['S1'], {'S1': fastq}, native)
    state = dict(((m, c), s) for m, c, s in states)
    assert state[('biocore_htseq', 'tRNA')] == 'reported' and state[('biocore_htseq', 'other')] == 'reported'
    assert ('biocore_htseq', 'S1', 'other', 'spike-in', 24, 2) in rows and state[('tinyrna', 'other')] == classes.FILTER_SPIKEIN_STATE
    (tmp_path / 'data/tmp/smallrna/filter/spikein/bowtie/S1.hits').unlink()  # the filter's reads not read: `other` n/a
    rows, states, counts, base, notes = classes.summarize(quant, routes, ['S1'], {'S1': fastq}, native)
    state = dict(((m, c), s) for m, c, s in states)
    assert {state[(r, c)][:13] for r in routes for c in ('other', 'unassigned')} == {'not available'}
    assert ('tinyrna', 'S1', 'miRNA', 'miRNA', 22, 10) in rows


def test_a_native_project_without_prefilter_reads_asks_for_the_filters_counts(tmp_path):
    """#654 review: with native spike-ins the prefilter's reads are made only when asked for; the command that makes them
    also makes the filter's counts, which give the benchmark's routes their spike-in reads."""
    write(tmp_path / 'config.yaml', 'filter:\n  spikein:\n    ref: ercc\n    quantifier: native\n')
    with pytest.raises(ValueError, match=re.escape('run `{}`'.format(project_files.NATIVE_PREFILTER))):
        project_files.route_reads(tmp_path, 'S1', fail=lambda message: (_ for _ in ()).throw(ValueError(message)))


def test_a_class_table_the_csv_module_cannot_read_leaves_the_route_out(tmp_path):
    """#646 review: a field over the csv module's size limit in a route's class table is noted; the summary goes on."""
    mirge3_tables(tmp_path)
    biocore_assigned(tmp_path / 'quant/biocore/S1/assigned.tsv.gz', [(MIR21, 10, 'assigned', 'MIMAT0000076', 'miRNA')])
    write(tmp_path / 'quant/biocore/class_counts.tsv', 'class\tS1\nmiRNA\t' + '1' * (csv.field_size_limit() + 1) + '\n')
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['mirge3', 'biocore'], ['S1'])
    assert 'biocore' not in counts and 'mirge3' in counts
    assert any(n.startswith('biocore: not read (Error: field larger than field limit') for n in notes), notes


def test_a_truncated_biocore_assignment_file_leaves_the_route_out_with_its_path(tmp_path):
    """#646 review: a cut gzip raises EOFError in the route's own reader; the summary notes biocore and goes on."""
    mirge3_tables(tmp_path)
    folder = tmp_path / 'quant/biocore'
    biocore_assigned(folder / 'S1/assigned.tsv.gz', [(MIR21, 10, 'assigned', 'MIMAT0000076', 'miRNA')] * 200)
    biocore_assigned(folder / 'S2/assigned.tsv.gz', [(TRNA, 2, 'assigned', 'tRNA-Gly', 'tRNA')])
    write(folder / 'class_counts.tsv', 'class\tS1\tS2\nmiRNA\t2000\t0\ntRNA\t0\t2\n')
    data = (folder / 'S1/assigned.tsv.gz').read_bytes()
    (folder / 'S1/assigned.tsv.gz').write_bytes(data[:len(data) // 2])
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['mirge3', 'biocore'], ['S1', 'S2'])
    assert 'biocore' not in counts and 'mirge3' in counts
    assert any(n.startswith('biocore: not read (ValueError: biocore_tables.py: {}: truncated or damaged (EOFError'.format(
        folder / 'S1/assigned.tsv.gz')) for n in notes), notes


@pytest.mark.parametrize('damage, message', [
    (lambda text: text.replace('\tassigned\ttemplated\t1\tMIMAT0000076\tmiRNA\t\t0\n', '\tassigned\n', 1),
     'line 2 has another number of fields than the header'),
    (lambda text: text.replace('candidate_classes', 'classes', 1), 'no candidate_classes column')])
def test_a_malformed_biocore_assignment_file_leaves_the_route_out_with_its_path(tmp_path, damage, message):
    """#646 review: a short row or a missing column stops the route's own reader, in either pass; the summary notes biocore."""
    mirge3_tables(tmp_path)
    folder = tmp_path / 'quant/biocore'
    biocore_assigned(folder / 'S1/assigned.tsv.gz', [(MIR21, 10, 'assigned', 'MIMAT0000076', 'miRNA')])
    write(folder / 'class_counts.tsv', 'class\tS1\nmiRNA\t10\n')
    path = folder / 'S1/assigned.tsv.gz'
    with gzip.open(path, 'rt') as fh:
        text = fh.read()
    assert damage(text) != text
    with gzip.open(path, 'wt') as fh:
        fh.write(damage(text))
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['mirge3', 'biocore'], ['S1'])
    assert 'biocore' not in counts
    assert any(n.startswith('biocore: not read (ValueError: biocore_tables.py: {}: {}'.format(path, message)) for n in notes), notes


def test_summary_unassigned_states_and_a_route_that_cannot_be_read(tmp_path):
    mirge3_tables(tmp_path)
    write(tmp_path / 'benchmark/tinyrna/S1/assigned_nt_len_dist.csv', 'Length,A,T,G,C\n22,0,10,0,0\n')
    write(tmp_path / 'benchmark/tinyrna/S2/assigned_nt_len_dist.csv', 'Length,A,T,G,C\n22,0,4,0,0\n')
    write(tmp_path / 'benchmark/biocore_htseq/S1/isomir.tsv', f'isomiR\tcount\nhsa-miR-21-5p_{MIR21}\t10\n')
    write(tmp_path / 'benchmark/biocore_htseq/S2/isomir.tsv', f'isomiR\tcount\nhsa-miR-21-5p_{MIR21}\t4\n')
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['mirge3', 'tinyrna', 'biocore_htseq', 'unitas'], ['S1', 'S2'])
    assert 'unitas' not in counts and any(n.startswith('unitas: not read') for n in notes)  # the evaluation goes on
    unassigned = {(m, s, length): r for m, s, cls, _, length, r in rows if cls == 'unassigned'}
    assert unassigned[('tinyrna', 'S1', 25)] == 3 and unassigned[('tinyrna', 'S1', 18)] == 5 and ('tinyrna', 'S1', 22) not in unassigned
    state = {(m, c): s for m, c, s in states}
    assert state[('mirge3', 'snRNA')] == 'lumped in ' + classes.LUMP_MIRGE3 and state[('mirge3', 'piRNA')] == 'not reported'
    assert state[('biocore_htseq', 'tRNA')] == 'not reported'  # no ncRNA tables (#503: human only): miRNA only
    assert state[('tinyrna', 'unassigned')] == 'reported'
    lines = classes.report_lines(rows, states, base, ['mirge3', 'tinyrna', 'biocore_htseq'], ['S1', 'S2'], notes)
    table = '\n'.join(lines)
    assert '| miRNA | 56.35 | 56.35 | 56.35 |' in table  # 10 of 18 and 4 of 7 filtered reads: the median of 55.56 and 57.14
    assert '| snRNA | lumped | n/r | n/r |' in table and '| tRNA | 8.33 | n/r | n/r |' in table  # 3 of 18 and 0 of 7


def test_a_broken_mirge3_table_falls_back_to_the_filtered_reads(tmp_path):
    mirge3_tables(tmp_path)
    write(tmp_path / 'benchmark/mirge3/unmapped.csv', '')  # empty: the pair is incomplete
    fastq = {s: write(tmp_path / f'{s}.fastq', '@r1\nACGTACGTACGTACGTAC\n+\nIIIIIIIIIIIIIIIIII\n') for s in ('S1', 'S2')}
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['mirge3'], ['S1', 'S2'], fastq)
    assert base['S1'] == {18: 1} and 'mirge3' in counts  # mapped.csv still gives miRge3's classes
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['mirge3'], ['S1', 'S2'])  # no FASTQ either
    assert base is None and 'mirge3' in counts


def test_tesmall_without_its_rrna_bam_gives_neither_rrna_nor_unassigned(tmp_path):
    mirge3_tables(tmp_path)
    for s in ('S1', 'S2'):
        write(tmp_path / f'benchmark/tesmall/{s}/{s}.anno.rlen.info', 'rlen\tmiRNA\texon\n22\t5\t1\n')
    rows, states, counts, base, notes = classes.summarize(tmp_path / 'quant', ['tesmall'], ['S1', 'S2'])
    assert not [r for r in rows if r[0] == 'tesmall' and r[2] == 'unassigned']
    state = {(m, c): s for m, c, s in states}
    assert state[('tesmall', 'rRNA')].startswith('not available') and state[('tesmall', 'unassigned')].startswith('not available')
    assert state[('tesmall', 'mRNA')] == 'lumped in ' + classes.LUMP_EXONS
    table = '\n'.join(classes.report_lines(rows, states, base, ['tesmall'], ['S1', 'S2'], notes))
    assert '| rRNA | n/a |' in table and '| unassigned | n/a |' in table


def test_both_plots_are_drawn_with_totals_only_rows_and_routes_without_a_class(tmp_path):
    pytest.importorskip('matplotlib')
    rows = [('mirge3', 'S1', 'miRNA', 'exact miRNA', 22, 10.0), ('mirge3', 'S1', classes.LUMP_MIRGE3, 'ncrna others', 30, 2.0),
            ('mirge3', 'S1', 'unassigned', '', 18, 3.0), ('tesmall', 'S1', 'miRNA', 'miRNA', 22, 9.0),
            ('tesmall', 'S1', 'tRNA', 'structural_RNA:tRNA', '', 1.0), ('tesmall', 'S1', 'unassigned', '', 50, 6.0)]
    base = {'S1': {22: 10, 30: 2, 18: 3}}
    assert classes.plot(rows, base, ['mirge3', 'tesmall'], tmp_path / 'classes.png', tmp_path / 'class_lengths.png')
    assert (tmp_path / 'classes.png').stat().st_size > 1000 and (tmp_path / 'class_lengths.png').stat().st_size > 1000


def test_decoy_samples_score_where_a_route_puts_one_class_without_the_carriers(tmp_path):
    """P_control holds the carriers; a decoy sample adds reads of one class. A route with sequences is read without the
    carriers, so a carrier it places differently in the decoy sample does not count; tiny-count, without sequences,
    is scored by its classes minus P_control's, and leaves every decoy read unassigned."""
    carrier, trna = unitas_fixture.LET7, 'GCATTGGTGGTTCAGTGGTAGAATTCTCGC'
    unitas_project(tmp_path / 'quant', {'P_control': [(carrier, 10, ['let-7z-5p'])],
                              'P_decoy_tRNA-gtrnadb_1': [(carrier, 10, [LNC + ' (1-22)']), (trna, 4, ['5p-tR-half from tRNA-Gly-GCC-1-1 (1-30)'])]},
                   {'miRNA': {'P_control': 10}, 'lncRNA|nuclear': {'P_decoy_tRNA-gtrnadb_1': 10}, 'tRNA|nuclear': {'P_decoy_tRNA-gtrnadb_1': 4}})
    for sample in ('P_control', 'P_decoy_tRNA-gtrnadb_1'):
        write(tmp_path / 'benchmark/tinyrna' / sample / 'assigned_nt_len_dist.csv', 'Length,A,T,G,C\n22,0,10,0,0\n')
    samples = ['P_control', 'P_decoy_tRNA-gtrnadb_1']
    base = {'P_control': {22: 10}, 'P_decoy_tRNA-gtrnadb_1': {22: 10, 30: 5}}  # one decoy read no route annotates
    rows, states, counts, _, _ = classes.summarize(tmp_path / 'quant', ['unitas', 'tinyrna'], samples)
    detail, summary = classes.decoy_scores(tmp_path / 'quant', rows, states, base, counts, ['unitas', 'tinyrna'], samples, {carrier})
    score = {(m, o): v for m, s, o, v in summary if s == 'tRNA-gtrnadb'}
    assert score[('unitas', 'right class')] == 80.0 and score[('unitas', 'unassigned')] == 20.0
    assert score[('unitas', 'other class')] == 0 and score[('unitas', 'miRNA')] == 0  # the carrier's lncRNA left out
    assert score[('tinyrna', 'right class')] == 'n/r' and score[('tinyrna', 'unassigned')] == 100.0
    assert ('unitas', 'tRNA-gtrnadb', 'tRNA', 4.0, 80.0) in detail
    table = '\n'.join(classes.decoy_lines(summary, ['unitas', 'tinyrna']))
    assert '| tRNA-gtrnadb (tRNA) | 80.0 | n/r |' in table
    assert classes.decoy_scores(tmp_path / 'quant', rows, states, base, counts, ['unitas'], ['P_control'], {carrier}) == ([], [])


def test_lumped_decoy_reads_are_shown_beside_the_right_class():
    summary = [('mirge3', 'Y_RNA-ensembl', o, v) for o, v in
               (('right class', 0.0), ('lumped', 100.0), ('miRNA', 0.0), ('other class', 0.0), ('unassigned', 0.0))]
    assert '| Y_RNA-ensembl (misc ncRNA) | 0.0 (+100.0 lumped) |' in '\n'.join(classes.decoy_lines(summary, ['mirge3']))


def test_a_decoy_source_is_also_scored_by_part_for_routes_with_sequences(tmp_path):
    """RefSeq's rRNA decoys mix mature rRNA and pre-rRNA spacers; each part is scored without the other's sequences."""
    carrier, mature, spacer = unitas_fixture.LET7, 'TACCTGGTTGATCCTGCCAGTAGCAT', 'CGCGCCCCGCTTCTTCGGTCGCG'
    unitas_project(tmp_path / 'quant', {'P_control': [(carrier, 10, ['let-7z-5p'])],
                              'P_decoy_rRNA-refseq_1': [(carrier, 10, ['let-7z-5p']), (mature, 3, ['rRNA|Rn18s-{}09.1 (1-26)'.format(G)])]},
                   {'miRNA': {'P_control': 10, 'P_decoy_rRNA-refseq_1': 10}, 'rRNA|nuclear': {'P_decoy_rRNA-refseq_1': 3}})
    samples = ['P_control', 'P_decoy_rRNA-refseq_1']
    base = {'P_control': {22: 10}, 'P_decoy_rRNA-refseq_1': {22: 10, 26: 3, 23: 2}}
    parts = {'rRNA-refseq': {'18S': {'P_decoy_rRNA-refseq_1': {mature: 3}},
                             'spacers': {'P_decoy_rRNA-refseq_1': {spacer: 2}}}}
    rows, states, counts, _, _ = classes.summarize(tmp_path / 'quant', ['unitas'], samples)
    _, summary = classes.decoy_scores(tmp_path / 'quant', rows, states, base, counts, ['unitas'], samples, {carrier}, parts)
    score = {(s, o): v for _, s, o, v in summary}
    assert score[('rRNA-refseq', 'right class')] == 60.0
    assert score[('rRNA-refseq 18S', 'right class')] == 100.0 and score[('rRNA-refseq spacers', 'unassigned')] == 100.0
    table = '\n'.join(classes.decoy_lines(summary, ['unitas']))
    assert table.index('| rRNA-refseq (rRNA) | 60.0 |') < table.index('| rRNA-refseq 18S (rRNA) | 100.0 |')
    assert [classes.decoy_part('rRNA-refseq', o) for o in ('ITS1:fragment', '5.8S:fragment', '28S:x', 'other')] == [
        'spacers', '5.8S', '28S', None]
    assert [classes.decoy_part('tRNA-gtrnadb', o) for o in ('tRNA-Val-CAC-1-2:5p_tRF', 'tRNA-Gly-GCC-1-1:m1A58', 'x:3p_half')] == [
        "5' tRF", 'modified (m1G9, m1A58)', "3' half"]
    assert [classes.decoy_part('rRNA-ensembl', o) for o in ('RNA5SP12:fragment', '5_8S_rRNA:fragment', 'MT-RNR2:fragment')] == [
        '5S', '5.8S', 'mitochondrial']


def test_tesmall_without_its_rrna_bam_is_not_scored_on_the_decoys(tmp_path):
    for sample in ('P_control', 'P_decoy_rRNA-refseq_1'):
        write(tmp_path / f'benchmark/tesmall/{sample}/{sample}.anno.rlen.info', 'rlen\tmiRNA\n22\t10\n')
    samples = ['P_control', 'P_decoy_rRNA-refseq_1']
    base = {'P_control': {22: 10}, 'P_decoy_rRNA-refseq_1': {22: 10, 30: 5}}
    rows, states, counts, _, _ = classes.summarize(tmp_path / 'quant', ['tesmall'], samples)
    _, summary = classes.decoy_scores(tmp_path / 'quant', rows, states, base, counts, ['tesmall'], samples, set())
    assert {v for _, _, _, v in summary} == {'n/a'}  # not 100% unassigned
    table = '\n'.join(classes.decoy_lines(summary, ['tesmall']))
    assert '| rRNA-refseq (rRNA) | n/a |' in table and 'Decoy reads put in another class, %:' in table
