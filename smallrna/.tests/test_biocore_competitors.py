"""biocore 2.0's competing-origin evidence (#693) on synthetic data: which reads are in scope, the competitors of their
qualifying records (same or distinct locus, added or genomic, contained or partial, tRNA body or flank, inside or
outside the usable set), independence from the assignment's outcome, and the project's summary per mature, sample and
layer with the reads' shares, each read once per column and the cap as a column of its own."""
import csv
import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'smallrna/rules/quant/scripts'))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import biocore_assign  # noqa: E402
import biocore_competitors  # noqa: E402
import mirgff3  # noqa: E402
import rna_classes  # noqa: E402
import test_biocore_assign as ta  # noqa: E402
import test_mirgff3 as tm  # noqa: E402

READ = ta.READ  # 22 nt
sam = ta.sam
# feature: (biotype, added, mature accession, reference, start, end)
FEATURES = {
    'MIMAT1@MI1': ('mature_miRNA', '0', 'MIMAT1', '9', 101, 122),
    'GMIR1': ('miRNA', '0', '', '9', 90, 170),
    'GSNOH': ('snoRNA', '0', '', '9', 80, 200),  # holds the hairpin: a same-locus competitor
    'GHOST': ('protein_coding', '0', '', '9', 1, 5000),  # a host class: never a competitor
    'GSN': ('snRNA', '0', '', '4', 1001, 1200),
    'GSNO2': ('snoRNA', '0', '', '3', 1001, 1010),  # shorter than the read: partial overlap
    'GLNC': ('lncRNA', '0', '', '2', 1, 5000),
    'GTRNA': ('tRNA', '0', '', '5', 1001, 1072),
    'MIMAT5@MI5': ('mature_miRNA', '0', 'MIMAT5', '5', 1010, 1031),  # an arm inside the tRNA gene's body
    'RDNA_18S': ('rRNA', '1', '', 'rDNA_45S', 3658, 5526),
}
TRNA_PARTS = {'GTRNA': ('5', [(1001, 1072)], [(951, 1000), (1001, 1072), (1073, 1090)])}


def reference():
    features = {}
    for f, (biotype, added, accession, *_) in FEATURES.items():
        cls, level = rna_classes.classify(biotype, f)
        features[f] = biocore_assign.Feature(biotype, cls, level, accession, added == '1')
    rows = {(f, ref): [(start, end)] for f, (*_, ref, start, end) in FEATURES.items()}
    rows[('GTRNA', '5')] = TRNA_PARTS['GTRNA'][2]
    arms = {f: [(ref, start, end, '+')] for f, (biotype, _, _, ref, start, end) in FEATURES.items() if biotype == 'mature_miRNA'}
    return biocore_competitors.Reference(features, rna_classes.level('mRNA'), {'rDNA_45S'}, arms, TRNA_PARTS, rows)


def competitors(*lines):
    """(feature, source, locus, contained, trna_part, rule) of each competitor row of one read's records."""
    rows = biocore_competitors.competitors([biocore_assign.Record(line) for line in lines], reference())
    return sorted((r[0], r[2], r[3], r[4], r[5], r[6]) for r in rows)


def outcome(*lines):
    ref = reference()
    return biocore_assign.assign([biocore_assign.Record(line) for line in lines], ref.features, ref.structured, 'MT', {}, ref.added,
                                 ref.arm_spans, ref.trna_parts)


ARM = sam(READ, '9', 101, found=('MIMAT1@MI1', 'GMIR1', 'GSNOH', 'GHOST'))


def test_a_hairpin_inside_a_snorna_competes_at_the_same_locus_and_a_host_class_does_not():
    assert competitors(ARM) == [('GSNOH', 'genomic', 'same', '1', '', 'usable')]
    assert outcome(ARM)[3] == ['miRNA']  # the assignment is unchanged by the evidence


def test_competitors_at_distinct_loci_are_genomic_or_on_an_added_sequence():
    assert competitors(ARM, sam(READ, '4', 1050, found=('GSN',)), sam(READ, 'rDNA_45S', 4000, found=('RDNA_18S',))) == [
        ('GSN', 'genomic', 'distinct', '1', '', 'usable'), ('GSNOH', 'genomic', 'same', '1', '', 'usable'),
        ('RDNA_18S', 'added', 'distinct', '1', '', 'usable')]
    # an arm read with no structured feature on its records has no competitor; one in scope is read alone
    assert competitors(sam(READ, '9', 101, found=('MIMAT1@MI1', 'GMIR1')), sam(READ, '2', 300, found=('GLNC',))) == []


def test_reads_without_a_qualifying_arm_or_mirna_gene_are_out_of_scope():
    assert competitors(sam(READ, '4', 1050, found=('GSN',)), sam(READ, '2', 300, found=('GLNC',))) == []
    # an arm record that qualifies under no rule (a mismatch outside the tail) does not bring the read into scope
    assert competitors(sam(READ, '4', 1050, found=('GSN',)), sam(READ, '9', 101, md='5A16', score=-6, found=('MIMAT1@MI1',))) == []
    # nor does a gapped arm record
    assert competitors(sam(READ, '4', 1050, found=('GSN',)),
                       sam(READ, '9', 101, cigar='10M1D12M', md='10^A12', score=-8, found=('MIMAT1@MI1',))) == []


def test_a_mirna_gene_without_an_arm_brings_its_read_into_scope():
    hairpin = sam(READ, '9', 140, found=('GMIR1', 'GSNOH'))
    assert competitors(hairpin) == [('GSNOH', 'genomic', 'same', '1', '', 'usable')]
    assert outcome(hairpin)[3] == ['hairpin']


def test_containment_and_trna_body_or_flank():
    # GTRNA: leader 951-1000, body 1001-1072, trailer 1073-1090
    body_and_trailer = sam(READ, '5', 1060, found=('GTRNA',))  # 1060-1081: held by the gene's rows
    trailer_partly = sam(READ, '5', 1075, found=('GTRNA',))  # 1075-1096: past the trailer
    short = sam(READ, '3', 1000, found=('GSNO2',))  # 1000-1021 over a 10-nt feature
    assert competitors(ARM, body_and_trailer, trailer_partly, short) == [
        ('GSNO2', 'genomic', 'distinct', '0', '', 'usable'), ('GSNOH', 'genomic', 'same', '1', '', 'usable'),
        ('GTRNA', 'genomic', 'distinct', '0', 'flank', 'usable'), ('GTRNA', 'genomic', 'distinct', '1', 'body', 'usable')]


def test_records_outside_the_usable_set_name_the_rule_they_passed():
    tails = sam(READ, '4', 1050, md='20A1', score=-6, found=('GSN',))  # a mismatch in the last 3 bases
    trna = sam(READ, '5', 1020, md='10A11', score=-6, found=('GTRNA', 'GHOST'))  # one mismatch on the tRNA body
    elsewhere = sam(READ, '3', 1001, md='5A16', score=-6, found=('GSNO2',))  # a mismatch outside the tail, not tRNA
    assert competitors(ARM, tails, trna, elsewhere) == [
        ('GSN', 'genomic', 'distinct', '1', '', 'tails'), ('GSNOH', 'genomic', 'same', '1', '', 'usable'),
        ('GTRNA', 'genomic', 'distinct', '1', 'body', 'trna')]


def test_tail_records_in_the_usable_set_are_usable_whatever_their_match():
    arm_tail = sam(READ, '9', 101, md='20A1', score=-6, found=('MIMAT1@MI1', 'GMIR1', 'GSNOH'))
    snrna_tail = sam(READ, '4', 1050, md='20A1', score=-6, found=('GSN',))
    assert outcome(arm_tail, snrna_tail)[1] == 'tails'
    assert competitors(arm_tail, snrna_tail) == [('GSN', 'genomic', 'distinct', '1', '', 'usable'),
                                                 ('GSNOH', 'genomic', 'same', '1', '', 'usable')]


def test_a_multi_copy_competitor_has_a_row_per_record():
    copies = [sam(READ, '4', start, found=('GSN',)) for start in (1020, 1050, 1080, 1110, 1140)]
    rows = biocore_competitors.competitors([biocore_assign.Record(line) for line in [ARM] + copies], reference())
    assert sorted((r[0], r[8]) for r in rows if r[0] == 'GSN') == [('GSN', str(start)) for start in (1020, 1050, 1080, 1110, 1140)]


def test_an_arm_on_a_trna_rule_record_brings_the_read_into_scope():
    best = sam(READ, '4', 1050, found=('GSN',))
    on_arm = sam(READ, '5', 1010, md='10A11', score=-6, found=('MIMAT5@MI5', 'GTRNA'))  # qualifies by the tRNA rule alone
    assert outcome(best, on_arm)[3] == ['snRNA']
    assert competitors(best, on_arm) == [('GSN', 'genomic', 'distinct', '1', '', 'usable'),
                                         ('GTRNA', 'genomic', 'same', '1', 'body', 'trna')]


def test_a_read_assigned_elsewhere_with_a_qualifying_arm_record_is_in_scope():
    best = sam(READ, 'rDNA_45S', 4000, found=('RDNA_18S',))
    arm_tail = sam(READ, '9', 101, md='20A1', score=-6, found=('MIMAT1@MI1', 'GMIR1'))
    assert outcome(best, arm_tail)[3] == ['rRNA']
    assert competitors(best, arm_tail) == [('RDNA_18S', 'added', 'distinct', '1', '', 'usable')]


def test_a_usable_trna_rule_record_keeps_its_arm_as_in_the_assignment():
    inside = sam(READ, '5', 1010, md='10A11', score=-6, found=('MIMAT5@MI5', 'GTRNA'))
    assert outcome(inside)[:4] == ('assigned', 'trna', ['MIMAT5'], ['miRNA'])
    assert competitors(inside) == [('GTRNA', 'genomic', 'same', '1', 'body', 'usable')]


def test_covered_counts_each_base_once():
    assert biocore_competitors.covered([(1, 10), (5, 20), (30, 40)], 8, 35) == 13 + 6
    assert biocore_competitors.covered([], 1, 22) == 0


def write_gz(path, header, rows):
    with gzip.open(path, 'wt') as out:
        out.write('\t'.join(header) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))


def test_evidence_writes_rows_per_read_feature_and_record(tmp_path):
    ta.write_features(tmp_path)
    other = 'ACGTACGTACGTACGTACGTAC'
    lines = [sam(READ, '9', 101, found=('MIMAT1@MI1', 'GMIR1')), sam(READ, '4', 1050, found=('GSN',)), sam(other, flag=4)]
    (tmp_path / 'annotated.sam').write_text(''.join(line + '\n' for line in lines))
    priority = [sam(READ, 'rDNA_45S', 4000, found=('RDNA_18S',)), sam(other, flag=4)]
    (tmp_path / 'priority.sam').write_text(''.join(line + '\n' for line in priority))
    out = tmp_path / 'competitors.tsv.gz'
    args = ['evidence', '--sam', tmp_path / 'annotated.sam', '--priority-sam', tmp_path / 'priority.sam', '--features',
            tmp_path / 'features.tsv', '--saf', tmp_path / 'features.saf', '--classes', rna_classes.TSV, '--mt-sequence', 'MT',
            '--output', out]
    result = ta.run('biocore_competitors.py', *args)
    assert result.returncode == 0, result.stderr
    with gzip.open(out, 'rt') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    assert tuple(rows[0]) == biocore_competitors.COLUMNS
    assert rows[1:] == [[READ, 'GSN', 'snRNA', 'genomic', 'distinct', '1', '', 'usable', '4', '1050', '1071', '+'],
                        [READ, 'RDNA_18S', 'rRNA', 'added', 'distinct', '1', '', 'usable', 'rDNA_45S', '4000', '4021', '+']]
    # a priority SAM out of step stops
    (tmp_path / 'priority.sam').write_text(sam(other, flag=4) + '\n')
    result = ta.run('biocore_competitors.py', *args)
    assert result.returncode != 0 and 'not next in step' in result.stderr


def summary_inputs(tmp_path):
    canonical, beyond, tailed = tm.mature('5p'), tm.window('5p', -5, 0), tm.mature('3p') + tm.tail('3p', 0, 2)
    repeat = tm.window('3p', 0, -1)  # capped, with no competitor reported
    tiny = tm.window('3p', 1, 0)  # a share below 0.0005 with a competitor
    counted = [(canonical, 'm5', [10, 4], 'm5', 1), (beyond, 'm5', [2, 0], 'm5', 1), (tailed, 'm3', [0, 6], 'm3', 1),
               (repeat, 'm3', [3, 0], 'm3', 1), (tiny, 'm3', [0, 0.0001], 'm3', 1)]
    rows = mirgff3.isomir_rows(counted, tm.features(), {'hp': tm.HAIRPIN})
    mirgff3.write(tmp_path / 'route.gff', rows, ['S1', 'S2'], 'mirbase', '23.1', ['bowtie2 x'], [mirgff3.window_header()])
    hit = ['reference', '1', '22', '+']
    # the canonical read has two competitors (counted once); the beyond_limits read one outside the usable set
    s1 = [(canonical, 'GSNOH', 'snoRNA', 'genomic', 'same', 1, '', 'usable', *hit),
          (canonical, 'RDNA_18S', 'rRNA', 'added', 'distinct', 1, '', 'usable', *hit),
          (beyond, 'GSN', 'snRNA', 'genomic', 'distinct', 1, '', 'tails', *hit)]
    s2 = s1[:2] + [(tailed, 'GSN', 'snRNA', 'genomic', 'distinct', 1, '', 'usable', *hit),
                   (tiny, 'GSN', 'snRNA', 'genomic', 'distinct', 1, '', 'usable', *hit)]
    for name, rows_ in (('S1', s1), ('S2', s2)):
        write_gz(tmp_path / (name + '.competitors.tsv.gz'), biocore_competitors.COLUMNS, rows_)
    assigned = ('sequence', 'reads', 'status', 'form', 'records', 'candidates', 'candidate_classes', 'arms', 'priority_records')
    write_gz(tmp_path / 'S1.assigned.tsv.gz', assigned, [(canonical, 10, 'assigned', 'templated', 100, 'x', 'miRNA', 'x', 0),
                                                         (beyond, 2, 'assigned', 'templated', 3, 'x', 'miRNA', 'x', 0),
                                                         (repeat, 3, 'assigned', 'templated', 100, 'x', 'miRNA', 'x', 0)])
    write_gz(tmp_path / 'S2.assigned.tsv.gz', assigned, [(canonical, 4, 'assigned', 'templated', 2, 'x', 'miRNA', 'x', 0),
                                                         (tailed, 6, 'assigned', 'tails', 100, 'x', 'miRNA', 'x', 0)])
    return ['summary', '--gff', tmp_path / 'route.gff', '--assigned', tmp_path / 'S1.assigned.tsv.gz', tmp_path / 'S2.assigned.tsv.gz',
            '--competitors', tmp_path / 'S1.competitors.tsv.gz', tmp_path / 'S2.competitors.tsv.gz', '--max-records', 100,
            '--output', tmp_path / 'competitors.tsv']


def test_summary_counts_each_read_once_per_column_with_its_shares(tmp_path):
    args = summary_inputs(tmp_path)
    result = ta.run('biocore_competitors.py', *args[:-2], '--samples', 'S1', 'S2', *args[-2:])
    assert result.returncode == 0, result.stderr
    with open(tmp_path / 'competitors.tsv') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    assert tuple(rows[0]) == biocore_competitors.SUMMARY_COLUMNS
    table = {(r[0], r[1], r[2]): r[3:] for r in rows[1:]}
    # mirna, sample, layer: reads, competitor, added, same_locus, distinct_locus, outside_usable, capped, classes
    assert table['m5', 'S1', 'canonical'] == ['10', '10', '10', '10', '0', '0', '10', 'rRNA,snoRNA']
    assert table['m5', 'S1', 'all_forms'] == ['12', '10', '10', '10', '0', '2', '10', 'rRNA,snoRNA']
    assert table['m5', 'S2', 'templated_tails'] == ['4', '4', '4', '4', '0', '0', '0', 'rRNA,snoRNA']
    assert table['m3', 'S2', 'templated_tails'] == ['6.0001', '6.0001', '0', '0', '6.0001', '0', '6', 'snRNA']
    # a share below 0.0005 is written exactly, as the mirGFF3 writes it
    assert table['m3', 'S2', 'templated'] == ['0.0001', '0.0001', '0', '0', '0.0001', '0', '0', 'snRNA']
    # the cap without a competitor
    assert table['m3', 'S1', 'templated'] == ['3', '0', '0', '0', '0', '0', '3', '']
    # rows with reads only: the tailed read is in neither canonical nor templated, the capped one not canonical
    assert ('m3', 'S2', 'canonical') not in table and ('m3', 'S1', 'canonical') not in table


def test_summary_stops_when_the_samples_are_not_the_mirgff3s(tmp_path):
    args = summary_inputs(tmp_path)
    result = ta.run('biocore_competitors.py', *args[:-2], '--samples', 'S2', 'S1', *args[-2:])
    assert result.returncode != 0 and 'are not --samples' in result.stderr
