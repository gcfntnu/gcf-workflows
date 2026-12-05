"""biocore 2.0's scripts (#624) on synthetic data: the collapse, the priority reference, the assignment of each
sequence from featureCounts' per-alignment SAM (the priority alignment's records, usable records, miRNA first, added
sequences, majority-structured across loci, mitochondrial overlap, hairpin), and the project's tables with shared reads
split by one rule for all samples (#554)."""
import csv
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / 'smallrna/rules/quant/scripts'
sys.path.insert(0, str(SCRIPTS))

import biocore_assign  # noqa: E402
import rna_classes  # noqa: E402

READ = 'TGAGGTAGTAGGTTGTATAGTT'  # 22 nt
TRNA_READ = 'GCATTGGTGGTTCAGTGGTAGAATTCTCGCCTCCA'  # ends in CCA
# feature: (name, biotype, added, mature accession, reference, start, end)
FEATURES = {
    'MIMAT1@MI1': ('xx-let-7a-5p', 'mature_miRNA', '0', 'MIMAT1', '9', 101, 122),
    'MIMAT1@MI2': ('xx-let-7a-5p', 'mature_miRNA', '0', 'MIMAT1', '11', 501, 522),
    'MIMAT2@MI1': ('xx-let-7a-3p', 'mature_miRNA', '0', 'MIMAT2', '9', 140, 161),
    'GMIR1': ('MIR1', 'miRNA', '0', '', '9', 90, 170),
    'GHOST': ('HOST1', 'protein_coding', '0', '', '9', 1, 5000),
    'GLNC': ('LNC1', 'lncRNA', '0', '', '2', 1, 5000),
    'GSNO1': ('SNORD1', 'snoRNA', '0', '', '2', 1001, 1100),
    'GSNO2': ('SNORD2', 'snoRNA', '0', '', '3', 1001, 1100),
    'GSN': ('RNU1', 'snRNA', '0', '', '4', 1001, 1200),
    'GTRNA': ('TRNA1', 'tRNA', '0', '', '5', 1001, 1072),
    'tRNA-Gly-GCC-1': ('tRNA-Gly-GCC-1', 'tRNA', '1', '', 'tRNA-Gly-GCC-1', 1, 74),
    'RDNA_18S': ('18S', 'rRNA', '1', '', 'rDNA_45S', 3658, 5526),
    'GMTTV': ('MT-TV', 'Mt_tRNA', '0', '', 'MT', 1602, 1670),
    'GMTRNR2': ('MT-RNR2', 'Mt_rRNA', '0', '', 'MT', 1671, 3229),
}


def features():
    out = {}
    for feature, (name, biotype, added, accession, *_) in FEATURES.items():
        cls, level = rna_classes.classify(biotype, feature)
        out[feature] = biocore_assign.Feature(biotype, cls, level, accession, added == '1')
    return out


def sam(read, reference='9', position=101, cigar=None, md=None, score=0, flag=0, found=()):
    """One record of featureCounts' -R SAM: Bowtie 2's fields and tags (its own XS:i and XN:i included), then
    featureCounts' XS:Z, XN:i and XT:Z; AS written unsigned, as featureCounts writes a negative one."""
    if flag & 4:
        fields = [read, '4', '*', '0', '0', '*', '*', '0', '0', read, 'I' * len(read), 'YT:Z:UU',
                  'XS:Z:Unassigned_Unmapped']
        return '\t'.join(fields)
    tags = ['AS:i:{}'.format(score + 2 ** 32 if score < 0 else score), 'XS:i:-12', 'XN:i:0', 'XM:i:0',
            'MD:Z:{}'.format(md if md is not None else len(read)), 'YT:Z:UU']
    fc = ['XS:Z:Assigned', 'XN:i:{}'.format(len(found)), 'XT:Z:' + ','.join(found)] if found else ['XS:Z:Unassigned_NoFeatures']
    fields = [read, str(flag), reference, str(position), '255', cigar or '{}M'.format(len(read)), '*', '0', '0', read,
              'I' * len(read), *tags, *fc]
    return '\t'.join(fields)


def records(*lines):
    return [biocore_assign.Record(line) for line in lines]


def assign(*lines, spikein=()):
    saf = {f: [(start, end)] for f, (*_, reference, start, end) in FEATURES.items() if reference == 'MT'}
    added = {reference for f, (_, _, a, _, reference, *_) in FEATURES.items() if a == '1'}
    feats = features()
    return biocore_assign.assign(records(*lines), feats, rna_classes.level('mRNA'), 'MT', saf, added, records(*spikein))


def added_references():
    return {reference for f, (_, _, a, _, reference, *_) in FEATURES.items() if a == '1'}


def test_priority_records_join_with_an_arm_or_on_an_added_sequence_at_their_genome_position():
    genome = records(*[sam(READ, '2', 1000 + 50 * i, found=('GLNC',)) for i in range(100)])  # a capped read: no arm
    window = sam(READ, '9@51', 51, found=('MIMAT1@MI1',))  # genome 9:101, the arm
    merged, joined = biocore_assign.with_priority(genome, records(window), features(), added_references())
    assert joined == 1 and (merged[-1].reference, merged[-1].position) == ('9', 101)
    assert biocore_assign.assign(merged, features(), rna_classes.level('mRNA'), 'MT', {}, added_references())[2:4] == (
        ['MIMAT1'], ['miRNA'])
    # not joined: a window record without an arm, a locus the genome alignment has, an unaligned record
    for other in (sam(READ, '9@51', 1, found=('GHOST',)), sam(READ, '2', 1000, found=('GLNC',)), sam(READ, flag=4)):
        assert biocore_assign.with_priority(genome, records(other), features(), added_references())[1] == 0
    # an added sequence's record joins (features or not) and wins over the genomic ones
    trna = records(sam(TRNA_READ, 'tRNA-Gly-GCC-1', 40, found=('tRNA-Gly-GCC-1',)))
    merged, joined = biocore_assign.with_priority(records(sam(TRNA_READ, '2', 7, found=('GLNC',))), trna, features(), added_references())
    assert joined == 1
    assert biocore_assign.assign(merged, features(), rna_classes.level('mRNA'), 'MT', {}, added_references())[2:4] == (
        ['tRNA-Gly-GCC-1'], ['tRNA'])


def test_a_better_priority_record_makes_the_capped_genome_records_unusable():
    genome = records(*[sam(READ, '2', 1000 + 50 * i, md='5A16', score=-6, found=('GLNC',)) for i in range(100)])
    merged, _ = biocore_assign.with_priority(genome, records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',))), features(),
                                             added_references())
    assert biocore_assign.assign(merged, features(), rna_classes.level('mRNA'), 'MT', {}, added_references())[:3] == (
        'assigned', 'templated', ['MIMAT1'])


def test_a_gapped_genome_record_at_the_same_start_does_not_hide_an_ungapped_priority_record():
    gapped = records(sam(READ, '9', 101, cigar='10M1D12M', md='10^A12', score=-8, found=('MIMAT1@MI1',)))
    window = records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',)))
    merged, joined = biocore_assign.with_priority(gapped, window, features(), added_references())
    assert joined == 1
    assert biocore_assign.assign(merged, features(), rna_classes.level('mRNA'), 'MT', {}, added_references())[:3] == (
        'assigned', 'templated', ['MIMAT1'])
    # the same alignment is not added twice
    same = records(sam(READ, '9', 101, found=('MIMAT1@MI1',)))
    window = records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',)))  # with_priority moves a joined record in place
    assert biocore_assign.with_priority(same, window, features(), added_references())[1] == 0


def test_spikein_reads_count_first_by_their_usable_forward_records():
    arm = sam(READ, '9', 101, found=('MIMAT1@MI1',))
    assert assign(arm, spikein=[sam(READ, 'cal-2', 5), sam(READ, 'cal-1', 5)]) == (
        'assigned', 'templated', ['cal-1', 'cal-2'], ['spike-in', 'spike-in'], [])
    assert assign(sam(READ, flag=4), spikein=[sam(READ, 'cal-1', 5, md='20A0C0', score=-12)])[:4] == (
        'assigned', 'tails', ['cal-1'], ['spike-in'])
    # a reverse-strand record, or one with a mismatch away from the 3' end, is no spike-in read
    for other in (sam(READ, 'cal-1', 5, flag=16), sam(READ, 'cal-1', 5, md='5A16', score=-6), sam(READ, flag=4)):
        assert assign(arm, spikein=[other])[2:4] == (['MIMAT1'], ['miRNA'])


def test_featurecounts_tags_follow_the_aligners_own_and_a_negative_score_comes_back():
    record = records(sam(READ, score=-5, md='21A0', found=('GHOST', 'GMIR1')))[0]
    assert (record.score, record.md, record.features) == (-5, '21A0', ['GHOST', 'GMIR1'])
    assert records(sam(READ, found=()))[0].features == []


@pytest.mark.parametrize('flag, md, cigar, expected', [
    (0, '21A0', None, [0]),         # last base, forward strand
    (16, '0A21', None, [0]),        # the same base on the reverse strand: the alignment's first
    (0, '19A2', None, [2]),
    (0, '22', '10M1I11M', None),    # an insertion
    (0, '22', '1S21M', None),       # clipping
    (0, '10^A12', None, None),      # a deletion
])
def test_mismatches_are_counted_from_the_reads_3_end(flag, md, cigar, expected):
    assert records(sam(READ, flag=flag, md=md, cigar=cigar))[0].mismatches_from_3p() == expected


def test_templated_records_outrank_tails_and_mismatches_elsewhere_leave_a_read_unusable():
    status, form, candidates, *_ = assign(sam(READ, md='22', found=('GHOST',)),
                                          sam(READ, reference='2', md='22', found=('GLNC',)))
    assert (status, form) == ('assigned', 'templated')
    status, form, *_ = assign(sam(READ, md='20A0C0', score=-12, found=('GHOST',)))
    assert (status, form) == ('assigned', 'tails')
    # the best score decides: a lower-scoring templated-looking record does not exist, a better one on a tail wins
    status, form, candidates, *_ = assign(sam(READ, md='21A0', score=-6, found=('GHOST',)),
                                          sam(READ, reference='2', md='10A11', score=-12, found=('GLNC',)))
    assert (status, form, candidates) == ('assigned', 'tails', ['GHOST'])
    for md in ('18A3', '19A0C0G0'):  # 4th base from the end; three mismatches in the last three
        assert assign(sam(READ, md=md, score=-6, found=('GHOST',)))[0] == 'unusable'


def test_trna_rule_sets_aside_a_cca_end_and_allows_one_more_mismatch_on_trna_only():
    length = len(TRNA_READ)
    cca_and_one = '10A{}T0C0G0'.format(length - 14)  # an inner mismatch and the non-templated CCA
    status, form, candidates, classes, _ = assign(sam(TRNA_READ, 'tRNA-Gly-GCC-1', 1, md=cca_and_one, score=-24,
                                                      found=('tRNA-Gly-GCC-1',)))
    assert (status, form, candidates, classes) == ('assigned', 'trna', ['tRNA-Gly-GCC-1'], ['tRNA'])
    two_inner = '10A5C{}'.format(length - 17)
    assert assign(sam(TRNA_READ, 'tRNA-Gly-GCC-1', 1, md=two_inner, score=-12, found=('tRNA-Gly-GCC-1',)))[0] == 'unusable'
    assert assign(sam(TRNA_READ, '2', 1001, md=cca_and_one, score=-24, found=('GLNC',)))[0] == 'unusable'


def test_a_read_on_an_arm_is_a_mirna_read_by_its_mature_accessions_and_nothing_else():
    status, form, candidates, classes, arms = assign(
        sam(READ, '9', 101, found=('GHOST', 'GMIR1', 'MIMAT1@MI1')),
        sam(READ, '11', 501, found=('MIMAT1@MI2',)),
        sam(READ, '4', 1001, found=('GSN',)))
    assert (status, candidates, classes, arms) == ('assigned', ['MIMAT1'], ['miRNA'], ['MIMAT1@MI1', 'MIMAT1@MI2'])


def test_a_read_on_a_hairpin_but_on_no_arm_is_class_hairpin():
    status, form, candidates, classes, arms = assign(sam(READ, '9', 125, found=('GHOST', 'GMIR1')))
    assert (candidates, classes, arms) == (['GMIR1'], ['hairpin'], [])


def test_added_sequences_win_over_genomic_records_with_features_only():
    status, form, candidates, classes, _ = assign(sam(READ, 'rDNA_45S', 4000, found=('RDNA_18S',)),
                                                  sam(READ, '2', 1010, found=('GSNO1',)),
                                                  sam(READ, '2', 1010, found=('GSNO1',)))
    assert (candidates, classes) == (['RDNA_18S'], ['rRNA'])
    # an alignment without a feature (antisense to an added tRNA) is no locus
    status, form, candidates, classes, _ = assign(sam(READ, 'tRNA-Gly-GCC-1', 10, flag=16),
                                                  sam(READ, '2', 1010, found=('GSNO1',)))
    assert (candidates, classes) == (['GSNO1'], ['snoRNA'])


def test_structured_classes_outvote_hosts_the_majority_wins_and_ties_go_to_the_lower_level_then_share():
    hosts = [sam(READ, '9', 1000 + i, found=('GHOST',)) for i in range(3)]
    assert assign(*hosts, sam(READ, '2', 1010, found=('GLNC', 'GSNO1')))[2:4] == (['GSNO1'], ['snoRNA'])
    assert assign(sam(READ, '2', 1010, found=('GSNO1',)), sam(READ, '3', 1010, found=('GSNO2',)),
                  sam(READ, '5', 1010, found=('GTRNA',)))[2:4] == (['GSNO1', 'GSNO2'], ['snoRNA', 'snoRNA'])
    assert assign(sam(READ, '2', 1010, found=('GSNO1',)), sam(READ, '5', 1010, found=('GTRNA',))
                  )[2:4] == (['GTRNA'], ['tRNA'])
    assert assign(sam(READ, '2', 1010, found=('GSNO1',)), sam(READ, '4', 1010, found=('GSN',))
                  )[2:4] == (['GSN', 'GSNO1'], ['snRNA', 'snoRNA'])
    assert assign(*hosts, sam(READ, '2', 1010, found=('GLNC',)))[2:4] == (['GHOST'], ['mRNA'])


def test_mitochondrial_features_are_narrowed_to_the_one_covering_most_of_the_read():
    # 20 of 22 bases in MT-RNR2, 2 in MT-TV
    assert assign(sam(READ, 'MT', 1669, found=('GMTTV', 'GMTRNR2')))[2:4] == (['GMTRNR2'], ['rRNA'])
    assert assign(sam(READ, 'MT', 1640, found=('GMTTV', 'GMTRNR2')))[2:4] == (['GMTTV'], ['tRNA'])


def test_unaligned_unusable_and_no_feature_reads_have_their_status():
    assert assign(sam(READ, flag=4))[0] == 'unaligned'
    assert assign(sam(READ, md='5A16', score=-6, found=('GHOST',)))[0] == 'unusable'
    assert assign(sam(READ, '7', 10))[:2] == ('no feature', 'templated')


def write_features(path):
    header = ['feature', 'name', 'biotype', 'source', 'added', 'mature_sequence', 'copy_of', 'mirbase_accession',
              'mirbase_hairpin', 'mirbase_hairpin_accession']
    rows = ['\t'.join([f, name, biotype, 'synthetic', added, '', '', accession, '', '']) for f, (name, biotype, added, accession, *_) in FEATURES.items()]
    (path / 'features.tsv').write_text('\t'.join(header) + '\n' + '\n'.join(rows) + '\n')
    saf = ['\t'.join([f, reference, str(start), str(end), '+']) for f, (*_, reference, start, end) in FEATURES.items()]
    (path / 'features.saf').write_text('GeneID\tChr\tStart\tEnd\tStrand\n' + '\n'.join(saf) + '\n')


def run(script, *args):
    return subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)], capture_output=True, text=True)


def run_assign(tmp_path, sam_lines, counts, spikein=None, priority=None):
    """The assignment script on synthetic SAMs; the priority SAM defaults to every read unaligned, in sam_lines' order."""
    write_features(tmp_path)
    (tmp_path / 'annotated.sam').write_text(''.join(line + '\n' for line in sam_lines))
    if priority is None:
        priority = [sam(read, flag=4) for read in dict.fromkeys(line.split('\t', 1)[0] for line in sam_lines)]
    (tmp_path / 'priority.sam').write_text(''.join(line + '\n' for line in priority))
    (tmp_path / 'collapsed.tsv').write_text('sequence\treads\n' + ''.join('{}\t{}\n'.format(*c) for c in counts))
    extra = ['--priority-sam', tmp_path / 'priority.sam']
    if spikein is not None:
        (tmp_path / 'spikein.sam').write_text(''.join(line + '\n' for line in spikein))
        extra += ['--spikein-sam', tmp_path / 'spikein.sam']
    return run('biocore_assign.py', '--sam', tmp_path / 'annotated.sam', '--counts', tmp_path / 'collapsed.tsv',
               '--features', tmp_path / 'features.tsv', '--saf', tmp_path / 'features.saf', '--classes', rna_classes.TSV,
               '--mt-sequence', 'MT', *extra, '--output', tmp_path / 'assigned.tsv.gz')


def read_assigned(path):
    with gzip.open(path, 'rt', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def test_assign_writes_one_row_per_sequence_in_the_collapsed_order(tmp_path):
    other = 'ACGTACGTACGTACGTACGTAC'
    result = run_assign(tmp_path, [sam(READ, '9', 101, found=('MIMAT1@MI1',)), sam(READ, '11', 501, found=('MIMAT1@MI2',)),
                                   sam(other, flag=4)], [(READ, 7), (other, 2)])
    assert result.returncode == 0, result.stderr
    rows = read_assigned(tmp_path / 'assigned.tsv.gz')
    assert [(r['sequence'], r['reads'], r['status'], r['records'], r['candidates'], r['arms']) for r in rows] == [
        (READ, '7', 'assigned', '2', 'MIMAT1', 'MIMAT1@MI1,MIMAT1@MI2'), (other, '2', 'unaligned', '0', '', '')]


def test_assign_stops_when_alignments_and_counts_are_out_of_step(tmp_path):
    other = 'ACGTACGTACGTACGTACGTAC'
    result = run_assign(tmp_path, [sam(other, flag=4), sam(READ, found=('GHOST',))], [(READ, 7), (other, 2)])
    assert result.returncode != 0 and 'is not the next sequence' in result.stderr
    result = run_assign(tmp_path, [sam(READ, found=('GHOST',)), sam(other, flag=4), sam(READ, found=('GHOST',))],
                        [(READ, 7), (other, 2)])
    assert result.returncode != 0 and 'are not together' in result.stderr
    result = run_assign(tmp_path, [sam(READ, found=('GHOST',))], [(READ, 7), (other, 2)])
    assert result.returncode != 0 and 'has no records' in result.stderr
    result = run_assign(tmp_path, [sam(READ, found=('GNONE',))], [(READ, 7)])
    assert result.returncode != 0 and 'not in the feature table' in result.stderr


def test_assign_reads_the_spikein_alignments_in_step(tmp_path):
    other = 'ACGTACGTACGTACGTACGTAC'
    genome = [sam(READ, found=('GHOST',)), sam(other, flag=4)]
    result = run_assign(tmp_path, genome, [(READ, 7), (other, 2)], spikein=[sam(READ, flag=4), sam(other, 'cal-1', 3)])
    assert result.returncode == 0, result.stderr
    assert [(r['status'], r['candidate_classes']) for r in read_assigned(tmp_path / 'assigned.tsv.gz')] == [
        ('assigned', 'mRNA'), ('assigned', 'spike-in')]
    result = run_assign(tmp_path, genome, [(READ, 7), (other, 2)], spikein=[sam(other, 'cal-1', 3), sam(READ, flag=4)])
    assert result.returncode != 0 and 'is not the next read' in result.stderr
    result = run_assign(tmp_path, genome[:1], [(READ, 7)], spikein=[sam(READ, flag=4), sam(other, 'cal-1', 3)])
    assert result.returncode != 0 and 'is not in' in result.stderr
    # an empty (truncated) spike-in SAM is out of step too, not a sample without spike-ins
    result = run_assign(tmp_path, genome, [(READ, 7), (other, 2)], spikein=[])
    assert result.returncode != 0 and 'is not the next read' in result.stderr


def test_assign_reads_the_priority_alignments_in_step(tmp_path):
    other = 'ACGTACGTACGTACGTACGTAC'
    genome = [sam(READ, '2', 1000, found=('GLNC',)), sam(other, flag=4)]
    priority = [sam(READ, '9@51', 51, found=('MIMAT1@MI1',)), sam(other, flag=4)]
    result = run_assign(tmp_path, genome, [(READ, 7), (other, 2)], priority=priority)
    assert result.returncode == 0, result.stderr
    rows = read_assigned(tmp_path / 'assigned.tsv.gz')
    assert [(r['candidates'], r['records'], r['priority_records']) for r in rows] == [('MIMAT1', '1', '1'), ('', '0', '0')]
    result = run_assign(tmp_path, genome, [(READ, 7), (other, 2)], priority=priority[::-1])
    assert result.returncode != 0 and 'is not the next read' in result.stderr
    result = run_assign(tmp_path, genome[:1], [(READ, 7)], priority=priority)
    assert result.returncode != 0 and 'is not in' in result.stderr
    result = run_assign(tmp_path, genome, [(READ, 7), (other, 2)], priority=[])
    assert result.returncode != 0 and 'is not the next read' in result.stderr


def write_genome(path, lengths):
    """A synthetic FASTA with sequences of the given lengths (a different base pattern each), 60 bases a line."""
    sequences = {}
    with open(path, 'w') as fh:
        for i, (name, length) in enumerate(lengths.items()):
            sequences[name] = ''.join('ACGT'[(j * (i + 1) + j // 7) % 4] for j in range(length))
            fh.write('>{} description\n'.format(name))
            fh.write(''.join(sequences[name][k:k + 60] + '\n' for k in range(0, length, 60)))
    return sequences


def test_priority_reference_holds_the_added_sequences_and_merged_clipped_windows_around_the_arms(tmp_path):
    write_features(tmp_path)
    genome = write_genome(tmp_path / 'genome.fa', {'9': 1000, '11': 560, '2': 6000, 'tRNA-Gly-GCC-1': 80,
                                                   'rDNA_45S': 6000, 'MT': 4000})
    result = run('biocore_priority.py', '--fasta', tmp_path / 'genome.fa', '--features', tmp_path / 'features.tsv',
                 '--saf', tmp_path / 'features.saf', '--flank', 50, '--out-fasta', tmp_path / 'priority.fa',
                 '--out-saf', tmp_path / 'priority.saf')
    assert result.returncode == 0, result.stderr
    fasta = dict(zip(*[iter((tmp_path / 'priority.fa').read_text().split())] * 2))
    # the arms at 9:101-122 and 9:140-161 share one window, 11:501-522's is clipped at the sequence's end
    assert set(fasta) == {'>9@51', '>11@451', '>tRNA-Gly-GCC-1', '>rDNA_45S'}
    assert fasta['>9@51'] == genome['9'][50:211] and fasta['>11@451'] == genome['11'][450:560]
    assert fasta['>tRNA-Gly-GCC-1'] == genome['tRNA-Gly-GCC-1']
    with open(tmp_path / 'priority.saf', newline='') as fh:
        saf = {r['GeneID']: (r['Chr'], r['Start'], r['End']) for r in csv.DictReader(fh, delimiter='\t')}
    # every feature overlapping a window, clipped to it: the hairpin and the host gene at 9:1-5000 too
    assert saf == {'MIMAT1@MI1': ('9@51', '51', '72'), 'MIMAT2@MI1': ('9@51', '90', '111'), 'MIMAT1@MI2': ('11@451', '51', '72'),
                   'GMIR1': ('9@51', '40', '120'), 'GHOST': ('9@51', '1', '161'),
                   'tRNA-Gly-GCC-1': ('tRNA-Gly-GCC-1', '1', '74'), 'RDNA_18S': ('rDNA_45S', '3658', '5526')}
    # an arm's window position comes back to the genome by with_priority's conversion
    window = records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',)))
    merged, _ = biocore_assign.with_priority([], window, features(), added_references())
    assert (merged[0].reference, merged[0].position) == ('9', 101)


def test_priority_reference_stops_without_a_sequence_it_needs(tmp_path):
    write_features(tmp_path)
    write_genome(tmp_path / 'genome.fa', {'9': 1000, 'tRNA-Gly-GCC-1': 80, 'rDNA_45S': 6000})
    result = run('biocore_priority.py', '--fasta', tmp_path / 'genome.fa', '--features', tmp_path / 'features.tsv',
                 '--saf', tmp_path / 'features.saf', '--flank', 50, '--out-fasta', tmp_path / 'priority.fa',
                 '--out-saf', tmp_path / 'priority.saf')
    assert result.returncode != 0 and 'no sequence 11' in result.stderr and not (tmp_path / 'priority.fa').exists()


def test_assign_of_a_sample_without_reads_writes_the_header_only(tmp_path):
    result = run_assign(tmp_path, [], [], spikein=[])
    assert result.returncode == 0, result.stderr
    assert read_assigned(tmp_path / 'assigned.tsv.gz') == []


def test_collapse_names_each_sequence_by_itself_most_reads_first(tmp_path):
    fastq = tmp_path / 'reads.fastq.gz'
    with gzip.open(fastq, 'wt') as fh:
        for i, sequence in enumerate(['CCCC', 'AAAA', 'GGGG', 'AAAA', 'GGGG']):
            fh.write('@r{}\n{}\n+\nIIII\n'.format(i, sequence.lower() if i == 4 else sequence))
    result = run('biocore_collapse.py', '--fastq', fastq, '--fasta', tmp_path / 'c.fa', '--counts', tmp_path / 'c.tsv')
    assert result.returncode == 0, result.stderr
    assert (tmp_path / 'c.fa').read_text() == '>AAAA\nAAAA\n>GGGG\nGGGG\n>CCCC\nCCCC\n'
    assert (tmp_path / 'c.tsv').read_text() == 'sequence\treads\nAAAA\t2\nGGGG\t2\nCCCC\t1\n'
    (tmp_path / 'empty.fastq').write_text('')
    result = run('biocore_collapse.py', '--fastq', tmp_path / 'empty.fastq', '--fasta', tmp_path / 'e.fa', '--counts', tmp_path / 'e.tsv')
    assert result.returncode == 0, result.stderr
    assert ((tmp_path / 'e.fa').read_text(), (tmp_path / 'e.tsv').read_text()) == ('', 'sequence\treads\n')
    (tmp_path / 'cut.fastq').write_text('@r1\nACGT\n+\n')
    result = run('biocore_collapse.py', '--fastq', tmp_path / 'cut.fastq', '--fasta', tmp_path / 'x.fa', '--counts', tmp_path / 'x.tsv')
    assert result.returncode != 0 and 'not whole FASTQ records' in result.stderr


def write_assigned(path, rows):
    with gzip.open(path, 'wt') as fh:
        fh.write('\t'.join(biocore_assign.COLUMNS) + '\n')
        for sequence, reads, status, candidates, classes in rows:
            form = 'templated' if status in ('assigned', 'no feature') else ''
            fh.write('\t'.join([sequence, str(reads), status, form, '1', candidates, classes, '']) + '\n')


def read_table(path):
    lines = [line.split('\t') for line in path.read_text().splitlines()]
    return lines[0], {tuple(row[:-2]) if len(row) > 3 else row[0]: row[-2:] for row in lines[1:]}


def test_tables_share_a_read_by_its_candidates_reads_alone_over_all_samples(tmp_path):
    write_features(tmp_path)
    # MIMAT1 has 30 + 0 reads alone and MIMAT2 0 + 10: the shared sequence splits 3:1 in both samples
    write_assigned(tmp_path / 'a.tsv.gz', [('AAA', 30, 'assigned', 'MIMAT1', 'miRNA'),
                                           ('CCC', 8, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA'),
                                           ('GGG', 6, 'assigned', 'GSNO1,GSNO2', 'snoRNA,snoRNA'),
                                           ('TTT', 5, 'unaligned', '', '')])
    write_assigned(tmp_path / 'b.tsv.gz', [('ACA', 10, 'assigned', 'MIMAT2', 'miRNA'),
                                           ('CCC', 4, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA'),
                                           ('GTG', 3, 'no feature', '', '')])
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv')}
    result = run('biocore_tables.py', '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz', '--samples', 'S1', 'S2',
                 '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV, '--mir-counts', out['mir.tsv'],
                 '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'])
    assert result.returncode == 0, result.stderr
    header, mir = read_table(out['mir.tsv'])
    assert header == ['mirna_id', 'S1', 'S2']
    assert mir == {'xx-let-7a-5p': ['36', '3'], 'xx-let-7a-3p': ['2', '11']}
    header, iso = read_table(out['iso.tsv'])
    assert header == ['mirna_id', 'sequence', 'form', 'S1', 'S2']
    assert iso[('xx-let-7a-5p', 'CCC', 'templated')] == ['6', '3']
    header, classes = read_table(out['classes.tsv'])
    # snoRNAs without reads alone share equally; every sample's column sums to its reads
    assert classes['miRNA'] == ['38', '14'] and classes['snoRNA'] == ['6', '0'] and classes['hairpin'] == ['0', '0']
    assert classes['unaligned'] == ['5', '0'] and classes['no feature'] == ['0', '3']
    assert [sum(float(v[i]) for v in classes.values()) for i in (0, 1)] == [49, 17]
    assert list(classes)[-3:] == ['no feature', 'unusable', 'unaligned'] and 'spike-in' not in classes


def test_tables_keep_a_spikein_named_like_a_mature_accession_out_of_the_mirna_shares(tmp_path):
    write_features(tmp_path)
    (tmp_path / 'spikein.fa').write_text('>MIMAT1\nACGT\n')
    # MIMAT1 has no miRNA reads alone, only the spike-in of that name: the shared sequence goes to MIMAT2
    write_assigned(tmp_path / 'a.tsv.gz', [('AAA', 90, 'assigned', 'MIMAT1', 'spike-in'),
                                           ('GGG', 1, 'assigned', 'MIMAT2', 'miRNA'),
                                           ('CCC', 4, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA')])
    write_assigned(tmp_path / 'b.tsv.gz', [('TTT', 1, 'unaligned', '', '')])
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv', 'spike.tsv')}
    result = run('biocore_tables.py', '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz', '--samples', 'S1', 'S2',
                 '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV, '--mir-counts', out['mir.tsv'],
                 '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'],
                 '--spikein-fasta', tmp_path / 'spikein.fa', '--spikein-counts', out['spike.tsv'])
    assert result.returncode == 0, result.stderr
    assert read_table(out['mir.tsv'])[1] == {'xx-let-7a-5p': ['0', '0'], 'xx-let-7a-3p': ['5', '0']}
    assert read_table(out['spike.tsv'])[1] == {'MIMAT1': ['90', '0']}


def test_tables_count_spikeins_with_every_spikein_of_the_project(tmp_path):
    write_features(tmp_path)
    (tmp_path / 'spikein.fa').write_text('>cal-1 calibrator\nACGT\n>cal-2\nTTTT\n>cal-3\nGGGG\n')
    write_assigned(tmp_path / 'a.tsv.gz', [('AAA', 6, 'assigned', 'cal-1', 'spike-in'),
                                           ('CCC', 4, 'assigned', 'cal-1,cal-2', 'spike-in,spike-in'),
                                           ('GGG', 5, 'assigned', 'MIMAT1', 'miRNA')])
    write_assigned(tmp_path / 'b.tsv.gz', [('TTT', 2, 'assigned', 'cal-2', 'spike-in')])
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv', 'spike.tsv')}
    args = ['--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz', '--samples', 'S1', 'S2', '--features', tmp_path / 'features.tsv',
            '--classes', rna_classes.TSV, '--mir-counts', out['mir.tsv'], '--isomir-counts', out['iso.tsv'],
            '--class-counts', out['classes.tsv']]
    result = run('biocore_tables.py', *args, '--spikein-fasta', tmp_path / 'spikein.fa', '--spikein-counts', out['spike.tsv'])
    assert result.returncode == 0, result.stderr
    header, spike = read_table(out['spike.tsv'])
    # CCC splits by cal-1's and cal-2's reads alone over both samples, 6:2
    assert header == ['spikein', 'S1', 'S2'] and spike == {'cal-1': ['9', '0'], 'cal-2': ['1', '2'], 'cal-3': ['0', '0']}
    header, classes = read_table(out['classes.tsv'])
    assert classes['spike-in'] == ['10', '2'] and list(classes)[-4:] == ['spike-in', 'no feature', 'unusable', 'unaligned']
    # spike-in reads without the project's spike-ins stop
    result = run('biocore_tables.py', *args)
    assert result.returncode != 0 and 'class spike-in' in result.stderr
