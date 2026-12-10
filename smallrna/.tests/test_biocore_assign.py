"""biocore 2.0's scripts (#624) on synthetic data: the collapse, the priority reference, the assignment of each
sequence from featureCounts' per-alignment SAM (the priority alignment's records, usable records, miRNA first, added
sequences, majority-structured across loci, mitochondrial overlap, hairpin) and its loci, the project's tables with shared
reads split by one rule for all samples (#554), the classes in the MuData writer's format v1 and the loci table, and the
mirGFF3 with the miRNA features (#628)."""
import csv
import gzip
import random
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / 'smallrna/rules/quant/scripts'
sys.path.insert(0, str(SCRIPTS))

import biocore_assign  # noqa: E402
import biocore_tables  # noqa: E402
import unitas_ncrna  # noqa: E402
import mirgff3  # noqa: E402
import rna_classes  # noqa: E402
import unitas_mirgff3  # noqa: E402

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


# GTRNA's leader and trailer (#679): (reference, [body], [every row]), as read_saf() gives them
TRNA_PARTS = {'GTRNA': ('5', [(1001, 1072)], [(951, 1000), (1001, 1072), (1073, 1090)])}


HAIRPIN_OF = {'MI1': ('xx-let-7a-1', 'MI1'), 'MI2': ('xx-let-7a-2', 'MI2')}  # an arm's miRBase hairpin, by its key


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


def arm_spans():
    """{arm feature: [(reference, start, end, strand)]} of FEATURES, as read_saf() reads them from the SAF."""
    return {f: [(reference, start, end, '+')] for f, (_, biotype, *_, reference, start, end) in FEATURES.items()
            if biotype == biocore_assign.ARM_BIOTYPE}


def assign(*lines):
    saf = {f: [(start, end)] for f, (*_, reference, start, end) in FEATURES.items() if reference == 'MT'}
    added = {reference for f, (_, _, a, _, reference, *_) in FEATURES.items() if a == '1'}
    feats = features()
    return biocore_assign.assign(records(*lines), feats, rna_classes.level('mRNA'), 'MT', saf, added, arm_spans(), TRNA_PARTS)


def assign_records(merged):
    """assign() of records already parsed (with_priority's), without mitochondrial spans."""
    return biocore_assign.assign(merged, features(), rna_classes.level('mRNA'), 'MT', {}, added_references(), arm_spans(),
                                 TRNA_PARTS)


def loci(result):
    """(candidate, reference, position) of assign()'s loci, sorted."""
    return sorted((c, r.reference, r.position) for c, r, _ in result[5])


def loci_arms(result):
    """(candidate, reference, position, arms) of assign()'s loci, sorted: the arms that remain at each record."""
    return sorted((c, r.reference, r.position, arms) for c, r, arms in result[5])


def added_references():
    return {reference for f, (_, _, a, _, reference, *_) in FEATURES.items() if a == '1'}


def test_priority_records_join_with_an_arm_or_on_an_added_sequence_at_their_genome_position():
    genome = records(*[sam(READ, '2', 1000 + 50 * i, found=('GLNC',)) for i in range(100)])  # a capped read: no arm
    window = sam(READ, '9@51', 51, found=('MIMAT1@MI1',))  # genome 9:101, the arm
    merged, joined = biocore_assign.with_priority(genome, records(window), features(), added_references())
    assert joined == 1 and (merged[-1].reference, merged[-1].position) == ('9', 101)
    assert assign_records(merged)[2:4] == (
        ['MIMAT1'], ['miRNA'])
    # not joined: a window record without an arm, a locus the genome alignment has, an unaligned record
    for other in (sam(READ, '9@51', 1, found=('GHOST',)), sam(READ, '2', 1000, found=('GLNC',)), sam(READ, flag=4)):
        assert biocore_assign.with_priority(genome, records(other), features(), added_references())[1] == 0
    # an added sequence's record joins (features or not) and wins over the genomic ones
    trna = records(sam(TRNA_READ, 'tRNA-Gly-GCC-1', 40, found=('tRNA-Gly-GCC-1',)))
    merged, joined = biocore_assign.with_priority(records(sam(TRNA_READ, '2', 7, found=('GLNC',))), trna, features(), added_references())
    assert joined == 1
    assert assign_records(merged)[2:4] == (
        ['tRNA-Gly-GCC-1'], ['tRNA'])


def test_a_better_priority_record_makes_the_capped_genome_records_unusable():
    genome = records(*[sam(READ, '2', 1000 + 50 * i, md='5A16', score=-6, found=('GLNC',)) for i in range(100)])
    merged, _ = biocore_assign.with_priority(genome, records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',))), features(),
                                             added_references())
    assert assign_records(merged)[:3] == (
        'assigned', 'templated', ['MIMAT1'])


def test_a_gapped_genome_record_at_the_same_start_does_not_hide_an_ungapped_priority_record():
    gapped = records(sam(READ, '9', 101, cigar='10M1D12M', md='10^A12', score=-8, found=('MIMAT1@MI1',)))
    window = records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',)))
    merged, joined = biocore_assign.with_priority(gapped, window, features(), added_references())
    assert joined == 1
    assert assign_records(merged)[:3] == (
        'assigned', 'templated', ['MIMAT1'])
    # the same alignment is not added twice
    same = records(sam(READ, '9', 101, found=('MIMAT1@MI1',)))
    window = records(sam(READ, '9@51', 51, found=('MIMAT1@MI1',)))  # with_priority moves a joined record in place
    assert biocore_assign.with_priority(same, window, features(), added_references())[1] == 0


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


def test_a_read_whose_best_records_fail_every_test_is_judged_on_its_best_passing_records():
    # the issue's example: a 2-nt tail on the arm (AS -12) and a better record elsewhere with a 5' mismatch (AS -6)
    elsewhere = sam(READ, '2', 1001, md='0C21', score=-6, found=('GLNC',))
    status, form, candidates, classes, arms, _ = assign(elsewhere, sam(READ, '9', 101, md='20A0C0', score=-12, found=('MIMAT1@MI1',)))
    assert (status, form, candidates, classes, arms) == ('assigned', 'tails', ['MIMAT1'], ['miRNA'], ['MIMAT1@MI1'])
    # among the passing records the best-scoring decide: a one-mismatch tail (AS -6) outranks a two-mismatch one
    result = assign(sam(READ, '2', 1001, md='0C21', score=-5, found=('GLNC',)),
                    sam(READ, '9', 101, md='20A0C0', score=-12, found=('MIMAT1@MI1',)),
                    sam(READ, '11', 501, md='21A0', score=-6, found=('MIMAT1@MI2',)))
    assert result[1:3] == ('tails', ['MIMAT1']) and result[4] == ['MIMAT1@MI2']
    # the best records pass a test: judged on them alone, as before (a templated record outranks the arm's tail record)
    result = assign(sam(READ, '2', 1001, found=('GLNC',)), sam(READ, '9', 101, md='20A0C0', score=-12, found=('MIMAT1@MI1',)))
    assert result[1:3] == ('templated', ['GLNC'])
    # nothing passes: unusable
    assert assign(sam(READ, '2', 1001, md='0C21', score=-6, found=('GLNC',)),
                  sam(READ, '9', 101, md='5A15C0', score=-12, found=('MIMAT1@MI1',)))[0] == 'unusable'


def test_only_tail_records_whose_read_fits_an_arm_stand_in_for_best_records_that_fail_every_test():
    # a read with a mismatch outside its tail at its best locus (a sequencing error) is not moved to another gene's tail
    # record, nor to a tRNA record the tRNA rule would take: it stays unusable
    best = sam(READ, '2', 1001, md='5A16', score=-6, found=('GLNC',))
    assert assign(best, sam(READ, '9', 3001, md='20A0C0', score=-12, found=('GHOST',)))[0] == 'unusable'
    # a tail record that overlaps the arm (9:101-122) with its tail alone (templated to 100), or 10 bases off its mature
    # (outside the window): featureCounts reports the arm, but the read fits no mature, so it stays unusable
    assert assign(best, sam(READ, '9', 81, md='20A0C0', score=-12, found=('MIMAT1@MI1',)))[0] == 'unusable'
    assert assign(best, sam(READ, '9', 111, md='20A0C0', score=-12, found=('MIMAT1@MI1',)))[0] == 'unusable'
    # within the window (2 bases off at the 5' end) it fits and stands in
    assert assign(best, sam(READ, '9', 103, md='20A0C0', score=-12, found=('MIMAT1@MI1',)))[1:3] == ('tails', ['MIMAT1'])
    length = len(TRNA_READ)
    other = sam(TRNA_READ, '2', 1001, md='10A{}'.format(length - 11), score=-6, found=('GLNC',))
    trna = sam(TRNA_READ, 'tRNA-Gly-GCC-1', 1, md='10A{}T0C0G0'.format(length - 14), score=-24, found=('tRNA-Gly-GCC-1',))
    assert assign(other, trna)[0] == 'unusable'


def test_trna_rule_sets_aside_a_cca_end_and_allows_one_more_mismatch_on_trna_only():
    length = len(TRNA_READ)
    cca_and_one = '10A{}T0C0G0'.format(length - 14)  # an inner mismatch and the non-templated CCA
    status, form, candidates, classes, *_ = assign(sam(TRNA_READ, 'tRNA-Gly-GCC-1', 1, md=cca_and_one, score=-24,
                                                      found=('tRNA-Gly-GCC-1',)))
    assert (status, form, candidates, classes) == ('assigned', 'trna', ['tRNA-Gly-GCC-1'], ['tRNA'])
    two_inner = '10A5C{}'.format(length - 17)
    assert assign(sam(TRNA_READ, 'tRNA-Gly-GCC-1', 1, md=two_inner, score=-12, found=('tRNA-Gly-GCC-1',)))[0] == 'unusable'
    assert assign(sam(TRNA_READ, '2', 1001, md=cca_and_one, score=-24, found=('GLNC',)))[0] == 'unusable'


def test_a_trna_genes_flanks_count_for_it_only_when_they_hold_the_whole_read():
    # GTRNA: leader 5:951-1000, gene 5:1001-1072, trailer 5:1073-1090 (TRNA_PARTS)
    assert assign(sam(READ, '5', 960, found=('GTRNA',)))[1:4] == ('templated', ['GTRNA'], ['tRNA'])  # inside the leader
    assert assign(sam(READ, '5', 1069, found=('GTRNA',)))[2:4] == (['GTRNA'], ['tRNA'])  # gene and trailer
    # a read that touches a flank but lies mostly beyond it: not the tRNA's, so a snoRNA read stays snoRNA
    assert assign(sam(READ, '5', 930, found=('GTRNA',)))[0] == 'no feature'
    assert assign(sam(READ, '5', 930, found=('GSNO1', 'GTRNA')))[2:4] == (['GSNO1'], ['snoRNA'])
    # past the trailer's end (its terminator), but on the gene: body records count as before
    assert assign(sam(READ, '5', 1072, found=('GTRNA',)))[2:4] == (['GTRNA'], ['tRNA'])


def test_the_trna_rule_takes_records_on_a_trna_genes_body_not_on_its_flanks_alone():
    one = '10A{}'.format(len(TRNA_READ) - 11)  # one inner mismatch: a modification on the mature tRNA
    assert assign(sam(TRNA_READ, '5', 1020, md=one, score=-6, found=('GTRNA',)))[1:3] == ('trna', ['GTRNA'])
    # in the leader the mismatch is a sequencing error: unusable, as for any other class
    assert assign(sam(TRNA_READ, '5', 955, md=one, score=-6, found=('GTRNA',)))[0] == 'unusable'
    # nor does such a record reach an arm it overlaps through the tRNA rule (review of #686)
    assert assign(sam(TRNA_READ, '5', 955, md=one, score=-6, found=('GTRNA', 'MIMAT1@MI1')))[0] == 'unusable'
    # templated, a leader read with an arm is a miRNA read, as on the gene
    assert assign(sam(READ, '5', 960, found=('GTRNA', 'MIMAT1@MI1')))[3] == ['miRNA']


def test_read_saf_tells_a_trna_genes_body_from_its_flanks_by_the_feature_tables_columns(tmp_path):
    table = tmp_path / 'features.tsv'
    table.write_text('feature\tbiotype\tleader\ttrailer\nGTRNA\ttRNA\t951-1000\t1073-1090\nGSN\tsnRNA\t\t\n')
    saf = tmp_path / 'features.saf'
    rows = [('GTRNA', '5', 1001, 1072), ('GTRNA', '5', 951, 1000), ('GTRNA', '5', 1073, 1090), ('GSN', '4', 1001, 1200)]
    saf.write_text('GeneID\tChr\tStart\tEnd\tStrand\n' + ''.join('{}\t{}\t{}\t{}\t+\n'.format(*r) for r in rows))
    flanks = biocore_assign.read_flanks(str(table))
    assert flanks == {'GTRNA': {(951, 1000), (1073, 1090)}}
    assert biocore_assign.read_saf(str(saf), features(), 'MT', flanks)[3] == TRNA_PARTS
    # a flank that is not a row of its feature, and a table from before #679, stop
    with pytest.raises(SystemExit, match='are not its gene and its flanks'):
        biocore_assign.read_saf(str(saf), features(), 'MT', {'GTRNA': {(951, 999)}})
    table.write_text('feature\tbiotype\nGTRNA\ttRNA\n')
    with pytest.raises(SystemExit, match='no leader and trailer columns'):
        biocore_assign.read_flanks(str(table))


def test_a_read_on_an_arm_is_a_mirna_read_by_its_mature_accessions_and_nothing_else():
    result = assign(sam(READ, '9', 101, found=('GHOST', 'GMIR1', 'MIMAT1@MI1')),
                    sam(READ, '11', 501, found=('MIMAT1@MI2',)),
                    sam(READ, '4', 1001, found=('GSN',)))
    status, form, candidates, classes, arms, _ = result
    assert (status, candidates, classes, arms) == ('assigned', ['MIMAT1'], ['miRNA'], ['MIMAT1@MI1', 'MIMAT1@MI2'])
    # its loci: the records with the arms, not the snRNA's, each with the arm it carries
    assert loci_arms(result) == [('MIMAT1', '11', 501, 'MIMAT1@MI2'), ('MIMAT1', '9', 101, 'MIMAT1@MI1')]


INNER = READ[2:20]  # 18 nt inside READ, as miR-550b-3p lies inside miR-550a-3p


def with_arms(arms):
    """(features, arm spans) of FEATURES and these arms besides: {feature: (accession, reference, start, end, strand)}."""
    feats, spans = features(), arm_spans()
    for f, (accession, reference, start, end, strand) in arms.items():
        cls, level = rna_classes.classify(biocore_assign.ARM_BIOTYPE, f)
        feats[f] = biocore_assign.Feature(biocore_assign.ARM_BIOTYPE, cls, level, accession, False)
        spans[f] = [(reference, start, end, strand)]
    return feats, spans


def assign_on(arms, *lines):
    """assign() with FEATURES and these arms besides (with_arms)."""
    feats, spans = with_arms(arms)
    return biocore_assign.assign(records(*lines), feats, rna_classes.level('mRNA'), 'MT', {}, added_references(), spans,
                                 TRNA_PARTS)


def test_a_mirna_read_goes_to_the_matures_it_fits_closest_not_to_every_arm_it_overlaps():
    inner = {'MIMAT3@MI3': ('MIMAT3', '9', 103, 120, '+')}
    # the inner mature's exact read also lies 2 bases inside the outer arm at each end: the inner mature alone
    result = assign_on(inner, sam(INNER, '9', 103, found=('MIMAT1@MI1', 'MIMAT3@MI3')))
    assert result[2:5] == (['MIMAT3'], ['miRNA'], ['MIMAT3@MI3']) and loci(result) == [('MIMAT3', '9', 103)]
    # the outer mature's exact read: the outer mature alone
    assert assign_on(inner, sam(READ, '9', 101, found=('MIMAT1@MI1', 'MIMAT3@MI3')))[2] == ['MIMAT1']
    # a tandem copy's other arm 10 bases off is outside the window: the read stays with the mature it fits
    tandem = {'MIMAT5@MI5': ('MIMAT5', '9', 111, 132, '+')}
    result = assign_on(tandem, sam(READ, '9', 101, found=('MIMAT1@MI1', 'MIMAT5@MI5')))
    assert result[2:5] == (['MIMAT1'], ['miRNA'], ['MIMAT1@MI1']) and loci(result) == [('MIMAT1', '9', 101)]


def test_matures_the_read_fits_equally_well_all_remain_and_a_read_that_fits_none_keeps_every_arm():
    # identical matures (as miR-199a-3p and miR-199b-3p) both fit exactly: both remain, for the project's split
    identical = {'MIMAT4@MI4': ('MIMAT4', '12', 101, 122, '+')}
    result = assign_on(identical, sam(READ, '9', 101, found=('MIMAT1@MI1',)), sam(READ, '12', 101, found=('MIMAT4@MI4',)))
    assert result[2] == ['MIMAT1', 'MIMAT4'] and loci(result) == [('MIMAT1', '9', 101), ('MIMAT4', '12', 101)]
    # 6 bases into one arm and 13 before the other: beyond the window of both, so both remain as before
    beyond = {'MIMAT5@MI5': ('MIMAT5', '9', 120, 141, '+')}
    result = assign_on(beyond, sam(READ, '9', 107, found=('MIMAT1@MI1', 'MIMAT5@MI5')))
    assert result[2:5] == (['MIMAT1', 'MIMAT5'], ['miRNA', 'miRNA'], ['MIMAT1@MI1', 'MIMAT5@MI5'])


def test_the_closest_fit_is_chosen_over_all_the_reads_loci_not_only_among_the_arms_one_record_overlaps():
    # the read at two loci: exactly one mature at one, 3 bases short of a longer mature at the other (fits, further)
    longer = {'MIMAT4@MI4': ('MIMAT4', '12', 101, 125, '+')}
    result = assign_on(longer, sam(READ, '9', 101, found=('MIMAT1@MI1',)), sam(READ, '12', 101, found=('MIMAT4@MI4',)))
    assert result[2:5] == (['MIMAT1'], ['miRNA'], ['MIMAT1@MI1']) and loci(result) == [('MIMAT1', '9', 101)]
    # 3 bases short of one mature (fits) and 4 short of another (does not): the one it fits, though not exactly
    shorter = READ[:19]
    other = {'MIMAT4@MI4': ('MIMAT4', '12', 101, 123, '+')}
    result = assign_on(other, sam(shorter, '9', 101, found=('MIMAT1@MI1',)), sam(shorter, '12', 101, found=('MIMAT4@MI4',)))
    assert result[2] == ['MIMAT1']


def test_each_locus_keeps_the_arms_that_remain_at_that_record_not_the_reads_arms_over_all_records():
    """#700 review: one mature on two hairpins. At 9:101 the read fits MIMAT1@MI1 exactly and lies 2 bases inside each
    end of MIMAT1@MI6's arm there (loses); at 12:101 it fits MIMAT1@MI6 exactly (wins). The read's arms are both, but
    9:101's locus has MIMAT1@MI1 alone."""
    feats, spans = with_arms({'MIMAT1@MI6': ('MIMAT1', '12', 101, 122, '+')})
    spans['MIMAT1@MI6'].append(('9', 99, 124, '+'))
    result = biocore_assign.assign(records(sam(READ, '9', 101, found=('MIMAT1@MI1', 'MIMAT1@MI6')), sam(READ, '12', 101, found=('MIMAT1@MI6',))),
                                   feats, rna_classes.level('mRNA'), 'MT', {}, added_references(), spans, TRNA_PARTS)
    assert result[2:5] == (['MIMAT1'], ['miRNA'], ['MIMAT1@MI1', 'MIMAT1@MI6'])
    assert loci_arms(result) == [('MIMAT1', '12', 101, 'MIMAT1@MI6'), ('MIMAT1', '9', 101, 'MIMAT1@MI1')]


def test_a_priority_record_is_fitted_at_its_genome_position():
    # an identical mature at another locus that only the priority alignment found (a window record): both fit exactly
    feats, spans = with_arms({'MIMAT4@MI4': ('MIMAT4', '12', 101, 122, '+')})
    genome = records(sam(READ, '9', 101, found=('MIMAT1@MI1',)))
    merged, joined = biocore_assign.with_priority(genome, records(sam(READ, '12@51', 51, found=('MIMAT4@MI4',))), feats,
                                                  added_references())
    result = biocore_assign.assign(merged, feats, rna_classes.level('mRNA'), 'MT', {}, added_references(), spans, TRNA_PARTS)
    assert joined == 1 and result[2] == ['MIMAT1', 'MIMAT4'] and loci(result) == [('MIMAT1', '9', 101), ('MIMAT4', '12', 101)]


def test_non_templated_3_bases_are_not_part_of_the_fit_and_a_minus_strand_read_is_measured_from_its_own_ends():
    tailed = READ + 'AA'  # two non-templated bases after the mature
    longer = {'MIMAT6@MI6': ('MIMAT6', '9', 101, 124, '+')}  # a mature two templated bases longer at the same start
    result = assign_on(longer, sam(tailed, '9', 101, md='22C0G0', score=-12, found=('MIMAT1@MI1', 'MIMAT6@MI6')))
    assert result[1:3] == ('tails', ['MIMAT1'])
    minus = {'MIMAT7@MI7': ('MIMAT7', '9', 201, 222, '-'), 'MIMAT8@MI8': ('MIMAT8', '9', 199, 220, '-')}
    assert assign_on(minus, sam(READ, '9', 201, flag=16, found=('MIMAT7@MI7', 'MIMAT8@MI8')))[2] == ['MIMAT7']
    # on the minus strand the read's 3' end, its tail, lies at the left
    result = assign_on(minus, sam(tailed, '9', 199, md='0C0G22', score=-12, flag=16, found=('MIMAT7@MI7', 'MIMAT8@MI8')))
    assert result[1:3] == ('tails', ['MIMAT7'])


def test_an_arm_without_rows_in_the_saf_stops():
    with pytest.raises(SystemExit, match='arms without rows in the SAF: MIMAT1@MI1'):
        biocore_assign.assign(records(sam(READ, '9', 101, found=('MIMAT1@MI1',))), features(), rna_classes.level('mRNA'),
                              'MT', {}, added_references(), {}, TRNA_PARTS)


def test_a_read_on_a_hairpin_but_on_no_arm_is_class_hairpin():
    status, form, candidates, classes, arms, _ = assign(sam(READ, '9', 125, found=('GHOST', 'GMIR1')))
    assert (candidates, classes, arms) == (['GMIR1'], ['hairpin'], [])


def test_added_sequences_win_over_genomic_records_with_features_only():
    status, form, candidates, classes, *_ = assign(sam(READ, 'rDNA_45S', 4000, found=('RDNA_18S',)),
                                                  sam(READ, '2', 1010, found=('GSNO1',)),
                                                  sam(READ, '2', 1010, found=('GSNO1',)))
    assert (candidates, classes) == (['RDNA_18S'], ['rRNA'])
    # an alignment without a feature (antisense to an added tRNA) is no locus
    status, form, candidates, classes, *_ = assign(sam(READ, 'tRNA-Gly-GCC-1', 10, flag=16),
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


def test_the_loci_of_a_read_are_the_records_that_voted_for_its_winning_classes():
    result = assign(sam(READ, '2', 1010, found=('GSNO1',)), sam(READ, '3', 1010, found=('GSNO2',)),
                    sam(READ, '2', 2000, found=('GLNC',)), sam(READ, '7', 10))
    assert result[2:4] == (['GSNO1', 'GSNO2'], ['snoRNA', 'snoRNA'])
    assert loci(result) == [('GSNO1', '2', 1010), ('GSNO2', '3', 1010)]
    assert loci(assign(sam(READ, flag=4))) == [] and loci(assign(sam(READ, '7', 10))) == []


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
              'mirbase_hairpin', 'mirbase_hairpin_accession', 'leader', 'trailer']
    flanks = {f: ['{}-{}'.format(*rows[0]), '{}-{}'.format(*rows[2])] for f, (_, _, rows) in TRNA_PARTS.items()}
    rows = ['\t'.join([f, name, biotype, 'synthetic', added, '', '', accession, *HAIRPIN_OF.get(f.partition('@')[2], ('', '')),
                       *flanks.get(f, ('', ''))])
            for f, (name, biotype, added, accession, *_) in FEATURES.items()]
    (path / 'features.tsv').write_text('\t'.join(header) + '\n' + '\n'.join(rows) + '\n')
    saf = ['\t'.join([f, reference, str(start), str(end), '+']) for f, (*_, reference, start, end) in FEATURES.items()]
    saf += ['\t'.join([f, reference, str(start), str(end), '+']) for f, (reference, body, rows) in TRNA_PARTS.items()
            for start, end in rows if (start, end) not in body]
    (path / 'features.saf').write_text('GeneID\tChr\tStart\tEnd\tStrand\n' + '\n'.join(saf) + '\n')


def run(script, *args):
    return subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)], capture_output=True, text=True)


def run_assign(tmp_path, sam_lines, counts, priority=None):
    """The assignment script on synthetic SAMs; the priority SAM defaults to every read unaligned, in sam_lines' order."""
    write_features(tmp_path)
    (tmp_path / 'annotated.sam').write_text(''.join(line + '\n' for line in sam_lines))
    if priority is None:
        priority = [sam(read, flag=4) for read in dict.fromkeys(line.split('\t', 1)[0] for line in sam_lines)]
    (tmp_path / 'priority.sam').write_text(''.join(line + '\n' for line in priority))
    (tmp_path / 'collapsed.tsv').write_text('sequence\treads\n' + ''.join('{}\t{}\n'.format(*c) for c in counts))
    extra = ['--priority-sam', tmp_path / 'priority.sam']
    return run('biocore_assign.py', '--sam', tmp_path / 'annotated.sam', '--counts', tmp_path / 'collapsed.tsv',
               '--features', tmp_path / 'features.tsv', '--saf', tmp_path / 'features.saf', '--classes', rna_classes.TSV,
               '--mt-sequence', 'MT', *extra, '--output', tmp_path / 'assigned.tsv.gz', '--loci', tmp_path / 'loci.tsv.gz')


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
    # the records behind the candidate, with the read's span on each
    assert [tuple(r.values()) for r in read_assigned(tmp_path / 'loci.tsv.gz')] == [
        (READ, 'miRNA', 'MIMAT1', '11', '501', '522', '+', 'MIMAT1@MI2'), (READ, 'miRNA', 'MIMAT1', '9', '101', '122', '+', 'MIMAT1@MI1')]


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
    result = run_assign(tmp_path, [], [])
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
        for sequence, reads, status, candidates, classes, *arms in rows:  # arms: a miRNA read's arm features, optional
            form = 'templated' if status in ('assigned', 'no feature') else ''
            fh.write('\t'.join([sequence, str(reads), status, form, '1', candidates, classes, ','.join(arms), '0']) + '\n')  # every column


def v1_outputs(path):
    return ['--ncrna-features', path / 'v1_features.tsv', '--ncrna-counts', path / 'v1_counts.tsv', '--totals', path / 'v1_totals.tsv']


def read_tsv(path):
    with open(path, newline='') as fh:
        return [tuple(row) for row in csv.reader(fh, delimiter='\t')]


def read_table(path):
    lines = [line.split('\t') for line in path.read_text().splitlines()]
    return lines[0], {tuple(row[:-2]) if len(row) > 3 else row[0]: row[-2:] for row in lines[1:]}


def test_the_assignment_reader_takes_one_row_a_line_and_no_quoting(tmp_path):
    """#646 review: biocore_assign.py joins its fields with tabs, unquoted; a quote in a field must not join lines."""
    path = tmp_path / 'a.tsv.gz'
    with gzip.open(path, 'wt') as fh:
        fh.write('\t'.join(biocore_assign.COLUMNS) + '\n' + 'AAA\t3\tassigned\ttemplated\t1\tMIMAT1\tmiRNA\t\t"0\n'
                 + 'CCC\t2\tunaligned\t\t0\t\t\t\t0\n')
    rows = list(biocore_tables.rows(path))
    assert [(r['sequence'], r['priority_records']) for r in rows] == [('AAA', '"0'), ('CCC', '0')]
    with gzip.open(path, 'wt') as fh:  # a field over the csv module's size limit: a stop naming the file and line
        fh.write('\t'.join(biocore_assign.COLUMNS) + '\n' + 'A' * (csv.field_size_limit() + 1) + '\t3\tassigned\ttemplated\t1\tMIMAT1\tmiRNA\t\t0\n')
    with pytest.raises(SystemExit, match='a.tsv.gz: line 2: field larger than field limit'):
        list(biocore_tables.rows(path))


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
    result = run('biocore_tables.py', *v1_outputs(tmp_path), '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz', '--samples', 'S1', 'S2',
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


def test_tables_stop_for_a_spikein_candidate(tmp_path):
    # the route reads the reads after the spike-in filter, so the class map has no spike-in class (#526)
    write_features(tmp_path)
    write_assigned(tmp_path / 'a.tsv.gz', [('AAA', 6, 'assigned', 'cal-1', 'spike-in')])
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv')}
    result = run('biocore_tables.py', *v1_outputs(tmp_path), '--assigned', tmp_path / 'a.tsv.gz', '--samples', 'S1',
                 '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV, '--mir-counts', out['mir.tsv'],
                 '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'])
    assert result.returncode != 0 and 'class spike-in' in result.stderr


def test_tables_write_the_classes_in_the_writers_format_v1_and_the_loci_once_per_sequence(tmp_path):
    write_features(tmp_path)
    write_assigned(tmp_path / 'a.tsv.gz', [('AAA', 4, 'assigned', 'MIMAT1', 'miRNA'),
                                           ('CCC', 6, 'assigned', 'GSNO1,GSNO2', 'snoRNA,snoRNA'),
                                           ('GGG', 3, 'assigned', 'GMTTV', 'tRNA'),
                                           ('GAG', 1, 'assigned', 'tRNA-Gly-GCC-1', 'tRNA'),
                                           ('GTG', 2, 'assigned', 'GMIR1', 'hairpin'),
                                           ('TTT', 5, 'unaligned', '', ''), ('TGT', 1, 'unusable', '', '')])
    write_assigned(tmp_path / 'b.tsv.gz', [('CCC', 2, 'assigned', 'GSNO1,GSNO2', 'snoRNA,snoRNA'), ('ACA', 1, 'no feature', '', '')])
    loci = {'a': [('AAA', 'miRNA', 'MIMAT1', '9', '101', '103', '+', 'MIMAT1@MI1'), ('CCC', 'snoRNA', 'GSNO1', '2', '1010', '1012', '+', ''),
                  ('CCC', 'snoRNA', 'GSNO2', '3', '1010', '1012', '+', '')],
            'b': [('CCC', 'snoRNA', 'GSNO1', '2', '1010', '1012', '+', ''), ('CCC', 'snoRNA', 'GSNO2', '3', '1010', '1012', '+', '')]}
    for name, lines in loci.items():
        with gzip.open(tmp_path / '{}.loci.tsv.gz'.format(name), 'wt') as fh:
            fh.write('\t'.join(biocore_tables.LOCI_COLUMNS) + '\n' + ''.join('\t'.join(l) + '\n' for l in lines))
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv', 'loci.tsv.gz')}
    result = run('biocore_tables.py', *v1_outputs(tmp_path), '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz',
                 '--samples', 'S1', 'S2', '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV,
                 '--mir-counts', out['mir.tsv'], '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'],
                 '--loci', tmp_path / 'a.loci.tsv.gz', tmp_path / 'b.loci.tsv.gz', '--loci-table', out['loci.tsv.gz'])
    assert result.returncode == 0, result.stderr
    # keyed <class>|<gene_id or name>; an added sequence has no gene ID; MT- names are mitochondrial; by class level
    assert read_tsv(tmp_path / 'v1_features.tsv') == [
        ('feature_id', 'class', 'compartment', 'gene_id', 'name'), ('hairpin|MIR1', 'hairpin', 'nuclear', '', 'MIR1'),
        ('tRNA|MT-TV', 'tRNA', 'mitochondrial', '', 'MT-TV'), ('tRNA|tRNA-Gly-GCC-1', 'tRNA', 'nuclear', '', 'tRNA-Gly-GCC-1'),
        ('snoRNA|SNORD1', 'snoRNA', 'nuclear', '', 'SNORD1'), ('snoRNA|SNORD2', 'snoRNA', 'nuclear', '', 'SNORD2')]
    assert read_tsv(tmp_path / 'v1_counts.tsv') == [
        ('sample', 'feature_id', 'count'), ('S1', 'hairpin|MIR1', '2.0'), ('S1', 'tRNA|MT-TV', '3.0'),
        ('S1', 'tRNA|tRNA-Gly-GCC-1', '1.0'), ('S1', 'snoRNA|SNORD1', '3.0'), ('S1', 'snoRNA|SNORD2', '3.0'),
        ('S2', 'snoRNA|SNORD1', '1.0'), ('S2', 'snoRNA|SNORD2', '1.0')]
    totals = read_tsv(tmp_path / 'v1_totals.tsv')
    rows = [('miRNA', ''), ('hairpin', 'nuclear'), ('tRNA', 'nuclear'), ('tRNA', 'mitochondrial'), ('snoRNA', 'nuclear'),
            ('no annotation', 'no feature'), ('no annotation', 'unusable'), ('no annotation', 'unaligned')]
    assert totals[0] == ('sample', 'class', 'part', 'count')
    assert [t[1:3] for t in totals[1:]] == rows * 2  # the same rows in every sample, zeros included
    assert {t[0]: sum(float(x[3]) for x in totals[1:] if x[0] == t[0]) for t in totals[1:]} == {'S1': 22, 'S2': 3}
    assert ('S2', 'no annotation', 'no feature', '1.0') in totals and ('S2', 'miRNA', '', '0.0') in totals
    # each sequence's loci once, from the first sample that has it
    assert read_tsv_gz(out['loci.tsv.gz']) == [tuple(biocore_tables.LOCI_COLUMNS)] + loci['a']
    # a sample's table from before the arms column (#700 review), as copied by hand: stops, naming the cause
    with gzip.open(tmp_path / 'b.loci.tsv.gz', 'wt') as fh:
        fh.write('\t'.join(biocore_tables.LOCI_COLUMNS[:-1]) + '\n')
    result = run('biocore_tables.py', *v1_outputs(tmp_path), '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz',
                 '--samples', 'S1', 'S2', '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV,
                 '--mir-counts', out['mir.tsv'], '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'],
                 '--loci', tmp_path / 'a.loci.tsv.gz', tmp_path / 'b.loci.tsv.gz', '--loci-table', out['loci.tsv.gz'])
    assert result.returncode != 0 and 'a table from before its arms column (#700): rerun biocore_assign' in result.stderr


MISC_FEATURES = [('ENSG00000286171', '', 'lncRNA'), ('ENSG00000900011', 'RN7SK', 'misc_RNA'), ('GSRP', 'RN7SL1', 'misc_RNA'),
                 ('GVLT', 'VTRNA1-1', 'vault_RNA')]  # RNY5 by its gene ID (no name), 7SK, 7SL and other (#666)


def lengths_project(tmp_path):
    """Assignments of reads of known lengths for both samples, biocore_tables.py's totals of them, and the lengths
    biocore_lengths.py writes from them; (returncode, stderr, lengths path)."""
    write_features(tmp_path)
    with open(tmp_path / 'features.tsv', 'a') as fh:
        fh.write(''.join('\t'.join([f, name, biotype, 'synthetic', '0', '', '', '', '', '']) + '\n' for f, name, biotype in MISC_FEATURES))
    seq = lambda n: ('ACGT' * 10)[:n]  # noqa: E731
    write_assigned(tmp_path / 'a.tsv.gz', [(seq(22), 30, 'assigned', 'MIMAT1', 'miRNA'),
                                           (seq(21), 8, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA'),  # shared, all miRNA
                                           (seq(30), 6, 'assigned', 'GSNO1,GSNO2', 'snoRNA,snoRNA'),
                                           (seq(31), 2, 'assigned', 'GMTTV', 'tRNA'),
                                           (seq(25), 2, 'assigned', 'GMIR1', 'hairpin'),
                                           (seq(32), 4, 'assigned', 'ENSG00000286171', 'misc ncRNA'),
                                           (seq(33), 3, 'assigned', 'ENSG00000900011,GSRP', 'misc ncRNA,misc ncRNA'),  # equal shares
                                           (seq(34), 1, 'assigned', 'GVLT', 'misc ncRNA'),
                                           (seq(18), 5, 'unaligned', '', ''), (seq(19), 1, 'unusable', '', '')])
    write_assigned(tmp_path / 'b.tsv.gz', [(seq(23), 10, 'assigned', 'MIMAT2', 'miRNA'),
                                           (seq(21), 4, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA'),
                                           (seq(20), 3, 'no feature', '', '')])
    for name in ('a', 'b'):
        with gzip.open(tmp_path / '{}.loci.tsv.gz'.format(name), 'wt') as fh:
            fh.write('\t'.join(biocore_tables.LOCI_COLUMNS) + '\n')
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv', 'loci.tsv.gz')}
    result = run('biocore_tables.py', *v1_outputs(tmp_path), '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz',
                 '--samples', 'S1', 'S2', '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV,
                 '--mir-counts', out['mir.tsv'], '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'],
                 '--loci', tmp_path / 'a.loci.tsv.gz', tmp_path / 'b.loci.tsv.gz', '--loci-table', out['loci.tsv.gz'])
    assert result.returncode == 0, result.stderr
    return run_lengths(tmp_path)


def run_lengths(tmp_path):
    result = run('biocore_lengths.py', '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz', '--samples', 'S1', 'S2',
                 '--features', tmp_path / 'features.tsv', '--totals', tmp_path / 'v1_totals.tsv', '--lengths', tmp_path / 'lengths.tsv')
    return result.returncode, result.stderr, tmp_path / 'lengths.tsv'


def test_lengths_share_reads_as_the_tables_and_add_up_to_their_totals(tmp_path):
    """#666: biocore 2.0's reads by length, each class row of its totals (hairpin, the mitochondrial compartment, the
    no-annotation parts) by the tables' sharing rule, and the misc ncRNA features by family (Y RNA by its gene ID)."""
    returncode, stderr, path = lengths_project(tmp_path)
    assert returncode == 0, stderr
    rows = read_tsv(path)
    assert rows[0] == tuple(unitas_ncrna.LENGTH_COLUMNS)
    got = {}
    for sample, kind, row, length, reads in rows[1:]:
        got.setdefault((sample, kind, row), {})[int(length)] = float(reads)
    assert got == {('S1', 'class', 'miRNA'): {21: 8, 22: 30}, ('S1', 'class', 'hairpin|nuclear'): {25: 2},
                   ('S1', 'class', 'tRNA|mitochondrial'): {31: 2}, ('S1', 'class', 'misc ncRNA|nuclear'): {32: 4, 33: 3, 34: 1},
                   ('S1', 'class', 'snoRNA|nuclear'): {30: 6},
                   ('S1', 'class', 'no annotation|unusable'): {19: 1}, ('S1', 'class', 'no annotation|unaligned'): {18: 5},
                   ('S1', 'family', 'Y_RNA'): {32: 4}, ('S1', 'family', '7SK'): {33: 1.5}, ('S1', 'family', '7SL'): {33: 1.5},
                   ('S1', 'family', 'other'): {34: 1},
                   ('S2', 'class', 'miRNA'): {21: 4, 23: 10}, ('S2', 'class', 'no annotation|no feature'): {20: 3}}
    totals = {}
    for sample, cls, part, count in read_tsv(tmp_path / 'v1_totals.tsv')[1:]:
        totals[(sample, unitas_ncrna.class_id(cls, part))] = float(count)
    for (sample, kind, row), by_length in got.items():
        if kind == 'class':
            assert sum(by_length.values()) == pytest.approx(totals[(sample, row)])


def test_lengths_stop_when_they_differ_from_the_tables_totals(tmp_path):
    returncode, stderr, path = lengths_project(tmp_path)
    assert returncode == 0, stderr
    totals = tmp_path / 'v1_totals.tsv'
    totals.write_text(totals.read_text().replace('S1\tsnoRNA\tnuclear\t6.0', 'S1\tsnoRNA\tnuclear\t5.0'))
    path.unlink()
    returncode, stderr, path = run_lengths(tmp_path)
    assert returncode != 0 and 'S1: snoRNA|nuclear reads by length add up to 6.0, its total is 5.0' in stderr
    assert not path.exists() and not (tmp_path / 'lengths.tsv.tmp').exists()


def read_tsv_gz(path):
    with gzip.open(path, 'rt', newline='') as fh:
        return [tuple(row) for row in csv.reader(fh, delimiter='\t')]


MATURE_5P, MATURE_3P = READ, 'CTATACAATCTACTGTCTTTCC'
HAIRPINS = {'xx-let-7a-1': ('MI1', 'GGCA' + MATURE_5P + 'GGGTCACACCCACCACTGGGAGA' + MATURE_3P + 'TTGCC'),
            'xx-let-7a-2': ('MI2', 'TT' + MATURE_5P + 'GGAGTTACACCCTGGGAGTTAA' + MATURE_3P[:-1] + 'GAAA')}


def write_mirbase(path, hairpins=HAIRPINS):
    (path / 'mature.fa').write_text('>xx-let-7a-5p MIMAT1 Xx yy let-7a-5p\n{}\n>xx-let-7a-3p MIMAT2 Xx yy let-7a-3p\n{}\n'.format(
        MATURE_5P, MATURE_3P))
    (path / 'hairpin.fa').write_text(''.join('>{} {} Xx yy {} stem-loop\n{}\n'.format(h, mi, h, seq) for h, (mi, seq) in hairpins.items()))


def write_project_loci(tmp_path, extra=()):
    """The project's loci table (biocore_tables.py) for a.tsv.gz and b.tsv.gz: a locus per assigned read and candidate
    on 19 from 101, then the extra rows."""
    rows = []
    for name in ('a.tsv.gz', 'b.tsv.gz'):
        for r in biocore_tables.rows(tmp_path / name):
            if r['status'] == 'assigned':
                rows += [(r['sequence'], k, c, '19', '101', str(100 + len(r['sequence'])), '+',
                          ','.join(a for a in r['arms'].split(',') if a.partition('@')[0] == c) if k == 'miRNA' else '')
                         for c, k in zip(r['candidates'].split(','), r['candidate_classes'].split(','))]
    with gzip.open(tmp_path / 'loci.tsv.gz', 'wt') as out:
        out.write(''.join('\t'.join(row) + '\n' for row in [biocore_tables.LOCI_COLUMNS] + list(dict.fromkeys(rows)) + list(extra)))


# miRBase's GFF3 of FEATURES' arms: xx-let-7a-1 at 9:97-172 holds MIMAT1@MI1 and MIMAT2@MI1, xx-let-7a-2 at 11:499-569
# MIMAT1@MI2 (2 nt into it, as in HAIRPINS)
MIRBASE_GFF = [('9', 'miRNA_primary_transcript', 97, 172, 'ID=MI1;Alias=MI1;Name=xx-let-7a-1'),
               ('9', 'miRNA', 101, 122, 'ID=MIMAT1;Alias=MIMAT1;Name=xx-let-7a-5p;Derives_from=MI1'),
               ('9', 'miRNA', 140, 161, 'ID=MIMAT2;Alias=MIMAT2;Name=xx-let-7a-3p;Derives_from=MI1'),
               ('11', 'miRNA_primary_transcript', 499, 569, 'ID=MI2;Alias=MI2;Name=xx-let-7a-2'),
               ('11', 'miRNA', 501, 522, 'ID=MIMAT1_1;Alias=MIMAT1;Name=xx-let-7a-5p;Derives_from=MI2')]


def write_gff(path, rows, strand='+'):
    path.write_text('# genome-build-id: XX1\n' + ''.join('{}\t.\t{}\t{}\t{}\t.\t{}\t.\t{}\n'.format(ref, kind, start, end, strand, attributes)
                                                      for ref, kind, start, end, attributes in rows))


def run_mirgff3(tmp_path):
    if not (tmp_path / 'loci.tsv.gz').exists():
        write_project_loci(tmp_path)
    write_gff(tmp_path / 'mirbase.gff3', MIRBASE_GFF)
    return run('biocore_mirgff3.py', '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz', '--samples', 'S1', 'S2',
               '--features', tmp_path / 'features.tsv', '--mirbase-gff', tmp_path / 'mirbase.gff3', '--assembly', 'XX1', '--mature', tmp_path / 'mature.fa',
               '--hairpins', tmp_path / 'hairpin.fa',
               '--release', '23.1', '--tool', 'bowtie2 image:1', '--tool', 'featureCounts image:2', '--loci', tmp_path / 'loci.tsv.gz',
               '--gff', tmp_path / 'out.gff', '--mirna-features', tmp_path / 'mirna_features.tsv', '--reference', tmp_path / 'reference.tsv',
               '--isomir-loci', tmp_path / 'isomir_loci.tsv', '--hairpin-table', tmp_path / 'hairpins.tsv')


ARM_RNG = random.Random(700)
H1, H2 = (''.join(ARM_RNG.choice('ACGT') for _ in range(60)) for _ in range(2))
PERIODIC = 'ACGT' * 15  # a repeat: its 25-nt pieces at offsets 6 and 10 are the same


def arm_loci_case(tmp_path, rows, arms, assembly='XX1'):
    """biocore_mirgff3.arm_loci() on GFF3 rows, the matures M1-M5 and hairpins h1 (H1), h2 (H2), h4 and h5 (PERIODIC)."""
    import biocore_mirgff3
    write_gff(tmp_path / 'm.gff3', rows)
    matures = {'MIMAT1': H1[6:26], 'MIMAT2': H2[10:32], 'MIMAT3': H2[30:52], 'MIMAT4': PERIODIC[6:31], 'MIMAT5': PERIODIC[6:31]}
    return dict(biocore_mirgff3.arm_loci(tmp_path / 'm.gff3', assembly, arms, {a: ('m', a, s) for a, s in matures.items()},
                                         {'h1': H1, 'h2': H2, 'h4': PERIODIC, 'h5': PERIODIC}))


def test_arm_loci_link_each_arm_to_its_hairpin_loci_by_mirna_loci_rules(tmp_path):
    """#700 and its review: the hairpin's annotated locus, linked to the arm as mirna_loci.py links a mature (so the
    object and the mirGFF3 cannot disagree): Derives_from the locus's own ID, or the bare accession (the rat placement)."""
    rows = [('chr9', 'miRNA_primary_transcript', 100, 159, 'ID=MI1;Alias=MI1;Name=h1'),
            ('chr9', 'miRNA', 106, 125, 'ID=MIMAT1;Alias=MIMAT1;Name=m1;Derives_from=MI1'),
            ('chr9', 'miRNA_primary_transcript', 1100, 1159, 'ID=MI1_2;Alias=MI1;Name=h1'),  # a second locus by its own ID
            ('chr9', 'miRNA', 1106, 1125, 'ID=MIMAT1_1;Alias=MIMAT1;Name=m1;Derives_from=MI1_2'),
            ('7', 'miRNA_primary_transcript', 500, 559, 'ID=MI2;Alias=MI2;Name=h2'),  # rat placement: Derives_from the accession
            ('7', 'miRNA_primary_transcript', 900, 959, 'ID=MI2_1;Alias=MI2;Name=h2'),
            ('7', 'miRNA', 510, 531, 'ID=MIMAT2;Alias=MIMAT2;Name=m2;Derives_from=MI2'),
            ('7', 'miRNA', 910, 931, 'ID=MIMAT2_1;Alias=MIMAT2;Name=m2;Derives_from=MI2'),
            ('7', 'miRNA', 2000, 2021, 'ID=MIMAT3;Alias=MIMAT3;Name=m3;Derives_from=MI2'),  # in no locus of its hairpin
            # Codex's case: two overlapping loci of one hairpin; the arm names the second, and fits both by sequence
            ('5', 'miRNA_primary_transcript', 100, 159, 'ID=MI4;Alias=MI4;Name=h4'),
            ('5', 'miRNA_primary_transcript', 104, 163, 'ID=MI4_2;Alias=MI4;Name=h4'),
            ('5', 'miRNA', 110, 134, 'ID=MIMAT4;Alias=MIMAT4;Name=m4;Derives_from=MI4_2')]
    arms = {'MIMAT1@MI1': ('MIMAT1', 'h1'), 'MIMAT2@MI2': ('MIMAT2', 'h2'), 'MIMAT3@MI2': ('MIMAT3', 'h2'), 'MIMAT4@MI4': ('MIMAT4', 'h4')}
    assert arm_loci_case(tmp_path, rows, arms) == {
        'MIMAT1@MI1': [('chr9', 106, 125, '+', 100, 159), ('chr9', 1106, 1125, '+', 1100, 1159)],
        'MIMAT2@MI2': [('7', 510, 531, '+', 500, 559), ('7', 910, 931, '+', 900, 959)], 'MIMAT3@MI2': [],
        'MIMAT4@MI4': [('5', 110, 134, '+', 104, 163)]}


@pytest.mark.parametrize('rows, arms, assembly, message', [
    # the bare accession's row inside two overlapping loci, fitting both: it would be two loci's
    ([('5', 'miRNA_primary_transcript', 100, 159, 'ID=MI5_1;Alias=MI5;Name=h5'),
      ('5', 'miRNA_primary_transcript', 104, 163, 'ID=MI5_2;Alias=MI5;Name=h5'),
      ('5', 'miRNA', 110, 134, 'ID=MIMAT5;Alias=MIMAT5;Name=m5;Derives_from=MI5')], {'MIMAT5@MI5': ('MIMAT5', 'h5')}, 'XX1', 'lies in two loci'),
    # Codex's case: one arm at two overlapping loci of its hairpin, each row naming its own locus
    ([('5', 'miRNA_primary_transcript', 90, 149, 'ID=MI4;Alias=MI4;Name=h4'),
      ('5', 'miRNA_primary_transcript', 104, 163, 'ID=MI4_2;Alias=MI4;Name=h4'),
      ('5', 'miRNA', 96, 120, 'ID=MIMAT4;Alias=MIMAT4;Name=m4;Derives_from=MI4'),
      ('5', 'miRNA', 110, 134, 'ID=MIMAT4_1;Alias=MIMAT4;Name=m4;Derives_from=MI4_2')], {'MIMAT4@MI4': ('MIMAT4', 'h4')}, 'XX1',
     'arm MIMAT4@MI4: at two overlapping loci of its hairpin, 5:90-149 and 104-163 (+)'),
    ([], {'MIMAT9@MI1': ('MIMAT9', 'h1')}, 'XX1', 'arm MIMAT9@MI1: its mature MIMAT9 or hairpin h1 is not in the miRBase sequences'),
    ([], {}, 'XX2', "genome-build-id 'XX1', not the genome assembly 'XX2'"),
])
def test_arm_loci_stop_where_mirna_loci_stops(tmp_path, rows, arms, assembly, message):
    with pytest.raises(SystemExit, match=re.escape(message)):
        arm_loci_case(tmp_path, rows, arms, assembly)


@pytest.mark.parametrize('locus, expected', [
    ((95, 116, '+'), (1, 18, '4S18M')),    # starts 4 nt before the hairpin's first base
    ((160, 181, '+'), (62, 71, '10M12S')),  # ends 12 nt after its last base
    ((95, 116, '-'), (54, 71, '18M4S')),   # minus strand: the genome start is past the hairpin's last base
    ((160, 181, '-'), (1, 10, '12S10M')),
    ((90, 180, '+'), (1, 71, '9S71M11S')),  # longer than the hairpin
    ((100, 121, '+'), None), ((10, 31, '+'), None), ((95, 117, '+'), None),  # inside, missing it, gapped (23 bases for 22)
])
def test_a_read_whose_locus_crosses_a_hairpin_end_spans_its_bases_on_it(locus, expected):
    import biocore_mirgff3
    length = 91 if expected and expected[2].endswith('11S') else 22
    assert biocore_mirgff3.crossing(length, locus, (99, 169), 71) == expected


def crossings_case(read, loci, arms_of, places, hairpins=None):
    """biocore_mirgff3.crossings() on one row without placement of mature M (feature 'm', hairpins h1 and h2, 60 nt);
    `loci` (reference, start, end, strand[, arms]), `arms_of` the arms that remain at a locus that names none,
    `places` {arm feature: arm_loci() rows}, each arm `M@<hairpin>`; returns the row's (hairpin, start, end, cigar)."""
    import biocore_mirgff3
    row = dict(read=read, mirna='m', placement='beyond_limits', hairpin='h1', start=3, end=2 + len(read), cigar='')
    features = {'m': {'accession': 'M', 'hairpins': hairpins or ['h1', 'h2']}}
    arms = {arm: ('M', arm.partition('@')[2]) for arm in places}
    arms['N@h1'] = ('N', 'h1')  # another mature's arm on the same hairpin
    at = {(read, 'm', reference, str(start), str(end), strand): set(rest[0] if rest else arms_of)
          for reference, start, end, strand, *rest in loci}
    biocore_mirgff3.crossings([row], list(at), at, arms, places, features,
                              {'h1': 'C' * 60, 'h2': 'C' * 60, 'h3': 'C' * 60})
    return row['hairpin'], row['start'], row['end'], row['cigar']


READ_22 = 'A' * 22
UNCHANGED = ('h1', 3, 24, '')
# one mature on two hairpins at 9 and 12: h1 at 100-159 at both; h2 at 140-199 at 9 (holds a read at 148-169) and at
# 165-224 at 12 (5 of its bases)
TWO_HAIRPINS = {'M@h1': [('9', 138, 157, '+', 100, 159), ('12', 138, 157, '+', 100, 159)],
                'M@h2': [('9', 150, 169, '+', 140, 199), ('12', 166, 185, '+', 165, 224)]}


@pytest.mark.parametrize('loci, arms_of, places, expected', [
    # crosses the hairpin's last base: 12 bases on it (chr-named GFF3 sequence against the genome's 9)
    ([('9', 148, 169, '+')], ['M@h1'], {'M@h1': [('chr9', 138, 157, '+', 100, 159)]}, ('h1', 49, 60, '12M10S')),
    # Codex's case: two hairpins of the mature at 100-159 and 155-214; the read overlaps only the first one's arm, so the
    # second (which holds more of the read) takes no part
    ([('9', 148, 169, '+')], ['M@h1'], {'M@h1': [('9', 138, 157, '+', 100, 159)], 'M@h2': [('9', 188, 207, '+', 155, 214)]},
     ('h1', 49, 60, '12M10S')),
    # an arm the read was not assigned by, another strand, another sequence: no part
    ([('9', 148, 169, '+')], [], {'M@h1': [('9', 138, 157, '+', 100, 159)]}, UNCHANGED),
    ([('9', 148, 169, '+')], ['M@h1'], {'M@h1': [('9', 138, 157, '-', 100, 159)]}, UNCHANGED),
    ([('9', 148, 169, '+')], ['M@h1'], {'M@h1': [('8', 138, 157, '+', 100, 159)]}, UNCHANGED),
    # Codex's case: the annotated arm at 106-125 of the hairpin at 100-159 (a copy of the mature at 138-157 does not
    # move it); a read at 116-137 lies inside
    ([('9', 116, 137, '+')], ['M@h1'], {'M@h1': [('9', 106, 125, '+', 100, 159)]}, UNCHANGED),
    # inside the hairpin at another locus: keeps locate()'s position
    ([('9', 148, 169, '+'), ('9', 1110, 1131, '+')], ['M@h1'],
     {'M@h1': [('9', 138, 157, '+', 100, 159), ('9', 1106, 1125, '+', 1100, 1159)]}, UNCHANGED),
    # of two crossings, the one with more bases on its hairpin; minus strand: the genome start is the hairpin's end
    ([('9', 148, 169, '+'), ('9', 95, 116, '-')], ['M@h1', 'M@h2'],
     {'M@h1': [('9', 138, 157, '+', 100, 159)], 'M@h2': [('9', 100, 121, '-', 100, 159)]}, ('h2', 44, 60, '17M5S')),
    # a hairpin locus of another length than the hairpin's sequence takes no part
    ([('9', 148, 169, '+')], ['M@h1'], {'M@h1': [('9', 138, 157, '+', 99, 159)]}, UNCHANGED),
    # Codex's review case: at 9:148 the read crosses h1 and lies inside h2, whose arm it overlaps there but lost to h1's;
    # at 12:148 both arms remain. Only the arms that remain at each locus count: h1's crossing, not h2's inside
    ([('9', 148, 169, '+', ['M@h1']), ('12', 148, 169, '+', ['M@h1', 'M@h2'])], [], TWO_HAIRPINS, ('h1', 49, 60, '12M10S')),
    # the read's arms over both loci at each (as before the review): h2 at 9:148 holds the read, so no clip
    ([('9', 148, 169, '+'), ('12', 148, 169, '+')], ['M@h1', 'M@h2'], TWO_HAIRPINS, UNCHANGED),
])
def test_crossings_clip_by_the_annotated_hairpin_of_the_arms_the_read_was_assigned_by(loci, arms_of, places, expected):
    assert crossings_case(READ_22, loci, arms_of, places) == expected


def test_crossings_leave_placed_rows_and_hairpins_that_do_not_hold_the_mature():
    """A placed row keeps its span; an arm on a paralogous hairpin that does not hold the mature's sequence (not one of
    the feature's hairpins) takes no part, as the read is not placed on it."""
    import biocore_mirgff3
    places = {'M@h3': [('9', 138, 157, '+', 100, 159)]}
    assert crossings_case(READ_22, [('9', 148, 169, '+')], ['M@h3'], places) == UNCHANGED
    row = dict(read=READ_22, mirna='m', placement='placed', hairpin='h1', start=3, end=24, cigar='22M')
    locus = (READ_22, 'm', '9', '148', '169', '+')
    assert biocore_mirgff3.crossings([row], [locus], {locus: {'M@h1'}}, {'M@h1': ('M', 'h1')},
                                     {'M@h1': [('9', 138, 157, '+', 100, 159)]}, {'m': {'accession': 'M', 'hairpins': ['h1']}},
                                     {'h1': 'C' * 60}) == 0
    assert (row['start'], row['end'], row['cigar']) == (3, 24, '22M')


def test_mirgff3_clips_a_read_whose_locus_runs_past_its_hairpin(tmp_path):
    write_features(tmp_path)  # MIMAT1@MI2 on 11:501-522, 2 nt into xx-let-7a-2 at 11:499-569 (MIRBASE_GFF)
    write_mirbase(tmp_path)
    read = 'ACGT' + HAIRPINS['xx-let-7a-2'][1][:18]  # 4 nt before the hairpin's first base
    write_assigned(tmp_path / 'a.tsv.gz', [(MATURE_5P, 10, 'assigned', 'MIMAT1', 'miRNA'), (read, 3, 'assigned', 'MIMAT1', 'miRNA', 'MIMAT1@MI2')])
    write_assigned(tmp_path / 'b.tsv.gz', [(MATURE_5P, 5, 'assigned', 'MIMAT1', 'miRNA')])
    write_project_loci(tmp_path, [(read, 'miRNA', 'MIMAT1', '11', '495', '516', '+', 'MIMAT1@MI2')])
    result = run_mirgff3(tmp_path)
    assert result.returncode == 0, result.stderr
    _, _, rows = mirgff3.read(tmp_path / 'out.gff')
    clipped, = [r for r in rows if r['read'] == read]
    assert (clipped['placement'], clipped['hairpin'], clipped['start'], clipped['end'], clipped['cigar']) == \
        ('beyond_limits', 'xx-let-7a-2', 1, 18, '4S18M')
    assert all(r['cigar'] == '22M' for r in rows if r['read'] == MATURE_5P)


def test_mirgff3_places_the_mirna_reads_with_the_tables_shares_and_lists_every_mature(tmp_path):
    write_features(tmp_path)
    write_mirbase(tmp_path, dict(HAIRPINS, **{'xx-mir-99': ('MI9', 'ACGT' * 20)}))  # a hairpin no mature of the table is on
    shifted = 'GGCA' + MATURE_5P[:-4]  # starts 4 nt before the mature: outside the window
    write_assigned(tmp_path / 'a.tsv.gz', [(MATURE_5P, 10, 'assigned', 'MIMAT1', 'miRNA'),
                                           (MATURE_5P + 'A', 2, 'assigned', 'MIMAT1', 'miRNA'),
                                           (MATURE_3P, 4, 'assigned', 'MIMAT2', 'miRNA'),
                                           (shifted, 1, 'assigned', 'MIMAT1', 'miRNA'),
                                           ('GGGTCACACCCACCACTGGG', 3, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA'),
                                           ('TTT', 5, 'unaligned', '', ''), ('GTG', 2, 'assigned', 'GMIR1', 'hairpin')])
    write_assigned(tmp_path / 'b.tsv.gz', [(MATURE_5P, 5, 'assigned', 'MIMAT1', 'miRNA')])
    result = run_mirgff3(tmp_path)
    assert result.returncode == 0, result.stderr
    header, samples, rows = mirgff3.read(tmp_path / 'out.gff')
    assert samples == ['S1', 'S2'] and 'bowtie2 image:1,featureCounts image:2' in header.get('TOOLS', '')
    by = {(r['read'], r['mirna']): r for r in rows}
    # the reads per sample are the miRNA reads; the shared read splits by the reads alone, as in mir_counts.tsv
    assert [sum(r['counts'].get(j, 0) for r in rows) for j in (0, 1)] == pytest.approx([20, 5])
    shared = 'GGGTCACACCCACCACTGGG'
    assert by[(shared, 'xx-let-7a-5p')]['counts'][0] == pytest.approx(3 * 18 / 22)  # 10 + 2 + 1 + 5 alone against 4
    assert by[(shared, 'xx-let-7a-5p')]['route_hits'] == 2 and by[(shared, 'xx-let-7a-3p')]['route_name'] == 'MIMAT2'
    exact, tail = by[(MATURE_5P, 'xx-let-7a-5p')], by[(MATURE_5P + 'A', 'xx-let-7a-5p')]
    assert (exact['placement'], exact['variant'], exact['counts']) == ('placed', 'NA', {0: 10.0, 1: 5.0})
    assert (tail['placement'], tail['iso_add3p'], tail['iso_add3p_nt']) == ('placed', 1, 'A')
    assert by[(shifted, 'xx-let-7a-5p')]['placement'] == 'beyond_limits'
    assert by[(shared, 'xx-let-7a-3p')]['placement'] == 'beyond_limits'
    # every mature of the feature table, by name, with its miRBase hairpins in order and its arm by position
    features = read_tsv(tmp_path / 'mirna_features.tsv')
    assert features[0] == tuple(unitas_mirgff3.FEATURE_COLUMNS)
    assert features[1:] == [
        ('xx-let-7a-3p', 'mature', 'xx-let-7a-3p', 'MIMAT2', 'xx-let-7a-3p', 'MIMAT2', MATURE_3P, 'xx-let-7a-1', 'xx-let-7a-1',
         'MI1', '3p', '', 'True'),
        ('xx-let-7a-5p', 'mature', 'xx-let-7a-5p', 'MIMAT1', 'xx-let-7a-5p', 'MIMAT1', MATURE_5P, 'xx-let-7a-1,xx-let-7a-2',
         'xx-let-7a-1,xx-let-7a-2', 'MI1,MI2', '5p', '', 'True')]
    assert dict((r[0], r[1]) for r in read_tsv(tmp_path / 'reference.tsv')[1:])['mirna_release'] == '23.1'
    # the hairpins the features name, with the sequences the reads are placed on, for the object (#556); the release's
    # other hairpins are left out
    assert read_tsv(tmp_path / 'hairpins.tsv') == [tuple(mirgff3.HAIRPIN_COLUMNS),
                                                   ('xx-let-7a-1', HAIRPINS['xx-let-7a-1'][1], 'xx-let-7a-1', 'MI1'),
                                                   ('xx-let-7a-2', HAIRPINS['xx-let-7a-2'][1], 'xx-let-7a-2', 'MI2')]


def test_mirgff3_stops_on_a_mature_on_none_of_its_hairpins(tmp_path):
    write_features(tmp_path)
    write_mirbase(tmp_path, {'xx-let-7a-1': ('MI1', 'A' * 80), 'xx-let-7a-2': HAIRPINS['xx-let-7a-2']})
    write_assigned(tmp_path / 'a.tsv.gz', [])
    write_assigned(tmp_path / 'b.tsv.gz', [])
    result = run_mirgff3(tmp_path)
    assert result.returncode != 0 and 'xx-let-7a-3p (MIMAT2) is on none of its hairpins' in result.stderr
    assert not (tmp_path / 'out.gff').exists()


def test_a_mature_with_a_zero_share_of_a_read_is_in_no_table_and_has_no_mirgff3_line(tmp_path):
    # the read is on both matures, and only the 5p one has reads of its own (#554): the 3p one's share is zero
    write_features(tmp_path)
    write_mirbase(tmp_path)
    shared = 'GGGTCACACCCACCACTGGG'
    write_assigned(tmp_path / 'a.tsv.gz', [(MATURE_5P, 10, 'assigned', 'MIMAT1', 'miRNA'),
                                           (shared, 3, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA')])
    write_assigned(tmp_path / 'b.tsv.gz', [])
    result = run_mirgff3(tmp_path)
    assert result.returncode == 0, result.stderr
    _, _, rows = mirgff3.read(tmp_path / 'out.gff')
    assert [(r['read'], r['mirna'], r['weight'], r['hits'], r['route_hits']) for r in rows if r['read'] == shared] == [
        (shared, 'xx-let-7a-5p', 1.0, 1, 2)]
    out = {name: tmp_path / name for name in ('mir.tsv', 'iso.tsv', 'classes.tsv')}
    result = run('biocore_tables.py', *v1_outputs(tmp_path), '--assigned', tmp_path / 'a.tsv.gz', tmp_path / 'b.tsv.gz',
                 '--samples', 'S1', 'S2', '--features', tmp_path / 'features.tsv', '--classes', rna_classes.TSV,
                 '--mir-counts', out['mir.tsv'], '--isomir-counts', out['iso.tsv'], '--class-counts', out['classes.tsv'])
    assert result.returncode == 0, result.stderr
    assert [r[0] for r in read_tsv(out['mir.tsv'])[1:]] == ['xx-let-7a-5p']
    assert [r[:2] for r in read_tsv(out['iso.tsv'])[1:]] == [('xx-let-7a-5p', shared), ('xx-let-7a-5p', MATURE_5P)]


def test_a_read_longer_than_its_hairpins_is_beyond_the_window_on_a_whole_hairpin(tmp_path):
    # an arm-overlapping read can be longer than every hairpin of its mature: counted, not a stop (#628 review)
    write_features(tmp_path)
    write_mirbase(tmp_path)
    long = 'AA' + HAIRPINS['xx-let-7a-1'][1] + 'CC'
    write_assigned(tmp_path / 'a.tsv.gz', [(long, 2, 'assigned', 'MIMAT1', 'miRNA')])
    write_assigned(tmp_path / 'b.tsv.gz', [])
    result = run_mirgff3(tmp_path)
    assert result.returncode == 0, result.stderr
    (row,) = mirgff3.read(tmp_path / 'out.gff')[2]
    assert (row['placement'], row['hairpin'], row['start'], row['end'], row['counts']) == (
        'beyond_limits', 'xx-let-7a-1', 1, len(HAIRPINS['xx-let-7a-1'][1]), {0: 2.0})


def test_a_mature_lists_only_the_hairpins_that_hold_its_sequence(tmp_path):
    # the feature table can place a mature on a paralogous hairpin that differs (e.g. mmu-let-7f-5p on mmu-let-7f-2)
    write_features(tmp_path)
    with open(tmp_path / 'features.tsv', 'a') as fh:
        fh.write('\t'.join(['MIMAT2@MI2', 'xx-let-7a-3p', 'mature_miRNA', 'synthetic', '0', '', '', 'MIMAT2', 'xx-let-7a-2',
                            'MI2']) + '\n')
    write_mirbase(tmp_path)
    assert MATURE_3P not in HAIRPINS['xx-let-7a-2'][1]
    write_assigned(tmp_path / 'a.tsv.gz', [('ACGT' + MATURE_3P, 1, 'assigned', 'MIMAT2', 'miRNA')])
    write_assigned(tmp_path / 'b.tsv.gz', [])
    result = run_mirgff3(tmp_path)
    assert result.returncode == 0, result.stderr
    features = {r[0]: r for r in read_tsv(tmp_path / 'mirna_features.tsv')[1:]}
    assert features['xx-let-7a-3p'][7:10] == ('xx-let-7a-1', 'xx-let-7a-1', 'MI1')
    assert [r['hairpin'] for r in mirgff3.read(tmp_path / 'out.gff')[2]] == ['xx-let-7a-1']


def test_mirgff3_stops_on_an_empty_mature_sequence(tmp_path):
    write_features(tmp_path)
    write_mirbase(tmp_path)
    (tmp_path / 'mature.fa').write_text('>xx-let-7a-5p MIMAT1 Xx yy let-7a-5p\n{}\n>xx-let-7a-3p MIMAT2 Xx yy let-7a-3p\n\n'.format(MATURE_5P))
    write_assigned(tmp_path / 'a.tsv.gz', [])
    write_assigned(tmp_path / 'b.tsv.gz', [])
    result = run_mirgff3(tmp_path)
    assert result.returncode != 0 and 'xx-let-7a-3p has no sequence' in result.stderr


def test_mirgff3_writes_the_loci_of_its_reads_and_matures_for_the_object(tmp_path):
    # #628: the object's uns['loci'] (smallrna_mudata.LOCI_COLUMNS): the miRNA loci of each read and mature with a mirGFF3
    # line, by feature ID; a zero share, another class and another read's loci are left out; a mature of two hairpins
    # has a row per locus
    write_features(tmp_path)
    write_mirbase(tmp_path)
    shared = 'GGGTCACACCCACCACTGGG'
    write_assigned(tmp_path / 'a.tsv.gz', [(MATURE_5P, 10, 'assigned', 'MIMAT1', 'miRNA'),
                                           (shared, 3, 'assigned', 'MIMAT1,MIMAT2', 'miRNA,miRNA'),
                                           ('GTG', 2, 'assigned', 'GMIR1', 'hairpin')])
    write_assigned(tmp_path / 'b.tsv.gz', [])
    write_project_loci(tmp_path, extra=[(MATURE_5P, 'miRNA', 'MIMAT1', '7', '501', '522', '-', ''),
                                        ('AAAA', 'miRNA', 'MIMAT1', '3', '1', '4', '+', '')])
    result = run_mirgff3(tmp_path)
    assert result.returncode == 0, result.stderr
    loci = read_tsv(tmp_path / 'isomir_loci.tsv')
    assert loci[0] == ('read', 'mirna', 'reference', 'start', 'end', 'strand')
    assert loci[1:] == [(MATURE_5P, 'xx-let-7a-5p', '19', '101', '122', '+'), (shared, 'xx-let-7a-5p', '19', '101', '120', '+'),
                        (MATURE_5P, 'xx-let-7a-5p', '7', '501', '522', '-')]
    _, _, rows = mirgff3.read(tmp_path / 'out.gff')
    assert {(r['read'], r['mirna']) for r in rows} == {row[:2] for row in loci[1:]}
    # a mirGFF3 read and mature without a locus stops
    write_project_loci(tmp_path, extra=())
    with gzip.open(tmp_path / 'loci.tsv.gz', 'rt') as fh:
        kept = [line for line in fh if not line.startswith(shared)]
    with gzip.open(tmp_path / 'loci.tsv.gz', 'wt') as out:
        out.write(''.join(kept))
    result = run_mirgff3(tmp_path)
    assert result.returncode != 0 and "1 mirGFF3 reads and matures have no locus, e.g. ('{}', 'xx-let-7a-5p')".format(shared) in result.stderr
    # a loci table with a column named twice, or a line with another number of fields, stops (#638 review)
    with gzip.open(tmp_path / 'loci.tsv.gz', 'wt') as out:
        out.write(''.join(kept).replace('\treference\t', '\treference\treference\t', 1))
    result = run_mirgff3(tmp_path)
    assert result.returncode != 0 and "not the loci table's" in result.stderr and 'rerun biocore_assign' not in result.stderr
    # a table from before the arms column (#700 review): says to rerun the assignment
    with gzip.open(tmp_path / 'loci.tsv.gz', 'wt') as out:
        out.write(''.join(line.rstrip('\n').rsplit('\t', 1)[0] + '\n' for line in kept))
    result = run_mirgff3(tmp_path)
    assert result.returncode != 0 and 'a table from before its arms column (#700): rerun biocore_assign' in result.stderr
    with gzip.open(tmp_path / 'loci.tsv.gz', 'wt') as out:
        out.write(''.join(kept[:2] + [kept[2].rstrip('\n') + '\textra\n'] + kept[3:]))
    result = run_mirgff3(tmp_path)
    assert result.returncode != 0 and 'line 3 has 9 fields, the header has 8' in result.stderr



def test_the_isomir_loci_have_the_writers_columns():
    # biocore_mirgff3.py runs in the default image, without the writer's pandas: it keeps its own copy of the columns
    import ast
    import biocore_mirgff3
    tree = ast.parse((SCRIPTS / 'smallrna_mudata.py').read_text())
    value = next(node.value for node in tree.body if isinstance(node, ast.Assign) and getattr(node.targets[0], 'id', '') == 'LOCI_COLUMNS')
    assert ast.literal_eval(value) == biocore_mirgff3.LOCI_COLUMNS
