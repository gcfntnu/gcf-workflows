"""The isomiR placement and mirGFF3 of the smallrna MuData object (#549): every variant class on a 5p and a 3p mature,
the window limits, reads beyond them, multi-hit reads and the mirGFF3 round trip, on synthetic hairpins."""
from pathlib import Path
import random
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'smallrna/rules/quant/scripts'))

import mirgff3  # noqa: E402

RNG = random.Random(549)
HAIRPIN = ''.join(RNG.choice('ACGT') for _ in range(90))
MATURES = {'5p': (12, HAIRPIN[12:34]), '3p': (56, HAIRPIN[56:78])}  # 22 nt on each arm, 6 nt from either hairpin end
OTHER = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}


def other(base):
    return OTHER[base]


def mature(arm):
    return MATURES[arm][1]


def window(arm, shift, end):
    """The hairpin from `shift` nt from the mature's start to `end` nt from its end."""
    at, seq = MATURES[arm]
    return HAIRPIN[at + shift:at + len(seq) + end]


def tail(arm, end, n):
    """n non-templated bases after a templated part ending `end` nt from the mature's end: the first differs from the
    hairpin, the others are A."""
    at, seq = MATURES[arm]
    return other(HAIRPIN[at + len(seq) + end]) + 'A' * (n - 1) if n else ''


def substitute(read, position):
    """The read with a substitution at the 1-based `position`."""
    i = position - 1
    return read[:i] + other(read[i]) + read[i + 1:]


def placed(read, arm):
    return mirgff3.place(read, mature(arm), {'hp': HAIRPIN})


def test_synthetic_matures_are_unique_on_the_hairpin():
    for at, seq in MATURES.values():
        assert HAIRPIN.find(seq) == at and HAIRPIN.count(seq) == 1


ARMS = pytest.mark.parametrize('arm', ['5p', '3p'])


# Each variant class with its offsets and added bases; the benchmark's isomirs.kind() gives the same class
# (smallrna/benchmark/.tests/test_production_agreement.py)
VARIANT_CLASSES = [
    (0, 0, 0, 'canonical'), (-1, 0, 0, '5p'), (1, 0, 0, '5p'), (-3, 0, 0, '5p'), (3, 0, 0, '5p'),
    (0, 1, 0, '3p_templated'), (0, 3, 0, '3p_templated'), (0, -2, 0, '3p_trim'), (0, -3, 0, '3p_trim'),
    (0, 0, 1, '3p_add'), (0, 0, 3, '3p_add'), (0, 1, 2, '3p_add'), (0, -1, 1, '3p_add'), (-2, 2, 1, '5p')]


@ARMS
@pytest.mark.parametrize('shift, end, added, kind', VARIANT_CLASSES)
def test_each_class_is_placed_with_its_offsets_and_added_bases(arm, shift, end, added, kind):
    read = window(arm, shift, end) + tail(arm, end, added)
    p = placed(read, arm)
    assert (p.iso_5p, p.iso_3p, p.add, p.snv_pos) == (shift, end, tail(arm, end, added), 0)
    at = MATURES[arm][0]
    assert (p.hairpin, p.start, p.end) == ('hp', at + shift + 1, at + shift + len(read))
    row = mirgff3.fields(read, p, mirgff3.PLACED)
    assert row['variant'] == ('NA' if kind == 'canonical' else row['variant'])
    expected = sorted(t for t in ['iso_5p:{:+d}'.format(shift) if shift else '', 'iso_3p:{:+d}'.format(end) if end else '',
                                  'iso_add3p:{}'.format(added) if added else ''] if t)
    assert row['variant'] == (','.join(expected) or 'NA')
    assert row['cigar'] == '{}M'.format(len(read) - added) + ('{}I'.format(added) if added else '')


@ARMS
@pytest.mark.parametrize('position, region', [(1, 'other'), (2, 'seed'), (5, 'seed'), (7, 'seed'), (8, 'central_offset'),
                                              (9, 'central'), (12, 'central'), (13, 'central_supp'), (17, 'central_supp'),
                                              (18, 'other'), (19, 'other')])
def test_a_substitution_has_its_read_position_region_and_change(arm, position, region):
    read = substitute(mature(arm), position)
    p = placed(read, arm)
    assert (p.iso_5p, p.iso_3p, p.add) == (0, 0, '')
    assert (p.snv_pos, p.snv_ref, p.snv_alt) == (position, mature(arm)[position - 1], read[position - 1])
    row = mirgff3.fields(read, p, mirgff3.PLACED)
    assert row['iso_snv_region'] == region
    assert row['variant'] == ('iso_snv' if region == 'other' else 'iso_snv_' + region)
    left, right = position - 1, len(read) - position
    assert row['cigar'] == ('{}M'.format(left) if left else '') + mature(arm)[position - 1] + ('{}M'.format(right) if right else '')


@ARMS
@pytest.mark.parametrize('position', [20, 21, 22])
def test_a_mismatch_in_the_last_three_bases_is_a_trim_with_a_tail(arm, position):
    read = substitute(mature(arm), position)
    p = placed(read, arm)
    assert (p.iso_3p, p.add, p.snv_pos) == (position - 23, read[position - 1:], 0)


@ARMS
def test_classes_combine_and_the_substitution_position_is_on_the_read(arm):
    read = substitute(window(arm, -1, 1), 4) + tail(arm, 1, 2)
    p = placed(read, arm)
    assert (p.iso_5p, p.iso_3p, p.add, p.snv_pos) == (-1, 1, tail(arm, 1, 2), 4)
    row = mirgff3.fields(read, p, mirgff3.PLACED)
    assert row['variant'] == 'iso_3p:+1,iso_5p:-1,iso_add3p:2,iso_snv_seed'


@ARMS
@pytest.mark.parametrize('read', [
    lambda arm: window(arm, -4, 0),  # 5' beyond the window
    lambda arm: window(arm, 4, 0),
    lambda arm: window(arm, 0, 4),  # a templated extension beyond the window is not called an addition
    lambda arm: window(arm, 0, -4),
    lambda arm: substitute(substitute(mature(arm), 3), 10),  # two substitutions
    lambda arm: mature(arm) + tail(arm, 0, 4)[:1] + ''.join(other(b) for b in HAIRPIN[MATURES[arm][0] + 23:MATURES[arm][0] + 27]),
], ids=['5p-4', '5p+4', '3p+4', '3p-4', 'two-substitutions', 'five-added'])
def test_reads_beyond_the_window_have_no_placement(arm, read):
    assert placed(read(arm), arm) is None


@ARMS
def test_the_window_limits_are_inside(arm):
    assert placed(window(arm, -3, 3), arm)[3:5] == (-3, 3)
    assert placed(window(arm, 3, -3), arm)[3:5] == (3, -3)
    assert placed(mature(arm) + tail(arm, 0, 3), arm).add == tail(arm, 0, 3)


def test_templated_bases_are_preferred_and_a_tail_beats_a_substitution():
    read = window('5p', 0, 1)  # the next hairpin base: templated, not added
    assert placed(read, '5p')[3:6] == (0, 1, '')
    read = mature('5p') + other(HAIRPIN[34])  # a mismatching last base: an addition rather than a substitution
    p = placed(read, '5p')
    assert (p.iso_3p, p.add, p.snv_pos) == (0, read[-1], 0)


def test_a_mature_in_two_hairpins_is_placed_where_it_fits_best():
    seq = mature('5p')
    first = HAIRPIN
    second = HAIRPIN[:11] + other(HAIRPIN[11]) + HAIRPIN[12:]  # differs just upstream of the mature
    read = second[11:34]  # one base upstream: templated on the second hairpin only
    p = mirgff3.place(read, seq, {'a': first, 'b': second})
    assert (p.hairpin, p.iso_5p, p.snv_pos) == ('b', -1, 0)
    assert mirgff3.place(seq, seq, {'b': second, 'a': first}).hairpin == 'a'  # a tie goes to the first by name


# Reads inside the window, placed alike by the benchmark's isomirs.variant() (smallrna/benchmark/.tests/test_production_agreement.py)
INSIDE = [(0, 0, 0, 0), (-1, 0, 0, 0), (2, -1, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 1, 1, 0), (0, 0, 0, 6), (1, 0, 0, 11)]




def features():
    return {'m5': {'kind': 'mature', 'sequence': mature('5p'), 'hairpins': ['hp']},
            'm3': {'kind': 'mature', 'sequence': mature('3p'), 'hairpins': ['hp']},
            'hp-arm': {'kind': 'arm', 'sequence': '', 'hairpins': ['hp']}}


def test_isomir_rows_record_hits_weights_and_merge_rows_of_one_read_and_mirna():
    canonical, shared, far = mature('5p'), window('3p', 0, -1), window('5p', -5, 0)
    counted = [(canonical, 'm5', [3, 1], 'm5', 2),
               (canonical, 'm5', [2, 0], 'm5(x)', 2),  # two hits of one read on one feature
               (shared, 'm3', [5, 5], 'm3', 2), (shared, 'hp-arm', [5, 5], 'hp-arm', 2),  # a read on two features
               (far, 'm5', [0, 4], 'hp-5p', 1)]
    rows = {(r['read'], r['mirna']): r for r in mirgff3.isomir_rows(counted, features(), {'hp': HAIRPIN})}
    first = rows[(canonical, 'm5')]
    assert first['counts'] == {0: 5.0, 1: 1.0} and first['route_name'] == 'm5,m5(x)'
    assert (first['hits'], first['weight'], first['route_hits']) == (1, 1.0, 2)
    assert [(rows[(shared, m)]['hits'], rows[(shared, m)]['weight']) for m in ('m3', 'hp-arm')] == [(2, 0.5), (2, 0.5)]
    assert rows[(shared, 'm3')]['placement'] == 'placed' and rows[(shared, 'm3')]['iso_3p'] == -1
    arm = rows[(shared, 'hp-arm')]
    assert arm['placement'] == mirgff3.NO_MATURE and arm['variant'] == 'NA' and (arm['start'], arm['end']) == (57, 77)
    beyond = rows[(far, 'm5')]
    assert beyond['placement'] == mirgff3.BEYOND and (beyond['iso_5p'], beyond['iso_snv'], beyond['variant']) == (0, 0, 'NA')
    assert (beyond['hairpin'], beyond['start']) == ('hp', 8)  # located on the hairpin, without variant fields


def test_a_read_longer_than_every_hairpin_spans_the_one_it_holds_best():
    # biocore counts a read that only overlaps an arm (#628): one longer than the hairpin is beyond the window
    read = 'AC' + HAIRPIN[:40] + other(HAIRPIN[40]) + HAIRPIN[41:] + 'GT'
    worse = HAIRPIN[:30] + ''.join(other(b) for b in HAIRPIN[30:50]) + HAIRPIN[50:]
    assert mirgff3.locate(read, {'hp': HAIRPIN, 'hq': worse}) == ('hp', 1, 90, '2S90M2S')
    # a hairpin the read fits comes first, as before
    assert mirgff3.locate(read, {'hp': HAIRPIN, 'long': 'TTTT' + HAIRPIN + 'TTTT'}) == ('long', 3, 96, '')
    row, = mirgff3.isomir_rows([(read, 'm5', [2], 'm5', 1)], features(), {'hp': HAIRPIN})
    assert (row['placement'], row['hairpin'], row['start'], row['end'], row['variant'], row['cigar']) == \
        (mirgff3.BEYOND, 'hp', 1, 90, 'NA', '2S90M2S')


def flank(n, avoid):
    """`n` bases that, before or after `avoid`, make a read that matches no hairpin position exactly."""
    rng = random.Random(700 + n)
    while True:
        bases = ''.join(rng.choice('ACGT') for _ in range(n))
        if bases + avoid not in HAIRPIN and avoid + bases not in HAIRPIN:
            return bases


def test_a_read_that_runs_past_its_hairpin_is_clipped_to_its_bases_on_it():
    """#700: biocore counts a read on an arm it overlaps, so a read can run from the arm past the hairpin's end into
    the genome's flank. Its start and end are its bases on the hairpin, and its Cigar soft-clips the others; at either
    end, from MIN_OVERLAP bases on. A read that matches the hairpin exactly somewhere lies there."""
    after = HAIRPIN[-12:] + flank(10, HAIRPIN[-12:])  # 12 nt of the 3p arm's end, then 10 of the flank
    assert mirgff3.locate(after, {'hp': HAIRPIN}) == ('hp', 79, 90, '12M10S')
    before = flank(10, HAIRPIN[:14]) + HAIRPIN[:14]
    assert mirgff3.locate(before, {'hp': HAIRPIN}) == ('hp', 1, 14, '10S14M')
    short = HAIRPIN[-11:] + flank(11, HAIRPIN[-11:])  # 11 nt: too few to say, so the best ungapped position
    hairpin, start, end, cigar = mirgff3.locate(short, {'hp': HAIRPIN})
    assert cigar == '' and end - start + 1 == len(short)
    inside = HAIRPIN[60:82]  # its last 12 nt would also fit the end of another hairpin
    assert mirgff3.locate(inside, {'hp': HAIRPIN, 'hq': flank(30, '') + HAIRPIN[70:82]}) == ('hp', 61, 82, '')
    # the longest overlap, whichever hairpin it is on
    longer = HAIRPIN[-16:] + flank(6, HAIRPIN[-16:])  # 16 nt end 'hp'; 13 of them end 'aa', which comes first by name
    assert mirgff3.locate(longer, {'aa': flank(40, '') + longer[:13], 'hp': HAIRPIN}) == ('hp', 75, 90, '16M6S')
    # through isomir_rows and the file: beyond the window, the clip in the Cigar
    row, = mirgff3.isomir_rows([(after, 'm3', [3], 'm3', 1)], features(), {'hp': HAIRPIN})
    assert (row['placement'], row['start'], row['end'], row['cigar'], row['variant']) == (mirgff3.BEYOND, 79, 90, '12M10S', 'NA')


def test_isomir_rows_reject_a_read_given_two_hit_counts():
    with pytest.raises(ValueError, match='hits in the route'):
        mirgff3.isomir_rows([(mature('5p'), 'm5', [1, 0], 'm5', 1), (mature('5p'), 'm3', [1, 0], 'm3', 2)], features(), {'hp': HAIRPIN})


def test_isomir_rows_reject_an_unknown_mirna():
    with pytest.raises(ValueError, match='not a miRNA feature'):
        mirgff3.isomir_rows([(mature('5p'), 'nope', [1], 'nope', '')], features(), {'hp': HAIRPIN})


def test_layer_rules():
    def row(placement='placed', **kw):
        return dict(dict(placement=placement, iso_5p=0, iso_3p=0, iso_add3p=0, iso_snv=0), **kw)
    cases = {'canonical': row(), 'templated': row(iso_5p=-1, iso_3p=2), 'templated_tails': row(iso_3p=-1, iso_add3p=2),
             'all_forms': row(iso_snv=1)}
    order = list(mirgff3.LAYER_RULES)
    for kind, r in cases.items():
        assert [mirgff3.in_layer(layer, r) for layer in order] == [order.index(layer) >= order.index(kind) for layer in order]
    for status in (mirgff3.BEYOND, mirgff3.NO_MATURE):
        assert [mirgff3.in_layer(layer, row(status)) for layer in order] == [False, False, False, True]
    assert mirgff3.DEFAULT_LAYER == 'templated_tails'


def test_mirgff3_round_trip(tmp_path):
    reads = [mature('5p'), substitute(window('5p', -1, 2), 9) + tail('5p', 2, 1), window('5p', -5, 0), mature('3p') + tail('3p', 0, 2)]
    counted = [(r, 'm5' if i < 3 else 'm3', [i + 1, 0.25 * i], 'name {};x'.format(i), i + 1) for i, r in enumerate(reads)]
    counted.append((window('3p', 1, 0), 'hp-arm', [0, 7], 'hp-arm', 1))
    counted.append((HAIRPIN[-12:] + flank(10, HAIRPIN[-12:]), 'm3', [0, 2], 'past', 1))  # runs past the hairpin (#700)
    rows = mirgff3.isomir_rows(counted, features(), {'hp': HAIRPIN})
    path = tmp_path / 'route.gff'
    mirgff3.write(path, rows, ['S1', 'S 2'], 'mirbase', '22', ['unitas image:1'], ['REFERENCE: x'])
    text = path.read_text().splitlines()
    assert text[:5] == ['## mirGFF3. VERSION 1.2', '## source-ontology: miRBase 22 doi:10.25504/fairsharing.hmgte8',
                        '## TOOLS: unitas image:1', '## REFERENCE: x', '## COLDATA: S1,S 2']
    canonical = next(line for line in text if 'Read={};'.format(mature('5p')) in line).split('\t')
    assert canonical[:8] == ['hp', 'miRBase', 'ref_miRNA', '13', '34', '.', '+', '.']
    assert 'Variant=NA;Cigar=22M;Hits=1;Expression=1,0;Filter=PASS;placement=placed' in canonical[8]
    assert 'route_name=name%200%3Bx' in canonical[8] and 'UID=' not in canonical[8]
    assert any('Filter=PASS:ignore;placement=beyond_limits' in line for line in text)
    past = next(line for line in text if 'route_name=past' in line).split('\t')
    assert past[3:5] == ['79', '90'] and 'Variant=NA;Cigar=12M10S;' in past[8]
    header, samples, back = mirgff3.read(path)
    assert samples == ['S1', 'S 2'] and header['mirGFF3'] == '1.2' and header['REFERENCE'] == 'x'
    keys = ['read', 'mirna', 'hairpin', 'start', 'end', 'counts', 'hits', 'weight', 'placement', 'route_name', 'route_hits',
            'iso_5p', 'iso_3p', 'iso_add3p', 'iso_add3p_nt', 'iso_snv', 'iso_snv_pos', 'iso_snv_region', 'iso_snv_ref',
            'iso_snv_alt', 'variant', 'cigar']
    assert [{k: r[k] for k in keys} for r in back] == [{k: r[k] for k in keys} for r in rows]


def test_the_placement_window_is_written_to_the_header_and_read_back(tmp_path):
    path = tmp_path / 'route.gff'
    mirgff3.write(path, [], ['S1'], 'mirbase', '22', ['unitas image:1'], [mirgff3.window_header()])
    header, _, _ = mirgff3.read(path)
    assert mirgff3.window(header) == {'max_offset': mirgff3.MAX_OFFSET, 'max_added': mirgff3.MAX_ADDED, 'max_substitutions': mirgff3.MAX_SUBSTITUTIONS}
    assert tuple(mirgff3.window(header)) == mirgff3.WINDOW_KEYS
    for bad in ({}, {'PLACEMENT': 'gcf-workflows mirgff3.py'}, {'PLACEMENT': 'MAX_OFFSET 3, MAX_ADDED x, MAX_SUBSTITUTIONS 1'}):
        with pytest.raises(ValueError, match='no placement window'):
            mirgff3.window(bad)


def test_a_repeated_header_line_stops_the_read(tmp_path):
    path = tmp_path / 'route.gff'
    mirgff3.write(path, [], ['S1'], 'mirbase', '22', ['unitas image:1'], [mirgff3.window_header(), mirgff3.window_header()])
    with pytest.raises(ValueError, match="header line 'PLACEMENT' is repeated"):
        mirgff3.read(path)
