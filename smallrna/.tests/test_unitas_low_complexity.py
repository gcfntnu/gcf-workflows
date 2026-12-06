"""unitas_low_complexity.py (#559): the matures UNITAS's low-complexity filter removes, from UNITAS's run on the dump's
matures, and the samples' removed reads that fit them. UNITAS itself does not run here: its matrices are synthetic."""
import csv
import itertools
import random
import subprocess
import sys

import unitas_fixture
from unitas_fixture import H9001, H9003B, LET7, MATURES, SAME, SAMPLES, SCRIPTS, run_low_complexity, write_low_complexity

SCRIPT = SCRIPTS / 'unitas_low_complexity.py'

import mirgff3  # noqa: E402  (SCRIPTS is on sys.path through unitas_fixture)
import unitas_low_complexity  # noqa: E402


def rows(path):
    with open(path, newline='') as fh:
        return list(csv.reader(fh, delimiter='\t'))


def test_the_fastq_has_one_read_per_mature_sequence(tmp_path):
    unitas_fixture.write_dump(tmp_path / 'dump')
    result = subprocess.run([sys.executable, str(SCRIPT), 'fastq', '--dump', str(tmp_path / 'dump'), '--organism', 'mus_musculus'],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert lines[1::4] == list(dict.fromkeys(seq for _, _, seq in MATURES))   # SAME, two matures' sequence, once
    assert all(q == 'I' * len(s) for s, q in zip(lines[1::4], lines[3::4])) and len(set(lines[0::4])) == len(lines) // 4


def test_the_tables_list_the_removed_matures_and_the_reads_that_fit_them(tmp_path):
    unitas_fixture.write_dump(tmp_path / 'dump')
    result = run_low_complexity(tmp_path, *write_low_complexity(tmp_path))
    assert result.returncode == 0, result.stderr
    # every feature of a removed sequence, in the dump's order
    assert rows(tmp_path / 'lc/matures.tsv') == [['sequence', 'mirna_ids'], [H9001[12:34], 'miR-9001-5p'], [SAME, 'miR-9003a-3p,miR-9003b-3p']]
    table = rows(tmp_path / 'lc/reads.tsv')
    header, body = table[0], {(r[0], r[1]): dict(zip(table[0], r)) for r in table[1:]}
    assert header[-2:] == SAMPLES and header[:3] == ['read', 'mirna', 'hairpin']
    # a read goes to the feature UNITAS counts its sequence under (the last name, miR-9003b-3p), on its best hairpin; an
    # isomiR of a mature the filter keeps (let-7z-5p one base shorter) is listed too
    assert set(body) == {(SAME, 'miR-9003b-3p'), (SAME + H9003B[76], 'miR-9003b-3p'), (H9001[12:34], 'miR-9001-5p'),
                         (LET7[:-1], 'let-7z-5p')}
    assert (body[(LET7[:-1], 'let-7z-5p')]['variant'], body[(LET7[:-1], 'let-7z-5p')]['S2']) == ('iso_3p:-1', '1')
    exact = body[(SAME, 'miR-9003b-3p')]
    assert (exact['variant'], exact['S1'], exact['S2'], exact['hits']) == ('NA', '3', '1', '1')
    longer = body[(SAME + H9003B[76], 'miR-9003b-3p')]
    assert (longer['hairpin'], longer['iso_3p'], longer['variant'], longer['S1'], longer['S2']) == ('miR-9003b', '1', 'iso_3p:+1', '2', '0')
    assert (body[(H9001[12:34], 'miR-9001-5p')]['S1'], body[(H9001[12:34], 'miR-9001-5p')]['S2']) == ('0', '2')
    # the repeat fits no removed mature; miRNA reads are not the filter's
    assert not any(r[0] in ('TG' * 11, LET7) for r in table[1:])


def test_the_reads_do_not_depend_on_which_matures_are_removed(tmp_path):
    """No mature removed: the matures table has no rows, and the removed reads are listed as before; without removed
    reads that fit, the reads table has none."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    result = run_low_complexity(tmp_path, *write_low_complexity(tmp_path))
    assert result.returncode == 0, result.stderr
    listed = rows(tmp_path / 'lc/reads.tsv')
    result = run_low_complexity(tmp_path, *write_low_complexity(tmp_path, flagged=()))
    assert result.returncode == 0, result.stderr
    assert rows(tmp_path / 'lc/matures.tsv') == [['sequence', 'mirna_ids']] and rows(tmp_path / 'lc/reads.tsv') == listed
    result = run_low_complexity(tmp_path, *write_low_complexity(tmp_path, reads={'TG' * 11: {'S1': 1}}))
    assert result.returncode == 0, result.stderr
    assert len(rows(tmp_path / 'lc/reads.tsv')) == 1


def test_a_run_that_lacks_a_mature_sequence_stops(tmp_path):
    """The run on the matures must hold every mature sequence: another run's matrix would flag nothing."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    filtered, matrices = write_low_complexity(tmp_path)
    filtered.write_text(''.join(line for line in filtered.read_text().splitlines(True) if not line.startswith(SAME)))
    result = run_low_complexity(tmp_path, filtered, matrices)
    assert result.returncode != 0 and '1 of the 6 mature sequences are not in the matrix' in result.stderr, result.stderr


def test_the_matures_table_follows_the_dump_not_the_run(tmp_path):
    """The run's matrix has every mature sequence once, tied at one read: UNITAS may order them either way."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    filtered, matrices = write_low_complexity(tmp_path)
    header, *body = filtered.read_text().splitlines(True)
    filtered.write_text(header + ''.join(reversed(body)))
    result = run_low_complexity(tmp_path, filtered, matrices)
    assert result.returncode == 0, result.stderr
    assert rows(tmp_path / 'lc/matures.tsv')[1:] == [[H9001[12:34], 'miR-9001-5p'], [SAME, 'miR-9003a-3p,miR-9003b-3p']]


def test_a_read_on_two_rows_of_a_sample_stops_and_leaves_the_tables(tmp_path):
    """The step stops; the tables of an earlier run stay as they were (both are written only at the end)."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    filtered, matrices = write_low_complexity(tmp_path)
    assert run_low_complexity(tmp_path, filtered, matrices).returncode == 0
    before = [(tmp_path / 'lc' / n).read_text() for n in ('matures.tsv', 'reads.tsv')]
    filtered, matrices = write_low_complexity(tmp_path, flagged=())
    matrices[0].write_text(matrices[0].read_text() + '{}\t5\tlow_complexity\t\n'.format(SAME))
    result = run_low_complexity(tmp_path, filtered, matrices)
    assert result.returncode != 0 and 'is on two rows' in result.stderr, result.stderr
    assert [(tmp_path / 'lc' / n).read_text() for n in ('matures.tsv', 'reads.tsv')] == before


def test_a_run_on_other_reads_than_the_matures_stops(tmp_path):
    """The run on the matures has each mature sequence on one row with one read, and nothing else."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    for change, message in ((lambda t: t + '{}\t1\tlow_complexity\t\n'.format(SAME), 'is on two rows'),
                            (lambda t: t.replace('{}\t1\t'.format(SAME), '{}\t2\t'.format(SAME)), 'with 2 reads'),
                            (lambda t: t + 'TGTGTGTGTGTGTGTGTGTGTG\t1\tlow_complexity\t\n', 'with 1 reads; expected the dump'),
                            (lambda t: t.replace('{}\t1\tlow_complexity'.format(SAME), '{}\t1\tlow_complexity\tmiR'.format(SAME)),
                             'low_complexity with other labels')):
        filtered, matrices = write_low_complexity(tmp_path)
        filtered.write_text(change(filtered.read_text()))
        result = run_low_complexity(tmp_path, filtered, matrices)
        assert result.returncode != 0 and message in result.stderr, (message, result.stderr)


def test_a_full_cache_of_unplaced_reads_changes_nothing(tmp_path, monkeypatch):
    """The reads placed on no mature are forgotten when the cache is full (UNPLACED_CACHE): the tables stay the same.
    Three unplaced reads in both samples, so a cache of one is cleared again and again."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    reads = dict(unitas_fixture.LOW_COMPLEXITY_READS, **{'CA' * 11: {'S1': 1, 'S2': 2}, 'A' * 20: {'S1': 3, 'S2': 1}})
    filtered, matrices = write_low_complexity(tmp_path, reads=reads)
    assert run_low_complexity(tmp_path, filtered, matrices).returncode == 0
    expected = rows(tmp_path / 'lc/reads.tsv')
    monkeypatch.setattr(unitas_low_complexity, 'UNPLACED_CACHE', 1)
    tried = []
    monkeypatch.setattr(unitas_low_complexity, 'fits', lambda read, index, real=unitas_low_complexity.fits: tried.append(read) or real(read, index))
    unitas_low_complexity.table(tmp_path / 'dump', 'mus_musculus', filtered, matrices, tmp_path / 'lc/m.tsv', tmp_path / 'lc/r.tsv')
    assert rows(tmp_path / 'lc/r.tsv') == expected
    assert tried.count('TG' * 11) == 2  # placed again in S2: the cache was cleared


def test_a_low_complexity_read_with_other_labels_stops(tmp_path):
    unitas_fixture.write_dump(tmp_path / 'dump')
    filtered, matrices = write_low_complexity(tmp_path)
    matrices[0].write_text(matrices[0].read_text().replace('low_complexity\t', 'low_complexity\tmiR-9001-5p\t', 1))
    result = run_low_complexity(tmp_path, filtered, matrices)
    assert result.returncode != 0 and 'low_complexity with other labels' in result.stderr, result.stderr


def test_the_substring_test_passes_every_read_the_placement_places():
    """`pieces` spares placing reads that cannot fit: every read mirgff3.place places on the mature holds one of them.
    Reads around repeat-rich and random matures: every offset at both ends, every added tail, every single substitution
    and pairs of them, and random reads of the lengths the window allows."""
    rng = random.Random(559)
    rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    for mature in ('TGAGTGTGTGTGTGTGAGTGTGTG', 'CCGGCCGCCGGCTCCGCCCCG', rnd(22), rnd(19)):
        hairpin = rnd(20) + mature + rnd(20)
        target = unitas_low_complexity.Index([('m', mature, {'h': hairpin})])
        reads = set()
        for start, end in itertools.product(range(-4, 5), repeat=2):
            templated = hairpin[20 + start:20 + len(mature) + end]
            for tail in ('', 'A', 'CC', 'GTA', 'TTTT'):
                read = templated + tail
                reads.add(read)
                for i in range(len(read)):
                    reads.update(read[:i] + b + read[i + 1:] for b in 'ACGT')
                for i, j in itertools.combinations(range(0, len(read), 3), 2):
                    reads.add(read[:i] + 'N' + read[i + 1:j] + 'N' + read[j + 1:])
        reads.update(rnd(rng.randint(len(mature) - 6, len(mature) + 9)) for _ in range(2000))
        placed = 0
        for read in reads:
            brute = mirgff3.place(read, mature, {'h': hairpin})
            assert [p for _, p in unitas_low_complexity.fits(read, target)] == ([brute] if brute else []), (mature, read)
            placed += brute is not None
        assert placed > 100


def test_the_index_finds_every_mature_a_read_fits(tmp_path):
    """Over the fixture's matures (two of one sequence, hairpins of several matures): the index's candidates hold every
    mature the placement places a read on, for reads around each mature and random ones."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    import unitas_mirgff3
    _, hairpins = unitas_mirgff3.dump_hairpins(tmp_path / 'dump')
    feats, _ = unitas_mirgff3.features(unitas_mirgff3.dump_matures(tmp_path / 'dump', 'mus_musculus'), hairpins)
    targets = [(k, f['sequence'], {h: hairpins[h] for h in f['hairpins']}) for k, f in feats.items() if f['kind'] == 'mature' and f['route_reads']]
    index = unitas_low_complexity.Index(targets)
    rng = random.Random(5591)
    reads = set()
    for _, mature, holders in targets:
        for h in holders.values():
            at = h.find(mature)
            for a, b in itertools.product(range(-4, 5), repeat=2):
                core = h[max(at + a, 0):at + len(mature) + b]
                reads.update([core, core + 'A', core + 'CG'] + [core[:i] + 'T' + core[i + 1:] for i in range(len(core))])
    reads.update(''.join(rng.choice('ACGT') for _ in range(rng.randint(15, 30))) for _ in range(500))
    for read in reads:
        brute = [(k, p) for k, m, h in targets for p in [mirgff3.place(read, m, h)] if p is not None]
        assert unitas_low_complexity.fits(read, index) == brute, read
