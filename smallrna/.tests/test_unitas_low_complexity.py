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
    # a read goes to the feature UNITAS counts its sequence under (the last name, miR-9003b-3p), on its best hairpin
    assert set(body) == {(SAME, 'miR-9003b-3p'), (SAME + H9003B[76], 'miR-9003b-3p'), (H9001[12:34], 'miR-9001-5p')}
    exact = body[(SAME, 'miR-9003b-3p')]
    assert (exact['variant'], exact['S1'], exact['S2'], exact['hits']) == ('NA', '3', '1', '1')
    longer = body[(SAME + H9003B[76], 'miR-9003b-3p')]
    assert (longer['hairpin'], longer['iso_3p'], longer['variant'], longer['S1'], longer['S2']) == ('miR-9003b', '1', 'iso_3p:+1', '2', '0')
    assert (body[(H9001[12:34], 'miR-9001-5p')]['S1'], body[(H9001[12:34], 'miR-9001-5p')]['S2']) == ('0', '2')
    # the repeat fits no removed mature; miRNA reads are not the filter's
    assert not any(r[0] in ('TG' * 11, LET7) for r in table[1:])


def test_no_removed_mature_gives_tables_without_rows(tmp_path):
    unitas_fixture.write_dump(tmp_path / 'dump')
    result = run_low_complexity(tmp_path, *write_low_complexity(tmp_path, flagged=()))
    assert result.returncode == 0, result.stderr
    assert rows(tmp_path / 'lc/matures.tsv') == [['sequence', 'mirna_ids']]
    assert len(rows(tmp_path / 'lc/reads.tsv')) == 1


def test_a_run_that_lacks_a_mature_sequence_stops(tmp_path):
    """The run on the matures must hold every mature sequence: another run's matrix would flag nothing."""
    unitas_fixture.write_dump(tmp_path / 'dump')
    filtered, matrices = write_low_complexity(tmp_path)
    filtered.write_text(''.join(line for line in filtered.read_text().splitlines(True) if not line.startswith(SAME)))
    result = run_low_complexity(tmp_path, filtered, matrices)
    assert result.returncode != 0 and '1 of the 6 mature sequences are not in the matrix' in result.stderr, result.stderr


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
        target = [('m', mature, {'h': hairpin}, unitas_low_complexity.pieces(mature))]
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
