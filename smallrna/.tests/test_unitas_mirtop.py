"""The route's mirGFF3 as mirtop reads it (#549, unitas_mirtop.py): miRBase IDs, whole read counts, UIDs, and the rows
mirtop cannot take left out. mirtop itself is not needed: UIDs come from a stand-in, except in the last test, which
runs where mirtop is installed (its image)."""
import subprocess
import sys

import numpy as np
import pytest

from unitas_fixture import LET7, SCRIPTS, run, write_route

import mirgff3  # noqa: E402
import unitas_mirtop  # noqa: E402

N_READ = LET7[:6] + 'N' + LET7[7:]


def route(tmp_path, scales=(4, 8), extra=()):
    """The fixture route's mirGFF3 and feature table, with whole read counts unless `scales` says otherwise."""
    tables = write_route(tmp_path, scales=scales, extra=extra)
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    return tmp_path


def args(base, output):
    return ['--gff', str(base / 'unitas.mirgff3.gff'), '--features', str(base / 'unitas_mirna_features.tsv'), '--dump', str(base / 'dump'),
            '--organism', 'mus_musculus', '--mirbase-hairpins', str(base / 'hairpin.fa'), '--mirbase-gff', str(base / 'mirbase.gff3'),
            '--output', str(output)]


def converted(base, monkeypatch):
    """Run main() with a stand-in UID (the read itself, marked) and read back the lines and their attributes."""
    monkeypatch.setattr(unitas_mirtop, 'mirtop_uid', lambda: (lambda read: 'uid-' + read))
    output = base / 'mirtop.gff'
    unitas_mirtop.main(args(base, output))
    lines = output.read_text().splitlines()
    rows = [dict(unitas_mirtop.attributes(line.split('\t')[8])) for line in lines if not line.startswith('#')]
    return [line for line in lines if line.startswith('#')], rows


def test_rows_get_mirbase_ids_whole_counts_and_uids(tmp_path, monkeypatch):
    base = route(tmp_path)
    header, rows = converted(base, monkeypatch)
    _, samples, source = mirgff3.read(base / 'unitas.mirgff3.gff')
    by = {(r['Read'], r['mirna_id']): r for r in rows}
    for row in source:
        if row['placement'] == 'no_mature':
            assert (row['read'], row['mirna']) not in by  # a hairpin arm without a mature has no miRBase name
            continue
        out = by[(row['read'], row['mirna'])]
        named = 'mmu-miR-9003a-3p' if row['hairpin'] == 'miR-9003a' else 'mmu-' + row['mirna']  # see the next test
        assert out['UID'] == 'uid-' + row['read'] and out['Name'] == named
        whole = [round(sum(r['counts'].get(j, 0) for r in source if r['read'] == row['read'])) for j in range(len(samples))]
        assert out['Expression'] == ','.join(map(str, whole)) and float(out['weight']) == row['weight']
        assert out['hairpin_id'] == row['hairpin']
    assert any(h.startswith('## MIRTOP: ') and 'rows of features without a miRBase name' in h for h in header)
    assert header[-1].startswith('## COLDATA: ')


def test_the_parent_is_a_mirbase_hairpin_that_holds_the_mature(tmp_path, monkeypatch):
    """miR-9002 is two miRBase hairpins of one sequence; its 3p mature is annotated on the second only."""
    base = route(tmp_path)
    _, rows = converted(base, monkeypatch)
    parents = {r['Name']: r['Parent'] for r in rows}
    assert parents['mmu-miR-9002-5p'] == 'mmu-mir-9002-1' and parents['mmu-miR-9002-3p'] == 'mmu-mir-9002-2'
    assert parents['mmu-miR-9004-5p'] == 'mmu-mir-9004c'  # named differently by miRBase than in the dump
    assert all(r['Parent'].startswith('mmu-') for r in rows)


def test_a_read_on_the_hairpin_of_an_identical_mature_is_named_after_that_mature(tmp_path, monkeypatch):
    """The route counts miR-9003a-3p's and miR-9003b-3p's one sequence under miR-9003b-3p, also for reads on hairpin
    miR-9003a; miRBase annotates miR-9003b-3p on its own hairpin only, so such a read is named after miR-9003a-3p there,
    and keeps the route's feature as mirna_id."""
    base = route(tmp_path)
    _, rows = converted(base, monkeypatch)
    on_a = [r for r in rows if r['hairpin_id'] == 'miR-9003a']
    assert on_a and all((r['Name'], r['Parent'], r['mirna_id']) == ('mmu-miR-9003a-3p', 'mmu-mir-9003a', 'miR-9003b-3p') for r in on_a)
    source = [r for r in mirgff3.read(base / 'unitas.mirgff3.gff')[2] if r['mirna'] == 'miR-9003b-3p']
    assert len(on_a) == len(source)  # none left out


def test_a_multi_hit_read_counts_whole_on_each_mirna(tmp_path, monkeypatch):
    base = route(tmp_path)
    _, rows = converted(base, monkeypatch)
    _, _, source = mirgff3.read(base / 'unitas.mirgff3.gff')
    totals = {}
    for row in source:
        totals.setdefault(row['read'], [0.0, 0.0])
        for j, c in row['counts'].items():
            totals[row['read']][j] += c
    for out in rows:
        assert out['Expression'] == ','.join(str(round(c)) for c in totals[out['Read']])


def test_reads_with_other_bases_are_left_out_and_counted(tmp_path, monkeypatch):
    base = route(tmp_path, extra=[('let-7z-5p', N_READ, {"+N0-3'": 4})])
    header, rows = converted(base, monkeypatch)
    assert N_READ in {r['read'] for r in mirgff3.read(base / 'unitas.mirgff3.gff')[2]}
    assert N_READ not in {r['Read'] for r in rows}
    assert any('1 rows of reads with a base other than A, C, G or T' in h for h in header)


def test_a_mature_is_matched_by_accession_as_well_as_name():
    """Two matures can share a miRBase name with different accessions and sequences: the parent is the hairpin of the
    feature's own accession, and a hairpin with only the other is used only through a mature of the same sequence."""
    matures = {'mir-a': {('miR-x', 'MIMAT1')}, 'mir-b': {('miR-x', 'MIMAT2')}, 'mir-c': {('miR-y', 'MIMAT3')}}
    sequence_of = {'MIMAT1': 'AAAA', 'MIMAT2': 'CCCC', 'MIMAT3': 'CCCC'}
    feature = {'mirbase_name': 'miR-x', 'mirbase_accession': 'MIMAT2', 'sequence': 'CCCC'}
    assert unitas_mirtop.choose_parent(['mir-a', 'mir-b'], matures, feature, sequence_of) == ('mir-b', 'miR-x', 'MIMAT2')
    assert unitas_mirtop.choose_parent(['mir-a'], matures, feature, sequence_of) is None
    assert unitas_mirtop.choose_parent(['mir-a', 'mir-c'], matures, feature, sequence_of) == ('mir-c', 'miR-y', 'MIMAT3')


def test_a_read_on_a_copy_of_the_mature_mirbase_does_not_annotate_is_left_out():
    """#575 review: a hairpin can hold a mature's sequence twice; a read placed on the copy miRBase does not annotate
    (its mature start, read start minus iso_5p, not among miRBase's) is left out and counted, not renamed in place."""
    def line(start, variant):
        return '\t'.join(['hp', 'miRBase', 'isomiR', str(start), str(start + 21), '.', '+', '.',
                          'Read=ACGTACGTACGTACGTACGTAC;Name=f;Parent=hp;Variant={};Cigar=22M;Hits=1;Expression=3;Filter=PASS;'
                          'placement=placed;weight=1.0'.format(variant)])
    features = {'f': {'mirbase_name': 'mmu-miR-f', 'mirbase_accession': 'MIMAT1', 'sequence': 'ACGT'}}
    lines = ['## mirGFF3. VERSION 1.2', line(30, 'NA'), line(9, 'iso_5p:-1'), line(10, 'NA')]
    _, body, left_out = unitas_mirtop.convert(lines, features, lambda h, f: ('mmu-mir-f', 'mmu-miR-f', {30}), lambda r: 'u')
    assert len(body) == 1 and body[0].split('\t')[3] == '30'
    assert left_out == {'reads placed on a copy of the mature miRBase does not annotate on the hairpin': 2}


def test_a_high_count_that_is_not_whole_stops():
    """Only float roundoff passes as whole: 1000000.25 reads is not rounded to 1000000, nor 10000000.00001 in a row of
    500 samples (#575 review: the tolerance follows the read's rows, not the samples); whole counts shared between rows
    as unitas_mirgff3.assign shares them pass in every sample."""
    assert unitas_mirtop.whole_counts([1000000 * 0.3 + 1000000 * 0.7, 7.0], 2, 'here') == '1000000,7'
    for totals in ([1000000.25], [10000000.00001] + [0.0] * 499):
        with pytest.raises(SystemExit):
            unitas_mirtop.whole_counts(totals, 1, 'here')
    rng = np.random.default_rng(1)
    for share in (1 / 3, 0.1, 2 / 7):
        counts = rng.integers(0, 20000000, 500)
        totals = [float(c) * share + float(c) * (1 - share) for c in counts]
        assert unitas_mirtop.whole_counts(totals, 2, 'here') == ','.join(str(c) for c in counts)


def test_a_read_count_that_is_not_whole_stops(tmp_path, monkeypatch):
    base = route(tmp_path, scales=(1, 2))
    monkeypatch.setattr(unitas_mirtop, 'mirtop_uid', lambda: (lambda read: read))
    with pytest.raises(SystemExit):
        unitas_mirtop.main(args(base, base / 'mirtop.gff'))


def test_mirtop_reads_every_row(tmp_path):
    """Where mirtop is installed: its UIDs, and its own validator and export take every row."""
    pytest.importorskip('mirtop')
    import logging
    from mirtop.gff import validator
    base = route(tmp_path)
    output = tmp_path / 'mirtop.gff'
    result = subprocess.run([sys.executable, str(SCRIPTS / 'unitas_mirtop.py'), *args(base, output)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    logging.disable(logging.CRITICAL)
    assert validator._check_file(str(output)) == 0
    n_rows = sum(1 for line in output.read_text().splitlines() if not line.startswith('#'))
    exported = subprocess.run(['mirtop', 'export', '--format', 'isomir', '--hairpin', str(tmp_path / 'hairpin.fa'),
                               '--gtf', str(tmp_path / 'mirbase.gff3'), '--sps', 'mmu', '-o', str(tmp_path / 'export'), str(output)],
                              capture_output=True, text=True, cwd=tmp_path)
    assert exported.returncode == 0, exported.stderr[-2000:]
    table = (tmp_path / 'export' / 'mirtop_rawData.tsv').read_text().splitlines()
    assert len(table) - 1 == n_rows  # every row exported
