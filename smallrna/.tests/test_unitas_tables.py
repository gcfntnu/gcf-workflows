"""Delivered UNITAS tables have one orientation and a run-independent row order (#265)."""
from pathlib import Path
import subprocess
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / 'smallrna/rules/quant/scripts'
SAMPLES = {'S1': 1, 'S2': 2}

MIRS = [('mmu-miR-1a-3p', 10), ('mmu-let-7a-5p', 30), ('mmu-miR-21a-5p', 20)]
# unitas.tRF-table.txt rows: source tRNA, fragment type, fractionated and absolute reads. Gly-GCC has two gene copies;
# MT-TA has its Ensembl record and its pre-tRNA record. The fractionated reads add up to the tRNA class (12).
TRF_TYPES = ['5p-tR-halves', '5p-tRFs', '3p-tR-halves', '3p-CCA-tRFs', '3p-tRFs', 'tRF-1', 'tRNA-leader', 'misc-tRFs']
TRF_ROWS = [('tRNA-Gly-GCC-1-1', '5p-tR-halves', 3, 3), ('tRNA-Gly-GCC-2-1', '5p-tR-halves', 2, 5),
            ('tRNA-Glu-CTC-1-1', '5p-tRFs', 3.5, 6), ('tRNA-Glu-CTC-1-1', 'tRF-1', 0.5, 1),
            ('MT-TA-ENSG00000210127.1', '3p-CCA-tRFs', 2, 2), ('MT-TA', 'tRNA-leader', 1, 1)]
ISOMIRS = [('TGAGGTAGTAGGTTGTATAGTT', 'mmu-let-7a-5p', 12), ('TGAGGTAGTAGGTTGTATAGT', 'mmu-let-7a-5p(3p-1)', 4),
           ('TAGCTTATCAGACTGATGTTGA', 'mmu-miR-21a-5p', 9)]
ANNOTATION = [('miRNA', 0, 60), ('mmu-let-7a-5p', 1, 30), ('mmu-miR-21a-5p', 1, 20),
              ('tRNA', 0, 12), ("5'-tR-half", 1, 7), ('tRNA-Gly-GCC', 2, 5)]


def write_unitas(base, reverse):
    """Per-sample UNITAS-style files; `reverse` lists rows in the opposite order."""
    order = (lambda rows: rows[::-1]) if reverse else (lambda rows: rows)
    for sample, scale in SAMPLES.items():
        out = base / sample
        out.mkdir(parents=True)
        (out / 'miR-table_Mouse.simplified.txt').write_text(
            'miRNA\treads\n' + ''.join(f'{name}\t{count * scale}\n' for name, count in order(MIRS)))
        header = 'source_tRNA\t' + '\t'.join(f'{t} ({kind})' for t in TRF_TYPES for kind in ('fractionated', 'absolute'))
        trf = {}
        for name, kind, fractionated, absolute in TRF_ROWS:
            row = trf.setdefault(name, [0] * (2 * len(TRF_TYPES)))
            row[2 * TRF_TYPES.index(kind)] += fractionated * scale
            row[2 * TRF_TYPES.index(kind) + 1] += absolute * scale
        (out / 'unitas.tRF-table.txt').write_text(
            'NOTE: SEQUENCE READS MAY MAP TO MORE THAN ONE REFERENCE SEQUENCE.\n'
            'FRACTIONATED READ COUNTS ACCOUNT FOR MULTIPLE HITS OF ONE SEQUENCE.\n\n' + header + '\n'
            + ''.join(name + '\t' + '\t'.join(map(str, values)) + '\n' for name, values in order(list(trf.items()))))
        (out / 'unitas.miR-table_Mouse.txt').write_text(
            'sequence\tmiR-name\ttotal_reads\n' + ''.join(f'{seq}\t{name}\t{count * scale}\n' for seq, name, count in order(ISOMIRS)))
        # Annotation summary: three spaces per level. Children follow their parent; parents may be reordered.
        blocks = [[r for r in ANNOTATION[:3]], [r for r in ANNOTATION[3:]]]
        lines = [f"{'   ' * level}{name}\t{count * scale}\n" for block in order(blocks) for name, level, count in block]
        (out / 'unitas.annotation_summary.txt').write_text(''.join(lines))


def build(tmp_path, reverse):
    base = tmp_path / ('reversed' if reverse else 'forward')
    write_unitas(base / 'unitas', reverse)
    tables = base / 'tables'
    tables.mkdir()
    files = lambda name: [str(base / 'unitas' / s / name) for s in SAMPLES]
    def run(script, args, stdout=None):
        with open(stdout, 'w') if stdout else open('/dev/null', 'w') as out:
            subprocess.run([sys.executable, str(SCRIPTS / script), *args], check=True, stdout=out)
    run('unitas_mirtable.py', files('miR-table_Mouse.simplified.txt'), tables / 'mir_counts.tsv')
    run('unitas_trftable.py', ['--tables', *files('unitas.tRF-table.txt'), '--summaries', *files('unitas.annotation_summary.txt')],
        tables / 'trf_counts.tsv')
    run('unitas_isomirtable.py', [*files('unitas.miR-table_Mouse.txt'), '--output', str(tables / 'isomir_counts.tsv')])
    run('unitas_isotrftable.py', files('unitas.tRF-table.txt'), tables / 'isotrf_counts.tsv')
    run('unitas_annotations.py', files('unitas.annotation_summary.txt'), tables / 'annotations.tsv')
    return tables


@pytest.fixture
def tables(tmp_path):
    return build(tmp_path, reverse=False), build(tmp_path, reverse=True)


@pytest.mark.parametrize('name', ['mir_counts.tsv', 'trf_counts.tsv', 'isomir_counts.tsv', 'isomir_counts_anno.tsv',
                                  'isotrf_counts.tsv', 'annotations.tsv'])
def test_tables_do_not_depend_on_unitas_row_order(tables, name):
    forward, reverse = tables
    assert (forward / name).read_bytes() == (reverse / name).read_bytes()


def test_count_tables_have_features_as_rows_and_samples_as_columns(tables):
    forward, _ = tables
    for name in ['mir_counts.tsv', 'trf_counts.tsv', 'isomir_counts.tsv']:
        table = pd.read_csv(forward / name, sep='\t', index_col=0)
        assert list(table.columns) == list(SAMPLES), name
        assert list(table.index) == sorted(table.index), name
    isomirs = pd.read_csv(forward / 'isomir_counts.tsv', sep='\t', index_col=0)
    assert isomirs.loc['TGAGGTAGTAGGTTGTATAGTT|mmu-let-7a-5p', 'S2'] == 24
    anno = pd.read_csv(forward / 'isomir_counts_anno.tsv', sep='\t', index_col=0)
    assert list(anno.index) == list(isomirs.index)


def test_isotrf_table_is_tab_separated(tables):
    forward, _ = tables
    header = (forward / 'isotrf_counts.tsv').read_text().splitlines()[0].split('\t')
    assert header[0] == 'source_tRNA' and header[-1] == 'Sample_ID' and '5p-tR-halves (fractionated)' in header


def test_trf_counts_are_isoacceptors_with_mitochondrial_and_pre_trna_reads(tables):
    """#558: gene copies summed per isoacceptor, mitochondrial records per tRNA, fractionated counts of every fragment
    type (tRF-1 and tRNA-leader included), adding up to the tRNA class."""
    forward, _ = tables
    table = pd.read_csv(forward / 'trf_counts.tsv', sep='\t', index_col=0)
    assert table.to_dict('index') == {'MT-TA': {'S1': 3.0, 'S2': 6.0}, 'tRNA-Glu-CTC': {'S1': 4.0, 'S2': 8.0},
                                      'tRNA-Gly-GCC': {'S1': 5.0, 'S2': 10.0}}
    assert table.sum().tolist() == [12.0, 24.0]


def trftable(tmp_path, *args):
    return subprocess.run([sys.executable, str(SCRIPTS / 'unitas_trftable.py'), *args], capture_output=True, text=True)


def test_trf_counts_stop_when_they_differ_from_the_trna_class(tmp_path):
    base = tmp_path / 'u'
    write_unitas(base, reverse=False)
    summary = base / 'S1' / 'unitas.annotation_summary.txt'
    summary.write_text(summary.read_text().replace('tRNA\t12', 'tRNA\t13'))
    result = trftable(tmp_path, '--tables', *[str(base / s / 'unitas.tRF-table.txt') for s in SAMPLES],
                      '--summaries', *[str(base / s / 'unitas.annotation_summary.txt') for s in SAMPLES])
    assert result.returncode != 0 and 'S1: the tRF table adds up to 12.0 reads, the tRNA class of its summary is 13.0' in result.stderr


def test_trf_counts_stop_on_a_trna_they_cannot_place(tmp_path):
    base = tmp_path / 'u'
    write_unitas(base, reverse=False)
    table = base / 'S1' / 'unitas.tRF-table.txt'
    table.write_text(table.read_text().replace('tRNA-Glu-CTC-1-1', 'Glu-CTC'))
    result = trftable(tmp_path, '--tables', *[str(base / s / 'unitas.tRF-table.txt') for s in SAMPLES],
                      '--summaries', *[str(base / s / 'unitas.annotation_summary.txt') for s in SAMPLES])
    assert result.returncode != 0 and "cannot place tRNA 'Glu-CTC'" in result.stderr


def test_annotation_rows_carry_their_parent_levels(tables):
    forward, _ = tables
    table = pd.read_csv(forward / 'annotations.tsv', sep='\t', keep_default_na=False)
    s1 = table[table.Sample_ID == 'S1']
    assert list(zip(s1.Level1, s1.Level2, s1.Level3, s1.Count)) == [
        ('miRNA', '', '', 60), ('miRNA', 'mmu-let-7a-5p', '', 30), ('miRNA', 'mmu-miR-21a-5p', '', 20),
        ('tRNA', '', '', 12), ('tRNA', "5'-tR-half", '', 7), ('tRNA', "5'-tR-half", 'tRNA-Gly-GCC', 5)]
