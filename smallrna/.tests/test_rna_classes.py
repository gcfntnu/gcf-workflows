"""The RNA class map shared by the quantification routes (#555, #526; smallrna/rules/quant/rna_classes.tsv and
scripts/rna_classes.py): its levels, its agreement with the benchmark's classes and the Y RNA and mitochondrial rules."""
import importlib.util
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('rna_classes', ROOT / 'smallrna/rules/quant/scripts/rna_classes.py')
rna_classes = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rna_classes)
sys.path.insert(0, str(ROOT / 'smallrna/benchmark'))
import classes  # noqa: E402

# The precedence decided for biocore 2.0 (#526) and UNITAS (#555): lower levels win, one level shares.
LEVELS = {'miRNA': 1, 'hairpin': 1, 'tRNA': 2, 'rRNA': 3, 'snoRNA': 4, 'snRNA': 4, 'misc ncRNA': 4, 'mRNA': 5, 'lncRNA': 6,
          'pseudogene': 7, 'other': 8}


def test_levels_are_the_agreed_precedence():
    table = rna_classes.load()
    assert {name: level for name, level in table.values()} == LEVELS
    assert rna_classes.level('misc ncRNA') == 4


# The benchmark's `miRNA` is the routes' own mature label; Ensembl's miRNA biotype (the hairpin gene) is the class
# hairpin here, as the benchmark files RNAcentral/Ensembl hairpins under other keys.
NOT_NATIVE = {'miRNA': 'hairpin'}


@pytest.mark.parametrize('biotype', sorted(rna_classes.load()))
def test_benchmark_classes_agree(biotype):
    expected = NOT_NATIVE.get(biotype, classes.common(biotype))
    assert rna_classes.lookup(biotype)[0] == expected
    assert expected in classes.CLASSES


def test_y_rna_genes_as_in_the_misc_rna_table():  # one list once the misc_RNA table is exported from the object (#555)
    spec = importlib.util.spec_from_file_location('unitas_misc_rna', ROOT / 'smallrna/rules/quant/scripts/unitas_misc_rna.py')
    unitas_misc_rna = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(unitas_misc_rna)
    assert rna_classes.Y_RNA_GENES == set(unitas_misc_rna.Y_RNA_GENES)
    assert rna_classes.Y_RNA_BIOTYPES == set(unitas_misc_rna.Y_RNA_CLASSES)


def test_unknown_biotype_stops():
    with pytest.raises(ValueError, match="'novel_biotype' has no row"):
        rna_classes.lookup('novel_biotype')
    with pytest.raises(ValueError, match="'piRNA' has no row"):
        rna_classes.level('piRNA')


@pytest.mark.parametrize('biotype, gene_id, expected', [
    ('lncRNA', 'ENSG00000286171.1', ('misc ncRNA', 4)),  # human RNY5
    ('lncRNA', 'ENSMUSG00000138036', ('misc ncRNA', 4)),  # mouse Rny1, unversioned
    ('Y_RNA', 'ENSRNOG00000000001.1', ('misc ncRNA', 4)),  # rat
    ('Y_RNA', None, ('misc ncRNA', 4)),
    ('lncRNA', 'ENSG00000286171000.1', ('lncRNA', 6)),  # not a prefix match
    ('lncRNA', None, ('lncRNA', 6)),
    ('Mt_tRNA', 'ENSG00000210049.1', ('tRNA', 2)),
])
def test_classify(biotype, gene_id, expected):
    assert rna_classes.classify(biotype, gene_id) == expected


@pytest.mark.parametrize('name, expected', [
    ('MT-ND1', True), ('mt-Tf', True), ('Mt-nd1', True), ('MT-RNR2', True),
    ('MTND1P23', False), ('MT1A', False), ('AY172581.9', False), ('', False), ('SMT-1', False),
])
def test_is_mitochondrial(name, expected):
    assert rna_classes.is_mitochondrial(name) is expected


@pytest.mark.parametrize('text, message', [
    ('biotype\tclass\n', 'header must be'),
    ('biotype\tclass\tlevel\nlncRNA\tlncRNA\t6\nlncRNA\tlncRNA\t6\n', ':3: biotype lncRNA twice'),
    ('biotype\tclass\tlevel\nlncRNA\tlncRNA\t6\nTEC\tlncRNA\t5\n', ':3: class lncRNA on levels 6 and 5'),
    ('biotype\tclass\tlevel\nlncRNA\tlncRNA\t0\n', ":2: level '0' is not a positive integer"),
    ('biotype\tclass\tlevel\nlncRNA\tlncRNA\tx\n', ":2: level 'x' is not a positive integer"),
    ('biotype\tclass\tlevel\nlncRNA\t\t6\n', ':2: expected 3 non-empty fields'),
])
def test_load_stops_on_a_wrong_table(tmp_path, text, message):
    path = tmp_path / 'rna_classes.tsv'
    path.write_text(text)
    with pytest.raises(ValueError, match=message):
        rna_classes.load(path)
