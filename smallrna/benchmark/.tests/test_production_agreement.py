"""Where the benchmark's code must agree with production's (#657): the RNA classes (production's class map,
smallrna/rules/quant/scripts/rna_classes.py, and the benchmark's classes.py) and the isomiR variant classes (production's
placement, smallrna/rules/quant/scripts/mirgff3.py, starts from the benchmark's isomirs.variant()). Production's tests
import no benchmark code; these run with the benchmark's tests and also on production changes (the small-RNA CI)."""
import importlib.util
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'smallrna/benchmark'))
sys.path.insert(0, str(ROOT / 'smallrna/.tests'))
spec = importlib.util.spec_from_file_location('rna_classes', ROOT / 'smallrna/rules/quant/scripts/rna_classes.py')
rna_classes = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rna_classes)

import classes  # noqa: E402
import isomirs  # noqa: E402
from test_mirgff3 import ARMS, HAIRPIN, INSIDE, VARIANT_CLASSES, mature, placed, substitute, tail, window  # noqa: E402

# The benchmark's `miRNA` is the routes' own mature label; Ensembl's miRNA biotype (the hairpin gene) is the class
# hairpin here, as the benchmark files RNAcentral/Ensembl hairpins under other keys.
NOT_NATIVE = {'miRNA': 'hairpin'}


@pytest.mark.parametrize('biotype', sorted(rna_classes.load()))
def test_benchmark_classes_agree(biotype):
    expected = NOT_NATIVE.get(biotype, classes.common(biotype))
    assert rna_classes.lookup(biotype)[0] == expected
    assert expected in classes.CLASSES


@ARMS
@pytest.mark.parametrize('shift, end, added, kind', VARIANT_CLASSES)
def test_the_benchmark_names_each_placed_class_alike(arm, shift, end, added, kind):
    assert isomirs.kind(isomirs.Variant(shift, end, tail(arm, end, added), 0)) == kind


@ARMS
@pytest.mark.parametrize('shift, end, added, position', INSIDE)
def test_placement_agrees_with_the_benchmark_variant_inside_the_window(arm, shift, end, added, position):
    read = window(arm, shift, end)
    read = (substitute(read, position) if position else read) + tail(arm, end, added)
    p = placed(read, arm)
    v = isomirs.variant(read, mature(arm), HAIRPIN)
    assert (p.iso_5p, p.iso_3p, p.add, 1 if p.snv_pos else 0) == tuple(v)
