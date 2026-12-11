"""Where the benchmark's code must agree with production's (#657): the RNA classes (production's class map,
smallrna/rules/quant/scripts/rna_classes.py, and the benchmark's classes.py), the isomiR variant classes (production's
placement, smallrna/rules/quant/scripts/mirgff3.py, starts from the benchmark's isomirs.variant()), and the usage step
(#567, usage.py): the DE analysis's files and images it runs (smallrna/analysis/de.smk) and the columns and statuses it
reads from de.R's usage tables (smallrna/analysis/.tests/test_de_usage_tables.py), and the Snakemake benchmark files of
the official routes' steps that resources.py reads. Production's tests import no benchmark code; these run with the
benchmark's tests only (#745)."""
import ast
import importlib.util
import os
from pathlib import Path
import re
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'smallrna/benchmark'))
sys.path.insert(0, str(ROOT / 'smallrna/.tests'))
sys.path.insert(0, str(ROOT / 'smallrna/analysis/.tests'))
spec = importlib.util.spec_from_file_location('rna_classes', ROOT / 'smallrna/rules/quant/scripts/rna_classes.py')
rna_classes = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rna_classes)

import classes  # noqa: E402
import isomirs  # noqa: E402
import resources  # noqa: E402
import test_de  # noqa: E402
import test_de_usage_tables  # noqa: E402
import test_quant_methods  # noqa: E402
import usage  # noqa: E402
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


def test_the_usage_step_reads_what_de_r_writes():
    """usage.read_parents needs these columns and knows every status; the scores read nothing else."""
    assert set(usage.PARENT_COLUMNS) <= set(test_de_usage_tables.PARENT_COLUMNS)
    assert set(usage.COMPONENT_COLUMNS) <= set(test_de_usage_tables.COMPONENT_COLUMNS)
    assert set(usage.STATUSES) == test_de_usage_tables.STATUSES and usage.TESTED == test_de_usage_tables.TESTED


def test_the_abundance_scores_read_what_de_r_writes_for_the_isomir_type():
    """usage.read_results needs the columns of de.R's isomir results.tsv (#697): its table's columns, the IDs first."""
    source = (ROOT / 'smallrna/analysis/scripts/de.R').read_text()
    assert 'list(component = rownames(top), parent = unname(parent_of[rownames(top)]))' in source
    table = re.search(r'data\.frame\(contrast = name, ids_of, (.*?), check\.names = FALSE\)', source, re.S).group(1)
    assert ['contrast', 'component', 'parent'] + [part.split('=')[0].strip() for part in table.split(',')] == list(usage.RESULT_COLUMNS)


def test_the_usage_step_runs_the_analysis_entrys_files_and_images(tmp_path):
    """usage.smk calls de.R and representation.py as the analysis entry does (it does not include it), and its records
    cover the same engine and representation files; images as the entry resolves them without project settings."""
    work = test_de.workspace(tmp_path, 'a:\n  ref_level: x\n')
    (work / 'probe.smk').write_text('include: {!r}\nprint("entry:", repr([[os.path.realpath(p) for p in DE_ENGINE_FILES], '
                                    '[os.path.realpath(p) for p in DE_REPRESENTATION_FILES], DE_IMAGE, DE_SCANPY_IMAGE]))\n'.format(str(test_de.ENTRY)))
    code, output = test_de.snakemake(work, 'de_all', '-s', 'probe.smk', '--configfile', 'config.yaml', entry=False)
    assert code == 0, output
    engine, representation, r_image, scanpy_image = ast.literal_eval(output.split('entry: ', 1)[1].splitlines()[0])
    assert [Path(p) for p in engine] == [Path(os.path.realpath(p)) for p in usage.ENGINE_FILES]
    assert [Path(p) for p in representation] == [Path(os.path.realpath(p)) for p in usage.REPRESENTATION_FILES]
    images = yaml.safe_load((ROOT / 'docker.config').read_text())['docker']   # usage.smk's
    assert (images['r-analysis'], images['scanpy']) == (r_image, scanpy_image)


def test_official_route_steps_write_the_benchmark_files_the_benchmark_reads(tmp_path):
    """Every step benchmark/resources.py counts for UNITAS and biocore 2.0 declares its Snakemake benchmark file where
    resources.jobs reads it (#386): quant/benchmarks/<rule>/<sample>.tsv per sample, <rule>.tsv per project; planned
    as the benchmark runs them, with the exported tables it reads."""
    test_quant_methods.configure(tmp_path, 'unitas,biocore')
    returncode, output = test_quant_methods.snakemake(tmp_path, '-n', 'quant_all', 'unitas_export', 'biocore_export')
    assert returncode == 0, output
    declared = {}
    for block in output.split('\nrule ')[1:]:
        match = re.search(r'^    benchmark: (\S+)$', block, re.M)
        if match:
            declared.setdefault(block.split(':', 1)[0], set()).add(match.group(1))
    base = 'data/tmp/smallrna/quant/benchmarks/'
    samples = {Path(p).stem for p in declared['unitas']}
    assert len(samples) == 4
    for step, per_sample, kind in resources.STEPS['unitas'] + resources.STEPS['biocore']:
        expected = {f'{base}{step}/{s}.tsv' for s in samples} if per_sample else {f'{base}{step}.tsv'}
        if step.startswith('mirna_loci_'):  # one rule for both routes (#556), its file named by the route
            assert expected <= declared['mirna_loci'], step
        else:
            assert declared.get(step) == expected, step
    assert declared['mirna_loci'] == {f'{base}mirna_loci_unitas.tsv', f'{base}mirna_loci_biocore.tsv'}
