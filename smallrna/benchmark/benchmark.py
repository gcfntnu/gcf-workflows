#!/usr/bin/env python
"""Benchmark small-RNA quantification methods on datasets with a known truth, and compare them on biological samples.

The benchmark runs the workflow's own routes, UNITAS and biocore 2.0, in the project (`quant_all` and their exports),
the routes compared with them in the benchmark workflow (benchmark.smk, #598) on the reads that run filtered, and de.smk
for differential expression; it never calls the tools itself. Steps:

0. `fill` (public pool and biological datasets, and the genome-wide synthetic dataset's miRBase files) downloads a
   dataset's runs, composition table and miRBase files into `EXT_DIR/<data>/`, checked against the declared checksums
   (fill.py). It is the only step that writes to EXT_DIR.
1. `prepare` builds a smallrna project from a dataset declaration (`datasets/<name>.yaml`): configuration (the
   project's config.yaml with the official routes, and benchmark/config.yaml with the other declared routes), sample table, reads (generated for synthetic datasets; linked, or the first `--reads` copied, for pool and biological
   datasets) and the truth (`truth.tsv` per read for synthetic data; `pool.tsv` with truth groups for pools, pool.py;
   none for biological samples and tissue mixtures), kept in `<project>/benchmark/`. A biological sample's runs (e.g. the lanes of one
   library) are merged by the workflow; with `--lanes` each run is its own sample, for the lane-replicate metric.
2. Run `snakemake quant_all unitas_export biocore_export --notemp` in the project as for any project on that machine
   (containers, cores, resources; the exports are the official routes' objects as delivered, which the benchmark
   scores), then the benchmark workflow there with the same settings (RUN_STEPS): its routes read the reads the
   project's run filtered, which --notemp keeps, as do the oracle count and the first-base check (and the filtering
   table its cutadapt reports).
3. `evaluate` turns each method's output into one common table (adapters.py), computes the same metrics for every
   method (metrics.py, pool.py; biological.py compares methods with each other; mixture.py scores each method on
   tissue mixtures against its own counts of the pure samples, #451) and writes
   `<project>/benchmark/report.md` with the tables behind it. For a dataset that declares `de:` (a ratiometric pool,
   #414; the genome-wide synthetic dataset or a biological dataset, #447) it also writes the inputs of differential
   expression to `<project>/benchmark/de/input/`, and those of its other DE sets to folders beside it (with `within`
   each lab's to `benchmark/de/lab/<lab>/input/`, #444); `snakemake -s <repo>/smallrna/benchmark/de.smk -d <project>
   --use-apptainer` tests them with edgeR's exact and GLM tests and limma-voom (de.R), and `evaluate --de` adds the
   scores of their calls (de.py).
4. `summary` reads several evaluated projects and writes one overview, a section per dataset kind with each project's
   key metrics per method (summary.py), as Markdown or a self-contained HTML file; it writes nothing into the projects.

References and public datasets live under `EXT_DIR` (`ext_dir` in the project configuration); a reduced reference for
mirflowz is made with reduce_reference.py and named in the declaration.

Usage: benchmark.py fill --dataset YAML --ext-dir DIR [--mirbase-release R]
       benchmark.py prepare --dataset YAML --project DIR --ext-dir DIR [--mirbase-release R] [--methods LIST] [--reads N] [--lanes]
                            [--set quant.ROUTE.SETTING=VALUE ...]
       benchmark.py evaluate --project DIR [--de] [--usage] [--mirflowz-gff GFF3] [--bootstrap N] [--seed S]
       benchmark.py summary --projects DIR [DIR ...] --output FILE.md|FILE.html
       benchmark.py depth --project DIR [--output DIR] [--depths 500k,1M,...] [--seed S] [--cpm X] [--plot] [--classes [--jobs N]]
"""
import argparse
import collections
import copy
import csv
import errno
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import random
import shlex
import shutil
import statistics
import sys
from tempfile import TemporaryDirectory

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import abundance  # noqa: E402
import adapters  # noqa: E402
import biological  # noqa: E402
import classes  # noqa: E402
import decoys  # noqa: E402
import depth as depth_series  # noqa: E402
import de  # noqa: E402
import evaluation  # noqa: E402
import fill as filler  # noqa: E402
import genome_metrics  # noqa: E402
import imbalance as imbalance_series  # noqa: E402
import isomirs  # noqa: E402
import knockout_expected  # noqa: E402
import metrics  # noqa: E402
import mirgenedb  # noqa: E402
import mixture  # noqa: E402
import pool  # noqa: E402
import project_files  # noqa: E402
import resources  # noqa: E402
import summary as summarizer  # noqa: E402
import uncertainty  # noqa: E402
import synthetic  # noqa: E402
import synthetic_genome  # noqa: E402
import usage as usage_step  # noqa: E402

PREFIX = {'homo_sapiens': 'hsa-', 'mus_musculus': 'mmu-', 'rattus_norvegicus': 'rno-'}
EXTENSION = 6


def fail(message):
    sys.exit('benchmark.py: ' + message)


def merged(base, change):
    """`base` with `change` applied: mappings merged key by key, anything else (lists included) replaced."""
    out = dict(base)
    for key, value in change.items():
        out[key] = merged(out[key], value) if isinstance(value, dict) and isinstance(out.get(key), dict) else value
    return out


def load_dataset(path, mirbase_release=None):
    """The declaration, with `mirbase` the release a run uses: the declared one, or with `mirbase_release` one of those
    listed under `mirbase_releases` (#431)."""
    spec = yaml.safe_load(Path(path).read_text())
    if 'extends' in spec:  # a scenario (#453): another declaration of the same folder with some values changed
        if Path(str(spec['extends'])).name != str(spec['extends']):
            fail('{}: extends {}: name a declaration in the same folder by its file name'.format(path, spec['extends']))
        fixed = sorted(set(spec) & {'kind', 'organism', 'libprepkit', 'data', 'mirbase', 'mirbase_releases'} |
                       {'synthetic.' + k for k in (spec.get('synthetic') or {}) if k in ('mode', 'decoys')})
        if fixed:  # the data and references are the base's: a scenario changes the design only
            fail('{}: a declaration that extends another keeps its dataset and references; it changes {}'.format(path, ', '.join(fixed)))
        base_path = Path(path).parent / str(spec['extends'])
        if not base_path.is_file():
            fail('{}: extends {}, which is not a declaration beside it'.format(path, spec['extends']))
        base = yaml.safe_load(base_path.read_text())
        if 'extends' in base:
            fail('{}: extends {}, which extends another; one level only'.format(path, spec['extends']))
        if 'name' not in spec or spec['name'] == base.get('name'):
            fail('{}: a declaration that extends another needs a name of its own'.format(path))
        spec = merged(base, {k: v for k, v in spec.items() if k != 'extends'})
    for key in ('name', 'kind', 'organism', 'libprepkit', 'methods'):
        if key not in spec:
            fail('{}: missing {!r}'.format(path, key))
    if spec['organism'] not in PREFIX:
        fail('{}: organism must be one of {}'.format(path, ', '.join(PREFIX)))
    if spec['kind'] not in ('synthetic', 'pool', 'biological', 'mixture'):
        fail('{}: kind must be synthetic, pool, biological or mixture, got {!r}'.format(path, spec['kind']))
    genome = spec['kind'] == 'synthetic' and synthetic_mode(spec) == 'genome'
    required = {'synthetic': ('adapter', 'synthetic') + (('data', 'mirbase') if genome else ('reference',)),
                'pool': ('pool', 'data', 'composition', 'mirbase', 'runs'), 'biological': ('data', 'mirbase', 'samples'),
                'mixture': ('data', 'mirbase', 'samples', 'mixture')}[spec['kind']]
    for key in required:
        if key not in spec:
            fail('{}: a {} dataset needs {!r}'.format(path, spec['kind'], key))
    if mirbase_release is not None:
        spec = select_mirbase(spec, str(mirbase_release), path)
    if genome and not all(isinstance(spec['mirbase'].get(k), dict) and {'url', 'sha256'} <= set(spec['mirbase'][k]) for k in ('hairpin', 'gff')):
        fail('{}: a genome-wide synthetic dataset needs mirbase.hairpin and mirbase.gff, each with url and sha256'.format(path))
    if genome and spec['synthetic'].get('decoys') is not None:
        check_decoys(spec['synthetic'], path)
    if genome and spec['synthetic'].get('lookalikes') is not None:
        check_lookalikes(spec['synthetic'], path)
    if genome and spec['synthetic'].get('edited') is not None:
        check_edited(spec['synthetic'], path)
    if spec['kind'] == 'synthetic' and 'usage' in spec['synthetic']:   # #567
        if not genome:
            fail('{}: synthetic.usage is for the genome-wide synthetic dataset (synthetic.mode: genome)'.format(path))
        try:
            synthetic_genome.usage_settings(spec['synthetic']['usage'])
        except ValueError as error:
            fail('{}: {}'.format(path, error))
        names = list(spec['synthetic'].get('groups') or {})
        typed = [g for g in names if not isinstance(g, str)]
        if typed:   # YAML reads 1, 2.5, yes or null as a number, a boolean or null: written into the sample table, they would not be text
            fail('{}: with synthetic.usage, the groups are the samples\' Sample_Group, text: synthetic.groups has {}; quote them'.format(
                path, ', '.join('{!r} ({})'.format(g, type(g).__name__) for g in typed)))
        bad = [g for g in names if g == usage_step.PROBE_GROUP or not de.LEVEL_NAME.fullmatch(g)]
        if bad:   # each is a Sample_Group value in the sample table and the usage model's ref_level (#567)
            fail('{}: with synthetic.usage, the groups are the samples\' Sample_Group: name them with letters, digits, ., _ or - '
                 '(not {!r}, the probe samples\' group), got {}'.format(path, usage_step.PROBE_GROUP, ', '.join(map(repr, bad))))
    if spec['kind'] == 'biological' and 'other_rna' in spec:
        check_other_rna(spec['other_rna'], path)
    if spec['kind'] == 'pool' and spec['pool'] not in ('equimolar', 'ratiometric'):
        fail('{}: pool must be equimolar or ratiometric, got {!r}'.format(path, spec['pool']))
    if spec['kind'] == 'mixture':  # #451: two tissues of each subject mixed at known fractions
        components = (spec['mixture'] or {}).get('components')
        if not isinstance(components, list) or len(components) != 2 or len({str(c) for c in components}) != 2:
            fail('{}: mixture.components must name the two tissues, the one at fraction 0 first'.format(path))
        try:
            mixture.Design(spec['samples'])
        except ValueError as error:
            fail('{}: {}'.format(path, error))
    if 'de' in spec:
        check_de(spec, path)
    if 'knockout' in spec:
        check_knockout(spec, path)
    if spec['kind'] in ('biological', 'mixture'):
        names = [s['sample'] for s in spec['samples']]
        if len(set(names)) != len(names) or any(not s.get('runs') for s in spec['samples']):
            fail('{}: samples need unique names and at least one run each'.format(path))
        runs = [run['run'] for s in spec['samples'] for run in s['runs']]
        repeated = sorted({r for r in runs if runs.count(r) > 1})
        if repeated:
            fail('{}: runs listed more than once: {}'.format(path, ', '.join(repeated)))
        lanes = [run['lane'] for s in spec['samples'] for run in s['runs'] if 'lane' in run]
        if any(type(lane) is not int for lane in lanes):
            fail('{}: a run\'s lane must be a whole number, e.g. `lane: 1`'.format(path))
    return spec


DE_KINDS = 'ratiometric pools, the genome-wide synthetic dataset, mixtures and biological datasets'
DeSet = collections.namedtuple('DeSet', 'suffix folder design model samples arm', defaults=(None,))  # arm: de.ARMS (#453), else None


def de_kind(spec):
    """How a dataset can declare `de:` (#414, #447): 'pool' (a ratiometric pool), 'synthetic' (the genome-wide synthetic
    dataset), 'biological' or 'mixture'; None for the others."""
    if spec['kind'] == 'pool':
        return 'pool' if spec['pool'] == 'ratiometric' else None
    if spec['kind'] == 'synthetic':
        return 'synthetic' if synthetic_mode(spec) == 'genome' else None
    return spec['kind']  # biological, mixture


def de_contrast(spec, units=None):
    """(numerator, denominator) of a dataset's DE contrast, so that a positive log2 fold change is more in the
    numerator: pool A against pool B; a biological dataset's declared `de.contrast`; for the synthetic dataset, from its
    `units` (de_units), the group with the positive score of the group factor against the other, as its designed fold
    changes are."""
    kind = de_kind(spec)
    if kind == 'pool':
        return 'A', 'B'
    if kind == 'biological':
        contrast = (spec['de'] or {}).get('contrast')  # None with null comparisons only (#449)
        return tuple(str(group) for group in contrast) if contrast else None  # as text, as samples.tsv has the groups
    signs = {group: {float(fields['factor_group']) > 0 for _, g, fields in units if g == group} for _, group, _ in units}
    if len(signs) != 2 or sorted(signs.values(), key=sorted) != [{False}, {True}]:
        fail('benchmark/samples.tsv: the mixed samples need two groups, one with a positive and one with a negative factor_group')
    return tuple(sorted(signs, key=lambda group: signs[group] == {False}))


def check_knockout(spec, path):
    """A biological dataset's `knockout:` (#452): the `control` group (e.g. the parental cells) that the samples of
    every other group are compared with, the knockout group whose surviving miRNAs are listed (`survival`), and
    optionally `within`, a field of the samples whose levels pair each knockout sample with the controls of its own
    level (e.g. the set the libraries were made in), and `expected` (#478), a list of the miRNAs made without DROSHA (a file
    next to the declaration, written by knockout_expected.py), which splits each method's surviving miRNAs."""
    if spec['kind'] != 'biological':
        fail('{}: `knockout` (#452) is for biological datasets'.format(path))
    declared = spec['knockout']
    if not isinstance(declared, dict) or set(declared) - {'control', 'survival', 'within', 'expected'}:
        fail('{}: `knockout` takes only `control`, `survival`, `within` and `expected`'.format(path))
    groups = [str(s.get('group', '')) for s in spec.get('samples') or []]
    control, survival = (str(declared.get(k, '')) for k in ('control', 'survival'))
    if control not in groups or survival not in groups or control == survival:
        fail('{}: knockout.control and knockout.survival must name two different groups of the samples, got {!r} and {!r}'.format(
            path, declared.get('control'), declared.get('survival')))
    within = declared.get('within')
    if within is not None:
        if any(within not in s for s in spec['samples']):
            fail('{}: knockout.within is {!r}, but not every sample has it'.format(path, within))
        levels = {str(s[within]) for s in spec['samples'] if str(s['group']) == control}
        alone = [s['sample'] for s in spec['samples'] if str(s['group']) != control and str(s[within]) not in levels]
        if alone:
            fail('{}: no {} sample with the same {} as {}'.format(path, control, within, ', '.join(alone)))
    expected = declared.get('expected')
    if expected is not None:
        if not isinstance(expected, str) or not expected or Path(expected).name != expected:
            fail('{}: knockout.expected names a file next to the declaration, got {!r}'.format(path, expected))
        check_list_name(expected, '{}: knockout.expected'.format(path))
        if not (Path(path).parent / expected).is_file():
            fail('{}: knockout.expected: {} not found; prepare copies the list next to a project\'s dataset.yaml (for a project '
                 'prepared before #478, copy it from smallrna/benchmark/datasets/)'.format(path, Path(path).parent / expected))
        knockout_expected.read_list(Path(path).parent / expected)


def knockout_units(spec, table):
    """[(sample, group, level)] of the samples in benchmark/samples.tsv for knockout(): the group from samples.tsv, the
    level from the declaration's `knockout.within` field (one level without it)."""
    within = spec['knockout'].get('within')
    level = {s['sample']: str(s[within]) if within else '' for s in spec['samples']}
    return [(row['sample'], row['group'], level[row['library']]) for row in table]


def check_de(spec, path):
    """A dataset's `de:` (#414, #447). A ratiometric pool and a biological dataset take `covariates`, columns of their
    runs or samples for the design of edgeR's GLM test and voom, and `within` (#444), a column whose levels are also
    tested on their own, each with the other covariates; a biological dataset names its `contrast`, [numerator,
    denominator] of its samples' groups, and `null` (#449), {splits, seed} of null comparisons within its groups (a
    contrast, null comparisons or both). The genome-wide synthetic dataset and a mixture take no option: their
    contrasts and sets come from their design (de_contrast and de_sets; mixture_de_sets). The whole dataset's design,
    each level's and each null split's pass check_design."""
    kind = de_kind(spec)
    if kind is None:
        fail('{}: `de` (differential expression, #414) is for {}'.format(path, DE_KINDS))
    declared = spec['de'] or {}
    options = {'pool': ['covariates', 'within'], 'synthetic': [], 'mixture': [],
               'biological': ['contrast', 'covariates', 'within', 'null']}[kind]
    if isinstance(declared, dict) and None in declared and 'null' in options:  # YAML reads a bare `null:` key as null (None)
        fail("{}: `de` has a key that YAML reads as null; write the null comparisons' key quoted, `'null':` (#449)".format(path))
    if not isinstance(declared, dict) or set(declared) - set(options):
        names = ['`{}`'.format(o) for o in options]
        fail('{}: `de` takes {}'.format(path, 'only ' + ' and '.join([', '.join(names[:-1])] * (len(names) > 1) + names[-1:]) if names else
                                        'no options for this dataset (`de: {}`): its design gives the contrasts'))
    if kind == 'mixture':
        mixture_de_sets(spec)  # every paired contrast needs two subjects with both fractions: checked here, before a run
    if kind in ('synthetic', 'mixture'):
        return
    unit = 'run' if kind == 'pool' else 'sample'
    # Groups as text: samples.tsv, which the evaluation reads, has them as text, and YAML may give numbers (100, 0).
    units = [(None if u.get('group') is None else str(u['group']), u) for u in (spec['runs'] if kind == 'pool' else spec['samples'])]
    if kind == 'biological' and 'contrast' not in declared and 'null' not in declared:
        fail('{}: a biological dataset\'s `de` needs a `contrast`, `null` comparisons (#449) or both'.format(path))
    covariates = declared.get('covariates') or []
    if not isinstance(covariates, list) or len(set(covariates)) != len(covariates) or \
            not all(isinstance(c, str) and de.NAME.fullmatch(c) and c not in ('sample', 'group', 'row') for c in covariates):
        fail('{}: de.covariates must be distinct column names (letters, digits and `_`, starting with a letter; not sample, group '
             'or row), got {!r}'.format(path, covariates))
    within = declared.get('within')
    if within is not None and (not isinstance(within, str) or not de.NAME.fullmatch(within)):
        fail('{}: de.within must be a column name (letters, digits and `_`, starting with a letter), got {!r}'.format(path, within))
    if kind == 'biological' and 'null' in declared:
        check_null(declared['null'], units, covariates, covariates + ([within] if within and within not in covariates else []), path)
    if kind == 'biological' and 'contrast' not in declared:
        return
    if kind == 'biological':
        contrast = declared.get('contrast')
        present = {group for group, _ in units}
        labels = [str(group) for group in contrast] if isinstance(contrast, list) and None not in contrast else []
        if len(labels) != 2 or labels[0] == labels[1] or not set(labels) <= present or \
                any(not label.strip() or set(label) & set('\t\n') for label in labels):
            fail('{}: de.contrast must name two different groups of the samples, [numerator, denominator], got {!r}'.format(path, contrast))
    contrast = de_contrast(spec)
    units = [(group, fields) for group, fields in units if group in contrast]
    check_design(units, contrast, covariates, path, unit)
    if within is None:
        return
    values = [fields.get(within) for _, fields in units]
    if not all(isinstance(v, str) and de.LEVEL_NAME.fullmatch(v) for v in values) or len(set(values)) < 2:
        fail('{}: de.within {}: every {} needs a value that starts with a letter or digit and has only letters, digits, `.`, '
             '`_` or `-` (it names a folder and metrics), with at least two different ones'.format(path, within, unit))
    if len({value.lower() for value in values}) != len(set(values)):
        fail('{}: de.within {}: values that differ only in case would share a folder: {}'.format(path, within, ', '.join(sorted(set(values)))))
    taken = sorted({v for v in values if v.lower() in de.ARMS})   # the arms a pool generates; biological sets have none
    if taken:  # a level's metrics carry `.<level>`, a normalisation arm's `.<arm>` (#453, #527)
        fail('{}: de.within {}: {} also names a normalisation arm ({}), whose metrics would share its suffix'.format(
            path, within, ', '.join(taken), ', '.join(de.ARMS)))
    for level in sorted(set(values)):
        check_design([(group, fields) for group, fields in units if fields[within] == level], contrast, [c for c in covariates if c != within],
                     '{}: de.within {} {}'.format(path, within, level), unit)


def null_covariates(members, covariates):
    """The covariates of a group's null comparisons (#449): those that vary within the group; one the group's samples
    share carries nothing about its halves, and would leave the design without full rank. A pairing covariate, with a
    value of its own for every sample of the group (the patient of a tumour/normal pair), is left out too: it would use
    up every degree of freedom."""
    return [c for c in covariates if len({str(fields.get(c)) for _, _, fields in members}) > 1 and not de.unique_within(members, c)]


def check_null(declared, units, covariates, strata, path):
    """A biological dataset's `de.null` (#449): {splits: 1 to 500, seed: a whole number}, at least one group with
    de.NULL_MIN samples, and every split (balanced on the `strata` columns) passing check_design with the covariates
    that vary in its group."""
    whole = lambda v: isinstance(v, int) and not isinstance(v, bool)
    if not isinstance(declared, dict) or set(declared) != {'splits', 'seed'} or not whole(declared['seed']) or \
            not whole(declared['splits']) or not 1 <= declared['splits'] <= 500:
        fail('{}: de.null takes `splits` (a whole number from 1 to 500) and `seed` (a whole number), got {!r}'.format(path, declared))
    members = [(fields['sample'], group, fields) for group, fields in units if group is not None]
    splits = de.null_splits(members, declared['splits'], declared['seed'], strata)
    if not splits:
        fail('{}: de.null needs a group with at least {} samples, two in each half'.format(path, de.NULL_MIN))
    for group, halves in splits.items():
        in_group = [m for m in members if m[1] == group]
        names = null_covariates(in_group, covariates)
        fields = {sample: f for sample, _, f in in_group}
        for x, y in halves:
            check_design([('x', fields[s]) for s in x] + [('y', fields[s]) for s in y], ('x', 'y'), names,
                         '{}: de.null, a split of {}'.format(path, group), 'sample')


def check_design(units, contrast, covariates, where, unit='run'):
    """A DE design's runs or samples (#414), `units`: [(group, {column: value})] of the two groups of `contrast`: at
    least two in each group, each covariate with a value for every one and at least two different ones, and residual
    degrees of freedom for ~ covariates + group. `where` begins the messages."""
    for covariate in covariates:
        values = [fields.get(covariate) for _, fields in units]
        if not all(v is not None and str(v).strip() and not set(str(v)) & set('\t\n') for v in values) or len(set(values)) < 2:
            fail('{}: de.covariates {}: every {} needs a value, with at least two different ones'.format(where, covariate, unit))
    sizes = collections.Counter(group for group, _ in units)
    if min(sizes[group] for group in contrast) < 2:
        fail('{}: differential expression needs at least two {}s in each group, got {} {} and {} {}'.format(
            where, unit, sizes[contrast[0]], contrast[0], sizes[contrast[1]], contrast[1]))
    coefficients = 2 + sum(len({fields[c] for _, fields in units}) - 1 for c in covariates)  # intercept, covariate levels, group
    if len(units) - coefficients < 1:
        fail('{}: the design ~ {} of the GLM test and voom has {} coefficients for {} {}s, so no residual degrees of freedom'.format(
            where, ' + '.join(covariates + ['group']), coefficients, len(units), unit))


def select_mirbase(spec, release, path):
    """The declaration with `mirbase` set to `release`: its own, or one listed under `mirbase_releases` with url and
    sha256 (and, for a genome-wide synthetic dataset, hairpin and gff, checked by load_dataset)."""
    if 'mirbase' not in spec:
        fail('{}: --mirbase-release needs a declaration with miRBase files (mirbase)'.format(path))
    declared = str(spec['mirbase']['release'])
    if release == declared:
        return spec
    if spec['kind'] == 'synthetic' and synthetic_mode(spec) == 'reduced':
        fail('{}: a reduced synthetic dataset\'s reference fixes its miRBase release; --mirbase-release is for pools, '
             'biological and genome-wide synthetic datasets'.format(path))
    others = {str(r): files for r, files in (spec.get('mirbase_releases') or {}).items()}
    files = others.get(release)
    if not isinstance(files, dict) or not {'url', 'sha256'} <= set(files):
        fail('{}: miRBase {} is not declared with url and sha256; declared: {}'.format(path, release, ', '.join([declared] + sorted(others))))
    return dict(spec, mirbase=dict(files, release=release))


def synthetic_mode(spec):
    """`reduced` (reads on a reduced reference, the quick check) or `genome` (genome-wide, from filled miRBase sources)."""
    mode = (spec.get('synthetic') or {}).get('mode', 'reduced')
    if mode not in ('reduced', 'genome'):
        fail('{}: synthetic.mode must be reduced or genome, got {!r}'.format(spec.get('name'), mode))
    return mode


def reference_dir(spec, ext_dir):
    return Path(ext_dir) / spec['reference']['dir'] if spec.get('reference') else None


# The production workflow's routes, run in the project by `quant_all`, whose run filters the reads, and scored from
# their exported objects (adapters.EXPORTED, built by EXPORT_TARGETS); the declared routes besides them run in the
# benchmark workflow (benchmark.smk, #598) on those reads. The project selects them also when the dataset evaluates
# none of them, since `quant_all` needs a route.
PRODUCTION_ROUTES = project_files.PRODUCTION_ROUTES
EXPORT_TARGETS = ' '.join('{}_export'.format(route) for route in PRODUCTION_ROUTES)
QUANT_RUN = 'snakemake quant_all {} --notemp'.format(EXPORT_TARGETS)
BENCHMARK_SMK = Path(__file__).resolve().with_name('benchmark.smk')
BENCHMARK_CONFIG = Path(__file__).resolve().with_name('benchmark.config')


def run_steps(project, methods):
    """How to run a prepared project: the production workflow, keeping the filtered reads the benchmark's routes, the
    oracle and the first-base check read, then the benchmark workflow when the project has routes for it."""
    steps = 'run `{}` in {}'.format(QUANT_RUN, project)
    if set(methods) - set(PRODUCTION_ROUTES):
        steps += ', then `snakemake -s {} -d {} benchmark_all` with the same container settings'.format(BENCHMARK_SMK, project)
    return steps


def rerun(method):
    """The run that writes a route's count table and records."""
    return 'run `snakemake quant_all {}` there'.format(EXPORT_TARGETS) if method in PRODUCTION_ROUTES else \
        'run the benchmark workflow there (`benchmark_all`)'


def write_project(project, spec, ext_dir, samples, read_length, methods, mirflowz_reference=None, r1=None, groups=None):
    """smallrna project: config.yaml, PEP sample table and a Snakefile including the worktree's workflow, with the
    production routes as quant.method, and benchmark/config.yaml with the other routes of `methods`, for the benchmark
    workflow (#598). `r1` gives a sample's read files (comma-separated, merged by the workflow); by default
    `<name>/<sample>_R1.fastq.gz`. `groups` ({sample: group}, the usage scenario's, #567) adds the column Sample_Group to
    the sample table and the configuration's samples, so the routes' objects carry it in obs; without, both are as
    before."""
    r1 = r1 or {s: '{}/{}_R1.fastq.gz'.format(spec['name'], s) for s in samples}
    routes = [m for m in methods if m not in PRODUCTION_ROUTES]
    config = {'workflow': 'smallrna', 'project_id': ['BENCH-0000-001'], 'organism': spec['organism'],
              'libprepkit': spec['libprepkit'], 'read_geometry': [read_length], 'machine': '', 'ext_dir': str(ext_dir),
              'fastq_dir': 'data/raw/fastq',
              'quant': {'method': ','.join(PRODUCTION_ROUTES), 'batch': {'method': 'skip'}},
              'samples': {s: {'R1': r1[s], 'R2': '', 'paired_end': 0, 'Sample_ID': s, **({'Sample_Group': groups[s]} if groups else {})}
                          for s in samples}}
    overlay = {'benchmark': {'routes': ','.join(routes)}}
    if {'mirflowz', 'tesmall', 'tinyrna', 'biocore_htseq'} & set(methods) and mirflowz_reference:  # the routes on the mirflowz reference
        ref = mirflowz_reference
        overlay['db'] = {'mirflowz': {'custom': {'name': spec['reference']['name'], 'genome': str(ref / 'genome.fa.gz'),
                                                 'gtf': str(ref / 'genes.gtf.gz'), 'mirna_gff': str(ref / 'mirna.gff3')}}}
    config.update(copy.deepcopy(spec.get('config') or {}))  # a variant below must not reach the saved declaration
    for key, value in (spec.get('variant') or {}).items():  # a settings variant (#417); the workflow fills in the other settings
        _, route, setting = key.split('.')
        target = config if route in PRODUCTION_ROUTES else overlay
        target.setdefault('quant', {}).setdefault(route, {})[setting] = value
    if 'mirbase' in spec:  # every method uses the declaration's release (#407), also when another is selected (#431)
        release = str(spec['mirbase']['release'])
        db = config.setdefault('db', {})
        configured = str((db.get('mirbase') or {}).get('release', release))
        if configured != release:
            fail('the declaration\'s config sets db.mirbase.release {}, but the run uses miRBase {}'.format(configured, release))
        db.setdefault('mirbase', {})['release'] = release
    (project / 'pep').mkdir(parents=True, exist_ok=True)
    (project / 'config.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
    (project / 'pep/pep_config.yaml').write_text('pep_version: 2.0.0\nsample_table: sample_table.csv\n')
    (project / 'pep/sample_table.csv').write_text('sample_name,R1,paired_end{}\n'.format(',Sample_Group' if groups else '') + ''.join(
        '{},{},0{}\n'.format(s, '"{}"'.format(r1[s]) if ',' in r1[s] else r1[s], ',' + groups[s] if groups else '') for s in samples))
    workflow = Path(__file__).resolve().parents[1] / 'smallrna.smk'
    (project / 'Snakefile').write_text('configfile: "config.yaml"\npepfile: "pep/pep_config.yaml"\ninclude: {!r}\n'.format(str(workflow)))
    bench = project / 'benchmark'
    bench.mkdir()
    if routes:  # the benchmark workflow's configuration: its routes and their settings; the project's config.yaml gives the rest
        (bench / 'config.yaml').write_text(yaml.safe_dump(overlay, sort_keys=False))
    saved = {k: v for k, v in spec.items() if k != 'mirbase_releases'}  # the project uses one release
    saved['methods'] = list(methods)
    left_out = [m for m in spec['methods'] if m not in methods]  # declared, not selected (#448): `not run` in routes.tsv
    if left_out:
        saved['not_selected'] = left_out
    (bench / 'dataset.yaml').write_text(yaml.safe_dump(saved, sort_keys=False))
    return bench


def check_variant(spec):
    """A settings variant (#417) is scored only when its route's settings record, bound to the count table, has the
    setting at the variant's value: the record's row whose source is the setting's key."""
    for key, value in (spec.get('variant') or {}).items():
        route = key.split('.')[1]
        if route not in spec['route_settings']:
            fail('settings variant {}: {} is not scored'.format(key, route))
        rows = spec['route_settings'][route]
        if rows is None:
            fail('settings variant {}: {} has no settings record ({}/settings.tsv), so its setting cannot be confirmed'.format(
                key, route, adapters.route_dir('quant', route)))
        recorded = [v for _, v, source in rows if source == key]
        if [str(v).strip().lower() for v in recorded] != [str(value).strip().lower()]:
            fail('settings variant {}: {} counted with {}, not {}'.format(key, route, ', '.join(recorded) or 'no such setting recorded', value))


def settings_variant(assignments, methods):
    """{quant.ROUTE.SETTING: value} of `prepare --set` (#417): each a setting a route the project runs has in its
    workflow's defaults (smallrna.config for the workflow's own routes, benchmark.config for the benchmark's, #598), set
    once, to a value (read as YAML) other than its default."""
    defaults = {}
    for path in (Path(__file__).resolve().parents[1] / 'smallrna.config', BENCHMARK_CONFIG):
        defaults.update((yaml.safe_load(path.read_text()) or {}).get('quant') or {})
    variant = {}
    for assignment in assignments:
        key, equals, text = assignment.partition('=')
        parts = key.split('.')
        if not equals or len(parts) != 3 or parts[0] != 'quant':
            fail('--set {}: expected quant.ROUTE.SETTING=VALUE'.format(assignment))
        if parts[1] not in methods:
            fail('--set {}: {} is not one of the project\'s routes ({})'.format(assignment, parts[1], ', '.join(methods)))
        if parts[2] not in (defaults.get(parts[1]) or {}):
            fail('--set {}: {} has no setting {} in smallrna.config or benchmark.config'.format(assignment, parts[1], parts[2]))
        value = yaml.safe_load(text)
        if key in variant or value == defaults[parts[1]][parts[2]]:
            fail('--set {}: {}'.format(assignment, 'set twice' if key in variant else 'that is the default'))
        variant[key] = value
    return variant


def select_per_group(spec, count):
    """The declaration with the first `count` samples of each group, in declared order (#448): a quick run of a
    biological dataset, e.g. `--per-group 2` for GSE317995's two lowest-numbered samples per group."""
    if spec['kind'] != 'biological':
        fail('--per-group is for biological datasets')
    if count <= 0:
        fail('--per-group must be a positive integer')
    taken = collections.Counter()
    samples = []
    for sample in spec['samples']:
        if taken[sample.get('group', '')] < count:
            taken[sample.get('group', '')] += 1
            samples.append(sample)
    selected = dict(spec, samples=samples)
    declared = spec.get('de') or {}
    if 'null' in declared and max(taken.values()) < de.NULL_MIN:  # the null comparisons need larger groups (#449)
        print('--per-group {}: no group has {} samples, so the null comparisons (de.null) are left out'.format(count, de.NULL_MIN), file=sys.stderr)
        rest = {k: v for k, v in declared.items() if k != 'null'}
        selected = dict(selected, de=rest) if rest else {k: v for k, v in selected.items() if k != 'de'}
    return selected


def project_fastq(project, spec, sample):
    return project / 'data/raw/fastq' / spec['name'] / '{}_R1.fastq.gz'.format(sample)


def prepare(args):
    spec = load_dataset(args.dataset, args.mirbase_release)
    project, ext_dir = Path(args.project), Path(args.ext_dir).resolve()
    if project.exists() or project.is_symlink():
        fail('{} exists; choose a new project directory'.format(project))
    methods = args.methods.split(',') if args.methods else list(spec['methods'])
    unknown = [m for m in methods if m not in adapters.ADAPTERS]
    if unknown:
        fail('--methods: unknown {}; choose from {}'.format(', '.join(unknown), ', '.join(adapters.ADAPTERS)))
    if args.set:
        spec = dict(spec, variant=settings_variant(args.set, methods))
    if args.reads is not None and args.reads <= 0:
        fail('--reads must be a positive integer')
    fraction = getattr(args, 'fraction', None)
    if fraction is not None:
        if args.reads is not None:
            fail('--fraction and --reads are two ways to cap the reads; give one')
        if spec['kind'] == 'synthetic':
            fail('--fraction is for pool and biological datasets; a synthetic dataset generates its reads (--reads sets their mean)')
        if not 0 < fraction <= 1:
            fail('--fraction must be above 0 and at most 1')
    if getattr(args, 'lanes', False) and spec['kind'] != 'biological':
        fail('--lanes is for biological datasets')
    if getattr(args, 'per_group', None) is not None:
        spec = select_per_group(spec, args.per_group)
    if getattr(args, 'synthetic_seed', None) is not None:  # another draw of a synthetic set (#455); its dataset.yaml keeps it
        if spec['kind'] != 'synthetic':
            fail('--synthetic-seed is for synthetic datasets')
        spec = dict(spec, synthetic=dict(spec['synthetic'], seed=args.synthetic_seed))
    if getattr(args, 'no_probes', False):  # the mixed samples alone; the project's dataset.yaml keeps `no_probes: true`
        if spec['kind'] != 'synthetic' or synthetic_mode(spec) != 'genome':
            fail('--no-probes is for the genome-wide synthetic dataset')
        spec = dict(spec, synthetic=dict(spec['synthetic'], no_probes=True))  # the declared probe design stays on record
    prepare_dataset = {'pool': prepare_pool, 'biological': prepare_biological, 'mixture': prepare_biological,
                       'synthetic': prepare_synthetic}[spec['kind']]
    project.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=project.parent) as temporary:
        staged = Path(temporary) / 'project'
        message = prepare_dataset(spec, staged, ext_dir, methods, args)
        expected = (spec.get('knockout') or {}).get('expected')
        sites = ((spec.get('synthetic') or {}).get('edited') or {}).get('sites')   # #550
        for listed in filter(None, (expected, sites)):  # the project keeps the lists it is made and evaluated with, by its dataset.yaml
            if (staged / 'benchmark' / listed).exists():  # a file prepare wrote: never overwrite it with the input (#577 review)
                fail('{} names {}, a file prepare wrote in the project; give the list another name'.format(args.dataset, listed))
            shutil.copyfile(Path(args.dataset).parent / listed, staged / 'benchmark' / listed)
        if project.exists() or project.is_symlink():
            fail('{} exists; choose a new project directory'.format(project))
        # A completed project is nonempty. A concurrent prepare can win the
        # rename, but POSIX rename cannot replace that winner's directory.
        try:
            staged.rename(project)
        except OSError as error:
            if error.errno in (errno.EEXIST, errno.ENOTEMPTY):
                fail('{} exists; choose a new project directory'.format(project))
            raise
    print(message)


def check_decoys(syn, path):
    """`synthetic.decoys` of a genome-wide synthetic declaration (#412 PR 2; decoys.py): `load` {unit: decoy reads per miRNA
    read} of units in decoys.UNITS, `sources` {source: {url, sha256}} for every source a declared unit reads, `probe.reads`
    (a probe sample per unit needs `synthetic.probes`), and the optional fragment settings."""
    d = syn['decoys']
    number = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    where = '{}: synthetic.decoys'.format(path)
    known = {'load', 'sources', 'probe'} | set(decoys.DEFAULTS)
    if not isinstance(d, dict) or set(d) - known:
        fail('{} takes {}, got {!r}'.format(where, ', '.join(sorted(known)), sorted(d) if isinstance(d, dict) else d))
    load = d.get('load')
    if not isinstance(load, dict) or not load or set(load) - set(decoys.UNITS) or not all(number(v) and v >= 0 for v in load.values()):
        fail('{}.load must give decoy reads per miRNA read (a number of at least 0) for units of {}, got {!r}'.format(
            where, ', '.join(decoys.UNITS), load))
    sources = d.get('sources') or {}
    needed = sorted({decoys.UNITS[u] for u in load if decoys.UNITS[u]})
    # a derived source (#509) gives the genome it is cut from (relative to EXT_DIR) instead of a url, and needs its parent
    needed = sorted(set(needed) | {decoys.DERIVED[s] for s in needed if s in decoys.DERIVED})
    bad = [s for s in needed if not (isinstance(sources.get(s), dict) and
                                     ({'genome', 'sha256'} if s in decoys.DERIVED else {'url', 'sha256'}) <= set(sources[s]))]
    if bad or set(sources) - set(decoys.SOURCES):
        fail('{}.sources needs url and sha256 (a derived source: genome and sha256) for {} (sources: {}), got {!r}'.format(where, ', '.join(needed), ', '.join(decoys.SOURCES),
                                                                                 sorted(sources)))
    reads = (d.get('probe') or {}).get('reads', 0)
    if type(reads) is not int or reads < 0 or (reads and not syn.get('probes')):
        fail('{}.probe.reads must be a whole number of at least 0, and needs synthetic.probes (their carrier and control), '
             'got {!r}'.format(where, reads))
    length = d.get('length', decoys.DEFAULTS['length'])
    # the shortest also at least the filter's minimum read length, checked when prepare knows it (#500)
    if not (isinstance(length, list) and len(length) == 2 and all(type(v) is int for v in length) and 1 <= length[0] <= length[1] <= decoys.MAX_LENGTH):
        fail('{}.length must be [shortest, longest] between 1 and {}, got {!r}'.format(where, decoys.MAX_LENGTH, length))
    for key in ('modification', 'pirna_5u'):
        if not (number(d.get(key, 0)) and 0 <= d.get(key, 0) <= 1):
            fail('{}.{} must be a share between 0 and 1, got {!r}'.format(where, key, d[key]))
    parts = d.get('parts', {})   # #509: {unit: {part: share}} over decoys.PARTS
    if not isinstance(parts, dict):
        fail('{}.parts must be a mapping of units to their part shares, got {!r}'.format(where, parts))
    for unit, shares in (parts.items() if isinstance(parts, dict) else [(None, None)]):
        known_parts = decoys.PARTS.get(unit) or {}
        if not known_parts or not isinstance(shares, dict) or set(shares) - set(known_parts) or \
                not all(number(v) and v >= 0 for v in shares.values()) or not decoys.shares_of(dict(known_parts, **shares)):
            fail('{}.parts must give, per unit of {}, shares of at least 0 of its parts (some above 0), got {!r}'.format(
                where, ', '.join('{} ({})'.format(u, ', '.join(p)) for u, p in decoys.PARTS.items()), parts))
    if not (type(d.get('fragments', 1)) is int and d.get('fragments', 1) > 0) or not number(d.get('weight_sd', 0)) or \
            d.get('weight_sd', 0) < 0 or not number(d.get('nuisance', 0)):
        fail('{}: fragments must be a whole number above 0, weight_sd a number of at least 0 and nuisance a number'.format(where))


def check_lookalikes(syn, path):
    """`synthetic.lookalikes` of a genome-wide synthetic declaration (#550; decoys.LookAlikes): `load` {unit: reads per
    read of the library} of units in decoys.LOOKALIKE_UNITS, whose sources `synthetic.decoys` declares, `probe.reads`
    (default the decoys'), the scan's tolerances and the optional draw settings; `group`, the log2 change of the load
    between the groups (the second group's over the first's)."""
    d = syn['lookalikes']
    number = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    where = '{}: synthetic.lookalikes'.format(path)
    known = {'load', 'probe'} | set(decoys.LOOKALIKE_DEFAULTS)
    if not isinstance(d, dict) or set(d) - known:
        fail('{} takes {}, got {!r}'.format(where, ', '.join(sorted(known)), sorted(d) if isinstance(d, dict) else d))
    load = d.get('load')
    if not isinstance(load, dict) or not load or set(load) - set(decoys.LOOKALIKE_UNITS) or not all(number(v) and v >= 0 for v in load.values()):
        fail('{}.load must give reads per read of the library (a number of at least 0) for units of {}, got {!r}'.format(
            where, ', '.join(decoys.LOOKALIKE_UNITS), load))
    sources = (syn.get('decoys') or {}).get('sources') or {}
    needed = sorted({decoys.UNITS[u] for unit in load for u in decoys.LOOKALIKE_UNITS[unit]})
    if set(needed) - set(sources):
        fail('{} reads the sources {} of synthetic.decoys, which declares {}'.format(where, ', '.join(needed), ', '.join(sorted(sources)) or 'none'))
    reads = (d.get('probe') or {}).get('reads', 0)
    if set(d.get('probe') or {}) - {'reads'} or type(reads) is not int or reads < 0 or (reads and not syn.get('probes')):
        fail('{}.probe takes reads, a whole number of at least 0 that needs synthetic.probes, got {!r}'.format(where, d.get('probe')))
    if d.get('substitutions', 1) not in (1, 2) or isinstance(d.get('substitutions', 1), bool) or \
            not all(type(d.get(k, 0)) is int and d.get(k, 0) >= 0 for k in ('templated', 'tail')):
        fail('{}: substitutions must be 1 or 2, templated and tail whole numbers of at least 0'.format(where))
    if not (number(d.get('modification', 0)) and 0 <= d.get('modification', 0) <= 1) or not number(d.get('weight_sd', 0)) or \
            d.get('weight_sd', 0) < 0 or not number(d.get('nuisance', 0)) or not number(d.get('group', 0)):
        fail('{}: modification must be a share between 0 and 1, weight_sd a number of at least 0, nuisance and group numbers'.format(where))


# Files and folders the benchmark itself writes in a project's benchmark folder (prepare, with the benchmark workflow's
# config.yaml; evaluate and its writers; de, depth, imbalance): a declared input list (knockout.expected,
# synthetic.edited.sites) must not take one of these names, or a later step would overwrite it (#577 review); nor, in a
# declaration with synthetic.usage, the usage truth's (synthetic_genome.USAGE_FILE, #567) and the usage step's folder
# (usage.FOLDER; reserved there only, so older declarations and projects with a list of that name still load, #676 review).
# test_synthetic_genome checks that an evaluation writes no other name there.
WRITTEN = {'dataset.yaml', 'config.yaml', 'truth.tsv', 'samples.tsv', 'mirnas.tsv', 'pool.tsv', 'not_run.tsv', 'lookalikes.tsv',
           'edited_sites.tsv', 'metrics.tsv', 'report.md', 'evaluation.json', '.evaluation.lock', *evaluation.EXTRA_FILES,
           'common.tsv', 'unitas_names.tsv', 'isomirs.tsv', 'per_mirna.tsv', 'per_sequence.tsv', 'filter_stages.tsv', 'other_rna.tsv',
           'agreement.tsv', 'knockout.tsv', 'de', 'depth', 'imbalance'}


def lookalike_targets(looks, truth, samples):
    """The matures that look-alike reads in the mixed samples resemble (#550): of the windows in `looks`
    (lookalikes.tsv), those the mixed samples' truth holds without errors (#577, #579 reviews: a window that put no read
    in them is no reason for a call, whatever its weight or its unit's load; an error read of a window need not resemble
    what the window does)."""
    if not looks:   # no catalogue: nothing to scan (and a truth table prepared before #550 has no source column)
        return set()
    mixed = {s['sample'] for s in samples if s['kind'] == 'mixed'}
    emitted = {r['sequence'] for r in truth if r['sample'] in mixed and r.get('source') == 'lookalike' and float(r['count']) > 0
               and int(r.get('errors') or 0) == 0}   # an error read that equals another window is not that window (#581 review)
    return {i for row in looks if row['read'] in emitted for i in row['resembles'].split(',') if i}


def lookalike_pooled(scored, units, stratum=None):
    """{lookalike_as_mirna[_<stratum>]: share} of one method (#550): the signed control-subtracted reads its decoys()
    scores (`scored` {unit: (share, reads, landed, signed)}) put on miRNAs, summed over the look-alike units, over their
    look-alike reads. A unit whose probe samples hold no look-alike read (its windows all resemble the carrier) is on
    neither side (#579)."""
    held = [u for u in units if scored[u][1] > 0]
    reads = sum(scored[u][1] for u in held)
    landed = collections.Counter()
    for u in held:
        landed.update(scored[u][3])   # signed, as each class's share sums them (#577 review)
    out = {'lookalike_as_mirna': sum(landed.values()) / reads if reads else float('nan')}
    for s in (mirgenedb.STRATA if stratum else ()):   # by the stratum of the miRNA the reads land on
        out['lookalike_as_mirna_' + s] = sum(v for i, v in landed.items() if stratum(i) == s) / reads if reads else float('nan')
    return out


def check_list_name(name, where, usage=False):
    """Fail unless `name` (an input list beside a declaration) is a file name the benchmark does not write itself; with
    `usage` (the declaration has synthetic.usage), not the usage truth's or the usage step's folder either."""
    if name in WRITTEN or (usage and name in (synthetic_genome.USAGE_FILE, usage_step.FOLDER)):
        fail('{} is {!r}, a file the benchmark writes in a project\'s benchmark folder; give the list another name'.format(where, name))


def check_edited(syn, path):
    """`synthetic.edited` of a genome-wide synthetic declaration (#550; synthetic_genome.Edited): `sites`, the A-to-I site
    table beside the declaration (synthetic_genome.read_sites), `share` of a site miRNA's canonical reads edited, and
    `group`, its log2 change between the groups."""
    d = syn['edited']
    where = '{}: synthetic.edited'.format(path)
    if not isinstance(d, dict) or set(d) - {'sites', 'share', 'group'} or 'sites' not in d:
        fail('{} takes sites, share and group, got {!r}'.format(where, d))
    sites = Path(path).parent / str(d['sites'])
    if Path(str(d['sites'])).name != str(d['sites']) or not sites.is_file():
        fail('{}.sites must name a site table beside the declaration, got {!r}'.format(where, d['sites']))
    check_list_name(str(d['sites']), where + '.sites', 'usage' in syn)
    try:
        synthetic_genome.read_sites(sites)
    except (OSError, ValueError) as error:
        fail('{}.sites: {}'.format(where, error))
    share, group = d.get('share', 0.1), d.get('group', 0)
    if isinstance(share, bool) or not isinstance(share, (int, float)) or not 0 < share < 1 or isinstance(group, bool) or not isinstance(group, (int, float)):
        fail('{}: share must be a share between 0 and 1 (not either), group a number, got {!r} and {!r}'.format(where, share, group))


OTHER_RNA_SOURCES = ('refseq_rrna', 'gtrnadb', 'ensembl_ncrna')  # the sources of the embedding classes' molecules (#415)


def check_other_rna(declared, path):
    """A biological declaration's `other_rna` (#415): `sources` {source: {url, sha256}} of OTHER_RNA_SOURCES, at least
    one, whose molecules flag the miRBase entries that lie inside them."""
    sources = declared.get('sources') if isinstance(declared, dict) else None
    if not isinstance(declared, dict) or set(declared) != {'sources'} or not isinstance(sources, dict) or not sources or \
            set(sources) - set(OTHER_RNA_SOURCES) or not all(isinstance(v, dict) and {'url', 'sha256'} <= set(v) for v in sources.values()):
        fail('{}: other_rna takes `sources`, each of {} with url and sha256, got {!r}'.format(path, ', '.join(OTHER_RNA_SOURCES), declared))


def other_rna_files(spec, ext_dir):
    """{source: filled path} of a biological declaration's other_rna sources (fill.decoy_path, folder other_rna)."""
    sources = (spec.get('other_rna') or {}).get('sources') or {}
    return {key: filler.decoy_path(spec, ext_dir, key, value['url'], 'other_rna') for key, value in sources.items()}


def other_rna_molecules(spec, ext_dir):
    """{unit: molecules} of the embedding classes whose source a biological declaration's other_rna fills (#415)."""
    files = other_rna_files(spec, ext_dir)
    missing = sorted(str(p) for p in files.values() if not p.is_file())
    if missing:
        fail('not filled: {}; run `benchmark.py fill --dataset ...` first'.format(', '.join(missing)))
    return {unit: decoys.molecules(unit, files[source]) for unit, source in decoys.UNITS.items()
            if source in files and decoys.unit_class(unit) in decoys.EMBEDDING}


def other_rna_section(flag, iso_rows, methods, no_isomirs, summary, common, molecules, id_to_name):
    """#415 on a biological dataset: the miRBase entries inside molecules of other RNA classes (`flag`, {accession:
    [(class, molecules)]}), each method's read_in_other_class (from its isomiR rows), and the report lines."""
    within = decoys.contained(molecules, {row[4] for row in iso_rows if row[4]})
    reads, inside = collections.Counter(), collections.Counter()
    for method, _, _, _, sequence, _, count in iso_rows:
        if sequence:
            reads[method] += float(count)
            if sequence in within:
                inside[method] += float(count)
    for m in methods:
        summary[m]['read_in_other_class'] = round(inside[m] / reads[m], 4) if m not in no_isomirs and reads[m] else ''
    by_class = collections.defaultdict(list)
    for accession, places in flag.items():
        for cls, names in places:
            by_class[cls].append('{} ({})'.format(id_to_name.get(accession, accession), ', '.join(names[:3]) + (', ...' if len(names) > 3 else '')))
    on = collections.defaultdict(collections.Counter)
    for m, _, _, accession, count in common:
        if accession in flag:
            on[m][accession] += float(count)
    lines = ['', '## miRNAs inside other RNA classes (#415)', '',
             'miRBase entries whose mature sequence lies inside a molecule of another RNA class (the declaration\'s '
             '`other_rna` sources: RefSeq and Ensembl rRNA, GtRNAdb and mitochondrial tRNAs, Ensembl Y RNA, snoRNA and other '
             'ncRNA) are flagged ({} entries, in `other_rna.tsv`): exactly, or for a named functional gene with a difference '
             '(mismatch or base past its end) at 18-19 nt or two from 20 nt, as miRBase holds such fragments with an error or '
             'a modification read through (`differences`); fragments overlapping a mature only partly are not. Per '
             'method: `flagged_reads`, the median share of its miRNA reads on flagged entries; `flagged_detected` and '
             '`detected_unflagged`, the median detected miRNAs among and without them; `read_in_other_class`, the share of its '
             'miRNA reads (isomiR table, #454) whose read sequence lies exactly inside another class\'s molecule (empty for '
             'methods without isomiR output: {}). Both are lower bounds: five classes (no mRNA, introns or repeats); and '
             '`read_in_other_class` takes exact matches only, so a read with a non-templated end or an error does not match.'.format(len(flag), ', '.join(no_isomirs) or 'none'), '']
    lines += md_table(['metric'] + methods, [[k] + [summary[m].get(k, '') for m in methods]
                                             for k in ('detected', 'flagged_detected', 'detected_unflagged', 'flagged_reads', 'read_in_other_class')])
    lines += [''] + ['- {}: {}.'.format(cls, '; '.join(sorted(entries))) for cls, entries in sorted(by_class.items())]
    top = ['- {}: '.format(m) + ', '.join('{} ({:.0f})'.format(id_to_name.get(a, a), v) for a, v in on[m].most_common(5)) for m in methods if on[m]]
    if top:
        lines += ['', 'The flagged miRNAs with the most reads, per method (all samples):', ''] + top
    return lines


def decoy_files(spec, ext_dir):
    """{source: filled path} of a genome-wide synthetic declaration's decoy sources (fill.decoy_path)."""
    sources = ((spec['synthetic'].get('decoys') or {}).get('sources') or {})
    return {key: filler.decoy_path(spec, ext_dir, key, value.get('url')) for key, value in sources.items()}


def synthetic_files(spec, ext_dir):
    """The filled miRBase files of a genome-wide synthetic declaration: mature.fa, hairpin.fa, genes.gff3."""
    folder = Path(ext_dir) / spec['data'] / 'mirbase' / str(spec['mirbase']['release'])
    return [folder / name for name in ('mature.fa', 'hairpin.fa', 'genes.gff3')]


def no_probes(spec):
    """Whether a genome-wide synthetic project was prepared without its probe samples (`prepare --no-probes`)."""
    return bool((spec.get('synthetic') or {}).get('no_probes'))


LIBPREP_CONFIG = Path(__file__).resolve().parents[2] / 'libprep.config'


def filter_minimum(spec):
    """The shortest read the project's filter keeps (#500): the declaration's `config`
    filter.trim.cutadapt.minimum_length, otherwise its kit's in libprep.config, the kit selected as the workflow selects
    it (configmaker; single-end). The genome-wide synthetic sets run the cutadapt route; another route stops."""
    try:
        from configmaker.libprep import LibprepConfig, LibprepConfigError
    except ImportError:
        fail('prepare of a genome-wide synthetic set reads the kit\'s filter minimum with configmaker, as the workflow does; '
             'run it in an environment that has it, as the workflow\'s own (e.g. the repository\'s .dev/ci)')
    name = (spec.get('config') or {}).get('libprepkit', spec['libprepkit'])  # the project's, as write_project emits it
    try:  # a single-end read geometry; its length does not take part in the selection
        kit = LibprepConfig.load(str(LIBPREP_CONFIG)).select(name, [1]).parameters
    except LibprepConfigError as error:
        fail('libprepkit {!r}: {}'.format(name, error))
    declared = (((spec.get('config') or {}).get('filter') or {}).get('trim') or {})
    preset = ((kit.get('filter') or {}).get('trim') or {})
    route = declared.get('quantifier', preset.get('quantifier'))
    if route != 'cutadapt':
        fail('{}: the genome-wide synthetic set runs the cutadapt filter route, this one {!r}'.format(spec['name'], route))
    value = (declared.get('cutadapt') or {}).get('minimum_length', (preset.get('cutadapt') or {}).get('minimum_length'))
    if type(value) is not int or value < 1:
        fail('{}: no filter.trim.cutadapt.minimum_length for {!r}, got {!r}'.format(spec['name'], name, value))
    return value


def prepare_synthetic_genome(spec, project, ext_dir, methods, args):
    # the draw at the filter's minimum read length, recorded with it in the project's dataset.yaml (#500)
    if 'min_length' in spec['synthetic']:
        fail('{}: synthetic.min_length is recorded by prepare from the filter\'s minimum read length; set '
             'config.filter.trim.cutadapt.minimum_length to draw at another minimum'.format(spec['name']))
    spec = dict(spec, synthetic=dict(spec['synthetic'], min_length=filter_minimum(spec)))
    files = synthetic_files(spec, ext_dir)
    sources = decoy_files(spec, ext_dir)
    missing = [str(p) for p in files + list(sources.values()) if not p.is_file()]
    if missing:
        fail('not filled: {}; run `benchmark.py fill --dataset ...` first'.format(', '.join(missing)))
    syn = dict(spec['synthetic'])
    if args.reads:  # --reads sets the mean reads of a mixed sample, for a quick run
        syn['reads'] = dict(syn['reads'], mean=args.reads)
    umi = int(spec.get('umi', 0))
    tables = {}
    edited = syn.get('edited')   # #550: its site table beside the declaration
    sites = synthetic_genome.read_sites(Path(args.dataset).parent / edited['sites']) if edited else None
    truth, samples, mirnas = synthetic_genome.generate(syn, *files, PREFIX[spec['organism']], spec['adapter'], umi,
                                                       lambda sample: project_fastq(project, spec, sample), sources, tables, sites)
    read_length = max(len(row[4]) for row in truth) + 2 * umi + len(spec['adapter'])
    # #567: the usage scenario's samples carry their group (a mixed sample's, PROBE_GROUP for the others) into the
    # routes' objects, which the usage step (usage.smk) tests on
    groups = {s[0]: s[2] if s[1] == 'mixed' else usage_step.PROBE_GROUP for s in samples} if 'usage' in syn else None
    bench = write_project(project, spec, ext_dir, [s[0] for s in samples], read_length, methods, groups=groups)
    synthetic_genome.write_table(bench / 'truth.tsv', synthetic_genome.TRUTH_COLUMNS, truth)
    synthetic_genome.write_table(bench / 'samples.tsv', synthetic_genome.SAMPLE_COLUMNS, samples)
    synthetic_genome.write_table(bench / 'mirnas.tsv', synthetic_genome.MIRNA_COLUMNS, mirnas)
    for name, (columns, rows) in tables.items():   # lookalikes.tsv and edited_sites.tsv (#550), usage.tsv (#567)
        synthetic_genome.write_table(bench / name, columns, rows)
    mixed = [s for s in samples if s[1] == 'mixed']
    return ('{}: {} mixed samples ({:,} reads on average), {} probe samples, {} truth miRNAs; {}, then `benchmark.py evaluate '
            '--project {}`'.format(args.project, len(mixed), round(sum(s[5] for s in mixed) / len(mixed)), len(samples) - len(mixed),
                                   sum(1 for m in mirnas if float(m[4]) > 0), run_steps(args.project, methods), args.project))


def prepare_synthetic(spec, project, ext_dir, methods, args):
    if synthetic_mode(spec) == 'genome':
        return prepare_synthetic_genome(spec, project, ext_dir, methods, args)
    ref = reference_dir(spec, ext_dir)
    if ref is None or not (ref / 'mature.fa').is_file():
        fail('reference {} lacks mature.fa; make it with reduce_reference.py'.format(ref))
    samples = ['S{:02d}'.format(i) for i in range(1, spec['synthetic'].get('samples', 2) + 1)]
    truth = synthetic.generate(spec['synthetic'], ref / 'mature.fa', ref / 'mirna.gff3', PREFIX[spec['organism']], samples,
                               spec['adapter'], int(spec.get('umi', 0)), lambda sample: project_fastq(project, spec, sample))
    read_length = max(len(row[4]) for row in truth) + 2 * int(spec.get('umi', 0)) + len(spec['adapter'])
    bench = write_project(project, spec, ext_dir, samples, read_length, methods, ref)
    synthetic.write_truth(bench / 'truth.tsv', truth)
    return '{}: {} samples, {} reads each; {}, then `benchmark.py evaluate --project {}`'.format(
        args.project, len(samples), sum(row[5] for row in truth if row[0] == samples[0]), run_steps(args.project, methods), args.project)


def pool_paths(spec, ext_dir):
    data = Path(ext_dir) / spec['data']
    return (data / 'composition' / spec['composition']['file'], data / 'mirbase' / str(spec['mirbase']['release']) / 'mature.fa',
            {run['run']: data / 'fastq' / '{}.fastq.gz'.format(run['run']) for run in spec['runs']})


def head_fastq(source, target, reads):
    """Copy up to the limit and return the number of complete four-line records; a damaged gzip source stops."""
    target.parent.mkdir(parents=True, exist_ok=True)
    copied = 0
    try:
        with gzip.open(source, 'rb') as src, gzip.open(target, 'wb', compresslevel=3) as out:
            while copied < reads:
                header = src.readline()
                if not header:
                    break
                record = [header, src.readline(), src.readline(), src.readline()]
                if not all(record):
                    fail(f'{source}: incomplete FASTQ record {copied + 1}')
                name, sequence, plus, quality = (line.rstrip(b'\r\n') for line in record)
                if not (name.startswith(b'@') and len(name) > 1 and plus.startswith(b'+') and sequence and len(sequence) == len(quality)):
                    fail(f'{source}: malformed FASTQ record {copied + 1}')
                out.writelines(record)
                copied += 1
            if copied == reads:
                src.readline()  # at the limit, read on so that a source ending here still has its gzip trailer checked
    except (OSError, EOFError) as error:
        fail(f'{source}: damaged gzip file ({error})')
    return copied


def declared_reads(run):
    count = run.get('reads')
    return int(count) if str(count).isdecimal() else None


def prepare_runs(project, spec, fastqs, runs, limit, fraction=None):
    """Link or copy each run into the project; {run: reads copied, or the declared count of a linked run, None when not
    declared}. Copies take the first `limit` reads of each run, or with `fraction` the first fraction x its declared
    reads (at least one), so the runs keep the depths they have relative to each other. The summary reports the reads a
    run processed from its own reports instead."""
    runs = list(runs)
    if fraction is not None:
        undeclared = [run['run'] for run in runs if declared_reads(run) is None]
        if undeclared:
            fail('--fraction needs the declared reads of every run; none for {}'.format(', '.join(undeclared)))
    counts = {}
    for run in runs:
        name = run['run']
        source, target = fastqs[name], project_fastq(project, spec, name)
        if limit is None and fraction is None:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(source)
            counts[name] = declared_reads(run)
        else:
            wanted = limit if fraction is None else max(1, round(fraction * declared_reads(run)))
            counts[name] = head_fastq(source, target, wanted)
            if fraction is not None and counts[name] < wanted:  # --reads takes up to N; a fraction is of the declared reads
                fail('{}: {} reads, fewer than the {} that --fraction {:g} of its declared {} is'.format(
                    source, counts[name], wanted, fraction, declared_reads(run)))
    return counts


def capped(args):
    """How prepare's message describes the read cap of a pool or biological project ('' without one)."""
    if getattr(args, 'fraction', None) is not None:
        return ', the first {:g} of each run\'s reads'.format(args.fraction)
    return ', up to {} reads of each run'.format(args.reads) if args.reads else ''


def prepare_pool(spec, project, ext_dir, methods, args):
    composition, mature_fa, fastqs = pool_paths(spec, ext_dir)
    missing = [str(p) for p in [composition, mature_fa] + list(fastqs.values()) if not p.is_file()]
    if missing:
        fail('not filled: {}; run `benchmark.py fill --dataset ...` first'.format(', '.join(missing)))
    samples = list(fastqs)
    counts = prepare_runs(project, spec, fastqs, spec['runs'], args.reads, getattr(args, 'fraction', None))
    with gzip.open(fastqs[samples[0]], 'rt') as fh:
        fh.readline()
        read_length = len(fh.readline().strip())
    bench = write_project(project, spec, ext_dir, samples, read_length, methods)
    rows = pool.truth_groups(pool.read_composition(composition), synthetic.read_mature(mature_fa, PREFIX[spec['organism']]))
    pool.write_pool(bench / 'pool.tsv', rows)
    write_tsv(bench / 'samples.tsv', ['sample', 'group', 'lab', 'reads'],
              [[r['run'], r['group'], r.get('lab', ''), '' if counts[r['run']] is None else counts[r['run']]] for r in spec['runs']])
    groups = {g: sum(1 for r in rows if r[2] == g) for g in pool.GROUPS}
    return ('{}: {} runs{}; pool {}; {} (the oracle reads the filtered reads), then `benchmark.py evaluate --project {}`'.format(
        args.project, len(samples), capped(args), ', '.join('{} {}'.format(n, g) for g, n in groups.items()), run_steps(args.project, methods),
        args.project))


def biological_paths(spec, ext_dir):
    data = Path(ext_dir) / spec['data']
    return (data / 'mirbase' / str(spec['mirbase']['release']) / 'mature.fa',
            {run['run']: data / 'fastq' / '{}.fastq.gz'.format(run['run']) for s in spec['samples'] for run in s['runs']})


def fastq_lanes(path, reads=1000):
    """The lanes in the first read names of a gzipped FASTQ, from the Illumina read name
    (`instrument:run:flowcell:lane:tile:x:y`, first or second field, as SRA writes it), or None when a read name has none."""
    lanes = set()
    with gzip.open(path, 'rt') as fh:
        for i, line in enumerate(fh):
            if i >= 4 * reads:
                break
            if i % 4 == 0:
                parts = next((f.split(':') for f in line[1:].split() if f.count(':') >= 6), None)
                if not parts or not parts[3].isdigit():
                    return None
                lanes.add(int(parts[3]))
    return lanes


def prepare_biological(spec, project, ext_dir, methods, args):
    mature_fa, fastqs = biological_paths(spec, ext_dir)
    missing = [str(p) for p in [mature_fa] + list(fastqs.values()) if not p.is_file()]
    if missing:
        fail('not filled: {}; run `benchmark.py fill --dataset ...` first'.format(', '.join(missing)))
    r1, rows = {}, []
    for s in spec['samples']:
        runs = sorted(s['runs'], key=lambda r: r.get('lane', 0))
        for run in runs:
            if 'lane' not in run:
                continue
            found = fastq_lanes(fastqs[run['run']])
            if found is None:
                print('{}: no lane in the read names; declared lane {} not checked'.format(run['run'], run['lane']), file=sys.stderr)
            elif found != {run['lane']}:
                fail('{}: declared lane {}, but its reads are from lane {}'.format(run['run'], run['lane'], ', '.join(map(str, sorted(found)))))
        files = ['{}/{}_R1.fastq.gz'.format(spec['name'], run['run']) for run in runs]
        if args.lanes:
            for run, f in zip(runs, files):
                name = '{}_L{}'.format(s['sample'], run.get('lane', run['run']))
                if name in r1:
                    fail('{}: two runs of {} in lane {} (e.g. two flow cells); --lanes needs one run per lane'.format(
                        args.dataset, s['sample'], run['lane']))
                r1[name] = f
                rows.append([name, s['sample'], s.get('group', ''), run.get('lane', ''), [run['run']]])
        else:
            r1[s['sample']] = ','.join(files)
            rows.append([s['sample'], s['sample'], s.get('group', ''), 'merged', [r['run'] for r in runs]])
    with gzip.open(fastqs[spec['samples'][0]['runs'][0]['run']], 'rt') as fh:
        fh.readline()
        read_length = len(fh.readline().strip())
    counts = prepare_runs(project, spec, fastqs, (r for sample in spec['samples'] for r in sample['runs']), args.reads,
                          getattr(args, 'fraction', None))
    for row in rows:
        run_ids = row.pop()
        values = [counts[name] for name in run_ids]
        count = sum(values) if None not in values else None
        row.extend([','.join(run_ids), '' if count is None else count])
    bench = write_project(project, spec, ext_dir, list(r1), read_length, methods, r1=r1)
    write_tsv(bench / 'samples.tsv', ['sample', 'library', 'group', 'lane', 'runs', 'reads'], rows)
    return ('{}: {} {}{}; {} (the first-base check reads the filtered reads), then `benchmark.py evaluate --project {}`'.format(
        args.project, len(r1), 'lane samples' if args.lanes else 'samples', capped(args), run_steps(args.project, methods), args.project))


def bootstrap(args, point, compute, draw, rows, keys, units, shown=None):
    """Bootstrap intervals for an evaluation (#413): (extra files for evaluation.publish, the record of resamples and
    seed, report lines). Nothing when --bootstrap is 0. The files have every metric in `keys`, the report's section the
    metrics in `shown` (default: all); a lab's DE metrics have their own report section (#444)."""
    n, seed = args.bootstrap, args.seed
    if not n:
        return {}, None, []
    ci, differences, skipped = uncertainty.intervals(point, compute, draw, rows, keys, n, seed)
    extra = {'metrics_ci.tsv': uncertainty.table_text(uncertainty.CI_HEADER, ci),
             'differences.tsv': uncertainty.table_text(uncertainty.DIFFERENCE_HEADER, differences)}
    record = {'resamples': n, 'seed': seed, 'skipped': skipped}
    shown = set(keys if shown is None else shown)
    return extra, record, uncertainty.report_lines([row for row in ci if row[0] in shown], [row for row in differences if row[0] in shown],
                                                   rows, [key for key in keys if key in shown], units, n, seed, skipped)


def run_resources(project, bench, spec, reads):
    """(resources.tsv text, report lines) of the methods' runtime and memory (resources.py, #386); a malformed benchmark
    file stops the evaluation."""
    try:
        return resources.summarize(project / 'data/tmp/smallrna/quant', spec['methods'], sorted(scored_samples(spec, bench)), reads)
    except ValueError as error:
        fail(str(error))


def route_settings(project, route):
    """[(field, value, source)] of a route's counting settings, recorded with its count table by quant_settings
    (<route folder>/settings.tsv, #417), or None for a project quantified before they were recorded."""
    path = adapters.route_dir(project / project_files.QUANT_DIR, route) / 'settings.tsv'
    if not path.is_file():
        return None
    return [(row['field'], row['value'], row['source']) for row in read_tsv(path) if row['field'] != 'table_sha256']


def filter_context(project, spikein):
    """[(field, value, source)] of the project's filter as the evaluation read it (#659), settings.tsv's `filter` rows: the
    trimming route, the bases its first pass cut from the reads' ends and the final minimum length, from the filter's
    reads and JSON reports, and the spike-in sets and quantifier, `spikein` (project_files.spikein_settings). A value the
    project's files do not give is `not found`, with the reason as its source."""
    samples = list(yaml.safe_load((project / 'config.yaml').read_text())['samples'])
    rows = []

    def add(field, source, read):
        try:
            rows.append((field, read(), source))
        except ValueError as error:
            rows.append((field, 'not found', str(error)))

    def routes():
        return {s: project_files.trim_route(project, s) for s in samples}

    def cuts():
        found = {project_files.end_cuts(project, route, s) for s, route in routes().items() if route in END_OPTIONS}
        return ', '.join('front {} tail {}'.format(*c) for c in sorted(found)) or 'none (not trimmed)'

    add('trimming route', 'the filtered reads\' folder', lambda: ', '.join(sorted(set(routes().values()))))
    add('end cuts', 'filter reports (<route>_stages/<sample>.filter.json)', cuts)
    add('minimum length', 'filter reports (<route>_stages/<sample>.filter.json)',
        lambda: str(project_files.minimum_length(project, samples) or 'none'))
    sets, quantifier, source = spikein
    rows.append(('spike-in sets', ','.join(sets) or 'none', 'config.yaml filter.spikein.ref'))
    if sets:
        rows.append(('spike-in quantifier', quantifier, source))
    return rows


def settings_lines(settings, variant=None, filter_rows=()):
    """report.md's lines on the evaluated routes' counting settings (#417) and the project's filter as the evaluation
    read it (#659, filter_context), and settings.tsv's text; `variant`, the settings `prepare --set` changed."""
    lines = ['', 'Counting settings (#417), as each route recorded them with its count table (`settings.tsv` in its folder, '
             '`quant/<route>/` or the benchmark\'s `benchmark/<route>/`; all in `settings.tsv`); `fixed` ones are set in the rule '
             'or script, the others by the configuration or the kit:', '']
    if variant:
        lines[1:1] = ['', '**A settings variant** (`prepare --set`): {}. `summary` compares it with a project of the same dataset run '
                      'with the defaults.'.format('; '.join('{} `{}`'.format(k, v) for k, v in sorted(variant.items())))]
    for route, rows in settings.items():
        lines.append('- {}: {}'.format(route, 'not recorded (quantified before #417)' if rows is None else '; '.join(
            '{}{} `{}`'.format(field, ' (fixed)' if source == 'fixed' else '', value) for field, value, source in rows)))
    if filter_rows:
        lines.append('- the project\'s filter, as its run left it (#659; `filter` in `settings.tsv`, with the sources): {}'.format(
            '; '.join('{} `{}`'.format(field, value) for field, value, _ in filter_rows)))
    settings = dict(settings, **({'filter': list(filter_rows)} if filter_rows else {}))
    text = 'route\tfield\tvalue\tsource\n' + ''.join('{}\t{}\t{}\t{}\n'.format(route, *row) for route, rows in settings.items() for row in rows or [])
    return lines, text


CLASS_PLOTS = {'classes.png': '.classes.new.png', 'class_lengths.png': '.class_lengths.new.png'}  # final: staging name
WRITTEN |= set(CLASS_PLOTS) | set(CLASS_PLOTS.values())   # replaced or removed by every evaluation (#579)


def class_summary(project, bench, spec):
    """({classes.tsv, class_states.tsv}, report lines, a function drawing the class plots) of the evaluated routes' RNA
    classes and read lengths (#504, classes.py); the evaluation goes on when a route's files cannot be read."""
    methods = [route for route, state, _ in spec['route_states'] if state == 'evaluated']
    samples = list(yaml.safe_load((project / 'config.yaml').read_text())['samples'])  # every kind of project has them
    fastq = {}
    for sample in samples:
        try:
            fastq[sample] = filtered_fastq(project, sample)
        except SystemExit:  # no filtered reads where they are expected: the baseline comes from miRge3's tables or is left out
            pass
    sets, quantifier, _ = spec['spikein']  # native: the baseline holds the spike-in reads (#649)
    rows, states, counts, base, notes = classes.summarize(project / 'data/tmp/smallrna/quant', methods, samples, fastq,
                                                          native_spikeins=bool(sets) and quantifier == 'native')
    shown = [m for m in methods if m in counts]
    files = {'classes.tsv': classes.table_text(('method', 'sample', 'class', 'native', 'length', 'reads'), rows),
             'class_states.tsv': classes.table_text(('method', 'class', 'state'), states)}
    truth = bench / 'truth.tsv'  # a synthetic set: its decoy probe samples score the class assignment
    truth_rows = read_tsv(truth) if truth.is_file() else []
    carriers = {r.get('sequence') for r in truth_rows if r.get('class') == 'carrier'}
    parts = {}  # {source: {part: {sample: {sequence: reads}}}} by the truth's origin (classes.decoy_part)
    for r in truth_rows:
        source = '{}-{}'.format(r.get('class'), r.get('source'))
        part = classes.decoy_part(source, r.get('origin'))
        if part:
            reads = parts.setdefault(source, {}).setdefault(part, {}).setdefault(r['sample'], collections.Counter())
            reads[r['sequence']] += float(r['count'])
    try:  # only a synthetic set's truth gives its probe samples a known content
        detail, decoys = classes.decoy_scores(project / 'data/tmp/smallrna/quant', rows, states, base, counts, shown, samples,
                                              carriers, parts) if truth.is_file() else ([], [])
    except (OSError, ValueError, KeyError) as e:  # the class summary never stops the evaluation
        detail, decoys = [], []
        print('benchmark.py: class assignment against the truth not scored: {}: {}'.format(type(e).__name__, e), file=sys.stderr)
    if detail:
        files['class_truth.tsv'] = classes.table_text(('method', 'source', 'class', 'reads', 'percent'), detail)

    def draw():  # into staging names; publish moves them into place after the tables, or removes earlier plots
        if base is not None and shown and not classes.plot(rows, base, shown, *(bench / stage for stage in CLASS_PLOTS.values())):
            return ['', 'No class plots: matplotlib is not installed where the evaluation ran.']
        return []
    lines = classes.report_lines(rows, states, base, shown, samples, notes, tuple(CLASS_PLOTS) if base is not None and shown else None)
    return files, lines + classes.decoy_lines(decoys, shown), draw


def publish(project, bench, spec, header, rows, lines, extra, record):
    """evaluation.publish with the run's reads processed, the declared routes' states (#448), the routes' RNA classes and
    read lengths (#504) and the methods' runtime and memory as the last report sections, with routes.tsv,
    classes.tsv, class_states.tsv and resources.tsv; classes.png and class_lengths.png beside them where matplotlib
    is installed."""
    reads = run_reads(project)
    text, resource_lines = run_resources(project, bench, spec, reads)
    class_files, class_lines, draw = class_summary(project, bench, spec)
    class_lines = class_lines + draw()
    states = spec['route_states']
    route_lines = ['', '## Routes', '', 'Every declared route (#448): `evaluated`; `not run`, not selected at `prepare` or recorded in '
                   '`benchmark/not_run.tsv`; `stopped`, a check before scoring failed, and the other routes are scored without it.',
                   ''] + md_table(['route', 'state', 'reason'], [list(s) for s in states])
    routes = '\n'.join('\t'.join(row) for row in [('route', 'state', 'reason'), *states]) + '\n'
    setting_lines, settings = settings_lines(spec.get('route_settings') or {}, spec.get('variant'), spec['filter_rows'])
    evaluation.publish(bench, header, rows, lines + route_lines + class_lines + setting_lines + resource_lines, reads,
                       {**extra, 'routes.tsv': routes, 'settings.tsv': settings, 'resources.tsv': text, **class_files}, record,
                       spec['synthetic'].get('seed') if spec['kind'] == 'synthetic' else None,  # the draw of a synthetic set (#455)
                       de.analysis(bench) if 'de.md' in extra else None)  # the fits evaluate --de just checked (#527)
    for final, stage in CLASS_PLOTS.items():
        if (bench / stage).is_file():
            (bench / stage).replace(bench / final)
        else:  # no plot this time: an earlier one would not match the new tables
            (bench / final).unlink(missing_ok=True)


def nonnegative(text):
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError('must be 0 or more, got {}'.format(value))
    return value


def run_reads(project):
    """The reads the evaluated run processed, recorded with the evaluation (evaluation.reads_processed)."""
    try:
        return evaluation.reads_processed(Path(project))
    except ValueError as error:
        fail(str(error))


def read_tsv(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def write_tsv(path, header, rows):
    Path(path).write_text('\t'.join(header) + '\n' + ''.join('\t'.join(str(v) for v in row) + '\n' for row in rows))


def replace_text(path, text):
    """Write `text` to `path` through a temporary file beside it, so that readers see the old file or the new one whole."""
    path = Path(path)
    temporary = path.with_name('.{}.{}'.format(path.name, os.getpid()))
    temporary.write_text(text)
    temporary.replace(path)


def scored_samples(spec, bench):
    """The samples scoring uses: the truth's (synthetic) or benchmark/samples.tsv's (pools, biological)."""
    if spec['kind'] == 'synthetic':
        return {row['sample'] for row in read_tsv(bench / 'truth.tsv')}
    return {row['sample'] for row in read_tsv(bench / 'samples.tsv')}


def check_methods(project, spec, config):
    """The routes that cannot be scored, {method: reason} (#448): a count table missing or without exactly the samples
    scoring uses (column order free; a sample missing would be scored as zero), or, for datasets declaring a miRBase
    release (pools, biological), a route that annotated with another miRNA database or release than the one the truth
    and names come from (#407). The evaluation scores the others without them. Stops when the project's configured
    samples differ from the benchmark's, which concerns every route."""
    renamed = [m for m in spec['methods'] if m in adapters.RENAMED]
    if renamed:
        fail('the project names {} in benchmark/dataset.yaml, since renamed {} (#434): rerun those routes under the new names, '
             'rename them in benchmark/dataset.yaml and evaluate again'.format(', '.join(renamed), ', '.join(adapters.RENAMED[m] for m in renamed)))
    project_files.check_layout(project, fail)  # benchmark route outputs from before #659 under quant/ stop the evaluation
    quant = project / 'data/tmp/smallrna/quant'
    samples = scored_samples(spec, project / 'benchmark')
    configured = set(config.get('samples') or {})
    if configured != samples:
        fail('the project\'s configured samples differ from the benchmark\'s{}{}; prepare the project again'.format(
            '; not configured ' + ', '.join(sorted(samples - configured)) if samples - configured else '',
            '; not in the benchmark ' + ', '.join(sorted(configured - samples)) if configured - samples else ''))
    stopped = {}
    for method in spec['methods']:
        if method not in adapters.TABLES:
            fail('no sample and release check for method {}: add its count table to adapters.TABLES'.format(method))
        problems = []
        try:
            found = adapters.table_samples(method, quant)
        except FileNotFoundError as e:
            stopped[method] = 'count table missing ({}); {}'.format(Path(e.filename).relative_to(quant.parent), rerun(method))
            continue
        if len(set(found)) != len(found) or set(found) != samples:
            missing, extra = sorted(samples - set(found)), sorted(set(found) - samples)
            problems.append('table samples differ from the benchmark\'s{}{}{}'.format(
                '; missing ' + ', '.join(missing) if missing else '', '; extra ' + ', '.join(extra) if extra else '',
                '; repeated columns' if len(set(found)) != len(found) else ''))
        if method in adapters.EXPORTED:  # scored from the export: bound to the records through the object (#646 review)
            try:
                order = adapters.export_order(method, quant)
            except FileNotFoundError as e:
                stopped[method] = '{} missing; {}'.format(Path(e.filename).relative_to(quant.parent), rerun(method))
                continue
            if order:
                problems.append('{}, as a run stopped between them leaves it; {}'.format(order, rerun(method)))
        if 'mirbase' in spec:
            try:
                database, release = adapters.method_mirbase(method, quant)
                recorded = (adapters.method_record(method, quant, ('table_sha256',))['table_sha256']
                            if method in adapters.TABLE_BOUND_RECORDS else None)
            except FileNotFoundError as e:
                stopped[method] = 'reference record missing ({}); {}'.format(Path(e.filename).relative_to(quant.parent), rerun(method))
                continue
            except ValueError as e:
                stopped[method] = '{}; {}'.format(e, rerun(method))
                continue
            if recorded is not None and recorded != adapters.table_sha256(method, quant):
                problems.append('reference record was written for another count table; ' + rerun(method))
            expected = str(spec['mirbase']['release'])
            if database != 'mirbase' or release != expected:
                problems.append('annotated with {} {}, but the dataset declares miRBase {}'.format(database, release, expected))
        settings = adapters.route_dir(quant, method) / 'settings.tsv'  # the route's counting settings (#417), bound to its table like the record
        if settings.is_file():
            try:
                if adapters.method_record(method, quant, ('table_sha256',), 'settings.tsv')['table_sha256'] != adapters.table_sha256(method, quant):
                    problems.append('settings record was written for another count table; ' + rerun(method))
            except ValueError as e:
                problems.append(str(e))
        if problems:
            stopped[method] = '; '.join(problems)
    return stopped


ROUTE_STATES = ('evaluated', 'not run', 'stopped')


def route_states(bench, spec, stopped):
    """[(route, state, reason)] for every declared route (#448): `evaluated`; `not run`, not selected at `prepare`
    (the project's `not_selected`) or recorded by hand in benchmark/not_run.tsv (route, reason: e.g. a run that could
    not be done for resources); `stopped`, a check of check_methods failed. A route in not_run.tsv that the evaluation
    scores counts as evaluated."""
    declared = list(spec['methods']) + list(spec.get('not_selected') or [])
    by_hand = {}
    path = bench / 'not_run.tsv'
    if path.is_file():
        rows = read_tsv(path)
        if not rows or set(rows[0]) != {'route', 'reason'}:
            fail('{}: expected the columns route and reason, one row per route not run'.format(path))
        by_hand = {row['route']: row['reason'] for row in rows}
        unknown = sorted(set(by_hand) - set(declared))
        if unknown:
            fail('{}: {} not declared for this project'.format(path, ', '.join(unknown)))
    states = []
    for route in declared:
        if route in spec['methods'] and route not in stopped:
            states.append((route, 'evaluated', ''))
        elif route in by_hand:
            states.append((route, 'not run', by_hand[route]))
        elif route in stopped:
            states.append((route, 'stopped', stopped[route]))
        else:
            states.append((route, 'not run', 'not selected at prepare'))
    return states


def evaluate(args):
    project = Path(args.project)
    bench = project / 'benchmark'
    spec = load_dataset(bench / 'dataset.yaml')
    config = yaml.safe_load((project / 'config.yaml').read_text())
    ext_dir = Path(config['ext_dir'])
    if args.mirgenedb and spec['kind'] not in ('biological', 'mixture') and not (spec['kind'] == 'synthetic' and synthetic_mode(spec) == 'genome'):
        fail('--mirgenedb (#493) is for biological and mixture datasets and the genome-wide synthetic set, not this {} dataset'.format(spec['kind']))
    args.mirgenedb_read = read_mirgenedb(args, spec['organism'])  # before any table is written
    stopped = check_methods(project, spec, config)
    states = route_states(bench, spec, stopped)
    scored = [route for route, state, _ in states if state == 'evaluated']
    if not scored:
        fail('no route can be scored: {}'.format('; '.join('{}: {}'.format(r, why) for r, _, why in states)))
    spec = dict(spec, methods=scored, route_states=states,  # the stopped routes are left out of every table
                route_settings={route: route_settings(project, route) for route in scored})
    check_variant(spec)
    for route, state, reason in states:  # visible to a script that reads only exit codes and the last lines
        if state == 'stopped':
            print('benchmark.py: {} stopped, scored without it: {}'.format(route, reason), file=sys.stderr)
    if args.de:
        check_de_results(project, bench, spec)
    if getattr(args, 'usage', False) and not (spec['kind'] == 'synthetic' and 'usage' in spec['synthetic']):
        fail('--usage (differential isomiR usage, #567) is for a genome-wide synthetic dataset that declares synthetic.usage, '
             'such as datasets/synthetic_hsa_genome_usage.yaml')
    run_resources(project, bench, spec, None)  # benchmark files checked before any scoring table is written
    spikein = project_files.spikein_settings(project, fail)  # and the run's spike-in setting and filter (#659), read once
    spec = dict(spec, spikein=spikein, filter_rows=filter_context(project, spikein))
    if spec['kind'] == 'pool':
        return evaluate_pool(args, project, bench, spec, ext_dir)
    if spec['kind'] == 'biological':
        return evaluate_biological(args, project, bench, spec, ext_dir)
    if spec['kind'] == 'mixture':
        return evaluate_mixture(args, project, bench, spec, ext_dir)
    if synthetic_mode(spec) == 'genome':
        return evaluate_synthetic_genome(args, project, bench, spec, ext_dir)
    prefix = PREFIX[spec['organism']]
    mature = synthetic.read_mature(reference_dir(spec, ext_dir) / 'mature.fa', prefix)
    name_to_id = {name: accession for name, (accession, _) in mature.items()}
    gff = args.mirflowz_gff or (mirflowz_annotation(project) if 'mirflowz' in spec['methods'] else None)
    common = common_table(args, project, bench, spec, ext_dir, spec['methods'], mature, gff)

    truth = {}
    for row in read_tsv(bench / 'truth.tsv'):
        if row['mature_id']:
            key = (row['sample'], row['mature_id'])
            truth[key] = truth.get(key, 0) + int(row['count'])
    methods = list(spec['methods'])
    summary = metrics.count_metrics(common, truth, methods)
    table = metrics.per_mirna(common, truth, methods)
    names = {}
    for _, _, name, mature_id, _ in common:
        names.setdefault(mature_id, name)
    names.update({mature_id: name for name, mature_id in name_to_id.items() if any(k[1] == mature_id for k in truth)})
    samples = sorted({k[0] for k in truth})
    per = []
    for mature_id in sorted({k[2] for k in table if k[2]}, key=lambda i: names.get(i, i)):
        t = truth.get((samples[0], mature_id), 0)
        per.append([names.get(mature_id, ''), mature_id, t] + [table.get((m, samples[0], mature_id), (t, 0))[1] for m in methods])
    write_tsv(bench / 'per_mirna.tsv', ['mature_name', 'mature_id', 'truth'] + methods, per)
    keys = ['recovered', 'exact', 'misassigned', 'unplaced']
    metric_rows = [[k] + [summary.get(m, {}).get(k, '') for m in methods] for k in keys]

    lines = ['# {}'.format(spec['name']), '', '{} ({}), {} samples; truth per sample.'.format(
        spec['organism'], spec['libprepkit'], len(samples)), '', '## Metrics', '',
        '| metric | ' + ' | '.join(methods) + ' |', '|---' * (len(methods) + 1) + '|']
    lines += ['| {} | '.format(k) + ' | '.join(str(summary.get(m, {}).get(k, '')) for m in methods) + ' |' for k in keys]
    lines += ['', '## Counts per miRNA (sample {})'.format(samples[0]), '',
              '| miRNA | truth | ' + ' | '.join(methods) + ' |', '|---' * (len(methods) + 2) + '|']
    lines += ['| {} | {} | '.format(row[0], row[2]) + ' | '.join('{:g}'.format(v) for v in row[3:]) + ' |'
              for row in per if row[2] or any(row[3:])]
    unplaced = sorted({(row[0], row[2]) for row in common if not row[3]})
    if unplaced:
        lines += ['', '## Names without a miRBase accession', ''] + ['- {}: `{}`'.format(m, n) for m, n in unplaced]
    # Every sample gets the same reads (synthetic.py), so the unit is the miRNA with all its samples' truth pairs.
    by_mirna = {}
    for key in sorted(k for k, v in truth.items() if v > 0):
        by_mirna.setdefault(key[1], []).append(key)
    mirnas = sorted(by_mirna)
    extra, record, ci_lines = bootstrap(
        args, summary, lambda keys: metrics.truth_scores(table, truth, methods, keys),
        lambda rng: ([key for m in uncertainty.resample(rng, mirnas) for key in by_mirna[m]],), methods, ['recovered', 'exact'],
        'the truth miRNAs, each with all its samples (`misassigned` and `unplaced` are totals, without an interval)')
    publish(project, bench, spec, ['metric'] + methods, metric_rows, lines + ci_lines, extra, record)
    print(bench / 'report.md')


def check_de_results(project, bench, spec):
    """`evaluate --de` stops before writing anything unless the project's dataset can and does declare `de:` and de.smk
    has written the results of each DE set (de_sets)."""
    if de_kind(spec) is None:
        fail('--de (differential expression, #414) is for {}, not this {} dataset'.format(DE_KINDS, spec.get('pool', spec['kind'])))
    if 'de' not in spec:
        fail("{} declares no `de:`; add the dataset's `de:` (datasets/{}.yaml) to it, run `benchmark.py evaluate` and de.smk, "
             "then evaluate --de".format(bench / 'dataset.yaml', spec['name']))
    sample_rows = read_tsv(bench / 'samples.tsv')
    if de_kind(spec) == 'biological' and any(row['lane'] != 'merged' for row in sample_rows):
        fail('--de needs the samples\' merged runs: {} was prepared with --lanes, whose samples are lanes of one library'.format(project))
    sets = [s for s, *_ in mixture_de_sets(spec)] if de_kind(spec) == 'mixture' else de_sets(spec, de_units(spec, sample_rows))
    missing = [str(Path(s.folder) / name) for s in sets
               for name in ('results.tsv', 'record.tsv') if not (bench / 'de' / s.folder / name).is_file()]
    if missing:
        fail('no {} in {}: run `benchmark.py evaluate --project {}`, then `snakemake -s {} -d {} --use-apptainer`, then evaluate '
             '--de'.format(' or '.join(missing), bench / 'de', project, Path(__file__).resolve().with_name('de.smk'), project))


USAGE_SMK = Path(__file__).resolve().with_name('usage.smk')


def usage_inputs(bench, methods, truth, samples):
    """The usage step's inputs (#567, usage.py) of a declaration with synthetic.usage: (texts {name under benchmark/usage/:
    text}, the model's fields, {row: (its object, its mir_features.tsv or ''), relative to the project}, usage.tsv's
    rows). The rows are `truth` and the official routes among the evaluated `methods`; `truth` and `samples` are
    truth.tsv's and samples.tsv's rows."""
    path = bench / synthetic_genome.USAGE_FILE
    truth_rows = read_tsv(path) if path.is_file() else []
    if not truth_rows:
        fail('{} is missing or empty: prepare writes the usage truth for a declaration with synthetic.usage; prepare the project '
             'again'.format(path))
    try:
        fields = usage_step.model_fields(yaml.safe_load(usage_step.DEFAULTS.read_text()) or {}, truth_rows[0]['group_a'])
    except ValueError as error:
        fail(str(error))
    rows = {usage_step.TRUTH: ('benchmark/{}/{}'.format(usage_step.FOLDER, usage_step.TRUTH_OBJECT), '')}
    quant = 'data/tmp/smallrna/quant/'
    rows.update((m, (quant + adapters.OBJECTS[m], str(Path(quant) / m / 'export' / 'mir_features.tsv'))) for m in methods if m in adapters.OBJECTS)
    mixed = {row['sample']: row['group'] for row in samples if row['kind'] == 'mixed'}
    texts = {usage_step.MODEL: usage_step.fields_text(fields),
             usage_step.ROWS: usage_step.fields_text([(r, o, f) for r, (o, f) in rows.items()], usage_step.ROW_COLUMNS),
             usage_step.CLASSES: usage_step.classes_text(truth, mixed)}
    return texts, fields, rows, truth_rows


def usage_recovery(project, bench, texts, problems):
    """The message of a stale usage step (Problems of usage.stale and usage.row_stale): each problem, then what makes the
    results current: `evaluate` without --usage when the step's inputs on disk are not this evaluation's, then usage.smk
    with the rules that made the stale files forced (and with them the fits downstream), for the targets they reach."""
    shown = ['{} {}'.format(where, p.text) for where, p in problems[:20]] + (['and {} more'.format(len(problems) - 20)] if len(problems) > 20 else [])
    rules = sorted({p.rule for _, p in problems if p.rule})
    targets = sorted({t for _, p in problems for t in p.targets})
    steps = []
    changed = [name for name, text in texts.items() if not (bench / usage_step.FOLDER / name).is_file()
               or (bench / usage_step.FOLDER / name).read_text() != text]
    if changed:
        steps.append('`benchmark.py evaluate --project {}` without --usage: it writes the step\'s current inputs ({})'.format(project, ', '.join(changed)))
    upstream = [rule for rule in rules if rule not in (usage_step.RULES['fit'], usage_step.RULES['abundance'])]
    steps.append('`snakemake -s {} -d {} {}{}` with the container settings of the project\'s quant_all{}'.format(
        USAGE_SMK, project, ' '.join(targets), ' --forcerun ' + ' '.join(rules) if rules else '',
        ' (the fits downstream of {} run again with {})'.format(', '.join(upstream), 'it' if len(upstream) == 1 else 'them') if upstream else ''))
    steps.append('`benchmark.py evaluate --project {} --usage` again'.format(project))
    return ('the usage step\'s results are not those of this evaluation; nothing was written:\n  {}\nTo bring them up to date, run '
            '{}'.format('\n  '.join(shown), ', then '.join(steps)))


def usage_scores(project, bench, texts, fields, rows, truth_rows, samples, id_to_seq, truth, edited):
    """`evaluate --usage` (#567): stops before anything is written unless each row's and fit's results (each
    composition's usage model and the isomiR abundance model, #697) come from the current model, object,
    representation code and de.R, and are the tables recorded (usage.stale), and each row's groups are those of its
    current object and its mir_features.tsv the one recorded (usage.row_stale); then unless the samples each fit used,
    with their groups in its object, are the design's (usage.group_problems against samples.tsv's rows, `samples`), and
    unless the declaration keeps the edited share between the groups (`edited`, synthetic.edited: the abundance scores'
    expected changes count an edited read as canonical, usage.abundance_units). Then ({row: metrics}, the usage scores'
    rows, {(row, composition): the truth miRNAs without a parent}, {(row, composition): parents.tsv's SHA-256}, the
    abundance scores' rows, {row: its results.tsv's SHA-256}). A route's parent counts the truth miRNA of its miRBase
    accession (mir_features.tsv, read once: checked and parsed from the same bytes), as the evaluation collapses
    identical sequences (biological.aliases); of several, the one with the truth's accession is scored (usage.score,
    usage.abundance_score, which takes the parents of the isomir composition's parents.tsv: the same representation). The truth's parents are the truth miRNAs; `truth` is truth.tsv's rows."""
    if float((edited or {}).get('group', 0) or 0) != 0:
        fail('the isomiR abundance scores (#697) take each read class\'s expected change from usage.tsv\'s shares, in which an edited '
             'read counts as canonical; synthetic.edited.group changes the edited share between the groups, which they do not model; '
             'declare the usage scenario without it')
    features = {}
    for row, (_, path) in rows.items():
        if path:
            try:
                features[row] = (project / path).read_bytes()
            except OSError as error:
                fail('{}: {}'.format(project / path, error.strerror))
    problems = [('{} {}:'.format(row, c), problem) for row in rows for c in usage_step.FITS
                for problem in usage_step.stale(bench, row, c, project / rows[row][0], fields, texts[usage_step.CLASSES])]
    problems += [('{}:'.format(row), problem) for row in rows
                 for problem in usage_step.row_stale(bench, row, project / rows[row][0], usage_step.md5(features[row]) if row in features else None)]
    if problems:
        fail(usage_recovery(project, bench, texts, problems))
    wrong = []
    for row in rows:
        groups = usage_step.read_groups((bench / usage_step.FOLDER / row / usage_step.GROUPS).read_text())
        for c in usage_step.FITS:
            used = (json.loads((bench / usage_step.FOLDER / row / c / 'record.json').read_text()).get('samples') or {}).get('used') or []
            wrong += ['{} {}: {}'.format(row, c, problem) for problem in usage_step.group_problems(groups, used, samples)]
    if wrong:
        fail('the usage fits did not test the design\'s groups (benchmark/samples.tsv); nothing was written. The groups come from the '
             'objects\' sample table (pep/sample_table.csv, Sample_Group), which prepare writes from the declaration:\n  ' + '\n  '.join(wrong))
    alias, _ = biological.aliases(id_to_seq)
    names = {r['mature_id']: r['mature_name'] for r in truth_rows}
    mixed = {row['sample'] for row in samples if row['kind'] == 'mixed'}
    try:
        units = usage_step.abundance_units(truth_rows, truth, mixed)
    except ValueError as error:
        fail('the isomiR abundance scores (#697): {}'.format(error))
    values, table, absent, shas = collections.defaultdict(dict), [], {}, {}
    abundance_table, abundance_shas, reference = [], {}, None
    for row in sorted(rows, key=lambda r: r != usage_step.TRUTH):   # the truth first: the routes' abundance fits are read against it
        if row == usage_step.TRUTH:
            unit_of, rank = (lambda parent: parent), None
        else:
            try:
                accession = adapters.features_accessions(io.StringIO(features[row].decode()), project / rows[row][1])
            except ValueError as error:
                fail(str(error))
            own = lambda parent, accession=accession: accession.get(parent, '')
            unit_of = lambda parent, own=own: alias.get(own(parent), own(parent))
            rank = lambda parent, own=own, unit_of=unit_of: (own(parent) != unit_of(parent), own(parent), parent)
        for c in usage_step.COMPOSITIONS:
            folder = bench / usage_step.FOLDER / row / c
            data = (folder / 'parents.tsv').read_bytes()   # scored from the bytes checked against results.md5
            if usage_step.md5(data) != usage_step.read_md5sum(folder / usage_step.RESULTS_RECORD)[usage_step.OUTPUTS.index('parents.tsv')][0]:
                fail(usage_recovery(project, bench, texts, [('{} {}:'.format(row, c), usage_step.Problem(
                    usage_step.RULES['fit'], [usage_step.results_target(row, c)], '{} changed while it was read'.format(folder / 'parents.tsv')))]))
            try:
                parsed = usage_step.read_parents(data.decode(), folder / 'parents.tsv')
                metrics, scored = usage_step.score(parsed, truth_rows, unit_of, c, rank)
            except ValueError as error:
                fail('{} {}: {}'.format(row, c, error))
            values[row].update(metrics)
            table += [[row, c] + r for r in scored]
            absent[(row, c)] = [names[r[0]] for r in scored if r[6] == usage_step.ABSENT]
            shas[(row, c)] = hashlib.sha256(data).hexdigest()
            if c == usage_step.ABUNDANCE_SOURCE:   # every parent of the representation the abundance fit read
                representation_parents = [p['parent'] for p in parsed]
        folder = bench / usage_step.FOLDER / row / usage_step.ABUNDANCE
        data = (folder / 'results.tsv').read_bytes()   # scored from the bytes checked against results.md5
        if usage_step.md5(data) != usage_step.read_md5sum(folder / usage_step.RESULTS_RECORD)[usage_step.ABUNDANCE_OUTPUTS.index('results.tsv')][0]:
            fail(usage_recovery(project, bench, texts, [('{} {}:'.format(row, usage_step.ABUNDANCE), usage_step.Problem(
                usage_step.RULES['abundance'], [usage_step.results_target(row, usage_step.ABUNDANCE)], '{} changed while it was read'.format(folder / 'results.tsv')))]))
        try:
            metrics, scored, fold_changes = usage_step.abundance_score(usage_step.read_results(data.decode(), folder / 'results.tsv'), units, truth_rows,
                                                                       unit_of, rank, by_class=row == usage_step.TRUTH,
                                                                       reference=None if row == usage_step.TRUTH else reference,
                                                                       parents=representation_parents)
        except ValueError as error:
            fail('{} {}: {}'.format(row, usage_step.ABUNDANCE, error))
        if row == usage_step.TRUTH:
            reference = fold_changes
        values[row].update(metrics)
        abundance_table += [[row] + r for r in scored]
        abundance_shas[row] = hashlib.sha256(data).hexdigest()
    return values, table, absent, shas, abundance_table, abundance_shas


def common_table(args, project, bench, spec, ext_dir, methods, mature, gff, pending=None):
    """Every method's counts in one table (adapters.py), written to common.tsv. With `pending`, the tables are added to
    it (path, header, rows) for the caller to write later."""
    write = write_tsv if pending is None else lambda *table: pending.append(table)
    prefix = PREFIX[spec['organism']]
    name_to_id = {name: accession for name, (accession, _) in mature.items()}
    try:
        common = adapters.common_table(methods, project / 'data/tmp/smallrna/quant', name_to_id, prefix, gff, mature)
    except (OSError, ValueError) as error:
        fail(str(error))
    write(bench / 'common.tsv', adapters.COMMON_COLUMNS, common)
    return common


def isomir_table(args, project, bench, spec, methods, mature, gff, common, pending=None):
    """The isomiR table of the methods that report read sequences (adapters.isomir_table, #454), checked against their
    counts in the common table and written to isomirs.tsv (with `pending`, added to it): (rows, methods without isomiR
    output)."""
    write = write_tsv if pending is None else lambda *table: pending.append(table)
    name_to_id = {name: accession for name, (accession, _) in mature.items()}
    try:
        rows, without = adapters.isomir_table(methods, project / 'data/tmp/smallrna/quant', name_to_id, PREFIX[spec['organism']], gff,
                                              mature=mature)
        adapters.check_isomirs(rows, common, [m for m in methods if m not in without])
    except (OSError, ValueError) as error:
        fail(str(error))
    write(bench / 'isomirs.tsv', adapters.ISOMIR_COLUMNS, sorted(rows))
    return rows, without


def mirflowz_annotation(project):
    """mirflowz's extended annotation that the project's mirflowz run counted with, from its benchmark/mirflowz/reference.tsv:
    `<reference>/gff-<mirna_gff_id>/annotation/` (#440); a record written before #440 has no mirna_gff_id, and its run
    read the annotation from the reference's `prepared/`."""
    quant = project / 'data/tmp/smallrna/quant'
    try:
        reference = Path(adapters.method_record('mirflowz', quant, ('reference',))['reference'])
    except (OSError, ValueError) as e:
        fail('{}; name the annotation with --mirflowz-gff'.format(e))
    ids = [row['value'] for row in read_tsv(adapters.route_dir(quant, 'mirflowz') / 'reference.tsv') if row['field'] == 'mirna_gff_id']
    name = 'extended_mirna_annotation_{}_nt.gff3'.format(EXTENSION)
    path = reference / 'gff-{}'.format(ids[0]) / 'annotation' / name if ids else reference / 'prepared' / name
    if not path.is_file():
        fail('no mirflowz annotation at {}, where the project\'s mirflowz run read it; name one with --mirflowz-gff'.format(path))
    return path


# The project's filter outputs (project_files.py, shared with the benchmark workflow), failing with this command's fail.
SPIKEIN_STAGE, TRIM_STAGES = project_files.SPIKEIN_STAGE, project_files.TRIM_STAGES
ROUTE_PASSES, END_OPTIONS = project_files.ROUTE_PASSES, project_files.END_OPTIONS


def trim_route(project, sample):
    return project_files.trim_route(project, sample, fail)


def filtered_fastq(project, sample):
    return project_files.filtered_fastq(project, sample, fail)


def end_cuts(project, route, sample):
    return project_files.end_cuts(project, route, sample, fail)


def filter_stages(project, sample):
    """[(stage, reads, (front, tail))]: a sample's reads after each pass of the filter route, the last being
    filtered_fastq, with the bases to cut from each end before matching (the adapter pass's reads only). All are
    temporary in the workflow (--notemp)."""
    filtered = project / 'data/tmp/smallrna/filter'
    name = '{}_R1.fastq'.format(sample)
    route = trim_route(project, sample)
    passes = ROUTE_PASSES[route]
    stages = [(stage, filtered / folder / name) for stage, folder in passes]
    final = filtered_fastq(project, sample)
    if not stages or stages[-1][1] != final:
        stages.append(('spikein' if SPIKEIN_STAGE in str(final) else 'filtered', final))
    missing = [str(path) for _, path in stages if not path.is_file()]
    if missing:
        fail('reads of the filter passes missing: {}; run `snakemake quant_all --notemp`'.format(', '.join(missing)))
    return [(stage, path, end_cuts(project, route, sample) if route in END_OPTIONS and i == 0 else (0, 0)) for i, (stage, path) in enumerate(stages)]


def evaluate_pool(args, project, bench, spec, ext_dir):
    _, mature_fa, _ = pool_paths(spec, ext_dir)
    prefix = PREFIX[spec['organism']]
    mature = synthetic.read_mature(mature_fa, prefix)
    name_to_id = {name: accession for name, (accession, _) in mature.items()}
    methods = list(spec['methods'])
    gff = args.mirflowz_gff or (mirflowz_annotation(project) if 'mirflowz' in methods else None)
    pending = []  # tables written once the differential-expression checks (evaluate --de) have passed
    common = common_table(args, project, bench, spec, ext_dir, methods, mature, gff, pending)
    iso_rows, no_isomirs = isomir_table(args, project, bench, spec, methods, mature, gff, common, pending)
    entries = pool.read_pool(bench / 'pool.tsv')
    kinds = pool.shift_kinds(entries, dict(mature.values()))
    sample_rows = read_tsv(bench / 'samples.tsv')
    sample_groups = {row['sample']: row['group'] for row in sample_rows}
    sequences = [e['sequence'] for e in entries if e['group'] != 'excluded']
    stages = {sample: filter_stages(project, sample) for sample in sample_groups}
    stage_counts = {sample: {stage: pool.oracle(path, sequences, *cuts) for stage, path, cuts in stages[sample]} for sample in sample_groups}
    stage_names = [stage for stage, _, _ in next(iter(stages.values()))]
    oracle = {sample: stage_counts[sample][stage_names[-1]] for sample in sample_groups}
    pending.append((bench / 'filter_stages.tsv', ['sample', 'pool_id', 'group'] + stage_names,
                    [[sample, e['pool_id'], e['group']] + [stage_counts[sample][st].get(e['sequence'], 0) for st in stage_names]
                     for sample in sample_groups for e in entries if e['group'] != 'excluded']))
    counts, reads = pool.method_counts(common, entries)
    pending.append((bench / 'per_sequence.tsv', pool.PER_SEQUENCE + methods, pool.per_sequence(counts, oracle, entries, methods, sample_groups, kinds)))
    rows = ['oracle'] + methods
    shifted = pool.scored(entries, 'shifted')
    by_kind = {kind: [e for e in shifted if kinds[e['pool_id']] == kind] for kind in pool.SHIFT_KINDS}
    by_kind = {kind: group for kind, group in by_kind.items() if group}
    de_texts = de_results = de_reports = table_keys = None
    de_lines = []
    strata = pool.abundance_strata(oracle, pool.scored(entries), list(sample_groups))  # #519
    if spec['pool'] == 'equimolar':
        summary = pool.equimolar_metrics(counts, reads, oracle, entries, methods, list(sample_groups), strata=strata)
        keys = ['detected', 'cv', 'qcd', 'median_log2_vs_oracle', 'within_2fold', 'beyond_10fold', 'spearman_vs_oracle', 'outside', 'unplaced']
        stratum_keys = abundance.keys(['within_2fold'], pool.ABUNDANCE_COUNT)
        kind_keys = ['detected', 'median_log2_vs_oracle', 'within_2fold']
        if shifted:
            for row, values in pool.agreement(counts, oracle, shifted, methods, list(sample_groups)).items():
                summary[row].update({'shifted_' + k: v for k, v in values.items()})
            keys += ['shifted_' + k for k in ['detected', 'median_log2_vs_oracle', 'within_2fold', 'beyond_10fold', 'spearman_vs_oracle']]
        keys += stratum_keys
        per_kind = {kind: pool.agreement(counts, oracle, group, methods, list(sample_groups)) for kind, group in by_kind.items()}
        observed = {}
    else:
        summary, observed = pool.ratiometric_metrics(counts, oracle, entries, methods, list(sample_groups.items()), strata=strata)
        keys = ['median_abs_error', 'spearman_vs_design', 'called', 'false_calls']
        keys += ['shifted_' + k for k in keys] if shifted else []
        stratum_keys = abundance.keys(['median_abs_error'], pool.ABUNDANCE_COUNT)
        keys += stratum_keys
        kind_keys = ['median_abs_error', 'called']
        per_kind = {kind: {r: pool.ratio_scores([(observed[r][e['pool_id']], math.log2(e['amount_a'] / e['amount_b']))
                                                 for e in group if not math.isnan(observed[r][e['pool_id']])])
                           for r in observed} for kind, group in by_kind.items()}
        if 'de' in spec:
            sets = de_sets(spec, de_units(spec, sample_rows))
            sizes = de.library_sizes(reads, oracle, entries, rows, list(sample_groups))
            count = de.pool_count(counts, oracle, entries)
            de_features = de.pool_features(pool.scored(entries))
            de_ids = [feature for feature, _ in de_features]
            de_way = de.direction(de_features)  # the full design's, for every bootstrap draw (#453)
            set_sizes = filtered_sizes(project, sets, rows, sizes)
            de_texts = {s.folder: de.input_tables(count, rows, de_ids, s.design, set_sizes[s.folder], s.model,
                                                  sizes if s.arm == 'fixed' else None) for s in sets}
            de_results, de_reports = differential_expression(args, bench, sets, de_texts, rows, de_ids)
        if de_results:
            for suffix, results in de_results.items():
                for row, values in de.scores(results, de_features, rows, suffix).items():
                    summary.setdefault(row, {}).update(values)
            keys += de.metric_keys()
            table_keys = list(keys)  # the report's metrics table: each level's DE metrics have a section of their own
            keys += de.metric_keys([suffix for suffix in de_results if suffix])
            de_lines = de.report_lines(de_results[''], de_features, rows, *de_reports[''][:2], de.POOL_INTRO.format(len(de_features), de.FDR))
            de_lines += ['', rounding_line(count, methods, de_ids, list(sample_groups), 'sequences')]
            de_lines += de.level_lines((spec['de'] or {}).get('within'), [(s.suffix[1:], de_reports[s.suffix][2], de_reports[s.suffix][1],
                                                                          de_reports[s.suffix][0]) for s in sets if s.suffix and s.arm is None],
                                       summary, rows)
            de_lines += de.arm_lines([(s.suffix[1:], s.folder, de_reports[s.suffix][2], de_reports[s.suffix][1], de_reports[s.suffix][0])
                                      for s in sets if s.suffix == '' or s.arm], summary, rows)
    with_isomirs = [m for m in methods if m not in no_isomirs]
    iso_tallies, iso_kinds = isomirs.pool_tallies(iso_rows, pool.scored(entries), shifted, entries, oracle, with_isomirs, dict(mature.values()))
    iso = isomirs.pool_values(iso_tallies)
    for row, values in iso.items():
        summary.setdefault(row, {}).update(values)
    keys += isomirs.POOL_KEYS
    if table_keys is not None:
        table_keys += isomirs.POOL_KEYS
    for path, header, table in pending:
        write_tsv(path, header, table)
    if de_texts:
        write_de_inputs(bench, de_texts)
    metric_rows = [[k] + [summary.get(r, {}).get(k, '') for r in rows] for k in keys]

    groups = {g: sum(1 for e in entries if e['group'] == g) for g in pool.GROUPS}
    exact = pool.scored(entries)
    lines = ['# {}'.format(spec['name']), '',
             '{} pool, {} ({}), {} runs. Pool sequences against miRBase {}: {}.'.format(
                 spec['pool'], spec['organism'], spec['libprepkit'], len(sample_groups), spec['mirbase']['release'],
                 ', '.join('{} {}'.format(n, g) for g, n in groups.items())),
             'Metrics over {} `exact` sequences ({} sharing their miRNA with a `shifted` one are left out), and with a `shifted_` '
             'prefix over {} `shifted` sequences ({} left out); `oracle` is the filtered reads counted by exact match to the pool '
             'sequences.'.format(len(exact), groups['exact'] - len(exact), len(shifted), groups['shifted'] - len(shifted)), '',
             '| metric | ' + ' | '.join(rows) + ' |', '|---' * (len(rows) + 1) + '|']
    lines += ['| {} | '.format(k) + ' | '.join(str(summary.get(r, {}).get(k, '')) for r in rows) + ' |'
              for k in table_keys or keys if k not in stratum_keys]
    lines += ['', '## By abundance (#519)', '',
              '`{}` per abundance stratum of the scored `exact` sequences: the oracle\'s mean reads per million over the runs (per '
              'million of its reads on pool sequences), the same sequences for every method (`sequences`). Counting noise '
              'dominates the low strata.'.format(stratum_keys[0].split('.')[0]), ''] + md_table(
        ['metric'] + rows, [[k] + [blank_nan(summary.get(r, {}).get(k, '')) for r in rows]
                            for k in abundance.filled(stratum_keys, pool.ABUNDANCE_COUNT, summary)])
    if observed:
        designs = sorted({(e['amount_a'], e['amount_b']) for e in exact}, key=lambda ab: ab[0] / ab[1])
        lines += ['', '## Median observed log2(A/B) per designed ratio', '',
                  '| A:B | designed | n | ' + ' | '.join(r for r in rows if r in observed) + ' |', '|---' * (3 + len(observed)) + '|']
        for a, b in designs:
            ids = [e['pool_id'] for e in exact if (e['amount_a'], e['amount_b']) == (a, b)]
            lines.append('| {:g}:{:g} | {:.2f} | {} | '.format(a, b, math.log2(a / b), len(ids)) + ' | '.join(
                '{:.2f}'.format(statistics.median(observed[r][i] for i in ids)) for r in rows if r in observed) + ' |')
    lines += de.short_lines(metric_rows, rows, table_keys or ()) if de_lines else []
    lines += shifted_section(per_kind, {kind: len(group) for kind, group in by_kind.items()}, kind_keys,
                             [r for r in rows if any(r in v for v in per_kind.values())])
    lines += isomirs.pool_lines(iso, iso_kinds, with_isomirs, no_isomirs)
    lines += filter_section(*pool.filter_losses(stage_counts, entries, stage_names), stage_names, trim_route(project, next(iter(sample_groups))),
                            next(iter(stages.values()))[0][2])
    if spec['pool'] == 'equimolar':
        def compute(ex, sh, samples):
            result = pool.equimolar_metrics(counts, reads, oracle, entries, methods, samples, exact=ex, strata=strata)
            if sh:
                for row, values in pool.agreement(counts, oracle, sh, methods, samples).items():
                    result[row].update({'shifted_' + k: v for k, v in values.items()})
            for row, values in isomirs.pool_values(iso_tallies, ex, sh, samples).items():  # the isomiR table's tallies (#459)
                result.setdefault(row, {}).update(values)
            return result
        draw = lambda rng: (uncertainty.resample(rng, exact), uncertainty.resample(rng, shifted), uncertainty.resample(rng, list(sample_groups)))
        units = 'the scored pool sequences (exact and shifted) and the runs'
    else:
        def compute(ex, sh, pairs):
            try:
                result = pool.ratiometric_metrics(counts, oracle, entries, methods, pairs, exact=ex, shifted=sh, strata=strata)[0]
            except ValueError:  # a draw without a 1:1 sequence: no ratio metrics, but the DE scores need none
                if not de_results:
                    raise
                result = {}
            for suffix, results in (de_results or {}).items():  # the DE fits stay fixed: their scores resample the sequences only
                for row, values in de.scores(results, de.pool_features(ex), rows, suffix, way=de_way).items():
                    result.setdefault(row, {}).update(values)
            for row, values in isomirs.pool_values(iso_tallies, ex, sh, [sample for sample, _ in pairs]).items():  # (#459)
                result.setdefault(row, {}).update(values)
            return result
        draw = lambda rng: (uncertainty.resample(rng, exact), uncertainty.resample(rng, shifted),
                            uncertainty.resample_groups(rng, list(sample_groups.items())))
        units = 'the scored pool sequences (exact and shifted) and the runs within each pool (A, B)'
        if de_results:
            units += '; the differential-expression metrics resample the sequences only, on the fixed fits'
    counted = lambda names: [k for k in names if not k.startswith(pool.ABUNDANCE_COUNT + '.')]  # no interval for a count
    extra, record, ci_lines = bootstrap(args, summary, compute, draw, rows, counted(keys), units, counted(table_keys) if table_keys else None)
    if de_lines:  # the downstream layer's own document (#527)
        extra['de.md'] = de.de_document(spec['name'], de_lines)
    publish(project, bench, spec, ['metric'] + rows, metric_rows, lines + ci_lines, extra, record)
    print(bench / 'report.md')


def de_units(spec, sample_rows):
    """[(sample, group, {column: value})] of a dataset that declares `de:`, in the order of benchmark/samples.tsv: a
    pool's runs and a biological dataset's samples with the fields of their declaration, the synthetic dataset's mixed
    samples with the true scores of its two factors (`nuisance`, a covariate of its adjusted set; `factor_group`, which
    gives the contrast)."""
    kind = de_kind(spec)
    if kind == 'synthetic':
        return [(row['sample'], row['group'], {'nuisance': row['factor_nuisance'], 'factor_group': row['factor_group']})
                for row in sample_rows if row['kind'] == 'mixed']
    if kind == 'pool':
        fields = {run['run']: run for run in spec['runs']}
        return [(row['sample'], row['group'], fields[row['sample']]) for row in sample_rows]
    fields = {s['sample']: s for s in spec['samples']}
    return [(row['sample'], row['group'], fields[row['library']]) for row in sample_rows]


def de_sets(spec, units):
    """The DE sets (DeSet) of a dataset that declares `de:` (#414, #444, #447), over the `units` (de_units) of the
    contrast's two groups: first the whole dataset's (suffix '', folder '' of benchmark/de), then the others, each with
    a metric suffix and a folder `<column>/<level>`:
    - with `within`, each level's (suffix `.<level>`, folder `<within>/<level>`), tested with the declared covariates
      other than `within`;
    - for the synthetic dataset, the one with the true nuisance scores as a numeric covariate (suffix `.adjusted`,
      folder `adjusted/nuisance`);
    - for pools and the synthetic dataset, the whole design again in each normalisation arm (#453: suffix `.<arm>`,
      folder `arm/<arm>`; `fixed` gets the samples' filtered reads as library sizes from the caller, the factor arms
      (de.NORMALISATIONS) a model with `normalisation: <arm>`, `workflow` none): a pool's de.ARMS, the synthetic
      dataset's de.PRESET_ARMS.
    design: [(sample, group, {covariate: value})]; model: de.model_text. The synthetic and biological datasets' sets
    use #527's preset (de.PRESET factors, filterByExpr with de.PRESET_MIN_COUNT; their arms change only the
    normalisation); a pool's sets test every designed sequence on the workflow's library sizes; samples: the set's
    samples per group, for the report."""
    kind = de_kind(spec)
    declared = spec['de'] or {}
    preset = kind in ('synthetic', 'biological')

    def model(numerator, denominator, numeric=(), arm=None):
        """The set's model.tsv: the preset's normalisation, or the arm's (`workflow` and `fixed`: none)."""
        normalisation = arm if arm in de.NORMALISATIONS else de.PRESET if preset and arm is None else None
        return de.model_text(numerator, denominator, numeric, 0, normalisation, de.PRESET_MIN_COUNT if preset else None)
    covariates = list(declared.get('covariates') or [])
    within = declared.get('within')
    nulls = null_sets(declared['null'], units, covariates, covariates + ([within] if within and within not in covariates else []),
                      model('x', 'y')) if kind == 'biological' and 'null' in declared else []
    contrast = de_contrast(spec, units)
    if contrast is None:
        return nulls
    numerator, denominator = contrast
    units = [unit for unit in units if unit[1] in (numerator, denominator)]

    def de_set(suffix, folder, members, names, numeric=(), arm=None):
        sizes = collections.Counter(group for _, group, _ in members)
        if min(sizes[numerator], sizes[denominator]) < 2:  # e.g. a project prepared from another declaration
            fail('benchmark/samples.tsv has {} {} and {} {} sample(s) for the DE set {}; differential expression needs at least '
                 'two in each group: prepare the project again from its declaration'.format(
                     sizes[numerator], numerator, sizes[denominator], denominator, folder or 'of the whole dataset'))
        return DeSet(suffix, folder, [(sample, group, {c: fields[c] for c in names}) for sample, group, fields in members],
                     model(numerator, denominator, numeric, arm),
                     '{} {} and {} {} {}'.format(sizes[numerator], numerator, sizes[denominator], denominator,
                                                 'runs' if kind == 'pool' else 'samples'), arm)

    whole = [] if kind == 'synthetic' else covariates
    arms = [de_set('.' + arm, 'arm/' + arm, units, whole, arm=arm) for arm in {'pool': de.ARMS, 'synthetic': de.PRESET_ARMS}.get(kind, ())]
    if kind == 'synthetic':
        return [de_set('', '', units, []), de_set('.adjusted', 'adjusted/nuisance', units, ['nuisance'], ['nuisance'])] + arms
    sets = [de_set('', '', units, covariates)]
    if within:
        others = [c for c in covariates if c != within]
        sets += [de_set('.' + level, '{}/{}'.format(within, level), [unit for unit in units if unit[2][within] == level], others)
                 for level in sorted({fields[within] for _, _, fields in units})]
    return sets + arms + nulls


def null_sets(declared, units, covariates, strata, model):
    """The DE sets of a biological dataset's null comparisons (#449): each split of de.null_splits, within a group of
    `units`, balanced on the `strata` columns (the covariates and `within`), as pseudo-groups x and y with the
    covariates that vary in the group, tested with `model` (x against y); suffix `.null.<group>-<k>`, folder
    `null/<group>-<k>` (de.folder_name), k from 1, zero-padded."""
    splits = de.null_splits(units, declared['splits'], declared['seed'], strata)
    names = {group: de.folder_name(group) for group in splits}
    if len(set(names.values())) != len(names):
        fail('benchmark/samples.tsv: groups {} share a folder name for their null comparisons'.format(', '.join(sorted(names))))
    sets = []
    for group, halves in splits.items():
        in_group = [unit for unit in units if unit[1] == group]
        fields = {sample: f for sample, _, f in in_group}
        names_used = null_covariates(in_group, covariates)
        width = len(str(len(halves)))
        for k, (x, y) in enumerate(halves, 1):
            design = [(s, 'x' if s in x else 'y', {c: fields[s][c] for c in names_used}) for s, _, _ in in_group]
            level = '{}-{}'.format(names[group], str(k).zfill(width))
            sets.append(DeSet('.null.' + level, '{}/{}'.format(de.NULL, level), design, model,
                              '{} x and {} y samples of {}'.format(len(x), len(y), group)))
    return sets


def differential_expression(args, bench, sets, texts, rows, features, root=None, command='evaluate'):
    """With --de, the results of each DE set (de_sets): ({suffix: results}, {suffix: (record, results SHA-256, the set's
    samples)}), after checking for every set that de.smk's results come from its inputs `texts[folder]` and the current
    de.R, and that the results table is the one de.R recorded, with a line for every row, test and feature; it verifies,
    parses and reports one read of each. Without --de: (None, None). The caller writes each set's inputs of de.smk to
    benchmark/de/<folder>/input/, and benchmark/de/levels.tsv, with its other tables (write_de_inputs). `root`: the
    sets' DE folder instead of benchmark/de, `command` the benchmark.py command that writes their inputs (`depth`,
    #414)."""
    if not args.de:
        return None, None
    root = bench / 'de' if root is None else root
    results, reports = {}, {}
    for de_set in sets:
        set_features = features[de_set.folder] if isinstance(features, dict) else features
        path, record_path = root / de_set.folder / 'results.tsv', root / de_set.folder / 'record.tsv'
        record = de.read_record(record_path)
        changed = de.stale(record, texts[de_set.folder])
        if changed:
            fail('{} comes from other inputs or another de.R ({}); nothing was written: run `benchmark.py {}` without --de '
                 '(it writes the current inputs), then de.smk, then {} --de'.format(path, ', '.join(changed), command, command))
        data = path.read_bytes()
        if de.md5(data) != record.get('md5_results'):
            fail('{} is not the table de.R recorded in {}; nothing was written: run de.smk again, then {} --de'.format(
                path, record_path, command))
        try:
            results[de_set.suffix] = de.read_results(data.decode(), rows, set_features, path)
        except ValueError as error:
            fail(str(error))
        reports[de_set.suffix] = (record, hashlib.sha256(data).hexdigest(), de_set.samples)
    return results, reports


def filtered_sizes(project, sets, rows, sizes):
    """{folder: library sizes} of each DE set: the given `sizes` ({(row, sample): size}), except for the `fixed` arm
    (#453), every row's library size the sample's filtered reads, from the cutadapt route's reports."""
    fixed = [s for s in sets if s.arm == 'fixed']
    if not fixed:
        return {s.folder: sizes for s in sets}
    samples = [sample for sample, _, _ in fixed[0].design]
    stages = project / 'data/tmp/smallrna/filter/cutadapt_stages'
    paths = {s: {k: stages / '{}.{}.json'.format(s, k) for k in biological.CUTADAPT_PASSES} for s in samples}
    missing = [str(p) for ps in paths.values() for p in ps.values() if not p.is_file()]
    if missing:
        fail('the `fixed` normalisation arm (#453) takes each sample\'s filtered reads from the cutadapt route\'s reports: {} '
             'missing; run `snakemake quant_all --notemp`'.format(', '.join(missing[:3]) + (' ...' if len(missing) > 3 else '')))
    try:
        kept = {s: float(biological.filtering(p)['kept']) for s, p in paths.items()}
    except ValueError as error:
        fail(str(error))
    by_row = {(row, s): kept[s] for row in rows for s in samples}
    return {s.folder: by_row if s.arm == 'fixed' else sizes for s in sets}


def biological_de_features(sets, methods, common):
    """{folder: features} of a biological dataset's DE sets (de_sets): the miRNAs any method reports in the set's
    samples in `common`; each null comparison its own split's, the contrast's sets (the whole and each level of
    `within`) the whole contrast's."""
    by = biological.counts_by(common)
    reported = lambda design: sorted({i for m in methods for sample, _, _ in design for i in by.get((m, sample), {})})
    nulls = [s for s in sets if s.folder.startswith(de.NULL + '/')]
    contrasts = [s for s in sets if s not in nulls]
    features = {s.folder: reported(s.design) for s in nulls}
    if contrasts:
        features.update({s.folder: reported(contrasts[0].design) for s in contrasts})
    return features


def biological_de_texts(sets, methods, common, features, sizes=None):
    """(count(row, sample, feature), {folder: de.input_tables}) of a biological dataset's DE sets on the `common` rows,
    over `features` ({folder: features}). A sample's library size is every miRNA read the method reported in it (all its
    rows of `common`, those without an accession too), as the workflow scales counts per million; `sizes` ({(method,
    sample): size}) replaces them (the `fixed` arm of #488)."""
    by = biological.counts_by(common)
    count = lambda row, sample, feature: by.get((row, sample), {}).get(feature, 0.0)
    workflow = collections.Counter()
    for method, sample, _, _, value in common:
        workflow[(method, sample)] += float(value)
    # with other sizes (the `fixed` arm), the filter keeps the workflow's, so every arm tests the same features (#531 review)
    return count, {s.folder: de.input_tables(count, methods, features[s.folder], s.design, workflow if sizes is None else sizes,
                                             s.model, None if sizes is None else workflow) for s in sets}


def write_de_inputs(bench, texts):
    """Each DE set's inputs of de.smk ({folder: input texts}) and benchmark/de/levels.tsv, the sets besides the whole
    dataset's."""
    for folder, inputs in texts.items():
        de.write_inputs(bench / 'de' / folder / 'input', inputs)
    de.write_changed(bench / 'de' / de.LEVELS, de.levels_text([folder.split('/') for folder in texts if folder]))


def rounding_line(count, rows, features, samples, what):
    """A report line: the share of each row's `what` with reads that have a fractional count, rounded for the tests."""
    shares = ['{} {}'.format(row, de.text(de.fractional_share(count, row, features, samples))) for row in rows]
    return ('Counts are rounded to whole numbers for the tests (a method that divides a read between names reports fractions); the '
            'share of its {} with reads that have a fractional count: {}.'.format(what, ', '.join(shares)))


SHIFT_TEXT = {'3p_shorter': "3' end shorter", '3p_longer': "3' end longer", '5p_moved': "5' end moved", 'mixed': 'mixed'}


def shifted_section(per_kind, sizes, keys, rows):
    """Report lines: the shifted group's metrics per kind of shift (pool.SHIFT_KINDS), with the number of sequences."""
    if not per_kind:
        return []
    lines = ['', '## Shifted sequences by kind of shift', '',
             'A method should count an isomiR on its miRNA; its count is set against the oracle (equimolar) or the design '
             '(ratiometric). The 3\' end shorter or longer keeps the seed; a moved 5\' end changes it.', '',
             '| kind | n | metric | ' + ' | '.join(rows) + ' |', '|---' * (len(rows) + 3) + '|']
    for kind, values in per_kind.items():
        for i, k in enumerate(keys):
            lines.append('| {} | {} | {} | '.format(SHIFT_TEXT[kind] if i == 0 else '', sizes[kind] if i == 0 else '', k) +
                         ' | '.join(str(values.get(r, {}).get(k, '')) for r in rows) + ' |')
    return lines


def filter_section(groups, lossy, stages, route, cuts):
    """Report lines: what each pass of the filter route removes from the pool sequences (pool.filter_losses)."""
    if len(stages) < 2:
        return ['', '## Filter route', '', 'The `{}` route has no passes to compare.'.format(route)]
    passes = stages[1:]
    cut = ' after cutting {} and {} bases, the kit\'s random ends'.format(*cuts) if any(cuts) else ''
    lines = ['', '## Filter route', '',
             'Pool reads after the `{}` route\'s `{}` step (summed over runs; matched exactly{}), and the share of them each later '
             'pass removes.'.format(route, stages[0], cut), '',
             '| group | sequences | after {} | '.format(stages[0]) + ' | '.join('removed: {}'.format(p) for p in passes) + ' | kept |',
             '|---' * (len(passes) + 4) + '|']
    share = lambda part, whole: '{:.2%}'.format(part / whole) if whole else ''
    for group, g in groups.items():
        lines.append('| {} | {} | {} | '.format(group, g['sequences'], g[stages[0]]) + ' | '.join(
            share(g[stages[i]] - g[stages[i + 1]], g[stages[0]]) for i in range(len(passes))) + ' | {} |'.format(share(g[stages[-1]], g[stages[0]])))
    lines += ['', '{} sequences with at least {} reads after the `{}` step lose more than {:.0%} of them{}'.format(
        len(lossy), pool.FILTER_MIN_READS, stages[0], pool.FILTER_LOSS, ':' if lossy else '.')]
    if lossy:
        lines += ['', '| pool_id | group | length | GC | after {} | kept | removed most by |'.format(stages[0]), '|---' * 7 + '|']
        for e, t, worst in lossy[:LOSSY_SHOWN]:
            seq = e['sequence']
            lines.append('| {} | {} | {} | {:.0%} | {} | {} | {} |'.format(e['pool_id'], e['group'], len(seq), (seq.count('G') + seq.count('C')) / len(seq),
                                                                       t[stages[0]], share(t[stages[-1]], t[stages[0]]), worst))
        if len(lossy) > LOSSY_SHOWN:
            lines.append('\nThe {} most affected are shown; all are in `filter_stages.tsv`.'.format(LOSSY_SHOWN))
    return lines


LOSSY_SHOWN = 20


# Human miRNAs the NEXTflex blood miRNA blockers target (#361), by accession (names change between miRBase releases:
# miR-451a is hsa-miR-451a-5p in 23.1); reported to show whether blockers were used.
BLOCKED = {'miR-451a': 'MIMAT0001631', 'miR-486-5p': 'MIMAT0002177', 'miR-92a-3p': 'MIMAT0000092'}


def blank_nan(value):
    return '' if isinstance(value, float) and math.isnan(value) else value


def md_table(header, rows):
    return (['| ' + ' | '.join(map(str, header)) + ' |', '|---' * len(header) + '|'] +
            ['| ' + ' | '.join(map(str, row)) + ' |' for row in rows])


GENOME_KEYS = ['recovered', 'precision', 'exact', 'misassigned', 'unplaced', 'near_spill', 'deviation_correlation',
               'structure_group_r2', 'structure_nuisance_r2', 'coexpression']
GENOME_CI_KEYS = ['recovered', 'precision', 'exact', 'misassigned', 'near_spill', 'deviation_correlation']


def lookalike_lines(units, looks, scores, rows, methods, point, stratum, label, rnd):
    """The report's section on the near look-alike probe samples (#550): per unit its windows, the matures they
    resemble and each method's share counted as miRNAs; by the MirGeneDB stratum of the miRNA they land on; and the
    miRNAs with the most of them, from the units whose probe samples hold look-alike reads, as lookalike_pooled (#581 review)."""
    resembled = collections.defaultdict(set)
    for row in looks:
        resembled[row['unit']].update(i for i in row['resembles'].split(',') if i)
    windows = collections.Counter(row['unit'] for row in looks)
    lines = ['', '## Near look-alikes counted as miRNAs', '',
             'Probe samples of windows of other RNA classes one substitution from a miRBase mature, or the mature with a '
             'templated extension and a short tail (#550; `P_decoy_<class>-lookalike_*`, windows in `lookalikes.tsv`): the reads '
             'a method counts on miRNAs other than the carrier, minus the control\'s, over the look-alike reads '
             '(`decoy_as_mirna_<class>-lookalike`; `lookalike_as_mirna` pools them). Every such read is false: an exact route '
             'counts none, a substitution- or tail-tolerant one counts them on the mature they resemble.', '']
    lines += md_table(['class', 'windows', 'matures resembled', 'reads'] + methods,
                      [[u, windows[u], len(resembled[u]), '{:.0f}'.format(scores['truth'][u][1])] + [rnd(scores[r][u][0]) for r in methods]
                       for u in units])
    if stratum:
        lines += ['', 'By the MirGeneDB stratum (#493) of the miRNA they land on (`lookalike_as_mirna_<stratum>`); the matures '
                  'resembled are {}.'.format(', '.join('{} {}'.format(n, s) for s, n in sorted(collections.Counter(
                      stratum(i) for u in units for i in resembled[u]).items()))), '']
        lines += md_table(['stratum'] + methods, [[s] + [rnd(point[r].get('lookalike_as_mirna_' + s, float('nan'))) for r in methods]
                                                   for s in mirgenedb.STRATA])
    every = set().union(*resembled.values()) if resembled else set()
    landed_lines = []
    for name in methods:
        total = collections.Counter()
        for u in units:
            if scores[name][u][1] > 0:   # a carrier-only probe has no look-alike reads to misassign
                total.update(scores[name][u][2])
        top = [(i, v) for i, v in sorted(total.items(), key=lambda item: (-round(item[1], 6), item[0]))[:8] if v >= 1]
        if top:
            landed_lines.append('- {}: '.format(name) + '; '.join('{} {:.0f}{}'.format(label(i), v, '' if i in every else ' (resembled by none)')
                                                                  for i, v in top))
    if landed_lines:
        lines += ['', 'The miRNAs with the most look-alike reads (control subtracted):', ''] + landed_lines
    return lines


def evaluate_synthetic_genome(args, project, bench, spec, ext_dir):
    """The genome-wide synthetic dataset (#412): genome_metrics on the collapsed common table against truth.tsv, with
    the design tables samples.tsv and mirnas.tsv written by prepare."""
    prefix = PREFIX[spec['organism']]
    mature_fa = synthetic_files(spec, ext_dir)[0]
    missing = [str(p) for p in [mature_fa] + [bench / n for n in ('truth.tsv', 'samples.tsv', 'mirnas.tsv')] if not p.is_file()]
    if missing:
        fail('missing: {}'.format(', '.join(missing)))
    mature = synthetic.read_mature(mature_fa, prefix)
    id_to_seq = {accession: seq for accession, seq in mature.values()}
    id_to_name = {accession: name for name, (accession, _) in mature.items()}
    methods = list(spec['methods'])
    gff = args.mirflowz_gff or (mirflowz_annotation(project) if 'mirflowz' in methods else None)
    pending = []  # tables written once the differential-expression checks (evaluate --de) have passed
    raw = common_table(args, project, bench, spec, ext_dir, methods, mature, gff, pending)
    common, groups = biological.collapse(raw, id_to_seq)
    truth, samples, mirnas = (read_tsv(bench / n) for n in ('truth.tsv', 'samples.tsv', 'mirnas.tsv'))
    ev = genome_metrics.Evaluation(common, truth, samples, mirnas, methods)
    label = lambda i: id_to_name.get(i) or ev.mirnas.get(i, {}).get('mature_name') or i
    rows = ['truth'] + methods
    point = {name: ev.mixed_metrics(name, ev.units, ev.pairs, ev.dev_units) for name in rows}
    probes = {name: ev.probes(name) for name in rows}
    classes = sorted({c for v in probes.values() for c in v})
    for name in rows:
        point[name]['unplaced'] = ev.unplaced_share(name) if name != 'truth' else 0.0
        point[name]['structure_group_r2'], point[name]['structure_nuisance_r2'], point[name]['coexpression'] = ev.structure(name)
        for c in classes:
            point[name]['probe_' + c] = probes[name].get(c, (float('nan'),))[0]
    keys = GENOME_KEYS + ['probe_' + c for c in classes]
    decoy_scores = {name: ev.decoys(name) for name in rows}  # decoy reads counted as miRNAs (#412 PR 2)
    every_unit = sorted({u for v in decoy_scores.values() for u in v})
    decoy_units = [u for u in every_unit if u not in decoys.LOOKALIKE_UNITS]
    look_units = [u for u in every_unit if u in decoys.LOOKALIKE_UNITS]   # near look-alikes (#550): pooled on their own
    stratum, source = mirgenedb_strata(args, groups)
    if decoy_units:
        for name in rows:
            scored = decoy_scores[name]
            reads = sum(scored[u][1] for u in decoy_units)
            point[name]['decoy_as_mirna'] = sum(scored[u][0] * scored[u][1] for u in decoy_units) / reads if reads else float('nan')
            point[name].update({'decoy_as_mirna_' + u: scored[u][0] for u in decoy_units})
        keys += ['decoy_as_mirna'] + ['decoy_as_mirna_' + u for u in decoy_units]
    overlap_scores = {name: ev.overlaps(name) for name in rows}  # fragments overlapping an embedded mature (#412 PR 2)
    overlap_classes = sorted({c for v in overlap_scores.values() for c in v})
    for name in rows:
        for c in overlap_classes:
            point[name]['overlap_on_mirna_' + c], point[name]['overlap_as_mirna_' + c] = overlap_scores[name][c][:2]
    keys += [k + c for c in overlap_classes for k in ('overlap_on_mirna_', 'overlap_as_mirna_')]
    # the catalogue also for the DE calls of a project without probe samples (--no-probes), whose mixed samples carry
    # look-alike reads too (#577 review)
    looks = read_tsv(bench / 'lookalikes.tsv') if (bench / 'lookalikes.tsv').is_file() else []
    if look_units:
        for name in rows:
            scored = decoy_scores[name]
            point[name].update({'decoy_as_mirna_' + u: scored[u][0] for u in look_units})
            point[name].update(lookalike_pooled(scored, look_units, stratum))
        keys += ['lookalike_as_mirna'] + (['lookalike_as_mirna_' + s for s in mirgenedb.STRATA] if stratum else []) + \
            ['decoy_as_mirna_' + u for u in look_units]
    iso_rows, no_isomirs = isomir_table(args, project, bench, spec, methods, mature, gff, raw, pending)
    with_isomirs = [m for m in methods if m not in no_isomirs]
    iso_tallies, iso_classes = isomirs.synthetic_tallies(truth, iso_rows, samples, with_isomirs, isomirs.representatives(id_to_seq))
    iso = isomirs.synthetic_values(iso_tallies, iso_classes)
    for name, values in iso.items():
        point[name].update(values)
    keys += isomirs.synthetic_keys(iso_classes)
    de_texts = de_results = None
    de_keys, de_lines, de_features = [], [], []
    entries, look_keys = lookalike_targets(looks, truth, samples), []
    sites_path = bench / 'edited_sites.tsv'
    # the site miRNAs the mixed samples' truth holds reads of: as for the look-alikes, exposure decides, not the routes (#579)
    edited_entries = {row['mature_id'] for row in read_tsv(sites_path) if row['mature_id'] and row['mature_id'] in ev.index
                      and ev.t[ev.index[row['mature_id']]].sum() > 0} if sites_path.is_file() else set()
    de_way = 0
    if 'de' in spec:  # the tests of the ratiometric pools (de.R) on the mixed samples (#447)
        units = de_units(spec, samples)
        sets = de_sets(spec, units)
        column = {sample: k for k, sample in enumerate(ev.mixed)}
        count = lambda row, sample, unit: float(ev.counts(row)[ev.index[unit], column[sample]])
        sizes = {(row, sample): float(ev.t[:, k].sum()) if row == 'truth' else ev.total[(row, sample)]
                 for row in rows for sample, k in column.items()}
        set_sizes = filtered_sizes(project, sets, rows, sizes)
        de_texts = {s.folder: de.input_tables(count, rows, ev.units, s.design, set_sizes[s.folder], s.model,
                                              sizes if s.arm == 'fixed' else None) for s in sets}
        de_results, de_reports = differential_expression(args, bench, sets, de_texts, rows, ev.units)
    if de_results:
        de_features = ev.de_features()
        de_way = de.direction(de_features)  # the full design's, for every bootstrap draw (#453)
        for suffix, results in de_results.items():
            for name, values in de.scores(results, de_features, rows, suffix, 'truth').items():
                point[name].update(values)
        de_keys = de.metric_keys(list(de_results), 'truth')
        numerator, denominator = de_contrast(spec, units)
        changed = sum(1 for _, d in de_features if d)
        intro = de.SYNTHETIC_INTRO.format(numerator=numerator, denominator=denominator, features=len(de_features), changed=changed,
                                          min_mean=genome_metrics.DE_MIN, min_count=de.PRESET_MIN_COUNT, fdr=de.FDR)
        if not any(m.get('de') == '1' for m in ev.mirnas.values()):  # a null scenario (#453): the design, not only the scored
            intro += (' No miRNA is designed to change here, so every call is false: the false-call rate under the generator\'s '
                      'variance alone, not the workflow\'s on real samples (for that, the null comparisons of biological datasets, #449).')
        # #550: calls on the matures near look-alikes resemble, and on the A-to-I site miRNAs, unchanged by design: false
        # by construction (also among the unchanged miRNAs of `false_calls`); without intervals, not resampled
        designed = {i for i, m in ev.mirnas.items() if m.get('de') == '1'}   # by the design table (#579)
        for kind, members, what in (('lookalike', entries, 'miRBase matures that near look-alike reads of other RNA classes resemble'),
                                    ('edited', edited_entries, 'A-to-I site miRNAs, whose edited share may differ between the groups')):
            if not members:
                continue
            for suffix, results in de_results.items():
                for name, values in de.entry_calls(results, de_features, rows, members, kind, suffix, designed).items():
                    point[name].update(values)
            look_keys += [test + '_{}_calls'.format(kind) for test in de.TESTS]
            intro += (' `<test>_{}_calls` (#550): the share of the {} {}, unchanged by design, that a test calls (also among the '
                      'unchanged miRNAs of `false_calls`).'.format(kind, len(de.entry_targets(de_features, members, designed)), what))
        de_lines = de.report_lines(de_results[''], de_features, rows, *de_reports[''][:2], intro)
        de_lines += ['', rounding_line(count, methods, ev.units, ev.mixed, 'miRNAs')]
        de_lines += de.set_lines(
            'Adjusted for the nuisance factor',
            'The same samples with the nuisance factor\'s true sample scores as a covariate of the GLM test and voom, scored as above. '
            'The exact test takes no covariates, but the filter uses the set\'s full design (#527), so it can test other miRNAs, '
            'with other TMMwsp factors, than above. In metrics.tsv the metrics carry `.adjusted`, '
            'e.g. `voom_called.adjusted`; their intervals and the differences between methods are in metrics_ci.tsv and '
            'differences.tsv, not in the uncertainty section below. The metrics against the truth are empty for the truth.',
            'set', [(s.suffix[1:], s.folder, de_reports[s.suffix][2], de_reports[s.suffix][1], de_reports[s.suffix][0])
                    for s in sets if s.suffix and s.arm is None], point, rows, 'truth')
        de_lines += de.arm_lines([(s.suffix[1:], s.folder, de_reports[s.suffix][2], de_reports[s.suffix][1], de_reports[s.suffix][0])
                                  for s in sets if s.suffix == '' or s.arm], point, rows, 'truth', preset=True)
    usage_texts, usage_keys, usage_lines, usage_table, abundance_table = None, [], [], None, None
    if 'usage' in spec['synthetic']:   # the usage step's inputs (#567) and, with --usage, the scores of its calls
        usage_texts, fields, usage_rows, truth_rows = usage_inputs(bench, methods, truth, samples)
        if getattr(args, 'usage', False):
            values, usage_table, without, shas, abundance_table, abundance_shas = usage_scores(
                project, bench, usage_texts, fields, usage_rows, truth_rows, samples, id_to_seq, truth, spec['synthetic'].get('edited'))
            for name, scored in values.items():
                point[name].update(scored)
            usage_keys = usage_step.metric_keys(usage_step.COMPOSITIONS, truth_rows)
            usage_lines = usage_step.report_lines(point, [r for r in rows if r in usage_rows], usage_step.COMPOSITIONS, usage_keys, truth_rows,
                                                  without, shas)
            usage_lines += usage_step.abundance_report_lines(point, [r for r in rows if r in usage_rows], truth_rows, abundance_shas)
            usage_keys += list(usage_step.ABUNDANCE_KEYS)
        else:
            usage_lines = ['', 'Differential isomiR usage (#567): run `snakemake -s {} -d <project>`, then `evaluate --usage`.'.format(USAGE_SMK)]
    table_keys = keys + de.metric_keys(reference='truth') + look_keys if de_results else keys  # the report's table: other sets have their section
    keys = keys + de_keys + [k + suffix for suffix in (de_results or {}) for k in look_keys]   # look-alike calls: no intervals
    keys += usage_keys   # their own section, without intervals
    rnd = lambda v: round(v, 4) if isinstance(v, float) and not math.isnan(v) else ('' if isinstance(v, float) else v)
    metric_rows = [[k] + [rnd(point[name].get(k, float('nan'))) for name in rows] for k in keys]
    per = []
    for i in ev.units:
        k = ev.index[i]
        per.append([label(i), i, rnd(float(ev.t[k].sum()))] + [rnd(float(ev.o[name][k].sum())) for name in methods])
    for path, header, table in pending + [(bench / 'per_mirna.tsv', ['mature_name', 'mature_id', 'truth'] + methods, per)]:
        write_tsv(path, header, table)
    if de_texts:
        write_de_inputs(bench, de_texts)
    for name, text in (usage_texts or {}).items():   # an unchanged input keeps its time, so usage.smk does not run again
        (bench / usage_step.FOLDER / name).parent.mkdir(parents=True, exist_ok=True)
        de.write_changed(bench / usage_step.FOLDER / name, text)
    mixed = len(ev.mixed)
    lines = ['# {}'.format(spec['name']), '',
             '{} ({}), genome-wide synthetic reads (#412): {} mixed samples in two groups, {} probe samples; {} truth miRNAs, '
             'identical sequences counted as one. `truth` is the truth counts analysed as a method: the best the design allows.'.format(
                 spec['organism'], spec['libprepkit'], mixed, len(samples) - mixed,
                 sum(1 for m in mirnas if float(m['base_per_million']) > 0)), ''] + ([
             'The probe samples were left out when the project was prepared (`prepare --no-probes`): there are no `probe_*`, decoy '
             'or overlap metrics here. The mixed samples\' reads are the ones the same seed gives with the probe samples; a route '
             'that applies a rule over the whole project (miRge3 keeps a miRNA with two exact reads in the project) can still count '
             'a rare miRNA differently without them.', ''] if no_probes(spec) else []) + [
             '## Metrics', '', 'Mixed samples (definitions in genome_metrics.py); {} miRNAs are truly DE (designed, with at least {} '
             'truth reads on average). {} `probe_*`: probe samples, recovery per read class.'.format(
                 len(ev.true_de), genome_metrics.DE_MIN,
                 'DE (`edger_*`, `edger_glm_*`, `voom_*`): the section below.' if de_results else
                 'DE: run de.smk, then `evaluate --de` (#447).' if 'de' in spec else ''), '']
    lines += md_table(['metric'] + rows, [row for row in metric_rows if row[0] in table_keys])
    extra_strata = {s: {i for i in ev.units if stratum(i) == s} for s in mirgenedb.STRATA} if stratum else None  # #493
    strata = {name: ev.strata(name, extra_strata) for name in rows}
    names = sorted({k for v in strata.values() for k in v})
    lines += ['', '## Recovery by stratum', ''] + md_table(
        ['stratum', 'miRNAs'] + rows, [[n, strata['truth'].get(n, ('', ''))[1]] + [rnd(strata[r].get(n, (float('nan'),))[0]) for r in rows]
                                       for n in names])
    if source:  # #493: the MirGeneDB strata are rows of the table above
        lines += ['', '`mirgenedb`, `star` and `mirbase_only`: the truth miRNAs by MirGeneDB stratum (#493). ' + source]
    lines += ['', '## Probe samples', '', 'Per read class: the probe miRNAs\' observed reads (control subtracted) over their truth, '
              'and reads landing on other miRNAs (`misplaced`, relative to the same truth).', ''] + md_table(
        ['class', 'miRNAs'] + ['{}: recovery / misplaced'.format(r) for r in methods],
        [[c, probes['truth'][c][2]] + ['{} / {}'.format(rnd(probes[r][c][0]), rnd(probes[r][c][1])) for r in methods] for c in classes])
    if decoy_units:
        lines += ['', '## Decoys counted as miRNAs', '',
                  'Probe samples of one class and source of other RNA (#412 PR 2; `P_decoy_*`): the reads a method counts on '
                  'miRNAs other than the carrier, minus the control\'s, over the decoy reads (`decoy_as_mirna_<class>-<source>`; '
                  '`decoy_as_mirna` pools them). Decoys never share {} nt with a miRBase hairpin, so every such read is false.'.format(
                      decoys.OVERLAP), '']
        lines += md_table(['class-source', 'decoy reads'] + methods,
                          [[u, '{:.0f}'.format(decoy_scores['truth'][u][1])] + [rnd(decoy_scores[r][u][0]) for r in methods] for u in decoy_units])
        landed_lines = []
        for name in methods:
            total = collections.Counter()
            by = collections.defaultdict(collections.Counter)
            for u in decoy_units:
                for i, v in decoy_scores[name][u][2].items():
                    total[i] += v
                    by[i][u] += v
            # ties by name, the reads rounded: summing control-subtracted floats in another order must not reorder them
            ranked = lambda counter, n: sorted(counter.items(), key=lambda item: (-round(item[1], 6), item[0]))[:n]
            top = [(i, v) for i, v in ranked(total, 5) if v >= 1]
            if top:
                landed_lines.append('- {}: '.format(name) + '; '.join('{} {:.0f} ({})'.format(
                    label(i), v, ', '.join('{} {:.0f}'.format(u, c) for u, c in ranked(by[i], 3))) for i, v in top))
        if landed_lines:
            lines += ['', 'The miRNAs with the most decoy reads (control subtracted), by class and source:', ''] + landed_lines
    if look_units:
        lines += lookalike_lines(look_units, looks, decoy_scores, rows, methods, point, stratum, label, rnd)
    embedded = [c for c in classes if c.startswith('embedded_')]
    if embedded:
        lines += ['', '## miRNAs inside other RNA classes', '',
                  'miRBase matures that lie exactly inside a molecule of another class (#412 PR 2; `P_embedded_*`, canonical reads): '
                  'recovery as in the probe samples (`probe_embedded_<class>`); 1 - recovery is the share lost to the other class.', '']
        inside = {i: m.get('inside', '') for i, m in ev.mirnas.items()}
        lines += md_table(['class', 'miRNAs'] + methods, [[c[len('embedded_'):], ', '.join(sorted(
            label(i) for i, m in ev.mirnas.items() if c in m['probe_classes'].split(',')))] + [rnd(probes[r][c][0]) for r in methods]
            for c in embedded])
        if overlap_classes:
            lines += ['', 'Fragments of their host molecules that cover at least half of an embedded mature but are no read a '
                      'miRNA could give (`P_overlap_*`; not false positives, as miRBase has the mature): the share of the fragment '
                      'reads a method counts on the mature they overlap (`overlap_on_mirna_<class>`) and on any miRNA '
                      '(`overlap_as_mirna_<class>`), control subtracted.', '']
            lines += md_table(['class', 'fragment reads'] + ['{}: on its miRNA / any'.format(r) for r in methods],
                              [[c, '{:.0f}'.format(overlap_scores['truth'][c][2])] + ['{} / {}'.format(rnd(overlap_scores[r][c][0]),
                               rnd(overlap_scores[r][c][1])) for r in methods] for c in overlap_classes])
        lines += ['', 'Their molecules: ' + '; '.join('{} ({})'.format(label(i), v) for i, v in sorted(inside.items(), key=lambda kv: label(kv[0]))
                                                       if v) + '.']
    lines += isomirs.synthetic_lines(iso, iso_classes, with_isomirs, no_isomirs)
    absent = []
    for name in methods:
        k = [(float(ev.o[name][ev.index[i]].sum()), i) for i in ev.units if float(ev.t[ev.index[i]].sum()) == 0]
        top = sorted(k, reverse=True)[:5]
        if top and top[0][0] > 0:
            absent.append('- {}: '.format(name) + ', '.join('{} ({:.0f})'.format(label(i), v) for v, i in top if v > 0))
    if absent:
        lines += ['', '## Reads on miRNAs absent from the truth (top 5, mixed samples)', ''] + absent
    lines += usage_lines
    lines += de.short_lines(metric_rows, rows, table_keys or ()) if de_lines else []

    def compute(units, pairs, dev_units, scored):
        result = {name: ev.mixed_metrics(name, units, pairs, dev_units) for name in rows}
        for name, values in isomirs.synthetic_values(iso_tallies, iso_classes, units).items():  # the isomiR table's tallies (#459)
            result[name].update(values)
        for suffix, results in (de_results or {}).items():  # the DE fits stay fixed: their scores resample the scored miRNAs
            for name, values in de.scores(results, scored, rows, suffix, 'truth', way=de_way).items():
                result[name].update(values)
        return result
    de_rng = random.Random(args.seed)  # its own generator: the other metrics' resamples are the same with and without --de
    extra, record, ci_lines = bootstrap(
        args, {name: {k: rnd(v) for k, v in point[name].items()} for name in rows}, compute,
        lambda rng: (uncertainty.resample(rng, ev.units), uncertainty.resample(rng, ev.pairs),
                     uncertainty.resample(rng, ev.dev_units), uncertainty.resample(de_rng, de_features) if de_features else []),
        rows, GENOME_CI_KEYS + isomirs.synthetic_keys(iso_classes) + de_keys,
        'the miRNAs (each with all mixed samples), the near-identical pairs and the deviation miRNAs (unplaced, structure, '
        'coexpression and probes without an interval){}'.format(
            '; the metrics of the pools\' tests resample the scored miRNAs, on the fixed fits' if de_results else ''),
        GENOME_CI_KEYS + isomirs.synthetic_keys(iso_classes) + [k for k in de_keys if k in table_keys])
    if de_lines:  # the downstream layer's own document (#527)
        extra['de.md'] = de.de_document(spec['name'], de_lines)
    if usage_table is not None:  # published with the metrics; an evaluation without --usage removes an earlier one (#567)
        extra[usage_step.SCORES] = '\t'.join(usage_step.SCORE_COLUMNS) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in usage_table)
    if abundance_table is not None:  # #697, published as the usage scores are
        extra[usage_step.ABUNDANCE_SCORES] = '\t'.join(usage_step.ABUNDANCE_SCORE_COLUMNS) + '\n' + ''.join(
            '\t'.join(map(str, r)) + '\n' for r in abundance_table)
    publish(project, bench, spec, ['metric'] + rows, metric_rows, lines + ci_lines, extra, record)
    print(bench / 'report.md')


def read_mirgenedb(args, organism):
    """`evaluate --mirgenedb` (#493), read and checked before an evaluation writes anything: (listed, the report's
    line on the source) or None; stops when the file has no miRNA row with a miRBase alias or its MirGeneDB IDs are not
    those of the dataset's organism."""
    if not args.mirgenedb:
        return None
    try:
        data = args.mirgenedb.read_bytes()
        listed, info = mirgenedb.read_gff(args.mirgenedb)
    except (OSError, ValueError) as error:
        fail('--mirgenedb: {}'.format(error))
    expected = mirgenedb.SPECIES.get(organism)
    if info['species'] != {expected}:
        fail('--mirgenedb: {} has MirGeneDB IDs of {}, not of {} ({}-)'.format(
            args.mirgenedb, ', '.join(sorted(info['species'])) or 'no species', organism, expected))
    counts = collections.Counter(listed.values())
    return listed, 'MirGeneDB {} annotation `{}` (SHA-256 `{}`): {} accessions listed, {} of them star arms.'.format(
        info['release'] or '(release not in the header)', args.mirgenedb.name, hashlib.sha256(data).hexdigest(), len(listed), counts['star'])


def mirgenedb_strata(args, groups):
    """(stratum(accession), the report's line on the source) of the --mirgenedb file read by evaluate, or (None, None)."""
    if not getattr(args, 'mirgenedb_read', None):
        return None, None
    listed, source = args.mirgenedb_read
    return mirgenedb.strata(listed, groups), source


def evaluate_biological(args, project, bench, spec, ext_dir):
    mature_fa, _ = biological_paths(spec, ext_dir)
    prefix = PREFIX[spec['organism']]
    mature = synthetic.read_mature(mature_fa, prefix)
    name_to_id = {name: accession for name, (accession, _) in mature.items()}
    id_to_name = {accession: name for name, (accession, _) in mature.items()}
    id_to_seq = {accession: seq for _, (accession, seq) in mature.items()}
    methods = list(spec['methods'])
    table = read_tsv(bench / 'samples.tsv')
    samples = [row['sample'] for row in table]
    lane_mode = any(row['lane'] != 'merged' for row in table)
    # check the temporary inputs (run with --notemp) before writing anything
    reads = {s: filtered_fastq(project, s) for s in samples}
    filt_dir = project / 'data/tmp/smallrna/filter'
    cutadapt = [s for s in samples if (filt_dir / 'cutadapt' / '{}_R1.fastq'.format(s)).is_file()]
    if cutadapt and len(cutadapt) != len(samples):
        fail('cutadapt reads for some samples only ({}); remove those of an earlier run'.format(', '.join(cutadapt)))
    stage_jsons = {s: {k: filt_dir / 'cutadapt_stages' / '{}.{}.json'.format(s, k) for k in biological.CUTADAPT_PASSES} for s in cutadapt}
    missing = [str(p) for paths in stage_jsons.values() for p in paths.values() if not p.is_file()]
    if missing:
        fail('cutadapt reports missing: {}; run `snakemake quant_all --notemp`'.format(', '.join(missing)))
    try:
        filt = {s: biological.filtering(paths) for s, paths in stage_jsons.items()}
    except ValueError as e:
        fail(str(e))
    knockout = 'knockout' in spec and not lane_mode  # by library; lane samples are not compared (#452)
    if knockout and not filt:
        fail('`knockout` scores reads per million filtered reads, from the cutadapt route\'s reports; none found')

    gff = args.mirflowz_gff or (mirflowz_annotation(project) if 'mirflowz' in methods else None)
    pending = []  # tables written once the differential-expression checks (evaluate --de) have passed
    raw = common_table(args, project, bench, spec, ext_dir, methods, mature, gff, pending)
    iso_rows, no_isomirs = isomir_table(args, project, bench, spec, methods, mature, gff, raw, pending)
    common, groups = biological.collapse(raw, id_to_seq)
    unplaced = biological.unplaced(raw, methods, samples)
    de_texts, de_lines, null_values, null_splits = None, [], {}, []
    if 'de' in spec and not lane_mode:  # the tests of the ratiometric pools (de.R) between two groups of samples (#447); not scored
        sets = de_sets(spec, de_units(spec, table))
        nulls = [s for s in sets if s.folder.startswith(de.NULL + '/')]  # null comparisons within a group (#449)
        contrasts = [s for s in sets if s not in nulls]
        features = biological_de_features(sets, methods, common)
        count, de_texts = biological_de_texts(sets, methods, common, features)
        de_results, de_reports = differential_expression(args, bench, sets, de_texts, methods, features)
        if de_results and contrasts:
            tested = [sample for sample, _, _ in contrasts[0].design]
            de_lines = de.call_lines([(s.suffix[1:], s.folder, s.samples, de_results[s.suffix], *de_reports[s.suffix][:2]) for s in contrasts],
                                     features[contrasts[0].folder], methods, *de_contrast(spec))
            de_lines += ['', rounding_line(count, methods, features[contrasts[0].folder], tested, 'miRNAs')]
        if de_results and nulls:
            null_splits = [(de_results[s.suffix], features[s.folder]) for s in nulls]
            null_values, spread, called = de.null_scores(null_splits, methods)
            group_of = {row['sample']: row['group'] for row in table}
            splits = collections.Counter(group_of[s.design[0][0]] for s in nulls)
            in_splits = sorted({sample for s in nulls for sample, _, _ in s.design})
            de_lines += de.null_lines(null_values, spread, called, methods,
                                      [(g, sum(1 for r in table if r['group'] == g), splits[g]) for g in sorted(splits)],
                                      lambda feature: id_to_name.get(feature, feature),
                                      lambda row, feature: statistics.mean(count(row, sample, feature) for sample in in_splits))
    for path, header, rows in pending:
        write_tsv(path, header, rows)
    if de_texts:
        write_de_inputs(bench, de_texts)

    flag, molecules = None, {}
    if 'other_rna' in spec:  # the miRBase entries inside molecules of other RNA classes (#415)
        molecules = other_rna_molecules(spec, ext_dir)
        representative = {}
        for accession, seq in sorted(id_to_seq.items()):
            representative.setdefault(seq, accession)  # the first sorted accession, as biological.collapse
        found = decoys.near_embedded(molecules, {a: seq for seq, a in representative.items()})
        flag, differences = collections.defaultdict(list), {}
        for cls, keys in sorted(found.items()):
            for accession, hits in keys.items():
                flag[accession].append((cls, [name for name, _ in hits]))
                differences[(accession, cls)] = min(d for _, d in hits)
        write_tsv(bench / 'other_rna.tsv', ['mature_id', 'mirna', 'class', 'molecules', 'differences'],
                  [[a, id_to_name.get(a, a), cls, ','.join(names), differences[(a, cls)]] for a in sorted(flag) for cls, names in flag[a]])
    summary = biological.method_summary(common, methods, samples, frozenset(flag) if flag is not None else None)
    for m in methods:
        summary[m]['unplaced'] = unplaced[m]['share']
    keys = ['mirna_reads', 'unplaced', 'detected', 'detected_all_samples', 'top10_share']
    other_lines = []
    if flag is not None:
        other_lines = other_rna_section(flag, iso_rows, methods, no_isomirs, summary, common, molecules, id_to_name)
        keys += OTHER_RNA_KEYS
    if null_values:  # the null comparisons' false calls (#449), with their spread over the splits in the report
        for m in methods:
            summary[m].update(null_values[m])
        keys += de.null_keys()
    with_isomirs = [m for m in methods if m not in no_isomirs]
    iso_tallies, iso_detected, iso_kinds, iso_overlap = isomirs.biological_tallies(iso_rows, with_isomirs, id_to_seq,
                                                                                   isomirs.representatives(id_to_seq))
    iso = isomirs.biological_values(iso_tallies)
    for m, count in iso_detected.items():
        iso[m]['isomirs_detected'] = count
    for m in methods:
        summary[m].update(iso.get(m, dict.fromkeys(isomirs.BIOLOGICAL_KEYS, '')))
    keys += isomirs.BIOLOGICAL_KEYS
    stratum, source = mirgenedb_strata(args, groups)
    strata_lines = []
    if stratum:  # #493
        by_accession = biological.counts_by(common)
        values = mirgenedb.biological_values(by_accession, methods, samples, stratum)
        for m in methods:
            summary[m].update(values[m])
        keys += mirgenedb.keys()
        strata_lines = mirgenedb.biological_lines(values, *mirgenedb.disputed(by_accession, methods, stratum), methods,
                                                  lambda a: id_to_name.get(a, a), source, md_table)
        if null_splits:  # the null comparisons' false calls per stratum (#449)
            nulls_by = mirgenedb.null_values(null_splits, methods, stratum)
            for m in methods:
                summary[m].update(nulls_by[m])
            keys += mirgenedb.null_keys()
            de_lines += mirgenedb.table_lines(
                '**Null comparisons by stratum**', 'The median share of a stratum\'s tested miRNAs called in the null splits (every call false), '
                'by edgeR\'s exact test and limma-voom, and the miRNAs tested (`null_tested`, median over the splits): a share of a '
                'few dozen miRNAs moves by chance.', nulls_by, mirgenedb.null_keys(), methods, md_table)
    metric_rows = [[k] + [summary[m][k] for m in methods] for k in keys]
    knockout_lines = []
    if knockout:
        expected = None
        if spec['knockout'].get('expected'):  # by the accession a method's reads count under, as biological.collapse
            representative, reasons = isomirs.representatives(id_to_seq), collections.defaultdict(set)
            listed = knockout_expected.read_list(bench / spec['knockout']['expected'])
            for accession, (_, reason, _) in listed.items():
                if accession in representative:  # a mature of another release is left out
                    reasons[representative[accession]].add(reason)
            for accession in flag or {}:
                reasons[accession].add(OTHER_CLASS)
            expected = {accession: '; '.join(sorted(r)) for accession, r in reasons.items()}
            in_release = (sum(accession in representative for accession in listed), len(listed))
        ko_rows, knockout_lines = knockout_section(bench, spec, table, common, methods, filt, id_to_name, flag, expected,
                                                   in_release if expected is not None else None)
        metric_rows += ko_rows
    pairs = biological.agreement(common, methods, samples)
    pair_keys = list(next(iter(pairs.values()), {}))
    write_tsv(bench / 'agreement.tsv', ['method_a', 'method_b'] + pair_keys,
              [[a, b] + [v.get(k, '') for k in pair_keys] for (a, b), v in pairs.items()])
    seen = {i for _, _, _, i, _ in raw}
    shown = [g for g in groups if seen & set(g)]
    lines = ['# {}'.format(spec['name']), '',
             '{} ({}), {} {}. No known composition: methods are compared with each other; agreement is not accuracy.'.format(
                 spec['organism'], spec['libprepkit'], len(samples), 'lane samples' if lane_mode else 'samples'), '',
             '## Methods', '',
             '`mirna_reads` are the reads on miRNAs with a miRBase accession; `unplaced` is the median share of a method\'s',
             'miRNA reads on names without one, which every other metric leaves out. miRNAs with the same mature sequence',
             'count as one ({} such groups among the reported miRNAs, e.g. {}).'.format(
                 len(shown), ' = '.join(id_to_name[i] for i in shown[0]) if shown else 'none'), ''] + md_table(
        ['metric'] + methods, metric_rows[:len(keys)])  # the knockout rows have their own section
    named = [(m, n, c) for m in methods for n, c in unplaced[m]['names']]
    if named:
        lines += ['', 'Most reads without an accession: ' + '; '.join(
            '{}: {}'.format(m, ', '.join('`{}` ({:.0f})'.format(n, c) for mm, n, c in named if mm == m)) for m in methods if unplaced[m]['names'])]
    lines += ['', '## Agreement between methods (medians over samples)', ''] + md_table(
        ['methods'] + [k for k in pair_keys if not abundance.is_key(k)],
        [['{} / {}'.format(a, b)] + [v.get(k, '') for k in pair_keys if not abundance.is_key(k)] for (a, b), v in pairs.items()])
    filled = [name for name in abundance.NAMES if any(v.get('median_abs_log2_ratio.' + name, '') != '' for v in pairs.values())]
    lines += ['', '`median_abs_log2_ratio` by abundance (#519): over the miRNAs both methods detect, by their mean CPM per stratum, '
              'with the miRNAs per stratum in parentheses (medians over samples). Counting noise widens the ratios in the low '
              'strata at any depth; a shallow project has few miRNAs there.', ''] + md_table(
        ['methods'] + filled, [['{} / {}'.format(a, b)] + ['{} ({})'.format(v['median_abs_log2_ratio.' + n], v['both.' + n])
                                                          if v['median_abs_log2_ratio.' + n] != '' else '' for n in filled]
                               for (a, b), v in pairs.items()]) if filled else []
    lines += isomirs.biological_lines(iso, iso_kinds, iso_overlap, with_isomirs, no_isomirs)
    lines += strata_lines
    lines += other_lines
    lines += knockout_lines

    targets = {n: acc for n, acc in BLOCKED.items() if acc in id_to_name} if spec['organism'] == 'homo_sapiens' else {}
    if targets:
        blocked = biological.blocked(common, methods, samples, targets)
        lines += ['', '## miRNAs targeted by blood miRNA blockers (median CPM)', ''] + md_table(
            ['miRNA'] + methods, [[n] + [blocked[m][n] for m in methods] for n in targets])

    if filt:
        fk = list(next(iter(filt.values())))
        lines += ['', '## Filtering (cutadapt route)', ''] + md_table(['sample'] + fk, [[s] + [filt[s][k] for k in fk] for s in filt])

    summed_cpm = collections.Counter()
    for counts in biological.counts_by(common).values():
        summed_cpm.update(biological.cpm(counts))
    top = {id_to_name[i]: id_to_seq[i] for i, _ in sorted(summed_cpm.items(), key=lambda kv: (-kv[1], kv[0]))[:20] if i in id_to_seq}
    shares = []
    for s in samples:
        counts, quality = biological.first_base(reads[s], top)
        total = sum(sum(c.values()) for c in counts.values())
        canonical = sum(c[top[n][0]] for n, c in counts.items())
        shares.append([s, total, '{:.2%}'.format(1 - canonical / total) if total else '', quality['canonical'], quality['substituted']])
    lines += ['', '## First-base substitutions in the 20 most abundant miRNAs', '',
              'Reads that match a mature miRNA from its second base on but have another first base, and the median base',
              'quality of canonical and substituted first bases (a low quality points to a sequencing error).', ''] + md_table(
        ['sample', 'reads', 'substituted', 'Q canonical', 'Q substituted'], shares)

    if lane_mode:
        lanes = collections.defaultdict(list)
        for row in table:
            lanes[row['library']].append(row['sample'])
        rep = biological.lane_replicates(common, methods, lanes)
        rk = ['dispersion_mean', 'dispersion_median', 'expected_median', 'mirna_sample_pairs', 'overdispersed', 'expected_overdispersed',
              'reads_for_cv_below_10pct']
        lines += ['', '## Lane replicates (one library in several lanes: sequencing noise only)', '',
                  'Sampling alone gives a dispersion index with mean 1, the expected median (chi-square) and the expected number',
                  'above {} by chance. All methods count the same reads, so a lane effect (e.g. a sequencing error rate that'.format(
                      biological.OVERDISPERSED),
                  'differs by lane) raises every method\'s values, most for abundant miRNAs; compare the methods with each other.',
                  '`reads_for_cv_below_10pct`: the mean reads per lane (bin) from which the median CV of CPM across lanes is below 10%.',
                  ''] + md_table(['metric'] + methods, [[k] + [rep[m][k] for m in methods] for k in rk])
        edges = biological.ABUNDANCE_BINS
        labels = {lo: '{}-{}'.format(lo, hi - 1) for lo, hi in zip(edges, edges[1:])}
        labels[edges[-1]] = '>= {}'.format(edges[-1])
        share = lambda m, lo: '{:.1%} of {}'.format(rep[m]['overdispersed_by_mean'][lo][0] / rep[m]['overdispersed_by_mean'][lo][1],
                                                    rep[m]['overdispersed_by_mean'][lo][1]) if lo in rep[m]['overdispersed_by_mean'] else ''
        lines += ['', 'Share of miRNA-sample pairs above {} by mean reads per lane:'.format(biological.OVERDISPERSED), ''] + md_table(
            ['mean reads per lane'] + methods, [[labels[lo]] + [share(m, lo) for m in methods] for lo in edges])
        listed = ['{}: {}'.format(m, id_to_name.get(i, i)) for m in methods for i in rep[m]['overdispersed_mirnas']]
        if listed:
            lines += ['', 'Most often overdispersed: ' + '; '.join(listed)]

    lines += de.short_lines(metric_rows, methods) if de_lines else []
    stats = biological.sample_stats(common, raw, methods, samples)
    # The unit is the library: the lanes of one library are technical replicates, so a drawn library brings all its
    # lanes (a merged sample is its own library). detected_all_samples has no interval: a resample repeating a sample
    # has fewer distinct samples, so it is biased up.
    lanes_of = {}
    for row in table:
        lanes_of.setdefault(row['library'], []).append(row['sample'])
    libraries = sorted(lanes_of)
    def compute(drawn):
        result = biological.summary_of(stats, methods, drawn, all_samples=False, flagged=frozenset(flag) if flag is not None else None)
        for m, values in isomirs.biological_values(iso_tallies, drawn).items():  # the isomiR table's tallies (#459)
            result[m].update(values)
        return result
    extra, record, ci_lines = bootstrap(args, summary, compute,
                                        lambda rng: ([s for lib in uncertainty.resample(rng, libraries) for s in lanes_of[lib]],), methods,
                                        [k for k in keys if k not in ('detected_all_samples', 'isomirs_detected') + tuple(de.null_keys()) +
                                         tuple(mirgenedb.keys()) + tuple(mirgenedb.null_keys()) +
                                         tuple(k for k in OTHER_RNA_KEYS if k != 'detected_unflagged')],
                                        '{} (`detected_all_samples` and `isomirs_detected` without an interval: a resample repeating a '
                                        'sample has fewer distinct samples)'.format('the libraries, each with all its lanes' if lane_mode else 'the samples'))
    if de_lines:  # the downstream layer's own document (#527)
        extra['de.md'] = de.de_document(spec['name'], de_lines)
    publish(project, bench, spec, ['metric'] + methods, metric_rows, lines + ci_lines, extra, record)
    print(bench / 'report.md')


KNOCKOUT_LISTED = 50  # surviving miRNAs shown in the report; knockout.tsv has every tested one
EXPECTED_NAMED = 10   # #478: expected miRNAs named per method in the report when tested but not surviving
OTHER_CLASS = 'inside another RNA class (#415)'  # a reason a miRNA is expected to survive a knockout
OTHER_RNA_KEYS = ['flagged_reads', 'flagged_detected', 'detected_unflagged', 'read_in_other_class']  # #415


def knockout_section(bench, spec, table, common, methods, filt, id_to_name, flag=None, expected=None, in_release=None):
    """The knockout comparison of a biological dataset (#452): its metrics.tsv rows and report lines; writes
    benchmark/knockout.tsv (every method, knockout group and tested miRNA). With `flag` (#415, {accession: [(class,
    molecules)]}), the surviving miRNAs inside molecules of other RNA classes too. With `expected` ({accession:
    reason}, #478: `knockout.expected` and the flagged miRNAs), the miRNAs expected to survive: knockout.tsv gives each one's
    reason, and each method's surviving miRNAs are split by it; `in_release`: (the list's entries in the project's miRBase
    release, its entries)."""
    declared = spec['knockout']
    control, survival = str(declared['control']), str(declared['survival'])
    units = knockout_units(spec, table)
    result = biological.knockout(common, methods, {s: filt[s]['kept'] for s, _, _ in units}, units, control)
    per, common_set = biological.survivors(result, methods, survival)
    groups = []
    for _, group, _ in units:
        if group != control and group not in groups:
            groups.append(group)
    size = collections.Counter(group for _, group, _ in units)
    rounded = lambda v, n=4: round(v, n) if v != '' else ''
    rows = [['knockout_mirna_share'] + [rounded(result[m]['share'][survival]) for m in methods],
            ['knockout_surviving'] + [len(per[m]['surviving']) for m in methods]]
    other = lambda i: ';'.join('{}:{}'.format(cls, ','.join(names[:3])) for cls, names in (flag or {}).get(i, []))
    tsv = [[m, g, i, id_to_name.get(i, i), round(c, 2), round(k, 2), round(r, 4), int(r > biological.SURVIVING)] +
           ([other(i)] if flag is not None else []) + ([expected.get(i, '') if g == survival else ''] if expected is not None else [])
           for m in methods for g in groups for i, (c, k, r) in result[m]['ratios'][g].items()]
    write_tsv(bench / 'knockout.tsv', ['method', 'group', 'mature_id', 'mirna', 'control_reads', 'knockout_reads', 'ratio', 'surviving'] +
              (['other_class'] if flag is not None else []) + (['expected'] if expected is not None else []), tsv)
    if flag is not None:
        rows.append(['knockout_surviving_flagged'] + [len(per[m]['surviving'] & set(flag)) for m in methods])
    split = biological.expected_split(result, per, methods, survival, set(expected)) if expected is not None else None
    if split:
        rows += [['knockout_surviving_expected'] + [len(split[m]['surviving_expected']) for m in methods],
                 ['knockout_surviving_unexpected'] + [len(per[m]['surviving'] - set(expected)) for m in methods]]  # whichever methods run
    within = declared.get('within')
    lines = ['', '## Knockouts (#452)', '',
             'Canonical miRNAs need DROSHA and DICER, so in those knockouts their reads should fall to near zero. The miRNA reads a',
             'method still counts there come from other RNAs it takes for miRNAs, or from miRNAs made by another pathway (e.g.',
             'mirtrons, without DROSHA): the surviving miRNAs common to every method are biology or annotation, those that differ',
             'are quantification. Reads per million filtered reads (those the cutadapt route kept), not per million miRNA reads,',
             'which the knockout changes; each knockout sample against the {} samples{}.'.format(
                 control, ' of its {}'.format(within) if within else ''), '',
             '**miRNA reads relative to {}** (first row: their miRNA reads per million filtered reads)'.format(control), ''] + md_table(
        ['group', 'samples'] + methods,
        [[control, size[control]] + [round(result[m]['control_rpm']) for m in methods]] +
        [[g, size[g]] + [rounded(result[m]['share'][g]) for m in methods] for g in groups])
    # Shares of the filtered reads: with the miRNAs gone, an RNA whose amount did not change takes a larger share
    inflation = {m: (1e6 - result[m]['control_rpm'] * result[m]['share'][survival]) / (1e6 - result[m]['control_rpm'])
                 for m in methods if result[m]['share'][survival] != '' and result[m]['control_rpm'] < 1e6}
    if inflation:
        lines += ['', 'The ratios are upper bounds: they are shares of the filtered reads, and with fewer miRNA reads the other RNAs take',
                  'a larger share, so an RNA whose amount did not change rises in {} by {:.1f}-{:.1f}x (the filtered reads not on miRNAs, knockout'.format(
                      survival, min(inflation.values()), max(inflation.values())),
                  'over controls). A miRNA kept at 25% has fallen to about {:.0%} of its amount; the routes share the denominator, so'.format(
                      0.25 / max(inflation.values())),
                  'they compare.']
    lines += ['', '**miRNAs surviving {}**: miRNAs with at least {} reads on average in the {} samples are tested; one survives'.format(
                  survival, biological.KNOCKOUT_MIN_READS, control),
              'when the knockout keeps more than {:.0%} of its reads per million filtered reads. {} survive in every method{}.'.format(
                  biological.SURVIVING, len(common_set),
                  ' ({})'.format(', '.join(sorted(id_to_name.get(i, i) for i in common_set))) if 0 < len(common_set) <= 20 else ''),
              '`only`: the surviving miRNAs no other method lists, and their reads (mean per {} sample).'.format(survival)]
    if split:
        reasons = collections.Counter(r for value in expected.values() for r in value.split('; '))
        lines += ['Expected to survive (`knockout.expected`, #478): {} miRNAs ({}); {} of the {} listed are in this miRBase release.'.format(
                      len(expected), ', '.join('{} {}'.format(n, r) for r, n in sorted(reasons.items(), key=lambda kv: (-kv[1], kv[0]))),
                      *in_release),
                  '`only` is split into the expected, those another method tests without listing them (it measures them lower) and',
                  'those no other method tests; `only_unexpected_reads`: the reads of the last two.']
    split_rows = [] if not split else [
        ['expected tested'] + [len(split[m]['tested_expected']) for m in methods],
        ['expected surviving'] + [len(split[m]['surviving_expected']) for m in methods]]
    only_rows = [] if not split else [
        ['only: expected'] + [len(split[m]['only_expected']) for m in methods],
        ['only: tested elsewhere'] + [len(split[m]['only_tested_elsewhere']) for m in methods],
        ['only: not tested elsewhere'] + [len(split[m]['only_untested_elsewhere']) for m in methods]]
    lines += [''] + md_table(
        ['metric'] + methods,
        [['tested'] + [per[m]['tested'] for m in methods], ['surviving'] + [len(per[m]['surviving']) for m in methods]] + split_rows +
        [['only'] + [len(per[m]['only']) for m in methods]] + only_rows + [['only_reads'] + [round(per[m]['only_reads'], 1) for m in methods]] +
        ([['only_unexpected_reads'] + [round(split[m]['only_unexpected_reads'], 1) for m in methods]] if split else []) +
        ([['flagged (#415)'] + [len(per[m]['surviving'] & set(flag)) for m in methods]] if flag is not None else []))
    if split:
        def missed(m):  # tested, expected, not surviving: by control reads
            ratios = result[m]['ratios'][survival]
            names = [id_to_name.get(i, i) for i in sorted(split[m]['tested_expected'] - per[m]['surviving'], key=lambda i: (-ratios[i][0], i))]
            return ', '.join(names[:EXPECTED_NAMED]) + (' and {} more'.format(len(names) - EXPECTED_NAMED) if len(names) > EXPECTED_NAMED else '')
        if any(split[m]['tested_expected'] - per[m]['surviving'] for m in methods):
            lines += ['', 'Expected miRNAs tested but not surviving, per method (most control reads first): ' + '; '.join(
                '{}: {}'.format(m, missed(m)) for m in methods if split[m]['tested_expected'] - per[m]['surviving']) + '.']
        candidates = sorted(id_to_name.get(i, i) for i in common_set - set(expected))
        if candidates and len(methods) > 1:  # methods agreeing is evidence about the miRNA, not about one method
            lines += ['', '{} of the {} miRNAs surviving in every method are not expected: candidates to check for the list (made without'
                      ' DROSHA, or from another RNA) rather than one method\'s false counts, though the methods may share a'
                      ' misassignment: {}.'.format(len(candidates), len(common_set), ', '.join(candidates))]
    if flag is not None and any(per[m]['surviving'] & set(flag) for m in methods):
        lines += ['', 'Surviving miRNAs that lie inside molecules of other RNA classes (#415), per method: ' + '; '.join(
            '{}: {}'.format(m, ', '.join(sorted(id_to_name.get(i, i) for i in per[m]['surviving'] & set(flag))))
            for m in methods if per[m]['surviving'] & set(flag)) + '.']
    listed = set().union(*(per[m]['surviving'] for m in methods))
    order = sorted(listed, key=lambda i: (-sum(i in per[m]['surviving'] for m in methods), id_to_name.get(i, i)))
    if order:
        def cell(m, i):
            ratio = result[m]['ratios'][survival].get(i, (None, None, None))[2]
            return '' if ratio is None else ('**{:.2f}**' if ratio > biological.SURVIVING else '{:.2f}').format(ratio)
        lines += ['', 'Surviving miRNAs, {} of {} by the number of methods (bold: surviving; empty: not tested); all tested miRNAs'
                  ' of every knockout are in `knockout.tsv`:'.format(min(len(order), KNOCKOUT_LISTED), len(order)), ''] + md_table(
            ['miRNA', 'methods'] + (['expected'] if split else []) + methods,
            [[id_to_name.get(i, i), sum(i in per[m]['surviving'] for m in methods)] + ([expected.get(i, '')] if split else []) +
             [cell(m, i) for m in methods] for i in order[:KNOCKOUT_LISTED]])
    return rows, lines


def mixture_de_sets(spec, design=None):
    """The DE sets of a mixture (#451): [(DeSet, numerator fraction, denominator fraction, between mixtures)] for
    mixture.contrasts, each paired by subject (`~ subject + group`) over the subjects whose series has both fractions,
    the groups named by the fraction in percent. The pure samples' contrast is the whole dataset's set (folder ''); a
    contrast between two mixtures' fractions is in `contrast/<numerator>_vs_<denominator>`. A row tests the miRNAs
    with at least biological.MIN_READS reads on average."""
    design = design or mixture.Design(spec['samples'])
    sets = []
    for numerator, denominator, between in mixture.contrasts(design):
        up, down = dict(design.at(numerator)), dict(design.at(denominator))
        subjects = sorted(set(up) & set(down))
        high, low = mixture.label(numerator), mixture.label(denominator)
        name = '{}_vs_{}'.format(high, low)
        if len(subjects) < 2:
            fail('the mixture contrast {} has {} subject(s) with both fractions; the paired design needs at least two'.format(name, len(subjects)))
        members = [(up[s], high, {'subject': s}) for s in subjects] + [(down[s], low, {'subject': s}) for s in subjects]
        sets.append((DeSet('.' + name if between else '', 'contrast/' + name if between else '', members,
                           de.model_text(high, low, (), biological.MIN_READS),
                           '{0} {1} and {0} {2} samples of {0} subjects'.format(len(subjects), high, low)), numerator, denominator, between))
    return sets


MIXTURE_DE_KEYS = ('called', 'wrong_direction', 'fc_bias', 'called_shared', 'unchanged_called')


def mixture_de_scores(results, expected, methods):
    """({method: {<test>_<metric>: value}}, {suffix: {method: (scored, share called)}}) of a mixture's contrasts between
    its mixtures' fractions (#451). `results`: {suffix: de.read_results}; `expected`: {method: {suffix: {feature:
    expected log2 fold change}}} (mixture.expected_changes), each method's own.

    A method is scored on the miRNAs it tests in a contrast whose expected change is at least mixture.MIN_EXPECTED
    (log2), all contrasts together, with de.scores: `called`, the share of those expected at least 2-fold apart that
    are significant in the expected direction; `wrong_direction`, the share of its calls against the expected
    direction; `fc_bias`, the median of sign(d) * (log2fc - d), negative when fold changes are compressed.
    `called_shared`: `called` over the miRNAs that every method expects at least 2-fold apart in the same direction in
    that contrast (an untested one is not called), so the methods are compared on the same miRNAs. `unchanged_called`:
    the share called of the miRNAs it tests with an expected change under mixture.MIN_EXPECTED, which the other metrics
    leave out; hardly any miRNA is truly unchanged between two mixtures, so it compares methods and is not a false-call
    rate. The second value gives, per contrast and method, the miRNAs scored for `called` and their share called by edgeR's GLM test."""
    strong = [{(suffix, feature): math.copysign(1, d) for suffix, changes in expected[m].items() for feature, d in changes.items()
               if abs(d) >= 1} for m in methods]
    shared = [key for key, sign in strong[0].items() if all(other.get(key) == sign for other in strong[1:])] if strong else []
    out, per_contrast = {}, collections.defaultdict(dict)
    for m in methods:
        fits = {(m, test, suffix + '|' + feature): fit for suffix in expected[m]
                for (row, test, feature), fit in results[suffix].items() if row == m}
        scored = [(suffix + '|' + feature, d) for suffix, changes in expected[m].items() for feature, d in changes.items()
                  if abs(d) >= mixture.MIN_EXPECTED and fits[(m, de.TESTS[0], suffix + '|' + feature)][1] is not None]
        values = de.scores(fits, scored, [m])[m]
        flat = [key for key in ((suffix + '|' + feature, d) for suffix, changes in expected[m].items() for feature, d in changes.items())
                if abs(key[1]) < mixture.MIN_EXPECTED and fits[(m, de.TESTS[0], key[0])][1] is not None]
        together = de.scores(fits, [(suffix + '|' + feature, expected[m][suffix][feature]) for suffix, feature in shared], [m])[m]
        out[m] = {}
        for test in de.TESTS:
            out[m].update({test + '_called': values[test + '_called'], test + '_wrong_direction': values[test + '_fdr'],
                           test + '_fc_bias': values[test + '_fc_bias'], test + '_called_shared': together[test + '_called'],
                           test + '_unchanged_called': de.share([de.significant(fits[(m, test, key)]) for key, _ in flat])})
        for suffix in expected[m]:
            strongly = [(key, d) for key, d in scored if key.startswith(suffix + '|') and abs(d) >= 1]
            called = [de.significant(fits[(m, 'edger_glm', key)]) and fits[(m, 'edger_glm', key)][0] * d > 0 for key, d in strongly]
            per_contrast[suffix][m] = (len(strongly), de.share(called))
    return out, dict(per_contrast)


def mixture_de_texts(sets, methods, common, design, features, sizes=None):
    """(count(row, sample, feature), {method: mixture.Counts}, {folder: de.input_tables}) of a mixture's DE sets on the
    `common` rows, over `features`. A method's library size is its reads on miRNAs with an accession, the total its
    proportions and so its expected changes use: with every reported read, a share of unplaced reads that differs
    between two fractions would shift the test and not the expectation. `sizes` ({(method, sample): size}) replaces
    them (the `fixed` arm of #488)."""
    by = biological.counts_by(common)
    count = lambda row, sample, feature: by.get((row, sample), {}).get(feature, 0.0)
    counts = {m: mixture.Counts({s: by.get((m, s), {}) for s in design.samples}, design.samples, features) for m in methods}
    workflow = {(m, sample): float(counts[m].total[counts[m].column[sample]]) for m in methods for sample in design.samples}
    return count, counts, {s.folder: de.input_tables(count, methods, features, s.design, workflow if sizes is None else sizes, s.model,
                                                     None if sizes is None else workflow) for s in sets}


def mixture_expected(counts, design, between, methods, offsets=None):
    """{method: {suffix: {feature: expected log2 fold change}}} of a mixture's contrasts between fractions (`between`:
    [(DeSet, numerator, denominator)]), from each method's `counts` (mixture.Counts) and the content ratios fitted on
    them (mixture.expected_changes), with `offsets` ({method: {suffix: {subject: log2 shift}}}, mixture_fixed_shift)
    added per subject when given."""
    ks = {m: mixture.Scores(counts[m], design).ks for m in methods}
    return {m: {s.suffix: mixture.expected_changes(counts[m], design, ks[m], numerator, denominator, (offsets or {}).get(m, {}).get(s.suffix))
                for s, numerator, denominator in between} for m in methods}


def mixture_between_scores(result, between, expected, methods):
    """{method: values} of a mixture's contrasts between fractions in a depth or design (`result`: {set folder:
    de.read_results}) against `expected` (mixture_expected): mixture_de_scores' metrics, and `scored`, the miRNAs a
    method tests that it expects at least 2-fold apart, over the contrasts."""
    values, per_contrast = mixture_de_scores({s.suffix: result[s.folder] for s, _, _ in between}, expected, methods)
    for m in methods:
        values[m]['scored'] = sum(per_contrast[s.suffix][m][0] for s, _, _ in between)
    return values


def mixture_fixed_shift(counts, design, between, kept, methods):
    """{method: {suffix: {subject: shift}}} of a mixture's contrasts between fractions (#488): per subject with both
    fractions, the log2 ratio, higher fraction over lower, of a method's share of miRNA reads (counts' total) among the
    sample's filtered reads (`kept`). The expected changes are on the scale of a method's miRNA reads; the `fixed` arm
    divides by filtered reads, which adds the subject's shift to its log ratios (mixture.expected_changes' offsets)."""
    out = {}
    for m in methods:
        share = lambda sample: counts[m].total[counts[m].column[sample]] / kept[sample]
        out[m] = {}
        for s, numerator, denominator in between:
            up, down = dict(design.at(numerator)), dict(design.at(denominator))
            out[m][s.suffix] = {x: math.log2(share(up[x]) / share(down[x])) for x in sorted(set(up) & set(down))
                                if share(up[x]) > 0 and share(down[x]) > 0}
    return out


DeKit = collections.namedtuple('DeKit', 'sets contrasts nulls between features texts expected title counts design library')
LIBRARY = {'biological': 'every miRNA read the route reported', 'mixture': "the route's reads on miRNAs with an accession"}


def kit_sets(spec, table):
    """The DE sets of an evaluated biological or mixture dataset (de_sets, mixture_de_sets), in their order."""
    return [s for s, *_ in mixture_de_sets(spec)] if de_kind(spec) == 'mixture' else de_sets(spec, de_units(spec, table))


def de_kit(spec, table, methods, full):
    """The DE sets of an evaluated biological or mixture dataset for `depth --de` and `imbalance` (#414, #488), from its
    unthinned common rows `full`:
    - `sets`: kit_sets(); `contrasts`: those scored against the same route's full-depth or unthinned calls (a
      biological dataset's contrast and levels of `within`, a mixture's pure samples); `nulls`: the null comparisons
      (#449); `between`: [(DeSet, numerator, denominator)], a mixture's contrasts between fractions, scored against
      `expected` (mixture_expected), each route's expected changes from its unthinned counts;
    - `features`: {set folder: features}, the evaluation's;
    - `texts(at, rows, sizes=None)`: {folder: de.input_tables} of the sets `at` ({set folder: DeSet at its new folder})
      on `rows`, with the evaluation's library sizes or `sizes` ({(method, sample): size});
    - `title(set)`: a contrast's heading."""
    title = lambda s: 'The contrast ({})'.format(s.samples) if not s.folder else '{} ({})'.format(s.folder, s.samples)
    if de_kind(spec) == 'mixture':
        design = mixture.Design(spec['samples'])
        info = mixture_de_sets(spec, design)
        features = sorted({f for counts in biological.counts_by(full).values() for f in counts})
        between = [(s, numerator, denominator) for s, numerator, denominator, inner in info if inner]
        _, counts, _ = mixture_de_texts([], methods, full, design, features)
        texts = lambda at, rows, sizes=None: mixture_de_texts(list(at.values()), methods, rows, design, features, sizes)[2]
        return DeKit([s for s, *_ in info], [s for s, _, _, inner in info if not inner], [], between, {s.folder: features for s, *_ in info},
                     texts, mixture_expected(counts, design, between, methods), lambda s: 'The pure samples ({})'.format(s.samples), counts, design,
                     LIBRARY['mixture'])
    sets = de_sets(spec, de_units(spec, table))
    features = biological_de_features(sets, methods, full)
    nulls = [s for s in sets if s.folder.startswith(de.NULL + '/')]
    texts = lambda at, rows, sizes=None: biological_de_texts(list(at.values()), methods, rows, {at[f].folder: features[f] for f in at}, sizes)[1]
    return DeKit(sets, [s for s in sets if s not in nulls], nulls, [], features, texts, {}, title, None, None, LIBRARY['biological'])


def evaluate_mixture(args, project, bench, spec, ext_dir):
    """A mixture dataset (#451): mixture.py's linearity scores of each method against its own pure samples, and, with
    `de:`, de.R on the contrasts between fractions (mixture_de_sets), scored against each method's expected changes."""
    mature_fa, _ = biological_paths(spec, ext_dir)
    mature = synthetic.read_mature(mature_fa, PREFIX[spec['organism']])
    id_to_seq = {accession: seq for _, (accession, seq) in mature.items()}
    methods = list(spec['methods'])
    first, second = (str(c) for c in spec['mixture']['components'])
    design = mixture.Design(spec['samples'])
    samples = [row['sample'] for row in read_tsv(bench / 'samples.tsv')]
    if set(samples) != set(design.samples):
        fail('benchmark/samples.tsv does not hold the declaration\'s samples; prepare the project again (a mixture has no --lanes)')
    gff = args.mirflowz_gff or (mirflowz_annotation(project) if 'mirflowz' in methods else None)
    pending = []  # tables written once the differential-expression checks (evaluate --de) have passed
    raw = common_table(args, project, bench, spec, ext_dir, methods, mature, gff, pending)
    common, groups = biological.collapse(raw, id_to_seq)
    by = biological.counts_by(common)
    features = sorted({feature for counts in by.values() for feature in counts})
    counts = {m: mixture.Counts({s: by.get((m, s), {}) for s in design.samples}, design.samples, features) for m in methods}
    scores = {m: mixture.Scores(counts[m], design) for m in methods}
    described = biological.method_summary(common, methods, samples)
    point = {m: dict(mirna_reads=described[m]['mirna_reads'], detected=described[m]['detected'], **scores[m].values()) for m in methods}
    keys = ['mirna_reads', 'detected'] + list(mixture.KEYS)
    masks = mixture.abundance_masks(scores, methods)  # #519: the linearity per abundance stratum, over the pairs every method scores
    replicates = mixture.replicate_masks(scores, methods)  # #543: replicate_error likewise, over the replicate pairs every method counts
    for m in methods:
        point[m].update(mixture.abundance_values(scores[m], masks, replicates=replicates))
    keys += mixture.abundance_keys()
    rnd = lambda v: '' if isinstance(v, float) and math.isnan(v) else v

    de_texts = de_results = None
    de_lines = []
    if 'de' in spec:
        sets = mixture_de_sets(spec, design)
        count, _, de_texts = mixture_de_texts([s for s, *_ in sets], methods, common, design, features)
        de_results, de_reports = differential_expression(args, bench, [s for s, *_ in sets], de_texts, methods, features)
    if de_results:
        between = [(s, numerator, denominator) for s, numerator, denominator, inner in sets if inner]
        expected = mixture_expected(counts, design, between, methods)
        de_point, per_contrast = mixture_de_scores(de_results, expected, methods)
        for m in methods:
            point[m].update(de_point[m])
        keys += ['{}_{}'.format(test, key) for test in de.TESTS for key in MIXTURE_DE_KEYS]
        pure = sets[0][0]
        de_lines = de.call_lines([('', pure.folder, pure.samples, de_results[''], *de_reports[''][:2])], features, methods,
                                 'pure {} ({})'.format(second, mixture.label(1.0)), 'pure {} ({})'.format(first, mixture.label(0.0)),
                                 "a method's reads on miRNAs with an accession, the total its proportions use")
        de_lines += ['', '### Between the mixtures', '',
                     'The contrasts between two fractions of {second}, the higher fraction against the lower. The GLM test and voom '
                     'pair the samples by subject (`~ subject + group`); the exact test takes no covariates and compares the two '
                     'groups as they are. A method\'s expected change of a miRNA is the mean over the subjects of '
                     'log2(prediction at one fraction / prediction at the other), from its own pure samples, which are in none of '
                     'these contrasts, and the subject\'s content ratio, one number fitted on all its mixtures. Scored over the miRNAs a method tests with an expected change of at least {least} log2, all '
                     'contrasts together: `called`, those expected at least 2-fold apart that are called in the expected '
                     'direction; `wrong_direction`, the share of its calls against it; `fc_bias`, the median of sign(d) × (log2 '
                     'fold change − d), negative when fold changes are compressed; `called_shared`, `called` over the miRNAs every '
                     'method expects at least 2-fold apart in the same direction; `unchanged_called`, the share called of the miRNAs '
                     'with a smaller expected change than that least one, which compares the methods and is not a false-call rate: '
                     'hardly any miRNA is truly unchanged between two mixtures. The metrics have no bootstrap interval.'.format(
                         second=second, least=mixture.MIN_EXPECTED), '']
        de_lines += md_table(['metric'] + methods, [['{}_{}'.format(test, key)] + [rnd(point[m]['{}_{}'.format(test, key)]) for m in methods]
                                                    for test in de.TESTS for key in MIXTURE_DE_KEYS])
        de_lines += ['', 'Per contrast, edgeR\'s GLM test: the miRNAs a method tests that it expects at least 2-fold apart, and the share '
                     'called in the expected direction.', ''] + md_table(
            ['contrast', 'samples'] + methods,
            [[s.suffix[1:].replace('_vs_', ' against '), s.samples] + ['{} / {}'.format(n, rnd(share)) for n, share in
                                                                       (per_contrast[s.suffix][m] for m in methods)] for s, _, _ in between])
        de_lines += ['', rounding_line(count, methods, features, design.samples, 'miRNAs')]
        de_lines += [''] + ['{}: design `{}` (edgeR {}, limma {}); `de/{}/results.tsv` SHA-256 `{}`.'.format(
            s.suffix[1:], de_reports[s.suffix][0].get('formula', '?'), de_reports[s.suffix][0].get('edgeR', '?'),
            de_reports[s.suffix][0].get('limma', '?'), s.folder, de_reports[s.suffix][1]) for s, _, _ in between]
    for path, header, rows in pending:
        write_tsv(path, header, rows)
    if de_texts:
        write_de_inputs(bench, de_texts)

    metric_rows = [[k] + [rnd(point[m].get(k, float('nan'))) for m in methods] for k in keys]
    percent = lambda fraction: '{}%'.format(mixture.label(fraction))
    lines = ['# {}'.format(spec['name']), '',
             '{} ({}), {} samples: total RNA of {} and {} of {} subjects, mixed per subject at {} {} (#451). No known '
             'composition: each mixture is predicted from the method\'s own counts of the subject\'s two pure samples, so the '
             'scores show how linear and consistent a method counts across samples, not whether it assigns reads to the right '
             'miRNA.'.format(spec['organism'], spec['libprepkit'], len(samples), first, second, len(design.series),
                             ', '.join(percent(f) for f in design.fractions), second), '',
             '{} technical replicate pair(s){}.'.format(len(design.replicates), '; outside the series (e.g. a pool of several '
                                                        'subjects): ' + ', '.join(design.unused) if design.unused else ''), '',
             '## Linearity', '',
             'A mixture\'s share of miRNA reads from {second} is w = f k / (f k + 1 − f) for its fraction f, with a content ratio k '
             'per method and subject (the miRNA reads per unit of RNA of {second} over {first}, as the method counts them, fitted '
             'on the subject\'s mixtures; `content_ratio`: the median over the subjects; `content_ratio_spread`: the median '
             '|log2| deviation of the subjects from it). Over the miRNA-sample pairs '
             'with at least {reads} predicted reads: `linearity_error`, the median |log2(observed / predicted)|; `within_1_5fold`, '
             'the share within 1.5-fold. `monotonic`: of the tissue-specific miRNAs (at least {specific:g}-fold apart between the pure '
             'samples), the share of subject series that never move against the trend. `replicate_error`: the median |log2 ratio| '
             'between technical replicates, the error two libraries of one RNA have, so the floor for `linearity_error`.'.format(
                 first=first, second=second, reads=mixture.MIN_READS, specific=2 ** mixture.SPECIFIC), ''] + md_table(
        ['metric'] + methods, [row for row in metric_rows if row[0] in ('mirna_reads', 'detected') + mixture.KEYS])
    lines += ['', 'Per subject, `linearity_error` / content ratio (an outlying subject points to its samples, not to a method):', ''] + md_table(
        ['subject'] + methods, [[subject] + ['{} / {}'.format(rnd(scores[m].values(subjects=[subject])['linearity_error']),
                                                              round(scores[m].ks[subject], 4) if subject in scores[m].ks else '')
                                             for m in methods] for subject in sorted(design.series)])
    by_reads = {m: scores[m].by_abundance() for m in methods}
    lines += ['', '`linearity_error` by predicted reads (pairs / error):', ''] + md_table(
        ['predicted reads'] + methods, [[by_reads[methods[0]][i][0]] + ['{} / {}'.format(by_reads[m][i][1], rnd(by_reads[m][i][2]))
                                                                         for m in methods] for i in range(len(mixture.BINS))])
    lines += ['', '## By abundance (#519)', '',
              '`linearity_error` and `within_1_5fold` per abundance stratum: the miRNA-sample pairs every method scores, by the '
              'methods\' mean predicted reads per million (`{}`), so each method is scored over the same pairs (`pairs`). The '
              'table by predicted reads above has each method\'s own pairs. Counting noise dominates the low strata; a project '
              'at about 1M reads per sample has no scored pair below about 10 per million. `replicate_error` per stratum (#543) '
              'is over the miRNA-replicate pairs every method counts with at least {} reads on average, by the methods\' mean '
              'reads per million in the pair (`replicate_pairs`); the overall `replicate_error` is over each method\'s own '
              'miRNAs, so a method that detects more miRNAs adds low-count ones and its value rises without noisier '
              'counting.'.format('`, `'.join(abundance.NAMES), mixture.MIN_READS), ''] + md_table(
        ['metric'] + methods, [row for row in metric_rows if row[0] in
                               abundance.filled(abundance.keys(mixture.ABUNDANCE_KEYS, mixture.ABUNDANCE_COUNT), mixture.ABUNDANCE_COUNT, point) +
                               abundance.filled(abundance.keys(mixture.REPLICATE_KEYS, mixture.REPLICATE_COUNT), mixture.REPLICATE_COUNT, point)])
    stratum, source = mirgenedb_strata(args, groups)
    if stratum:  # #493: the linearity per MirGeneDB stratum
        strata_values = mirgenedb.mixture_values(scores, counts, methods, stratum)
        for m in methods:
            point[m].update(strata_values[m])
        keys += mirgenedb.mixture_keys()
        metric_rows += [[k] + [rnd(point[m].get(k, float('nan'))) for m in methods] for k in mirgenedb.mixture_keys()]
        lines += mirgenedb.table_lines('## MirGeneDB strata (#493)', '`linearity_error` and `within_1_5fold` over the miRNAs of each '
                                       'MirGeneDB stratum: `mirgenedb` (listed), `star` (listed as a star arm), `mirbase_only`; `scored`, '
                                       'the miRNAs with a scored pair. The strata differ in abundance: the error falls steeply with the '
                                       'predicted reads (the table by predicted reads above) and miRBase-only miRNAs are mostly low-count, '
                                       'so compare a stratum\'s error with the error at its abundance. ' + source,
                                       strata_values, mirgenedb.mixture_keys(), methods, md_table)
    lines += de.short_lines(metric_rows, methods) if de_lines else []
    index = list(range(len(features)))
    subjects = sorted(design.series)
    extra, record, ci_lines = bootstrap(
        args, {m: {k: rnd(v) for k, v in point[m].items()} for m in methods},
        lambda drawn, people: {m: {**scores[m].values(drawn, people), **mixture.abundance_values(scores[m], masks, drawn, people, replicates)}
                               for m in methods},
        lambda rng: (uncertainty.resample(rng, index), uncertainty.resample(rng, subjects)), methods,
        list(mixture.SCORE_KEYS) + abundance.keys(mixture.ABUNDANCE_KEYS) + abundance.keys(mixture.REPLICATE_KEYS),
        'the miRNAs and the subjects, on the fitted content ratios (`replicate_error` resamples the miRNAs only; the '
        'differential-expression metrics have no interval)')
    if de_lines:  # the downstream layer's own document (#527)
        extra['de.md'] = de.de_document(spec['name'], de_lines)
    publish(project, bench, spec, ['metric'] + methods, metric_rows, lines + ci_lines, extra, record)
    print(bench / 'report.md')


def depth_de(args, out, spec, table, methods, tables, usable):
    """Differential expression by depth (#414) of a biological or mixture dataset that declares `de:`: every DE set of
    its evaluation (de_kit) on each depth's thinned `tables` (depth.thinned, the draw of the detection metrics) and on
    the full depth, over the full depth's features. The sets go to <out>/de/<depth>/<set>/ (depth.de_folder), listed in
    <out>/de/levels.tsv for de.smk. Without --de it writes their inputs and returns (depth.md's lines on running de.smk,
    None); with --de it checks de.smk's results like evaluate --de and returns (depth.md's section, depth_de.tsv's
    rows), writing nothing itself. Depths are scored one at a time against the full depth's results (a mixture's
    contrasts between fractions against the expected changes, #488), so only those are kept."""
    kit = de_kit(spec, table, methods, tables[depth_series.FULL][0])
    root = out / 'de'
    scores, null_points, between_points, full_results, versions = {s.folder: [] for s in kit.contrasts}, [], [], None, ''
    folders = []
    if not args.de:
        for name in ('depth_de.tsv',) + depth_series.DE_PLOT_FILES:  # scores and plots of an earlier draw, before any input changes
            (out / name).unlink(missing_ok=True)
    for depth in [depth_series.FULL] + usable:  # the full depth first: the other depths are scored against it
        at = {s.folder: s._replace(suffix=depth_series.de_folder(depth, s.folder), folder=depth_series.de_folder(depth, s.folder))
              for s in kit.sets}
        texts = kit.texts(at, tables[depth][0])
        folders += list(texts)
        if not args.de:
            for folder, inputs in texts.items():
                de.write_inputs(root / folder / 'input', inputs)
            continue
        found, reports = differential_expression(args, None, list(at.values()), texts, methods,
                                                 {at[f].folder: kit.features[f] for f in at}, root=root, command='depth')
        result = {f: found[at[f].suffix] for f in at}
        if depth == depth_series.FULL:
            full_results = {s.folder: result[s.folder] for s in kit.contrasts}
            record = reports[at[kit.sets[0].folder].suffix][0]
            versions = 'edgeR {}, limma {}; {}. Results in `de/<depth>/<set>/results.tsv`.'.format(
                record.get('edgeR', '?'), record.get('limma', '?'), record.get('R', '?'))
        for s in kit.contrasts:
            reference = None if depth == depth_series.FULL else full_results[s.folder]
            scores[s.folder].append((depth, depth_series.de_scores(result[s.folder], reference, kit.features[s.folder], methods)))
        if kit.nulls:
            null_points.append((depth, de.null_scores([(result[s.folder], kit.features[s.folder]) for s in kit.nulls], methods)[0]))
        if kit.between:
            between_points.append((depth, mixture_between_scores(result, kit.between, kit.expected, methods)))
    if not args.de:
        de.write_changed(root / de.LEVELS, de.levels_text([folder.split('/') for folder in folders]))
        return ['', 'Differential expression by depth (#414): the inputs of {} DE sets at each of {} depths are in `de/`. Run '
                'de.smk on them (`snakemake -s <repo>/smallrna/benchmark/de.smk -d {} --config de=de --use-apptainer`), then '
                '`benchmark.py depth --de` with the same depths and seed.'.format(len(kit.sets), len(usable) + 1, out)], None
    order = lambda points: sorted(points, key=lambda point: math.inf if point[0] == depth_series.FULL else point[0])
    titled = [(depth_series.de_set_name(s.folder), kit.title(s), order(scores[s.folder])) for s in kit.contrasts]
    null_points, between_points = order(null_points), order(between_points)
    return (depth_series.de_lines(titled, null_points, methods, versions, md_table, between_points, kit.library),
            depth_series.de_tables(titled, null_points, methods, between_points))


def evaluated_filtering(project, bench, samples, why):
    """{sample: biological.filtering()} of an evaluated project's samples, from the cutadapt route's reports (kept with
    --notemp), checked to be those of the evaluated run: their reads sum to the evaluation's `reads_processed`. `why`
    says what needs them, in the message when they are missing."""
    stages = project / 'data/tmp/smallrna/filter/cutadapt_stages'
    reports = {s: {k: stages / '{}.{}.json'.format(s, k) for k in biological.CUTADAPT_PASSES} for s in samples}
    missing = [str(p) for paths in reports.values() for p in paths.values() if not p.is_file()]
    if missing:
        fail('cutadapt reports missing ({}): {}; run `snakemake quant_all --notemp`'.format(', '.join(missing[:3]), why))
    try:
        filtering = {s: biological.filtering(paths) for s, paths in reports.items()}
        recorded = evaluation.read_evaluation(bench)[1].get('reads_processed')
    except ValueError as error:
        fail(str(error))
    total = sum(f['reads_in'] for f in filtering.values())
    if recorded is not None and recorded != total:  # the count tables are the evaluated run's
        fail('the cutadapt reports give {:,} reads, the evaluation recorded {:,}: the filtering changed since; evaluate again'.format(
            total, recorded))
    return filtering


def evaluated_common(bench, spec, id_to_seq):
    """(the evaluation's common-table rows with identical sequences as one accession, biological.collapse; the declared
    methods that have rows)."""
    raw = [(r['method'], r['sample'], r['mature_name'], r['mature_id'], float(r['count'])) for r in read_tsv(bench / 'common.tsv')]
    common, _ = biological.collapse(raw, id_to_seq)
    return common, [m for m in spec['methods'] if any(row[0] == m for row in common)]


def depth(args):
    """`depth` (#409): the sequencing-depth series of an evaluated biological project (depth.py), from its common and
    isomiR tables and each sample's sequenced reads (the cutadapt route's reports), written to --output (default
    benchmark/depth/ in the project): depth.tsv, depth_agreement.tsv, depth.md and, with --plot, depth.png and
    depth_strata.png. A dataset
    that declares `de:` also gets differential expression by depth (#414, depth_de): the inputs of de.smk in de/, and
    with --de depth_de.tsv and its section of depth.md (with --plot, depth_de.png and, with null comparisons,
    depth_de_null.png)."""
    project = Path(args.project)
    bench = project / 'benchmark'
    spec = load_dataset(bench / 'dataset.yaml')
    if spec['kind'] not in ('biological', 'mixture'):
        fail('depth is for biological and mixture datasets, got a {} dataset'.format(spec['kind']))
    if args.de and 'de' not in spec:
        fail('--de: {} declares no `de:`, so there is no differential expression by depth'.format(spec['name']))
    table = read_tsv(bench / 'samples.tsv')
    if any(row['lane'] != 'merged' for row in table):
        fail('depth works on merged samples; this project has a sample per lane (prepare --lanes)')
    if not (bench / 'common.tsv').is_file():
        fail('{} missing: run `benchmark.py evaluate --project {}` first'.format(bench / 'common.tsv', project))
    if args.plot:
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            fail('--plot needs matplotlib')
    try:
        depths = depth_series.parse_depths(args.depths)
    except ValueError as error:
        fail(str(error))
    config = yaml.safe_load((project / 'config.yaml').read_text())
    mature_fa, _ = biological_paths(spec, Path(config['ext_dir']))
    id_to_seq = {accession: seq for _, (accession, seq) in synthetic.read_mature(mature_fa, PREFIX[spec['organism']]).items()}
    samples = [row['sample'] for row in table]
    groups = collections.defaultdict(list)
    for row in table:
        groups[row['group']].append(row['sample'])
    filtering = evaluated_filtering(project, bench, samples, 'the depth axis is the reads each sample sequenced')
    reads_in = {s: f['reads_in'] for s, f in filtering.items()}
    out = Path(args.output) if args.output else bench / 'depth'
    if 'de' in spec and (out / 'de').resolve() == (bench / 'de').resolve():
        fail('--output {}: its de/ would be the evaluation\'s benchmark/de; choose another folder (default benchmark/depth/)'.format(out))
    if args.de:  # before the thinning: every set at every depth needs de.smk's results
        sets = kit_sets(spec, table)
        missing = [str(Path(folder) / name) for depth in [depth_series.FULL] + depth_series.usable_depths(depths, samples, reads_in)
                   for folder in (depth_series.de_folder(depth, s.folder) for s in sets) for name in ('results.tsv', 'record.tsv')
                   if not (out / 'de' / folder / name).is_file()]
        if missing:
            fail('no {}{} in {}: run `benchmark.py depth` without --de (the same depths and seed), then `snakemake -s {} -d {} --config '
                 'de=de --use-apptainer`, then depth --de'.format(' or '.join(missing[:3]), ' ...' if len(missing) > 3 else '', out / 'de',
                                                                 Path(__file__).resolve().with_name('de.smk'), out))
    common, methods = evaluated_common(bench, spec, id_to_seq)
    isomir_rows = None
    if (bench / 'isomirs.tsv').is_file():
        isomir_rows = [tuple(r[k] for k in adapters.ISOMIR_COLUMNS[:-1]) + (float(r['count']),) for r in read_tsv(bench / 'isomirs.tsv')]
    tables, usable = depth_series.thinned(common, samples, reads_in, depths, args.seed, isomir_rows)
    skipped = [d for d in depths if d not in usable]
    library = {s: f['kept'] for s, f in filtering.items()} if args.per_million == 'filtered' else None
    at = depth_series.library_at(library, reads_in, usable) if library else None
    points = depth_series.series_points(tables, usable, methods, samples, groups, isomir_rows, args.cpm, at)
    full = round(statistics.median(reads_in.values()))
    steps = depth_series.gains(points, methods, full)
    sizes = depth_series.strata_sizes(depth_series.full_strata(tables, methods, samples, args.cpm, at)[1], methods, samples, args.cpm)
    equal = len(set(reads_in.values())) == 1  # the full depth is a common measurement only then
    reached = {key: depth_series.saturation(points, methods, full, key=key, equal=equal) for key in depth_series.SATURATION_KEYS}
    rising = {key: depth_series.rise(points, methods, full, key=key) for key in depth_series.SATURATION_KEYS}
    if args.classes:  # before anything is written, so a failure leaves the outputs of the last run as they were
        class_points, class_reached, class_rising = depth_classes(args, project, spec, samples, reads_in, usable, full, equal)
    de_lines, de_rows = depth_de(args, out, spec, table, methods, tables, usable) if 'de' in spec else ([], None)
    out.mkdir(parents=True, exist_ok=True)
    rows, pairs = depth_series.tables(points, methods)
    write_tsv(out / 'depth.tsv', ['method', 'depth', 'metric', 'value'], rows + depth_series.gain_rows(steps, methods))
    write_tsv(out / 'depth_agreement.tsv', ['method_a', 'method_b', 'depth', 'metric', 'value'], pairs)
    if de_rows is not None:
        write_tsv(out / 'depth_de.tsv', ['method', 'depth', 'set', 'metric', 'value'], de_rows)
    lines = depth_series.report(spec['name'], points, methods, skipped, reached, rising, reads_in, args.seed, md_table, args.cpm,
                                steps, sizes, library) + de_lines
    if args.classes:
        write_tsv(out / 'depth_classes.tsv', ['class', 'depth', 'metric', 'value'], depth_series.class_rows(class_points))
        lines += depth_series.class_lines(class_points, class_reached, class_rising, args.seed, md_table, args.cpm)
    (out / 'depth.md').write_text('\n'.join(lines) + '\n')
    if args.plot:
        depth_series.plot(points, methods, full, out / 'depth.png', args.cpm, steps)
        depth_series.strata_plot(points, methods, full, out / 'depth_strata.png', args.cpm)
        if de_rows is not None:
            written = depth_series.de_plot(de_rows, methods, full, out / 'depth_de.png', out / 'depth_de_null.png')
            for name in depth_series.DE_PLOT_FILES:  # a figure this draw has no data for must not stay from an earlier one
                if out / name not in written:
                    (out / name).unlink(missing_ok=True)
        if args.classes:
            depth_series.class_plot(class_points, full, out / 'depth_classes.png', cpm=args.cpm)
    print(out / 'depth.md')


def class_depth_sample(job):
    """(sample, depth.class_thinning()) of one sample's UNITAS read sequences: a worker of `depth --classes`; ValueError
    for a file that is no UNITAS matrix."""
    quant, sample, reads_in, depths, seed = job
    return sample, depth_series.class_thinning(classes.unitas_sequences(quant, sample), reads_in, depths, seed)


def depth_classes(args, project, spec, samples, reads_in, usable, full, equal):
    """`depth --classes` (#409): the other RNA classes by depth from UNITAS's read sequences (depth.class_thinning, one
    generator per sample seeded with [seed, the sample's index]), read --jobs samples at a time: (depth.class_points(),
    {class: saturation}, {class: rise per doubling})."""
    if 'unitas' not in spec['methods']:
        fail('--classes reads UNITAS\'s read sequences; {} does not run UNITAS'.format(spec['name']))
    quant = project / 'data/tmp/smallrna/quant'
    missing = [s for s in samples if not (quant / 'unitas/unitas' / s / 'unitas.full_annotation_matrix.txt').is_file()]
    if missing:
        fail('--classes: no UNITAS full annotation matrix for {} under {}'.format(', '.join(missing[:3]), quant / 'unitas/unitas'))
    jobs = [(str(quant), s, reads_in[s], usable, [args.seed, i]) for i, s in enumerate(samples)]
    try:
        if args.jobs > 1:
            import multiprocessing
            with multiprocessing.Pool(min(args.jobs, len(jobs))) as workers:
                per_sample = dict(workers.map(class_depth_sample, jobs, chunksize=1))
        else:
            per_sample = dict(map(class_depth_sample, jobs))
    except ValueError as error:
        fail('--classes: {}'.format(error))
    empty = [s for s in samples if not per_sample[s][depth_series.FULL]]
    if empty:
        fail('--classes: no reads in the UNITAS full annotation matrix of {}'.format(', '.join(empty[:3])))
    points = depth_series.class_points(per_sample, usable, samples, args.cpm)
    names = [c for c in points[-1][1] if c != depth_series.UNASSIGNED]
    triples = [(depth, values, None) for depth, values in points]
    reached = {key: depth_series.saturation(triples, names, full, key=key, equal=equal) for key in depth_series.CLASS_SATURATION_KEYS}
    rising = {key: depth_series.rise(triples, names, full, key=key) for key in depth_series.CLASS_SATURATION_KEYS}
    return points, reached, rising


def imbalance(args):
    """`imbalance` (#488): differential expression under controlled depth imbalance (imbalance.py) of an evaluated
    biological project that declares `de:`, written to --output (default benchmark/imbalance/ in the project). Without
    --de it writes every DE set under every design and arm to de/<scenario>_<arm>/<set>/ for de.smk (`--config de=de`)
    and imbalance.md saying so; with --de it checks de.smk's results like evaluate --de and writes imbalance.tsv and
    imbalance.md. Each scenario and arm is scored on its own, against the same arm's unthinned fits, so only the
    results of one are held at a time."""
    project = Path(args.project)
    bench = project / 'benchmark'
    spec = load_dataset(bench / 'dataset.yaml')
    if spec['kind'] not in ('biological', 'mixture'):
        fail('imbalance is for biological and mixture datasets, got a {} dataset'.format(spec['kind']))
    if 'de' not in spec:
        fail('{} declares no `de:`: imbalance tests the DE sets of an evaluation'.format(spec['name']))
    table = read_tsv(bench / 'samples.tsv')
    if any(row['lane'] != 'merged' for row in table):
        fail('imbalance works on merged samples; this project has a sample per lane (prepare --lanes)')
    if not (bench / 'common.tsv').is_file():
        fail('{} missing: run `benchmark.py evaluate --project {}` first'.format(bench / 'common.tsv', project))
    try:
        ratios = imbalance_series.parse_ratios(args.ratios)
        arms = imbalance_series.parse_arms(args.arms)
    except ValueError as error:
        fail(str(error))
    out = Path(args.output) if args.output else bench / 'imbalance'
    if (out / 'de').resolve() == (bench / 'de').resolve():
        fail('--output {}: its de/ would be the evaluation\'s benchmark/de; choose another folder (default benchmark/imbalance/)'.format(out))
    samples = [row['sample'] for row in table]
    kept = {s: float(f['kept']) for s, f in evaluated_filtering(project, bench, samples, 'the `fixed` arm takes each sample\'s '
                                                                 'filtered reads').items()}
    sets = kit_sets(spec, table)
    scenarios = imbalance_series.scenarios(ratios)
    root = out / 'de'
    if args.de:  # before the thinning: every set in every scenario and arm needs de.smk's results
        listed = {tuple(line.split('\t')) for line in (root / de.LEVELS).read_text().splitlines()[1:]} if (root / de.LEVELS).is_file() else set()
        unlisted = [imbalance_series.folder(scenario, arm, s.folder) for scenario, _, _ in scenarios for arm in arms for s in sets
                    if tuple(imbalance_series.folder(scenario, arm, s.folder).split('/')) not in listed]
        if unlisted:  # fits left from an earlier preparation with other ratios or arms (#530 review)
            fail('{} not in {}: prepare with the same --ratios and --arms (`benchmark.py imbalance` without --de) and run de.smk '
                 'before --de'.format(', '.join(unlisted[:3]) + (' ...' if len(unlisted) > 3 else ''), root / de.LEVELS))
        missing = [str(Path(folder) / name) for scenario, _, _ in scenarios for arm in arms for s in sets
                   for folder in [imbalance_series.folder(scenario, arm, s.folder)] for name in ('results.tsv', 'record.tsv')
                   if not (root / folder / name).is_file()]
        if missing:
            fail('no {}{} in {}: run `benchmark.py imbalance` without --de (the same ratios, arms and seed), then `snakemake -s {} -d {} '
                 '--config de=de --use-apptainer`, then imbalance --de'.format(' or '.join(missing[:3]), ' ...' if len(missing) > 3 else '',
                                                                            root, Path(__file__).resolve().with_name('de.smk'), out))
    config = yaml.safe_load((project / 'config.yaml').read_text())
    mature_fa, _ = biological_paths(spec, Path(config['ext_dir']))
    id_to_seq = {accession: seq for _, (accession, seq) in synthetic.read_mature(mature_fa, PREFIX[spec['organism']]).items()}
    common, methods = evaluated_common(bench, spec, id_to_seq)
    kit = de_kit(spec, table, methods, common)
    by_sample = collections.defaultdict(list)
    for row in common:
        by_sample[row[1]].append(row)

    def scenario_texts(scenario, design, ratio, arms):
        """({folder: input texts}, {(set folder, arm): the set's DeSet there}) of every set in a scenario and `arms`; one
        draw per set and scenario, the same in every arm."""
        texts, at = {}, {}
        for s in sets:
            members = [(sample, group) for sample, group, _ in s.design]
            rng = imbalance_series.generator(args.seed, scenario, s.folder)
            fraction = imbalance_series.fractions(design, ratio, members, imbalance_series.denominator(s.model), rng)
            rows = [row for sample, _ in members for row in by_sample[sample]]
            if design is not None:  # the samples kept whole stay as they are, unrounded, as in `none`
                rows = [row for row in rows if fraction[row[1]] == 1] + depth_series.thin([row for row in rows if fraction[row[1]] < 1], fraction, rng)
            for arm in arms:
                folder = imbalance_series.folder(scenario, arm, s.folder)
                at[(s.folder, arm)] = s._replace(suffix=folder, folder=folder,
                                                 model=de.with_normalisation(s.model, arm if arm in de.NORMALISATIONS else None))
                sizes = {(m, sample): kept[sample] * fraction[sample] for m in methods for sample, _ in members} if arm == 'fixed' else None
                texts.update(kit.texts({s.folder: at[(s.folder, arm)]}, rows, sizes))
        return texts, at

    realised = []  # (design, set folder, median filtered reads times fraction of the first group, of the second)
    for scenario, design, ratio in scenarios:
        for s in sets:
            members, second = [(sample, group) for sample, group, _ in s.design], imbalance_series.denominator(s.model)
            fraction = imbalance_series.fractions(design, ratio, members, second, imbalance_series.generator(args.seed, scenario, s.folder))
            reads = [statistics.median(kept[x] * fraction[x] for x, group in members if (group == second) == is_second) for is_second in (False, True)]
            realised.append((scenario, s.folder, *reads))
    header = imbalance_series.lines(spec['name'], [], [], methods, ratios, args.seed, '', md_table, library=kit.library, arms=arms)[:3] + \
        imbalance_series.realised_lines(realised, md_table)
    if not args.de:
        for name in (*imbalance_series.FILES, 'imbalance.md'):  # scores of an earlier draw, if any, before any input changes
            (out / name).unlink(missing_ok=True)
        folders = []
        for scenario, design, ratio in scenarios:
            texts, _ = scenario_texts(scenario, design, ratio, arms)
            for folder, inputs in texts.items():
                de.write_inputs(root / folder / 'input', inputs)
            folders += list(texts)
        de.write_changed(root / de.LEVELS, de.levels_text([folder.split('/') for folder in folders]))
        write_tsv(out / 'imbalance_depths.tsv', ['design', 'set', 'first', 'second', 'ratio'], imbalance_series.realised_rows(realised))
        header += ['', 'The inputs of {} DE sets in {} designs and {} arms are in `de/`. Run de.smk on them (`snakemake -s '
                   '<repo>/smallrna/benchmark/de.smk -d {} --config de=de --use-apptainer`), then `benchmark.py imbalance --de` with the '
                   'same ratios, arms and seed.'.format(len(sets), len(scenarios), len(arms), out)]
        (out / 'imbalance.md').write_text('\n'.join(header) + '\n')
        print(out / 'imbalance.md')
        return
    contrasts, nulls, features = kit.contrasts, kit.nulls, kit.features
    evaluated = hashlib.sha256((bench / 'evaluation.json').read_bytes()).hexdigest()  # the evaluation these counts are from
    points, null_points, between_points, versions = {s.folder: [] for s in contrasts}, [], [], ''
    fixed_shift = mixture_fixed_shift(kit.counts, kit.design, kit.between, kept, methods) if kit.between else {}
    expected = {'fixed': mixture_expected(kit.counts, kit.design, kit.between, methods, fixed_shift)} if kit.between else {}
    for arm in arms:
        reference = None
        for scenario, design, ratio in scenarios:  # `none` first: the others are scored against it
            texts, at = scenario_texts(scenario, design, ratio, [arm])
            found, reports = differential_expression(args, None, list(at.values()), texts, methods,
                                                     {at[(s.folder, arm)].folder: features[s.folder] for s in sets}, root=root, command='imbalance')
            result = {s.folder: found[at[(s.folder, arm)].suffix] for s in sets}
            if not versions:
                record = reports[at[(sets[0].folder, arm)].suffix][0]
                versions = 'edgeR {}, limma {}; {}. Results in `de/<design>_<arm>/<set>/results.tsv`.'.format(
                    record.get('edgeR', '?'), record.get('limma', '?'), record.get('R', '?'))
            if scenario == imbalance_series.NONE:
                reference = {s.folder: result[s.folder] for s in contrasts}
            for s in contrasts:
                values = depth_series.de_scores(result[s.folder], None if scenario == imbalance_series.NONE else reference[s.folder],
                                                features[s.folder], methods)
                if scenario != imbalance_series.NONE:
                    for m, shift in imbalance_series.shifts(result[s.folder], reference[s.folder], features[s.folder], methods).items():
                        values[m].update(shift)
                points[s.folder].append((scenario, arm, values))
            if nulls:
                splits = [(result[s.folder], features[s.folder]) for s in nulls]
                values = de.null_scores(splits, methods)[0]
                for m, offset in imbalance_series.null_offsets(splits, methods).items():
                    values[m].update(offset)
                null_points.append((scenario, arm, values))
            if kit.between:  # a mixture's contrasts between fractions, against the expected changes (#488)
                between_points.append((scenario, arm, mixture_between_scores(result, kit.between, expected.get(arm, kit.expected), methods)))
    order = {(scenario, arm): i for i, (scenario, arm) in enumerate((sc[0], a) for sc in scenarios for a in arms)}
    ordered = lambda items: sorted(items, key=lambda item: order[(item[0], item[1])])
    titled = [(depth_series.de_set_name(s.folder), kit.title(s), ordered(points[s.folder])) for s in contrasts]
    null_points, between_points = ordered(null_points), ordered(between_points)
    out.mkdir(parents=True, exist_ok=True)
    # imbalance.tsv, then imbalance.json binding it to the evaluation and the analysis (#532 review), each replaced whole
    scores = '\t'.join(['method', 'design', 'arm', 'set', 'metric', 'value']) + '\n' + ''.join(
        '\t'.join(str(v) for v in row) + '\n' for row in imbalance_series.rows(titled, null_points, methods, between_points))
    (out / 'imbalance.json').unlink(missing_ok=True)
    replace_text(out / 'imbalance.tsv', scores)
    replace_text(out / 'imbalance.json', json.dumps({
        'evaluation.json': evaluated, 'imbalance.tsv': hashlib.sha256(scores.encode()).hexdigest(), 'routes': methods,
        'analysis': 'preset' if all('\nfilter\tfilterByExpr' in s.model for s in sets) else 'other'}, sort_keys=True) + '\n')
    write_tsv(out / 'imbalance_depths.tsv', ['design', 'set', 'first', 'second', 'ratio'], imbalance_series.realised_rows(realised))
    notes = [] if not kit.between else imbalance_series.between_notes(arms, 
        [(s.suffix[1:].replace('_vs_', ' against '), [statistics.mean(fixed_shift[m][s.suffix].values()) if fixed_shift[m][s.suffix] else float('nan')
                                                         for m in methods]) for s, _, _ in kit.between], methods, md_table)
    body = imbalance_series.lines(spec['name'], titled, null_points, methods, ratios, args.seed, versions, md_table, between_points, notes,
                                  kit.library, arms)
    (out / 'imbalance.md').write_text('\n'.join(header + body[3:]) + '\n')
    print(out / 'imbalance.md')


def fill(args):
    spec = load_dataset(args.dataset, args.mirbase_release)
    try:
        filler.fill(spec, Path(args.ext_dir), source=args.source, connections=args.connections, jobs=args.jobs,
                    fasterq_dump=args.fasterq_dump)
    except (OSError, ValueError) as error:
        fail(str(error))


def summary(args):
    try:
        output = summarizer.write(args.projects, args.output, args.findings)
    except (OSError, ValueError) as error:
        fail(str(error))
    print(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('prepare')
    p.add_argument('--dataset', required=True)
    p.add_argument('--project', required=True)
    p.add_argument('--ext-dir', required=True, help='EXT_DIR holding the references and data named in the declaration')
    p.add_argument('--mirbase-release', help="a miRBase release the declaration lists under mirbase_releases (default: its mirbase)")
    p.add_argument('--methods', help="comma-separated subset of the declaration's methods, e.g. unitas,mirge3")
    p.add_argument('--reads', type=int, help='pool and biological datasets: copy the first N reads of each run instead of linking the runs; '
                   'genome-wide synthetic dataset: the mean reads of a mixed sample')
    p.add_argument('--fraction', type=float, help='pool and biological datasets: copy the first FRACTION of each run\'s declared reads '
                   '(0 to 1) instead of the same number from each, so the runs keep their relative depths')
    p.add_argument('--lanes', action='store_true', help='biological datasets: each run (lane) its own sample, for the lane-replicate metric')
    p.add_argument('--no-probes', action='store_true', help='genome-wide synthetic dataset: the mixed samples only, without the probe, '
                   'decoy and control samples; the mixed samples are those the same seed gives with them')
    p.add_argument('--per-group', type=int, help='biological datasets: the first N samples of each group, in declared order (a quick run)')
    p.add_argument('--synthetic-seed', type=int, help="synthetic datasets: the seed of the draw instead of the declaration's (#455); "
                   'each seed is a project of its own, and the summary groups the seeds of one declaration')
    p.add_argument('--set', action='append', default=[], metavar='quant.ROUTE.SETTING=VALUE',
                   help='a settings variant (#417): a route setting of smallrna.config changed for this project, e.g. '
                        'quant.tinyrna.mismatch=1 (repeatable); the summary compares it with a project of the same dataset run with the defaults')
    f = sub.add_parser('fill', help='download a public dataset into EXT_DIR (the only step that writes there)')
    f.add_argument('--dataset', required=True)
    f.add_argument('--ext-dir', required=True)
    f.add_argument('--mirbase-release', help="a miRBase release the declaration lists under mirbase_releases (default: its mirbase)")
    f.add_argument('--source', choices=['ena', 'sra'], default='ena',
                   help="where the runs come from: ena (the declared url) or sra (NCBI's copy on AWS, for runs declaring `sra`; needs fasterq-dump)")
    f.add_argument('--connections', type=int, default=8, help='--source sra: range requests at a time per run')
    f.add_argument('--jobs', type=int, default=4, help='--source sra: runs at a time')
    f.add_argument('--fasterq-dump', default='fasterq-dump', help="--source sra: the fasterq-dump command, e.g. 'apptainer exec <image> fasterq-dump'")
    e = sub.add_parser('evaluate')
    e.add_argument('--project', required=True)
    e.add_argument('--de', action='store_true', help="datasets that declare `de:`: score de.smk's differential "
                   'expression (#414, #447); its results must come from the inputs this evaluation writes')
    e.add_argument('--usage', action='store_true', help="datasets that declare synthetic.usage: score usage.smk's differential "
                   'isomiR usage (#567); its results must come from the inputs this evaluation writes')
    e.add_argument('--bootstrap', type=nonnegative, default=uncertainty.RESAMPLES, metavar='N',
                   help='bootstrap resamples for the metrics\' 95%% intervals (#413); 0 for none (default %(default)s)')
    e.add_argument('--seed', type=int, default=uncertainty.SEED, help='seed of the bootstrap (default %(default)s)')
    e.add_argument('--mirflowz-gff', type=Path, help="mirflowz's extended miRNA annotation; default the one the project's mirflowz run recorded")
    e.add_argument('--mirgenedb', type=Path, metavar='GFF3', help="MirGeneDB's annotation of the organism (e.g. miRge3's library "
                   "file annotation.Libs/<species>_MirGeneDB.gff3): the metrics per MirGeneDB stratum (#493) in biological "
                   "reports and the synthetic recovery")
    s = sub.add_parser('summary', help='one overview of several evaluated projects (Markdown or HTML by the extension)')
    s.add_argument('--projects', nargs='+', required=True)
    s.add_argument('--output', required=True, help='.md or .html; written outside the projects')
    s.add_argument('--findings', help='a YAML file of curated findings (claim, evidence, see, caveat; findings.py), shown first, '
                   'each cited value checked against the evaluations')
    d = sub.add_parser('depth', help='sequencing-depth curves of an evaluated biological project, by thinning its count tables (#409)')
    d.add_argument('--project', required=True)
    d.add_argument('--output', help='directory for depth.tsv, depth_agreement.tsv and depth.md (default benchmark/depth/ in the project)')
    d.add_argument('--plot', action='store_true', help='also depth.png (detection, replicate CV and new miRNAs per doubling against '
                   'depth) and depth_strata.png (the full depth\'s miRNAs still seen, by abundance) (needs matplotlib)')
    d.add_argument('--depths', default=depth_series.DEPTHS, help='reads per sample, k and M suffixes (default %(default)s); '
                   'those above the shallowest sample are left out, and the full depth ends the series')
    d.add_argument('--seed', type=int, default=1, help='seed of the thinning (default %(default)s)')
    d.add_argument('--de', action='store_true', help="datasets that declare `de:`: score de.smk's differential expression by "
                   "depth (#414), after `depth` without it wrote the inputs to de/ and de.smk ran on them")
    d.add_argument('--classes', action='store_true', help="also the other RNA classes by depth from UNITAS's read sequences "
                   '(its full annotation matrices, kept by the run): depth_classes.tsv, a section of depth.md and with --plot '
                   'depth_classes.png')
    d.add_argument('--jobs', type=int, default=1, help='--classes: samples read at a time (default %(default)s)')
    d.add_argument('--per-million', choices=('mirna', 'filtered'), default='mirna', help="--cpm's denominator for the miRNAs: each "
                   "route's miRNA reads in the sample (default), or the sample's filtered reads (the cutadapt route's), the same for "
                   'every route')
    d.add_argument('--cpm', type=float, default=depth_series.CPM, help='detection that scales with depth: at least this many reads '
                   'per million of the sample\'s reads (miRNA reads for miRNAs; at least 1 read), next to the fixed counts '
                   '(default %(default)s, about 3-5 reads at 30-50M miRNA reads)')
    m = sub.add_parser('imbalance', help='differential expression under controlled depth imbalance of an evaluated biological '
                       'project, by thinning its count tables unevenly (#488)')
    m.add_argument('--project', required=True)
    m.add_argument('--output', help='directory for de/, imbalance.tsv and imbalance.md (default benchmark/imbalance/ in the project)')
    m.add_argument('--ratios', default=imbalance_series.RATIOS, help='depth ratios between the deeper and the thinned samples, each '
                   'above 1 (default %(default)s); `none`: the unthinned design alone (#527)')
    m.add_argument('--arms', default=imbalance_series.ARMS, help='normalisation arms, comma-separated, of {} (default %(default)s; '
                   '#527)'.format(', '.join(imbalance_series.ALL_ARMS)))
    m.add_argument('--seed', type=int, default=1, help='seed of the draws (default %(default)s)')
    m.add_argument('--de', action='store_true', help="score de.smk's results, after `imbalance` without it wrote the inputs to de/ "
                   "and de.smk ran on them")
    args = parser.parse_args()
    {'prepare': prepare, 'fill': fill, 'evaluate': evaluate, 'summary': summary, 'depth': depth, 'imbalance': imbalance}[args.command](args)


if __name__ == '__main__':
    main()
