"""The benchmark's differential isomiR usage step (#567, usage.py): the samples' groups prepare writes for a usage
declaration, the step's inputs evaluate writes, usage.smk's plan, the records that bind its results to the inputs and
code (usage.stale) and the scores (usage.score, evaluate --usage). de.R itself is production's, tested there; the
columns and statuses read from it are checked in test_production_agreement.py."""
import copy
import json
from pathlib import Path
import re
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
BENCH = ROOT / 'smallrna/benchmark'
sys.path.insert(0, str(BENCH))
import benchmark  # noqa: E402
import synthetic_genome as sg  # noqa: E402
import usage  # noqa: E402
from test_benchmark import de_snakemake, evaluate_cmd, write  # noqa: E402
from test_synthetic_genome import ADAPTER, SPEC, USAGE, genome_project  # noqa: E402

FIELDS = usage.model_fields(yaml.safe_load(usage.DEFAULTS.read_text()), 'control')


def test_prepare_writes_the_groups_only_for_a_usage_declaration(tmp_path):
    """The mixed samples' group and the probe samples' `probe` as Sample_Group, in the sample table and the config;
    without `usage` the sample table and the config's samples are as before (#567)."""
    project, _ = genome_project(tmp_path / 'usage', usage=USAGE)
    samples = benchmark.read_tsv(project / 'benchmark/samples.tsv')
    expected = {s['sample']: s['group'] if s['kind'] == 'mixed' else usage.PROBE_GROUP for s in samples}
    assert {s['group'] for s in samples if s['kind'] == 'mixed'} == {'control', 'case'} and usage.PROBE_GROUP in expected.values()
    lines = (project / 'pep/sample_table.csv').read_text().splitlines()
    assert lines[0] == 'sample_name,R1,paired_end,Sample_Group'
    assert {line.split(',')[0]: line.split(',')[-1] for line in lines[1:]} == expected
    config = yaml.safe_load((project / 'config.yaml').read_text())
    assert {s: v['Sample_Group'] for s, v in config['samples'].items()} == expected

    plain, _ = genome_project(tmp_path / 'plain')
    config = yaml.safe_load((plain / 'config.yaml').read_text())
    assert not any('Sample_Group' in v for v in config['samples'].values())
    assert (plain / 'pep/sample_table.csv').read_text() == 'sample_name,R1,paired_end\n' + ''.join(
        '{},{},0\n'.format(s, v['R1']) for s, v in config['samples'].items())
    result = evaluate_cmd(plain, '--bootstrap', '0', '--usage')   # nothing to score there
    assert result.returncode != 0 and 'is for a genome-wide synthetic dataset that declares synthetic.usage' in result.stderr


def load(tmp_path, groups, with_usage=True):
    synthetic = dict(copy.deepcopy(SPEC), groups=groups, **({'usage': copy.deepcopy(USAGE)} if with_usage else {}))
    spec = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER, 'methods': ['unitas'],
            'data': 'd', 'synthetic': synthetic, 'reference': 'r',
            'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a', 'hairpin': {'url': 'u', 'sha256': 'b'}, 'gff': {'url': 'u', 'sha256': 'c'}}}
    path = tmp_path / 'd.yaml'
    path.write_text(yaml.safe_dump(spec, sort_keys=False))
    return benchmark.load_dataset(path)


def test_a_usage_declarations_groups_are_sample_group_values(tmp_path):
    """Each group becomes a Sample_Group value and the first the model's reference level: no `probe` (the probe samples'),
    nothing de.R would not take as a level; without `usage` nothing changes."""
    assert load(tmp_path, {'control': 3, 'case.2': 3})['synthetic']['groups'] == {'control': 3, 'case.2': 3}
    for groups in ({'probe': 3, 'case': 3}, {'control': 3, 'a case': 3}, {'control': 3, 'case/2': 3}):
        with pytest.raises(SystemExit, match='with synthetic.usage, the groups are the samples\' Sample_Group'):
            load(tmp_path, groups)
    assert load(tmp_path, {'probe': 3, 'case': 3}, with_usage=False)['synthetic']['groups'] == {'probe': 3, 'case': 3}


TRUTH_ROWS = [dict(zip(('mature_id', 'mature_name', 'category', 'class', 'log_odds'), row), group_a='control', group_b='case') for row in (
    ('MIMAT1', 'miR-a', 'neither', '', '0'), ('MIMAT2', 'miR-b', 'neither', '', '0'), ('MIMAT3', 'miR-c', 'abundance', '', '0'),
    ('MIMAT4', 'miR-d', 'abundance', '', '0'), ('MIMAT5', 'miR-e', 'usage', '3p_add_A', '0.7'), ('MIMAT6', 'miR-f', 'usage', '3p_trim_1', '-1.1'),
    ('MIMAT7', 'miR-g', 'both', '5p_shift', '1.1'), ('MIMAT8', 'miR-h', 'both', '3p_add_U', '0.7'))]


def parents_text(rows, contrast='Sample_Groupcase-Sample_Groupcontrol'):
    """parents.tsv as de.R writes it: (parent, status, P.Value, adj.P.Val, significant) per row."""
    lines = ['\t'.join(usage.PARENT_COLUMNS)]
    for parent, status, p, adj, significant in rows:
        tested = status == usage.TESTED
        lines.append('\t'.join([contrast, parent, status, '2' if tested else '0', p, adj, significant, 'c|' + parent if tested else 'NA', '0.5' if tested else 'NA']))
    return '\n'.join(lines) + '\n'


PARENTS = [('a', 'tested', '0.01', '0.04', 'TRUE'), ('b', 'tested', '0.5', '0.6', 'FALSE'), ('c', 'tested', '0.03', '0.08', 'FALSE'),
           ('d', 'not testable: one component kept', 'NA', 'NA', 'NA'), ('e', 'tested', '0.001', '0.008', 'TRUE'),
           ('f', 'tested', '0.2', '0.3', 'FALSE'), ('h-feature', 'tested', '0.002', '0.01', 'TRUE'), ('x', 'tested', '0.001', '0.008', 'TRUE'),
           ('y', 'not testable: no component kept', 'NA', 'NA', 'NA')]
UNITS = {'a': 'MIMAT1', 'b': 'MIMAT2', 'c': 'MIMAT3', 'd': 'MIMAT4', 'e': 'MIMAT5', 'f': 'MIMAT6', 'h-feature': 'MIMAT8', 'x': 'MIMAT99', 'y': ''}


def test_scores_count_each_truth_mirna_by_its_parent():
    """Hand-made parents.tsv: miR-g has no parent (not tested, not called), x and y are no truth miRNA (outside)."""
    metrics, rows = usage.score(usage.read_parents(parents_text(PARENTS)), TRUTH_ROWS, UNITS.get, 'isomir')
    expected = {'tested': 6, 'not_tested': 1, 'one_component': 1, 'no_component': 0, 'no_fit': 0,
                'null_p05': 0.6667,           # a and c of a, b, c (d not tested)
                'null_p05_abundance': 1.0,    # c
                'calls': 3, 'false_calls': 1, 'fdr': 0.3333,   # a, e, h; a unchanged
                'power': 0.5,                 # e and h of e, f, g, h
                'power_lo0.7': 1.0, 'power_lo1.1': 0.0,        # |log odds|: e, h; f (-1.1), g
                'outside_tested': 1, 'outside_called': 1, 'same_sequence_tested': 0, 'same_sequence_called': 0}
    assert metrics == {'usage.isomir.' + k: v for k, v in expected.items()}
    assert usage.metric_keys(['isomir'], TRUTH_ROWS) == ['usage.isomir.' + k for k in expected]
    by_id = {r[0]: r for r in rows if r[2] != usage.OUTSIDE}
    assert len(rows[0]) == len(usage.SCORE_COLUMNS) - 2 and [r[0] for r in rows[:8]] == ['MIMAT{}'.format(i) for i in range(1, 9)]
    assert by_id['MIMAT7'][5:] == ['', usage.ABSENT, '', '', ''] and by_id['MIMAT8'][5:7] == ['h-feature', 'tested']
    assert [(r[0], r[2], r[5]) for r in rows[8:]] == [('MIMAT99', usage.OUTSIDE, 'x'), ('', usage.OUTSIDE, 'y')]
    # no call anywhere: no FDR, power 0
    quiet = [(p, s, v, a, 'FALSE' if s == 'tested' else 'NA') for p, s, v, a, _ in PARENTS]
    metrics, _ = usage.score(usage.read_parents(parents_text(quiet)), TRUTH_ROWS, UNITS.get, 'canonical')
    assert metrics['usage.canonical.calls'] == 0 and metrics['usage.canonical.fdr'] != metrics['usage.canonical.fdr']   # NaN
    assert metrics['usage.canonical.power'] == 0.0


def test_parents_tables_that_cannot_be_scored_stop():
    good = parents_text(PARENTS[:2])
    assert len(usage.read_parents(good)) == 2
    for text, message in ((good.replace('\tsignificant\t', '\tcalled\t'), 'no column significant'),
                          (good.replace('\ttested\t', '\tmaybe\t', 1), 'unknown status maybe'),
                          (good + parents_text(PARENTS[2:3], contrast='other').split('\n', 1)[1], '2 contrasts'),
                          (good + parents_text(PARENTS[:1]).split('\n', 1)[1], 'parents listed twice: a')):
        with pytest.raises(ValueError, match=re.escape(message)):
            usage.read_parents(text)

def test_a_truth_mirna_with_several_parents_is_scored_by_one():
    """A route that counts the matures of one sequence apart (biocore 2.0) has several parents of one truth miRNA: the
    first by rank is scored, whatever its status; the others are apart."""
    parents = usage.read_parents(parents_text([('a1', 'not testable: one component kept', 'NA', 'NA', 'NA'), ('a2', 'tested', '0.001', '0.01', 'TRUE'),
                                               ('a3', 'tested', '0.5', '0.6', 'FALSE')]))
    metrics, rows = usage.score(parents, TRUTH_ROWS[:1], lambda parent: 'MIMAT1', 'isomir', rank=lambda parent: parent != 'a3')
    assert [r[5:7] for r in rows] == [['a3', 'tested'], ['a1', 'not testable: one component kept'], ['a2', 'tested']]
    assert [r[2] for r in rows] == ['neither', usage.SAME_SEQUENCE, usage.SAME_SEQUENCE]
    assert (metrics['usage.isomir.tested'], metrics['usage.isomir.calls'], metrics['usage.isomir.same_sequence_tested'],
            metrics['usage.isomir.same_sequence_called']) == (1, 0, 1, 1)
    metrics, rows = usage.score(parents, TRUTH_ROWS[:1], lambda parent: 'MIMAT1', 'isomir')   # by name: a1
    assert rows[0][5:7] == ['a1', 'not testable: one component kept'] and metrics['usage.isomir.tested'] == 0


def md5sum(path, files):
    write(path, ''.join('{}  {}\n'.format(usage.md5(Path(f)), f) for f in files))


def fit_outputs(project, row, composition, parents, fields=FIELDS, classes=None):
    """What usage.smk writes for a row and composition, consistent with the project's current object, model and code
    (paths relative to the project, as usage.smk runs there); the truth object from `classes` (truth/classes.tsv's text)."""
    folder = Path('benchmark', usage.FOLDER, row, composition)
    objects = dict(usage.read_fields((project / 'benchmark' / usage.FOLDER / usage.ROWS).read_text(), ('row', 'object')))
    obj = project / objects[row]
    if row == usage.TRUTH and not obj.is_file():
        write(obj, 'the truth object')
    representation = write(project / folder / usage.REPRESENTATION, 'a representation of ' + row)
    code = [usage.TRUTH_SCRIPT] if row == usage.TRUTH else list(usage.REPRESENTATION_FILES)
    md5sum(project / folder / usage.REPRESENTATION_RECORD, code + [representation])
    if row == usage.TRUTH:
        md5sum(project / 'benchmark' / usage.FOLDER / usage.TRUTH_RECORD,
               [usage.TRUTH_SCRIPT, project / 'benchmark' / usage.FOLDER / usage.CLASSES, obj])
    write(project / folder / 'components.tsv', '\t'.join(usage.COMPONENT_COLUMNS) + '\n')
    write(project / folder / 'parents.tsv', parents)
    write(project / folder / 'volcano.pdf', 'pdf')
    record = {'model': '{}_{}'.format(row, composition), 'arguments': usage.model_args(fields, composition),
              'input': {'object': {'md5': usage.md5(obj)}, 'representation': {'md5': usage.md5(representation)}},
              'engine': {k: {'md5': usage.md5(p)} for k, p in zip(usage.ENGINE_KEYS, usage.ENGINE_FILES)}}
    write(project / folder / 'record.json', json.dumps(record))
    md5sum(project / folder / usage.RESULTS_RECORD, [project / folder / n for n in usage.OUTPUTS])


def test_the_records_bind_the_results_to_the_inputs_and_the_code(tmp_path):
    project = tmp_path
    bench = project / 'benchmark'
    classes = 'sample\tgroup\tmature_id\tclass\tcount\nM1\tcontrol\tMIMAT1\tcanonical\t5\n'
    write(bench / usage.FOLDER / usage.ROWS, usage.fields_text([('truth', 'benchmark/usage/truth/truth.h5mu'),
                                                               ('unitas', 'data/tmp/smallrna/quant/unitas/unitas.h5mu')], ('row', 'object')))
    write(bench / usage.FOLDER / usage.CLASSES, classes)
    route = write(project / 'data/tmp/smallrna/quant/unitas/unitas.h5mu', 'the unitas object')
    truth = project / 'benchmark/usage/truth/truth.h5mu'
    for row in ('truth', 'unitas'):
        fit_outputs(project, row, 'isomir', parents_text(PARENTS[:2]))
    stale = lambda row, fields=FIELDS, text=classes: usage.stale(bench, row, 'isomir', route if row == 'unitas' else truth, fields, text)
    assert stale('unitas') == [] and stale('truth') == []
    # another model, other truth reads
    other = [(k, '0.1' if k == 'alpha' else v) for k, v in FIELDS]
    assert stale('unitas', other) == ['{} has other model arguments than {}'.format(bench / 'usage/unitas/isomir/record.json', bench / 'usage/model.tsv')]
    assert stale('truth', text=classes + 'M2\tcase\tMIMAT1\tcanonical\t1\n') == [
        '{} differs from the one {} records'.format(usage.CLASSES, bench / usage.FOLDER / usage.TRUTH_RECORD)]
    # a table changed after the fit, an object built again
    parents = bench / 'usage/unitas/isomir/parents.tsv'
    parents.write_text(parents_text(PARENTS[:1]))
    assert stale('unitas') == ['{} differs from the one {} records'.format(parents, bench / 'usage/unitas/isomir' / usage.RESULTS_RECORD)]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    route.write_text('the unitas object, built again')
    assert stale('unitas') == ['{} changed since the fit'.format(route)]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    # the representation code, or another representation than de.R read
    record = bench / 'usage/unitas/isomir' / usage.REPRESENTATION_RECORD
    lines = record.read_text().splitlines()
    record.write_text('\n'.join(['0' * 32 + lines[0][32:]] + lines[1:]) + '\n')
    assert stale('unitas') == ['representation.py (code) differs from the one {} records'.format(record)]
    record.write_text('\n'.join(lines[:-1] + ['0' * 32 + lines[-1][32:]]) + '\n')
    assert stale('unitas') == ['the representation de.R read differs from the one {} records'.format(record)]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    # de.R's engine
    record = json.loads((bench / 'usage/unitas/isomir/record.json').read_text())
    record['engine']['adapter']['md5'] = '0' * 32
    write(bench / 'usage/unitas/isomir/record.json', json.dumps(record))
    md5sum(bench / 'usage/unitas/isomir' / usage.RESULTS_RECORD, [bench / 'usage/unitas/isomir' / n for n in usage.OUTPUTS])
    assert stale('unitas') == ["de.R's adapter (de_object.R) changed since the fit"]
    (bench / 'usage/unitas/isomir/components.tsv').unlink()
    assert stale('unitas') == ['missing: {}'.format(bench / 'usage/unitas/isomir/components.tsv')]
    assert usage.stale(bench, 'unitas', 'canonical', route, FIELDS, classes)[0].startswith('missing: ')


def evaluated_project(tmp_path, objects=('unitas', 'biocore'), sample_group=True):
    """A project as `evaluate` leaves it for usage.smk: the step's inputs and the routes' objects (empty files)."""
    project = tmp_path / 'project'
    rows = [('truth', 'benchmark/usage/truth/truth.h5mu')] + [(r, 'data/tmp/smallrna/quant/{0}/{0}.h5mu'.format(r)) for r in objects]
    write(project / 'benchmark/usage' / usage.MODEL, usage.fields_text(FIELDS))
    write(project / 'benchmark/usage' / usage.ROWS, usage.fields_text(rows, ('row', 'object')))
    write(project / 'benchmark/usage' / usage.CLASSES, 'sample\tgroup\tmature_id\tclass\tcount\nM1\tcontrol\tMIMAT1\tcanonical\t5\n')
    for _, path in rows[1:]:
        write(project / path, 'object')
    write(project / 'pep/sample_table.csv', 'sample_name,R1,paired_end{}\nM1,M1.fastq.gz,0{}\n'.format(
        ',Sample_Group' if sample_group else '', ',control' if sample_group else ''))
    return project


def test_usage_smk_plans_each_row_and_composition_with_the_analysis_scripts(tmp_path):
    project = evaluated_project(tmp_path)
    elsewhere = tmp_path / 'elsewhere'
    elsewhere.mkdir()
    result = de_snakemake(elsewhere, '-s', str(BENCH / 'usage.smk'), '-d', str(project), '-n', '-p', '--cores', '1')
    out = result.stdout + result.stderr
    assert result.returncode == 0, out
    counts = dict(re.findall(r'^(\S+)\s+(\d+)$', out.split('Job stats:', 1)[1], re.M))
    assert counts == {'all': '1', 'benchmark_usage': '6', 'benchmark_usage_representation': '4', 'benchmark_usage_truth': '1', 'total': '12'}
    scripts = ROOT / 'smallrna/analysis/scripts'
    assert ('python {} --object=data/tmp/smallrna/quant/biocore/biocore.h5mu --composition=canonical '
            '--output=benchmark/usage/biocore/canonical/representation.h5mu > benchmark/usage/biocore/canonical/representation.log 2>&1 '
            '&& md5sum {}'.format(scripts / 'representation.py', ' '.join(map(str, usage.REPRESENTATION_FILES)))) in out
    model = ' '.join("'--{}={}'".format(k, v) if ' ' in v else '--{}={}'.format(k, v) for k, v in FIELDS)
    assert ('Rscript {} --name=unitas_isomir --object=data/tmp/smallrna/quant/unitas/unitas.h5mu '
            '--representation=benchmark/usage/unitas/isomir/representation.h5mu --composition=isomir '
            '--results=benchmark/usage/unitas/isomir/components.tsv --parents=benchmark/usage/unitas/isomir/parents.tsv '
            '--volcano=benchmark/usage/unitas/isomir/volcano.pdf --record=benchmark/usage/unitas/isomir/record.json {} '
            '> benchmark/usage/unitas/isomir/usage.log 2>&1 && md5sum benchmark/usage/unitas/isomir/components.tsv '
            'benchmark/usage/unitas/isomir/parents.tsv benchmark/usage/unitas/isomir/record.json > benchmark/usage/unitas/isomir/results.md5'
            ).format(scripts / 'de.R', model) in out
    assert "'--subset=Sample_Group != \"probe\"'" in model and model.endswith(' --type=usage') and '--ref_level=control' in model
    assert 'python {} --classes=benchmark/usage/truth/classes.tsv --object=benchmark/usage/truth/truth.h5mu'.format(usage.TRUTH_SCRIPT) in out
    assert 'Rscript {} --name=truth_canonical --object=benchmark/usage/truth/truth.h5mu'.format(scripts / 'de.R') in out
    # the images: the analysis entry's (test_production_agreement.py), from the repository's docker.config
    write(project / 'Snakefile', 'include: {!r}\nimport json\nfrom pathlib import Path\n'
          'Path("rules.json").write_text(json.dumps({{r.name: r.container_img for r in workflow.rules}}))\n'.format(str(BENCH / 'usage.smk')))
    result = de_snakemake(project, '--list-rules')
    assert result.returncode == 0, result.stdout + result.stderr
    images = {k: 'docker://' + v for k, v in yaml.safe_load((ROOT / 'docker.config').read_text())['docker'].items()}
    assert json.loads((project / 'rules.json').read_text()) == {'all': None, 'benchmark_usage_representation': images['scanpy'],
                                                                'benchmark_usage_truth': images['scanpy'], 'benchmark_usage': images['r-analysis']}


def test_usage_smk_stops_before_evaluate_or_without_groups(tmp_path):
    project = evaluated_project(tmp_path, sample_group=False)
    result = de_snakemake(project, '-s', str(BENCH / 'usage.smk'), '-n', '--cores', '1')
    assert result.returncode != 0 and 'pep/sample_table.csv has no column Sample_Group' in result.stdout + result.stderr
    (project / 'benchmark/usage' / usage.MODEL).unlink()
    result = de_snakemake(project, '-s', str(BENCH / 'usage.smk'), '-n', '--cores', '1')
    assert result.returncode != 0 and 'benchmark/usage/model.tsv not found' in result.stdout + result.stderr


def test_evaluate_writes_the_inputs_and_scores_the_fits_only_when_they_are_current(tmp_path):
    """evaluate writes the step's inputs (the truth's row only here: tinyrna is no official route); --usage stops,
    writing nothing, until usage.smk's results are those of these inputs, then adds the usage metrics."""
    project, _ = genome_project(tmp_path, usage=USAGE)
    bench = project / 'benchmark'
    result = evaluate_cmd(project, '--bootstrap', '0')
    assert result.returncode == 0, result.stderr
    assert (bench / 'usage' / usage.MODEL).read_text() == usage.fields_text(FIELDS)
    assert (bench / 'usage' / usage.ROWS).read_text() == 'row\tobject\ntruth\tbenchmark/usage/truth/truth.h5mu\n'
    classes = benchmark.read_tsv(bench / 'usage' / usage.CLASSES)
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    mixed = {s['sample']: s['group'] for s in benchmark.read_tsv(bench / 'samples.tsv') if s['kind'] == 'mixed'}
    assert {r['sample'] for r in classes} == set(mixed) and all(r['group'] == mixed[r['sample']] for r in classes)
    assert sum(int(r['count']) for r in classes) == sum(int(r['count']) for r in truth if r['mature_id'] and r['sample'] in mixed)
    assert 'edited' not in {r['class'] for r in classes}
    report = (bench / 'report.md').read_text()
    assert 'Differential isomiR usage (#567): run `snakemake -s' in report and 'usage.' not in (bench / 'metrics.tsv').read_text()
    times = {p: p.stat().st_mtime_ns for p in (bench / 'usage').rglob('*') if p.is_file()}

    before = (bench / 'metrics.tsv').read_text()
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and "the usage step's results are not those of this evaluation; nothing was written" in result.stderr
    assert 'truth isomir: missing: ' in result.stderr and (bench / 'metrics.tsv').read_text() == before

    rows = benchmark.read_tsv(bench / sg.USAGE_FILE)
    called = [(r['mature_id'], 'tested') + (('0.001', '0.01', 'TRUE') if r['category'] in usage.CHANGED else ('0.5', '0.6', 'FALSE')) for r in rows]
    for composition in usage.COMPOSITIONS:
        fit_outputs(project, 'truth', composition, parents_text(called))
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['metric'] == ['truth', 'tinyrna']
    changed = sum(r['category'] in usage.CHANGED for r in rows)
    assert table['usage.isomir.power'] == ['1.0', ''] and table['usage.canonical.fdr'] == ['0.0', ''] and table['usage.isomir.calls'] == [str(changed), '']
    assert table['usage.isomir.tested'] == [str(len(rows)), ''] and table['usage.isomir.not_tested'] == ['0', '']
    scores = benchmark.read_tsv(bench / 'usage' / usage.SCORES)
    assert len(scores) == 2 * len(rows) and {s['row'] for s in scores} == {'truth'}
    report = (bench / 'report.md').read_text()
    assert '## Differential isomiR usage (#567)' in report and '### Composition `canonical`' in report and 'parents.tsv SHA-256: truth `canonical`' in report
    assert all(p.stat().st_mtime_ns == t for p, t in times.items())   # the inputs as they were: usage.smk has nothing to run again

    # a table changed after its fit: nothing written
    before = (bench / 'metrics.tsv').read_text()
    parents = bench / 'usage/truth/isomir/parents.tsv'
    parents.write_text(parents.read_text().replace('TRUE', 'FALSE'))
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and 'truth isomir: {} differs from the one'.format(parents) in result.stderr
    assert (bench / 'metrics.tsv').read_text() == before


def test_a_routes_parent_counts_the_truth_mirna_of_its_accession(tmp_path):
    """usage_scores reads a route's mir_features.tsv: a mature feature counts the truth miRNA of its miRBase accession,
    collapsed by sequence as the evaluation does, the feature with the truth's accession scored first; an arm feature
    (no accession) is outside."""
    project = tmp_path
    bench = project / 'benchmark'
    write(project / 'data/tmp/smallrna/quant/unitas/export/mir_features.tsv', 'mirna_id\tkind\tmirbase_accession\tcounted_in\n'
          'miR-a\tmature\tMIMAT1\tall\nmiR-a2\tmature\tMIMAT9\tall\nmir-x-3p\tarm\t\tall_forms\nmiR-z\tmature\tMIMAT0\tall\n')
    write(bench / 'usage' / usage.ROWS, usage.fields_text([('unitas', 'data/tmp/smallrna/quant/unitas/unitas.h5mu')], ('row', 'object')))
    write(project / 'data/tmp/smallrna/quant/unitas/unitas.h5mu', 'object')
    texts = {usage.CLASSES: 'sample\tgroup\tmature_id\tclass\tcount\n'}
    rows = [('miR-a2', 'tested', '0.001', '0.01', 'TRUE'), ('mir-x-3p', 'tested', '0.001', '0.01', 'TRUE')]
    both = rows + [('miR-a', 'tested', '0.4', '0.5', 'FALSE')]   # biocore 2.0: the matures of one sequence apart
    for composition in usage.COMPOSITIONS:
        fit_outputs(project, 'unitas', composition, parents_text(rows if composition == 'isomir' else both))
    objects = {'unitas': 'data/tmp/smallrna/quant/unitas/unitas.h5mu'}
    id_to_seq = {'MIMAT1': 'ACGT', 'MIMAT9': 'ACGT', 'MIMAT2': 'GGGG'}   # MIMAT9 is MIMAT1's sequence
    values, table, absent, shas = benchmark.usage_scores(project, bench, texts, FIELDS, objects, TRUTH_ROWS[:2], id_to_seq)
    assert values['unitas']['usage.isomir.calls'] == 1 and values['unitas']['usage.isomir.outside_called'] == 1
    assert [r[:3] + r[7:9] for r in table if r[1] == 'isomir'] == [['unitas', 'isomir', 'MIMAT1', 'miR-a2', 'tested'],
                                                                  ['unitas', 'isomir', 'MIMAT2', '', usage.ABSENT],
                                                                  ['unitas', 'isomir', '', 'mir-x-3p', 'tested']]
    assert absent == {('unitas', c): ['miR-b'] for c in usage.COMPOSITIONS} and set(shas) == {('unitas', c) for c in usage.COMPOSITIONS}
    # MIMAT1 is the truth's accession of the sequence: miR-a is scored, miR-a2 is apart
    assert [r[2:4] + r[7:9] for r in table if r[1] == 'canonical'][:1] + [r[2:5] + [r[7]] for r in table if r[4] == usage.SAME_SEQUENCE] == [
        ['MIMAT1', 'miR-a', 'miR-a', 'tested'], ['MIMAT1', 'miR-a', usage.SAME_SEQUENCE, 'miR-a2']]
    assert values['unitas']['usage.canonical.calls'] == 0 and values['unitas']['usage.canonical.same_sequence_called'] == 1


def test_the_truth_object_and_representations(tmp_path):
    """usage_truth.py (scanpy image): de.R's object and both representations from truth/classes.tsv."""
    mudata = pytest.importorskip('mudata')
    classes = write(tmp_path / 'classes.tsv', 'sample\tgroup\tmature_id\tclass\tcount\n'
                    'M1\tcontrol\tMIMAT1\tcanonical\t8\nM1\tcontrol\tMIMAT1\t3p_add_A\t2\nM1\tcontrol\tMIMAT2\tcanonical\t4\n'
                    'M2\tcase\tMIMAT1\tcanonical\t5\nM2\tcase\tMIMAT1\t3p_trim_1\t1\nM2\tcase\tMIMAT2\t5p_shift\t3\n')
    out = {k: tmp_path / '{}.h5mu'.format(k) for k in ('object', 'isomir', 'canonical')}
    result = subprocess.run([sys.executable, str(usage.TRUTH_SCRIPT), '--classes', str(classes)] + ['--{}={}'.format(k, v) for k, v in out.items()],
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    obj = mudata.read_h5mu(out['object'])
    assert list(obj.obs_names) == ['M1', 'M2'] and list(obj.obs['Sample_Group']) == ['control', 'case']
    assert list(obj['mirna'].obs['Sample_Group']) == ['control', 'case'] and list(obj['mirna'].var['counted_in']) == ['all', 'all']
    assert obj['mirna'].X.tolist() == [[10, 4], [6, 3]] and obj.uns['mirna_default_layer'] == 'truth'
    isomir, canonical = mudata.read_h5mu(out['isomir']), mudata.read_h5mu(out['canonical'])
    assert isomir.uns['source']['md5'] == usage.md5(out['object']) and isomir.uns['representation'] == 'isomir_usage'
    assert list(isomir['components'].var_names) == ['3p_add_A|MIMAT1', '3p_trim_1|MIMAT1', 'canonical|MIMAT1', '5p_shift|MIMAT2', 'canonical|MIMAT2']
    assert list(canonical['components'].var_names) == ['MIMAT1|canonical', 'MIMAT1|non_canonical', 'MIMAT2|canonical', 'MIMAT2|non_canonical']
    assert canonical['components'].X.tolist() == [[8, 2, 4, 0], [5, 1, 0, 3]] and canonical['parents'].X.tolist() == [[10, 4], [6, 3]]
