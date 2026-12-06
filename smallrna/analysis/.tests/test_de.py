"""Differential expression (#564): the analysis entry smallrna/analysis/de.smk (dry runs in a bare workspace, #656) and its engine
smallrna/analysis/scripts/de.R on synthetic counts (with DE_RSCRIPT: an Rscript with edgeR, limma and jsonlite, as in
the r-analysis image the entry runs)."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
ENTRY = ROOT / 'smallrna' / 'analysis' / 'de.smk'
ENGINE = ROOT / 'smallrna' / 'analysis' / 'scripts' / 'de.R'
IO = ('name', 'counts', 'features', 'samples', 'results', 'volcano', 'record')


# --- the entry ---------------------------------------------------------------------------------------------------------

INPUTS = ('data/tmp/smallrna/bfq/exprs/mir_counts.tsv', 'data/tmp/smallrna/bfq/exprs/mir_features.tsv', 'data/tmp/sample_info.tsv')
OUT = 'data/tmp/smallrna/analysis/de'


def workspace(tmp_path, models=None, settings=None, files=INPUTS):
    """A directory holding only a configuration, the models and the analysis's input files: no Snakefile, PEP or reads
    (#656). A dry run reads none of the files' content."""
    for name in files:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text('x\n')
    configuration = dict(settings or {})
    if models is not None:
        (tmp_path / 'models.yaml').write_text(models)
        configuration['models_file'] = 'models.yaml'
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(configuration))
    return tmp_path


def production_project(tmp_path, update=None):
    """The fixture as a project directory whose Snakefile includes the workflow."""
    shutil.copytree(ROOT / 'smallrna/.tests', tmp_path, dirs_exist_ok=True, ignore=shutil.ignore_patterns('.snakemake', '__pycache__'))
    (tmp_path / 'Snakefile').write_text('configfile: "config.yaml"\npepfile: "pep/pep_config.yaml"\n'
                                      f'include: {str(ROOT / "smallrna/smallrna.smk")!r}\n')
    settings = yaml.safe_load((tmp_path / 'config.yaml').read_text())
    if update:
        update(settings)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(settings))
    return tmp_path


def snakemake(work, *args, entry=True, env=None):
    clean = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    clean.update(TMPDIR=str(work), XDG_CACHE_HOME=str(work / '.cache'), **(env or {}))
    command = [str(Path(sys.executable).with_name('snakemake'))] + (['-s', str(ENTRY), '--configfile', 'config.yaml'] if entry else [])
    result = subprocess.run(command + ['--cores', '1', '-n', '-p'] + list(args), cwd=work, env=clean, capture_output=True, text=True, timeout=180)
    return result.returncode, result.stdout + result.stderr


def engine_commands(output):
    prefix = 'Shell command: Rscript '
    return sorted(line.strip()[len(prefix):] for line in output.splitlines() if line.strip().startswith(prefix))


def planned_jobs(output):
    """{rule: count} from the first job table of a dry run."""
    lines = output.split('Job stats:', 1)[1].splitlines()[3:]
    jobs = {}
    for line in lines:
        name, _, count = line.strip().rpartition(' ')
        if name.strip() == 'total' or not count.isdigit():
            break
        jobs[name.strip()] = int(count)
    return jobs


def test_each_model_runs_the_engine_with_its_arguments_over_the_defaults(tmp_path):
    """The model arguments are those the entry passed before #656; only the input and output paths changed."""
    models = ('groups:\n  ref_level: CTRL/G1/StrainX\n  covariates: [Sample_Biosource]\n'
              'strain:\n  condition: Sample_Group\n  ref_level: "100/2/G1/A/StrainY"\n  lfc: 0.5\n  exclude: [SR01]\n')
    code, output = snakemake(workspace(tmp_path, models), 'de_all')
    assert code == 0, output
    io = ("{engine} --name={m} --counts=data/tmp/smallrna/bfq/exprs/mir_counts.tsv "
          "--features=data/tmp/smallrna/bfq/exprs/mir_features.tsv --samples=data/tmp/sample_info.tsv "
          "--results={out}/{m}/results.tsv --volcano={out}/{m}/volcano.pdf --record={out}/{m}/record.json ")
    assert engine_commands(output) == [
        io.format(engine=ENGINE, m='groups', out=OUT) + '--adjust=BH --alpha=0.05 --condition=Sample_Group --covariates=Sample_Biosource '
        '--filter=filterByExpr --lfc=0 --method=limma-voom --normalization=tmmwsp --ref_level=CTRL/G1/StrainX '
        f'> {OUT}/groups/de.log 2>&1',
        io.format(engine=ENGINE, m='strain', out=OUT) + '--adjust=BH --alpha=0.05 --condition=Sample_Group --exclude=SR01 '
        '--filter=filterByExpr --lfc=0.5 --method=limma-voom --normalization=tmmwsp --ref_level=100/2/G1/A/StrainY '
        f'> {OUT}/strain/de.log 2>&1']


def test_the_analysis_plans_its_own_jobs_only(tmp_path):
    """No production Snakefile, PEP or reads in the directory, and nothing but the analysis's jobs in the plan."""
    work = workspace(tmp_path, 'a:\n  ref_level: x\nb:\n  ref_level: y\n')
    code, output = snakemake(work, 'de_all')
    assert code == 0, output
    assert not any((work / name).exists() for name in ('Snakefile', 'pep', 'data/raw'))
    assert planned_jobs(output) == {'de_all': 1, 'smallrna_de': 2}


@pytest.mark.parametrize('missing', INPUTS)
def test_a_missing_input_stops_the_call_and_plans_no_producer(tmp_path, missing):
    work = workspace(tmp_path, 'a:\n  ref_level: x\n', files=[name for name in INPUTS if name != missing])
    code, output = snakemake(work, 'de_all')
    assert code != 0
    assert 'Missing input files for rule smallrna_de' in output and missing in output, output
    assert 'Job stats' not in output


def test_named_files_and_output_folder(tmp_path):
    """A workspace outside a project, reading a delivery's tables and a sample table of its own."""
    files = ('delivery/exprs/mir_counts.tsv', 'delivery/exprs/mir_features.tsv', 'design.tsv')
    settings = dict(zip(('de_counts', 'de_features', 'de_samples'), files), de_dir='results/de')
    code, output = snakemake(workspace(tmp_path, 'a:\n  ref_level: x\n', settings, files=files), 'de_all')
    assert code == 0, output
    assert engine_commands(output) == [
        f'{ENGINE} --name=a --counts=delivery/exprs/mir_counts.tsv --features=delivery/exprs/mir_features.tsv --samples=design.tsv '
        '--results=results/de/a/results.tsv --volcano=results/de/a/volcano.pdf --record=results/de/a/record.json '
        '--adjust=BH --alpha=0.05 --condition=Sample_Group --filter=filterByExpr --lfc=0 --method=limma-voom '
        '--normalization=tmmwsp --ref_level=x > results/de/a/de.log 2>&1']


@pytest.mark.parametrize('settings, env, interim', [
    ({'interim_dir': 'tmp1'}, {}, 'tmp1'),
    ({}, {'GCF_INTERIM': 'tmp2'}, 'tmp2'),
    ({'interim_dir': 'tmp1'}, {'GCF_INTERIM': 'tmp2'}, 'tmp1'),
])
def test_the_defaults_follow_the_interim_folder_as_production_resolves_it(tmp_path, settings, env, interim):
    files = [name.replace('data/tmp', interim, 1) for name in INPUTS]
    code, output = snakemake(workspace(tmp_path, 'a:\n  ref_level: x\n', settings, files=files), 'de_all', env=env)
    assert code == 0, output
    (command,) = engine_commands(output)
    assert f'--counts={interim}/smallrna/bfq/exprs/mir_counts.tsv --features={interim}/smallrna/bfq/exprs/mir_features.tsv ' in command
    assert f'--samples={interim}/sample_info.tsv --results={interim}/smallrna/analysis/de/a/results.tsv ' in command


@pytest.mark.parametrize('project, secret, image', [
    (None, None, 'docker://' + yaml.safe_load((ROOT / 'docker.config').read_text())['docker']['r-analysis']),
    ('example/r-analysis:project', None, 'docker://example/r-analysis:project'),
    (None, 'example/r-analysis:secret', 'docker://example/r-analysis:secret'),
    ('example/r-analysis:project', 'example/r-analysis:secret', 'docker://example/r-analysis:project'),
])
def test_the_image_is_chosen_in_productions_order(tmp_path, project, secret, image):
    """The configuration's docker: entries, then the GCF_SECRET file's, main.config's and docker.config's
    (docs/configuration.md)."""
    work = workspace(tmp_path, 'a:\n  ref_level: x\n', {'docker': {'r-analysis': project}} if project else None)
    env = {}
    if secret:
        (tmp_path / 'secret.yaml').write_text(yaml.safe_dump({'docker': {'r-analysis': secret}, 'token': 'x'}))
        env['GCF_SECRET'] = str(tmp_path / 'secret.yaml')
    (work / 'probe.smk').write_text(f'include: {str(ENTRY)!r}\nprint("image: docker://" + DE_IMAGE)\n')  # no Apptainer needed
    code, output = snakemake(work, 'de_all', '-s', 'probe.smk', '--configfile', 'config.yaml', entry=False, env=env)
    assert code == 0, output
    assert f'image: {image}\n' in output


def test_kit_entries_and_shared_defaults_set_no_image():
    """The entry selects no kit: an image in a libprep.config entry would be missed. main.config is read."""
    def images(value):
        if isinstance(value, dict):
            return ('docker' in value) + sum(images(v) for v in value.values())
        return sum(images(v) for v in value) if isinstance(value, list) else 0
    assert images(yaml.safe_load((ROOT / 'libprep.config').read_text())) == 0


def test_production_neither_reads_models_nor_plans_an_analysis(tmp_path):
    work = production_project(tmp_path, update=lambda s: s.update(models_file='missing.yaml', models=['not', 'a', 'mapping'],
                                                                 de_samples=None, de_dir='{x}'))
    code, output = snakemake(work, 'multiqc_report', entry=False)
    assert code == 0, output
    assert 'smallrna_de' not in output


@pytest.mark.parametrize('models, settings, message', [
    ('a:\n  ref_level: x\n', {'models': {'a': {'ref_level': 'y'}}},
     'model a defined both in models: of the configuration and in models.yaml (models_file): keep one'),
    ('a:\n  ref_level: x\n  results: elsewhere.tsv\n', None, 'model a: results is set by the rule itself, not by a model'),
    (None, None, 'de_all: no models; give them in models: or in the file models_file: names (in a project: --configfile config.yaml)'),
    ('a:\n  ref_level: x\n', {'de_samples': None}, "de_samples: give a file or folder name, not None"),
    ('a:\n  ref_level: x\n', {'de_dir': 5}, 'de_dir: give a file or folder name, not 5'),
    ('a:\n  ref_level: x\n', {'de_samples': 'sheets/{model}.tsv'}, "de_samples: 'sheets/{model}.tsv': give a literal name, without { or }"),
])
def test_a_setting_error_stops_the_analysis_call(tmp_path, models, settings, message):
    code, output = snakemake(workspace(tmp_path, models, settings), 'de_all')
    assert code != 0
    assert message in output


# --- the engine -------------------------------------------------------------------------------------------------------

needs_r = pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript with edgeR, limma and jsonlite (the r-analysis image)')
N, DIFFERENT = 120, 12


def write_data(path, design, seed=1, shift=1.5):
    """Synthetic miRNA tables: negative binomial counts, a fifth of the nonzero ones fractional (a shared read), the first
    DIFFERENT features higher in `treated` (and `high`), a subject effect, and two arm features with zeros only.
    `design`: (sample, condition, subject, batch) tuples."""
    rng = np.random.default_rng(seed)
    base = rng.lognormal(4, 1.2, N)
    subjects = sorted({d[2] for d in design})
    effect = {s: rng.normal(0, 0.4, N) for s in subjects}
    path.mkdir(parents=True, exist_ok=True)
    with open(path / 'sample_info.tsv', 'w') as fh:
        fh.write('Sample_ID\tSample_Group\tsubject\tbatch\n' + ''.join('\t'.join(d) + '\n' for d in design))
    names = [f'mir-{i}' for i in range(N)]
    with open(path / 'mir_counts.tsv', 'w') as fh:
        fh.write('mirna_id\t' + '\t'.join(d[0] for d in design) + '\n')
        for j, name in enumerate(names):
            row = []
            for sample, condition, subject, _ in design:
                mu = base[j] * np.exp(effect[subject][j]) * (2 ** shift if condition in ('treated', 'high') and j < DIFFERENT else 1)
                k = int(rng.negative_binomial(10, 10 / (10 + mu)))
                row.append(k + 0.5 if k and rng.random() < 0.2 else k)
            fh.write(name + '\t' + '\t'.join(f'{v:g}' for v in row) + '\n')
        for arm in ('arm-1-5p', 'arm-2-3p'):
            fh.write(arm + '\t' + '\t'.join('0' for _ in design) + '\n')
    with open(path / 'mir_features.tsv', 'w') as fh:
        fh.write('mirna_id\tcounted_in\n' + ''.join(f'{n}\tall\n' for n in names) + 'arm-1-5p\tall_forms\narm-2-3p\tall_forms\n')
    return path


def paired(n=6):
    return [(f'S{2 * i + j + 1:02d}', c, f'p{i + 1}', f'b{i % 2 + 1}') for i in range(n) for j, c in enumerate(('control', 'treated'))]


def between():
    """Three subjects per condition, two samples of each: the condition varies between subjects."""
    return [(f'S{6 * g + 2 * i + r + 1:02d}', c, f'{c[0]}{i + 1}', f'b{r + 1}') for g, c in enumerate(('control', 'treated'))
            for i in range(3) for r in range(2)]


DEFAULTS = {'condition': 'Sample_Group', 'method': 'limma-voom', 'normalization': 'tmmwsp', 'filter': 'filterByExpr',
            'alpha': '0.05', 'adjust': 'BH', 'lfc': '0'}


def engine(data, out='out', raw=None, **model):
    """Run de.R on `data` with the model over DEFAULTS (a value None drops the flag); `raw` replaces all arguments."""
    flags = {**DEFAULTS, **model}
    args = raw if raw is not None else (
        [f'--name=m', f'--counts={data}/mir_counts.tsv', f'--features={data}/mir_features.tsv', f'--samples={data}/sample_info.tsv',
         f'--results={data}/{out}/results.tsv', f'--volcano={data}/{out}/volcano.pdf', f'--record={data}/{out}/record.json']
        + [f'--{k}={v}' for k, v in sorted(flags.items()) if v is not None])
    result = subprocess.run([os.environ['DE_RSCRIPT'], str(ENGINE)] + args, cwd=data, capture_output=True, text=True, timeout=300)
    return result.returncode, result.stderr


def outputs(data, out='out'):
    with open(data / out / 'results.tsv') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    with open(data / out / 'record.json') as fh:
        return rows, json.load(fh)


@needs_r
def test_the_record_names_each_input_as_given_as_read_and_by_content(tmp_path):
    """A project's delivered tables are links to the route's export (#656): the record keeps the route through the
    resolved path, and the content through its MD5."""
    data = write_data(tmp_path / 'd', paired())
    export = data / 'quant' / 'unitas' / 'export'
    export.mkdir(parents=True)
    (data / 'mir_counts.tsv').rename(export / 'mir_counts.tsv')
    (data / 'mir_counts.tsv').symlink_to(Path('quant', 'unitas', 'export', 'mir_counts.tsv'))
    code, err = engine(data, ref_level='control', block='subject')
    assert code == 0, err
    _, record = outputs(data)
    for name in ('counts', 'features', 'samples'):
        given = record['inputs'][name]['path']
        assert record['inputs'][name]['md5'] == hashlib.md5((data / given).read_bytes()).hexdigest()
        assert record['inputs'][name]['resolved'] == str((data / given).resolve())
    assert record['inputs']['counts']['resolved'] == str(export.resolve() / 'mir_counts.tsv')


@needs_r
def test_pairs_get_a_fixed_subject_term_and_the_differences_are_found(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, ref_level='control', block='subject')
    assert code == 0, err
    rows, record = outputs(data)
    assert record['design']['block_handling'] == 'fixed term'
    assert record['design']['columns'][:2] == ['control', 'treated'] and 'subjectp2' in record['design']['columns']
    assert {r['contrast'] for r in rows} == {'treated - control'}
    assert not {r['mirna_id'] for r in rows} & {'arm-1-5p', 'arm-2-3p'}
    assert record['features']['in_table'] == N + 2 and record['features']['countable'] == N
    called = {r['mirna_id'] for r in rows if r['significant'] == 'TRUE'}
    truth = {f'mir-{i}' for i in range(DIFFERENT)}
    assert len(called & truth) >= DIFFERENT - 2 and len(called - truth) <= 1
    with open(data / 'mir_counts.tsv') as fh:
        table = list(csv.reader(fh, delimiter='\t'))
    sums = [sum(float(row[i]) for row in table[1:]) for i in range(1, len(table[0]))]
    assert record['library_size']['values'] == dict(zip(table[0][1:], sums))
    assert record['versions']['limma'] and record['versions']['edgeR']
    assert (data / 'out' / 'volcano.pdf').read_bytes()[:4] == b'%PDF'


@needs_r
def test_repeated_samples_of_subjects_use_the_correlation_within_blocks(tmp_path):
    data = write_data(tmp_path / 'd', between())
    code, err = engine(data, ref_level='control', block='subject')
    assert code == 0, err
    _, record = outputs(data)
    assert record['design']['block_handling'] == 'duplicateCorrelation'
    assert isinstance(record['design']['consensus_correlation'], float)
    assert record['design']['columns'] == ['control', 'treated']


@needs_r
def test_a_design_that_mixes_pairs_and_single_blocks_stops(tmp_path):
    design = paired()[:-1]  # p6 has a control only
    code, err = engine(write_data(tmp_path / 'd', design), ref_level='control', block='subject')
    assert code == 1
    assert '--block=subject: 5 blocks hold several levels of' in err and '1 hold one' in err


@needs_r
def test_three_levels_default_and_explicit_contrasts_and_treat(tmp_path):
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'low', 'high')) for i in range(4)]
    data = write_data(tmp_path / 'd', design)
    code, err = engine(data, ref_level='control', covariates='batch')
    assert code == 0, err
    rows, record = outputs(data)
    assert record['contrasts'] == ['high - control', 'low - control']
    assert 'batchb2' in record['design']['columns']
    code, err = engine(data, out='explicit', ref_level='control', contrasts='(low + high)/2 - control,high - low', lfc='0.5', adjust='holm')
    assert code == 0, err
    rows, record = outputs(data, 'explicit')
    assert record['contrasts'] == ['(low + high)/2 - control', 'high - low']
    assert len(rows) == 2 * record['features']['tested']


@needs_r
@pytest.mark.parametrize('model, message', [
    ({'level': 'control'}, 'unknown flag --level'),
    ({'ref_level': 'Control'}, "--ref_level=Control is not a value of 'Sample_Group' (control, treated)"),
    ({'exclude': 'S01,S03,S05,S07,S09,S11'}, '--ref_level=control has no samples in the counts after --subset and --exclude'),
    ({'contrasts': 'treated - placebo'}, "--contrasts: placebo is not a level of 'Sample_Group'"),
    ({'subset': "batch == 'b1'", 'contrasts': 'treated - control', 'exclude': 'S02'}, None),
    ({'subset': 'batch'}, "--subset=batch: must give TRUE or FALSE for every sample"),
    ({'alpha': 'Inf'}, '--alpha=Inf must be a finite number between 0 and 1'),
    ({'lfc': '-1'}, '--lfc=-1 must be a finite number of at least 0'),
    ({'method': 'deseq2'}, '--method=deseq2: this engine fits limma-voom'),
    ({'filter': 'counts', 'min_count': '5'}, '--filter=counts needs --min_samples'),
    ({'min_count': '5'}, '--min_count is used only with --filter=counts'),
    ({'formula': '~ Sample_Group * batch'}, "the term 'Sample_Group:batch' combines the condition with another variable"),
    ({'formula': '~ batch', 'covariates': 'batch'}, '--formula replaces --covariates: give one of them'),
    ({'formula': '~ `Sample_Group` + batch'}, None),
    ({'formula': '~ 0 + Sample_Group + batch'}, None),
    ({'formula': '~ batch'}, "--formula=~ batch: the formula must contain the condition 'Sample_Group' as a term of its own"),
    ({'formula': '~ factor(Sample_Group) + batch'}, "the term 'factor(Sample_Group)' transforms the condition"),
    ({'formula': '~ I(Sample_Group)'}, "the term 'I(Sample_Group)' transforms the condition"),
    ({'formula': '~ Sample_Group + offset(batch)'}, 'offset() is not supported'),
    ({'formula': '~ Sample_Group + stats::offset(batch)'}, 'offset() is not supported'),
    ({'formula': "~ Sample_Group + I((batch == 'b1') | (subject == 'p1'))"}, None),
    ({'formula': '~ Sample_Group + (1 | subject)'}, 'random-effect terms are not supported; use --block'),
    ({'formula': '~ Sample_Group + (1 || subject)'}, 'random-effect terms are not supported; use --block'),
    ({'formula': '~ .'}, "'.' is not supported: name the variables"),
    ({'covariates': 'tissue'}, "--covariates: 'tissue' is not a sample-sheet column"),
    ({'normalization': None}, 'missing --normalization'),
])
def test_the_engine_checks_its_arguments(tmp_path, model, message):
    code, err = engine(write_data(tmp_path / 'd', paired()), **{'ref_level': 'control', **model})
    if message is None:
        assert code == 0, err
    else:
        assert code == 1, err
        assert message in err


@needs_r
def test_contrasts_name_levels_that_are_r_names_while_other_levels_need_not_be(tmp_path):
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'treated', 'CTRL/G1')) for i in range(4)]
    data = write_data(tmp_path / 'd', design)
    code, err = engine(data, ref_level='control', contrasts='treated - control')
    assert code == 0, err
    rows, record = outputs(data)
    assert record['contrasts'] == ['treated - control'] and {r['contrast'] for r in rows} == {'treated - control'}
    code, err = engine(data, out='default', ref_level='control')
    assert code == 0, err
    assert outputs(data, 'default')[1]['contrasts'] == ['CTRL/G1 - control', 'treated - control']
    code, err = engine(data, out='bad', ref_level='control', contrasts='CTRL/G1 - control')
    assert code == 1
    assert "--contrasts: CTRL is not a level of 'Sample_Group'" in err and 'the levels CTRL/G1 are not R names' in err


@needs_r
def test_a_covariate_nested_in_the_condition_cannot_be_estimated(tmp_path):
    code, err = engine(write_data(tmp_path / 'd', between()), ref_level='control', covariates='subject')
    assert code == 1
    assert 'the design cannot be estimated: ' in err and 'depend on other columns' in err


@needs_r
def test_a_used_sample_without_a_condition_value_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    sheet = (data / 'sample_info.tsv').read_text().replace('S03\tcontrol', 'S03\t')
    (data / 'sample_info.tsv').write_text(sheet)
    code, err = engine(data, ref_level='control')
    assert code == 1 and "'Sample_Group' has no value for S03: leave them out with --exclude or --subset" in err
    code, err = engine(data, ref_level='control', exclude='S03')
    assert code == 0, err


@needs_r
def test_flags_must_be_exact_given_once_and_not_empty(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, raw=['--ref_level', 'control'])
    assert code == 1 and "'--ref_level' is not --<key>=<value>" in err
    code, err = engine(data, raw=['--alpha=0.05', '--alpha=0.1'])
    assert code == 1 and '--alpha is given twice' in err
    code, err = engine(data, ref_level='control', exclude='')
    assert code == 1 and '--exclude has an empty value: leave the flag out instead' in err


def rename_level(data, old, new):
    sheet = (data / 'sample_info.tsv').read_text().replace(f'\t{old}\t', f'\t{new}\t')
    (data / 'sample_info.tsv').write_text(sheet)


@needs_r
@pytest.mark.parametrize('level', ['batchb2', '..column1', 'coef3'])
def test_a_level_named_like_a_design_column_tests_the_same_coefficients(tmp_path, level):
    """A condition level that shares its name with a covariate's column (batchb2), an internal coefficient name or a
    former placeholder gives the same results as when it is called treated."""
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, out='treated', ref_level='control', covariates='batch')
    assert code == 0, err
    expected = [(r['mirna_id'], r['logFC'], r['P.Value']) for r in outputs(data, 'treated')[0]]
    rename_level(data, 'treated', level)
    for out, contrasts in (('default', None), ('explicit', f'{level} - control')):
        code, err = engine(data, out=out, ref_level='control', covariates='batch', contrasts=contrasts)
        assert code == 0, err
        rows, record = outputs(data, out)
        assert record['design']['columns'] == ['control', level, 'batchb2']
        assert [(r['mirna_id'], r['logFC'], r['P.Value']) for r in rows] == expected


@needs_r
def test_a_contrast_must_be_a_difference_between_levels(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, ref_level='control', contrasts='treated')
    assert code == 1 and '--contrasts: treated: not a difference between levels (its weights sum to 1)' in err
    code, err = engine(data, ref_level='control', contrasts='treated - control,treated - control')
    assert code == 1 and '--contrasts: treated - control is there twice' in err


@needs_r
def test_a_block_column_named_like_the_internal_condition_stays_a_fixed_term(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    sheet = (data / 'sample_info.tsv').read_text().replace('\tsubject\t', '\t.condition\t')
    (data / 'sample_info.tsv').write_text(sheet)
    code, err = engine(data, ref_level='control', block='.condition')
    assert code == 0, err
    _, record = outputs(data)
    assert record['design']['block_handling'] == 'fixed term' and len(record['design']['columns']) == 7


@needs_r
def test_quoted_fields_are_read_as_pandas_writes_them(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    rename_level(data, 'control', '"say ""hi"""')  # pandas' to_csv quotes a field holding a quote and doubles it
    code, err = engine(data, ref_level='say "hi"')
    assert code == 0, err
    assert outputs(data)[1]['contrasts'] == ['treated - say "hi"']


@needs_r
def test_sample_ids_stay_text_in_subset(tmp_path):
    data = write_data(tmp_path / 'd', [(f'{i:02d}',) + d[1:] for i, d in enumerate(paired(), 1)])
    code, err = engine(data, ref_level='control', subset="Sample_ID != '01' & Sample_ID != '02'")
    assert code == 0, err
    assert outputs(data)[1]['samples']['removed_by_subset'] == ['01', '02']


@needs_r
def test_a_count_column_or_feature_given_twice_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    lines = (data / 'mir_counts.tsv').read_text().splitlines()
    (data / 'mir_counts.tsv').write_text('\n'.join([lines[0].replace('S02', 'S01')] + lines[1:]) + '\n')
    code, err = engine(data, ref_level='control')
    assert code == 1 and 'mir_counts.tsv: S01 there twice' in err
    (data / 'mir_counts.tsv').write_text('\n'.join(lines + [lines[1]]) + '\n')
    code, err = engine(data, ref_level='control')
    assert code == 1 and 'mir_counts.tsv: mir-0 there twice' in err


@needs_r
def test_the_record_names_the_engine(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    assert engine(data, ref_level='control')[0] == 0
    assert outputs(data)[1]['engine'] == {'path': str(ENGINE), 'md5': hashlib.md5(ENGINE.read_bytes()).hexdigest()}


def set_column(data, name, values):
    """Add or replace a sample-sheet column, `values` in the sheet's row order."""
    lines = (data / 'sample_info.tsv').read_text().splitlines()
    header = lines[0].split('\t')
    rows = [line.split('\t') for line in lines[1:]]
    if name in header:
        i = header.index(name)
        for row, value in zip(rows, values):
            row[i] = value
    else:
        header.append(name)
        for row, value in zip(rows, values):
            row.append(value)
    (data / 'sample_info.tsv').write_text('\n'.join('\t'.join(r) for r in [header] + rows) + '\n')


@needs_r
def test_a_numeric_coded_covariate_is_a_factor(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'batch', ['1', '2', '3'] * 4)
    code, err = engine(data, ref_level='control', covariates='batch')
    assert code == 0, err
    assert outputs(data)[1]['design']['columns'] == ['control', 'treated', 'batch2', 'batch3']


AGES = ['10', '2', '30', '4', '50', '6', '7', '80', '9', '11', '25', '3']


@needs_r
def test_a_slope_written_in_the_formula_converts_the_values_not_factor_codes(tmp_path):
    """as.numeric(age) and as.numeric(age + 100) span the same design, so the condition's log fold changes are equal. The
    two columns' text sorts in different orders, so factor codes would span different designs and differ. (The
    t-statistics differ slightly: contrasts.fit's standard errors are approximate when precision weights meet a
    non-orthogonal design, and the approximation depends on the parametrization.)"""
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES)
    set_column(data, 'age_shifted', [str(int(a) + 100) for a in AGES])
    results = {}
    for column in ('age', 'age_shifted'):
        code, err = engine(data, out=column, ref_level='control', formula=f'~ Sample_Group + as.numeric({column})')
        assert code == 0, err
        rows, record = outputs(data, column)
        assert record['design']['columns'] == ['control', 'treated', f'as.numeric({column})']
        assert record['samples']['used'] == [d[0] for d in paired()]
        results[column] = {r['mirna_id']: float(r['logFC']) for r in rows}
    assert results['age'].keys() == results['age_shifted'].keys()
    for mirna, lfc in results['age'].items():
        assert lfc == pytest.approx(results['age_shifted'][mirna], rel=1e-9, abs=1e-9)
    code, err = engine(data, out='factor', ref_level='control', formula='~ Sample_Group + age')
    assert code == 1 and 'the design cannot be estimated' in err  # without as.numeric, age is a factor of 12 levels


@needs_r
@pytest.mark.parametrize('value, message', [
    ('abc', 'the design has no usable value for S03 (NAs introduced by coercion'),
    ('NA', 'the design has no usable value for S03'),
    ('', "'age' has no value for S03"),
])
def test_a_value_the_formula_cannot_use_stops_instead_of_dropping_the_sample(tmp_path, value, message):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES[:2] + [value] + AGES[3:])
    code, err = engine(data, ref_level='control', formula='~ Sample_Group + as.numeric(age)')
    assert code == 1 and message in err


def drop_count_columns(data, samples):
    lines = [line.split('\t') for line in (data / 'mir_counts.tsv').read_text().splitlines()]
    keep = [i for i, name in enumerate(lines[0]) if name not in samples]
    (data / 'mir_counts.tsv').write_text(''.join('\t'.join(row[i] for i in keep) + '\n' for row in lines))


@needs_r
def test_sheet_samples_the_route_did_not_count_are_left_out_and_recorded(tmp_path):
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'low', 'high')) for i in range(4)]
    data = write_data(tmp_path / 'd', design)
    drop_count_columns(data, {'S03'})
    code, err = engine(data, ref_level='control')
    assert code == 0, err
    record = outputs(data)[1]
    assert record['samples']['not_in_input'] == ['S03'] and 'S03' not in record['samples']['used']
    assert len(record['samples']['used']) == 11
    drop_count_columns(data, {'S09', 'S10', 'S11', 'S12'})  # every sample of 'high'
    code, err = engine(data, out='no_high', ref_level='control')
    assert code == 0, err
    record = outputs(data, 'no_high')[1]
    assert record['contrasts'] == ['low - control'] and record['samples']['not_in_input'] == ['S03', 'S09', 'S10', 'S11', 'S12']
    code, err = engine(data, out='bad', ref_level='control', contrasts='high - control')
    assert code == 1 and 'high has no samples in the counts after --subset and --exclude' in err


@needs_r
def test_a_counted_sample_missing_from_the_sheet_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    lines = (data / 'sample_info.tsv').read_text().splitlines()
    (data / 'sample_info.tsv').write_text('\n'.join(lines[:-1]) + '\n')
    code, err = engine(data, ref_level='control')
    assert code == 1 and 'mir_counts.tsv not in' in err and 'sample_info.tsv: S12' in err


@needs_r
def test_a_condition_named_like_an_interaction_must_be_quoted(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    groups = [d[1] for d in paired()]
    set_column(data, 'treatment:visit', groups)
    set_column(data, 'treatment', groups)
    set_column(data, 'visit', ['v1', 'v2', 'v3'] * 4)
    code, err = engine(data, condition='treatment:visit', ref_level='control', formula='~ treatment:visit')
    assert code == 1 and "the formula must contain the condition 'treatment:visit' as a term of its own" in err
    code, err = engine(data, out='quoted', condition='treatment:visit', ref_level='control', formula='~ `treatment:visit`')
    assert code == 0, err


@needs_r
def test_a_value_that_is_not_finite_in_the_design_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES[:2] + ['0'] + AGES[3:])
    code, err = engine(data, ref_level='control', formula='~ Sample_Group + log(as.numeric(age))')
    assert code == 1 and 'the design has a value that is not finite for S03' in err


@needs_r
def test_subset_types_come_from_the_whole_sheet(tmp_path):
    """'other' (an uncounted sample's value) keeps batch text, so batch != '01' removes the '01' samples; inferred from
    the counted samples alone, '01' and '1' would both become the number 1 and nothing would be removed."""
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'batch', ['01', '01', '1', '1'] * 2 + ['01', '01', 'other', 'other'])
    drop_count_columns(data, {'S11', 'S12'})
    code, err = engine(data, ref_level='control', subset="batch != '01'")
    assert code == 0, err
    record = outputs(data)[1]
    assert record['samples']['removed_by_subset'] == ['S01', 'S02', 'S05', 'S06', 'S09', 'S10']
