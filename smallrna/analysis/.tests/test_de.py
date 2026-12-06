"""Differential expression (#564): the analysis entry smallrna/analysis/de.smk, in dry runs in a bare workspace (#656).
The engine's tests are in test_de_engine.py."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
ENTRY = ROOT / 'smallrna' / 'analysis' / 'de.smk'
ENGINE = ROOT / 'smallrna' / 'analysis' / 'scripts' / 'de.R'


# --- the entry ---------------------------------------------------------------------------------------------------------

INPUTS = ('data/tmp/smallrna/bfq/exprs/unitas.h5mu',)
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
    """The model arguments are those the entry passed before #656; the input is the delivered object (#564)."""
    models = ('groups:\n  ref_level: CTRL/G1/StrainX\n  covariates: [Sample_Biosource]\n'
              'strain:\n  condition: Sample_Group\n  ref_level: "100/2/G1/A/StrainY"\n  lfc: 0.5\n  exclude: [SR01]\n')
    code, output = snakemake(workspace(tmp_path, models), 'de_all')
    assert code == 0, output
    io = ("{engine} --name={m} --object=data/tmp/smallrna/bfq/exprs/unitas.h5mu "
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


def test_a_missing_object_stops_the_call_and_plans_no_producer(tmp_path):
    work = workspace(tmp_path, 'a:\n  ref_level: x\n', files=[])
    code, output = snakemake(work, 'de_all')
    assert code != 0
    assert 'Missing input files for rule smallrna_de' in output and INPUTS[0] in output, output
    assert 'Job stats' not in output


def test_a_named_object_and_output_folder(tmp_path):
    """A workspace outside a project, reading a delivery's object."""
    files = ('delivery/exprs/biocore.h5mu',)
    settings = dict(de_object=files[0], de_dir='results/de')
    code, output = snakemake(workspace(tmp_path, 'a:\n  ref_level: x\n', settings, files=files), 'de_all')
    assert code == 0, output
    assert engine_commands(output) == [
        f'{ENGINE} --name=a --object=delivery/exprs/biocore.h5mu '
        '--results=results/de/a/results.tsv --volcano=results/de/a/volcano.pdf --record=results/de/a/record.json '
        '--adjust=BH --alpha=0.05 --condition=Sample_Group --filter=filterByExpr --lfc=0 --method=limma-voom '
        '--normalization=tmmwsp --ref_level=x > results/de/a/de.log 2>&1']


@pytest.mark.parametrize('project, secret, route', [(None, None, 'unitas'), ('biocore', None, 'biocore'), (None, 'biocore', 'biocore'),
                                                    ('unitas', 'biocore', 'unitas'), (' biocore ', None, 'biocore')])
def test_the_default_object_is_the_delivered_routes_in_productions_order(tmp_path, project, secret, route):
    """quant.method of the configuration, then the GCF_SECRET file's, main.config's and smallrna.config's (unitas)."""
    files = [f'data/tmp/smallrna/bfq/exprs/{route}.h5mu']
    work = workspace(tmp_path, 'a:\n  ref_level: x\n', {'quant': {'method': project}} if project else None, files=files)
    env = {}
    if secret:
        (tmp_path / 'secret.yaml').write_text(yaml.safe_dump({'quant': {'method': secret}, 'token': 'x'}))
        env['GCF_SECRET'] = str(tmp_path / 'secret.yaml')
    code, output = snakemake(work, 'de_all', env=env)
    assert code == 0, output
    (command,) = engine_commands(output)
    assert f' --object={files[0]} ' in command


def test_several_routes_need_a_named_object(tmp_path):
    """Delivery takes one route; with several in quant.method the analysis cannot tell which object, unless named."""
    settings = {'quant': {'method': 'unitas, biocore'}}
    code, output = snakemake(workspace(tmp_path, 'a:\n  ref_level: x\n', settings), 'de_all')
    assert code != 0 and "quant.method is 'unitas, biocore': the analysis reads the object of the one delivered route" in output, output
    files = ('delivery/exprs/biocore.h5mu',)
    code, output = snakemake(workspace(tmp_path / 'named', 'a:\n  ref_level: x\n', dict(settings, de_object=files[0]), files=files), 'de_all')
    assert code == 0, output


@pytest.mark.parametrize('key', ['de_counts', 'de_features', 'de_samples'])
def test_the_retired_table_keys_stop_the_call(tmp_path, key):
    code, output = snakemake(workspace(tmp_path, 'a:\n  ref_level: x\n', {key: 'table.tsv'}), 'de_all')
    assert code != 0
    assert f'{key}: the analysis reads the delivered object since #564; name it with de_object' in output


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
    assert f'--object={interim}/smallrna/bfq/exprs/unitas.h5mu --results={interim}/smallrna/analysis/de/a/results.tsv ' in command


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


def test_kit_entries_set_no_image_and_no_small_rna_route():
    """The entry selects no kit: an image in a libprep.config entry, or a small-RNA kit's quant.method, would be missed.
    main.config is read."""
    def images(value):
        if isinstance(value, dict):
            return ('docker' in value) + sum(images(v) for v in value.values())
        return sum(images(v) for v in value) if isinstance(value, list) else 0
    kits = yaml.safe_load((ROOT / 'libprep.config').read_text())
    assert images(kits) == 0
    small_rna = [name for name, kit in kits.items() if isinstance(kit, dict) and kit.get('workflow') == 'smallrna']
    assert small_rna and not [name for name in small_rna if 'method' in (kits[name].get('quant') or {})]


def test_production_neither_reads_models_nor_plans_an_analysis(tmp_path):
    work = production_project(tmp_path, update=lambda s: s.update(models_file='missing.yaml', models=['not', 'a', 'mapping'],
                                                                 de_object=None, de_counts='x.tsv', de_dir='{x}'))
    code, output = snakemake(work, 'multiqc_report', entry=False)
    assert code == 0, output
    assert 'smallrna_de' not in output


@pytest.mark.parametrize('models, settings, message', [
    ('a:\n  ref_level: x\n', {'models': {'a': {'ref_level': 'y'}}},
     'model a defined both in models: of the configuration and in models.yaml (models_file): keep one'),
    ('a:\n  ref_level: x\n  results: elsewhere.tsv\n', None, 'model a: results is set by the rule itself, not by a model'),
    (None, None, 'de_all: no models; give them in models: or in the file models_file: names (in a project: --configfile config.yaml)'),
    ('a:\n  ref_level: x\n', {'de_object': None}, "de_object: give a file or folder name, not None"),
    ('a:\n  ref_level: x\n', {'de_dir': 5}, 'de_dir: give a file or folder name, not 5'),
    ('a:\n  ref_level: x\n', {'de_object': 'objects/{model}.h5mu'}, "de_object: 'objects/{model}.h5mu': give a literal name, without { or }"),
])
def test_a_setting_error_stops_the_analysis_call(tmp_path, models, settings, message):
    code, output = snakemake(workspace(tmp_path, models, settings), 'de_all')
    assert code != 0
    assert message in output
