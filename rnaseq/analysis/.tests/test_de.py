"""rnaseq's differential expression entry, rnaseq/analysis/de.smk, in dry runs in a bare workspace (docs/models.md). The
engine's tests are in test_de_engine.py."""
import os
from pathlib import Path
import subprocess
import sys

import yaml

ROOT = Path(__file__).resolve().parents[3]
ENTRY = ROOT / 'rnaseq' / 'analysis' / 'de.smk'
OBJECT = 'data/tmp/rnaseq/bfq/exprs/{}.h5mu'.format(yaml.safe_load((ROOT / 'rnaseq/rnaseq.config').read_text())['quant']['method'].strip())
OUT = 'data/tmp/rnaseq/analysis/de'


def dry_run(tmp_path, models, *targets, settings=None, files=(OBJECT,)):
    """A workspace holding only a configuration, the models and the input files, then a dry run in it."""
    for name in files:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text('x\n')
    (tmp_path / 'models.yaml').write_text(models)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump({'models_file': 'models.yaml', **(settings or {})}))
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    command = [str(Path(sys.executable).with_name('snakemake')), '-s', str(ENTRY), '--configfile', 'config.yaml', '--cores', '1', '-n', '-p']
    result = subprocess.run(command + list(targets or ['de_all']), cwd=tmp_path, env=env, capture_output=True, text=True, timeout=180)
    return result.returncode, result.stdout + result.stderr


def test_each_model_runs_under_its_own_method_with_its_arguments_over_the_defaults(tmp_path):
    code, out = dry_run(tmp_path, 'groups:\n  ref_level: short\n  batch: [Batch, Lane]\nde2:\n  ref_level: short\n  method: deseq2\n'
                                  'qlf:\n  ref_level: short\n  method: edger-qlf\n  lfc: 1\n')
    assert code == 0, out
    commands = sorted(line.split('Rscript ', 1)[1] for line in out.splitlines() if 'de.R --name=' in line)
    script = ROOT / 'rnaseq/analysis/scripts/de.R'
    expected = {'de2': ('deseq2', '--adjust=BH --alpha=0.05 --condition=Sample_Group --feature=gene --lfc=0 --method=deseq2 --ref_level=short'),
                'groups': ('limma-voom', '--adjust=BH --alpha=0.05 --batch=Batch,Lane --condition=Sample_Group --feature=gene --lfc=0 --method=limma-voom --ref_level=short'),
                'qlf': ('edger-qlf', '--adjust=BH --alpha=0.05 --condition=Sample_Group --feature=gene --lfc=1 --method=edger-qlf --ref_level=short')}
    assert commands == ['{} --name={} --object={} --results={d}/results.tsv --volcano={d}/volcano.pdf --record={d}/record.json {} > {d}/de.log 2>&1'.format(
        script, name, OBJECT, args, d='{}/{}/{}'.format(OUT, name, method)) for name, (method, args) in sorted(expected.items())]
    for rule in ('rnaseq_de_limma_voom', 'rnaseq_de_edger_qlf', 'rnaseq_de_deseq2'):
        assert 'rule {}:'.format(rule) in out


def test_a_target_under_another_method_than_the_models_stops_naming_its_folder(tmp_path):
    code, out = dry_run(tmp_path, 'm:\n  ref_level: short\n', OUT + '/m/deseq2/results.tsv')
    assert code != 0 and 'model m has method limma-voom, not deseq2: its results are under {}/m/limma-voom'.format(OUT) in out, out


def test_an_unknown_method_stops_when_the_call_is_planned(tmp_path):
    code, out = dry_run(tmp_path, 'm:\n  ref_level: short\n  method: edger-exact\n')
    assert code != 0 and "model m: method: 'edger-exact': give one of limma-voom, edger-qlf, deseq2" in out, out


def test_the_input_and_output_folder_are_keys_and_a_missing_input_stops(tmp_path):
    code, out = dry_run(tmp_path, 'm:\n  ref_level: short\n', settings={'de_object': 'delivery/salmon.h5mu', 'de_dir': 'results'}, files=())
    assert code != 0 and 'delivery/salmon.h5mu' in out and 'Missing input files' in out, out
    code, out = dry_run(tmp_path, 'm:\n  ref_level: short\n', settings={'de_object': OBJECT, 'de_dir': 'results'})
    assert code == 0 and 'results/m/limma-voom/results.tsv' in out, out


def test_each_method_runs_in_its_image(tmp_path):
    (tmp_path / 'config.yaml').write_text('{}\n')
    (tmp_path / 'probe.smk').write_text(f'include: {str(ENTRY)!r}\n'  # no Apptainer needed
                                        'print("images:", *(workflow.get_rule(r).container_img for r in ("rnaseq_de_limma_voom", "rnaseq_de_edger_qlf", "rnaseq_de_deseq2")))\n')
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-s', 'probe.smk', '--configfile', 'config.yaml', '-n', '--cores', '1'],
                            cwd=tmp_path, env={k: v for k, v in os.environ.items() if not k.startswith('GCF_')}, capture_output=True, text=True, timeout=180)
    docker = yaml.safe_load((ROOT / 'docker.config').read_text())['docker']
    assert 'images: docker://{0} docker://{0} docker://{1}\n'.format(docker['r-analysis'], docker['deseq2']) in result.stdout, result.stdout + result.stderr


QUANT = 'data/tmp/rnaseq/quant/{}'.format(OBJECT.rsplit('/', 1)[1][:-len('.h5mu')])


def test_a_transcript_model_reads_the_salmon_folders_when_its_method_divides_by_their_draws(tmp_path):
    code, out = dry_run(tmp_path, 'tx:\n  ref_level: short\n  feature: transcript\ntx2:\n  ref_level: short\n  feature: transcript\n  method: deseq2\n',
                        files=(OBJECT, QUANT + '/S1/quant.sf'))
    assert code == 0, out
    commands = {line.split('--name=', 1)[1].split()[0]: line for line in out.splitlines() if 'de.R --name=' in line}
    assert '--record={0}/tx/limma-voom/record.json --quant={1} --adjust=BH'.format(OUT, QUANT) in commands['tx'] and '--feature=transcript' in commands['tx']
    assert '--quant' not in commands['tx2'] and '--feature=transcript' in commands['tx2']


def test_the_salmon_folders_are_a_key_a_missing_one_stops_and_an_unknown_feature_stops_when_planned(tmp_path):
    code, out = dry_run(tmp_path, 'tx:\n  ref_level: short\n  feature: transcript\n', settings={'de_quant': 'salmon_folders'})
    assert code != 0 and 'salmon_folders' in out and 'Missing input files' in out, out
    code, out = dry_run(tmp_path, 'tx:\n  ref_level: short\n  feature: isoform\n')
    assert code != 0 and "model tx: feature: 'isoform': give one of gene, transcript" in out, out
