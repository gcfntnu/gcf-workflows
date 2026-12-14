"""rnaseq's exploratory analysis entry, rnaseq/analysis/explore.smk, in dry runs in a bare workspace, as test_de.py. The
engines' tests are in test_explore_engine.py."""
import os
from pathlib import Path
import subprocess
import sys

import yaml

ROOT = Path(__file__).resolve().parents[3]
ENTRY = ROOT / 'rnaseq' / 'analysis' / 'explore.smk'
OBJECT = 'data/tmp/rnaseq/quant/{0}/{0}.h5mu'.format(yaml.safe_load((ROOT / 'rnaseq/rnaseq.config').read_text())['quant']['method'].strip())
OUT = 'data/tmp/rnaseq/analysis/explore'
FIGURES = ROOT / 'common/scripts/explore_figures.R'


def dry_run(tmp_path, models, *targets, entry=ENTRY):
    (tmp_path / OBJECT).parent.mkdir(parents=True, exist_ok=True)
    (tmp_path / OBJECT).write_text('x\n')
    (tmp_path / 'models.yaml').write_text(models)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump({'models_file': 'models.yaml'}))
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    command = [str(Path(sys.executable).with_name('snakemake')), '-s', str(entry), '--configfile', 'config.yaml', '--cores', '1', '-n', '-p']
    result = subprocess.run(command + list(targets or ['explore_all']), cwd=tmp_path, env=env, capture_output=True, text=True, timeout=180)
    return result.returncode, result.stdout + result.stderr


def commands(out, script):
    return sorted(line.split(str(script) + ' ', 1)[1].split(' > ')[0] for line in out.splitlines() if str(script) + ' --' in line)


def test_each_exploration_runs_its_transform_and_the_figures_with_the_models_roles_and_not_des_keys(tmp_path):
    code, out = dry_run(tmp_path, 'de_model:\n  ref_level: A\n  method: deseq2\n  lfc: 1\n  batch: [Batch, Lane]\n  continuous: RIN\n  subset: "Tissue == \'liver\'"\n'
                                  '  transform: vst\n  top: 1000\nwith_formula:\n  ref_level: A\n  formula: ~ Batch + Sample_Group\n')
    assert code == 0, out
    d = {name: '{}/{}/{}'.format(OUT, name, t) for name, t in (('all', 'logcpm'), ('de_model', 'vst'), ('with_formula', 'logcpm'))}
    assert commands(out, ROOT / 'rnaseq/analysis/scripts/explore.R') == sorted(
        '--name={n} --object={o} --transformed={d}/transformed.tsv --samples={d}/samples.tsv --record={d}/record.json {a}'.format(n=n, o=OBJECT, d=d[n], a=a) for n, a in (
            ('all', '--blind=true --condition=Sample_Group --transform=logcpm'),
            ('de_model', "--batch=Batch,Lane --condition=Sample_Group --continuous=RIN '--subset=Tissue == '\"'\"'liver'\"'\"'' --transform=vst"),
            ('with_formula', '--condition=Sample_Group --transform=logcpm')))
    assert commands(out, FIGURES) == sorted(
        '--transformed={d}/transformed.tsv --samples={d}/samples.tsv --pca={d}/pca.pdf --scores={d}/scores.tsv --loadings={d}/loadings.tsv --mds={d}/mds.pdf '
        '--distances={d}/distances.pdf --associations={d}/associations.tsv {a}'.format(d=d[n], a=a) for n, a in (
            ('all', '--condition=Sample_Group --top=500'), ('de_model', '--batch=Batch,Lane --condition=Sample_Group --continuous=RIN --top=1000'),
            ('with_formula', '--condition=Sample_Group --top=500')))


def test_a_model_named_all_stops(tmp_path):
    code, out = dry_run(tmp_path, 'all:\n  batch: Run\n')
    assert code != 0 and 'a model is named all, the exploration of every sample: rename the model' in out, out


def test_a_target_under_another_transform_and_an_unknown_transform_stop(tmp_path):
    code, out = dry_run(tmp_path, 'm:\n  transform: vst\n', OUT + '/m/logcpm/pca.pdf')
    assert code != 0 and 'm has transform vst, not logcpm: its files are under {}/m/vst'.format(OUT) in out, out
    code, out = dry_run(tmp_path, 'm:\n  transform: zscore\n')
    assert code != 0 and "model m: transform: 'zscore': give one of logcpm, vst, rlog" in out, out


def test_each_step_runs_in_its_image(tmp_path):
    (tmp_path / 'probe.smk').write_text(f'include: {str(ENTRY)!r}\n'
                                        'print("images:", *(workflow.get_rule(r).container_img for r in ("rnaseq_explore_logcpm", "rnaseq_explore_vst", "rnaseq_explore_rlog", "rnaseq_explore_figures")))\n')
    code, out = dry_run(tmp_path, '', entry=tmp_path / 'probe.smk')
    docker = yaml.safe_load((ROOT / 'docker.config').read_text())['docker']
    assert 'images: docker://{0} docker://{1} docker://{1} docker://{0}\n'.format(docker['r-analysis'], docker['deseq2']) in out, out


def test_models_shared_with_de_leave_out_each_others_keys_and_pass_a_misspelled_key_to_both_engines(tmp_path):
    models = 'm:\n  ref_level: A\n  transform: vst\n  top: 100\n  bacth: Run\n  feature: transcript\n  method: deseq2\n'
    de = commands(dry_run(tmp_path, models, 'de_all', entry=ROOT / 'rnaseq/analysis/de.smk')[1], ROOT / 'rnaseq/analysis/scripts/de.R')
    explore = commands(dry_run(tmp_path, models)[1], ROOT / 'rnaseq/analysis/scripts/explore.R')
    assert len(de) == 1 and '--bacth=Run' in de[0] and '--ref_level=A' in de[0] and '--transform' not in de[0] and '--top' not in de[0], de
    assert '--feature=transcript' in de[0] and all('--feature' not in c for c in explore), (de, explore)
    assert '--bacth=Run' in explore[1] and '--ref_level' not in explore[1], explore
