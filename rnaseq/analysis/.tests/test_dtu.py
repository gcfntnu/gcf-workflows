"""rnaseq's differential transcript usage entry, rnaseq/analysis/dtu.smk, in dry runs in a bare workspace; models shared with
de.smk and explore.smk. The engine's tests are in test_dtu_engine.py."""
import os
from pathlib import Path
import subprocess
import sys

import yaml

from test_de import OBJECT, ROOT, dry_run

ENTRY = ROOT / 'rnaseq' / 'analysis' / 'dtu.smk'
OUT = 'data/tmp/rnaseq/analysis/dtu'
QUANT = OBJECT.rsplit('/', 1)[0]
SHARED = ('tx:\n  ref_level: short\n  method: deseq2\n  feature: transcript\n  lfc: 1\n  transform: vst\n  top: 100\n'
          'sat:\n  ref_level: short\n  dtu_method: saturn\n  batch: [Batch]\n')


def run(tmp_path, models, *targets, entry=ENTRY, **kwargs):
    return dry_run(tmp_path, models, *(targets or ['dtu_all' if entry == ENTRY else 'de_all']), entry=entry, **kwargs)


def test_each_model_runs_under_its_dtu_method_without_the_other_entries_keys(tmp_path):
    code, out = run(tmp_path, SHARED, files=(OBJECT, QUANT + '/S1/quant.sf'))
    assert code == 0, out
    script = ROOT / 'rnaseq/analysis/scripts/dtu.R'
    commands = sorted(line.split('Rscript ', 1)[1] for line in out.splitlines() if 'dtu.R --name=' in line)
    assert commands == [
        '{s} --name=sat --object={o} --transcripts={d}/sat/saturn/transcripts.tsv --figures={d}/sat/saturn/usage.pdf --record={d}/sat/saturn/record.json '
        '--adjust=BH --alpha=0.05 --batch=Batch --condition=Sample_Group --dtu_method=saturn --ref_level=short > {d}/sat/saturn/dtu.log 2>&1'.format(s=script, o=OBJECT, d=OUT),
        '{s} --name=tx --object={o} --transcripts={d}/tx/edger-diffsplice/transcripts.tsv --figures={d}/tx/edger-diffsplice/usage.pdf '
        '--record={d}/tx/edger-diffsplice/record.json --quant={q} --genes={d}/tx/edger-diffsplice/genes.tsv '
        '--adjust=BH --alpha=0.05 --condition=Sample_Group --dtu_method=edger-diffsplice --ref_level=short > {d}/tx/edger-diffsplice/dtu.log 2>&1'.format(
            s=script, o=OBJECT, d=OUT, q=QUANT)]


def test_de_and_the_exploration_skip_dtu_method(tmp_path):
    code, out = run(tmp_path, SHARED, entry=ROOT / 'rnaseq/analysis/de.smk')
    assert code == 0 and 'de.R --name=sat' in out and '--dtu_method' not in out, out
    code, out = run(tmp_path, SHARED, 'explore_all', entry=ROOT / 'rnaseq/analysis/explore.smk')
    assert code == 0 and 'explore.R --name=sat' in out and '--dtu_method' not in out, out


def test_a_target_under_another_method_or_an_unknown_method_stops_when_planned(tmp_path):
    code, out = run(tmp_path, 'm:\n  ref_level: short\n', OUT + '/m/saturn/transcripts.tsv')
    assert code != 0 and 'model m has dtu_method edger-diffsplice, not saturn: its results are under {}/m/edger-diffsplice'.format(OUT) in out, out
    code, out = run(tmp_path, 'm:\n  ref_level: short\n  dtu_method: dexseq\n')
    assert code != 0 and "model m: dtu_method: 'dexseq': give one of edger-diffsplice, limma-diffsplice, saturn, limma-logodds" in out, out


def test_the_salmon_folders_are_a_key_read_by_the_diffsplice_methods_only(tmp_path):
    models = 'e:\n  ref_level: short\n  dtu_method: limma-diffsplice\n'
    code, out = run(tmp_path, models, settings={'dtu_quant': 'salmon_folders'})
    assert code != 0 and 'salmon_folders' in out and 'Missing input files' in out, out
    code, out = run(tmp_path, 'sat:\n  ref_level: short\n  dtu_method: saturn\n', settings={'dtu_quant': 'salmon_folders', 'dtu_dir': 'results'})
    assert code == 0 and 'results/sat/saturn/transcripts.tsv' in out and 'genes.tsv' not in out, out
    code, out = run(tmp_path, 'lo:\n  ref_level: short\n  dtu_method: limma-logodds\n', settings={'dtu_quant': 'salmon_folders', 'dtu_dir': 'results'})
    assert code == 0 and '--genes=results/lo/limma-logodds/genes.tsv --adjust=BH' in out and '--quant' not in out, out  # writes genes, reads no draws


def test_each_method_runs_in_its_image(tmp_path):
    (tmp_path / 'config.yaml').write_text('{}\n')
    (tmp_path / 'probe.smk').write_text(f'include: {str(ENTRY)!r}\n'  # no Apptainer needed
                                        'print("images:", *(workflow.get_rule(r).container_img for r in ("rnaseq_dtu_limma_diffsplice", "rnaseq_dtu_edger_diffsplice", "rnaseq_dtu_saturn", "rnaseq_dtu_limma_logodds")))\n')
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-s', 'probe.smk', '--configfile', 'config.yaml', '-n', '--cores', '1'],
                            cwd=tmp_path, env={k: v for k, v in os.environ.items() if not k.startswith('GCF_')}, capture_output=True, text=True, timeout=180)
    docker = yaml.safe_load((ROOT / 'docker.config').read_text())['docker']
    assert 'images: docker://{0} docker://{0} docker://{1} docker://{0}\n'.format(docker['r-analysis'], docker['saturn']) in result.stdout, result.stdout + result.stderr
