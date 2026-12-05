"""Dry runs of the benchmark workflow (benchmark.smk, #598) on smallrna's test project, prepared as a benchmark project
after its own run: config.yaml with UNITAS, benchmark/config.yaml with the routes, and the files of the project's run
the benchmark reads (the filtered reads and the filter pass's report, project_run)."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'smallrna/.tests'))
from test_quant_methods import MIRBASE_GFF, MIRBASE_GFF_ID, corrected_mirbase_gff, mirbase_gff_id, rat, rule_block  # noqa: E402,F401

BENCHMARK_SMK = ROOT / 'smallrna/benchmark/benchmark.smk'
ROUTES = ('mirge3', 'mirflowz', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')
# The route a test project runs when a test names none besides UNITAS, to build another route's output as a direct target
# without selecting that route.
BYSTANDER = 'mirge3'
GCFDB_SPIKEIN_SETS = ('ERCC92', 'smallrna_calibrators')


def project_run(tmp_path, settings):
    """What the project's own run (`snakemake quant_all --notemp`) leaves for the benchmark, for its filter settings:
    each sample's reads after the trimming route (cutadapt by default, fastp, or fastq with filter.trim.quantifier: skip)
    and the filter pass's report with its minimum length (the kit's 16 for cutadapt, fastp's -l), the spike-in
    prefilter's reads when filter.spikein.ref lists sets, and the spike-in FASTA files it read."""
    filtered = tmp_path / 'data/tmp/smallrna/filter'
    shutil.rmtree(filtered, ignore_errors=True)  # an earlier configuration's run
    trim = (settings.get('filter') or {}).get('trim') or {}
    route = trim.get('quantifier', 'cutadapt')
    stage = {'skip': 'fastq'}.get(route, route)
    spikein = (settings.get('filter') or {}).get('spikein') or {}
    sets = [name.strip() for name in str(spikein.get('ref') or '').split(',') if name.strip()]
    for sample in settings['samples']:
        for folder in [stage] + (['spikein/bowtie'] if sets else []):
            (filtered / folder).mkdir(parents=True, exist_ok=True)
            (filtered / folder / '{}_R1.fastq'.format(sample)).touch()
        report = filtered / '{}_stages'.format(route) / '{}.filter.json'.format(sample)
        if route == 'cutadapt':
            report.parent.mkdir(parents=True, exist_ok=True)
            report.write_text(json.dumps({'command_line_arguments': ['-m', '16', '--max-n', '5']}))
        elif route == 'fastp':
            report.parent.mkdir(parents=True, exist_ok=True)
            report.write_text(json.dumps({'command': 'fastp -i in.fastq -o out.fastq ' + (trim.get('fastp') or {}).get('args', '-l 16')}))
    custom = [name for name in sets if name not in GCFDB_SPIKEIN_SETS]
    for name in sets:  # gcfdb's sets in EXT_DIR, a project's own FASTA as the DNA copy its run wrote (customN.fa)
        path = (tmp_path / 'data/ext/spikein/fasta/{}.fa'.format(name) if name in GCFDB_SPIKEIN_SETS
                else filtered / 'spikein/sets/custom{}.fa'.format(custom.index(name) + 1))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('>{}-1\nACGTACGTACGTACGTACGT\n'.format(path.stem))


def configure(tmp_path, method, update=None):
    """The test project as a benchmark project. `method` names the routes as quant.method did (UNITAS among them is the
    project's own); `update` changes the project's configuration, which the benchmark reads under its own."""
    if not (tmp_path / 'config.yaml').exists():
        shutil.copytree(ROOT / 'smallrna/.tests', tmp_path, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns('.snakemake', '__pycache__', 'test_*.py', '*_fixture.py'))
    settings = yaml.safe_load((tmp_path / 'config.yaml').read_text())
    settings.setdefault('quant', {})['method'] = 'unitas'
    if update:
        update(settings)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(settings))
    routes = [m.strip() for m in method.split(',') if m.strip() != 'unitas'] or [BYSTANDER]
    (tmp_path / 'benchmark').mkdir(exist_ok=True)
    (tmp_path / 'benchmark/config.yaml').write_text(yaml.safe_dump({'benchmark': {'routes': ','.join(routes)}}))
    project_run(tmp_path, settings)


def snakemake(tmp_path, *args, snakefile=BENCHMARK_SMK):
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(tmp_path), XDG_CACHE_HOME=str(tmp_path / '.cache'))
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-s', str(snakefile), '--cores', '1', *args],
                            cwd=tmp_path, env=env, capture_output=True, text=True, timeout=180)
    return result.returncode, result.stdout + result.stderr


def dry_run(tmp_path, method, update=None, printshell=False, target='benchmark_all'):
    configure(tmp_path, method, update)
    return snakemake(tmp_path, '-n', *(['-p'] if printshell else []), target)


if __name__ == '__main__':  # CI: the test project as a benchmark project with every route, for a dry run of benchmark_all
    configure(Path(sys.argv[1]), ','.join(ROUTES))
