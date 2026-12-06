"""Dry-run contract for the small-RNA `quant.method` selection of `quant_all`: UNITAS, the workflow's route; the routes
compared with it are in the benchmark workflow (smallrna/benchmark/, #598)."""
import hashlib
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import time

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]


def mirbase_gff_id(root=ROOT):
    """MIRBASE_GFF_ID (gcfdb/mirbase.db, #438) of the checkout at `root`: a digest of the correction table and script, which
    names the corrected GFF3 and the shared files built from it (#440)."""
    digest = hashlib.sha256()
    for name in ('gcfdb/tables/mirbase_gff_corrections.tsv', 'gcfdb/scripts/mirbase_gff_correct.py'):
        digest.update(hashlib.sha256((Path(root) / name).read_bytes()).digest())
    return digest.hexdigest()[:12]


MIRBASE_GFF_ID = mirbase_gff_id()


def corrected_mirbase_gff(ext='data/ext', organism='mus_musculus', release='23.1'):
    """The corrected miRBase GFF3, named after the correction table and script (MIRBASE_GFF_ID in gcfdb/mirbase.db, #438)."""
    return f'{ext}/mirbase/{organism}/release-{release}/anno/genes.{MIRBASE_GFF_ID}.gff3'


MIRBASE_GFF = corrected_mirbase_gff()


def rat(settings):
    """A rat project: smallrna runs rat on Ensembl 113 only (#588), which the project sets."""
    settings.update(organism='rattus_norvegicus')
    settings.setdefault('db', {}).setdefault('ensembl', {})['release'] = '113'


def configure(tmp_path, method, update=None):
    if not (tmp_path / 'Snakefile').exists():
        shutil.copytree(ROOT / 'smallrna/.tests', tmp_path, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns('.snakemake', '__pycache__'))
        (tmp_path / 'Snakefile').write_text('configfile: "config.yaml"\npepfile: "pep/pep_config.yaml"\n'
                                          f'include: {str(ROOT / "smallrna/smallrna.smk")!r}\n')
    settings = yaml.safe_load((tmp_path / 'config.yaml').read_text())
    settings.setdefault('quant', {})['method'] = method
    if update:
        update(settings)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(settings))


def snakemake(tmp_path, *args):
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(tmp_path), XDG_CACHE_HOME=str(tmp_path / '.cache'))
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '--cores', '1', *args],
                            cwd=tmp_path, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


def dry_run(tmp_path, method, update=None, printshell=False, target='quant_all'):
    configure(tmp_path, method, update)
    return snakemake(tmp_path, '-n', *(['-p'] if printshell else []), target)


def record_as_done(tmp_path, *files):
    """Create files in order (inputs first) and record them as made by the current configuration."""
    for name in files:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.mkdir() if name.endswith('/') else path.touch()
        time.sleep(0.01)
    returncode, output = snakemake(tmp_path, '--touch', '--force', files[-1].rstrip('/'))
    assert returncode == 0, output


def rule_block(output, rule):
    return output.split(f'rule {rule}:', 1)[1].split('\nrule ', 1)[0]


def test_unitas_plans_its_quantifier(tmp_path):
    returncode, output = dry_run(tmp_path, 'unitas')
    assert returncode == 0, output
    assert 'rule unitas_mirtable:' in output


# The routes compared with UNITAS in the benchmark workflow (#598), as quant.method named them before the move.
BENCHMARK_ROUTES = ('mirge3', 'mirflowz', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')


@pytest.mark.parametrize('method', ['mirge', 'quickmirseq', 'seqbuster', 'unitass', *BENCHMARK_ROUTES, 'unitas,mirge3'])
def test_removed_unknown_and_benchmark_routes_fail(tmp_path, method):
    """A route that is not the workflow's own stops, also one the benchmark runs: it is not selectable in a project."""
    returncode, output = dry_run(tmp_path, method)
    assert returncode != 0
    unknown = method.split(',')[-1]
    assert f'quant.method: {unknown} is not a quantification route of the smallrna workflow, which has unitas' in output
    assert 'run in the smallrna benchmark (smallrna/benchmark/README.md)' in output


def production_files():
    """The production workflow's files (#598): smallrna.smk and what it includes, the gcfdb modules it includes, their
    scripts, and the configuration files every workflow reads."""
    files = {ROOT / 'utils.py', ROOT / 'common.smk', ROOT / 'postprocess.smk', ROOT / 'main.config', ROOT / 'docker.config',
             ROOT / 'smallrna/smallrna.config', ROOT / 'smallrna/smallrna.smk'}
    files |= {p for p in (ROOT / 'smallrna/rules').rglob('*') if p.is_file() and p.suffix in ('.smk', '.py', '.R', '.sh', '.config', '.yaml')}
    included = re.findall(r"join\(GCFDB_DIR, '([a-z0-9_]+\.db)'\)", (ROOT / 'smallrna/rules/gcfdb.smk').read_text() + (ROOT / 'common.smk').read_text())
    queue = [ROOT / 'gcfdb' / name for name in included]
    while queue:  # the gcfdb modules and what they include in turn
        path = queue.pop()
        if path in files:
            continue
        files.add(path)
        queue += [path.parent / name for name in re.findall(r"^include:\s*\n?\s*'([^']+)'", path.read_text(), re.M)]
        files |= {ROOT / 'gcfdb' / name for name in re.findall(r"src_gcf\('(scripts/[^']+\.py)'\)", path.read_text())}
    return sorted(files)


# Production files whose bytes name references: a digest of each is part of a reference's name in EXT_DIR (the
# corrected miRBase GFF3's MIRBASE_GFF_ID), so editing even a comment renames that reference and everything built from
# it. A mention of a benchmark route in them stays until the file changes for its own reasons.
IDENTITY_FILES = ('gcfdb/scripts/mirbase_gff_correct.py',)


def test_no_production_file_names_a_benchmark_route_or_includes_the_benchmark():
    """#598 acceptance: the production workflow neither names a route of the benchmark nor includes anything of it."""
    pattern = re.compile(r'mirge3|mirflowz|tesmall|tinyrna|tiny-count|smrnaseq|biocore_htseq|biocore_miraligner', re.I)
    files = [path for path in production_files() if str(path.relative_to(ROOT)) not in IDENTITY_FILES]
    assert ROOT / 'gcfdb/mirbase.db' in files and ROOT / 'smallrna/rules/quant/unitas.smk' in files
    named = ['{}:{}'.format(path.relative_to(ROOT), n) for path in files for n, line in enumerate(path.read_text().splitlines(), 1)
             if pattern.search(line)]
    assert not named, named
    included = [str(path.relative_to(ROOT)) for path in files if re.search(r'^include:\s*\n?\s*\S*benchmark', path.read_text(), re.M)]
    assert not included, included


def test_unitas_reads_every_lane_through_the_filter(tmp_path):
    def two_lanes(settings):
        sample = next(iter(settings['samples']))
        first = settings['samples'][sample]['R1']
        settings['samples'][sample]['R1'] = first + ',' + first.replace('_R1', '_R1_lane2')
        lane2 = tmp_path / settings['fastq_dir'] / first.replace('_R1', '_R1_lane2')
        shutil.copy(tmp_path / settings['fastq_dir'] / first, lane2)
    returncode, output = dry_run(tmp_path, 'unitas', two_lanes, printshell=True)
    assert returncode == 0, output
    merge = [line for line in output.splitlines() if '_R1_lane2' in line]
    assert merge, 'the second lane was not merged'
    assert any('data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq' in b.split('output:', 1)[0] for b in output.split('rule unitas:')[1:])


def test_with_trimming_skipped_unitas_reads_the_merged_reads(tmp_path):
    """filter.trim.quantifier: skip gives the merged reads unchanged, uncompressed for the quantifiers."""
    update = lambda s: s.setdefault('filter', {}).setdefault('trim', {}).update(quantifier='skip')
    method, rule = 'unitas', 'unitas'
    returncode, output = dry_run(tmp_path, method, update, printshell=True)
    assert returncode == 0, output
    # Jobs are planned in no fixed order, so look at every job of a rule.
    blocks = lambda name: [b.split('\nrule ', 1)[0] for b in output.split('rule {}:'.format(name))[1:]]
    assert any('data/tmp/smallrna/filter/fastq/SR01_R1.fastq' in b.split('output:', 1)[0] for b in blocks(rule))
    assert any('gzip -dc data/tmp/smallrna/filter/fastq/SR01_R1.fastq.gz > data/tmp/smallrna/filter/fastq/SR01_R1.fastq' in b
               for b in blocks('smallrna_untrimmed_fastq'))
    assert 'rule smallrna_fastp:' not in output


def test_unknown_spikein_set_fails_at_load(tmp_path):
    update = lambda s: s.setdefault('filter', {}).setdefault('spikein', {}).update(ref='ERCC')
    returncode, output = dry_run(tmp_path, 'unitas', update)
    assert returncode != 0
    assert "filter.spikein.ref: unsupported value 'ERCC'" in output


@pytest.mark.parametrize('mirna_db, feature_info', [
    ('mirbase', f'data/ext/mirbase/mus_musculus/release-23.1/anno/genes.{MIRBASE_GFF_ID}.tsv'),
    ('mirgenedb', 'data/ext/unitas/05-12-2026-mirgenedb/anno/mirgenedb_genes_mus_musculus.tsv')])
def test_unitas_mirna_feature_info_follows_the_dump(tmp_path, mirna_db, feature_info):
    """A MirGeneDB dump names miRNAs as MirGeneDB does, so the AnnData annotation comes from the dump's GFF."""
    def select(settings):
        settings.setdefault('db', {}).setdefault('unitas', {})['mirna_db'] = mirna_db
    returncode, output = dry_run(tmp_path, 'unitas', update=select, target='unitas_mirna_anndata')
    assert returncode == 0, output
    rule = output.split('rule unitas_mirna_anndata:', 1)[1]
    assert feature_info in rule.split('output:', 1)[0], output


@pytest.mark.parametrize('mirna_db, annotation', [
    ('mirbase', MIRBASE_GFF),
    ('mirgenedb', 'data/ext/unitas/05-12-2026-mirgenedb/UNITAS_refdump_mus_musculus/gcf_mirgenedb.gff3')])
def test_unitas_reference_is_checked_before_counts_meet_annotations(tmp_path, mirna_db, annotation):
    """The dump is verified once in EXT_DIR, then checked against the annotation the AnnData joins it to."""
    def select(settings):
        settings.setdefault('db', {}).setdefault('unitas', {})['mirna_db'] = mirna_db
    returncode, output = dry_run(tmp_path, 'unitas', update=select, target='unitas_mirna_anndata', printshell=True)
    assert returncode == 0, output
    release = '05-12-2026-mirgenedb' if mirna_db == 'mirgenedb' else '05-12-2026'
    assert f'--output data/ext/unitas/{release}/verify/UNITAS_refdump_mus_musculus.tsv' in output
    check = output.split('rule unitas_reference:', 1)[1].split('rule ', 1)[0]
    assert f'--mirna-db {mirna_db} --annotation {annotation} --release {release}' in check
    assert 'data/tmp/smallrna/quant/unitas/reference.tsv' in output.split('rule unitas_mirna_anndata:', 1)[1].split('output:', 1)[0]


def test_official_route_steps_write_the_benchmark_files_the_benchmark_reads(tmp_path):
    """Every step benchmark/resources.py counts for UNITAS and biocore 2.0 declares its Snakemake benchmark file where
    resources.jobs reads it (#386): quant/benchmarks/<rule>/<sample>.tsv per sample, <rule>.tsv per project; planned
    as the benchmark runs them, with the exported tables it reads."""
    sys.path.insert(0, str(ROOT / 'smallrna/benchmark'))
    import resources
    configure(tmp_path, 'unitas,biocore')
    returncode, output = snakemake(tmp_path, '-n', 'quant_all', 'unitas_export', 'biocore_export')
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


def settings_of(output):
    """{route: (settings [(field, value, source)], the quant_settings command's words)} of a dry run printed with -p."""
    import json
    import shlex
    out = {}
    for block in output.split('rule quant_settings:')[1:]:
        route = re.search(r'output: data/tmp/smallrna/quant/(\w+)/settings.tsv', block).group(1)
        line = next(line for line in block.splitlines() if 'quant_settings.py' in line)
        words = shlex.split(line.split('Shell command:', 1)[-1])
        out[route] = ([tuple(row) for row in json.loads(words[words.index('--settings') + 1])], words)
    return out


def test_unitas_records_the_settings_its_commands_use(tmp_path):
    """#417: quant_settings writes quant/unitas/settings.tsv after its count table, from the same values its commands use."""
    returncode, output = dry_run(tmp_path, 'unitas', printshell=True)
    assert returncode == 0, output
    settings = settings_of(output)
    assert sorted(settings) == ['unitas']
    fields = {f: (v, s) for f, v, s in settings['unitas'][0]}
    assert fields['refseq'][0] == 'none'
    assert '--recorded' not in settings['unitas'][1]


def test_quant_settings_script_binds_the_record_to_its_table(tmp_path):
    import json
    script = ROOT / 'smallrna/rules/quant/scripts/quant_settings.py'
    table = tmp_path / 'mir_counts.tsv'
    table.write_text('ID\tS1\nmiR-1\t5\n')
    out = tmp_path / 'settings.tsv'
    cmd = [sys.executable, str(script), '--table', str(table), '--settings', json.dumps([['refseq', 'none', 'filter.spikein']]), '--output', str(out)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert out.read_text() == 'field\tvalue\tsource\nrefseq\tnone\tfilter.spikein\ntable_sha256\t{}\t{}\n'.format(
        hashlib.sha256(table.read_bytes()).hexdigest(), table)
    for settings, message in ((json.dumps([['a', '1', 'x'], ['a', '2', 'x']]), 'fields must be unique'),
                              (json.dumps([['a', 'x\ty', 's']]), 'a tab or a line break')):
        result = subprocess.run(cmd[:4] + ['--settings', settings, '--output', str(out)], capture_output=True, text=True)
        assert result.returncode != 0 and message in result.stderr, result.stderr


# Peak memory (MB) per job measured with the benchmark files on public data at full depth (#386). UNITAS scales with its
# filtered reads (mem_from_reads in rules/quant.smk) and declares at least its peak for the filtered FASTQ (MB) it was
# measured on, per sample (the largest plasma sample, 17.5M filtered reads of about 112 bytes).
FIXED_PEAK_MB = {}
SCALED_PEAK_MB = {'unitas': [(1960, 4012)]}
SCALED_RULE_FILES = {'unitas': 'unitas.smk'}


def test_heavy_quant_rules_reserve_at_least_their_measured_memory(tmp_path):
    """Fixed reservations (dry run) and read-scaled ones (mem_from_reads, as each rule calls it) cover the peaks."""
    returncode, output = dry_run(tmp_path, 'unitas')
    assert returncode == 0, output
    for rule, peak in FIXED_PEAK_MB.items():
        declared = re.search(r'mem_mb=(\d+)', rule_block(output, rule))
        assert declared and int(declared.group(1)) >= peak, (rule, declared and declared.group(0), peak)
    # Snakemake computes an input-dependent reservation only when the job starts (a dry run shows <TBD>), so the
    # helper is taken from rules/quant.smk and called as each rule calls it.
    helper = re.search(r'^def mem_from_reads\(.*?(?=^\S)', (ROOT / 'smallrna/rules/quant.smk').read_text(), re.M | re.S)
    assert helper, 'mem_from_reads not found in rules/quant.smk'
    namespace = {'os': os}
    exec(helper.group(0), namespace)

    def reads(name, size_mb, files):
        """`files` sparse FASTQ files of size_mb MB together (the size counts, not the content)."""
        paths = []
        for i in range(files):
            path = tmp_path / '{}_{}_{}.fastq'.format(name, size_mb, i)
            path.touch()
            os.truncate(path, size_mb * 10 ** 6 // files)
            paths.append(str(path))
        return paths

    for rule, points in SCALED_PEAK_MB.items():
        source = (ROOT / 'smallrna/rules/quant' / SCALED_RULE_FILES[rule]).read_text().split('rule {}:'.format(rule), 1)[-1].split('\nrule ', 1)[0]
        call = re.search(r'mem_mb = (mem_from_reads\(.*\))', source)
        assert call, '{}: no one-line "mem_mb = mem_from_reads(...)" in {}'.format(rule, SCALED_RULE_FILES[rule])
        call = call.group(1)
        mem = eval(call, namespace)
        files = 1

        def reserve(size_mb):
            paths = reads(rule, size_mb, files)
            stub = type('Input', (list,), {})(paths)
            stub.fastq = paths if files > 1 else paths[0]
            return mem(None, stub)

        floor = eval(call.replace('mem_from_reads(', '(lambda floor_mb, *a, **k: floor_mb)('), namespace)
        assert reserve(0) == floor, (rule, reserve(0), floor)
        for size_mb, peak in points:
            assert reserve(size_mb) >= peak, (rule, call, size_mb, reserve(size_mb), peak)
        largest = max(size for size, _ in points)
        assert reserve(10 * largest) > reserve(0), rule   # it scales with the reads
