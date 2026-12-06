"""project_files.py finds a project's files by the production workflow's filter layout (#617); these tests hold the two
together. Each dry-runs production's quant_all on smallrna's test project, leaves what that plan would leave under the
filter folder (every planned output, the cutadapt and fastp JSON reports holding the command line as the tools record
it at the path the command gives them), and asks project_files.py's own functions for the reads, the minimum length and
the end cuts: each sample's oracle reads are the ones its UNITAS job reads, the other routes' reads are those or a
production target that makes them, evaluate finds the reads after every filter pass, and the reports give the configured
settings. A change on either side (a folder, a report, an option moved to another pass) fails them."""
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'smallrna/.tests'))
from test_quant_methods import dry_run, snakemake  # noqa: E402  (production's smallrna.smk, not the benchmark's)
sys.path.insert(0, str(ROOT / 'smallrna/benchmark'))
import benchmark  # noqa: E402  (evaluate's reader of the filter passes' reads)

project_files = benchmark.project_files

FILTER = project_files.FILTER_DIR
V3 = 'Bioo Scientific NEXTflex Small RNA-Seq Kit v3'
# The kit's cutadapt settings with a minimum length and random ends of the test's own, so that the reports must carry them
CUTADAPT = dict(yaml.safe_load((ROOT / 'libprep.config').read_text())[V3 + ' SE']['filter']['trim']['cutadapt'],
                minimum_length=17, random_ends=3)


def cutadapt(spikeins=None):
    def update(settings):
        settings['libprepkit'] = V3
        settings.setdefault('filter', {})['trim'] = {'quantifier': 'cutadapt', 'cutadapt': CUTADAPT}
        if spikeins:
            settings['filter']['spikein'] = {'ref': 'ERCC92', 'quantifier': spikeins}
    return update


def fastp(settings):
    settings.setdefault('filter', {})['trim'] = {'quantifier': 'fastp', 'fastp': {'args': '-f 3 -t 2 -l 18 -q 15 -u 40 -n 5 -e 0'}}


def skip(settings):
    settings.setdefault('filter', {})['trim'] = {'quantifier': 'skip'}


# (project settings, minimum length, (front, tail) end cuts); None: project_files stops, as for a skip project
CASES = {'cutadapt': (cutadapt(), 17, (3, 3)),
         'fastp': (fastp, 18, (3, 2)),
         'bowtie-spikeins': (cutadapt('bowtie'), 17, (3, 3)),
         'native-spikeins': (cutadapt('native'), 17, (3, 3)),
         'skip': (skip, None, None)}


def plan(output):
    """The jobs of a dry run with -p: each job's rule, inputs, outputs, wildcards and shell command."""
    jobs = []
    for block in output.split('\nrule ')[1:]:
        fields = dict(re.findall(r'^    (input|output|wildcards): (.*)$', block, flags=re.M))
        shell = re.search(r'^Shell command: (.*)$', block, flags=re.M)
        jobs.append({'rule': block.split(':', 1)[0], 'shell': shell.group(1) if shell else '',
                     'wildcards': dict(item.split('=', 1) for item in fields.get('wildcards', '').split(', ') if item),
                     **{key: [name for name in fields.get(key, '').split(', ') if name] for key in ('input', 'output')}})
    return jobs


def leave_run(project, jobs):
    """What `snakemake quant_all --notemp` leaves under the filter folder for a plan: every planned output, the JSON report
    of a cutadapt or fastp job, where its command writes it (--json), holding its command line as the tool records it
    (cutadapt its arguments, fastp its command). A declared report the command writes elsewhere stays empty."""
    for job in jobs:
        args = shlex.split(job['shell'])
        args = args[:args.index('>')] if '>' in args else args
        report = args[args.index('--json') + 1] if args[:1] in (['cutadapt'], ['fastp']) and '--json' in args else None
        for name in job['output']:
            if not name.startswith(FILTER + '/'):
                continue
            path = project / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if name == report and args[0] == 'cutadapt':
                path.write_text(json.dumps({'command_line_arguments': args[1:]}))
            elif name == report:
                path.write_text(json.dumps({'command': shlex.join(args)}))
            else:
                path.touch()


def relative(project, path):
    return str(Path(path).relative_to(project))


@pytest.mark.parametrize('case', CASES)
def test_project_files_finds_what_production_plans(tmp_path, case):
    update, min_length, cuts = CASES[case]
    returncode, output = dry_run(tmp_path, 'unitas', update, printshell=True)
    assert returncode == 0, output
    jobs = plan(output)
    leave_run(tmp_path, jobs)
    planned = {name for job in jobs for name in job['output']}
    samples = [str(name) for name in yaml.safe_load((tmp_path / 'config.yaml').read_text())['samples']]
    unitas_reads = {job['wildcards']['sample']: [name for name in job['input'] if name.endswith('_R1.fastq')]
                    for job in jobs if job['rule'] == 'unitas'}
    assert sorted(unitas_reads) == sorted(samples), output

    # Each sample's oracle reads (filtered_fastq) are the ones its UNITAS job reads, whatever the filter and spike-in settings
    for sample in samples:
        assert [relative(tmp_path, project_files.filtered_fastq(tmp_path, sample))] == unitas_reads[sample]

    # evaluate's reads after each filter pass (the filter losses) are planned outputs
    for sample in samples:
        stages = benchmark.filter_stages(tmp_path, sample)
        assert {relative(tmp_path, path) for _, path, _ in stages} <= planned

    # The other routes read the spike-in prefilter's reads whenever sets are listed, otherwise the trimming route's. With
    # native spike-ins the project's run leaves no prefilter reads: project_files names the production target that makes them.
    if case == 'native-spikeins':
        # #654 review: the command remakes every sample's reads and alignments, also where the filter's counts are left
        counts = tmp_path / project_files.FILTER_DIR / 'spikein/spikein_counts.tsv'
        for sample in samples:
            with pytest.raises(ValueError, match='no spike-in prefilter reads') as stop:
                project_files.route_reads(tmp_path, sample)
            command = re.search(r'`(snakemake --notemp [^`]+)`', str(stop.value)).group(1)
            assert command == project_files.NATIVE_PREFILTER
            target = relative(tmp_path, tmp_path / project_files.FILTER_DIR / project_files.SPIKEIN_STAGE / '{}_R1.fastq'.format(sample))
            for left in (False, True):
                if left:  # a run that kept the counts and removed the temporary files
                    for path in [counts] + [counts.parent / 'bowtie/{}.tsv'.format(s) for s in samples]:
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.touch()
                returncode, output = snakemake(tmp_path, '-n', *shlex.split(command)[1:])
                assert returncode == 0, output
                outputs = {name for job in plan(output) for name in job['output']}
                assert {target, relative(tmp_path, counts.parent / 'bowtie/{}.hits'.format(sample))} <= outputs, output
            (tmp_path / target).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / target).touch()  # made: the routes read it
            assert relative(tmp_path, project_files.route_reads(tmp_path, sample)) == target
    else:
        for sample in samples:
            assert [relative(tmp_path, project_files.route_reads(tmp_path, sample))] == unitas_reads[sample]

    # The project's filter as the evaluation records it (#659, settings.tsv's `filter` rows)
    expected = {'trimming route': {'fastp': 'fastp', 'skip': 'fastq'}.get(case, 'cutadapt'),
                'end cuts': 'front {} tail {}'.format(*cuts) if cuts else 'none (not trimmed)',
                'minimum length': str(min_length) if min_length else 'not found',
                'spike-in sets': 'ERCC92' if case.endswith('spikeins') else 'none'}
    if case.endswith('spikeins'):
        expected['spike-in quantifier'] = case.split('-')[0]
    assert {field: value for field, value, _ in benchmark.filter_context(tmp_path, project_files.spikein_settings(tmp_path))} == expected

    # The minimum length and end cuts, from the filter pass's report
    if min_length is None:
        with pytest.raises(ValueError, match='filter.trim.quantifier: skip'):
            project_files.minimum_length(tmp_path, samples)
        return
    assert project_files.minimum_length(tmp_path, samples) == min_length
    for sample in samples:
        assert project_files.end_cuts(tmp_path, project_files.trim_route(tmp_path, sample), sample) == cuts

    # The spike-in setting the run used comes from the production routes' settings records as quant_settings writes them:
    # UNITAS's refseq shows native, biocore 2.0's spike-ins row whether there were any; config.yaml must match them, and
    # with neither project_files stops rather than take a default (#659, #661 review). biocore 2.0's record is planned in
    # a project of both routes (with both, biocore 2.0 makes the prefilter reads the native case above expects missing).
    if case in ('cutadapt', 'bowtie-spikeins', 'native-spikeins'):
        returncode, output = dry_run(tmp_path / 'both', 'unitas,biocore', update, printshell=True, target='quant_all')
        assert returncode == 0, output
        biocore = next(job for job in plan(output) if job['rule'] == 'quant_settings' and job['wildcards'] == {'route': 'biocore'})
        unitas = next(job for job in jobs if job['rule'] == 'quant_settings' and job['wildcards'] == {'route': 'unitas'})
        for job in (unitas, biocore):
            for name in job['input']:
                (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
                (tmp_path / name).write_text('miRNA\tSR01\n')
            subprocess.run([sys.executable] + shlex.split(job['shell'])[1:], cwd=tmp_path, check=True)
        records = ['{}/{}/settings.tsv'.format(project_files.QUANT_DIR, route) for route in ('unitas', 'biocore')]
        config_path = tmp_path / 'config.yaml'
        config = yaml.safe_load(config_path.read_text())
        spikein = (config.get('filter') or {}).get('spikein') or {}
        if case == 'cutadapt':  # sets added to config.yaml after a run without spike-ins
            assert project_files.spikein_settings(tmp_path) == ([], None, None)
            config_path.write_text(yaml.safe_dump(dict(config, filter=dict(config['filter'], spikein={'ref': 'ERCC92', 'quantifier': 'bowtie'}))))
            with pytest.raises(ValueError, match="lists ERCC92, but the project's run had no spike-ins"):
                project_files.spikein_settings(tmp_path)
            return
        quantifier = case.split('-')[0]
        source = records[0] if quantifier == 'native' else ', '.join(records)
        assert project_files.spikein_settings(tmp_path) == (['ERCC92'], quantifier, source)
        del spikein['quantifier']  # the records decide, whatever the workflow's default
        config_path.write_text(yaml.safe_dump(config))
        assert project_files.spikein_settings(tmp_path) == (['ERCC92'], quantifier, source)
        spikein['quantifier'] = {'bowtie': 'native', 'native': 'bowtie'}[quantifier]
        config_path.write_text(yaml.safe_dump(config))
        with pytest.raises(ValueError, match="config.yaml says {}, but the project's run had {}".format(spikein['quantifier'], quantifier)):
            project_files.spikein_settings(tmp_path)
        del spikein['quantifier']
        config_path.write_text(yaml.safe_dump(config))
        table = tmp_path / unitas['input'][0]
        record_ns = (tmp_path / records[0]).stat().st_mtime_ns
        table.write_text(table.read_text())  # counted again, the same miRNA counts, the record not yet rewritten
        os.utime(table, ns=(record_ns + 1, record_ns + 1))  # 1 ns newer: the same time as a float
        with pytest.raises(ValueError, match='older than .*counted again'):
            project_files.spikein_settings(tmp_path)
        # Without sets, as in most projects, there is no spike-in setting to resolve: the records are not read, so not
        # even a stale one stops the benchmark (a stale record stops only its route, in evaluate's route checks)
        config_path.write_text(yaml.safe_dump(dict(config, filter=dict(config['filter'], spikein={'ref': None}))))
        assert project_files.spikein_settings(tmp_path) == ([], None, None)
        config_path.write_text(yaml.safe_dump(config))
        table.write_text('miRNA\tSR01\nhsa-miR-1\t1\n')  # counted again without a new record
        with pytest.raises(ValueError, match='written for another count table'):
            project_files.spikein_settings(tmp_path)
        for record in records:
            (tmp_path / record).unlink()
        with pytest.raises(ValueError, match='neither config.yaml'):
            project_files.spikein_settings(tmp_path)


def test_route_dir_puts_the_benchmarks_routes_in_its_own_folder(tmp_path):
    """#659: the production routes keep quant/<route>, the benchmark's routes are in its own folder beside it, the
    routes benchmark.smk accepts; route outputs left under quant/ by the earlier layout stop."""
    quant = tmp_path / project_files.QUANT_DIR
    assert project_files.route_dir(quant, 'unitas') == quant / 'unitas' and project_files.route_dir(quant, 'biocore') == quant / 'biocore'
    for route in project_files.BENCHMARK_ROUTES:
        assert project_files.route_dir(quant, route) == tmp_path / project_files.BENCHMARK_DIR / route
    accepted = re.search(r"^BENCHMARK_ROUTES_ALL = (\(.*\))$", (ROOT / 'smallrna/benchmark/benchmark.smk').read_text(), re.M).group(1)
    assert eval(accepted) == project_files.BENCHMARK_ROUTES
    assert benchmark.PRODUCTION_ROUTES == project_files.PRODUCTION_ROUTES
    (quant / 'unitas').mkdir(parents=True)
    project_files.check_layout(tmp_path)  # the production routes' own
    (quant / 'biocore_htseq').mkdir()
    with pytest.raises(ValueError, match=r'before #659: data/tmp/smallrna/quant/biocore_htseq\. .*`mv data/tmp/smallrna/quant/<route>'):
        project_files.check_layout(tmp_path)
