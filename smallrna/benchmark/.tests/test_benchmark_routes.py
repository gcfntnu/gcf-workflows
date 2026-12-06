"""Dry-run contract of the benchmark workflow (benchmark.smk, #598): its routes on a project's own run, their reference
records and settings, and miRge3's library and spike-in selection (moved from the production workflow's tests)."""
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

import pytest
import yaml

from bench_fixture import BENCHMARK_SMK, MIRBASE_GFF_ID, ROOT, ROUTES, configure, dry_run, rule_block, snakemake


def record_as_done(tmp_path, *files):
    """Create files in order (inputs first) and record them as made by the current configuration."""
    for name in files:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.mkdir() if name.endswith('/') else path.touch()
        time.sleep(0.01)
    returncode, output = snakemake(tmp_path, '--touch', '--force', files[-1].rstrip('/'))
    assert returncode == 0, output


@pytest.mark.parametrize('method, rule', [('mirge3', 'mirge3_quant'), ('mirflowz', 'mirflowz_quant'), ('tesmall', 'tesmall_quant'),
                                          ('tinyrna', 'tinyrna_count'), ('smrnaseq', 'smrnaseq_collapse'),
                                          ('biocore_htseq', 'biocore_htseq_count'), ('biocore_miraligner', 'biocore_miraligner_count')])
def test_routes_plan_their_quantifier_and_none_of_the_production_jobs(tmp_path, method, rule):
    """The benchmark runs its routes on the project's filtered reads: no filter, alignment or UNITAS job of the project."""
    returncode, output = dry_run(tmp_path, method)
    assert returncode == 0, output
    assert f'rule {rule}:' in output
    planned = set(re.findall(r'^(?:local)?rule (\w+):', output, re.M))
    assert not {r for r in planned if r.startswith(('smallrna_', 'unitas', 'spikein_', 'star_', 'qc_', 'bfq_', 'merged_fastq'))} - {'unitas_db'}, planned
    assert not planned & {'quant_all', 'multiqc_report'}


@pytest.mark.parametrize('routes, message', [(None, 'benchmark.routes (benchmark/config.yaml): distinct routes from mirge3'),
                                             ('unitas', "got 'unitas'"), ('mirge3,mirge3', "got 'mirge3,mirge3'"), ('mirge', "got 'mirge'")])
def test_routes_must_be_benchmark_routes(tmp_path, routes, message):
    configure(tmp_path, 'mirge3')
    (tmp_path / 'benchmark/config.yaml').write_text(yaml.safe_dump({'benchmark': {'routes': routes}}))
    returncode, output = snakemake(tmp_path, '-n', 'benchmark_all')
    assert returncode != 0 and message in output, output


def test_without_the_projects_run_the_benchmark_says_how_to_run_it(tmp_path):
    configure(tmp_path, 'mirge3')
    shutil.rmtree(tmp_path / 'data/tmp/smallrna/filter')
    returncode, output = snakemake(tmp_path, '-n', 'benchmark_all')
    assert returncode != 0 and 'no filtered reads for SR01' in output and 'run `snakemake quant_all --notemp`' in output


def test_reads_the_workflow_did_not_trim_have_no_minimum_length(tmp_path):
    """filter.trim.quantifier: skip leaves no filter report, so the minimum length miRge3, mirflowz and TEsmall apply is
    unknown: the benchmark stops, naming it."""
    update = lambda s: s.setdefault('filter', {}).setdefault('trim', {}).update(quantifier='skip')
    returncode, output = dry_run(tmp_path, 'smrnaseq', update)
    assert returncode != 0 and "SR01's reads were not trimmed by the workflow (filter.trim.quantifier: skip)" in output, output


def spikeins(quantifier, ref):
    return lambda s: s.setdefault('filter', {}).update(spikein={'quantifier': quantifier, 'ref': ref})


def test_with_bowtie_spikeins_the_routes_read_the_prefilters_reads_and_none_estimates_them(tmp_path):
    returncode, output = dry_run(tmp_path, 'mirge3,mirflowz', spikeins('bowtie', 'smallrna_calibrators'), printshell=True)
    assert returncode == 0, output
    without = 'data/tmp/smallrna/filter/spikein/bowtie/SR01_R1.fastq'
    assert 'ln -sf "$PWD"/' + without in rule_block(output, 'mirge3_quant') and '--spikeIn' not in rule_block(output, 'mirge3_quant')
    library = [line for line in rule_block(output, 'mirge3_project_library').splitlines() if 'mirge3_project_library.py' in line][0]
    assert library.rstrip().endswith('--record data/tmp/smallrna/benchmark/mirge3/spikein.tsv')  # no spike-in FASTA
    assert without in rule_block(output, 'mirflowz_quant')


def test_with_native_spikeins_mirge3_reads_the_trimmed_reads_and_estimates_them(tmp_path):
    """As UNITAS does in the project: the reads with the spike-ins and their FASTA files, gcfdb's and the project's own
    DNA copy; the other routes read the prefilter's reads without spike-ins."""
    returncode, output = dry_run(tmp_path, 'mirge3,mirflowz', spikeins('native', 'smallrna_calibrators,my spikeins.fa'), printshell=True)
    assert returncode == 0, output
    trimmed, without = 'data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq', 'data/tmp/smallrna/filter/spikein/bowtie/SR01_R1.fastq'
    assert 'ln -sf "$PWD"/' + trimmed in rule_block(output, 'mirge3_quant') and '--spikeIn' in rule_block(output, 'mirge3_quant')
    library = rule_block(output, 'mirge3_project_library')
    assert 'data/ext/spikein/fasta/smallrna_calibrators.fa' in library and 'data/tmp/smallrna/filter/spikein/sets/custom1.fa' in library
    assert without in rule_block(output, 'mirflowz_quant') and trimmed not in rule_block(output, 'mirflowz_quant')


def test_the_routes_write_only_the_benchmarks_own_folder_and_references(tmp_path):
    """#659: every output, log and benchmark file of a benchmark_all with all routes is in the benchmark's own folder
    (project_files.BENCHMARK_DIR) or a reference under EXT_DIR; none is under the production workflow's quant/."""
    returncode, output = dry_run(tmp_path, ','.join(ROUTES))
    assert returncode == 0, output
    paths = {p.strip() for m in re.finditer(r'^    (?:output|log|benchmark): (.*)$', output, re.M) for p in m.group(1).split(', ')}
    assert len(paths) > 100 and {p for p in paths if p.startswith('data/tmp/smallrna/benchmark/')}, output
    assert [p for p in paths if not p.startswith(('data/tmp/smallrna/benchmark/', 'data/ext/'))] == []


@pytest.mark.parametrize('left, moved', [('data/tmp/smallrna/quant/mirge3/miR.Counts.csv', 'data/tmp/smallrna/quant/mirge3'),
                                         ('data/tmp/smallrna/quant/benchmarks/tesmall_quant/SR01.tsv', 'data/tmp/smallrna/quant/benchmarks/tesmall_quant')])
def test_route_outputs_of_the_earlier_layout_stop_the_benchmark(tmp_path, left, moved):
    """#659: what a route wrote under quant/ before stops the benchmark workflow with the move to make, rather than
    being read or written again; the production routes' own outputs there do not."""
    configure(tmp_path, 'mirge3')
    for name in ('data/tmp/smallrna/quant/unitas/mir_counts.tsv', 'data/tmp/smallrna/quant/benchmarks/unitas_mirtable.tsv',
                 'data/tmp/smallrna/quant/benchmarks/biocore_tables.tsv', left):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).touch()
        returncode, output = snakemake(tmp_path, '-n', 'benchmark_all')
        if name != left:
            assert returncode == 0, output
    assert returncode != 0 and 'where they were before #659: {}.'.format(moved) in output, output
    assert '`mkdir -p data/tmp/smallrna/benchmark/benchmarks`' in output and '`mv data/tmp/smallrna/quant/<route> data/tmp/smallrna/benchmark/`' in output


def test_the_spikein_quantifier_is_the_runs_from_unitas_settings_record(tmp_path):
    """Without filter.spikein.quantifier in config.yaml the routes follow what UNITAS's settings record shows the run
    used (#659), not the workflow's current default; with neither, the benchmark stops."""
    update = lambda s: s.setdefault('filter', {}).update(spikein={'ref': 'smallrna_calibrators'})
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode != 0 and "neither config.yaml (filter.spikein.quantifier) nor the routes' settings records" in output, output
    table = tmp_path / 'data/tmp/smallrna/quant/unitas/mir_counts.tsv'
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text('miRNA\tSR01\n')
    (table.parent / 'settings.tsv').write_text('field\tvalue\tsource\nrefseq\t_spikein_unitas_formatted.fa\tfilter.spikein\n'
                                               'table_sha256\t{}\t{}\n'.format(hashlib.sha256(table.read_bytes()).hexdigest(), table))
    returncode, output = snakemake(tmp_path, '-n', '-p', 'benchmark_all')
    assert returncode == 0, output
    trimmed = 'data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq'
    assert 'ln -sf "$PWD"/' + trimmed in rule_block(output, 'mirge3_quant') and '--spikeIn' in rule_block(output, 'mirge3_quant')


@pytest.mark.parametrize('trim, expected', [(None, '--minimum-length 16 '),
                                            ({'quantifier': 'fastp', 'fastp': {'args': '-f 4 -t 4 -l 18 -q 15'}}, '--minimum-length 18 ')])
def test_the_minimum_length_comes_from_the_projects_filter_report(tmp_path, trim, expected):
    update = (lambda s: s.setdefault('filter', {}).update(trim=trim)) if trim else None
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    assert expected in rule_block(output, 'mirge3_quant')


def test_filter_reports_with_different_minimum_lengths_stop(tmp_path):
    configure(tmp_path, 'mirge3')
    report = tmp_path / 'data/tmp/smallrna/filter/cutadapt_stages/SR02.filter.json'
    report.write_text(report.read_text().replace('"16"', '"18"'))
    returncode, output = snakemake(tmp_path, '-n', 'benchmark_all')
    assert returncode != 0 and "the samples' filter reports record different minimum lengths: SR01 16, SR02 18" in output, output


def mirge3_command(output):
    return next(line for line in output.splitlines() if 'miRge3.0 ' in line)


@pytest.mark.parametrize('kit, min_length', [('Bioo Scientific NEXTflex Small RNA-Seq Kit v3', 16),
                                             ('Bioo Scientific NEXTflex Small RNA-Seq Kit v4', 16),
                                             ('TruSeq Small RNA Library Prep Kit', 16)])
def test_mirge3_reads_the_filtered_reads_without_its_own_preprocessing(tmp_path, kit, min_length):
    """Like UNITAS and mirflowz: no adapter trimming, NextSeq trimming or UMI collapsing; the kit's minimum length."""
    update = lambda s: s.update(libprepkit=kit, machine='NextSeq 500')
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    quant = rule_block(output, 'mirge3_quant')
    assert all('data/tmp/smallrna/filter/cutadapt/{}_R1.fastq'.format(s) in quant.split('output:', 1)[0]
               for s in ('SR01', 'SR02', 'SR03', 'SR04'))
    assert 'ln -sf "$PWD"/data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq data/tmp/smallrna/benchmark/mirge3/fastq/SR01.fastq' in quant
    command = ' '.join(mirge3_command(output).split())
    assert '--samples data/tmp/smallrna/benchmark/mirge3/fastq/SR01.fastq,' in command
    assert '--minimum-length {} '.format(min_length) in command
    for option in ('--adapter', '--nextseq-trim', '--uniq-mol-ids'):
        assert option not in command
    assert '--crThreshold 0 ' in command  # no hidden canonical-ratio filter (#347)
    assert 'rule mirge3_symlink:' not in output


def test_mirge3_minimum_length_is_1_without_a_length_filter(tmp_path):
    """With fastp's -L the filter keeps every non-empty read, so miRge3 does too."""
    update = lambda s: s.setdefault('filter', {}).update(trim={'quantifier': 'fastp', 'fastp': {'args': '-L -q 15 -u 40 -n 5 -e 0'}})
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    assert '--minimum-length 1 ' in ' '.join(mirge3_command(output).split())


def test_mirge3_image_and_spikein_come_from_configuration(tmp_path):
    returncode, output = dry_run(tmp_path, 'mirge3', printshell=True)
    assert returncode == 0, output
    assert '--spikeIn' not in mirge3_command(output)
    assert 'quay.io/biocontainers/mirge3' not in (ROOT / 'smallrna/benchmark/rules/mirge3.smk').read_text()


@pytest.mark.parametrize('ref, fasta', [(None, []), ('ERCC92', ['ERCC92']), ('smallrna_calibrators', ['smallrna_calibrators']),
                                        ('smallrna_calibrators, ERCC92', ['smallrna_calibrators', 'ERCC92'])])
def test_mirge3_spikein_index_follows_the_configured_sets(tmp_path, ref, fasta):
    """With filter.spikein.quantifier: native, the spike-in index is built from the gcfdb sets of filter.spikein.ref
    before miRge3 runs; without sets there is none."""
    update = lambda s: s.setdefault('filter', {}).setdefault('spikein', {}).update(ref=ref, **({'quantifier': 'native'} if ref else {}))
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    project = rule_block(output, 'mirge3_project_library')
    command = next(line for line in project.splitlines() if 'mirge3_project_library.py' in line)
    assert ('--library data/ext/mirge3/20-11-2026-2/mouse --output data/tmp/smallrna/benchmark/mirge3/lib/mouse '
            '--record data/tmp/smallrna/benchmark/mirge3/spikein.tsv') in command
    assert command.split('--record data/tmp/smallrna/benchmark/mirge3/spikein.tsv', 1)[1].split() == \
        [f'data/ext/spikein/fasta/{name}.fa' for name in fasta]
    assert 'data/tmp/smallrna/benchmark/mirge3/lib/mouse' in rule_block(output, 'mirge3_quant').split('output:', 1)[0]
    command = ' '.join(mirge3_command(output).split())
    assert '--libraries-path data/tmp/smallrna/benchmark/mirge3/lib --organism-name mouse' in command
    assert ('--spikeIn' in command) == bool(fasta)


@pytest.mark.parametrize('db, name', [('mirbase', 'miRBase'), ('mirgenedb', 'MirGeneDB'), ('MirGeneDB', 'MirGeneDB')])
def test_mirge3_library_release_and_database_selection(tmp_path, db, name):
    update = lambda s: s['quant'].setdefault('mirge3', {}).update(db=db)
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    library = rule_block(output, 'mirge3_library')
    assert '--release-url mirge3/20-11-2026-2 --release 20-11-2026-2 --species mus_musculus --organism-name mouse' in library
    assert '--output data/ext/mirge3/20-11-2026-2/verify/miRge3_lib_mus_musculus.tsv' in library
    reference = rule_block(output, 'mirge3_reference')
    assert (f'--library data/ext/mirge3/20-11-2026-2/mouse --mirna-db {db.lower()} --release 20-11-2026-2 '
            '--verification data/ext/mirge3/20-11-2026-2/verify/miRge3_lib_mus_musculus.tsv') in reference
    command = ' '.join(mirge3_command(output).split())
    assert f'--mir-DB {name} --libraries-path data/tmp/smallrna/benchmark/mirge3/lib --organism-name mouse' in command
    assert 'data/tmp/smallrna/benchmark/mirge3/reference.tsv' in rule_block(output, 'benchmark_all')


def test_explicit_mirge3_release_selects_its_own_directory(tmp_path):
    update = lambda s: s.setdefault('db', {}).setdefault('mirge3', {}).update(release='01-12-2026')
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    assert '--release-url mirge3/01-12-2026' in rule_block(output, 'mirge3_library')
    assert '--library data/ext/mirge3/01-12-2026/mouse ' in rule_block(output, 'mirge3_project_library')


def test_sourceforge_library_stays_at_its_old_place(tmp_path):
    update = lambda s: s.setdefault('db', {}).setdefault('mirge3', {}).update(release='sourceforge')
    returncode, output = dry_run(tmp_path, 'mirge3', update, printshell=True)
    assert returncode == 0, output
    assert 'rule mirge3_library:' not in output
    assert 'data/ext/mirge3/mus_musculus/mouse/index.Libs/mouse_snorna.3.ebwt' in rule_block(output, 'mirge3_prebuild')
    reference = rule_block(output, 'mirge3_reference')
    assert '--library data/ext/mirge3/mus_musculus/mouse --mirna-db mirbase --release sourceforge  --output' in reference
    assert '--library data/ext/mirge3/mus_musculus/mouse --output' in rule_block(output, 'mirge3_project_library')


LIBRARY = 'data/ext/mirge3/20-11-2026-2/verify/miRge3_lib_mus_musculus.tsv'


def test_switching_the_mirna_database_reruns_the_reference_check(tmp_path):
    """reference.tsv names the database it checked, so a switch in an existing workdir checks and records it again."""
    configure(tmp_path, 'mirge3', lambda s: s['quant'].setdefault('mirge3', {}).update(db='mirbase'))
    record_as_done(tmp_path, LIBRARY, 'data/tmp/smallrna/benchmark/mirge3/reference.tsv')
    returncode, output = dry_run(tmp_path, 'mirge3', lambda s: s['quant']['mirge3'].update(db='mirgenedb'),
                                 target='data/tmp/smallrna/benchmark/mirge3/reference.tsv')
    assert returncode == 0, output
    assert "Params have changed since last execution" in rule_block(output, 'mirge3_reference')
    assert "before: 'mirbase' now: 'mirgenedb'" in rule_block(output, 'mirge3_reference')


def test_changing_the_spikein_sets_rebuilds_the_project_library(tmp_path):
    """Each project's spike-in index is part of its own library, rebuilt when its sets change."""
    spikein = lambda ref: lambda s: s.setdefault('filter', {}).setdefault('spikein', {}).update(ref=ref, quantifier='native')
    configure(tmp_path, 'mirge3', spikein('smallrna_calibrators'))
    record_as_done(tmp_path, LIBRARY, 'data/ext/spikein/fasta/smallrna_calibrators.fa', 'data/ext/spikein/fasta/ERCC92.fa',
                   'data/tmp/smallrna/benchmark/mirge3/lib/mouse/', 'data/tmp/smallrna/benchmark/mirge3/spikein.tsv')
    returncode, output = dry_run(tmp_path, 'mirge3', target='data/tmp/smallrna/benchmark/mirge3/lib/mouse')
    assert returncode == 0, output
    assert 'Nothing to be done' in output
    returncode, output = dry_run(tmp_path, 'mirge3', spikein('ERCC92'), target='data/tmp/smallrna/benchmark/mirge3/lib/mouse')
    assert returncode == 0, output
    assert 'rule mirge3_project_library:' in output


@pytest.mark.parametrize('update, message', [
    (lambda s: s['quant'].setdefault('mirge3', {}).update(db='mirbase22'), "quant.mirge3.db: mirbase or mirgenedb, got 'mirbase22'"),
    (lambda s: s.setdefault('db', {}).setdefault('mirge3', {}).update(release=None), 'db.mirge3.release is not set')])
def test_invalid_mirge3_selection_fails_at_load(tmp_path, update, message):
    returncode, output = dry_run(tmp_path, 'mirge3', update)
    assert returncode != 0
    assert message in output


@pytest.mark.parametrize('db, name', [('mirbase', 'miRBase'), ('mirgenedb', 'MirGeneDB')])
def test_mirge3_counts_are_made_from_its_mapped_reads(tmp_path, db, name):
    """miR.Counts.csv comes from mapped.csv with the library's merge file; miRge3's own table is kept (#349)."""
    returncode, output = dry_run(tmp_path, 'mirge3', lambda s: s['quant'].setdefault('mirge3', {}).update(db=db),
                                 printshell=True)
    assert returncode == 0, output
    quant = rule_block(output, 'mirge3_quant')
    assert 'data/tmp/smallrna/benchmark/mirge3/miR.Counts.mirge3.csv' in quant and 'benchmark/mirge3/mapped.csv' in quant
    counts = rule_block(output, 'mirge3_counts')
    assert 'output: data/tmp/smallrna/benchmark/mirge3/miR.Counts.csv' in counts
    assert f'--merges data/tmp/smallrna/benchmark/mirge3/lib/mouse/annotation.Libs/mouse_merges_{name}.csv' in counts


def test_recorded_routes_write_their_mirbase_release_and_table_checksum(tmp_path):
    """benchmark/<route>/reference.tsv for mirflowz, TEsmall, tiny-count, nf-core/smrnaseq, biocore_htseq and biocore_miraligner (#407),
    written after the route's count table with its SHA-256: db.mirbase.release, the mirflowz reference, gcfdb's miRBase
    files or miraligner's database written from them; NA for a db.mirflowz.custom reference; UNITAS and miRge3 write their
    own."""
    returncode, output = dry_run(tmp_path, 'mirflowz,tesmall,tinyrna,smrnaseq,biocore_htseq,biocore_miraligner', printshell=True)
    assert returncode == 0, output
    blocks = {re.search(r'output: data/tmp/smallrna/benchmark/(\w+)/reference.tsv', b).group(1): b for b in output.split('rule quant_reference:')[1:]}
    assert sorted(blocks) == ['biocore_htseq', 'biocore_miraligner', 'mirflowz', 'smrnaseq', 'tesmall', 'tinyrna']
    tables = {'mirflowz': 'mirflowz/all_mirna_counts.tab', 'tesmall': 'tesmall/tesmall_counts.tsv', 'tinyrna': 'tinyrna/tinyrna_counts.tsv',
              'smrnaseq': 'smrnaseq/mirna.tsv', 'biocore_htseq': 'biocore_htseq/htseq_counts.tsv', 'biocore_miraligner': 'biocore_miraligner/mirna.tsv'}
    for route, block in blocks.items():
        table = f'data/tmp/smallrna/benchmark/{tables[route]}'
        assert f'input: {table}' in block  # written after its count table
        assert f'sha=$(sha256sum {table} | cut' in block and f'"$sha" {table} > data/tmp/smallrna/benchmark/{route}/reference.tsv' in block
        reference = {'smrnaseq': 'data/ext/mirbase/mus_musculus/release-23.1',
                     'biocore_miraligner': f'data/ext/biocore_miraligner/mirbase-23.1/mus_musculus/gff-{MIRBASE_GFF_ID}/db.v1'}.get(
            route, 'data/ext/mirflowz/mirbase-23.1_ensembl-116/mus_musculus')
        # and the identity of the GFF its annotation was built from (#440), which names its gff-<ID> files
        assert f'mirbase db.mirbase.release 23.1 db.mirbase.release {reference} {MIRBASE_GFF_ID} "$sha"' in block
        assert "reference\\t%s\\tconfiguration\\nmirna_gff_id\\t%s\\tconfiguration" in block
    refs = tmp_path / 'refs'
    refs.mkdir()
    files = {key: refs / name for key, name in (('genome', 'genome.fa.gz'), ('gtf', 'genes.gtf.gz'), ('mirna_gff', 'mirna.gff3'))}
    for path in files.values():
        path.touch()
    custom = lambda s: s.setdefault('db', {}).setdefault('mirflowz', {}).update(custom=dict(name='reduced', **{k: str(v) for k, v in files.items()}))
    returncode, output = dry_run(tmp_path, 'tinyrna', custom, printshell=True)
    assert returncode == 0, output
    assert 'NA db.mirflowz.custom NA db.mirflowz.custom data/ext/mirflowz/custom-reduced/mus_musculus custom "$sha"' in rule_block(output, 'quant_reference')
    returncode, output = dry_run(tmp_path, 'mirge3')
    assert returncode == 0, output
    assert 'quant_reference' not in output


def test_route_steps_write_the_benchmark_files_the_benchmark_reads(tmp_path):
    """Every step benchmark/resources.py counts for a method declares its Snakemake benchmark file where resources.jobs
    reads it (#386): quant/benchmarks/<rule>/<sample>.tsv per sample, <rule>.tsv per project; the shared reference builds
    in their reference's benchmarks/ folder."""
    sys.path.insert(0, str(ROOT / 'smallrna/benchmark'))
    import resources
    returncode, output = dry_run(tmp_path, ','.join(ROUTES))
    assert returncode == 0, output
    declared = {}
    for block in output.split('\nrule ')[1:]:
        match = re.search(r'^    benchmark: (\S+)$', block, re.M)
        if match:
            declared.setdefault(block.split(':', 1)[0], set()).add(match.group(1))
    base = 'data/tmp/smallrna/benchmark/benchmarks/'
    samples = {Path(p).stem for p in declared['tesmall_quant']}
    assert len(samples) == 4 and set(resources.STEPS) == {'unitas', 'biocore', *ROUTES}
    for method, steps in resources.STEPS.items():
        if method in ('unitas', 'biocore'):  # the project's own (smallrna/.tests/test_quant_methods.py)
            continue
        for step, per_sample, kind in steps:
            if kind == 'classes':  # biocore_htseq's ncRNA tables (#503): human only, this fixture is mouse
                assert step not in declared
                continue
            expected = {f'{base}{step}/{s}.tsv' for s in samples} if per_sample else {f'{base}{step}.tsv'}
            assert declared.get(step) == expected, (method, step)
    # shared builds: in the reference they built, so a file never describes another reference
    reference = 'data/ext/{}/mirbase-23.1_ensembl-116/mus_musculus'
    assert declared['mirflowz_prepare'] == {reference.format('mirflowz') + '/benchmarks/mirflowz_prepare.tsv'}
    assert declared['mirflowz_annotation'] == {reference.format('mirflowz') + f'/gff-{MIRBASE_GFF_ID}/benchmarks/mirflowz_annotation.tsv'}
    assert declared['tesmall_genome'] == {reference.format('tesmall') + '/benchmarks/tesmall_genome.tsv'}
    assert declared['tesmall_db'] == {reference.format('tesmall') + f'/gff-{MIRBASE_GFF_ID}/unitas-05-12-2026/benchmarks/tesmall_db.tsv'}
    assert declared['biocore_htseq_bowtie2_index'] == {reference.format('biocore_htseq') + '/benchmarks/biocore_htseq_bowtie2_index.tsv'}
    assert declared['biocore_miraligner_db'] == {
        f'data/ext/biocore_miraligner/mirbase-23.1/mus_musculus/gff-{MIRBASE_GFF_ID}/db.v1/benchmarks/biocore_miraligner_db.tsv'}


ALL_ROUTES = ','.join(ROUTES)


def settings_of(output):
    """{route: (settings [(field, value, source)], the quant_settings command's words)} of a dry run printed with -p."""
    import json
    import shlex
    out = {}
    for block in output.split('rule quant_settings:')[1:]:
        route = re.search(r'output: data/tmp/smallrna/benchmark/(\w+)/settings.tsv', block).group(1)
        line = next(line for line in block.splitlines() if 'quant_settings.py' in line)
        words = shlex.split(line.split('Shell command:', 1)[-1])
        out[route] = ([tuple(row) for row in json.loads(words[words.index('--settings') + 1])], words)
    return out


def test_each_route_records_the_settings_its_commands_use(tmp_path):
    """#417: quant_settings writes quant/<route>/settings.tsv for every selected route, after its count table, from the
    same values its commands use, so the record and the run cannot differ."""
    returncode, output = dry_run(tmp_path, ALL_ROUTES, printshell=True)
    assert returncode == 0, output
    settings = settings_of(output)
    assert sorted(settings) == sorted(ALL_ROUTES.split(','))
    fields = {route: {f: (v, s) for f, v, s in rows} for route, (rows, _) in settings.items()}
    assert fields['tinyrna']['mismatch'] == ('0', 'quant.tinyrna.mismatch') and fields['tinyrna']['normalize_by_genomic_hits'][0] == 'True'
    assert fields['tesmall']['order'] == ('miRNA,hairpin,structural_RNA,exon,TE,intron,piRNA_cluster', 'quant.tesmall.order')
    assert '--crThreshold 0' in fields['mirge3']['arguments'][0] and fields['mirge3']['mir_db'] == ('miRBase', 'quant.mirge3.db')
    # the record holds what the commands run with
    for route, rule, field in (('tinyrna', 'tinyrna_align', 'bowtie'), ('smrnaseq', 'smrnaseq_align', 'bowtie'),
                               ('tesmall', 'tesmall_quant', 'arguments'), ('biocore_htseq', 'biocore_htseq_annotate', 'htseq_count'),
                               ('biocore_miraligner', 'biocore_miraligner_align', 'miraligner')):
        recorded = fields[route][field][0].split(' (')[0].replace('--no-trim ', '').replace(' -freq', '')
        assert recorded in ' '.join(rule_block(output, rule).split()), (route, recorded)
    mirflowz_words = settings['mirflowz'][1]
    assert mirflowz_words[mirflowz_words.index('--recorded') + 1].endswith('mirflowz_config.yaml:minimum_length,overlap,max_n,max_length_reads,nh,'
                                                                          'extension,error_rate,q_value,p_value')
    sys.path.insert(0, str(ROOT / 'smallrna/benchmark/rules/scripts'))
    import mirge3_counts
    assert 'needs {} exact reads'.format(mirge3_counts.MIN_PROJECT_EXACT) in fields['mirge3']['project_rule'][0]


def test_quant_settings_script_binds_the_record_to_its_table(tmp_path):
    import json
    script = ROOT / 'smallrna/benchmark/rules/scripts/quant_settings.py'  # the benchmark's copy, with --recorded
    table = tmp_path / 'all_mirna_counts.tab'
    table.write_text('ID\tS1\nmiR-1\t5\n')
    run_config = tmp_path / 'mirflowz_config.yaml'
    run_config.write_text('nh: 100\nmax_length_reads: 30\nerror_rate: 0.1\nmir_list: ["isomir", "mirna"]\n')
    out = tmp_path / 'settings.tsv'
    cmd = [sys.executable, str(script), '--table', str(table), '--settings', json.dumps([['adapter', 'TGGAATTC', 'kit']]),
           '--recorded', '{}:nh,max_length_reads,error_rate'.format(run_config), '--output', str(out)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert out.read_text() == ('field\tvalue\tsource\nadapter\tTGGAATTC\tkit\nnh\t100\tmirflowz_config.yaml\n'
                               'max_length_reads\t30\tmirflowz_config.yaml\nerror_rate\t0.1\tmirflowz_config.yaml\n'
                               'table_sha256\t{}\t{}\n'.format(hashlib.sha256(table.read_bytes()).hexdigest(), table))
    for settings, recorded, message in ((json.dumps([['a', '1', 'x'], ['a', '2', 'x']]), None, 'fields must be unique'),
                                        (json.dumps([['a', 'x\ty', 's']]), None, 'a tab or a line break'),
                                        (json.dumps([['a', '1', 'x']]), '{}:nh,absent'.format(run_config), 'has no absent')):
        result = subprocess.run(cmd[:4] + ['--settings', settings] + (['--recorded', recorded] if recorded else []) + ['--output', str(out)],
                                capture_output=True, text=True)
        assert result.returncode != 0 and message in result.stderr, result.stderr


# Peak memory (MB) per job measured with the benchmark files on public data at full depth (#386). Rules with a fixed
# reservation declare at least their peak. The rules that scale with their filtered reads (mem_from_reads in
# rules/project.smk) declare at least each peak for the filtered FASTQ (MB) it was measured on: per sample for
# TEsmall and seqcluster (the largest plasma sample, 17.5M filtered reads of about 112 bytes), and summed over the
# project for miRge3's one job (three Giraldez pools, the six plasma samples subsampled, and at full depth).
FIXED_PEAK_MB = {'tinyrna_align': 5751, 'tinyrna_count': 1471}
SCALED_PEAK_MB = {'tesmall_quant': [(1960, 6553)], 'smrnaseq_collapse': [(1960, 646)],
                  'mirge3_quant': [(70, 1587), (199, 1814), (464, 3081), (2495, 7523), (8300, 15550)]}
SCALED_RULE_FILES = {'tesmall_quant': 'tesmall.smk', 'smrnaseq_collapse': 'smrnaseq.smk',
                     'mirge3_quant': 'mirge3.smk'}


def test_heavy_quant_rules_reserve_at_least_their_measured_memory(tmp_path):
    """Fixed reservations (dry run) and read-scaled ones (mem_from_reads, as each rule calls it) cover the peaks."""
    returncode, output = dry_run(tmp_path, 'mirge3,tesmall,tinyrna,smrnaseq')
    assert returncode == 0, output
    for rule, peak in FIXED_PEAK_MB.items():
        declared = re.search(r'mem_mb=(\d+)', rule_block(output, rule))
        assert declared and int(declared.group(1)) >= peak, (rule, declared and declared.group(0), peak)
    # Snakemake computes an input-dependent reservation only when the job starts (a dry run shows <TBD>), so the
    # helper is taken from rules/project.smk and called as each rule calls it.
    helper = re.search(r'^def mem_from_reads\(.*?(?=^\S)', (ROOT / 'smallrna/benchmark/rules/project.smk').read_text(), re.M | re.S)
    assert helper, 'mem_from_reads not found in rules/project.smk'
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
        source = (ROOT / 'smallrna/benchmark/rules' / SCALED_RULE_FILES[rule]).read_text().split('rule {}:'.format(rule), 1)[-1].split('\nrule ', 1)[0]
        call = re.search(r'mem_mb = (mem_from_reads\(.*\))', source)
        assert call, '{}: no one-line "mem_mb = mem_from_reads(...)" in {}'.format(rule, SCALED_RULE_FILES[rule])
        call = call.group(1)
        mem = eval(call, namespace)
        files = 2 if rule == 'mirge3_quant' else 1    # miRge3's one job reads all samples' FASTQ: the sizes add up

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
