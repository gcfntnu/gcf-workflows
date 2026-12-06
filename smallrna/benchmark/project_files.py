"""What a smallrna project's own run left for the benchmark (#598): the reads after each filter pass, the filter
reports, the project's spike-in settings and the records its run wrote, found by their place in the project's directory.

The benchmark meets the production workflow only through these files: `benchmark.py evaluate` reads them for the
oracle and the filter losses, and the benchmark workflow (benchmark.smk) runs its routes on the reads the project's
own routes read. The filter's reads are temporary in the workflow, so the project runs `snakemake quant_all --notemp`.
The benchmark's own routes write in a folder of their own, BENCHMARK_DIR (#659), never under the production
workflow's quant/.

Every function takes `fail(message)`, which must not return: by default it raises ValueError (the benchmark workflow),
benchmark.py passes its own, which exits with the message.
"""
import hashlib
import json
from pathlib import Path
import re
import shlex

import yaml

# The filter's folder in a project (the workflow's interim directory, data/tmp, and its name, smallrna).
FILTER_DIR = 'data/tmp/smallrna/filter'
# The spike-in setting a project's run used (#659), from its production routes' settings records (quant/<route>/settings.tsv,
# written by quant_settings after the count table, with that table's SHA-256, #417); every benchmark project runs both.
# UNITAS's refseq row names the spike-in FASTA (rules/quant/unitas.smk, spikein_unitas) only when it estimated the
# spike-ins itself (native); biocore 2.0's spike-ins row says whether the run had spike-ins at all (rules/quant/biocore.smk,
# biocore_settings). Not the workflow's default: the evaluating checkout's may differ from the one the run had.
QUANT_DIR = 'data/tmp/smallrna/quant'
RECORD_TABLES = {'unitas': 'unitas/mir_counts.tsv', 'biocore': 'biocore/mir_counts.tsv'}
UNITAS_SPIKEIN_FASTA = '_spikein_unitas_formatted.fa'
BIOCORE_NO_SPIKEINS = 'none'
# The benchmark's own folder (#659), beside quant/: each of its routes writes BENCHMARK_DIR/<route>/ (count tables,
# reference and settings records, what it builds in the project), its rules' Snakemake benchmark files go to
# BENCHMARK_DIR/benchmarks/. The production workflow's routes keep quant/<route>/ and quant/benchmarks/.
BENCHMARK_DIR = 'data/tmp/smallrna/benchmark'
PRODUCTION_ROUTES = ('unitas', 'biocore')
BENCHMARK_ROUTES = ('mirge3', 'mirflowz', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')

# The reads the oracle counts (rules/filter/cliptrim.smk): with Bowtie spike-ins (filter.spikein.ref lists sets, a
# project setting the workflow defaults to none, and filter.spikein.quantifier is bowtie) the prefilter's reads,
# which every method reads; otherwise the trimming route's (cutadapt, the kit default; fastp; fastq with
# filter.trim.quantifier: skip). With native spike-ins UNITAS and miRge3 read the trimmed reads, and the prefilter
# runs only for the other methods, so the trimmed reads are the ones every selection leaves. The prefilter reads the
# trimming route's reads, so with --notemp both remain.
SPIKEIN_STAGE = 'spikein/bowtie'
# With native spike-ins a project's run keeps neither the prefilter's reads nor its alignments (temporary): this remakes
# both for every sample, and the filter's counts from them, also where the counts are left (#654 review). The benchmark's
# routes read the reads, its class summary the alignments and counts (classes.filter_spikeins).
NATIVE_PREFILTER = 'snakemake --notemp --forcerun spikein_bowtie {}/spikein/spikein_counts.tsv'.format(FILTER_DIR)
TRIM_STAGES = ('cutadapt', 'fastp', 'fastq')

# The passes of each trimming route (rules/filter/cutadapt.smk, cliptrim.smk), by the folder of the reads after them.
# The reads after the adapter pass still carry the kit's random ends, which the next pass cuts (cutadapt -u, fastp
# -f/-t, as its JSON report records); with filter.trim.quantifier: skip the workflow trims nothing (`input`).
ROUTE_PASSES = {'cutadapt': [('adapter', 'cutadapt_trimmed'), ('filter', 'cutadapt_filtered'), ('artefacts', 'cutadapt')],
                'fastp': [('adapter', 'fastp_trimmed'), ('filter', 'fastp')], 'fastq': [('input', 'fastq')]}
END_OPTIONS = {'cutadapt': {'-u': 'cut', '--cut': 'cut'},
               'fastp': {'-f': 'front', '--trim_front1': 'front', '-t': 'tail', '--trim_tail1': 'tail'}}
# The option of the filter pass that sets the final minimum read length, per trimming route.
LENGTH_OPTIONS = {'cutadapt': ('-m', '--minimum-length'), 'fastp': ('-l', '--length_required')}
# filter.spikein.ref entries that are the project's own FASTA files (rules/quant/spikein.smk), not gcfdb's sets.
CUSTOM_SPIKEIN = re.compile(r'\.(fa|fasta)$')


def _raise(message):
    raise ValueError(message)


def route_dir(quant_dir, route):
    """A route's output folder, from the project's quant directory: quant/<route>/ for a production route, the
    benchmark's own BENCHMARK_DIR/<route>/ beside it for the others (#659). Its parent holds the route's Snakemake
    benchmark files (benchmarks/)."""
    quant = Path(quant_dir)
    return quant / route if route in PRODUCTION_ROUTES else quant.parent / Path(BENCHMARK_DIR).name / route


def check_layout(project, fail=_raise):
    """Stops on benchmark route outputs under the production workflow's quant/, where they were before #659: route
    folders and their rules' Snakemake benchmark files. Nothing is read from there; the message names the move."""
    quant = Path(project) / QUANT_DIR
    left = [quant / route for route in BENCHMARK_ROUTES if (quant / route).exists()]
    left += sorted(path for path in (quant / 'benchmarks').glob('*') if path.name.startswith(tuple(r + '_' for r in BENCHMARK_ROUTES)))
    if left:
        fail('benchmark route outputs under the production workflow\'s quant folder, where they were before #659: {}. '
             'The benchmark reads and writes them under {} since. Remove them and run benchmark_all again (after a dry '
             'run); or, only to evaluate them again as they are, move them there: `mkdir -p {}/benchmarks`, then '
             '`mv {}/<route> {}/` and `mv {}/benchmarks/<route>_* {}/benchmarks/`, none onto a path already there. '
             'Snakemake keeps no records of moved outputs, so it does not rerun them when a setting changes later '
             '(smallrna/benchmark/routes.md). Evaluations written before stay as they are'.format(
                 ', '.join(str(path.relative_to(project)) for path in left[:4]) + (' and {} more'.format(len(left) - 4) if len(left) > 4 else ''),
                 BENCHMARK_DIR, BENCHMARK_DIR, QUANT_DIR, BENCHMARK_DIR, QUANT_DIR, BENCHMARK_DIR))


def settings_record(project, route, fail=_raise):
    """{field: value} of a production route's settings record, None when the project has none. A record written for another
    count table fails, and so does one older than the table: a recount with another spike-in setting can leave the miRNA
    table byte for byte the same (#661 review)."""
    quant = Path(project) / QUANT_DIR
    path, table = quant / route / 'settings.tsv', quant / RECORD_TABLES[route]
    if not path.is_file():
        return None
    rows = [line.split('\t') for line in path.read_text().splitlines()]
    fields = {row[0]: row[1] for row in rows[1:] if len(row) == 3}
    if not rows or rows[0] != ['field', 'value', 'source'] or 'table_sha256' not in fields:
        fail('{}: not a settings record with a table_sha256 row'.format(path))
    if not table.is_file() or hashlib.sha256(table.read_bytes()).hexdigest() != fields['table_sha256']:
        fail('{}: written for another count table than {}; run `snakemake quant_all --notemp` in the project'.format(path, table))
    if path.stat().st_mtime_ns < table.stat().st_mtime_ns:
        fail('{}: older than {}, which was counted again; run `snakemake quant_all --notemp` in the project'.format(path, table))
    return fields


def recorded_spikeins(project, fail=_raise):
    """(setting, source) of the project's run from its settings records: 'native' (UNITAS's refseq names the spike-in
    FASTA), 'bowtie' (spike-ins by biocore 2.0's record, not native by UNITAS's), 'none' (none by biocore 2.0's record);
    (None, None) when the records do not show it."""
    unitas, biocore = settings_record(project, 'unitas', fail), settings_record(project, 'biocore', fail)
    where = lambda *routes: ', '.join('{}/{}/settings.tsv'.format(QUANT_DIR, r) for r in routes)
    if unitas is not None and UNITAS_SPIKEIN_FASTA in unitas.get('refseq', '').split(','):
        return 'native', where('unitas')
    if biocore is None or 'spike-ins' not in biocore:
        return None, None
    if biocore['spike-ins'] == BIOCORE_NO_SPIKEINS:
        return 'none', where('biocore')
    return ('bowtie', where('unitas', 'biocore')) if unitas is not None and 'refseq' in unitas else (None, None)


def spikein_settings(project, fail=_raise):
    """(sets, quantifier, source): the spike-in sets filter.spikein.ref lists in the project's config.yaml, in order, and
    the filter.spikein.quantifier its run used, with where it was read (#659): the routes' settings records
    (recorded_spikeins), which a quantifier in config.yaml must match, otherwise config.yaml. Sets with neither fail: the
    workflow's default now may not be the one the run had; so do sets the records say the run did not have. Without
    sets, as in most projects, ([], None, None): no spike-in setting to resolve, so the records are not read."""
    config = yaml.safe_load((Path(project) / 'config.yaml').read_text()) or {}
    spikein = (config.get('filter') or {}).get('spikein') or {}
    sets = [name.strip() for name in str(spikein.get('ref') or '').split(',') if name.strip()]
    if not sets:
        return sets, None, None
    configured, (recorded, source) = spikein.get('quantifier'), recorded_spikeins(project, fail)
    other = 'the project\'s files come from another configuration'
    if recorded == 'none':
        fail('filter.spikein.ref lists {}, but the project\'s run had no spike-ins ({}); {}'.format(', '.join(sets), source, other))
    if recorded is None and configured is None:
        fail('filter.spikein.ref lists {}, but neither config.yaml (filter.spikein.quantifier) nor the routes\' settings records '
             '(quant/unitas and quant/biocore) say which quantifier the project\'s run used; set it in config.yaml as the run '
             'had it'.format(', '.join(sets)))
    if recorded is not None and configured is not None and configured != recorded:
        fail('filter.spikein.quantifier: config.yaml says {}, but the project\'s run had {} ({}); {}'.format(configured, recorded, source, other))
    return (sets, recorded, source) if recorded is not None else (sets, configured, 'config.yaml')


def bowtie_spikeins(project, fail=_raise):
    """Whether the project's run removed spike-ins with the Bowtie prefilter: filter.spikein.ref lists sets (as
    rules/quant/spikein.smk reads it) and its quantifier (spikein_settings) is bowtie."""
    sets, quantifier, _ = spikein_settings(project, fail)
    return bool(sets) and quantifier == 'bowtie'


def trim_route(project, sample, fail=_raise):
    """The one trimming route that left reads for a sample; reads of two routes mean an earlier run with other
    settings, so it fails."""
    filtered = Path(project) / FILTER_DIR
    name = '{}_R1.fastq'.format(sample)
    found = [stage for stage in TRIM_STAGES if (filtered / stage / name).is_file()]
    if not found:
        fail('no filtered reads for {} under {}; run `snakemake quant_all --notemp`'.format(sample, filtered / '|'.join(TRIM_STAGES)))
    if len(found) > 1:
        fail('filtered reads for {} from more than one trimming route: {}; remove those of the earlier run'.format(
            sample, ', '.join(str(filtered / stage / name) for stage in found)))
    return found[0]


def filtered_fastq(project, sample, fail=_raise):
    """The reads of a sample the oracle counts (temporary in the workflow: run quant_all with --notemp): the spike-in
    prefilter's with Bowtie spike-ins, otherwise those of the trimming route (trim_route)."""
    filtered = Path(project) / FILTER_DIR
    name = '{}_R1.fastq'.format(sample)
    if bowtie_spikeins(project, fail):
        if not (filtered / SPIKEIN_STAGE / name).is_file():
            fail('no filtered reads for {} under {}; run `snakemake quant_all --notemp`'.format(sample, filtered / SPIKEIN_STAGE))
        return filtered / SPIKEIN_STAGE / name
    return filtered / trim_route(project, sample, fail) / name


def route_reads(project, sample, fail=_raise):
    """The reads the benchmark's routes read, as every route but UNITAS and miRge3 did in the workflow
    (rules/filter/cliptrim.smk, filtered_fastq_pattern): the spike-in prefilter's whenever filter.spikein.ref lists sets,
    with either quantifier, otherwise the trimming route's. With native spike-ins, of the project's own routes only
    biocore 2.0 reads the prefilter's reads, so a run without it leaves them only when asked for."""
    filtered = Path(project) / FILTER_DIR
    name = '{}_R1.fastq'.format(sample)
    sets, quantifier, _ = spikein_settings(project, fail)
    if not sets:
        return filtered / trim_route(project, sample, fail) / name
    path = filtered / SPIKEIN_STAGE / name
    if not path.is_file():
        how = '`snakemake quant_all --notemp`' if quantifier == 'bowtie' else \
            '`{}` (every sample\'s prefilter reads, alignments and counts; with native spike-ins only biocore 2.0 of the ' \
            'project\'s own routes reads the reads)'.format(NATIVE_PREFILTER)
        fail('no spike-in prefilter reads for {}: {}; run {} in the project'.format(sample, path, how))
    return path


def end_cuts(project, route, sample, fail=_raise):
    """(front, tail): the bases the pass after the adapter pass cuts from each end of a read, from its JSON report."""
    report = Path(project) / FILTER_DIR / '{}_stages'.format(route) / '{}.filter.json'.format(sample)
    if not report.is_file():
        fail('no {} filter report for {}: {}; run `snakemake quant_all --notemp`'.format(route, sample, report))
    data = json.loads(report.read_text())
    args = data['command_line_arguments'] if route == 'cutadapt' else shlex.split(data['command'])
    options, cuts = END_OPTIONS[route], {'front': 0, 'tail': 0}
    for i, arg in enumerate(args):
        name, _, value = arg.partition('=')
        if name in options:
            value = int(value or args[i + 1])
            kind = options[name] if options[name] != 'cut' else 'front' if value >= 0 else 'tail'
            cuts[kind] += abs(value)
    return cuts['front'], cuts['tail']


def minimum_length(project, samples, fail=_raise):
    """The final minimum read length the project's filter applied (None when it set none: only empty reads go), from
    the filter pass's JSON report, the same for every sample. Three routes apply it again themselves (miRge3, mirflowz,
    TEsmall), as the workflow passed them its setting. With filter.trim.quantifier: skip no pass records it, so it
    fails."""
    found = {}
    for sample in samples:
        route = trim_route(project, sample, fail)
        if route not in LENGTH_OPTIONS:
            fail('{}\'s reads were not trimmed by the workflow (filter.trim.quantifier: skip), so no filter report records '
                 'their minimum length, which miRge3, mirflowz and TEsmall apply; the benchmark routes need a trimming route'.format(sample))
        report = Path(project) / FILTER_DIR / '{}_stages'.format(route) / '{}.filter.json'.format(sample)
        if not report.is_file():
            fail('no {} filter report for {}: {}; run `snakemake quant_all --notemp`'.format(route, sample, report))
        data = json.loads(report.read_text())
        args = data['command_line_arguments'] if route == 'cutadapt' else shlex.split(data['command'])
        length = None
        for i, arg in enumerate(args):
            name, _, value = arg.partition('=')
            if name in LENGTH_OPTIONS[route]:
                length = int(value or args[i + 1])
        found[sample] = length
    if len(set(found.values())) > 1:
        fail('the samples\' filter reports record different minimum lengths: {}'.format(
            ', '.join('{} {}'.format(s, n) for s, n in sorted(found.items()))))
    return next(iter(found.values())) if found else None
