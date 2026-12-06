#-*- mode:snakemake -*-
"""What the benchmark's routes take from the project's own run (#598), found from its files by project_files.py, which
`benchmark.py evaluate` reads them with too: the reads the project's routes read, kept by `snakemake quant_all
--notemp`, the minimum read length its filter applied, and its spike-in settings. They are the benchmark's inputs, not
outputs of its rules, so the benchmark plans none of the production workflow's jobs.

The names are those the routes used in the production workflow, so their rules are as they were there.
"""
import importlib.util
import os

_spec = importlib.util.spec_from_file_location('project_files', os.path.join(os.path.dirname(str(workflow.current_basedir)), 'project_files.py'))
project_files = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(project_files)  # by path: the benchmark's other modules must not shadow ones Snakemake imports

if FILTER_INTERIM != project_files.FILTER_DIR:
    raise ValueError('the benchmark reads the project\'s filtered reads under {}, but interim_dir (or GCF_INTERIM) puts the '
                     'filter outputs in {}'.format(project_files.FILTER_DIR, FILTER_INTERIM))

SAMPLES = [str(name) for name in config.get('samples', {}).keys()]
if not SAMPLES:
    raise ValueError('the project\'s config.yaml lists no samples')

# The benchmark's own folder (#659): each route writes BENCHMARK_INTERIM/<route>/, beside the production workflow's
# quant/, which the benchmark never writes (the filter check above puts both under the same interim directory).
# Outputs of an earlier layout under quant/ stop it, with the move to make.
BENCHMARK_INTERIM = project_files.BENCHMARK_DIR
project_files.check_layout('.')

# Snakemake benchmark files of the routes' rules (runtime and memory, read by the benchmark's evaluate, #386):
# <rule>/<sample>.tsv per sample, <rule>.tsv per project. The shared reference builds of gcfdb/mirflowz.db,
# gcfdb/tesmall.db, gcfdb/biocore_htseq.db and gcfdb/biocore_miraligner.db write theirs in the reference they built
# (<reference>/benchmarks/<rule>.tsv), not here.
BENCHMARK_FILES = join(BENCHMARK_INTERIM, 'benchmarks')


def mem_from_reads(floor_mb, per_mb, base_mb=0, key='fastq'):
    """mem_mb for a rule whose memory grows with its filtered reads: the larger of floor_mb and base_mb plus per_mb
    times the size in MB of the job's input `key` (the filtered FASTQ, or the sum over a list of them; an int for a
    positional input). Calibrated with benchmark files on public data at full depth (#386). Snakemake computes it once
    the reads exist and caps it at --resources mem_mb; --set-resources <rule>:mem_mb=<MB> overrides it."""
    def mem_mb(wildcards, input):
        paths = input[key] if isinstance(key, int) else getattr(input, key)
        size = sum(os.path.getsize(p) for p in ([paths] if isinstance(paths, str) else paths))
        return max(floor_mb, int(base_mb + per_mb * size / 1e6))
    return mem_mb


def _reads_pattern(find):
    """The folder of every sample's reads that `find(project, sample)` names, as a pattern with a {sample} wildcard."""
    folders = sorted({os.path.dirname(str(find('.', sample))) for sample in SAMPLES})
    if len(folders) != 1:
        raise ValueError('the project\'s samples have their filtered reads in different folders: {}'.format(', '.join(folders)))
    return join(folders[0], '{sample}_R1.fastq')


# The reads every route but miRge3 reads: the spike-in prefilter's whenever filter.spikein.ref lists sets, otherwise the
# trimming route's. miRge3 estimates spike-ins itself, so with filter.spikein.quantifier: native it reads the trimmed
# reads, spike-ins included, as UNITAS does in the project.
ROUTE_READS = _reads_pattern(project_files.route_reads)
NATIVE_READS = _reads_pattern(project_files.filtered_fastq)


def get_filtered_fastq(wildcards):
    return {'R1': ROUTE_READS}


def native_spikein_fastq_pattern():
    return NATIVE_READS


_MIN_LENGTH = []


def filtered_min_length():
    """The final minimum length of the filtered reads (None: only empty reads removed), for routes that apply one of
    their own, from the project's filter reports; a project whose reads the workflow did not trim has none, so it stops."""
    if not _MIN_LENGTH:
        _MIN_LENGTH.append(project_files.minimum_length('.', SAMPLES))
    return _MIN_LENGTH[0]


# The project's spike-in sets (filter.spikein.ref) and whether its quantifiers estimate them (filter.spikein.quantifier:
# native, as its run had it: UNITAS's settings record, #659); the FASTA files are those its run read: gcfdb's sets in
# EXT_DIR, a project's own files as their DNA copy in the filter folder, numbered custom1, custom2, ... in the order listed.
SPIKEIN_REF_SETS, _SPIKEIN_QUANTIFIER, _ = project_files.spikein_settings('.')
SPIKEIN_NATIVE = bool(SPIKEIN_REF_SETS) and _SPIKEIN_QUANTIFIER == 'native'


def native_spikein_fasta():
    if not SPIKEIN_NATIVE:
        return []
    custom = [name for name in SPIKEIN_REF_SETS if project_files.CUSTOM_SPIKEIN.search(name)]
    return [join(FILTER_INTERIM, 'spikein', 'sets', 'custom{}.fa'.format(custom.index(name) + 1)) if name in custom
            else join(EXT_DIR, 'spikein', 'fasta', name + '.fa') for name in SPIKEIN_REF_SETS]
