#-*- mode:snakemake -*-
"""The smallrna benchmark workflow (#598): the quantification routes compared with the workflow's own (miRge3, mirflowz,
TEsmall, tiny-count, nf-core/smrnaseq, and the 1.0 biocore routes biocore_htseq and biocore_miraligner), run on the
reads a project's own run filtered.

It meets the production workflow only through the project's files: its filtered reads, filter reports and
configuration (rules/project.smk). It never includes smallrna.smk or its rules; it shares the gcfdb modules of the
references both read (Ensembl, miRBase, the UNITAS dump). Its routes write in its own folder, data/tmp/smallrna/benchmark/
(#659), never under the project's quant/. Run it in a benchmark project after the project's own run, which keeps the
filtered reads:

    snakemake quant_all unitas_export biocore_export --notemp
    snakemake -s <repo>/smallrna/benchmark/benchmark.smk -d <project> benchmark_all

with the same container settings for both, then `benchmark.py evaluate --project <project>`. The routes come from
the project's benchmark/config.yaml (benchmark.routes, written by `benchmark.py prepare`); their settings, references
and images from benchmark.config.
"""
configfile: 'config.yaml'
configfile: 'benchmark/config.yaml'

include:
    '../../utils.py'

with open(src_gcf('benchmark.config')) as fh:
    update_config2(config, yaml.load(fh, Loader=Loader) or {})

BENCHMARK_ROUTES_ALL = ('mirge3', 'mirflowz', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')
BENCHMARK_ROUTES = [r.strip() for r in str(config['benchmark']['routes'] or '').split(',') if r.strip()]
if not BENCHMARK_ROUTES or set(BENCHMARK_ROUTES) - set(BENCHMARK_ROUTES_ALL) or len(set(BENCHMARK_ROUTES)) != len(BENCHMARK_ROUTES):
    raise ValueError('benchmark.routes (benchmark/config.yaml): distinct routes from {}, got {!r}'.format(
        ', '.join(BENCHMARK_ROUTES_ALL), config['benchmark']['routes']))
# Set before the routes are included: the TEsmall database and the tiny-count and biocore_htseq references are built on the
# mirflowz reference (gcfdb/mirflowz.db), and tiny-count and biocore_htseq use TEsmall's genome (gcfdb/tesmall.db).
TESMALL_SELECTED = 'tesmall' in BENCHMARK_ROUTES
TINYRNA_SELECTED = 'tinyrna' in BENCHMARK_ROUTES
BIOCORE_HTSEQ_SELECTED = 'biocore_htseq' in BENCHMARK_ROUTES

include:
    'rules/project.smk'
include:
    '../../gcfdb/ensembl.db'
include:
    '../../gcfdb/mirbase.db'
include:
    '../../gcfdb/unitas.db'
include:
    'rules/mirge3.smk'
include:
    'rules/mirflowz.smk'
include:
    'rules/tesmall.smk'
include:
    'rules/tinyrna.smk'
include:
    'rules/smrnaseq.smk'
include:
    'rules/biocore_htseq.smk'
include:
    'rules/biocore_miraligner.smk'
include:
    'rules/records.smk'


rule benchmark_all:
    input:
        [getattr(rules, route + '_all').input for route in BENCHMARK_ROUTES],
        [join(BENCHMARK_INTERIM, route, 'reference.tsv') for route in BENCHMARK_ROUTES if route in RECORDED_ROUTES],
        [join(BENCHMARK_INTERIM, route, 'settings.tsv') for route in BENCHMARK_ROUTES]  # each route's counting settings (#417)
