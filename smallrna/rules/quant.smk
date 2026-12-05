#-*- mode:snakemake -*-
import json

import os

# The workflow's quantification routes (quant.method): UNITAS and biocore 2.0 (#624). Quantifiers compared with them run
# in the smallrna benchmark (smallrna/benchmark/), a workflow of its own that reads a project's files.
QUANT_METHODS = ('unitas', 'biocore')
QUANT_SELECTED = [m.strip() for m in str(config['quant']['method']).split(',')]
# Snakemake benchmark files of the routes' rules (runtime and memory, read by the benchmark's evaluate, #386):
# <rule>/<sample>.tsv per sample, <rule>.tsv per project.
QUANT_BENCHMARKS = join(QUANT_INTERIM, 'benchmarks')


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

# Before the routes: their object rules read the loci table (#556).
include:
    'quant/mirna_loci.smk'
include:
    'quant/unitas.smk'
include:
    'quant/biocore.smk'


def quant_table(route):
    """A route's count table, which the benchmark reads (adapters.TABLES)."""
    return {'unitas': rules.unitas_mirtable.output.counts, 'biocore': rules.biocore_tables.output.mir_counts}[route]


ROUTE_SETTINGS = {'unitas': unitas_settings, 'biocore': biocore_settings}


rule quant_settings:
    """The settings that decide a route's counting (quant/<route>/settings.tsv, #417), read by the benchmark with its
    results: each route's *_settings() in rules/quant/<route>.smk, built from the variables its commands use. Written
    after the count table, with its SHA-256."""
    input:
        table = lambda wildcards: quant_table(wildcards.route)
    output:
        join(QUANT_INTERIM, '{route}', 'settings.tsv')
    params:
        script = src_gcf('quant/scripts/quant_settings.py'),
        settings = lambda wildcards: json.dumps([list(row) for row in ROUTE_SETTINGS[wildcards.route]()])
    wildcard_constraints:
        route = '|'.join(QUANT_METHODS)
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --table {input.table:q} --settings {params.settings:q} --output {output:q}'


def quant_all(wildcards):
    methods = [m.strip() for m in str(config['quant']['method']).split(',')]
    unknown = [m for m in methods if m not in QUANT_METHODS]
    if unknown:
        raise ValueError('quant.method: {} is not a quantification route of the smallrna workflow, which has {}; quantifiers '
                         'compared with these run in the smallrna benchmark (smallrna/benchmark/README.md), not in a '
                         'project'.format(', '.join(unknown), ', '.join(QUANT_METHODS)))
    out = []
    for m in methods:
        if m == 'unitas':
            out.extend(rules.unitas_all.input)
        if m == 'biocore':
            out.extend(rules.biocore_all.input)
    out.extend(join(QUANT_INTERIM, m, 'settings.tsv') for m in methods)  # each route's counting settings (#417)
    return out

rule quant_all:
    input:
        quant_all
