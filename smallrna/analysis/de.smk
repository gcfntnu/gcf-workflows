#-*- mode: snakemake -*-
"""Differential expression of a project's miRNAs, one result per statistical model (#564,
smallrna/docs/differential-expression.md). An analysis entry file (docs/models.md): production never includes it.
Run from the project directory after production:

    snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --cores 4 de_all
"""
import os

include: os.path.join(os.getcwd(), 'Snakefile')
include: '../../common/models.smk'

DE_DEFAULTS = src_gcf('de.defaults.yaml')
DE_SCRIPT = src_gcf('scripts/de.R')
DE_ROUTE = config['quant']['method']
DE_DIR = join(ANALYSIS_INTERIM, 'de', DE_ROUTE)
DE_IO = ['name', 'counts', 'features', 'samples', 'results', 'volcano', 'record']


def de_tables(wildcards):
    """The route's delivered miRNA tables; only routes that export them from a validated object have them."""
    if DE_ROUTE + '_export' not in {rule.name for rule in workflow.rules}:
        raise ValueError('de: quant.method {} has no delivered miRNA tables (an {}_export rule)'.format(DE_ROUTE, DE_ROUTE))
    export = getattr(rules, DE_ROUTE + '_export').output
    return {'counts': export.mir_counts, 'features': export.mir_features}


rule smallrna_de:
    input:
        unpack(de_tables),
        samples = join(INTERIM_DIR, 'sample_info.tsv')
    output:
        results = join(DE_DIR, '{model}', 'results.tsv'),
        volcano = join(DE_DIR, '{model}', 'volcano.pdf'),
        record = join(DE_DIR, '{model}', 'record.json')
    params:
        script = DE_SCRIPT,
        args = lambda wildcards: model_args(wildcards.model, DE_DEFAULTS, reserved=DE_IO)
    threads: 1
    resources:
        mem_mb = 2000
    log:
        join(DE_DIR, '{model}', 'de.log')
    wildcard_constraints:
        model = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
    container:
        'docker://' + config['docker']['sartools']
    shell:
        'Rscript {params.script:q} --name={wildcards.model:q} --counts={input.counts:q} --features={input.features:q} '
        '--samples={input.samples:q} --results={output.results:q} --volcano={output.volcano:q} --record={output.record:q} '
        '{params.args:q} > {log:q} 2>&1'


rule de_all:
    input:
        lambda wildcards: expand(rules.smallrna_de.output, model=get_models())
