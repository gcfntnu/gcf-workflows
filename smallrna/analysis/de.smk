#-*- mode: snakemake -*-
"""Differential expression of a project's miRNAs, one result per statistical model (#564,
smallrna/docs/differential-expression.md). An analysis entry file (docs/models.md): production never includes it.
Run from the project directory after production:

    snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --cores 4 de_all
"""
import hashlib
import os

include: os.path.join(os.getcwd(), 'Snakefile')
include: '../../common/models.smk'

DE_DEFAULTS = src_gcf('de.defaults.yaml')
DE_SCRIPT = src_gcf('scripts/de.R')
# Snakemake's params trigger reruns a model's job when the engine changes (a path alone would not)
DE_ENGINE_MD5 = hashlib.md5(open(DE_SCRIPT, 'rb').read()).hexdigest()
DE_IO = ['name', 'counts', 'features', 'samples', 'results', 'volcano', 'record']

# The selected route (quant.method, as quant.smk parses it) whose miRNA tables are delivered from a validated object:
# only such routes have an <route>_export rule.
_DE_RULES = {rule.name for rule in workflow.rules}
_DE_ROUTES = [route for route in QUANT_SELECTED if route + '_export' in _DE_RULES]
if len(_DE_ROUTES) != 1:
    raise ValueError('de: quant.method {} selects {} routes with delivered miRNA tables (an <route>_export rule; {}): '
                     'the analysis needs exactly one'.format(config['quant']['method'], len(_DE_ROUTES), ', '.join(_DE_ROUTES) or 'none'))
DE_ROUTE = _DE_ROUTES[0]
DE_EXPORT = getattr(rules, DE_ROUTE + '_export').output
DE_DIR = join(ANALYSIS_INTERIM, 'de', DE_ROUTE)


rule smallrna_de:
    input:
        counts = DE_EXPORT.mir_counts,
        features = DE_EXPORT.mir_features,
        samples = join(INTERIM_DIR, 'sample_info.tsv')
    output:
        results = join(DE_DIR, '{model}', 'results.tsv'),
        volcano = join(DE_DIR, '{model}', 'volcano.pdf'),
        record = join(DE_DIR, '{model}', 'record.json')
    params:
        script = DE_SCRIPT,
        engine = DE_ENGINE_MD5,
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
