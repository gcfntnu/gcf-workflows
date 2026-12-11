#-*- mode: snakemake -*-
"""Gene-level differential expression of a bulk RNA-seq project, one result per model (rnaseq/docs/differential-expression.md).
An analysis entry file: production never includes it, and it includes nothing of production. It reads the delivered
MuData file (exprs/<quant.method>.h5mu, or --config de_object=...); a missing one stops it. A model's results are
<de_dir>/<model>/<method>/: one rule per method, each in its image, so the method in the path picks the rule.
"""
import hashlib
import os
from os.path import join

import yaml

include: '../../common/models.smk'

DE_HERE = str(workflow.current_basedir)
DE_DEFAULTS = join(DE_HERE, 'de.defaults.yaml')
DE_SCRIPT = join(DE_HERE, 'scripts', 'de.R')
DE_IO = ['name', 'object', 'results', 'volcano', 'record']
# method: (its file, its image key in docker.config)
DE_METHODS = {'limma-voom': ('de_limma_voom.R', 'r-analysis'), 'edger-qlf': ('de_edger.R', 'r-analysis'), 'deseq2': ('de_deseq2.R', 'deseq2')}


def de_first(last, section, key):
    """config[section][key] in production's order (docs/configuration.md): the configuration, the GCF_SECRET file,
    main.config and `last`."""
    paths = ([os.environ['GCF_SECRET']] if os.environ.get('GCF_SECRET') else []) + [join(DE_HERE, '..', '..', 'main.config'), last]
    layers = [config] + [yaml.safe_load(open(path)) or {} for path in paths]
    return next(layer[section][key] for layer in layers if key in (layer.get(section) or {}))


def de_setting(key, default):
    value = config.get(key, default)
    if not isinstance(value, str) or not value or '{' in value or '}' in value:
        raise ValueError('{}: give a literal file or folder name, not {!r}'.format(key, value))
    return value


def de_digest(method):
    """The method's code, as params: a changed frame, method file or reader reruns that method's models only."""
    paths = [DE_SCRIPT, join(DE_HERE, 'scripts', DE_METHODS[method][0]), join(DE_HERE, '..', '..', 'common', 'scripts', 'read_h5mu.R')]
    return hashlib.md5(b''.join(open(path, 'rb').read() for path in paths)).hexdigest()


DE_INTERIM = config.get('interim_dir') or os.environ.get('GCF_INTERIM', 'data/tmp')
if 'de_object' not in config:
    route = str(de_first(join(DE_HERE, '..', 'rnaseq.config'), 'quant', 'method')).strip()
    if not route or ',' in route:
        raise ValueError('quant.method is {!r}: the analysis reads the file of one quantification; name it with de_object'.format(route))
DE_OBJECT = de_setting('de_object', None if 'de_object' in config else join(DE_INTERIM, 'rnaseq', 'bfq', 'exprs', route + '.h5mu'))
DE_DIR = de_setting('de_dir', join(DE_INTERIM, 'rnaseq', 'analysis', 'de'))


def de_method(name):
    """The method of the model `name` over the defaults, checked when a call plans it."""
    models = get_models()
    if name not in models:
        raise ValueError('no model {} (models: {})'.format(name, ', '.join(map(str, models)) or 'none'))
    method = {**read_mapping(DE_DEFAULTS, 'the analysis defaults'), **models[name]}.get('method')
    if method not in DE_METHODS:
        raise ValueError('model {}: method: {!r}: give one of {}'.format(name, method, ', '.join(DE_METHODS)))
    return method


def de_input(method):
    def files(wildcards):
        if (own := de_method(wildcards.model)) != method:
            raise ValueError('model {} has method {}, not {}: its results are under {}'.format(wildcards.model, own, method, join(DE_DIR, wildcards.model, own)))
        return DE_OBJECT
    return files


for de_name, (de_file, de_key) in DE_METHODS.items():
    rule:
        name: 'rnaseq_de_' + de_name.replace('-', '_')
        input:
            object = de_input(de_name)
        output:
            results = join(DE_DIR, '{model}', de_name, 'results.tsv'),
            volcano = join(DE_DIR, '{model}', de_name, 'volcano.pdf'),
            record = join(DE_DIR, '{model}', de_name, 'record.json')
        params:
            script = DE_SCRIPT,
            code = de_digest(de_name),
            args = lambda wildcards: model_args(wildcards.model, DE_DEFAULTS, reserved=DE_IO)
        threads: 1
        resources:
            mem_mb = 4000
        log:
            join(DE_DIR, '{model}', de_name, 'de.log')
        wildcard_constraints:
            model = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
        container:
            'docker://' + de_first(join(DE_HERE, '..', '..', 'docker.config'), 'docker', de_key)
        shell:
            'Rscript {params.script:q} --name={wildcards.model:q} --object={input.object:q} '
            '--results={output.results:q} --volcano={output.volcano:q} --record={output.record:q} '
            '{params.args:q} > {log:q} 2>&1'


def de_models(wildcards):
    models = get_models()
    if not models:  # a call without the configuration would otherwise do nothing, silently
        raise ValueError('de_all: no models; give them in models: or in the file models_file: names (in a project: --configfile config.yaml)')
    return [join(DE_DIR, name, de_method(name), f) for name in models for f in ('results.tsv', 'volcano.pdf', 'record.json')]


rule de_all:
    input:
        de_models
