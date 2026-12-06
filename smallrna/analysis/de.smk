#-*- mode: snakemake -*-
"""Differential expression of a project's miRNAs, one result per statistical model (#564,
smallrna/docs/differential-expression.md). An analysis entry file (docs/models.md): production never includes it, and it
includes nothing of production (#656). It reads an existing file, the delivered route's MuData object (#564); a missing
one stops it, and it never plans the job that would make it.

In the project directory, after production:

    snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all

Elsewhere, such as a workspace reading a delivery, name the object and the output folder:
--config de_object=... de_dir=...
"""
import hashlib
import os
from os.path import join

import yaml

include: '../../common/models.smk'

DE_HERE = str(workflow.current_basedir)
DE_DEFAULTS = join(DE_HERE, 'de.defaults.yaml')
DE_SCRIPT = join(DE_HERE, 'scripts', 'de.R')
# the engine's files: de.R, the small-RNA adapter it sources and the object reader (de.R records the same three)
DE_ENGINE_FILES = [DE_SCRIPT, join(DE_HERE, 'scripts', 'de_object.R'), join(DE_HERE, '..', '..', 'common', 'scripts', 'read_h5mu.R')]
# Snakemake's params trigger reruns a model's job when the engine changes (a path alone would not): a digest of each file
DE_ENGINE_MD5 = hashlib.md5(''.join(hashlib.md5(open(path, 'rb').read()).hexdigest() for path in DE_ENGINE_FILES).encode()).hexdigest()
DE_IO = ['name', 'object', 'results', 'volcano', 'record']


def de_layers(last):
    """Production's order (docs/configuration.md): the configuration, then the GCF_SECRET file, main.config and `last`
    (docker.config, or the workflow's smallrna.config). libprep.config's kit entries are not read: they set no images
    and no small-RNA kit sets quant.method (smallrna/analysis/.tests/test_de.py checks), so the analysis selects no kit."""
    secret = os.environ.get('GCF_SECRET')
    layers = [config]
    for path in ([secret] if secret else []) + [join(DE_HERE, '..', '..', 'main.config'), last]:
        with open(path) as fh:
            layers.append(yaml.safe_load(fh) or {})
    return layers


def de_image():
    """The r-analysis image (#668)."""
    return next(layer['docker']['r-analysis'] for layer in de_layers(join(DE_HERE, '..', '..', 'docker.config'))
                if 'r-analysis' in (layer.get('docker') or {}))


def de_route():
    """The delivered route, quant.method, which names its object (exprs/<route>.h5mu). Read as production reads it (names
    separated by commas, each trimmed); delivery takes one route, so the analysis does too."""
    value = next(layer['quant']['method'] for layer in de_layers(join(DE_HERE, '..', 'smallrna.config'))
                 if 'method' in (layer.get('quant') or {}))
    routes = [m.strip() for m in str(value).split(',')]
    if len(routes) != 1 or not routes[0]:
        raise ValueError('quant.method is {!r}: the analysis reads the object of the one delivered route; name it with '
                         'de_object'.format(value))
    return routes[0]


DE_IMAGE = de_image()


def de_setting(key, default):
    value = config.get(key, default)
    if not isinstance(value, str) or not value:
        raise ValueError('{}: give a file or folder name, not {!r}'.format(key, value))
    if '{' in value or '}' in value:  # Snakemake would read a wildcard in it
        raise ValueError('{}: {!r}: give a literal name, without {{ or }}'.format(key, value))
    return value


# The input and the output folder are keys. The defaults are a project's, in its interim folder as production resolves
# it (interim_dir, then GCF_INTERIM): the delivered route's object, and a folder of the analysis's own.
for retired in ('de_counts', 'de_features', 'de_samples'):
    if retired in config:  # an ignored key would analyse another input than the one named
        raise ValueError('{}: the analysis reads the delivered object since #564; name it with de_object '
                         '(exprs/<route>.h5mu), or leave it out for the project\'s'.format(retired))
DE_INTERIM = config.get('interim_dir') or os.environ.get('GCF_INTERIM', 'data/tmp')
DE_OBJECT = de_setting('de_object', None if 'de_object' in config else join(DE_INTERIM, 'smallrna', 'bfq', 'exprs', '{}.h5mu'.format(de_route())))
DE_DIR = de_setting('de_dir', join(DE_INTERIM, 'smallrna', 'analysis', 'de'))


rule smallrna_de:
    input:
        object = DE_OBJECT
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
        'docker://' + DE_IMAGE
    shell:
        'Rscript {params.script:q} --name={wildcards.model:q} --object={input.object:q} '
        '--results={output.results:q} --volcano={output.volcano:q} --record={output.record:q} '
        '{params.args:q} > {log:q} 2>&1'


def de_models(wildcards):
    models = get_models()
    if not models:  # a call without the configuration would otherwise do nothing, silently
        raise ValueError('de_all: no models; give them in models: or in the file models_file: names '
                         '(in a project: --configfile config.yaml)')
    return expand(rules.smallrna_de.output, model=models)


rule de_all:
    input:
        de_models
