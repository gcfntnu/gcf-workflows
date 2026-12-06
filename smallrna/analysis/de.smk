#-*- mode: snakemake -*-
"""Differential expression of a project's miRNAs, one result per statistical model (#564,
smallrna/docs/differential-expression.md). An analysis entry file (docs/models.md): production never includes it, and it
includes nothing of production (#656). It reads existing files, the delivered miRNA tables and a sample table; a
missing one stops it, and it never plans the job that would make it.

In the project directory, after production:

    snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all

Elsewhere, such as a workspace reading a delivery, name the files and the output folder:
--config de_counts=... de_features=... de_samples=... de_dir=...
"""
import hashlib
import os
from os.path import join

import yaml

include: '../../common/models.smk'

DE_HERE = str(workflow.current_basedir)
DE_DEFAULTS = join(DE_HERE, 'de.defaults.yaml')
DE_SCRIPT = join(DE_HERE, 'scripts', 'de.R')
# Snakemake's params trigger reruns a model's job when the engine changes (a path alone would not)
DE_ENGINE_MD5 = hashlib.md5(open(DE_SCRIPT, 'rb').read()).hexdigest()
DE_IO = ['name', 'counts', 'features', 'samples', 'results', 'volcano', 'record']


def de_image():
    """The r-analysis image (#668) in production's order (docs/configuration.md): the configuration's docker: entries, then the
    GCF_SECRET file's, main.config's and docker.config's. libprep.config's kit entries set no images
    (smallrna/.tests/test_de.py checks), so the analysis selects no kit."""
    secret = os.environ.get('GCF_SECRET')
    layers = [config.get('docker') or {}]
    for path in ([secret] if secret else []) + [join(DE_HERE, '..', '..', name) for name in ('main.config', 'docker.config')]:
        with open(path) as fh:
            layers.append((yaml.safe_load(fh) or {}).get('docker') or {})
    return next(layer['r-analysis'] for layer in layers if 'r-analysis' in layer)


DE_IMAGE = de_image()


def de_setting(key, default):
    value = config.get(key, default)
    if not isinstance(value, str) or not value:
        raise ValueError('{}: give a file or folder name, not {!r}'.format(key, value))
    if '{' in value or '}' in value:  # Snakemake would read a wildcard in it
        raise ValueError('{}: {!r}: give a literal name, without {{ or }}'.format(key, value))
    return value


# Each input and the output folder is a key. The defaults are a project's files, in its interim folder as production
# resolves it (interim_dir, then GCF_INTERIM): the delivered route's miRNA tables, and the sample table, which is a file
# of its own until the analysis reads the delivered object (#564).
DE_INTERIM = config.get('interim_dir') or os.environ.get('GCF_INTERIM', 'data/tmp')
DE_COUNTS = de_setting('de_counts', join(DE_INTERIM, 'smallrna', 'bfq', 'exprs', 'mir_counts.tsv'))
DE_FEATURES = de_setting('de_features', join(DE_INTERIM, 'smallrna', 'bfq', 'exprs', 'mir_features.tsv'))
DE_SAMPLES = de_setting('de_samples', join(DE_INTERIM, 'sample_info.tsv'))
DE_DIR = de_setting('de_dir', join(DE_INTERIM, 'smallrna', 'analysis', 'de'))


rule smallrna_de:
    input:
        counts = DE_COUNTS,
        features = DE_FEATURES,
        samples = DE_SAMPLES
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
        'Rscript {params.script:q} --name={wildcards.model:q} --counts={input.counts:q} --features={input.features:q} '
        '--samples={input.samples:q} --results={output.results:q} --volcano={output.volcano:q} --record={output.record:q} '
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
