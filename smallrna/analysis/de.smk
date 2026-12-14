#-*- mode: snakemake -*-
"""Differential expression of a project's miRNAs, isomiRs or isomiR usage, one result per statistical model (#564, #566,
smallrna/docs/differential-expression.md). An analysis entry file (docs/models.md): production never includes it, and it
includes nothing of production (#656). It reads an existing file, the MuData object its route's rule writes,
<interim>/smallrna/quant/<route>/<route>.h5mu (#564), not the delivery's link to it; a missing one stops it, and it never
plans the job that would make it. The isomir and usage models also read a representation of the object
(smallrna/docs/analytical-representations.md), which this file writes into a folder of its own.

In the project directory, after production:

    snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --configfile config.yaml --cores 4 --use-apptainer de_all

To read another object or write elsewhere, name the object and the output folders:
--config de_object=... de_dir=... usage_dir=... representation_dir=...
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
DE_REPRESENTATION_SCRIPT = join(DE_HERE, 'scripts', 'representation.py')
# representation.py and the modules it imports from the repository, directly or not (production's, read only; test_de.py
# checks the list)
DE_REPRESENTATION_FILES = [DE_REPRESENTATION_SCRIPT] + [join(DE_HERE, '..', 'rules', 'quant', 'scripts', name) for name in
                                                        ('smallrna_representations.py', 'mirgff3.py', 'smallrna_mudata.py', 'rna_classes.py', 'rna_families.py')] + \
    [join(DE_HERE, '..', '..', 'common', 'scripts', 'sample_sheet.py')]


def de_digest(paths):
    return hashlib.md5(''.join(hashlib.md5(open(path, 'rb').read()).hexdigest() for path in paths).encode()).hexdigest()


# Snakemake's params trigger reruns a job when its code changes (a path alone would not): a digest of each file
DE_ENGINE_MD5 = de_digest(DE_ENGINE_FILES)
DE_REPRESENTATION_MD5 = de_digest(DE_REPRESENTATION_FILES)
DE_IO = ['name', 'object', 'representation', 'results', 'parents', 'volcano', 'record']
DE_TYPES = ('mirna', 'isomir', 'usage')
DE_COMPOSITIONS = ('isomir', 'canonical')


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


def de_image(key):
    """An image of docker.config's `docker:`: r-analysis for the engine (#668), scanpy for the representations."""
    return next(layer['docker'][key] for layer in de_layers(join(DE_HERE, '..', '..', 'docker.config'))
                if key in (layer.get('docker') or {}))


def de_route():
    """The route, quant.method, which names its object (quant/<route>/<route>.h5mu). Read as production reads it (names
    separated by commas, each trimmed); the default object is one route's, so with several the object must be named."""
    value = next(layer['quant']['method'] for layer in de_layers(join(DE_HERE, '..', 'smallrna.config'))
                 if 'method' in (layer.get('quant') or {}))
    routes = [m.strip() for m in str(value).split(',')]
    if len(routes) != 1 or not routes[0]:
        raise ValueError('quant.method is {!r}: the analysis reads the object of one route; name it with '
                         'de_object'.format(value))
    return routes[0]


DE_IMAGE = de_image('r-analysis')
DE_SCANPY_IMAGE = de_image('scanpy')


def de_setting(key, default):
    value = config.get(key, default)
    if not isinstance(value, str) or not value:
        raise ValueError('{}: give a file or folder name, not {!r}'.format(key, value))
    if '{' in value or '}' in value:  # Snakemake would read a wildcard in it
        raise ValueError('{}: {!r}: give a literal name, without {{ or }}'.format(key, value))
    return value


# The input and the output folders are keys. The defaults are a project's, in its interim folder as production resolves
# it (interim_dir, then GCF_INTERIM): the object the route's rule writes, and folders of the analysis's own.
for retired in ('de_counts', 'de_features', 'de_samples'):
    if retired in config:  # an ignored key would analyse another input than the one named
        raise ValueError("{}: the analysis reads the route's object since #564; name it with de_object "
                         '(quant/<route>/<route>.h5mu), or leave it out for the project\'s'.format(retired))
DE_INTERIM = config.get('interim_dir') or os.environ.get('GCF_INTERIM', 'data/tmp')
DE_OBJECT = de_setting('de_object', None if 'de_object' in config else join(DE_INTERIM, 'smallrna', 'quant', de_route(), '{}.h5mu'.format(de_route())))
DE_DIR = de_setting('de_dir', join(DE_INTERIM, 'smallrna', 'analysis', 'de'))
USAGE_DIR = de_setting('usage_dir', join(DE_INTERIM, 'smallrna', 'analysis', 'usage'))
REPR_DIR = de_setting('representation_dir', join(DE_INTERIM, 'smallrna', 'analysis', 'representations'))
# in one folder, the two rules' volcano.pdf and record.json of a model would be the same file: compared as the folders
# they resolve to, so a link to another of them is the same folder
de_folders = {}
for key, folder in (('de_dir', DE_DIR), ('usage_dir', USAGE_DIR), ('representation_dir', REPR_DIR)):
    de_folders.setdefault(os.path.realpath(folder), []).append(key)
for folder, keys in de_folders.items():
    if len(keys) > 1:
        raise ValueError('{} name the same folder, {}: give each its own'.format(' and '.join(keys), folder))


def de_model(name):
    """(type, composition) of the model `name` over the defaults. They choose the model's rule and representation, so
    they are checked when a call plans the model (docs/models.md); the engine checks them again."""
    models = get_models()
    if name not in models:
        raise ValueError('no model {} (models: {})'.format(name, ', '.join(map(str, models)) or 'none'))
    model = {**read_mapping(DE_DEFAULTS, 'the analysis defaults'), **models[name]}
    kind, composition = model.get('type'), model.get('composition')
    if kind not in DE_TYPES:
        raise ValueError('model {}: type: {!r}: give one of {}'.format(name, kind, ', '.join(DE_TYPES)))
    if kind == 'usage' and composition not in DE_COMPOSITIONS:
        raise ValueError('model {}: type usage needs composition: {}, not {!r}'.format(name, ' or '.join(DE_COMPOSITIONS), composition))
    if kind != 'usage' and composition is not None:
        raise ValueError('model {}: composition is used only with type usage, not with type {}'.format(name, kind))
    return kind, composition


def de_representation(name, rule):
    """The representation the model `name` reads ([] for a mirna model) in `rule`: smallrna_de fits types mirna and
    isomir, smallrna_usage type usage, and each stops on a model of the other's."""
    kind, composition = de_model(name)
    if (kind == 'usage') != (rule == 'smallrna_usage'):
        raise ValueError('model {} is of type {}: {} fits types {}'.format(
            name, kind, rule, 'usage' if rule == 'smallrna_usage' else 'mirna and isomir'))
    return [] if kind == 'mirna' else [join(REPR_DIR, '{}.h5mu'.format(composition or 'isomir'))]


def de_args(wildcards):
    """smallrna_de's arguments: an isomir model's representation, as its input, then the model's."""
    return (['--representation=' + path for path in de_representation(wildcards.model, 'smallrna_de')]
            + model_args(wildcards.model, DE_DEFAULTS, reserved=DE_IO))


rule smallrna_representation:
    input:
        object = DE_OBJECT
    output:
        join(REPR_DIR, '{composition}.h5mu')
    params:
        script = DE_REPRESENTATION_SCRIPT,
        code = DE_REPRESENTATION_MD5
    threads: 1
    resources:
        mem_mb = 4000
    log:
        join(REPR_DIR, '{composition}.log')
    wildcard_constraints:
        composition = 'isomir|canonical'
    container:
        'docker://' + DE_SCANPY_IMAGE
    shell:
        'python {params.script:q} --object={input.object:q} --composition={wildcards.composition:q} --output={output:q} > {log:q} 2>&1'


# types mirna and isomir; an isomir model's --representation comes with its arguments (a mirna model reads none)
rule smallrna_de:
    input:
        object = DE_OBJECT,
        representation = lambda wildcards: de_representation(wildcards.model, 'smallrna_de')
    output:
        results = join(DE_DIR, '{model}', 'results.tsv'),
        volcano = join(DE_DIR, '{model}', 'volcano.pdf'),
        record = join(DE_DIR, '{model}', 'record.json')
    params:
        script = DE_SCRIPT,
        engine = DE_ENGINE_MD5,
        args = de_args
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


# type usage: the components' and the parents' tables
rule smallrna_usage:
    input:
        object = DE_OBJECT,
        representation = lambda wildcards: de_representation(wildcards.model, 'smallrna_usage')
    output:
        components = join(USAGE_DIR, '{model}', 'components.tsv'),
        parents = join(USAGE_DIR, '{model}', 'parents.tsv'),
        volcano = join(USAGE_DIR, '{model}', 'volcano.pdf'),
        record = join(USAGE_DIR, '{model}', 'record.json')
    params:
        script = DE_SCRIPT,
        engine = DE_ENGINE_MD5,
        args = lambda wildcards: model_args(wildcards.model, DE_DEFAULTS, reserved=DE_IO)
    threads: 1
    resources:
        mem_mb = 2000
    log:
        join(USAGE_DIR, '{model}', 'de.log')
    wildcard_constraints:
        model = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
    container:
        'docker://' + DE_IMAGE
    shell:
        'Rscript {params.script:q} --name={wildcards.model:q} --object={input.object:q} --representation={input.representation:q} '
        '--results={output.components:q} --parents={output.parents:q} --volcano={output.volcano:q} --record={output.record:q} '
        '{params.args:q} > {log:q} 2>&1'


def de_models(wildcards):
    """Each model's files, by its type."""
    models = get_models()
    if not models:  # a call without the configuration would otherwise do nothing, silently
        raise ValueError('de_all: no models; give them in models: or in the file models_file: names '
                         '(in a project: --configfile config.yaml)')
    return [path for name in models
            for path in expand((rules.smallrna_usage if de_model(name)[0] == 'usage' else rules.smallrna_de).output, model=name)]


rule de_all:
    input:
        de_models
