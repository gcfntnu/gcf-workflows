#-*- mode: snakemake -*-
"""Exploratory analysis of a bulk RNA-seq project (rnaseq/docs/exploratory-analysis.md), an analysis entry file as de.smk:
one exploration per model of `models:` and `all`, every sample, in <explore_dir>/<name>/<transform>/. One transform rule
per method, each in its image, reads the MuData file the quantification rule writes (as de.smk; explore_object
overrides it); the common figures step reads the transform's two tables.
"""
import hashlib
import os
from os.path import join

include: '../../common/models.smk'

EX_HERE = str(workflow.current_basedir)
EX_DEFAULTS = join(EX_HERE, 'explore.defaults.yaml')
EX_SCRIPT = join(EX_HERE, 'scripts', 'explore.R')
EX_FIGURES = os.path.normpath(join(EX_HERE, '..', '..', 'common', 'scripts', 'explore_figures.R'))
EX_IO = ['name', 'object', 'transformed', 'samples', 'record', 'blind', 'pca', 'scores', 'loadings', 'mds', 'distances', 'associations']
# transform: (its file, its image key in docker.config)
EX_METHODS = {'logcpm': ('explore_logcpm.R', 'r-analysis'), 'vst': ('explore_vst.R', 'deseq2'), 'rlog': ('explore_rlog.R', 'deseq2')}
EX_DE_KEYS = ('method', 'feature', 'ref_level', 'contrasts', 'block', 'formula', 'alpha', 'adjust', 'lfc', 'dtu_method')  # models: is shared with DE and DTU (de.smk, dtu.smk)
EX_SKIP = {'transform': EX_DE_KEYS + ('top',), 'figures': EX_DE_KEYS + ('transform', 'subset', 'exclude')}


def ex_digest(*files):
    """The code as params: a changed engine reruns its jobs only."""
    return hashlib.md5(b''.join(open(path, 'rb').read() for path in files)).hexdigest()


EX_OBJECT, EX_DIR = analysis_io(EX_HERE, 'rnaseq', 'explore')


def ex_models():
    if 'all' in (models := get_models()):
        raise ValueError('a model is named all, the exploration of every sample: rename the model')
    return models


def ex_args(name, step):
    """The exploration `name` over the defaults as arguments for one step, without the other step's and DE's keys; any
    other key reaches the engine, which stops on it. `all` is the defaults alone, its transform blind (design ~ 1)."""
    if name in ex_models():
        return model_args(name, EX_DEFAULTS, reserved=EX_IO, skip=EX_SKIP[step])
    defaults = {**read_mapping(EX_DEFAULTS, 'the exploration defaults'), **({'blind': 'true'} if step == 'transform' else {})}
    return ['--{}={}'.format(k, v) for k, v in sorted(defaults.items()) if k not in EX_SKIP[step]]


def ex_transform(name):
    """The transform of the exploration `name`, checked when a call plans it."""
    if name != 'all' and name not in (models := ex_models()):
        raise ValueError('no model {} (models: {}; and all)'.format(name, ', '.join(map(str, models)) or 'none'))
    transform = {**read_mapping(EX_DEFAULTS, 'the exploration defaults'), **ex_models().get(name, {})}.get('transform')
    if transform not in EX_METHODS:
        raise ValueError('model {}: transform: {!r}: give one of {}'.format(name, transform, ', '.join(EX_METHODS)))
    return transform


def ex_input(transform):
    def files(wildcards):
        if (own := ex_transform(wildcards.exploration)) != transform:
            raise ValueError('{} has transform {}, not {}: its files are under {}'.format(wildcards.exploration, own, transform, join(EX_DIR, wildcards.exploration, own)))
        return EX_OBJECT
    return files


for ex_name, (ex_file, ex_key) in EX_METHODS.items():
    rule:
        name: 'rnaseq_explore_' + ex_name
        input:
            object = ex_input(ex_name)
        output:
            transformed = join(EX_DIR, '{exploration}', ex_name, 'transformed.tsv'),
            samples = join(EX_DIR, '{exploration}', ex_name, 'samples.tsv'),
            record = join(EX_DIR, '{exploration}', ex_name, 'record.json')
        params:
            script = EX_SCRIPT,
            code = ex_digest(EX_SCRIPT, join(EX_HERE, 'scripts', ex_file), join(EX_HERE, 'scripts', 'model_samples.R'),
                             *(join(EX_HERE, '..', '..', 'common', 'scripts', f) for f in ('read_h5mu.R', 'engine_args.R'))),
            args = lambda wildcards: ex_args(wildcards.exploration, 'transform')
        threads: 1
        resources:
            mem_mb = 4000
        log:
            join(EX_DIR, '{exploration}', ex_name, 'transform.log')
        wildcard_constraints:
            exploration = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
        container:
            'docker://' + analysis_first(EX_HERE, join(EX_HERE, '..', '..', 'docker.config'), 'docker', ex_key)
        shell:
            'Rscript {params.script:q} --name={wildcards.exploration:q} --object={input.object:q} '
            '--transformed={output.transformed:q} --samples={output.samples:q} --record={output.record:q} '
            '{params.args:q} > {log:q} 2>&1'


EX_FILES = ['pca.pdf', 'scores.tsv', 'loadings.tsv', 'mds.pdf', 'distances.pdf', 'associations.tsv']


rule rnaseq_explore_figures:
    input:
        transformed = join(EX_DIR, '{exploration}', '{transform}', 'transformed.tsv'),
        samples = join(EX_DIR, '{exploration}', '{transform}', 'samples.tsv')
    output:
        **{f.split('.')[0]: join(EX_DIR, '{exploration}', '{transform}', f) for f in EX_FILES}
    params:
        script = EX_FIGURES,
        code = ex_digest(EX_FIGURES, join(EX_HERE, '..', '..', 'common', 'scripts', 'engine_args.R')),
        args = lambda wildcards: ex_args(wildcards.exploration, 'figures')
    threads: 1
    resources:
        mem_mb = 4000
    log:
        join(EX_DIR, '{exploration}', '{transform}', 'figures.log')
    wildcard_constraints:
        exploration = r'[A-Za-z0-9][A-Za-z0-9_.-]*',
        transform = '|'.join(EX_METHODS)
    container:
        'docker://' + analysis_first(EX_HERE, join(EX_HERE, '..', '..', 'docker.config'), 'docker', 'r-analysis')
    shell:
        'Rscript {params.script:q} --transformed={input.transformed:q} --samples={input.samples:q} '
        '--pca={output.pca:q} --scores={output.scores:q} --loadings={output.loadings:q} --mds={output.mds:q} '
        '--distances={output.distances:q} --associations={output.associations:q} {params.args:q} > {log:q} 2>&1'


rule explore_all:
    input:
        lambda wildcards: [join(EX_DIR, name, ex_transform(name), f) for name in ['all', *ex_models()] for f in EX_FILES + ['record.json']]
