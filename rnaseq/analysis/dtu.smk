#-*- mode: snakemake -*-
"""Differential transcript usage of a bulk RNA-seq project, one result per model (rnaseq/docs/differential-usage.md): an
analysis entry file as de.smk, sharing its `models:`; a model's method here is `dtu_method`. It reads the MuData file the
quantification rule writes (or --config dtu_object=...); limma-diffsplice and edger-diffsplice also read the Salmon folders
beside it (dtu_quant, default the object's folder: <folder>/<Sample_ID>). A model's results are
<dtu_dir>/<model>/<dtu_method>/: one rule per method, each in its image, so the method in the path picks the rule.
"""
import hashlib
from os.path import join

include: '../../common/models.smk'

DTU_HERE = str(workflow.current_basedir)
DTU_DEFAULTS = join(DTU_HERE, 'dtu.defaults.yaml')
DTU_SCRIPT = join(DTU_HERE, 'scripts', 'dtu.R')
DTU_IO = ['name', 'object', 'quant', 'transcripts', 'genes', 'figures', 'record']
# method: (its file, its image key in docker.config, whether it divides by the draws' overdispersion, whether it tests genes)
DTU_METHODS = {'edger-diffsplice': ('dtu_edger.R', 'r-analysis', True, True), 'limma-diffsplice': ('dtu_limma.R', 'r-analysis', True, True),
               'saturn': ('dtu_saturn.R', 'saturn', False, False), 'limma-logodds': ('dtu_logodds.R', 'r-analysis', False, True)}
DTU_SKIP = ('method', 'feature', 'lfc', 'transform', 'top')  # de.smk's and explore.smk's keys in the shared models:


def dtu_digest(method):
    """The method's code, as params: a changed frame, method file or shared file reruns that method's models only."""
    paths = [DTU_SCRIPT] + [join(DTU_HERE, 'scripts', f) for f in (DTU_METHODS[method][0], 'model_samples.R', 'model_frame.R')] + [
        join(DTU_HERE, '..', '..', 'common', 'scripts', f) for f in ('read_h5mu.R', 'engine_args.R')]
    return hashlib.md5(b''.join(open(path, 'rb').read() for path in paths)).hexdigest()


DTU_OBJECT, DTU_DIR = analysis_io(DTU_HERE, 'rnaseq', 'dtu')


def dtu_method(name):
    """The method of the model `name` over the defaults, checked when a call plans it."""
    models = get_models()
    if name not in models:
        raise ValueError('no model {} (models: {})'.format(name, ', '.join(map(str, models)) or 'none'))
    method = {**read_mapping(DTU_DEFAULTS, 'the analysis defaults'), **models[name]}.get('dtu_method')
    if method not in DTU_METHODS:
        raise ValueError('model {}: dtu_method: {!r}: give one of {}'.format(name, method, ', '.join(DTU_METHODS)))
    return method


def dtu_input(method):
    def files(wildcards):
        if (own := dtu_method(wildcards.model)) != method:
            raise ValueError('model {} has dtu_method {}, not {}: its results are under {}'.format(wildcards.model, own, method, join(DTU_DIR, wildcards.model, own)))
        return {'object': DTU_OBJECT, **({'quant': analysis_quant('dtu', DTU_OBJECT)} if DTU_METHODS[method][2] else {})}
    return files


def dtu_args(method):
    """The Salmon folders for a method that reads the draws, the gene table for one that tests genes, then the model over the defaults without the
    other entries' keys. A function per method: the shell string of a rule made in a loop sees the loop's last method
    when the job runs."""
    def args(wildcards):
        draws = ['--quant=' + analysis_quant('dtu', DTU_OBJECT)] if DTU_METHODS[method][2] else []
        genes = ['--genes=' + join(DTU_DIR, wildcards.model, method, 'genes.tsv')] if DTU_METHODS[method][3] else []
        return draws + genes + model_args(wildcards.model, DTU_DEFAULTS, reserved=DTU_IO, skip=DTU_SKIP)
    return args


for dtu_name, (dtu_file, dtu_key, dtu_draws, dtu_genes) in DTU_METHODS.items():
    rule:
        name: 'rnaseq_dtu_' + dtu_name.replace('-', '_')
        input:
            unpack(dtu_input(dtu_name))
        output:
            transcripts = join(DTU_DIR, '{model}', dtu_name, 'transcripts.tsv'),
            **({'genes': join(DTU_DIR, '{model}', dtu_name, 'genes.tsv')} if dtu_genes else {}),
            figures = join(DTU_DIR, '{model}', dtu_name, 'usage.pdf'),
            record = join(DTU_DIR, '{model}', dtu_name, 'record.json')
        params:
            script = DTU_SCRIPT,
            code = dtu_digest(dtu_name),
            args = dtu_args(dtu_name)
        threads: 1
        resources:
            mem_mb = 8000
        log:
            join(DTU_DIR, '{model}', dtu_name, 'dtu.log')
        wildcard_constraints:
            model = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
        container:
            'docker://' + analysis_first(DTU_HERE, join(DTU_HERE, '..', '..', 'docker.config'), 'docker', dtu_key)
        shell:
            'Rscript {params.script:q} --name={wildcards.model:q} --object={input.object:q} '
            '--transcripts={output.transcripts:q} --figures={output.figures:q} --record={output.record:q} '
            '{params.args:q} > {log:q} 2>&1'


def dtu_models(wildcards):
    models = get_models()
    if not models:  # a call without the configuration would otherwise do nothing, silently
        raise ValueError('dtu_all: no models; give them in models: or in the file models_file: names (in a project: --configfile config.yaml)')
    return [join(DTU_DIR, name, m, f) for name in models for m in [dtu_method(name)]
            for f in ['transcripts.tsv', 'usage.pdf', 'record.json'] + (['genes.tsv'] if DTU_METHODS[m][3] else [])]


rule dtu_all:
    input:
        dtu_models
