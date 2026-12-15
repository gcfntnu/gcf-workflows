#-*- mode: snakemake -*-
"""Differential expression of a bulk RNA-seq project, gene or transcript level, one result per model
(rnaseq/docs/differential-expression.md). An analysis entry file: production never includes it, and it includes nothing
of production. It reads the MuData file the quantification rule writes (quant/<quant.method>/<quant.method>.h5mu, or
--config de_object=...), a rule output in the project folder; a missing one stops it. A transcript model of limma-voom or
edger-qlf also reads the Salmon folders beside it (de_quant, default the object's folder: <folder>/<Sample_ID>).
A model's results are <de_dir>/<model>/<method>/: one rule per method, each in its image, so the method in the path
picks the rule.
"""
import hashlib
from os.path import join

include: '../../common/models.smk'

DE_HERE = str(workflow.current_basedir)
DE_DEFAULTS = join(DE_HERE, 'de.defaults.yaml')
DE_SCRIPT = join(DE_HERE, 'scripts', 'de.R')
DE_IO = ['name', 'object', 'quant', 'results', 'volcano', 'record']
# method: (its file, its image key in docker.config)
DE_METHODS = {'limma-voom': ('de_limma_voom.R', 'r-analysis'), 'edger-qlf': ('de_edger.R', 'r-analysis'), 'deseq2': ('de_deseq2.R', 'deseq2')}
DE_FEATURES = ('gene', 'transcript')
DE_DRAWS = ('limma-voom', 'edger-qlf')  # at transcript level: counts divided by the overdispersion of Salmon's draws
DE_MEM = {'gene': 4000, 'transcript': 8000}  # mem_mb


def de_digest(method):
    """The method's code, as params: a changed frame, method file or shared file reruns that method's models only."""
    paths = [DE_SCRIPT, join(DE_HERE, 'scripts', DE_METHODS[method][0]), join(DE_HERE, 'scripts', 'model_samples.R'), join(DE_HERE, 'scripts', 'model_frame.R')] + [
        join(DE_HERE, '..', '..', 'common', 'scripts', f) for f in ('read_h5mu.R', 'engine_args.R')]
    return hashlib.md5(b''.join(open(path, 'rb').read() for path in paths)).hexdigest()


DE_OBJECT, DE_DIR = analysis_io(DE_HERE, 'rnaseq', 'de')


def de_settings(name):
    """The method and the feature of the model `name` over the defaults, checked when a call plans it."""
    models = get_models()
    if name not in models:
        raise ValueError('no model {} (models: {})'.format(name, ', '.join(map(str, models)) or 'none'))
    model = {**read_mapping(DE_DEFAULTS, 'the analysis defaults'), **models[name]}
    if (method := model.get('method')) not in DE_METHODS:
        raise ValueError('model {}: method: {!r}: give one of {}'.format(name, method, ', '.join(DE_METHODS)))
    if (feature := model.get('feature')) not in DE_FEATURES:
        raise ValueError('model {}: feature: {!r}: give one of {}'.format(name, feature, ', '.join(DE_FEATURES)))
    return method, feature


def de_quant(name):
    """The Salmon folders' parent for a model whose method divides by the draws' overdispersion, else None."""
    method, feature = de_settings(name)
    return analysis_quant('de', DE_OBJECT) if feature == 'transcript' and method in DE_DRAWS else None


def de_input(method):
    def files(wildcards):
        if (own := de_settings(wildcards.model)[0]) != method:
            raise ValueError('model {} has method {}, not {}: its results are under {}'.format(wildcards.model, own, method, join(DE_DIR, wildcards.model, own)))
        quant = de_quant(wildcards.model)
        return {'object': DE_OBJECT, **({'quant': quant} if quant else {})}
    return files


for de_name, (de_file, de_key) in DE_METHODS.items():
    rule:
        name: 'rnaseq_de_' + de_name.replace('-', '_')
        input:
            unpack(de_input(de_name))
        output:
            results = join(DE_DIR, '{model}', de_name, 'results.tsv'),
            volcano = join(DE_DIR, '{model}', de_name, 'volcano.pdf'),
            record = join(DE_DIR, '{model}', de_name, 'record.json')
        params:
            script = DE_SCRIPT,
            code = de_digest(de_name),
            args = lambda wildcards: ['--quant=' + q for q in [de_quant(wildcards.model)] if q] + model_args(wildcards.model, DE_DEFAULTS, reserved=DE_IO, skip=('transform', 'top', 'dtu_method'))  # explore.smk's and dtu.smk's keys
        threads: 1
        resources:
            mem_mb = lambda wildcards: DE_MEM[de_settings(wildcards.model)[1]]
        log:
            join(DE_DIR, '{model}', de_name, 'de.log')
        wildcard_constraints:
            model = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
        container:
            'docker://' + analysis_first(DE_HERE, join(DE_HERE, '..', '..', 'docker.config'), 'docker', de_key)
        shell:
            'Rscript {params.script:q} --name={wildcards.model:q} --object={input.object:q} '
            '--results={output.results:q} --volcano={output.volcano:q} --record={output.record:q} '
            '{params.args:q} > {log:q} 2>&1'


def de_models(wildcards):
    models = get_models()
    if not models:  # a call without the configuration would otherwise do nothing, silently
        raise ValueError('de_all: no models; give them in models: or in the file models_file: names (in a project: --configfile config.yaml)')
    return [join(DE_DIR, name, de_settings(name)[0], f) for name in models for f in ('results.tsv', 'volcano.pdf', 'record.json')]


rule de_all:
    input:
        de_models
