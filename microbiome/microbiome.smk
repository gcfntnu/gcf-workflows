#-*- mode: snakemake -*-
"""
This is a part of the pipeline utilities at Genomics Core Facility (GCF),  Trondheim

microbiome-seq
===================================
microbiome-seq Analysis Pipeline.

"""
include:
    '../project.smk'
include:
    '../utils.py'

extra_conf_fn = src_gcf('microbiome.config')
if os.path.exists(extra_conf_fn):
    with open(extra_conf_fn) as fh:
        c  = yaml.load(fh, Loader=Loader) or {}
        update_config2(config, c)

if not config.get('libprepkit'):
    raise ValueError('libprepkit: the microbiome workflow needs a library preparation kit; set libprepkit in the project configuration')


include:
    '../common.smk'
include:
    'rules/reference_db.smk'
include:
    'rules/filter.smk'
include:
    'rules/qc.smk'
include:
    'rules/quant.smk'
include:
    'rules/analysis.smk'
include:
    'rules/bfq.smk'
include:
    '../postprocess.smk'


onsuccess:
    # write config
    from datetime import datetime
    import copy
    import yaml
    
    dt = datetime.now()
    final_conf_fn = 'microbiome_{}_{}_{}.success.config'.format(dt.year, dt.month, dt.day)
    if os.path.exists(final_conf_fn):
        base_fn = copy.copy(final_conf_fn)
        for i in range(999):
            final_conf_fn = 'microbiome_{}_{}_{}_#{}.success.config'.format(dt.year, dt.month, dt.day, i)
            if not os.path.exists(final_conf_fn):
                break
    if os.path.exists(final_conf_fn):
        raise ValueError('this is just too many runs on the same day')
    
    #with open(final_conf_fn, 'w') as fh:
    #    yaml.dump(config, fh, default_flow_style=False)
