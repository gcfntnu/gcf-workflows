#-*- mode: snakemake -*-
"""
This is a part of the pipeline utilities at Genomics Core Facility (GCF),  Trondheim

single-cell
===================================
single-cell Analysis Pipeline.

Documentation: https://github.com/gcfntnu/single-cell
Authors:
Arnar Flatberg / flatberg <arnar.flatberg@ntnu.no>
"""
include:
    '../project.smk'
include:
    '../utils.py'

extra_conf_fn = src_gcf('singlecell.config')
if os.path.exists(extra_conf_fn):
    with open(extra_conf_fn) as fh:
        c  = yaml.load(fh, Loader=Loader) or {}
        update_config2(config, c)

if not config.get('libprepkit'):
    raise ValueError('libprepkit: the singlecell workflow needs a library preparation kit; set libprepkit in the project configuration')

# Validate assay routing before loading WT-specific rules or resolving their targets.
include:
    'rules/immune_config.py'

SINGLECELL_ASSAY = validate_singlecell_assay(config)

if config['quant']['method'].startswith('parse') or config['quant']['method'].startswith('splitpipe'):
    PARSEBIO_SAMPLES = list(config.get('wells', {}).keys())
    SUBLIBS = SAMPLES

wildcard_constraints:
    method = r"[^/]+",
    aggr_id = r"[^/]+"

if SINGLECELL_ASSAY == 'tcr':
    include:
        'rules/immune.smk'
else:
    include:
        '../common.smk'
    include:
        'rules/gcfdb.smk'
    include:
        'rules/filter.smk'
    include:
        'rules/quant.smk'
    include:
        'rules/qc.smk'
    include:
        'rules/bfq.smk'
    include:
        '../postprocess.smk'
    include:
        'rules/analysis.smk'

onsuccess:
    # write config
    from datetime import datetime
    import copy
    import yaml
    
    dt = datetime.now()
    final_conf_fn = 'singlecell_{}_{}_{}.success.config'.format(dt.year, dt.month, dt.day)
    if os.path.exists(final_conf_fn):
        base_fn = copy.copy(final_conf_fn)
        for i in range(999):
            final_conf_fn = 'singlecell_{}_{}_{}_#{}.success.config'.format(dt.year, dt.month, dt.day, i)
            if not os.path.exists(final_conf_fn):
                break
    if os.path.exists(final_conf_fn):
        raise ValueError('this is just too many runs on the same day')
    
    #with open(final_conf_fn, 'w') as fh:
    #    yaml.dump(config, fh, default_flow_style=False)
