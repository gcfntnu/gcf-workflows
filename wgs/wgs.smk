#-*- mode: snakemake -*-
include:
    '../project.smk'
include:
    '../utils.py'

extra_conf_fn = src_gcf('wgs.config')
if os.path.exists(extra_conf_fn):
    with open(extra_conf_fn) as fh:
        update_config2(config, yaml.load(fh, Loader=Loader) or {})


include:
    '../common.smk'
include:
    'rules/gcfdb.smk'
include:
    'rules/filter.smk'
include:
    'rules/align.smk'
include:
    'rules/qc.smk'
include:
    'rules/bfq.smk'
include:
    '../postprocess.smk'

