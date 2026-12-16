#-*- mode: snakemake -*-
"""
Snakemake rules for k2 microbiome.
"""

if config['db'].get('primers', {}):
    if not config.get('libprepkit'):
        raise ValueError('libprepkit: the metagenome primer demultiplexing step needs a library preparation kit; set libprepkit in the project configuration')
    include:
        'filter/cutadapt.smk'
