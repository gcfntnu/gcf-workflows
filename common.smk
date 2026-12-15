#-*- mode:snakemake -*-
"""Snakmake rules shared between workflows
"""

include:
    'gcfdb/ensembl.db'
include:
    'gcfdb/indexes.smk'
include:
    'gcfdb/convert.smk'
include:
    'common/fastq.smk'
include:
    'common/fastp.smk'
include:
    'common/fastqc.smk'
include:
    'common/kraken2.smk'
include:
    'common/fastqscreen.smk'

include:
    'scripts/create_sampleinfo.py'


rule sample_info:
    input:
        'samples.tsv'
    output:
        join(INTERIM_DIR, 'sample_info.tsv')
    # Use the same host reader as DAG construction. Rule images do not install gcf-tools.
    run:
        write_samples(output[0], sample_info(read_project(config, input[0])))
