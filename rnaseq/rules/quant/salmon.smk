#-*- mode: snakemake -*-
"""Snakemake rules for alignment free transcript and gene expression modelling using salmon.


Dependencies
------------
SALMON, https://combine-lab.github.io/salmon/

"""

SALMON_INTERIM = join(QUANT_INTERIM, 'salmon')
if not 'SALMON_INDEX_TYPE' in locals():
   SALMON_INDEX_TYPE = config.get('quant', {}).get('salmon', {}).get('index', 'transcriptome')
   
include:
    'tximport.smk'
    
if not 'REF_DIR' in locals():
   raise ValueError

   
if config.get('read_orientation') is None:
   LIB_TYPE = 'A'
else:
   PE = len(config['read_geometry']) > 1
   stranded = 'U' if config['read_orientation'] == 'unstranded' else 'S'
   if config['read_orientation'] == 'reverse':
      orientation = 'R'
   elif config['read_orientation'] == 'forward':
      orientation = 'F'
   else:
      orientation = ''
   LIB_TYPE = 'I' + stranded + orientation if PE else stranded + orientation


def get_fragment_length(wildcards):
    val = config['samples'][wildcards.sample].get('Fragment_Length', '180')
    if not val or val == 'NA':
        val = '180'
    return val
    
def get_fragment_sd(wildcards):
    val = config['samples'][wildcards.sample].get('Fragment_SD', '20')
    if not val or val == 'NA':
        val = '20'
    if int(val) < 20:
        val = '20'
    return val
    
def sample_args(wildcards):
    """Sample specific args
    """
    args = ''
    sample = config['samples'][wildcards.sample]
    PE = sample.get('paired_end') or len(config['read_geometry']) > 1
    fastq = get_filtered_fastq(wildcards)
    if isinstance(fastq['R1'], str):
        salmon_r1 = fastq['R1']
    else:
        salmon_r1 = ' '.join(fastq['R1'])
    if PE:
        if isinstance(fastq['R2'], str):
            salmon_r2 = fastq['R2']
        else:
            salmon_r2 = ' '.join(fastq['R2'])
        args += ' -1 {} -2 {} '.format(salmon_r1, salmon_r2)
        args += '--gcBias '
    else:
        args += ' -r {} '.format(salmon_r1)
        args += '--fldMean {} '.format(get_fragment_length(wildcards))
        args += '--fldSD {} '.format(get_fragment_sd(wildcards))
    return args


rule salmon_map:
    input:
        unpack(get_filtered_fastq),
        index = join(REF_DIR, 'index', SALMON_INDEX_TYPE, 'salmon', 'info.json'),
        gtf = join(REF_DIR, 'anno', 'genes.gtf')
    params:
        output = join(SALMON_INTERIM, '{sample}'),
        nboot = 100,
        lib_type = LIB_TYPE,
        index = join(REF_DIR, 'index', SALMON_INDEX_TYPE, 'salmon'),
        sample_args = sample_args,
        unmapped_args = '--writeUnmappedNames --writeMappings=unmapped.sam '
    threads:
        24
    container:
        'docker://' + config['docker']['salmon']
    output:
        quant = join(SALMON_INTERIM, '{sample}', 'quant.sf'),
        meta_log = join(SALMON_INTERIM, '{sample}', 'aux_info', 'meta_info.json'),
        dist_log = join(SALMON_INTERIM, '{sample}', 'libParams', 'flenDist.txt')
    shell:
        'salmon quant '
        '-i {params.index} '
        '-l {params.lib_type} '
        '-g {input.gtf} '
        '-p {threads} '
        '--numGibbsSamples {params.nboot} -d '
        '--validateMappings '
        '--rangeFactorizationBins 4 '
        '--seqBias '
        '-o {params.output} '
        '{params.sample_args} '


# Salmon 2 (the Rust rewrite): drop-in output with its own index format. Options as salmon_map's, translated by Salmon's
# MIGRATION.md: --validateMappings is the default; -g (quant.genes.sf) and -d (eq_classes) are dropped, nothing reads them
rule salmon2_map:
    input:
        unpack(get_filtered_fastq),
        index = join(REF_DIR, 'index', SALMON_INDEX_TYPE, 'salmon2', 'info.json')
    output:
        quant = join(QUANT_INTERIM, 'salmon2', '{sample}', 'quant.sf'),
        meta_log = join(QUANT_INTERIM, 'salmon2', '{sample}', 'aux_info', 'meta_info.json'),
        dist_log = join(QUANT_INTERIM, 'salmon2', '{sample}', 'libParams', 'flenDist.txt')
    params:
        output = join(QUANT_INTERIM, 'salmon2', '{sample}'),
        nboot = 100,
        lib_type = LIB_TYPE,
        index = join(REF_DIR, 'index', SALMON_INDEX_TYPE, 'salmon2'),
        sample_args = sample_args
    threads:
        24
    container:
        'docker://' + config['docker']['salmon2']
    shell:
        'salmon quant -i {params.index} -l {params.lib_type} -p {threads} --numGibbsSamples {params.nboot} '
        '--rangeFactorizationBins 4 --seqBias -o {params.output} {params.sample_args}'

# The map rule of the configured quantifier, whose logs QC and level 2 read
SALMON_MAP = rules.salmon2_map if config['quant']['method'] == 'salmon2' else rules.salmon_map
# The rules from tximport on serve both, by the method name ({quant}): quant/<method>/...
SALMON_METHODS = 'salmon|salmon2'


def unmapped_sample_args(wildcards):
    """Sample specific args for unmapped reads.
    """
    args = ''
    sample = config['samples'][wildcards.sample]
    PE = sample.get('paired_end') or len(config['read_geometry']) > 1
    fastq = get_filtered_fastq(wildcards)
    salmon_r1 = ' '.join(fastq['R1'])
    if PE:
        salmon_r2 = ' '.join(fastq['R2'])
        args += ' -1 {} -2 {} '.format(salmon_r1, salmon_r2)
    else:
        args += ' -r {} '.format(salmon_r1)
    return args

rule salmon_unmapped_fastq:
    input:
        unpack(get_filtered_fastq),
        unmapped = join(SALMON_INTERIM, '{sample}', 'unmapped.sam')
    params:
        args = unmapped_sample_args,
        prefix = join(SALMON_INTERIM, '{sample}', 'unmapped')
    container:
        'docker://' + config['docker']['salmon']
    output:
        join(SALMON_INTERIM, '{sample}', 'unmapped_1.fa.gz')
    shell:
        'salmontools extract-unmapped '
        '{params.args} '
        '-o {params.prefix} '


rule salmon_tximport:
    input:
        files = expand(join(QUANT_INTERIM, '{{quant}}', '{sample}', 'quant.sf'), sample=SAMPLES),
        txinfo = join(REF_DIR, 'anno', 'transcripts.tsv')
    params:
        script = src_gcf('scripts/tximport.R')
    container:
        'docker://' + config['docker']['tximport']
    threads:
        48
    output:
        rds = join(QUANT_INTERIM, '{quant}', 'tximport', SALMON_INDEX_TYPE + '_{quant}.rds')
    wildcard_constraints:
        quant = SALMON_METHODS
    shell:
        'Rscript {params.script} {input.files} '
        '--txinfo {input.txinfo} '
        '-t salmon '
        '-o {output} '


# The bulk RNA-seq object (#605, rnaseq/docs/anndata-contract.md) and its export, which level 2 delivers
SALMON_OBJECT_INPUTS = join(QUANT_INTERIM, '{quant}', 'object')


def salmon_object_reference():
    """(genome assembly, gene annotation) for uns['reference']: the managed reference's, or ('', 'ref_dir')."""
    if config.get('ref_dir'):
        return '', 'ref_dir'
    provider = config['db']['reference_db']
    if provider == 'ensembl':
        return ENS_ASSEMBLY, ('Ensembl {}' if ENS_DIVISION in (None, '', 'vertebrates') else 'Ensembl Genomes {}').format(ENS_ARCHIVE_RELEASE)
    db = config['db'].get(provider, {})
    return str(db.get('assembly') or ''), '{} {}'.format(provider, db.get('release') or '').strip()


rule salmon_object_inputs:
    input:
        quant = expand(join(QUANT_INTERIM, '{{quant}}', '{sample}', 'quant.sf'), sample=SAMPLES),
        txinfo = join(REF_DIR, 'anno', 'transcripts.tsv')
    output:
        expand(join(SALMON_OBJECT_INPUTS, '{level}_{kind}.tsv.gz'), level=('tx', 'gene'), kind=('counts', 'abundance', 'length'), allow_missing=True)
    params:
        script = src_gcf('scripts/rnaseq_object_inputs.R'),
        outdir = SALMON_OBJECT_INPUTS,
        samples = SAMPLES  # in order: Snakemake's input trigger ignores the files' order, its params trigger does not
    resources:
        mem_mb = 1000 + 100 * len(SAMPLES)
    wildcard_constraints:
        quant = SALMON_METHODS
    container:
        'docker://' + config['docker']['tximport']
    shell:
        'Rscript {params.script:q} --samples {params.samples:q} --txinfo {input.txinfo:q} --outdir {params.outdir:q} {input.quant:q}'


rule salmon_mudata:
    input:
        tables = rules.salmon_object_inputs.output,
        sample_info = join(INTERIM_DIR, 'sample_info.tsv'),
        txinfo = join(REF_DIR, 'anno', 'transcripts.tsv'),
        geneinfo = join(REF_DIR, 'anno', 'genes.tsv')
    output:
        join(QUANT_INTERIM, '{quant}', '{quant}.h5mu')
    params:
        script = src_gcf('scripts/rnaseq_mudata.py'),
        contract_revision = '0: the draft (#605), every matrix dense (#751)',  # changing it rebuilds an object written under an earlier draft
        image = config['docker']['tximport'],
        samples = SAMPLES,
        organism = ORG,
        assembly = salmon_object_reference()[0],
        annotation = salmon_object_reference()[1]
    resources:
        mem_mb = 1000 + 150 * len(SAMPLES)
    wildcard_constraints:
        quant = SALMON_METHODS
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script:q} build --tables {input.tables:q} --importer-image {params.image:q} --route {wildcards.quant:q} --samples {params.samples:q} '
        '--sample-info {input.sample_info:q} --transcript-info {input.txinfo:q} --gene-info {input.geneinfo:q} '
        '--organism {params.organism:q} --genome-assembly={params.assembly:q} --gene-annotation={params.annotation:q} '
        '--output {output:q}'


rule salmon_export:
    input:
        rules.salmon_mudata.output
    output:
        expand(join(QUANT_INTERIM, '{{quant}}', 'export', '{table}.tsv'), table=('gene_counts', 'gene_tpm', 'gene_lengths', 'transcript_counts',
                                                                                 'transcript_tpm', 'gene_info', 'transcript_info'))
    params:
        script = src_gcf('scripts/rnaseq_mudata.py'),
        outdir = join(QUANT_INTERIM, '{quant}', 'export')
    resources:
        mem_mb = 2000 + 100 * len(SAMPLES)
    wildcard_constraints:
        quant = SALMON_METHODS
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script:q} export {input:q} --outdir {params.outdir:q}'
