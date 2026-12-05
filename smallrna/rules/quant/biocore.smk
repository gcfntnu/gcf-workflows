#-*- mode:snakemake -*-
# biocore 2.0 (quant.method: biocore; #624, plan in #526): every class from one alignment per sample. The filtered reads
# collapsed and named by their sequence, Bowtie 2 end to end to the extended genome (#585), featureCounts against its
# features (#620), each sequence assigned once (scripts/biocore_assign.py) and the project's tables written with
# shared reads split by one rule (scripts/biocore_tables.py, #554). The extended genome exists for human, mouse and rat,
# the organisms smallrna runs (gcfdb/unitas.db stops the others at load); its names are defined only for these, so
# the rules reach them through biocore_references().

BIOCORE_DIR = join(QUANT_INTERIM, 'biocore')
# Bowtie 2 end to end, 16-nt seeds, up to 100 alignments per read; evaluated in #526 (E7, E8)
BIOCORE_BOWTIE2 = '-f --reorder -k 100 -L 16 -i S,1,0.50'
# Every alignment annotated, on the read's strand, overlapping features and multi-mapping reads included; -T 1 keeps a
# read's records together for the assignment
BIOCORE_FEATURECOUNTS = '-F SAF -s 1 -O -M -Q 0 -T 1'
BIOCORE_CLASSES = src_gcf('rna_classes.tsv')
BIOCORE_MT_SEQUENCE = 'MT'  # Ensembl's name of the mitochondrial genome (human, mouse, rat)


def biocore_references():
    """The extended genome's Bowtie 2 index prefix and #620's feature files."""
    index = join(REF_DIR, 'index', EXTENDED_GENOME, 'bowtie2', EXTENDED_GENOME)
    return {'index': index, 'index_file': index + '.1.bt2', 'saf': EXTENDED_FEATURES + '.saf',
            'features': EXTENDED_FEATURES + '.tsv'}


def biocore_reads(wildcards):
    """The sample's filtered reads (spike-ins removed by filter.spikein); stops for settings that leave reads to a
    quantifier's own handling, which this route does not do."""
    if SPIKEIN_NATIVE:
        raise ValueError('quant.method: biocore does not estimate spike-ins; with filter.spikein.ref set, use '
                         'filter.spikein.quantifier: bowtie')
    if config['filter']['contaminants']['quantifier'] == 'unitas':
        raise ValueError('quant.method: biocore does not quantify contaminants; filter.contaminants.quantifier: unitas '
                         'leaves them to UNITAS')
    return filtered_fastq_pattern().format(sample=wildcards.sample)


def biocore_settings():
    """The settings that decide the route's counting, recorded with its table (quant_settings, #417)."""
    references = biocore_references()
    return [('aligner', 'Bowtie 2 end to end ' + BIOCORE_BOWTIE2, 'fixed'),
            ('reference', os.path.basename(references['index']), 'db.ensembl'),
            ('features', os.path.basename(EXTENDED_FEATURES), 'db.ensembl, db.mirbase'),
            ('annotation', 'featureCounts ' + BIOCORE_FEATURECOUNTS, 'fixed'),
            ('usable', 'best-scoring, no indels: templated, or at most 2 mismatches in the last 3 bases; else the tRNA '
                       'rule (CCA end set aside, 1 mismatch)', 'fixed'),
            ('assignment', 'miRNA arms first; added sequences win ties; class map precedence, majority-structured '
                           'across loci; mitochondrial features by largest overlap', 'fixed'),
            ('classes', os.path.basename(BIOCORE_CLASSES), 'fixed'),
            ('sharing', 'pooled-proportional over the project\'s samples (#554)', 'fixed')]


rule biocore_collapse:
    input:
        fastq = biocore_reads
    output:
        fasta = temp(join(BIOCORE_DIR, '{sample}', 'collapsed.fa')),
        counts = join(BIOCORE_DIR, '{sample}', 'collapsed.tsv')
    params:
        script = src_gcf('scripts/biocore_collapse.py')
    resources:
        mem_mb = mem_from_reads(2000, 2)
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_collapse', '{sample}.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --fastq {input.fastq:q} --fasta {output.fasta:q} --counts {output.counts:q}'


rule biocore_align:
    input:
        fasta = rules.biocore_collapse.output.fasta,
        index = lambda wildcards: biocore_references()['index_file']
    output:
        temp(join(BIOCORE_DIR, '{sample}', 'aligned.sam'))
    params:
        index = lambda wildcards: biocore_references()['index'],
        args = BIOCORE_BOWTIE2
    threads:
        8
    resources:
        mem_mb = 8000
    log:
        join(BIOCORE_DIR, 'logs', '{sample}.bowtie2.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_align', '{sample}.tsv')
    container:
        'docker://' + config['docker']['smallrna_bowtie2']
    shell:
        # Bowtie 2 stops on an empty FASTA: a sample without reads gives an empty SAM
        'if [ -s {input.fasta:q} ]; then bowtie2 -p {threads} {params.args} -x {params.index:q} -U {input.fasta:q} '
        '> {output:q} 2> {log:q}; else : > {output:q}; echo "no reads" > {log:q}; fi'


rule biocore_featurecounts:
    input:
        sam = rules.biocore_align.output,
        saf = lambda wildcards: biocore_references()['saf']
    output:
        temp(join(BIOCORE_DIR, '{sample}', 'annotated.sam'))
    params:
        args = BIOCORE_FEATURECOUNTS,
        workdir = join(BIOCORE_DIR, '{sample}', 'featurecounts')
    resources:
        mem_mb = 4000
    log:
        join(BIOCORE_DIR, 'logs', '{sample}.featurecounts.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_featurecounts', '{sample}.tsv')
    container:
        'docker://' + config['docker']['smallrna_subread']
    shell:
        # featureCounts writes the annotated SAM as <input name>.featureCounts.sam under --Rpath
        'if [ -s {input.sam:q} ]; then mkdir -p {params.workdir:q} && featureCounts {params.args} -a {input.saf:q} '
        '-o {params.workdir:q}/counts.txt -R SAM --Rpath {params.workdir:q} {input.sam:q} > {log:q} 2>&1 && '
        'mv {params.workdir:q}/aligned.sam.featureCounts.sam {output:q} && rm -r {params.workdir:q}; '
        'else : > {output:q}; echo "no reads" > {log:q}; fi'


rule biocore_assign:
    input:
        sam = rules.biocore_featurecounts.output,
        counts = rules.biocore_collapse.output.counts,
        features = lambda wildcards: biocore_references()['features'],
        saf = lambda wildcards: biocore_references()['saf'],
        # the class map and its reader: an edit of either reassigns the reads
        classes = BIOCORE_CLASSES,
        reader = src_gcf('scripts/rna_classes.py')
    output:
        join(BIOCORE_DIR, '{sample}', 'assigned.tsv.gz')
    params:
        script = src_gcf('scripts/biocore_assign.py'),
        mt = BIOCORE_MT_SEQUENCE
    resources:
        mem_mb = 2000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_assign', '{sample}.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --sam {input.sam:q} --counts {input.counts:q} --features {input.features:q} '
        '--saf {input.saf:q} --classes {input.classes:q} --mt-sequence {params.mt} --output {output:q}'


rule biocore_tables:
    input:
        assigned = expand(rules.biocore_assign.output, sample=SAMPLES),
        features = lambda wildcards: biocore_references()['features'],
        classes = BIOCORE_CLASSES,
        reader = src_gcf('scripts/rna_classes.py')
    output:
        mir_counts = join(BIOCORE_DIR, 'mir_counts.tsv'),
        isomir_counts = join(BIOCORE_DIR, 'isomir_counts.tsv'),
        class_counts = join(BIOCORE_DIR, 'class_counts.tsv')
    params:
        script = src_gcf('scripts/biocore_tables.py'),
        samples = SAMPLES
    resources:
        mem_mb = 4000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_tables.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --assigned {input.assigned:q} --samples {params.samples} --features {input.features:q} '
        '--classes {input.classes:q} --mir-counts {output.mir_counts:q} --isomir-counts {output.isomir_counts:q} '
        '--class-counts {output.class_counts:q}'


rule biocore_all:
    input:
        rules.biocore_tables.output
