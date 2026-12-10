#-*- mode:snakemake -*-
# biocore 2.0 (quant.method: biocore; #624, plan in #526): every class from one alignment per sample. The filtered reads
# collapsed and named by their sequence, Bowtie 2 end to end to the extended genome (#585), featureCounts against its
# features (#620), each sequence assigned once (scripts/biocore_assign.py; a second alignment to the added sequences
# and the arms finds the records the -k cap leaves out) and the project's tables written with
# shared reads split by one rule (scripts/biocore_tables.py, #554). The extended genome exists for human, mouse and rat,
# the organisms smallrna runs (gcfdb/unitas.db stops the others at load); its names are defined only for these, so
# the rules reach them through biocore_references().

import hashlib
import shlex

BIOCORE_DIR = join(QUANT_INTERIM, 'biocore')
# Bowtie 2 end to end, 16-nt seeds, up to 100 alignments per read; evaluated in #526 (E7, E8)
BIOCORE_BOWTIE2 = '-f --reorder -k 100 -L 16 -i S,1,0.50'
BIOCORE_MAX_RECORDS = int(BIOCORE_BOWTIE2.split('-k ', 1)[1].split()[0])  # the cap: a read's genome alignments
# Every alignment annotated, on the read's strand, overlapping features and multi-mapping reads included; -T 1 keeps a
# read's records together for the assignment
BIOCORE_FEATURECOUNTS = '-F SAF -s 1 -O -M -Q 0 -T 1'
BIOCORE_CLASSES = src_gcf('rna_classes.tsv')
BIOCORE_CLASSES_READER = src_gcf('scripts/rna_classes.py')


def biocore_classes_id():
    """A digest of the class map and its reader. Both are repository files, which a checkout gives the checkout time: as
    plain inputs they would rerun every project's assignment, and with its temporary SAMs its alignments (#633, as #438).
    The rules that read them take them as ancient() inputs and this digest as a parameter, so an edit of either still
    reruns them."""
    digest = hashlib.sha256()
    for path in (BIOCORE_CLASSES, BIOCORE_CLASSES_READER):
        with open(path, 'rb') as source:
            digest.update(hashlib.sha256(source.read()).digest())
    return digest.hexdigest()[:12]


BIOCORE_CLASSES_ID = biocore_classes_id()
BIOCORE_MT_SEQUENCE = 'MT'  # Ensembl's name of the mitochondrial genome (human, mouse, rat)
BIOCORE_BT2_SUFFIXES = ('1.bt2', '2.bt2', '3.bt2', '4.bt2', 'rev.1.bt2', 'rev.2.bt2')
# The priority alignment (#624): to the extended genome's added sequences and windows around the arms
# (scripts/biocore_priority.py), so a read with over 100 genome loci keeps its arm or added sequence. The same settings
# but every alignment (-a): a capped priority alignment loses arms in low-complexity clusters (mmu-miR-466i-5p), and the
# reference is small enough (under 1 MB) that -a costs no more than -k 100. A read overlapping an arm fits its window
# when it is at most BIOCORE_PRIORITY_FLANK bases longer than the overlap.
BIOCORE_PRIORITY_BOWTIE2 = '-f --reorder -a -L 16 -i S,1,0.50'
BIOCORE_PRIORITY_FLANK = 200
BIOCORE_PRIORITY_DIR = join(BIOCORE_DIR, 'priority')
BIOCORE_PRIORITY_INDEX = join(BIOCORE_PRIORITY_DIR, 'priority')


def biocore_references():
    """The extended genome's FASTA, Bowtie 2 index prefix and index files, and #620's feature files."""
    index = join(REF_DIR, 'index', EXTENDED_GENOME, 'bowtie2', EXTENDED_GENOME)
    return {'fasta': join(REF_DIR, 'fasta', EXTENDED_GENOME + '.fa'), 'index': index,
            'index_files': [index + '.' + suffix for suffix in BIOCORE_BT2_SUFFIXES],
            'saf': EXTENDED_FEATURES + '.saf', 'features': EXTENDED_FEATURES + '.tsv'}


def biocore_reads(wildcards):
    """The sample's filtered reads. The extended genome has no spike-in sequences, so the spike-in reads are always
    counted and removed before the route (filter/spikein_bowtie.smk), also with filter.spikein.quantifier: native,
    which concerns UNITAS alone (#574). Stops when contaminants are left to UNITAS: this route does not quantify them."""
    if config['filter']['contaminants']['quantifier'] == 'unitas':
        raise ValueError('quant.method: biocore does not quantify contaminants; filter.contaminants.quantifier: unitas '
                         'leaves them to UNITAS')
    return filtered_fastq_pattern().format(sample=wildcards.sample)


def biocore_settings():
    """The settings that decide the route's counting, recorded with its table (quant_settings, #417)."""
    references = biocore_references()
    return [('aligner', 'Bowtie 2 end to end ' + BIOCORE_BOWTIE2, 'fixed'),
            ('priority', 'Bowtie 2 end to end {}, to the added sequences and the arms with {} bases on each side; records with '
                         'an arm or on an added sequence join'.format(BIOCORE_PRIORITY_BOWTIE2, BIOCORE_PRIORITY_FLANK), 'fixed'),
            ('reference', os.path.basename(references['index']), 'db.ensembl'),
            ('features', os.path.basename(EXTENDED_FEATURES), 'db.ensembl, db.mirbase'),
            ('annotation', 'featureCounts ' + BIOCORE_FEATURECOUNTS, 'fixed'),
            ('usable', 'best-scoring, no indels: templated, or at most 2 mismatches in the last 3 bases; else the tRNA '
                       'rule on a tRNA gene, not its leader or trailer (CCA end set aside, 1 mismatch); else the '
                       'best-scoring tail records that fit a miRNA arm', 'fixed'),
            ('assignment', 'miRNA arms first; added sequences win ties; class map precedence, majority-structured '
                           'across loci; mitochondrial features by largest overlap; a tRNA gene\'s leader and trailer '
                           'alone count when they hold the whole read', 'fixed'),
            ('classes', os.path.basename(BIOCORE_CLASSES), 'fixed'),
            ('spike-ins', 'removed before quantification by bowtie' if SPIKEIN_ACTIVE else 'none', 'filter.spikein'),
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
        index = lambda wildcards: biocore_references()['index_files']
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


rule biocore_priority_reference:
    input:
        fasta = lambda wildcards: biocore_references()['fasta'],
        features = lambda wildcards: biocore_references()['features'],
        saf = lambda wildcards: biocore_references()['saf']
    output:
        fasta = join(BIOCORE_PRIORITY_DIR, 'priority.fa'),
        saf = join(BIOCORE_PRIORITY_DIR, 'priority.saf')
    params:
        script = src_gcf('scripts/biocore_priority.py'),
        flank = BIOCORE_PRIORITY_FLANK
    resources:
        mem_mb = 4000
    log:
        join(BIOCORE_DIR, 'logs', 'priority.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_priority_reference.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --fasta {input.fasta:q} --features {input.features:q} --saf {input.saf:q} '
        '--flank {params.flank} --out-fasta {output.fasta:q} --out-saf {output.saf:q} > {log:q} 2>&1'


rule biocore_priority_index:
    input:
        rules.biocore_priority_reference.output.fasta
    output:
        [BIOCORE_PRIORITY_INDEX + '.' + suffix for suffix in BIOCORE_BT2_SUFFIXES]
    params:
        index = BIOCORE_PRIORITY_INDEX
    log:
        join(BIOCORE_DIR, 'logs', 'priority.bowtie2-build.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_priority_index.tsv')
    container:
        'docker://' + config['docker']['smallrna_bowtie2']
    shell:
        'bowtie2-build {input:q} {params.index:q} > {log:q} 2>&1'


rule biocore_priority_align:
    input:
        fasta = rules.biocore_collapse.output.fasta,
        index = rules.biocore_priority_index.output
    output:
        temp(join(BIOCORE_DIR, '{sample}', 'priority.sam'))
    params:
        index = BIOCORE_PRIORITY_INDEX,
        args = BIOCORE_PRIORITY_BOWTIE2
    threads:
        4
    resources:
        mem_mb = 2000
    log:
        join(BIOCORE_DIR, 'logs', '{sample}.priority.bowtie2.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_priority_align', '{sample}.tsv')
    container:
        'docker://' + config['docker']['smallrna_bowtie2']
    shell:
        'if [ -s {input.fasta:q} ]; then bowtie2 -p {threads} {params.args} -x {params.index:q} -U {input.fasta:q} '
        '> {output:q} 2> {log:q}; else : > {output:q}; echo "no reads" > {log:q}; fi'


rule biocore_featurecounts:
    input:
        sam = rules.biocore_align.output,
        saf = lambda wildcards: biocore_references()['saf'],
        priority = rules.biocore_priority_align.output,
        priority_saf = rules.biocore_priority_reference.output.saf
    output:
        genome = temp(join(BIOCORE_DIR, '{sample}', 'annotated.sam')),
        priority = temp(join(BIOCORE_DIR, '{sample}', 'annotated.priority.sam'))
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
        'featureCounts {params.args} -a {input.priority_saf:q} -o {params.workdir:q}/priority.txt -R SAM '
        '--Rpath {params.workdir:q} {input.priority:q} >> {log:q} 2>&1 && '
        'mv {params.workdir:q}/aligned.sam.featureCounts.sam {output.genome:q} && '
        'mv {params.workdir:q}/priority.sam.featureCounts.sam {output.priority:q} && rm -r {params.workdir:q}; '
        'else : > {output.genome:q}; : > {output.priority:q}; echo "no reads" > {log:q}; fi'


rule biocore_assign:
    input:
        sam = rules.biocore_featurecounts.output.genome,
        priority = rules.biocore_featurecounts.output.priority,
        counts = rules.biocore_collapse.output.counts,
        features = lambda wildcards: biocore_references()['features'],
        saf = lambda wildcards: biocore_references()['saf'],
        # the class map and its reader: an edit of either reassigns the reads (through params.classes_id)
        classes = ancient(BIOCORE_CLASSES),
        reader = ancient(BIOCORE_CLASSES_READER)
    output:
        assigned = join(BIOCORE_DIR, '{sample}', 'assigned.tsv.gz'),
        # the records behind each candidate, for the project's loci table (biocore_tables)
        loci = temp(join(BIOCORE_DIR, '{sample}', 'loci.tsv.gz'))
    params:
        script = src_gcf('scripts/biocore_assign.py'),
        classes_id = BIOCORE_CLASSES_ID,
        mt = BIOCORE_MT_SEQUENCE,
        # the loci table's format: a new value reruns the rule (and the route after it) when its columns change, as
        # Snakemake does not rerun a step whose script alone changed; 2 added the arms column (#700 review)
        loci_format = 2
    resources:
        mem_mb = 2000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_assign', '{sample}.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --sam {input.sam:q} --priority-sam {input.priority:q} --counts {input.counts:q} '
        '--features {input.features:q} '
        '--saf {input.saf:q} --classes {input.classes:q} --mt-sequence {params.mt} '
        '--output {output.assigned:q} --loci {output.loci:q}'


# Competing-origin evidence (#693, scripts/biocore_competitors.py): the structured features a miRNA-compatible read's
# alignments also carry, before the assignment's precedence; diagnostics that change no count. A rule of its own, so
# the assignment and its outputs are untouched. Opt-in (biocore_competitors_all). It reads the temporary annotated SAMs,
# so on an existing project without them it filters, aligns and assigns the samples again.
rule biocore_competitors:
    input:
        sam = rules.biocore_featurecounts.output.genome,
        priority = rules.biocore_featurecounts.output.priority,
        features = lambda wildcards: biocore_references()['features'],
        saf = lambda wildcards: biocore_references()['saf'],
        classes = ancient(BIOCORE_CLASSES),
        reader = ancient(BIOCORE_CLASSES_READER)
    output:
        join(BIOCORE_DIR, '{sample}', 'competitors.tsv.gz')
    params:
        script = src_gcf('scripts/biocore_competitors.py'),
        classes_id = BIOCORE_CLASSES_ID,
        mt = BIOCORE_MT_SEQUENCE
    resources:
        mem_mb = 2000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_competitors', '{sample}.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} evidence --sam {input.sam:q} --priority-sam {input.priority:q} '
        '--features {input.features:q} --saf {input.saf:q} --classes {input.classes:q} --mt-sequence {params.mt} '
        '--output {output:q}'


# The route's tables; the classes also in the MuData writer's input format v1 (ncrna/, #555), the loci once per
# sequence
BIOCORE_TABLES = {'mir_counts': join(BIOCORE_DIR, 'mir_counts.tsv'), 'isomir_counts': join(BIOCORE_DIR, 'isomir_counts.tsv'),
                  'class_counts': join(BIOCORE_DIR, 'class_counts.tsv'),
                  'ncrna_features': join(BIOCORE_DIR, 'ncrna', 'features.tsv'), 'ncrna_counts': join(BIOCORE_DIR, 'ncrna', 'counts.tsv'),
                  'totals': join(BIOCORE_DIR, 'ncrna', 'totals.tsv'), 'loci': join(BIOCORE_DIR, 'loci.tsv.gz')}


rule biocore_tables:
    input:
        assigned = expand(rules.biocore_assign.output.assigned, sample=SAMPLES),
        loci = expand(rules.biocore_assign.output.loci, sample=SAMPLES),
        features = lambda wildcards: biocore_references()['features'],
        classes = ancient(BIOCORE_CLASSES),
        reader = ancient(BIOCORE_CLASSES_READER)
    output:
        **BIOCORE_TABLES
    params:
        script = src_gcf('scripts/biocore_tables.py'),
        classes_id = BIOCORE_CLASSES_ID,
        samples = SAMPLES
    resources:
        # the loci table keeps every sequence of the project once, so memory grows with the sequences over all samples:
        # 140 MB at peak for one public human sample with 17 MB of loci (#628)
        mem_mb = mem_from_reads(4000, 8, key='loci')
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_tables.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --assigned {input.assigned:q} --samples {params.samples} --features {input.features:q} '
        '--classes {input.classes:q} --mir-counts {output.mir_counts:q} --isomir-counts {output.isomir_counts:q} '
        '--class-counts {output.class_counts:q} --ncrna-features {output.ncrna_features:q} '
        '--ncrna-counts {output.ncrna_counts:q} --totals {output.totals:q} '
        '--loci {input.loci:q} --loci-table {output.loci:q}'


# The class rows' and misc ncRNA families' reads by read length (#666), by biocore_tables.py's sharing rule and checked
# against its totals. A rule of its own: biocore_tables reads the temporary loci files, so a new output there would rerun
# every project's assignment and alignments; this reads only the assignments.
rule biocore_lengths:
    input:
        assigned = expand(rules.biocore_assign.output.assigned, sample=SAMPLES),
        features = lambda wildcards: biocore_references()['features'],
        totals = rules.biocore_tables.output.totals
    output:
        join(BIOCORE_DIR, 'ncrna', 'lengths.tsv')
    params:
        script = src_gcf('scripts/biocore_lengths.py'),
        samples = SAMPLES
    resources:
        mem_mb = 2000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_lengths.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --assigned {input.assigned:q} --samples {params.samples} --features {input.features:q} '
        '--totals {input.totals:q} --lengths {output:q}'


# The route's isomiRs as mirGFF3 (#628, scripts/biocore_mirgff3.py): each miRNA read with its shares from the tables'
# rule (#554), placed on its matures' miRBase hairpins (scripts/mirgff3.py, as the UNITAS route's), with the miRNA
# features and the miRNA reference of the MuData object. Stops when a sample's placed reads differ from its miRNA reads.
rule biocore_mirgff3:
    input:
        assigned = expand(rules.biocore_assign.output.assigned, sample=SAMPLES),
        features = lambda wildcards: biocore_references()['features'],
        # the miRBase GFF3 the features' arms come from: the hairpins' loci for reads that run past them (#700)
        mirbase_gff = extended_features_arms,
        mature = rules.mirbase_mature_fasta.output.fasta,
        hairpins = rules.mirbase_hairpin_fasta.output.fasta,
        loci = rules.biocore_tables.output.loci
    output:
        gff = join(BIOCORE_DIR, 'biocore.mirgff3.gff'),
        features = join(BIOCORE_DIR, 'biocore_mirna_features.tsv'),
        reference = join(BIOCORE_DIR, 'reference.tsv'),
        # where the mirGFF3's reads lie, for the object's isomir modality (uns['loci'])
        isomir_loci = join(BIOCORE_DIR, 'isomir_loci.tsv'),
        # the hairpins the reads are placed on, for the object's mirna modality (uns['hairpins'], #556)
        hairpins = join(BIOCORE_DIR, 'biocore_hairpins.tsv')
    params:
        script = src_gcf('scripts/biocore_mirgff3.py'),
        samples = SAMPLES,
        # the assembly the GFF3 must name, as mirna_loci's (its rules link the arms to their hairpin loci, #700 review)
        assembly = ENS_ASSEMBLY,
        release = MIRBASE_RELEASE,
        tools = '--tool {} --tool {}'.format(shlex.quote('bowtie2 ' + config['docker']['smallrna_bowtie2']),
                                             shlex.quote('featureCounts ' + config['docker']['smallrna_subread']))
    resources:
        mem_mb = 4000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_mirgff3.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --assigned {input.assigned:q} --samples {params.samples} --features {input.features:q} '
        '--mirbase-gff {input.mirbase_gff:q} --assembly {params.assembly:q} --mature {input.mature:q} --hairpins {input.hairpins:q} --release {params.release} {params.tools} '
        '--loci {input.loci:q} --gff {output.gff:q} --mirna-features {output.features:q} --reference {output.reference:q} '
        '--isomir-loci {output.isomir_loci:q} --hairpin-table {output.hairpins:q}'


# The competing-origin evidence per mature, sample and layer (#693): the mirGFF3's reads with the project's shares, and
# those with a competitor; not part of the object or the report.
rule biocore_competitor_summary:
    input:
        gff = rules.biocore_mirgff3.output.gff,
        assigned = expand(rules.biocore_assign.output.assigned, sample=SAMPLES),
        competitors = expand(rules.biocore_competitors.output, sample=SAMPLES)
    output:
        join(BIOCORE_DIR, 'competitors.tsv')
    params:
        script = src_gcf('scripts/biocore_competitors.py'),
        samples = SAMPLES,
        max_records = BIOCORE_MAX_RECORDS
    resources:
        mem_mb = 4000
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_competitor_summary.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} summary --gff {input.gff:q} --assigned {input.assigned:q} '
        '--competitors {input.competitors:q} --samples {params.samples} --max-records {params.max_records} --output {output:q}'


# The route's MuData object (#628, #549; smallrna/docs/anndata-contract.md), built and validated by the writer: the
# mirGFF3 and miRNA features, the classes in format v1, and where the isomiRs lie; biocore has no tRNA fragment table.
rule biocore_mudata:
    input:
        gff = rules.biocore_mirgff3.output.gff,
        features = rules.biocore_mirgff3.output.features,
        hairpins = rules.biocore_mirgff3.output.hairpins,
        sample_info = join(INTERIM_DIR, 'sample_info.tsv'),
        mirna_loci = mirna_loci_input('biocore'),
        confidence = mirbase_confidence_input('biocore'),
        totals = rules.biocore_tables.output.totals,
        ncrna_features = rules.biocore_tables.output.ncrna_features,
        ncrna_counts = rules.biocore_tables.output.ncrna_counts,
        loci = rules.biocore_mirgff3.output.isomir_loci,
        reference = rules.biocore_mirgff3.output.reference,
        lengths = rules.biocore_lengths.output[0],
        # spike-ins (#574): counted and removed by the bowtie spike-in filter before the route, which adds their class row
        **({'spikein_counts': rules.spikein_bowtie_matrix.output[0], 'spikein_sets': spikein_fasta(),
            'spikein_lengths': rules.spikein_bowtie_lengths.output[0]} if SPIKEIN_ACTIVE else {})
    output:
        join(BIOCORE_DIR, 'biocore.h5mu')
    params:
        script = src_gcf('scripts/smallrna_mudata.py'),
        # the object's contract revision (unitas.smk): a change rebuilds an object written under an earlier draft
        contract_revision = smallrna_mudata_revision,
        mirna_loci = mirna_loci_args,
        confidence = mirbase_confidence_args,
        **({'spikein_set_names': SPIKEIN_REF_SETS} if SPIKEIN_ACTIVE else {})
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_mudata.tsv')
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script:q} build --route biocore --gff {input.gff:q} --features {input.features:q} '
        '--hairpin-table {input.hairpins:q} --sample-info {input.sample_info:q} --totals {input.totals:q} --ncrna-features {input.ncrna_features:q} '
        '--ncrna-counts {input.ncrna_counts:q} --loci {input.loci:q} --reference {input.reference:q} {params.mirna_loci} {params.confidence} '
        '--lengths {input.lengths:q} --output {output:q}' + \
        (spikein_writer_args(True) if SPIKEIN_ACTIVE else '')


# The tables exported from the object, as for UNITAS (unitas_export, #560, #555): miRNA counts per feature (the default
# rule), the feature table, and the isomiRs with their placement and their loci; the matures' genome loci (#556); the RNA
# classes, the ncRNA features with their counts and the misc ncRNA families; with spike-ins the reads per spike-in
# (#574); a report log per sample (#664). No tRNA fragment tables: the route has no trf modality.
rule biocore_export:
    input:
        mudata = rules.biocore_mudata.output,
        trim_reports = expand(trim_report_pattern(), sample=SAMPLES)
    output:
        mir_counts = join(BIOCORE_DIR, 'export', 'mir_counts.tsv'),
        mir_features = join(BIOCORE_DIR, 'export', 'mir_features.tsv'),
        isomir_counts = join(BIOCORE_DIR, 'export', 'isomir_counts.tsv'),
        isomir_anno = join(BIOCORE_DIR, 'export', 'isomir_counts_anno.tsv'),
        isomir_loci = join(BIOCORE_DIR, 'export', 'isomir_loci.tsv'),
        mirna_loci = join(BIOCORE_DIR, 'export', 'mirna_loci.tsv'),
        class_counts = join(BIOCORE_DIR, 'export', 'class_counts.tsv'),
        ncrna_counts = join(BIOCORE_DIR, 'export', 'ncrna_counts.tsv'),
        ncrna_features = join(BIOCORE_DIR, 'export', 'ncrna_features.tsv'),
        misc_rna_families = join(BIOCORE_DIR, 'export', 'misc_rna_families.tsv'),
        **({'spikein_counts': join(BIOCORE_DIR, 'export', 'spikein_counts.tsv')} if SPIKEIN_ACTIVE else {}),
        report_logs = expand(join(BIOCORE_DIR, 'export', 'multiqc', '{sample}.smallrna.json'), sample=SAMPLES)
    params:
        script = src_gcf('scripts/smallrna_mudata.py'),
        report_logs = join(BIOCORE_DIR, 'export', 'multiqc'),
        trim_route = config['filter']['trim']['quantifier'],
        samples = SAMPLES
    benchmark:
        join(QUANT_BENCHMARKS, 'biocore_export.tsv')
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script:q} export {input.mudata:q} --mir-counts {output.mir_counts:q} --mir-features {output.mir_features:q} '
        '--isomir-counts {output.isomir_counts:q} --isomir-anno {output.isomir_anno:q} --isomir-loci {output.isomir_loci:q} '
        '--mirna-loci {output.mirna_loci:q} '
        '--class-counts {output.class_counts:q} --ncrna-counts {output.ncrna_counts:q} --ncrna-features {output.ncrna_features:q} '
        '--misc-rna-families {output.misc_rna_families:q}' + (' --spikein-counts {output.spikein_counts:q}' if SPIKEIN_ACTIVE else '') + \
        ' --report-logs {params.report_logs:q} --trim-route {params.trim_route} --trim-reports {input.trim_reports:q} '
        '--report-samples {params.samples:q}'


# The route's outputs and its object, as unitas_all (the exported tables are reached through delivery, #628 step 3)
rule biocore_all:
    input:
        rules.biocore_tables.output,
        rules.biocore_mirgff3.output,
        rules.biocore_mudata.output


# The competing-origin evidence (#693), only when asked for: not part of biocore_all or quant_all, so a project plans it
# only with this target
rule biocore_competitors_all:
    input:
        rules.biocore_competitor_summary.output
