#-*- mode:snakemake -*-

def get_unitas_seq(wildcards):
    return native_spikein_fastq_pattern().format(sample=wildcards.sample)

rule spikein_unitas:
    input:
        spikein_fasta()
    params:
        script = src_gcf('scripts/spikein_unitas.py')
    output:
        join(QUANT_INTERIM, 'unitas', '_spikein_unitas_formatted.fa')
    shell:
        'python {params.script:q} {input:q} > {output:q}'
        
if config['filter']['ribosomal']['quantifier'] != 'skip':
    raise ValueError('filter.ribosomal.quantifier: smallrna supports only skip, got {!r}; '
                     'UNITAS no longer supports -riborase and smallrna has no other ribosomal filter'.format(config['filter']['ribosomal']['quantifier']))

def get_unitas_refseq_fasta():
    """Spike-in and contaminant FASTA files that UNITAS adds to its ncRNA reference, if they are configured."""
    fasta = []
    if SPIKEIN_NATIVE:
        fasta.extend(rules.spikein_unitas.output)
    if config['filter']['contaminants']['quantifier'] == 'unitas':
        fasta.extend(rules.contaminants_unitas.output)
    return fasta

rule unitas_extra_reference:
    input:
        get_unitas_refseq_fasta()
    output:
        join(QUANT_INTERIM, 'unitas', 'refseq.fa')
    shell:
        'cat {input} > {output}'

def get_unitas_refseq(wildcards):
    return rules.unitas_extra_reference.output[0] if get_unitas_refseq_fasta() else []

def unitas_args(wildcards, input):
    # -species_miR_only: no other species' miRNA hairpins. UNITAS maps the reads left after the species' miRNAs to them
    # before tRNA and the other classes, and many are tRNA fragments (3' ends), so tRNA reads were counted as
    # "miRNA:other"; they now reach tRNA. The species' miRNA counts are unchanged.
    args = ['-species_miR_only']
    if input.refseq:
        args.append('-refseq {}'.format(abspath(input.refseq)))
    return ' '.join(args)


def unitas_settings():
    """The settings that decide UNITAS's counting, recorded with its table (quant_settings, #417)."""
    refseq = [os.path.basename(str(f)) for f in get_unitas_refseq_fasta()]
    return [('refseq', ','.join(refseq) or 'none', 'filter.spikein, filter.contaminants'),
            ('options', '-species_miR_only (no other species\' miRNA hairpins); otherwise UNITAS defaults', 'fixed'),
            ('several_annotations', 'not split: the simplified miR table (unitas_mirtable.py)', 'fixed')]


# Outputs are the files UNITAS always writes. unitas.piRcandidates-tails_<species>.txt is written only when the dump has a
# piRNA cluster database and some reads have no annotation; it is delivered with the sample directory when present.
rule unitas:
    input:
        fastq = get_unitas_seq,
        refseq = get_unitas_refseq,
        db = rules.unitas_db.output.db,
        db_log = rules.unitas_db.log,
        # The dump's checks (unitas_reference: miRNA release, Ensembl release) pass before any sample is quantified, also
        # when only a count table is requested.
        reference = join(QUANT_INTERIM, 'unitas', 'reference.tsv')
    output:
        html = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'results.html'),
        trftable = join(QUANT_INTERIM, 'unitas',  'unitas', '{sample}', 'unitas.tRF-table.simplified.txt'),
        annotation = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'unitas.annotation_summary.txt'),
        full_annotation = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'unitas.full_annotation_matrix.txt'),
        target_hits = join(QUANT_INTERIM, 'unitas',  'unitas', '{sample}', 'unitas.hits_per_target.txt'),
        modifications = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'unitas.miR-modifications_{}.txt'.format(UNITAS_ORG)),
        trftable_ext = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'unitas.tRF-table.txt'),
        mirtable = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'miR-table_{}.simplified.txt'.format(UNITAS_ORG)),
        mirtable_ext= join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}', 'unitas.miR-table_{}.txt'.format(UNITAS_ORG))
    params:
        script = src_gcf('scripts/run_unitas.sh'),
        workdir = join(QUANT_INTERIM, 'unitas', 'work', '{sample}'),
        outdir = join(QUANT_INTERIM, 'unitas', 'unitas', '{sample}'),
        org = config['organism'],
        args = unitas_args
    threads:
        2
    resources:
        # Peak 1.3-4.0 GB per sample at 8-18M filtered reads (0.9-1.6 GB of FASTQ), public plasma (GSE317995; #386);
        # it grows with a sample's distinct sequences, so the reservation scales with its filtered reads.
        mem_mb = mem_from_reads(6000, 4)
    log:
        join(QUANT_INTERIM, 'unitas', 'logs', '{sample}.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas', '{sample}.tsv')
    container:
        'docker://' + config['docker']['unitas']
    shell:
        'bash {params.script} --input {input.fastq} --species {params.org} --threads {threads} '
        '--refdump {input.db} --workdir {params.workdir} --outdir {params.outdir} --log {log} '
        '-- {params.args}'

rule unitas_annotation2yaml:
    input:
        rules.unitas.output.annotation
    params:
        script = src_gcf('scripts/unitas_annotation2json.py')
    output:
        join(QUANT_INTERIM, 'unitas', '{sample}', 'annotation_summary.json')
    shell:
        'python {params.script} {input} > {output}'

rule unitas_mirtable:
    input:
        expand(rules.unitas.output.mirtable, sample=SAMPLES)
    params:
        script = src_gcf('scripts/unitas_mirtable.py')
    output:
        counts = join(QUANT_INTERIM, 'unitas', 'mir_counts.tsv')
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_mirtable.tsv')
    shell:
        'python {params.script} {input} > {output}'
        
rule unitas_isomirtable:
    input:
        expand(rules.unitas.output.mirtable_ext, sample=SAMPLES)
    params:
        script = src_gcf('scripts/unitas_isomirtable.py'),
        min_count = 0
    output:
        counts = join(QUANT_INTERIM, 'unitas', 'isomir_counts.tsv'),
        anno = join(QUANT_INTERIM, 'unitas', 'isomir_counts_anno.tsv')
    shell:
        'python {params.script} {input} --min-count {params.min_count} --output {output.counts}'

rule unitas_allhits:
    input:
        expand(rules.unitas.output.target_hits, sample=SAMPLES)
    params:
        script = src_gcf('scripts/unitas_allhits.py') 
    output:
        join(QUANT_INTERIM, 'unitas', 'allhits.tsv')
    shell:
        'python {params.script} {input} --output {output} '
        
rule unitas_modifications:
    input:
        expand(rules.unitas.output.modifications, sample=SAMPLES)
    params:
        script = src_gcf('scripts/unitas_modifications.py'),
        outdir = join(QUANT_INTERIM, 'unitas')
    output:
        join(QUANT_INTERIM, 'unitas', 'modification_per_position.tsv'),
        join(QUANT_INTERIM, 'unitas', 'internal_modification.tsv'),
        join(QUANT_INTERIM, 'unitas', 'internal_modification_position.tsv'),
        join(QUANT_INTERIM, 'unitas', 'NT_3p_extension.tsv')
    shell:
        'python {params.script} -o {params.outdir} {input}'
        
rule unitas_allfeatures:
    input:
        expand(rules.unitas.output.full_annotation, sample=SAMPLES)
    params:
        script = src_gcf('scripts/unitas_feature_counts.py') 
    output:
        join(QUANT_INTERIM, 'unitas', 'allfeatures.tsv')
    shell:
        'python {params.script} --output {output} {input} '

rule unitas_isomir_tximport:
    input:
        counts = rules.unitas_isomirtable.output.counts,
        anno = rules.unitas_isomirtable.output.anno
    output:
       join(QUANT_INTERIM, 'unitas', 'tximport.rds')
    params:
        script = src_gcf('scripts/isomir2tximport.R')
    shell:
        'Rscript {params.script} '
        '--input {input.counts} '
        '--feature-info {input.anno} '
        '--type unitas '
        '--output {output} -v '

rule unitas_mirna_vsn:
    input:
        rules.unitas_mirtable.output
    output:
        join(QUANT_INTERIM, 'unitas', 'mirna_vsd.tsv')
    params:
        script = src_gcf('scripts/mirna_vsn.R')
    container:
        'docker://' + config['docker']['tximport']
    shell:
        'Rscript {params.script:q} --input {input:q} --output {output:q}'

rule unitas_reference:
    input:
        db = rules.unitas_db.output.db,
        verification = rules.unitas_db_verify.output,
        annotation = rules.mirbase_gff.output if UNITAS_MIRNA_DB == 'mirbase' else []
    output:
        join(QUANT_INTERIM, 'unitas', 'reference.tsv')
    params:
        script = src_gcf('scripts/unitas_reference.py'),
        mirna_db = UNITAS_MIRNA_DB,
        # A MirGeneDB dump is annotated from its own GFF (mirgenedb_genes), a miRBase dump from db.mirbase.release.
        annotation = rules.mirbase_gff.output[0] if UNITAS_MIRNA_DB == 'mirbase' else join(UNITAS_REF_DIR, 'gcf_mirgenedb.gff3'),
        release = UNITAS_RELEASE,
        # New dumps are checked against the genome's Ensembl release (#588).
        ensembl_release = str(config['db']['ensembl']['release']),
        mirbase_releases = ','.join(MIRBASE_RELEASES)
    shell:
        'python {params.script} --dump {input.db} --verification {input.verification} --mirna-db {params.mirna_db} '
        '--annotation {params.annotation} --release {params.release} --ensembl-release {params.ensembl_release} '
        '--mirbase-releases {params.mirbase_releases} --output {output}'

# Legacy: the AnnData of UNITAS's own miRNA table with a DESeq2-transformed layer. The delivery and its figures use the
# MuData object instead (#549); kept as a target for comparisons, built by nothing by default.
rule unitas_mirna_anndata:
    input:
        mir_table = rules.unitas_mirtable.output,
        # Checks that the dump and the feature annotation are from the same miRNA release (joined by name).
        reference = rules.unitas_reference.output,
        sample_info = join(INTERIM_DIR, 'sample_info.tsv'),
        # MirGeneDB dumps name miRNAs as MirGeneDB does; annotate them from the dump's own GFF.
        feature_info = rules.mirgenedb_genes.output if UNITAS_MIRNA_DB == 'mirgenedb' else rules.mirbase_genes.output,
        vsn = rules.unitas_mirna_vsn.output
    output:
        join(QUANT_INTERIM, 'unitas', 'adata.h5ad')
    params:
        script = src_gcf('scripts/create_anndata.py')
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script} '
        '--input {input.mir_table} '
        '--sample-info {input.sample_info} '
        '--feature-info {input.feature_info} '
        '--add-vsn --vsn-input {input.vsn:q} '
        '--output {output} '

# The route's isomiRs in one definition (#549, smallrna/docs/anndata-contract.md): each read UNITAS counted on a species
# miRNA, assigned from its hits in UNITAS's annotation matrix by one rule for every sample (#554), placed on its hairpin
# (scripts/mirgff3.py) and written as mirGFF3, with the miRNA features of the dump. Stops when UNITAS's rows do not add
# up to its own tables, when the matrix and the miR table disagree on a sample's miRNA reads, or on a miRNA the dump
# does not have.
rule unitas_mirgff3:
    input:
        tables = expand(rules.unitas.output.mirtable_ext, sample=SAMPLES),
        matrices = expand(rules.unitas.output.full_annotation, sample=SAMPLES),
        counts = rules.unitas_mirtable.output.counts,
        db = rules.unitas_db.output.db,
        reference = rules.unitas_reference.output,
        # A miRBase dump: the release's hairpins (db.mirbase.release, checked equal to the dump's by unitas_reference),
        # for the features' miRBase hairpin IDs and MI accessions.
        mirbase_hairpins = rules.mirbase_hairpin_fasta.output.fasta if UNITAS_MIRNA_DB == 'mirbase' else []
    output:
        gff = join(QUANT_INTERIM, 'unitas', 'unitas.mirgff3.gff'),
        features = join(QUANT_INTERIM, 'unitas', 'unitas_mirna_features.tsv'),
        # the hairpins the reads are placed on, for the object's mirna modality (uns['hairpins'], #556)
        hairpins = join(QUANT_INTERIM, 'unitas', 'unitas_hairpins.tsv')
    params:
        script = src_gcf('scripts/unitas_mirgff3.py'),
        organism = config['organism'],
        tool = config['docker']['unitas']
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_mirgff3.tsv')
    shell:
        'python {params.script:q} --dump {input.db:q} --organism {params.organism} --reference {input.reference:q} '
        '--mir-counts {input.counts:q} --tool {params.tool} '
        '--gff {output.gff:q} --features {output.features:q} --hairpin-table {output.hairpins:q} '
        '--tables {input.tables:q} --annotation-matrices {input.matrices:q} --mirbase-hairpins {input.mirbase_hairpins:q}'

# UNITAS's reads per RNA class, ncRNA feature and tRNA fragment, re-assigned from each sample's annotation matrix by
# the class precedence biocore 2.0 shares (#555, scripts/unitas_ncrna.py), in the MuData writer's input format v1.
# Stops unless each sample's reads, miRNA, low-complexity and unannotated reads equal UNITAS's summary.
# The class map and its reader are ancient() inputs, so a checkout's file times do not rerun every project; an edit of
# either reassigns the reads through params.classes_id, the digest biocore.smk names them by (#633).
def unitas_classes_id():
    import hashlib
    digest = hashlib.sha256()
    for path in (src_gcf('rna_classes.tsv'), src_gcf('scripts/rna_classes.py')):
        with open(path, 'rb') as source:
            digest.update(hashlib.sha256(source.read()).digest())
    return digest.hexdigest()[:12]

rule unitas_ncrna:
    input:
        matrices = expand(rules.unitas.output.full_annotation, sample=SAMPLES),
        summaries = expand(rules.unitas.output.annotation, sample=SAMPLES),
        db = rules.unitas_db.output.db,
        classes = ancient(src_gcf('rna_classes.tsv')),
        reader = ancient(src_gcf('scripts/rna_classes.py')),
        # native spike-ins (#574): the sets UNITAS's reference holds, in its order, to name each spike-in's reads
        **({'spikein_sets': spikein_fasta()} if SPIKEIN_NATIVE else {})
    output:
        features = join(QUANT_INTERIM, 'unitas', 'ncrna', 'features.tsv'),
        counts = join(QUANT_INTERIM, 'unitas', 'ncrna', 'counts.tsv'),
        trf = join(QUANT_INTERIM, 'unitas', 'ncrna', 'trf.tsv'),
        totals = join(QUANT_INTERIM, 'unitas', 'ncrna', 'totals.tsv'),
        # the class rows' and misc ncRNA families' reads by read length (#666)
        lengths = join(QUANT_INTERIM, 'unitas', 'ncrna', 'lengths.tsv'),
        **({'spikeins': join(QUANT_INTERIM, 'unitas', 'ncrna', 'spikeins.tsv')} if SPIKEIN_NATIVE else {})
    params:
        script = src_gcf('scripts/unitas_ncrna.py'),
        organism = config['organism'],
        classes_id = unitas_classes_id(),
        # the sets' order decides the rows of spikeins.tsv; Snakemake compares input files as a set (#647 review)
        **({'spikein_order': SPIKEIN_REF_SETS} if SPIKEIN_NATIVE else {})
    resources:
        # memory follows the reference units and labels, not the reads: 146 MB at peak for 30 public samples (#555)
        mem_mb = 2000
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_ncrna.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --dump {input.db:q} --organism {params.organism} --classes {input.classes:q} '
        '--annotation-matrices {input.matrices:q} --summaries {input.summaries:q} '
        '--features {output.features:q} --counts {output.counts:q} --trf {output.trf:q} --totals {output.totals:q} '
        '--lengths {output.lengths:q}' + \
        (' --spikein-sets {input.spikein_sets:q} --spikeins {output.spikeins:q}' if SPIKEIN_NATIVE else '')

# UNITAS's low-complexity filter runs on every read before any annotation, and some matures are low-complexity sequences
# themselves (e.g. miR-574-5p), so their reads count as low_complexity, not miRNA. The route keeps the filter, as UNITAS's
# defaults have it, and records what it removes (#559): UNITAS runs on one read per mature sequence of the dump to tell
# which matures the filter removes, and unitas_low_complexity.py lists them and the samples' removed reads that fit a
# mature, removed or not (the filter also removes some isomiRs of matures it keeps).
# The object flags those matures and holds the reads (mod['mirna'].var and uns['low_complexity']); counts are unchanged.
rule unitas_low_complexity_fastq:
    input:
        db = rules.unitas_db.output.db
    output:
        join(QUANT_INTERIM, 'unitas', 'low_complexity', 'matures.fastq')
    params:
        script = src_gcf('scripts/unitas_low_complexity.py'),
        organism = config['organism']
    resources:
        mem_mb = 1000
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_low_complexity_fastq.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} fastq --dump {input.db:q} --organism {params.organism} > {output:q}'

rule unitas_low_complexity_matures:
    input:
        fastq = rules.unitas_low_complexity_fastq.output,
        db = rules.unitas_db.output.db,
        db_log = rules.unitas_db.log,
        reference = join(QUANT_INTERIM, 'unitas', 'reference.tsv')
    output:
        join(QUANT_INTERIM, 'unitas', 'low_complexity', 'unitas', 'unitas.full_annotation_matrix.txt')
    params:
        script = src_gcf('scripts/run_unitas.sh'),
        workdir = join(QUANT_INTERIM, 'unitas', 'low_complexity', 'work'),
        outdir = join(QUANT_INTERIM, 'unitas', 'low_complexity', 'unitas'),
        org = config['organism'],
        # the route's options (unitas_args) without -refseq: the filter decides before any reference is searched
        args = '-species_miR_only'
    threads:
        1
    resources:
        mem_mb = 2000
    log:
        # beside its run, not in logs/ (named by sample)
        join(QUANT_INTERIM, 'unitas', 'low_complexity', 'unitas.log')
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_low_complexity_matures.tsv')
    container:
        'docker://' + config['docker']['unitas']
    shell:
        'bash {params.script} --input {input.fastq} --species {params.org} --threads {threads} '
        '--refdump {input.db} --workdir {params.workdir} --outdir {params.outdir} --log {log} '
        '-- {params.args}'

rule unitas_low_complexity:
    input:
        filtered = rules.unitas_low_complexity_matures.output,
        matrices = expand(rules.unitas.output.full_annotation, sample=SAMPLES),
        db = rules.unitas_db.output.db
    output:
        matures = join(QUANT_INTERIM, 'unitas', 'low_complexity', 'matures.tsv'),
        reads = join(QUANT_INTERIM, 'unitas', 'low_complexity', 'reads.tsv')
    params:
        script = src_gcf('scripts/unitas_low_complexity.py'),
        organism = config['organism']
    resources:
        mem_mb = 2000
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_low_complexity.tsv')
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} table --dump {input.db:q} --organism {params.organism} --filtered {input.filtered:q} '
        '--annotation-matrices {input.matrices:q} --matures {output.matures:q} --reads {output.reads:q}'

# The route's MuData object: mod['mirna'] (layers per counting rule, X templated forms and 3' tails) and mod['isomir']
# from the mirGFF3, mod['classes'], mod['ncrna'] and mod['trf'] from unitas_ncrna, over the sample sheet with library
# sizes; built only when it passes the contract's validator. It holds what downstream analysis needs; provenance and QC
# are recorded elsewhere (#549, #555).
# Built by unitas_all (so quant_all); delivered with the tables exported from it (unitas_export), and read by the figures.
# Bump when a contract change makes objects of the earlier draft invalid or incomplete (they are rebuilt, not migrated).
smallrna_mudata_revision = "2: the matures' reference geometry in var (#704)"

# The object's spike-ins (#574), when the project lists sets: UNITAS's own counts with native spike-ins; otherwise those
# of the bowtie spike-in filter, which removed the reads before UNITAS read them.
UNITAS_SPIKEINS = {} if not SPIKEIN_ACTIVE else {
    'spikein_counts': rules.unitas_ncrna.output.spikeins if SPIKEIN_NATIVE else rules.spikein_bowtie_matrix.output[0],
    'spikein_sets': spikein_fasta(),
    **({} if SPIKEIN_NATIVE else {'spikein_lengths': rules.spikein_bowtie_lengths.output[0]})}

rule unitas_mudata:
    input:
        gff = rules.unitas_mirgff3.output.gff,
        features = rules.unitas_mirgff3.output.features,
        hairpins = rules.unitas_mirgff3.output.hairpins,
        sample_info = join(INTERIM_DIR, 'sample_info.tsv'),
        mirna_loci = mirna_loci_input('unitas'),
        totals = rules.unitas_ncrna.output.totals,
        ncrna_features = rules.unitas_ncrna.output.features,
        ncrna_counts = rules.unitas_ncrna.output.counts,
        trf = rules.unitas_ncrna.output.trf,
        reference = rules.unitas_reference.output,
        low_complexity_matures = rules.unitas_low_complexity.output.matures,
        low_complexity_reads = rules.unitas_low_complexity.output.reads,
        lengths = rules.unitas_ncrna.output.lengths,
        **UNITAS_SPIKEINS
    output:
        join(QUANT_INTERIM, 'unitas', 'unitas.h5mu')
    params:
        script = src_gcf('scripts/smallrna_mudata.py'),
        # The object's contract revision, here for Snakemake's params trigger alone: changing it rebuilds an object
        # written under an earlier draft (the validator would reject it downstream), from the retained mirGFF3.
        contract_revision = smallrna_mudata_revision,
        mirna_loci = mirna_loci_args,
        **({'spikein_set_names': SPIKEIN_REF_SETS} if SPIKEIN_ACTIVE else {})
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_mudata.tsv')
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script:q} build --route unitas --gff {input.gff:q} --features {input.features:q} '
        '--hairpin-table {input.hairpins:q} --sample-info {input.sample_info:q} --totals {input.totals:q} --ncrna-features {input.ncrna_features:q} '
        '--ncrna-counts {input.ncrna_counts:q} --trf {input.trf:q} --reference {input.reference:q} {params.mirna_loci} '
        '--low-complexity-matures {input.low_complexity_matures:q} --low-complexity-reads {input.low_complexity_reads:q} '
        '--lengths {input.lengths:q} --output {output:q}' + \
        (spikein_writer_args(not SPIKEIN_NATIVE) if SPIKEIN_ACTIVE else '')

# The delivered tables (bfq/exprs), exported from the object so they cannot disagree with it (#549, #560, #555): miRNA
# counts per feature (the default rule), the feature table, and the isomiRs with their placement; the RNA classes, the
# ncRNA features with their counts and the misc ncRNA families; the tRNA reads per isoacceptor and the tRNA fragments.
# The reads UNITAS's low-complexity filter removed that fit a mature (#559). UNITAS's own tables
# (mir_counts.tsv, isomir_counts.tsv above) stay the route's raw output. With a miRBase dump also
# the matures' genome loci (#556); a MirGeneDB object has none. With spike-ins the reads per spike-in (#574). And a report
# log per sample for the report (#664), checked against the reads the trim route passed on (its reports).
UNITAS_EXPORT_LOCI = {'mirna_loci': join(QUANT_INTERIM, 'unitas', 'export', 'mirna_loci.tsv')} if UNITAS_MIRNA_DB == 'mirbase' else {}

rule unitas_export:
    input:
        mudata = rules.unitas_mudata.output,
        trim_reports = expand(trim_report_pattern(), sample=SAMPLES)
    output:
        mir_counts = join(QUANT_INTERIM, 'unitas', 'export', 'mir_counts.tsv'),
        mir_features = join(QUANT_INTERIM, 'unitas', 'export', 'mir_features.tsv'),
        isomir_counts = join(QUANT_INTERIM, 'unitas', 'export', 'isomir_counts.tsv'),
        isomir_anno = join(QUANT_INTERIM, 'unitas', 'export', 'isomir_counts_anno.tsv'),
        class_counts = join(QUANT_INTERIM, 'unitas', 'export', 'class_counts.tsv'),
        ncrna_counts = join(QUANT_INTERIM, 'unitas', 'export', 'ncrna_counts.tsv'),
        ncrna_features = join(QUANT_INTERIM, 'unitas', 'export', 'ncrna_features.tsv'),
        misc_rna_families = join(QUANT_INTERIM, 'unitas', 'export', 'misc_rna_families.tsv'),
        trf_counts = join(QUANT_INTERIM, 'unitas', 'export', 'trf_counts.tsv'),
        trf_fragment_counts = join(QUANT_INTERIM, 'unitas', 'export', 'trf_fragment_counts.tsv'),
        trf_fragment_absolute = join(QUANT_INTERIM, 'unitas', 'export', 'trf_fragment_absolute.tsv'),
        mirna_low_complexity = join(QUANT_INTERIM, 'unitas', 'export', 'mirna_low_complexity.tsv'),
        **UNITAS_EXPORT_LOCI,
        **({'spikein_counts': join(QUANT_INTERIM, 'unitas', 'export', 'spikein_counts.tsv')} if SPIKEIN_ACTIVE else {}),
        report_logs = expand(join(QUANT_INTERIM, 'unitas', 'export', 'multiqc', '{sample}.smallrna.json'), sample=SAMPLES)
    params:
        script = src_gcf('scripts/smallrna_mudata.py'),
        report_logs = join(QUANT_INTERIM, 'unitas', 'export', 'multiqc'),
        trim_route = config['filter']['trim']['quantifier'],
        samples = SAMPLES
    benchmark:
        join(QUANT_BENCHMARKS, 'unitas_export.tsv')
    container:
        'docker://' + config['docker']['scanpy']
    shell:
        'python {params.script:q} export {input.mudata:q} --mir-counts {output.mir_counts:q} --mir-features {output.mir_features:q} '
        '--isomir-counts {output.isomir_counts:q} --isomir-anno {output.isomir_anno:q} '
        '--class-counts {output.class_counts:q} --ncrna-counts {output.ncrna_counts:q} --ncrna-features {output.ncrna_features:q} '
        '--misc-rna-families {output.misc_rna_families:q} '
        '--trf-counts {output.trf_counts:q} --trf-fragment-counts {output.trf_fragment_counts:q} '
        '--trf-fragment-absolute {output.trf_fragment_absolute:q} --mirna-low-complexity {output.mirna_low_complexity:q}' + (' --mirna-loci {output.mirna_loci:q}' if UNITAS_EXPORT_LOCI else '') + \
        (' --spikein-counts {output.spikein_counts:q}' if SPIKEIN_ACTIVE else '') + \
        ' --report-logs {params.report_logs:q} --trim-route {params.trim_route} --trim-reports {input.trim_reports:q} '
        '--report-samples {params.samples:q}'

# The route's mirGFF3 as mirtop reads it (#549, scripts/unitas_mirtop.py), for a miRBase dump: miRBase Name and Parent
# (the hairpin of the release's sequence that holds the mature, by db.mirbase.release's GFF3), whole read counts on
# every miRNA of the read, and mirtop's UIDs; reads with bases other than ACGT and hairpin arms without a mature are
# left out and counted in its header. Delivered for mirtop and isomiRs (`mirtop export --format isomir`). Runs in the
# mirtop image (its make_id gives the UIDs).
if UNITAS_MIRNA_DB == 'mirbase':
    rule unitas_mirtop:
        input:
            gff = rules.unitas_mirgff3.output.gff,
            features = rules.unitas_mirgff3.output.features,
            db = rules.unitas_db.output.db,
            hairpins = rules.mirbase_hairpin_fasta.output.fasta,
            mirbase_gff = rules.mirbase_gff.output
        output:
            join(QUANT_INTERIM, 'unitas', 'unitas.mirtop.gff')
        params:
            script = src_gcf('scripts/unitas_mirtop.py'),
            organism = config['organism']
        container:
            'docker://' + config['docker']['mirtop']
        shell:
            'python {params.script:q} --gff {input.gff:q} --features {input.features:q} --dump {input.db:q} '
            '--organism {params.organism} --mirbase-hairpins {input.hairpins:q} --mirbase-gff {input.mirbase_gff:q} '
            '--output {output:q}'

rule unitas_all:
    input:
        rules.unitas_reference.output,
        rules.unitas_mirtable.output,
        rules.unitas_isomirtable.output,
        rules.unitas_modifications.output,
        rules.unitas_mudata.output,
        rules.unitas_mirtop.output if UNITAS_MIRNA_DB == 'mirbase' else []

