#-*- mode:snakemake -*-
"""Spike-in counts per spike-in with bowtie (#336).

The configured spike-in sets (`filter.spikein.ref`, quant/spikein.smk) are combined into one bowtie reference per
project. Each sample's filtered reads are matched exactly over their whole length, forward strand only
(`-v 0 --norc`), so a read counts for a spike-in only when it is an exact piece of it. A read matching more than one
spike-in counts as `__ambiguous`. The same reads are also counted by length (#666), for the spike-in row of
the object's read lengths. bowtie reports every alignment (`-a`): `-k` caps alignment positions, not distinct
spike-ins, so a read matching one spike-in twice and another once would be counted for the first. Every sample gets a
table with every spike-in, zeros included, and the project a matrix of them. A sample without reads after trimming has no
hits and no reads: bowtie stops on an empty file (#637). With the biocore 2.0 route, or UNITAS with bowtie, the matrix is
the route's spikein modality, exported and delivered as `exprs/spikein_counts.tsv` (#574).

It runs whenever spike-in sets are listed (filter.spikein.ref), with either filter.spikein.quantifier, as the
prefilter for every step that does not estimate spike-ins (miRTrace, STAR, FastQC, ...): they read the reads
that matched no spike-in (bowtie's `--un`). With bowtie, UNITAS reads those reads too and estimates no spike-ins; with
native, they read the reads with the spike-ins and estimate them themselves (quant/spikein.smk, filter/cliptrim.smk).
"""

rule spikein_project_fasta:
    """A project's own spike-in FASTA (filter.spikein.ref) in DNA letters, the copy every route uses."""
    input:
        lambda wildcards: SPIKEIN_CUSTOM[wildcards.name]
    output:
        join(FILTER_INTERIM, 'spikein', 'sets', '{name}.fa')
    params:
        script = src_gcf('scripts/spikein_bowtie.py')
    wildcard_constraints:
        name = r'custom\d+'
    shell:
        'python {params.script:q} dna {input:q} > {output:q}'


if SPIKEIN_ACTIVE:
    SPIKEIN_BOWTIE = join(FILTER_INTERIM, 'spikein')
    SPIKEIN_INDEX_SUFFIXES = ('1.ebwt', '2.ebwt', '3.ebwt', '4.ebwt', 'rev.1.ebwt', 'rev.2.ebwt')

    rule spikein_bowtie_fasta:
        input:
            spikein_fasta()
        output:
            join(SPIKEIN_BOWTIE, 'spikein.fa')
        params:
            script = src_gcf('scripts/spikein_bowtie.py'),
            # the sets' order decides the records' and so the count tables' order; Snakemake compares input files as a
            # set, so reordering filter.spikein.ref would keep the old order (#647 review)
            order = SPIKEIN_REF_SETS
        shell:
            'python {params.script:q} fasta {input:q} > {output:q}'

    rule spikein_bowtie_index:
        input:
            rules.spikein_bowtie_fasta.output
        output:
            [join(SPIKEIN_BOWTIE, 'index', 'spikein.' + suffix) for suffix in SPIKEIN_INDEX_SUFFIXES]
        params:
            index = join(SPIKEIN_BOWTIE, 'index', 'spikein')
        log:
            join(SPIKEIN_BOWTIE, 'index', 'bowtie-build.log')
        container:
            'docker://' + config['docker']['bowtie_samtools']
        shell:
            'bowtie-build {input:q} {params.index:q} > {log:q} 2>&1'

    rule spikein_bowtie:
        input:
            R1 = trimmed_fastq_pattern(),
            index = rules.spikein_bowtie_index.output
        output:
            R1 = temp(join(SPIKEIN_BOWTIE, 'bowtie', '{sample}_R1.fastq')),
            hits = temp(join(SPIKEIN_BOWTIE, 'bowtie', '{sample}.hits'))
        params:
            index = join(SPIKEIN_BOWTIE, 'index', 'spikein'),
            args = '-q -v 0 --norc -a'
        threads:
            4
        log:
            join(SPIKEIN_BOWTIE, 'bowtie', '{sample}.log')
        wildcard_constraints:
            sample = r'[^/]+'
        container:
            'docker://' + config['docker']['bowtie_samtools']
        shell:
            'if [ -s {input.R1:q} ]; then bowtie {params.args} -p {threads} --un {output.R1:q} {params.index:q} {input.R1:q} '
            '> {output.hits:q} 2> {log:q} && touch {output.R1:q}; '
            'else : > {output.R1:q}; : > {output.hits:q}; printf "no reads: bowtie not run\\n# reads processed: 0\\n" > {log:q}; fi'

    rule spikein_bowtie_counts:
        input:
            fasta = rules.spikein_bowtie_fasta.output,
            hits = rules.spikein_bowtie.output.hits,
            log = join(SPIKEIN_BOWTIE, 'bowtie', '{sample}.log')  # the counts must add up to its aligned reads
        output:
            counts = join(SPIKEIN_BOWTIE, 'bowtie', '{sample}.tsv'),
            # the same reads by length (#666), from the hits while they exist: they are temporary, and no other file
            # keeps the spike-in reads
            lengths = join(SPIKEIN_BOWTIE, 'lengths', '{sample}.tsv')
        params:
            script = src_gcf('scripts/spikein_bowtie.py')
        wildcard_constraints:
            sample = r'[^/]+'
        shell:
            'python {params.script:q} counts --fasta {input.fasta:q} --hits {input.hits:q} --log {input.log:q} '
            '--lengths {output.lengths:q} > {output.counts:q}'

    rule spikein_bowtie_matrix:
        input:
            expand(join(SPIKEIN_BOWTIE, 'bowtie', '{sample}.tsv'), sample=SAMPLES)
        output:
            join(SPIKEIN_BOWTIE, 'spikein_counts.tsv')
        params:
            script = src_gcf('scripts/spikein_bowtie.py')
        shell:
            'python {params.script:q} matrix {input:q} > {output:q}'

    rule spikein_bowtie_lengths:
        """The filter's spike-in reads by length for every sample (#666): the spike-in row's lengths when the spike-ins
        were counted before the route."""
        input:
            expand(rules.spikein_bowtie_counts.output.lengths, sample=SAMPLES)
        output:
            join(SPIKEIN_BOWTIE, 'spikein_lengths.tsv')
        params:
            script = src_gcf('scripts/spikein_bowtie.py')
        shell:
            'python {params.script:q} lengths {input:q} > {output:q}'
