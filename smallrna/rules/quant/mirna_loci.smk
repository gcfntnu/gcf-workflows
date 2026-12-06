#-*- mode:snakemake -*-
# The genome loci of a route's mature miRNAs (#556), for its object (mod['mirna'].uns['mirna_loci']): mirna_loci.py on
# the route's feature and hairpin tables, miRBase's annotation on the genome and the genome's Ensembl GTF. The annotation
# is miRBase's corrected GFF3 (mirbase.db) for human and mouse, whose genome it is on, and the placement by sequence
# (mirbase_genome.db, #587) for rat. Only from a miRBase reference: MirGeneDB's GFF3s for mouse and rat are on earlier
# assemblies, so a MirGeneDB object has no loci yet.
import os
import shlex

MIRNA_LOCI = join(QUANT_INTERIM, '{route}', 'mirna_loci.tsv')
MIRNA_LOCI_GTF = join(REF_DIR, 'anno', 'genes.gtf')
# The genome and the gene annotation the object records with the table: the Ensembl release when the workflow chose that
# release's reference folder itself, else the GTF's path. A folder named by ref_dir or GCF_REFDIR (gcfdb/reference_db.db)
# can hold another release's GTF, also at that release's path (#642 review).
MIRNA_LOCI_ENSEMBL = (not (config.get('ref_dir') or os.environ.get('GCF_REFDIR')) and
                      os.path.normpath(REF_DIR) == os.path.normpath(join(EXT_DIR, 'ensembl', 'release-{}'.format(ENS_RELEASE), ORG, ENS_ASSEMBLY)))
MIRNA_LOCI_GENOME = (ENS_ASSEMBLY, 'Ensembl {}'.format(ENS_RELEASE) if MIRNA_LOCI_ENSEMBL else MIRNA_LOCI_GTF)


def mirna_loci_input(route):
    """A route's loci table for its object: none from a MirGeneDB reference (UNITAS's db.unitas.mirna_db)."""
    return MIRNA_LOCI.format(route=route) if route == 'biocore' or UNITAS_MIRNA_DB == 'mirbase' else []


def mirna_loci_args(wildcards, input):
    """The builder's options for the object rule's loci table (input.mirna_loci), with the genome it is on."""
    if not input.mirna_loci:
        return ''
    return '--mirna-loci {} --genome-assembly {} --gene-annotation {}'.format(*map(shlex.quote, (input.mirna_loci, *MIRNA_LOCI_GENOME)))


def mirna_loci_inputs(wildcards):
    tables = {'unitas': rules.unitas_mirgff3.output, 'biocore': rules.biocore_mirgff3.output}[wildcards.route]
    return {'features': tables.features, 'hairpins': tables.hairpins, 'gtf': MIRNA_LOCI_GTF,
            'gff': rules.mirbase_genome_gff.output.gff if ORG == 'rattus_norvegicus' else MIRBASE_GFF}


rule mirna_loci:
    input:
        unpack(mirna_loci_inputs)
    output:
        MIRNA_LOCI
    params:
        script = src_gcf('scripts/mirna_loci.py'),
        assembly = MIRNA_LOCI_GENOME[0]
    benchmark:
        join(QUANT_BENCHMARKS, 'mirna_loci_{route}.tsv')
    wildcard_constraints:
        route = 'unitas|biocore'
    container:
        'docker://' + config['docker']['default']
    shell:
        'python {params.script:q} --features {input.features:q} --hairpin-table {input.hairpins:q} --gff {input.gff:q} '
        '--gtf {input.gtf:q} --assembly {params.assembly:q} --output {output:q}'
