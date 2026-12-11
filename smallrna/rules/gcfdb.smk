#-*- mode:snakemake -*-

include:
    join(GCFDB_DIR, 'reference_db.db')
include:
    join(GCFDB_DIR, 'spikein.db')
include:
    join(GCFDB_DIR, 'smallrna_calibrators.db')
include:
    join(GCFDB_DIR, 'contaminants.db')
include:
    join(GCFDB_DIR, 'rrna.db')
# unitas.db checks the organism; keep it before the other organism-specific references.
include:
    join(GCFDB_DIR, 'unitas.db')
include:
    join(GCFDB_DIR, 'mirbase.db')
# miRBase's confidence classes of the hairpins (#694), for the objects' uns['hairpins']
include:
    join(GCFDB_DIR, 'mirbase_confidence.db')
# Rat only: miRBase placed by sequence on the genome (#587), for the matures' genome loci (#556) and the extended features.
include:
    join(GCFDB_DIR, 'mirbase_genome.db')
# GtRNAdb tRNA genes on the genome (#585), for the extended genome; built for quant.method: biocore.
include:
    join(GCFDB_DIR, 'gtrnadb.db')
# The 45S rDNA unit and the genome's copies of it (#585), for the extended genome and its features; built for quant.method: biocore.
include:
    join(GCFDB_DIR, 'rdna_genome.db')
# The genome extended with the 45S unit and mature tRNAs, rDNA copies masked (#585); built for quant.method: biocore.
include:
    join(GCFDB_DIR, 'extended_genome.db')
# featureCounts' annotation of the extended genome: its genes and miRBase's arms (#620); built for quant.method: biocore.
include:
    join(GCFDB_DIR, 'extended_features.db')
include:
    join(GCFDB_DIR, 'mirbase_names.db')
include:
    join(GCFDB_DIR, 'mirbase_collections.db')
include:
    join(GCFDB_DIR, 'transmir.db')
include:
    join(GCFDB_DIR, 'mirpathdb.db')
