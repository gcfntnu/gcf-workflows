#-*- mode:snakemake -*-

# Rat small RNA runs on one Ensembl release, 113 (mRatBN7.2): the assembly smallrna's rat references are built for (#587,
# #588). db.ensembl.release is one value for every organism and workflow (116 in main.config), so a rat project sets it
# in its own configuration; checked before any reference is planned.
SMALLRNA_RAT_ENSEMBL_RELEASE = '113'
if config.get('organism') == 'rattus_norvegicus' and str(config['db']['ensembl'].get('release')) != SMALLRNA_RAT_ENSEMBL_RELEASE:
    raise ValueError(
        "smallrna supports rat (rattus_norvegicus) on Ensembl {0} (mRatBN7.2) only, got db.ensembl.release {1!r}: smallrna's rat "
        "references (UNITAS dump, GtRNAdb rn7) are built for that assembly; Ensembl 114 and later is GRCr8, which has no GtRNAdb "
        "tRNA set, and 104 and earlier is Rnor_6.0. Set db.ensembl.release: '{0}' in the project's config.yaml.".format(
            SMALLRNA_RAT_ENSEMBL_RELEASE, str(config['db']['ensembl'].get('release'))))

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
include:
    join(GCFDB_DIR, 'mirbase_names.db')
include:
    join(GCFDB_DIR, 'mirbase_collections.db')
