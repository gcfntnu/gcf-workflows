#-*- mode: snakemake -*-
"""
This is a part of the pipeline utilities at Genomics Core Facility (GCF),  Trondheim

small-rna
============================
small-rna Analysis Pipeline.
"""
include:
    '../utils.py'

extra_conf_fn = src_gcf('smallrna.config')
if os.path.exists(extra_conf_fn):
    with open(extra_conf_fn) as fh:
        c  = yaml.load(fh, Loader=Loader) or {}
        update_config2(config, c)

# NEXTflex blockers used in library preparation (#361): metadata for the report header, no processing change
SMALLRNA_BLOCKERS = ('tRNA/YRNA', 'blood miRNA', 'custom')
_blockers = config.get('blockers', [])
if not isinstance(_blockers, list) or len(set(_blockers)) != len(_blockers) or not set(_blockers) <= set(SMALLRNA_BLOCKERS):
    raise ValueError('blockers: a list of distinct values from {}, got {!r}'.format(', '.join(SMALLRNA_BLOCKERS), _blockers))
if _blockers and 'blockers' not in kit_conf:
    raise ValueError('blockers: {!r} lists no blockers (NEXTflex v4 has them); got {!r}'.format(config['libprepkit'], _blockers))

# Rat small RNA runs on one Ensembl release, 113 (mRatBN7.2): the assembly smallrna's rat references are built for (#587,
# #588). db.ensembl.release is one value for every organism and workflow (116 in main.config), so a rat project sets it
# in its own configuration; checked before the shared Ensembl rules (common.smk) resolve the release or plan a reference.
SMALLRNA_RAT_ENSEMBL_RELEASE = '113'
_ensembl_release = config.get('db', {}).get('ensembl', {}).get('release')
if config.get('organism') == 'rattus_norvegicus' and str(_ensembl_release) != SMALLRNA_RAT_ENSEMBL_RELEASE:
    raise ValueError(
        "smallrna supports rat (rattus_norvegicus) on Ensembl {0} (mRatBN7.2) only, got db.ensembl.release {1!r}: smallrna's rat "
        "references (UNITAS dump, GtRNAdb rn7) are built for that assembly; Ensembl 114 and later is GRCr8, which has no GtRNAdb "
        "tRNA set, and 104 and earlier is Rnor_6.0. Set db.ensembl.release: '{0}' in the project's config.yaml.".format(
            SMALLRNA_RAT_ENSEMBL_RELEASE, _ensembl_release))

if not 'SAMPLES' in locals():
    SAMPLES = [str(name) for name in config.get('samples', {}).keys()]

include:
    '../common.smk'
include:
    'rules/gcfdb.smk'
include:
    'rules/filter.smk'
include:
    'rules/align.smk'
include:
    'rules/quant.smk'
include:
    'rules/qc.smk'
include:
    'rules/bfq.smk'
include:
    '../postprocess.smk'
