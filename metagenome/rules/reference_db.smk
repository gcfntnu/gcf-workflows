# -*- mode:snakemake -*-

provider = config['db']['reference_db']
if provider not in ('langmead', 'ncbi_16s'):
    raise ValueError(f"Unsupported metagenome db.reference_db: {provider!r}")
DB_CONF = config['db'][provider]


if config.get('ref_dir'):
    include: join(GCFDB_DIR, 'bracken_read_lengths.smk')
    REF_DIR = config['ref_dir']
    KRAKEN_INDEX = [join(REF_DIR, name) for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d')]
    BRACKEN_N_MERS = bracken_read_lengths(provider, DB_CONF['assembly'])
elif provider == 'langmead':
    include: join(GCFDB_DIR, 'langmead.db')
    REF_DIR = dirname(rules.langmead_kraken_prebuild.output.hash)
    KRAKEN_INDEX = rules.langmead_shmem.output
    BRACKEN_N_MERS = LM_BRACKEN_N_MERS
else:
    include: join(GCFDB_DIR, 'ncbi_16s.db')
    REF_DIR = dirname(rules.ncbi_16s_kraken_build.output.hash)
    KRAKEN_INDEX = rules.ncbi_16s_shmem.output
    BRACKEN_N_MERS = NCBI_BRACKEN_N_MERS
