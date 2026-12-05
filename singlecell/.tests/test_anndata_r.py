"""R reads single-cell's filtered AnnData as anndata does (#604; docs/analysis-architecture.md, Validation):
anndataR's read_h5ad on an object from the real converter (convert_scanpy.py with the arguments scanpy_aggr_filtered
gives it for Cell Ranger with CellBender: per-library matrices and a CellBender count layer), with the comparison of
common/.tests/anndata_r.py. The object has two synthetic 10x libraries 001 and 1, sample and library tables with
values a reader could type, a gene table like the reference's anno/genes.tsv, and a QC sidecar with workflow results:
integers, floats with NaN, a nullable integer with NA, booleans and categories.
Runs with ANNDATA_RSCRIPT, an Rscript with anndataR, rhdf5 and jsonlite (the `r-analysis` image of docker.config,
which CI uses); skipped without it."""
import os
from pathlib import Path
import subprocess
import sys

import pytest

if not os.environ.get('ANNDATA_RSCRIPT'):
    pytest.skip('ANNDATA_RSCRIPT: an Rscript with anndataR, rhdf5 and jsonlite (the r-analysis image)', allow_module_level=True)
# with a runner given, a missing Python package is an error, not a skip
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'common/.tests'))
import anndata_r  # noqa: E402
import anndata  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.io import mmwrite  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import yaml  # noqa: E402

from test_metadata import SCRIPTS, config, write_10x_library  # noqa: E402

# sheet values a reader could type: numbers, a missing-value word and a gap; per sample, and per library
WRITTEN = {'batch': ['010', '1.50'], 'note': ['NA', '']}
LIBRARIES = {'lane': ['01', '2'], 'lot': ['1.0', 'NA']}
# workflow results per cell, as the converter types them: integers, floats with a gap (NaN), true/false with a gap
# (a nullable integer with NA), True/False (a boolean), categories
QC = ('barcode\tn_genes\tqc_count\tmt_fraction\tdoublet_call\tincluded\tautoflag\n'
      'AAAC-1\t3\t5\t0.25\tsinglet\tTrue\ttrue\n'
      'AAAG-1\t2\t\t\tdoublet\tFalse\t\n'
      'AAAC-2\t3\t7\t0.125\tsinglet\tTrue\tfalse\n'
      'AAAG-2\t1\t2\t0.5\tsinglet\tTrue\ttrue\n')
# feature info as gtf2tsv.py writes it: chromosome names that look like numbers, a missing gene name and GC content
GENES = ('gene_id\tseqname\tstart\tend\tstrand\tgene_version\tgene_name\tgene_biotype\tgc_content\n'
         'g1\t1\t100\t900\t+\t3\tGeneA\tprotein_coding\t0.41\n'
         'g2\t10\t2000\t2500\t-\t1\tGeneB\tlncRNA\t\n'
         'g3\tMT\t50\t400\t+\t2\t\tMt_protein_coding\t0.375\n')
# CellBender's counts per library (genes by cells, at most the raw counts of write_10x_library)
CELLBENDER = [[1, 0], [1, 2], [0, 1]]


def write_cellbender(directory, barcodes):
    """CellBender's filtered matrix for one library, where the converter looks for it."""
    directory.mkdir(parents=True)
    mmwrite(directory / 'matrix.mtx', sp.csr_matrix(CELLBENDER))
    (directory / 'barcodes.tsv').write_text('\n'.join(barcodes) + '\n')
    (directory / 'genes.tsv').write_text('g1\tGeneA\ng2\tGeneB\ng3\tGeneC\n')


@pytest.fixture(scope='module')
def read(tmp_path_factory):
    """The filtered object as anndata reads it and as anndataR reads it."""
    base = tmp_path_factory.mktemp('filtered')
    source = config()
    source['libprepkit'] = '10x Test'
    del source['wells']
    for i, sample_id in enumerate(['001', '1']):
        source['samples'][sample_id].update({column: values[i] for column, values in WRITTEN.items()})
    source['libraries'] = {library_id: {column: values[i] for column, values in LIBRARIES.items()} for i, library_id in enumerate(['001', '1'])}
    (base / 'config.yaml').write_text(yaml.safe_dump(source))
    sample, library = base / 'sample_info.tsv', base / 'library_info.tsv'
    subprocess.run([sys.executable, str(SCRIPTS / 'create_metadata_tables.py'), '--configfile', str(base / 'config.yaml'),
                    '--sample-info', str(sample), '--library-info', str(library)], check=True)
    matrices, rows = [], ['barcode\tsource_barcode\tlibrary_id\tSample_ID']
    for index, library_id in enumerate(['001', '1'], start=1):
        matrices.append(str(write_10x_library(base / library_id / 'outs' / 'filtered_feature_bc_matrix', ['AAAC-1', 'AAAG-1'])))
        write_cellbender(base / library_id / 'cellbender' / 'filtered' / 'matrix', ['AAAC-1', 'AAAG-1'])
        rows += [f'{core}-{index}\t{core}-1\t{library_id}\t{library_id}' for core in ('AAAC', 'AAAG')]
    (base / 'barcode_info.tsv').write_text('\n'.join(rows) + '\n')
    (base / 'qc.tsv').write_text(QC)
    (base / 'genes.tsv').write_text(GENES)
    # SCANPY_AGGR_SHELL's arguments for Cell Ranger with CellBender (singlecell/rules/quant.smk), without velocity
    result = subprocess.run([sys.executable, str(SCRIPTS / 'convert_scanpy.py'), *matrices, '-f', 'cellranger', '--barcode-rename', 'skip',
        '--feature-info', str(base / 'genes.tsv'), '--barcode-info', str(base / 'barcode_info.tsv'), str(base / 'qc.tsv'),
        '--sample-info', str(sample), '--library-info', str(library), '--attach-cellbender-layer', '--canonical-filtered',
        '-o', str(base / 'filtered.h5ad'), '-F', 'anndata', '-v'], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    return anndata.read_h5ad(base / 'filtered.h5ad'), anndata_r.read_in_r(base / 'filtered.h5ad', base / 'r.json')['h5ad']


def test_r_reads_the_filtered_object_as_anndata_does(read):
    adata, r = read
    anndata_r.assert_conforms(adata, r, 'filtered')
    # the comparison covers the whole object: a slot the converter starts to write needs comparing too
    assert adata.raw is None and not (adata.obsm or adata.varm or adata.obsp or adata.varp or adata.uns), 'slots outside obs, var, X and layers'


def test_the_object_has_the_values_a_reader_could_get_wrong(read):
    """The comparison above covers what it should: identities and sheet text as written, gaps of each kind, booleans,
    integer sparse counts and a populated count layer."""
    adata, r = read
    obs = r['obs']
    assert obs['Sample_ID']['values'] == obs['library_id']['values'] == ['001', '001', '1', '1']
    for column, values in {**WRITTEN, **LIBRARIES}.items():
        assert obs[column]['values'] == [values[0], values[0], values[1], values[1]], column
    assert adata.obs['qc_count'].dtype == 'float64' and obs['qc_count']['values'][1] is None and obs['mt_fraction']['values'][1] is None
    assert isinstance(adata.obs['autoflag'].dtype, pd.Int64Dtype) and obs['autoflag']['values'] == [1, None, 0, 1]
    assert pd.api.types.is_bool_dtype(adata.obs['included'].dtype) and obs['included']['class'] == 'logical'
    assert pd.api.types.is_bool_dtype(adata.var['mt'].dtype) and r['var']['mt']['class'] == 'logical'
    assert r['var']['seqname']['values'] == ['1', '10', 'MT'] and r['var']['gc_content']['values'][1] is None
    assert sp.issparse(adata.X) and adata.X.dtype.kind == 'i'
    # anndata 0.13 lists X as the layer None
    assert [k for k in adata.layers.keys() if k is not None] == ['cellbender'] and sp.issparse(adata.layers['cellbender'])
    assert r['layers']['cellbender']['sparse'] and r['layers']['cellbender']['values'] == np.vstack([np.array(CELLBENDER).T] * 2).tolist()
