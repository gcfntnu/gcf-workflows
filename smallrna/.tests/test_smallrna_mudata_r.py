"""R reads each modality of the smallrna MuData object as mudata does (#604; docs/analysis-architecture.md,
Validation): the shared R reader common/scripts/read_h5mu.R on an object from the real writer, against mudata's
reader. Per modality: identities and order, every obs and var value with its type and missing values, X and the
layers, fractional values included. The file-level obs and uns are outside a modality and not compared.
Runs with MUDATA_RSCRIPT, an Rscript with anndataR, rhdf5 and jsonlite (the `r-analysis` image of docker.config,
which CI uses), and needs mudata then; skipped without MUDATA_RSCRIPT."""
import json
import os
from pathlib import Path
import subprocess

import pytest

RSCRIPT = os.environ.get('MUDATA_RSCRIPT')
if not RSCRIPT:
    pytest.skip('MUDATA_RSCRIPT: an Rscript with anndataR, rhdf5 and jsonlite (the r-analysis image)', allow_module_level=True)
# with a runner given, a missing mudata is an error, not a skip
import mudata  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from test_smallrna_mudata import WRITTEN, add_written_columns, build_cli, inputs  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
READER = ROOT / 'common/scripts/read_h5mu.R'
DUMP = Path(__file__).resolve().parent / 'dump_h5mu.R'

# R's classes for the values of a pandas column: text (str, categorical) is character or factor, numbers are numbers
R_CLASSES = {'text': {'character', 'factor'}, 'number': {'integer', 'numeric'}, 'logical': {'logical'}}


@pytest.fixture(scope='module')
def read(tmp_path_factory):
    """The object as mudata reads it and as the R reader reads it."""
    base = tmp_path_factory.mktemp('route')
    files = inputs(base)
    add_written_columns(files['sample_info'])
    result = build_cli(files, base / 'unitas.h5mu')
    assert result.returncode == 0, result.stderr
    result = subprocess.run([RSCRIPT, str(DUMP), str(READER), str(base / 'unitas.h5mu'), str(base / 'r.json')],
                            capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr
    return mudata.read_h5mu(base / 'unitas.h5mu'), json.loads((base / 'r.json').read_text())


def kind(dtype):
    if pd.api.types.is_bool_dtype(dtype):
        return 'logical'
    return 'number' if pd.api.types.is_numeric_dtype(dtype) else 'text'


def as_written(series):
    """A column's values as Python objects, a missing value as None (JSON's null)."""
    return [None if pd.isna(v) else v.item() if hasattr(v, 'item') else v for v in series.astype(object)]


def dense(matrix):
    return np.asarray(matrix.toarray() if sp.issparse(matrix) else matrix, dtype=float)


def test_r_reads_each_modality_in_order_with_its_identities(read):
    mdata, r = read
    assert list(r) == list(mdata.mod) == ['mirna', 'isomir']
    for name, mod in mdata.mod.items():
        assert r[name]['obs_names'] == list(mod.obs_names)
        assert r[name]['var_names'] == list(mod.var_names)


@pytest.mark.parametrize('frame', ['obs', 'var'])
def test_r_reads_every_column_with_its_type_and_missing_values(read, frame):
    mdata, r = read
    for name, mod in mdata.mod.items():
        table = getattr(mod, frame)
        assert list(r[name][frame]) == list(table.columns), (name, frame)
        for column in table.columns:
            got = r[name][frame][column]
            assert got['class'] in R_CLASSES[kind(table[column].dtype)], (name, frame, column, got['class'])
            expected = as_written(table[column])
            if kind(table[column].dtype) == 'number':
                assert [v is None for v in got['values']] == [v is None for v in expected], (name, frame, column)
                expected, got = [v for v in expected if v is not None], {'values': [v for v in got['values'] if v is not None]}
                expected = pytest.approx(expected, rel=1e-12)
            assert got['values'] == expected, (name, frame, column)
    # the sheet's text that a reader could type comes back as written, a gap as an empty value rather than a missing one
    for name in mdata.mod:
        for column, values in WRITTEN.items():
            assert r[name]['obs'][column]['values'] == values, (name, column)
    # the test covers missing values in a numeric column (the isomiRs' offsets)
    assert any(v is None for v in r['isomir']['var']['iso_5p']['values'])


def same_matrix(got, matrix, where):
    """R keeps the storage (a sparse matrix stays sparse, so a large isomiR matrix is not densified) and holds doubles."""
    assert got['sparse'] == sp.issparse(matrix) and got['type'] == 'double', (where, got['sparse'], got['type'])
    np.testing.assert_allclose(np.array(got['values'], dtype=float), dense(matrix), rtol=1e-12, atol=0, err_msg=str(where))


def test_r_reads_x_and_the_layers(read):
    mdata, r = read
    for name, mod in mdata.mod.items():
        same_matrix(r[name]['X'], mod.X, (name, 'X'))
        layers = [k for k in mod.layers.keys() if k is not None]
        assert sorted(r[name]['layers'] or {}) == sorted(layers), name
        for layer in layers:
            same_matrix(r[name]['layers'][layer], mod.layers[layer], (name, layer))
    # the object has both storages: dense miRNA X, sparse isomiR X
    assert not sp.issparse(mdata.mod['mirna'].X) and sp.issparse(mdata.mod['isomir'].X)
    # fractional counts (shares of reads that map to several miRNAs) are among the values compared
    assert not np.all(dense(mdata.mod['mirna'].X) == np.round(dense(mdata.mod['mirna'].X)))
    assert not np.all(dense(mdata.mod['isomir'].X) == np.round(dense(mdata.mod['isomir'].X)))
