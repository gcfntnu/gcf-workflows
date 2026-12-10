"""R reads an AnnData or MuData object as Python does (#604; docs/analysis-architecture.md, Validation): what
dump_anndata.R reports from R, compared with the Python reader's object. Identities and order, every obs and var
column with its type and missing values, X and the layers with their storage and values, the tables and records in uns
(and an .h5mu's file-level records). Used by
smallrna/.tests/test_smallrna_mudata_r.py and singlecell/.tests/test_anndata_r.py, which run with ANNDATA_RSCRIPT, an
Rscript with anndataR, rhdf5 and jsonlite (the `r-analysis` image of docker.config, as CI runs them)."""
from collections.abc import Mapping
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
READER = ROOT / 'common/scripts/read_h5mu.R'
DUMP = Path(__file__).resolve().parent / 'dump_anndata.R'
RSCRIPT = os.environ.get('ANNDATA_RSCRIPT')  # the test modules skip without it, before importing this module

# R's classes for the values of a pandas column: text (str, categorical) is character or factor, numbers are numbers
R_CLASSES = {'text': {'character', 'factor'}, 'number': {'integer', 'numeric'}, 'logical': {'logical'}}
# R's class for a value in a record of uns, which anndataR reads with its type: R has no scalars, so a scalar is a vector
# of length one there, the one difference the record comparison accepts
R_RECORD_CLASSES = {str: 'character', int: 'integer', float: 'numeric', bool: 'logical'}


def read_in_r(path, output):
    """What R reads from the file: per object (`h5ad` for an .h5ad, the modality names for an .h5mu)."""
    result = subprocess.run([RSCRIPT, str(DUMP), str(READER), str(path), str(output)], capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr
    return json.loads(Path(output).read_text())


def kind(dtype):
    if pd.api.types.is_bool_dtype(dtype):
        return 'logical'
    return 'number' if pd.api.types.is_numeric_dtype(dtype) else 'text'


def as_written(series):
    """A column's values as Python objects, a missing value (None, NA, NaN) as None, JSON's null."""
    return [None if pd.isna(v) else v.item() if hasattr(v, 'item') else v for v in series.astype(object)]


def dense(matrix):
    return np.asarray(matrix.toarray() if sp.issparse(matrix) else matrix, dtype=float)


def assert_same_identities(adata, got, where):
    assert got['obs_names'] == list(adata.obs_names), where
    assert got['var_names'] == list(adata.var_names), where


def assert_same_columns(table, got, where):
    """Every column, in order, with an R class of its kind, its missing values in place and its values (numbers to
    double precision, text exactly)."""
    assert list(got) == list(table.columns), where
    for column in table.columns:
        values, expected = got[column]['values'], as_written(table[column])
        assert got[column]['class'] in R_CLASSES[kind(table[column].dtype)], (where, column, got[column]['class'])
        assert [v is None for v in values] == [v is None for v in expected], (where, column, 'missing values')
        if kind(table[column].dtype) == 'number':
            assert [v for v in values if v is not None] == pytest.approx([v for v in expected if v is not None], rel=1e-12), (where, column)
        else:
            assert values == expected, (where, column)


def assert_same_matrix(got, matrix, where):
    """R keeps the storage (a sparse matrix stays sparse, so a large one is not densified), holds doubles (as the
    Matrix package does, integer counts included), and the values agree."""
    assert got['sparse'] == sp.issparse(matrix) and got['type'] == 'double', (where, got['sparse'], got['type'])
    np.testing.assert_allclose(np.array(got['values'], dtype=float), dense(matrix), rtol=1e-12, atol=0, err_msg=str(where))


def assert_same_record(value, got, where):
    """A record of uns as R reads it: a mapping as a plain list, its names in order and each item the same; a value with
    its type's R class (R_RECORD_CLASSES), as a vector of length one, equal to it: text exactly, a number to double
    precision with no absolute tolerance (jsonlite writes 15 significant digits, so 0.1 + 0.2 arrives as 0.3). Any other
    value has no comparison yet and fails."""
    if isinstance(value, Mapping):
        assert got['class'] == 'list', (where, got['class'])
        items = got['items'] or {}  # jsonlite writes an empty list as []
        assert list(items) == list(value), (where, list(items))
        for name in value:
            assert_same_record(value[name], items[name], (where, name))
        return
    value = value.item() if isinstance(value, np.generic) else value
    assert type(value) in R_RECORD_CLASSES, (where, 'no R comparison for a {}'.format(type(value).__name__))
    assert got['class'] == R_RECORD_CLASSES[type(value)] and len(got['values']) == 1, (where, got['class'], got['values'])
    assert got['values'][0] == (pytest.approx(value, rel=1e-12, abs=0) if type(value) is float else value), (where, got['values'])


def assert_same_uns(uns, got, where, tables=()):
    """uns as R reads it (`got`'s uns_tables and uns_records): the same tables on both sides, the named ones, each with
    its columns (assert_same_columns), and every other entry, on both sides the same, as a record (assert_same_record)."""
    python_tables = [name for name, value in uns.items() if isinstance(value, pd.DataFrame)]
    r_tables = list(got.get('uns_tables') or {})  # jsonlite writes an empty list as []
    assert sorted(python_tables) == sorted(r_tables) == sorted(tables), (where, 'uns tables', python_tables, r_tables)
    for name in tables:
        assert_same_columns(uns[name], got['uns_tables'][name], (where, 'uns', name))
    records = {name: value for name, value in uns.items() if name not in python_tables}
    assert list(got.get('uns_records') or {}) == list(records), (where, 'uns records', list(got.get('uns_records') or {}))
    for name, value in records.items():
        assert_same_record(value, got['uns_records'][name], (where, 'uns', name))


def assert_conforms(adata, got, where, uns_tables=()):
    """The R reading of one AnnData (an .h5ad, or one modality) agrees with Python's; also its uns (assert_same_uns),
    whose tables must be `uns_tables`."""
    assert_same_identities(adata, got, where)
    assert_same_columns(adata.obs, got['obs'], (where, 'obs'))
    assert_same_columns(adata.var, got['var'], (where, 'var'))
    assert_same_matrix(got['X'], adata.X, (where, 'X'))
    layers = [k for k in adata.layers.keys() if k is not None]
    assert sorted(got['layers'] or {}) == sorted(layers), where
    for layer in layers:
        assert_same_matrix(got['layers'][layer], adata.layers[layer], (where, layer))
    assert_same_uns(adata.uns, got, where, uns_tables)
