"""R reads each modality of the smallrna MuData object as mudata does (#604; docs/analysis-architecture.md,
Validation): the shared R reader common/scripts/read_h5mu.R on an object from the real writer, against mudata's
reader, with the comparison of common/.tests/anndata_r.py. Per modality: identities and order, every obs and var
value with its type and missing values, X and the layers with their storage, fractional values included, and the
isomiR loci table in the isomir modality's uns and the hairpin table in the mirna modality's. The file-level obs and
uns are outside a modality and not compared.
Runs with ANNDATA_RSCRIPT, an Rscript with anndataR, rhdf5 and jsonlite (the `r-analysis` image of docker.config,
which CI uses), and needs mudata then; skipped without ANNDATA_RSCRIPT."""
import os
from pathlib import Path
import sys

import pytest

if not os.environ.get('ANNDATA_RSCRIPT'):
    pytest.skip('ANNDATA_RSCRIPT: an Rscript with anndataR, rhdf5 and jsonlite (the r-analysis image)', allow_module_level=True)
# with a runner given, a missing Python package (mudata) is an error, not a skip
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'common/.tests'))
import anndata_r  # noqa: E402
import mudata  # noqa: E402
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from test_smallrna_mudata import FEATURES, MISC, WRITTEN, add_written_columns, build_cli, inputs, loci_of, write_lengths  # noqa: E402


@pytest.fixture(scope='module')
def read(tmp_path_factory):
    """The object as mudata reads it and as the R reader reads it."""
    base = tmp_path_factory.mktemp('route')
    files = write_lengths(inputs(base, features=FEATURES + MISC))  # with the reads by length (#666)
    add_written_columns(files['sample_info'])
    result = build_cli(files, base / 'unitas.h5mu')
    assert result.returncode == 0, result.stderr
    # where the reads lie, as a route that records it keeps them (#628)
    mdata = mudata.read_h5mu(base / 'unitas.h5mu')
    mdata.mod['isomir'].uns['loci'] = loci_of(mdata)
    mdata.write(base / 'unitas.h5mu')
    return mudata.read_h5mu(base / 'unitas.h5mu'), anndata_r.read_in_r(base / 'unitas.h5mu', base / 'r.json')


def test_r_reads_each_modality_in_order_with_its_identities(read):
    mdata, r = read
    assert list(r) == list(mdata.mod) == ['mirna', 'isomir', 'classes', 'ncrna', 'trf', 'spikein', 'lengths']
    for name, mod in mdata.mod.items():
        anndata_r.assert_same_identities(mod, r[name], name)


@pytest.mark.parametrize('frame', ['obs', 'var'])
def test_r_reads_every_column_with_its_type_and_missing_values(read, frame):
    mdata, r = read
    for name, mod in mdata.mod.items():
        anndata_r.assert_same_columns(getattr(mod, frame), r[name][frame], (name, frame))
    # the sheet's text that a reader could type comes back as written, a gap as an empty value rather than a missing one
    for name in mdata.mod:
        for column, values in WRITTEN.items():
            assert r[name]['obs'][column]['values'] == values, (name, column)
    # the test covers missing values in a numeric column (the isomiRs' offsets)
    assert any(v is None for v in r['isomir']['var']['iso_5p']['values'])


def test_r_reads_x_and_the_layers(read):
    mdata, r = read
    for name, mod in mdata.mod.items():
        anndata_r.assert_conforms(mod, r[name], name, uns_tables={'isomir': ('loci',), 'mirna': ('hairpins', 'mirna_loci', 'low_complexity')}.get(name, ()))
    # the object has both storages: dense miRNA X, sparse isomiR X
    assert not sp.issparse(mdata.mod['mirna'].X) and sp.issparse(mdata.mod['isomir'].X)
    # fractional counts (shares of reads that map to several miRNAs) are among the values compared
    for name in mdata.mod:
        x = anndata_r.dense(mdata.mod[name].X)
        assert not np.all(x == np.round(x)), name
