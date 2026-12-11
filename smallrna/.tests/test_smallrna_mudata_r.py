"""R reads each modality of the smallrna MuData object as mudata does (#604; docs/analysis-architecture.md,
Validation): the shared R reader common/scripts/read_h5mu.R on an object from the real writer, against mudata's
reader, with the comparison of common/.tests/anndata_r.py. Per modality: identities and order, every obs and var
value with its type and missing values, X and the layers with their storage, fractional values included, and the
isomiR loci table in the isomir modality's uns and the hairpin and genome loci tables in the mirna modality's, and every
other entry of a modality's uns (the spike-in modality's counted_by). The file-level obs and uns, read with read_h5mu_shared
(as de_object.R reads them): the sample names and every obs column, and the uns record by record, nested ones included.
Runs with ANNDATA_RSCRIPT, an Rscript with anndataR, rhdf5 and jsonlite (the `r-analysis` image of docker.config,
which CI uses), and needs mudata then; skipped without ANNDATA_RSCRIPT."""
import json
import os
from pathlib import Path
import subprocess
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

from test_smallrna_mudata import FEATURES, MISC, WRITTEN, add_written_columns, build_cli, inputs, loci_of, write_confidence, write_lengths  # noqa: E402
from test_smallrna_representations import EDGE, recipe, recipe_matches  # noqa: E402


@pytest.fixture(scope='module')
def dumped(tmp_path_factory):
    """The object as mudata reads it and what R reads from it: its modalities and its file-level records."""
    base = tmp_path_factory.mktemp('route')
    files = write_lengths(inputs(base, features=FEATURES + MISC))  # with the reads by length (#666)
    add_written_columns(files['sample_info'])
    # with miRBase's confidence classes (#694): a filled list column in the hairpin table and a record in uns['reference']
    result = build_cli(files, base / 'unitas.h5mu', **{'hairpin-confidence': write_confidence(base / 'confidence.tsv')})
    assert result.returncode == 0, result.stderr
    # where the reads lie, as a route that records it keeps them (#628)
    mdata = mudata.read_h5mu(base / 'unitas.h5mu')
    mdata.mod['isomir'].uns['loci'] = loci_of(mdata)
    mdata.write(base / 'unitas.h5mu')
    return mudata.read_h5mu(base / 'unitas.h5mu'), anndata_r.read_in_r(base / 'unitas.h5mu', base / 'r.json')


@pytest.fixture(scope='module')
def read(dumped):
    """The object as mudata reads it and each modality as the R reader reads it."""
    mdata, r = dumped
    return mdata, r['mod']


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
        anndata_r.assert_conforms(mod, r[name], name, uns_tables={'isomir': ('loci',), 'mirna': ('hairpins', 'mirna_loci')}.get(name, ()))
    # the object has both storages: dense miRNA X, sparse isomiR X
    assert not sp.issparse(mdata.mod['mirna'].X) and sp.issparse(mdata.mod['isomir'].X)
    # fractional counts (shares of reads that map to several miRNAs) are among the values compared
    for name in mdata.mod:
        x = anndata_r.dense(mdata.mod[name].X)
        assert not np.all(x == np.round(x)), name
    # a modality's uns record: who counted the spike-ins
    assert mdata.mod['spikein'].uns['counted_by'] == r['spikein']['uns_records']['counted_by']['values'][0] == 'route'


def test_r_reads_the_file_level_obs(dumped):
    """The shared sample table as read_h5mu_shared gives it (de_object.R checks each modality's obs against it): the sample
    names in order and every column with its type, missing values and values, the sheet's text as written."""
    mdata, r = dumped
    assert r['obs_names'] == list(mdata.obs_names)
    anndata_r.assert_same_columns(mdata.obs, r['obs'], 'obs')
    for column, values in WRITTEN.items():
        assert r['obs'][column]['values'] == values, column


def test_r_reads_the_file_level_uns(dumped):
    """The file-level records as read_h5mu_shared gives them, compared with mudata's record by record."""
    mdata, r = dumped
    anndata_r.assert_same_uns(mdata.uns, r, 'uns')
    # the comparison covers every record the writer adds, nested ones, integers and an escaped column name
    assert sorted(mdata.uns) == sorted(['contract', 'route', 'reference', 'mirna_layers', 'mirna_default_layer', 'placement_window',
                                        'obs_column_names'])
    assert r['uns_records']['placement_window']['items']['max_offset']['class'] == 'integer'
    assert r['uns_records']['obs_column_names']['items']['Ratio 260%2F280']['values'] == ['Ratio 260/280']
    assert r['uns_records']['contract']['items']['version']['values'] == [mdata.uns['contract']['version']]
    # the confidence classes' source (#694), a record beside the reference's others
    assert r['uns_records']['reference']['items']['mirbase_confidence']['values'] == [mdata.uns['reference']['mirbase_confidence']]


# the R code of the representations doc (#704), then its results as JSON, with an 'edge' mature at EDGE's anchors
RECIPE_RUN = """args <- commandArgs(trailingOnly = TRUE)
source(args[1])
path <- args[2]
{recipe}
offsets[['edge']] <- c({offsets})
after[['edge']] <- c({after})
lengths[['edge']] <- 22L
joint <- function(n, range) {{
  pairs <- expand.grid(s = range, e = range)
  unname(as.matrix(pairs[mapply(function(s, e) possible(n, s, e), pairs$s, pairs$e), ]))
}}
range <- -window:window
found <- lapply(setNames(names(offsets), names(offsets)), function(n) list(
  five = range[sapply(range, function(s) possible(n, iso_5p = s))], three = range[sapply(range, function(e) possible(n, iso_3p = e))],
  joint = joint(n, range)))
window <- 8L
lengths[['edge']] <- 16L
found[['wide']] <- list(five = list(), three = list(), joint = joint('edge', -8:8))
jsonlite::write_json(list(by_5p = list(columns = colnames(by_5p), values = unname(by_5p)), arms = list(columns = colnames(arms), values = unname(arms)),
                          possible = found), args[3], digits = NA)
"""


def test_the_documented_filters_and_sums_run_in_r(read, tmp_path):
    """#704: the R code of the representations doc, run in the r-analysis image on the object's file, gives what the
    builders give, as its Python code does (test_smallrna_representations.py)."""
    mdata, _ = read
    mdata.write(tmp_path / 'object.h5mu')
    script = tmp_path / 'recipe.R'
    script.write_text(RECIPE_RUN.format(recipe=recipe('r'), offsets=', '.join('{}L'.format(a) for a, _ in EDGE),
                                        after=', '.join('{}L'.format(b) for _, b in EDGE)))
    result = subprocess.run([anndata_r.RSCRIPT, str(script), str(anndata_r.READER), str(tmp_path / 'object.h5mu'), str(tmp_path / 'out.json')],
                            capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr
    out = json.loads((tmp_path / 'out.json').read_text())
    columns = lambda table: {c: [row[j] for row in table['values']] for j, c in enumerate(table['columns'])}  # noqa: E731
    possible = {n: {'5p': p['five'], '3p': p['three'], 'joint': [tuple(pair) for pair in p['joint']]} for n, p in out['possible'].items()}
    recipe_matches(mdata, columns(out['by_5p']), possible, columns(out['arms']))
