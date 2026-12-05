"""The smallrna MuData object (#549, smallrna/docs/anndata-contract.md) built from synthetic UNITAS outputs: the layers
as sums of the isomiRs under their rules, the shared sample table, UNITAS's totals reproduced from the object, only
what analysis needs (no provenance), and each validator rule failing. Needs mudata (not in the `scanpy` image yet); skipped without it."""
import csv
from pathlib import Path
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from unitas_fixture import EVIDENCE_9001, H9001, LET7, SAMPLES, SCRIPTS, SWITCH_LABELS, SWITCH_READ, run, switch_rows, write_route  # noqa: E402

sys.path.insert(0, str(SCRIPTS))
import smallrna_mudata  # noqa: E402
from smallrna_mudata import _dense  # noqa: E402

FIXTURE_SHEET = Path(__file__).resolve().parent / 'data/tmp/sample_info.tsv'


def write_sheet(path, samples=SAMPLES, drop_r1=False):
    """The workflow fixture's sample sheet with its first rows as `samples`, a column with '/' in its name and gaps in a
    text and a numeric column."""
    with open(FIXTURE_SHEET, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    header, body = rows[0] + ['Ratio 260/280'], [r + ['1.9'] for r in rows[1:len(samples) + 1]]
    for row, sample in zip(body, samples):
        row[0] = sample
    body[1][header.index('Sample_Biosource')] = ''
    body[0][header.index('Ratio 260/280')] = ''
    if drop_r1:
        i = header.index('R1')
        header, body = header[:i] + header[i + 1:], [r[:i] + r[i + 1:] for r in body]
    path.write_text('\n'.join('\t'.join(r) for r in [header] + body) + '\n')


def write_classes(path, samples=SAMPLES):
    lines = ['Level1\tLevel2\tLevel3\tCount\tSample_ID']
    for i, sample in enumerate(samples):
        lines += ['miRNA\t\t\t{}\t{}'.format(40 + i, sample), 'miRNA\tmiRNA:Mouse\t\t{}\t{}'.format(40 + i, sample),
                  'tRNA\t\t\t30\t{}'.format(sample), 'no annotation\t\t\t20\t{}'.format(sample), 'low_complexity\t\t\t10\t{}'.format(sample)]
    path.write_text('\n'.join(lines) + '\n')


def inputs(base, extra=(), per_sample=None, labels=None):
    tables = write_route(base, extra=extra, per_sample=per_sample, labels=labels)
    result = run(base, tables)
    assert result.returncode == 0, result.stderr
    write_sheet(base / 'sample_info.tsv')
    write_classes(base / 'annotations.tsv')
    return dict(gff=base / 'unitas.mirgff3.gff', features=base / 'unitas_mirna_features.tsv', sample_info=base / 'sample_info.tsv',
                class_summary=base / 'annotations.tsv', reference=base / 'reference.tsv')


def build_object(files):
    return smallrna_mudata.build(*(str(files[k]) for k in ('gff', 'features', 'sample_info', 'class_summary', 'reference')), 'unitas')


def build_cli(files, output, **override):
    args = dict({k.replace('_', '-'): v for k, v in files.items()}, route='unitas', output=str(output))
    args.update(override)
    cmd = [sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'build']
    for k, v in args.items():
        cmd += ['--' + k] + ([str(x) for x in v] if isinstance(v, list) else [str(v)])
    return subprocess.run(cmd, capture_output=True, text=True)


@pytest.fixture(scope='module')
def built(tmp_path_factory):
    base = tmp_path_factory.mktemp('route')
    files = inputs(base)
    result = build_cli(files, base / 'unitas.h5mu')
    assert result.returncode == 0, result.stderr
    return base, mudata.read_h5mu(base / 'unitas.h5mu')


@pytest.fixture
def fresh(tmp_path):
    files = inputs(tmp_path)
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    return mdata


def test_the_object_has_mirna_then_isomir_over_one_sample_table(built):
    base, mdata = built
    assert list(mdata.mod) == ['mirna', 'isomir'] and list(mdata.obs_names) == SAMPLES
    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    assert mirna.X.dtype == np.float64 and isomir.X.dtype == np.float64 and sp.issparse(isomir.X)
    assert list(mirna.var_names) == pd.read_csv(base / 'unitas_mirna_features.tsv', sep='\t')['mirna_id'].tolist()
    assert smallrna_mudata.check(mdata) == []
    result = subprocess.run([sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'validate', str(base / 'unitas.h5mu')],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_layers_count_each_miRNA_under_its_rule(built):
    _, mdata = built
    mirna = mdata.mod['mirna']
    let7 = {layer: mirna[:, 'let-7z-5p'].layers[layer].ravel().tolist() for layer in ('canonical', 'templated', 'templated_tails', 'all_forms')}
    # canonical 7; the 5' trimmed read named after hairpin let-7z-1 4; the tailed reads 3; per sample S2 doubles
    assert let7 == {'canonical': [7, 14], 'templated': [11, 22], 'templated_tails': [14, 28], 'all_forms': [14, 28]}
    substituted = mirna[:, 'miR-9002-5p']
    assert substituted.layers['templated_tails'].ravel().tolist() == [0, 0] and substituted.layers['all_forms'].ravel().tolist() == [1.5, 3]
    arm = mirna[:, 'miR-9001-3p']
    assert arm.var['kind'].tolist() == ['arm'] and arm.layers['all_forms'].ravel().tolist() == [2, 2]
    assert arm.layers['templated_tails'].ravel().tolist() == [0, 0]
    np.testing.assert_array_equal(np.asarray(mirna.X), np.asarray(mirna.layers['templated_tails']))
    assert mdata.uns['mirna_default_layer'] == 'templated_tails' and set(mdata.uns['mirna_layers']) == set(mirna.layers.keys()) - {None}
    assert mirna[:, 'miR-9003a-3p'].var['counted_in'].tolist() == ['none']
    # identical mature sequences count as one: a read named after miR-9003a-3p is counted on miR-9003b-3p
    assert np.asarray(mirna[:, 'miR-9003a-3p'].layers['all_forms']).ravel().tolist() == [0, 0]
    assert np.asarray(mirna[:, 'miR-9003b-3p'].layers['all_forms']).ravel().tolist() == [7, 13]


def test_isomir_annotation_is_typed_and_keyed_by_read_and_mirna(built):
    _, mdata = built
    var = mdata.mod['isomir'].var
    unplaced = (var['placement'] != 'placed').to_numpy()
    fields = list(smallrna_mudata.VARIANT_FIELDS)
    assert not var.drop(columns=fields).isna().any().any()
    # the variant fields are missing exactly on the rows without placement
    assert var.loc[unplaced, fields].isna().all().all() and not var.loc[~unplaced, fields].isna().any().any()
    assert '{}|let-7z-5p'.format(LET7) in var.index and '{}|miR-9001-3p'.format(H9001[60:81]) in var.index
    for column in ('hits', 'start', 'end'):
        assert var[column].dtype == np.int64, column
    for column in ('iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv', 'iso_snv_pos'):
        assert var[column].dtype == 'Int64', column
    assert var['weight'].dtype == np.float64
    row = var.loc['{}|let-7z-5p'.format(LET7[1:])]
    assert (row['iso_5p'], row['placement'], row['hits']) == (1, 'placed', 1)


def test_a_filter_on_the_variant_fields_cannot_take_an_unplaced_read_for_the_mature(built):
    """#549: an unplaced read (here on an arm without a mature) has missing variant fields, not the mature's zeros."""
    _, mdata = built
    var = mdata.mod['isomir'].var
    arm = var.loc['{}|miR-9001-3p'.format(H9001[60:81])]
    assert arm['placement'] == 'no_mature' and pd.isna(arm['iso_5p']) and pd.isna(arm['variant'])
    looks_canonical = ((var['iso_5p'] == 0) & (var['iso_3p'] == 0) & (var['iso_add3p'] == 0) & (var['iso_snv'] == 0)).fillna(False)
    assert set(var.loc[looks_canonical.to_numpy(dtype=bool), 'placement']) == {'placed'}
    assert (var.loc[looks_canonical.to_numpy(dtype=bool), 'variant'] == 'NA').all()


def test_counted_in_marks_where_a_feature_can_have_counts(built):
    """#549: all layers; only all_forms (an arm feature); none (an identical sequence counted under another name)."""
    _, mdata = built
    counted = mdata.mod['mirna'].var['counted_in']
    assert (counted['let-7z-5p'], counted['miR-9001-3p'], counted['miR-9003a-3p'], counted['miR-9003b-3p']) == ('all', 'all_forms', 'none', 'all')
    mirna = mdata.mod['mirna']
    for name in counted.index[counted == 'none']:
        assert all(np.asarray(mirna[:, name].layers[layer]).sum() == 0 for layer in mirna.layers.keys() if layer is not None), name
    for name in counted.index[counted == 'all_forms']:
        assert np.asarray(mirna[:, name].layers['templated_tails']).sum() == 0, name


def test_samples_carry_the_sheet_and_library_sizes(built):
    """#549: the sample sheet's design columns and the library sizes; not its file columns."""
    base, mdata = built
    obs = mdata.obs
    assert obs.loc['S2', 'Sample_Biosource'] == '' and obs.loc['S1', 'Ratio 260%2F280'] == '' and obs.loc['S2', 'Ratio 260%2F280'] == '1.9'
    assert dict(mdata.uns['obs_column_names']) == {'Ratio 260%2F280': 'Ratio 260/280'}
    assert obs.loc['S1', 'External_ID'] == '100001' and not {'R1', 'paired_end', 'n_fastq'} & set(obs.columns)
    assert obs['libsize_input'].tolist() == [100, 101] and obs['libsize_assigned'].tolist() == [70, 71]
    mir_counts = pd.read_csv(base / 'mir_counts.tsv', sep='\t', index_col=0)
    np.testing.assert_allclose(obs['libsize_mirna'].to_numpy(), mir_counts.sum().to_numpy())
    alone = mudata.read_h5ad(base / 'unitas.h5mu', 'mirna')
    assert list(alone.obs.columns) == list(obs.columns)


def test_the_object_holds_what_analysis_needs_and_no_provenance(built):
    """#549: the miRNA reference and the layer rules; provenance and QC (images, commits, files, filter reports, the
    route's own names and hits) are recorded elsewhere."""
    _, mdata = built
    assert set(mdata.uns) == {'contract', 'route', 'reference', 'mirna_layers', 'mirna_default_layer', 'placement_window', 'obs_column_names'}
    assert mdata.uns['route'] == 'unitas' and mdata.uns['contract']['version'] == '0'
    assert dict(mdata.uns['reference']) == {'mirna_database': 'mirbase', 'mirna_release': '22'}
    # the shared obsm holds only mudata's own masks of which samples each modality has
    assert set(mdata.obsm) == set(mdata.mod) and all(len(m.obsm) == 0 for m in mdata.mod.values())
    assert 'accession' in mdata.mod['mirna'].var.columns and 'route_reads' not in mdata.mod['mirna'].var.columns
    assert not {'route_name', 'route_hits', 'cigar'} & set(mdata.mod['isomir'].var.columns)


def unitas_totals_agree(base, mdata):
    """The isomiR counts of each sample add up to UNITAS's own miRNA table (mir_counts.tsv) there: the assignment moves
    reads between miRNAs, never in or out."""
    delivered = pd.read_csv(base / 'mir_counts.tsv', sep='\t', index_col=0)
    np.testing.assert_allclose(_dense(mdata.mod['isomir'].X).sum(axis=1), delivered[list(mdata.obs_names)].to_numpy(dtype=float).sum(axis=0), rtol=1e-12)


def test_the_isomir_counts_add_up_to_unitas_own_table(built):
    base, mdata = built
    unitas_totals_agree(base, mdata)


def test_no_modality_has_a_sparse_obsm(built):
    """#549 readers: Bioconductor's MuData cannot read a sparse obsm, so the object has none."""
    _, mdata = built
    assert smallrna_mudata.check(mdata) == []
    mdata.mod['isomir'].obsm['extra'] = sp.csr_matrix(np.ones((mdata.n_obs, 2)))
    assert any('sparse obsm' in e for e in smallrna_mudata.check(mdata))


def test_a_read_unitas_lists_under_two_names_is_one_isomir_and_the_route_tables_still_come_back(tmp_path):
    """UNITAS can list one read under two names that resolve to the same mature (here let-7z-1-5p and let-7z-2-5p, both
    let-7z-5p): the object has one isomiR row for it, and the totals still agree with UNITAS's table."""
    files = inputs(tmp_path, extra=[('let-7z-2-5p ', LET7[1:], {"+N0-3'": 0.5})])
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    var = mdata.mod['isomir'].var
    both = var[var['read'] == LET7[1:]]
    assert len(both) == 1 and both['hits'].iloc[0] == 1
    np.testing.assert_allclose(_dense(mdata.mod['isomir'][:, both.index].X).ravel(), [4.5, 8.5])
    unitas_totals_agree(tmp_path, mdata)


def switched(tmp_path):
    files = inputs(tmp_path, extra=EVIDENCE_9001, per_sample=switch_rows, labels={SWITCH_READ: SWITCH_LABELS})
    mdata = build_object(files)
    return tmp_path, mdata


def test_a_read_unitas_names_differently_per_sample_has_one_share_per_feature(tmp_path):
    """#554: the read UNITAS's tables list under miR-9001-5p in S1 and miR-9002-5p in S2 is split evenly in both samples;
    the totals still agree with UNITAS's table."""
    base, mdata = switched(tmp_path)
    assert smallrna_mudata.check(mdata) == []
    var, isomir = mdata.mod['isomir'].var, mdata.mod['isomir']
    rows = var[var['read'] == SWITCH_READ]
    assert sorted(rows['mirna']) == ['miR-9001-5p', 'miR-9002-5p'] and set(rows['weight']) == {0.5} and set(rows['hits']) == {2}
    np.testing.assert_allclose(_dense(isomir[:, rows.index].X), [[4.0, 4.0], [4.0, 4.0]])
    unitas_totals_agree(base, mdata)


def test_a_share_that_differs_between_samples_fails_validation(tmp_path):
    _, mdata = switched(tmp_path)
    isomir = mdata.mod['isomir']
    rows = np.flatnonzero((isomir.var['read'] == SWITCH_READ).to_numpy())
    X = isomir.X.tolil()
    X[0, rows[0]], X[0, rows[1]] = 6.0, 2.0  # S1 only: the read's total stays, its shares change
    isomir.X = sp.csr_matrix(X)
    assert any("share on a feature differs between samples" in e for e in smallrna_mudata.check(mdata))


def test_the_delivered_tables_are_the_object(built, tmp_path):
    """#560: mir_counts.tsv is mod['mirna'].X for every countable feature (zeros kept), mir_features.tsv its var, and the
    isomiR tables its isomir modality; unplaced rows' variant fields are NA."""
    base, mdata = built
    out = {k: tmp_path / '{}.tsv'.format(k) for k in ('mir', 'features', 'isomir', 'anno')}
    result = subprocess.run([sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'export', str(base / 'unitas.h5mu'),
                             '--mir-counts', str(out['mir']), '--mir-features', str(out['features']),
                             '--isomir-counts', str(out['isomir']), '--isomir-anno', str(out['anno'])], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    mir = pd.read_csv(out['mir'], sep='\t', index_col=0, float_precision='round_trip')
    countable = mirna.var_names[(mirna.var['counted_in'].astype(str) != 'none').to_numpy()]
    assert list(mir.index) == list(countable) and list(mir.columns) == list(mdata.obs_names)
    assert np.array_equal(mir.to_numpy(), np.asarray(mirna[:, countable].X).T) and (mir.sum(axis=1) == 0).any()
    assert (mir.to_numpy() % 1 != 0).any()  # shared reads: exact fractions, not rounded
    features = pd.read_csv(out['features'], sep='\t', index_col=0, keep_default_na=False)
    assert list(features.index) == list(mirna.var_names) and 'mirbase_name' in features.columns
    counts = pd.read_csv(out['isomir'], sep='\t', index_col=0, float_precision='round_trip')
    assert list(counts.index) == list(isomir.var_names) and np.array_equal(counts.to_numpy(), isomir.X.toarray().T)
    anno = pd.read_csv(out['anno'], sep='\t', index_col=0, keep_default_na=False)
    unplaced = anno['placement'] != 'placed'
    assert unplaced.any() and (anno.loc[unplaced, 'iso_5p'] == 'NA').all() and (anno.loc[~unplaced, 'iso_5p'] != 'NA').all()


def test_the_isomir_table_is_written_in_chunks(built, tmp_path):
    """#573: isomir_counts.tsv is written a block of rows at a time; blocks join to the same table."""
    _, mdata = built
    whole, parts = tmp_path / 'whole.tsv', tmp_path / 'parts.tsv'
    smallrna_mudata.write_isomir_counts(mdata, whole)
    smallrna_mudata.write_isomir_counts(mdata, parts, chunk=3)
    assert mdata.mod['isomir'].n_vars > 3 and whole.read_text() == parts.read_text()


# sheet values a reader could type: numbers, booleans, a missing-value word, a comparison, an exponent and a gap
WRITTEN = {'batch': ['010', '1.50'], 'flag': ['true', 'no'], 'note': ['NA', '<5'], 'dose': ['1e3', '']}


def add_written_columns(sheet):
    lines = sheet.read_text().splitlines()
    lines = [lines[0] + ''.join('\t' + k for k in WRITTEN)] + [
        line + ''.join('\t' + v[i] for v in WRITTEN.values()) for i, line in enumerate(lines[1:3])]
    sheet.write_text('\n'.join(lines) + '\n')


def test_sheet_values_are_kept_as_written_through_the_file(tmp_path):
    """#604: no type is inferred, so values that look like numbers, booleans or missing values come back as written,
    in the shared obs and in each modality's obs, from mudata's and from anndata's reader alike."""
    files = inputs(tmp_path)
    add_written_columns(files['sample_info'])
    result = build_cli(files, tmp_path / 'unitas.h5mu')
    assert result.returncode == 0, result.stderr
    mdata = mudata.read_h5mu(tmp_path / 'unitas.h5mu')
    for obs in (mdata.obs, mdata.mod['mirna'].obs, mudata.read_h5ad(tmp_path / 'unitas.h5mu', 'isomir').obs):
        for column, values in WRITTEN.items():
            assert obs[column].astype(object).tolist() == values, column
    assert smallrna_mudata.check(mdata) == []


def test_sample_ids_are_read_as_written(tmp_path):
    write_sheet(tmp_path / 'ids.tsv', samples=['007', '8'])
    assert list(smallrna_mudata.sample_obs(tmp_path / 'ids.tsv', ['007', '8']).index) == ['007', '8']


def test_the_placement_window_is_the_one_the_reads_were_placed_in(built, tmp_path):
    """The window bounds the offsets and tails a placed row can have, so the object records it, from the mirGFF3 header
    (the file's own record of its placement), as whole numbers that read back from the file."""
    base, mdata = built
    window = {k: v.item() if hasattr(v, 'item') else v for k, v in dict(mdata.uns['placement_window']).items()}
    assert window == {'max_offset': 3, 'max_added': 3, 'max_substitutions': 1} and all(isinstance(v, int) for v in window.values())
    # as a written object reads back (other tests change the shared one), the window is valid
    assert smallrna_mudata.check(mudata.read_h5mu(base / 'unitas.h5mu')) == []
    files = inputs(tmp_path)
    gff = files['gff'].read_text()
    # a file placed in another window: the object records the file's, not this code's constants
    (tmp_path / 'wider.gff').write_text(gff.replace('MAX_OFFSET 3, MAX_ADDED 3', 'MAX_OFFSET 5, MAX_ADDED 4'))
    other = build_object(dict(files, gff=tmp_path / 'wider.gff'))
    assert smallrna_mudata.check(other) == []
    assert dict(other.uns['placement_window']) == {'max_offset': 5, 'max_added': 4, 'max_substitutions': 1}
    # two window lines that disagree: the build stops, whichever comes last (#580 review)
    (tmp_path / 'twice.gff').write_text(gff.replace('## COLDATA', '## PLACEMENT: x, MAX_OFFSET 5, MAX_ADDED 3, MAX_SUBSTITUTIONS 1\n## COLDATA', 1))
    result = build_cli(dict(files, gff=tmp_path / 'twice.gff'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "header line 'PLACEMENT' is repeated" in result.stderr and not (tmp_path / 'x.h5mu').exists()
    # without the header line the build stops and writes nothing
    (tmp_path / 'none.gff').write_text(''.join(line for line in gff.splitlines(True) if not line.startswith('## PLACEMENT')))
    result = build_cli(dict(files, gff=tmp_path / 'none.gff'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'no placement window in the header' in result.stderr and not (tmp_path / 'x.h5mu').exists()


def test_build_stops_on_unresolved_samples(tmp_path):
    files = inputs(tmp_path)
    write_sheet(tmp_path / 'other.tsv', samples=['S1', 'S9'])
    result = build_cli(dict(files, sample_info=tmp_path / 'other.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "no row for samples ['S2']" in result.stderr and not (tmp_path / 'x.h5mu').exists()
    write_classes(tmp_path / 'classes.tsv', samples=['S1'])
    result = build_cli(dict(files, class_summary=tmp_path / 'classes.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'no classes for sample S2' in result.stderr
    write_sheet(tmp_path / 'nor1.tsv', drop_r1=True)  # the file columns are not needed
    result = build_cli(dict(files, sample_info=tmp_path / 'nor1.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode == 0, result.stderr


def errors_after(mdata, change):
    change(mdata)
    return ' | '.join(smallrna_mudata.check(mdata))


def set_var(mdata, mod, column, values):
    var = mdata.mod[mod].var.copy()
    var[column] = values
    mdata.mod[mod].var = var


def set_obs(mdata, holders, column, add):
    for holder in holders:
        obs = holder.obs.copy()
        obs[column] = obs[column] + add
        holder.obs = obs


def set_all_obs(mdata, column, values):
    for holder in (mdata, mdata.mod['mirna'], mdata.mod['isomir']):
        obs = holder.obs.copy()
        obs[column] = pd.Series(values, index=obs.index, dtype=object)
        holder.obs = obs


def set_x(mdata, mod, value):
    x = mdata.mod[mod].X.copy()
    if sp.issparse(x):
        x.data[0] = value
    else:
        x[0, 0] = value
    mdata.mod[mod].X = x


def first_row_as_second(mdata):
    var = mdata.mod['isomir'].var.copy()
    for column in ('read', 'mirna'):
        values = var[column].astype(str).tolist()
        values[1] = values[0]
        var[column] = values
    mdata.mod['isomir'].var = var


def set_layer(mdata, layer, value):
    values = np.asarray(mdata.mod['mirna'].layers[layer]).copy()
    values[0, 0] += value
    mdata.mod['mirna'].layers[layer] = values


@pytest.mark.parametrize('change, message', [
    (lambda m: setattr(m.mod['mirna'], 'X', m.mod['mirna'].X.astype('float32')), 'mirna: X must be float64'),
    (lambda m: set_layer(m, 'canonical', 1.0), "layers['canonical'] is not the sum of the isomiRs"),
    (lambda m: set_layer(m, 'all_forms', -1.0), "layers['all_forms'] is not the sum"),
    (lambda m: m.mod['mirna'].layers.pop('templated'), "mirna: layers lack ['templated']"),
    (lambda m: m.mod['mirna'].__setattr__('X', np.asarray(m.mod['mirna'].layers['all_forms']).copy()), 'X must equal its default layer'),
    (lambda m: m.uns.__setitem__('mirna_default_layer', 'raw'), "uns['mirna_default_layer'] must name a layer"),
    (lambda m: set_var(m, 'isomir', 'mirna', ['unknown'] + list(m.mod['isomir'].var['mirna'][1:])), "var['mirna'] not in the mirna features"),
    (lambda m: set_var(m, 'mirna', 'name', [None] + list(m.mod['mirna'].var['name'][1:])), 'mirna: var has missing values'),
    (lambda m: setattr(m.mod['isomir'], 'X', np.asarray(m.mod['isomir'].X.todense())), 'isomir: X must be sparse'),
    (lambda m: set_var(m, 'isomir', 'hits', m.mod['isomir'].var['hits'] + 1), "var['hits'] must be the number of rows"),
    (lambda m: set_var(m, 'isomir', 'weight', m.mod['isomir'].var['weight'] * 0.5), "weights must add up to 1"),
    (lambda m: set_var(m, 'isomir', 'iso_5p', m.mod['isomir'].var['iso_5p'].fillna(0)), 'a row without placement has variant fields'),
    (lambda m: set_var(m, 'isomir', 'variant', m.mod['isomir'].var['variant'].where(m.mod['isomir'].var['placement'] != 'placed')),
     'a placed row has missing variant fields'),
    (lambda m: set_var(m, 'mirna', 'counted_in', ['all_forms'] * m.mod['mirna'].n_vars), "var['counted_in'] must be all or none for a mature"),
    (lambda m: set_var(m, 'mirna', 'counted_in', ['none'] * m.mod['mirna'].n_vars), 'must name, in same_sequence, the feature that counts'),
    # the whole identical-sequence group in no layer: the delivered table would drop the sequence (also with zero counts)
    (lambda m: set_var(m, 'mirna', 'counted_in', ['none' if n == 'miR-9003b-3p' else c for n, c in m.mod['mirna'].var['counted_in'].items()]),
     "must name, in same_sequence, the feature that counts its sequence: ['miR-9003a-3p', 'miR-9003b-3p']"),
    # a mature in no layer naming a counted mature of another sequence: the delivered table would drop its sequence
    (lambda m: set_var(m, 'mirna', 'sequence', [s + 'A' if n == 'miR-9003b-3p' else s for n, s in m.mod['mirna'].var['sequence'].items()]),
     "must name, in same_sequence, the feature that counts its sequence: ['miR-9003a-3p']"),
    (lambda m: set_var(m, 'mirna', 'counted_in', [{'miR-9003a-3p': 'all', 'miR-9003b-3p': 'none'}.get(n, c) for n, c in m.mod['mirna'].var['counted_in'].items()]),
     'a feature counted in no layer (counted_in none) has counts'),
    # both members of an identical-sequence group counted: the export would add a zero row for one (#575 review)
    (lambda m: set_var(m, 'mirna', 'counted_in', ['all' if n == 'miR-9003a-3p' else c for n, c in m.mod['mirna'].var['counted_in'].items()]),
     'matures that share a sequence must have exactly one counted member'),
    (lambda m: set_var(m, 'mirna', 'hairpin_accessions', [''] * m.mod['mirna'].n_vars), "must list as many items"),
    (lambda m: set_var(m, 'mirna', 'hairpin_accessions', ['' if ',' not in h else a for h, a in  # one-hairpin rows without MI
                                                          zip(m.mod['mirna'].var['mirbase_hairpins'], m.mod['mirna'].var['hairpin_accessions'])]),
     "must list as many items"),
    (lambda m: set_var(m, 'mirna', 'mirbase_accession', ['MI0000001' if k == 'mature' else '' for k in m.mod['mirna'].var['kind']]),
     "var['mirbase_accession'] must be MIMAT"),
    (lambda m: set_var(m, 'mirna', 'mirbase_name', ['mmu-x'] * m.mod['mirna'].n_vars), 'an arm feature has a miRBase mature name'),
    # the reference's own ID (#575 review): every mature has it, no arm has it, and from miRBase it is the MIMAT accession
    (lambda m: set_var(m, 'mirna', 'accession', ['MIMAT9999999'] * m.mod['mirna'].n_vars), 'an arm feature has an accession'),
    (lambda m: set_var(m, 'mirna', 'accession', ['MIMAT9999999' if k == 'mature' else '' for k in m.mod['mirna'].var['kind']]),
     'its miRBase accession equal to its accession'),
    (lambda m: set_var(m, 'mirna', 'mirbase_name', [''] * m.mod['mirna'].n_vars), 'every mature has its miRBase name'),
    (lambda m: set_obs(m, [m], 'libsize_mirna', 1), 'differs from the shared obs'),
    (lambda m: m.uns['reference'].pop('mirna_release'), "uns['reference'] must record"),
    (lambda m: m.uns.pop('route'), "uns lacks 'route'"),
    (lambda m: m.uns.pop('placement_window'), "uns['placement_window'] must record max_offset, max_added, max_substitutions"),
    (lambda m: m.uns['placement_window'].pop('max_added'), "uns['placement_window'] must record"),
    (lambda m: m.uns['placement_window'].__setitem__('max_offset', 2.5), "uns['placement_window'] must record"),
    # a Boolean converts to 1, infinity overflows int(): both are malformed limits, not a traceback (#580 review)
    (lambda m: m.uns['placement_window'].__setitem__('max_substitutions', True), "uns['placement_window'] must record"),
    (lambda m: m.uns['placement_window'].__setitem__('max_substitutions', float('inf')), "uns['placement_window'] must record"),
    (lambda m: m.uns['placement_window'].__setitem__('max_offset', -1), "uns['placement_window'] must record"),
    # a fractional offset is not truncated into the window (#580 review)
    (lambda m: set_var(m, 'isomir', 'iso_3p', m.mod['isomir'].var['iso_3p'].astype('Float64').mask(m.mod['isomir'].var['iso_3p'] != 0, 3.5)),
     'the variant fields iso_5p, iso_3p, iso_add3p, iso_snv must be signed integers'),
    # an unsigned offset of 2^64 - 1 does not wrap to -1 and pass (#580 review)
    (lambda m: set_var(m, 'isomir', 'iso_5p', m.mod['isomir'].var['iso_5p'].astype('Float64').mask(m.mod['isomir'].var['iso_5p'] < 0, 0)
                       .astype('UInt64').mask(m.mod['isomir'].var['iso_3p'] != 0, 2**64 - 1)),
     'the variant fields iso_5p, iso_3p, iso_add3p, iso_snv must be signed integers'),
    # the fixture has a read trimmed at the 5' end and tailed reads: a narrower window than they were placed in
    (lambda m: m.uns['placement_window'].__setitem__('max_offset', 0), "a placed row lies outside uns['placement_window']"),
    (lambda m: m.uns['placement_window'].__setitem__('max_added', 0), "a placed row lies outside uns['placement_window']"),
    (lambda m: set_all_obs(m, 'libsize_assigned', [1e9, 1e9]), 'library sizes must not grow'),
    (lambda m: set_all_obs(m, 'donor', ['d1', '']), "obs['donor'] is reserved"),
    (lambda m: set_x(m, 'mirna', np.nan), 'mirna: X must be finite and non-negative'),
    (lambda m: set_x(m, 'isomir', -1.0), 'isomir: X must be finite and non-negative'),
    (lambda m: setattr(m.mod['mirna'], 'var_names', [m.mod['mirna'].var_names[0]] * 2 + list(m.mod['mirna'].var_names[2:])),
     'mirna: var_names must be unique'),
    (first_row_as_second, '(read, mirna) must be unique'),
    (lambda m: setattr(m.mod['mirna'], 'var', m.mod['mirna'].var.drop(columns='arm')), "mirna: var lacks ['arm']"),
    (lambda m: set_all_obs(m, 'Sample_Group', [None, 'x']), "obs['Sample_Group'] must hold the sample sheet as written"),
    (lambda m: set_all_obs(m, 'Sample_Group', [10, 2]), "obs['Sample_Group'] must hold the sample sheet as written"),
    (lambda m: set_var(m, 'mirna', 'kind', ['hairpin'] + list(m.mod['mirna'].var['kind'][1:])), "var['kind'] must be mature or arm"),
    (lambda m: set_var(m, 'isomir', 'placement', ['maybe'] + list(m.mod['isomir'].var['placement'][1:])), "var['placement'] must be"),
    (lambda m: set_var(m, 'isomir', 'iso_add3p_nt', m.mod['isomir'].var['iso_add3p_nt'].mask(
        (m.mod['isomir'].var['placement'] == 'placed').cumsum().eq(1) & (m.mod['isomir'].var['placement'] == 'placed'), 'ACGTA')),
     'iso_add3p or iso_snv disagree with their details'),
    (lambda m: set_var(m, 'isomir', 'weight', [1.5] + list(m.mod['isomir'].var['weight'][1:])), "var['weight'] must be in (0, 1]"),
])
def test_each_validator_rule_fails(fresh, change, message):
    assert message in errors_after(fresh, change)


def test_a_normalized_layer_beside_the_rule_layers_is_valid(fresh):
    fresh.mod['mirna'].layers['vsd'] = np.log2(np.asarray(fresh.mod['mirna'].layers['templated_tails']) + 1)
    assert smallrna_mudata.check(fresh) == []


def test_libsize_mirna_must_match_the_isomirs(fresh):
    change = lambda m: set_obs(m, [m, m.mod['mirna'], m.mod['isomir']], 'libsize_mirna', 1)
    assert "obs['libsize_mirna'] must be the sum" in errors_after(fresh, change)


def test_modality_order_and_a_mature_without_sequence_fail(fresh):
    reordered = mudata.MuData({'isomir': fresh.mod['isomir'], 'mirna': fresh.mod['mirna']})
    assert smallrna_mudata.check(reordered) == ["modalities must start with mirna, isomir; got ['isomir', 'mirna']"]
    var = fresh.mod['mirna'].var
    set_var(fresh, 'mirna', 'sequence', np.where(var.index == var.index[var['kind'] == 'mature'][0], '', var['sequence']))
    assert 'a mature feature without sequence or accession' in ' | '.join(smallrna_mudata.check(fresh))
