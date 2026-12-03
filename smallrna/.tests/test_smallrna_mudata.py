"""The smallrna MuData object (#549, smallrna/docs/anndata-contract.md) built from synthetic UNITAS outputs: the layers
as sums of the isomiRs under their rules, the shared sample table, UNITAS's own tables reproduced from the object, and
each validator rule failing. Needs mudata (not in the `scanpy` image yet); skipped without it."""
import csv
import json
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


def write_filter_reports(base, filter_name='cutadapt', samples=SAMPLES):
    """Merged filter reports per sample: reads in, out (the class summary's input, 100 + i) and discarded by reason."""
    out = base / 'filter'
    out.mkdir(exist_ok=True)
    for i, sample in enumerate(samples):
        kept, short, other = 100 + i, 30, 5
        if filter_name == 'cutadapt':
            report = {'read_counts': {'input': kept + short + other, 'output': kept, 'read1_with_adapter': kept + short,
                                      'filtered': {'too_short': short, 'too_long': None, 'gcf_reagent_oligos': other}}}
        else:
            report = {'summary': {'before_filtering': {'total_reads': kept + short + other}, 'after_filtering': {'total_reads': kept}},
                      'filtering_result': {'passed_filter_reads': kept, 'too_short_reads': short, 'low_quality_reads': other}}
        (out / '{}.json'.format(sample)).write_text(json.dumps(report))
    return [out / '{}.json'.format(s) for s in samples]


def inputs(base, extra=(), per_sample=None, labels=None, filter_name='cutadapt'):
    tables = write_route(base, extra=extra, per_sample=per_sample, labels=labels)
    result = run(base, tables)
    assert result.returncode == 0, result.stderr
    write_sheet(base / 'sample_info.tsv')
    write_classes(base / 'annotations.tsv')
    return dict(gff=base / 'unitas.mirgff3.gff', features=base / 'unitas_mirna_features.tsv', sample_info=base / 'sample_info.tsv',
                class_summary=base / 'annotations.tsv', reference=base / 'reference.tsv', route_rows=base / 'unitas_route_rows.tsv',
                filter=filter_name, filter_reports=write_filter_reports(base, filter_name))


def build_object(files):
    return smallrna_mudata.build(*(str(files[k]) for k in ('gff', 'features', 'sample_info', 'class_summary', 'reference')),
                                 'unitas', 'gcfntnu/unitas:test', 'abc123', str(files['route_rows']), files['filter'],
                                 [str(p) for p in files['filter_reports']])


def build_cli(files, output, **override):
    args = dict({k.replace('_', '-'): v for k, v in files.items()}, route='unitas', image='gcfntnu/unitas:test',
                **{'workflow-commit': 'abc123', 'output': str(output)})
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
    assert mirna[:, 'miR-9003a-3p'].var['route_reads'].tolist() == [False]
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
    for column in ('hits', 'route_hits', 'start', 'end'):
        assert var[column].dtype == np.int64, column
    for column in ('iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv', 'iso_snv_pos'):
        assert var[column].dtype == 'Int64', column
    assert var['weight'].dtype == np.float64
    row = var.loc['{}|let-7z-5p'.format(LET7[1:])]
    assert (row['iso_5p'], row['placement'], row['route_name'], row['route_hits']) == (1, 'placed', 'let-7z-1-5p', 1)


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


def test_samples_carry_the_sheet_runs_and_library_sizes(built):
    base, mdata = built
    obs = mdata.obs
    assert obs.loc['S2', 'Sample_Biosource'] == '' and np.isnan(obs.loc['S1', 'Ratio 260%2F280'])
    assert dict(mdata.uns['obs_column_names']) == {'Ratio 260%2F280': 'Ratio 260/280'}
    assert obs['n_fastq'].tolist() == [1, 1] and obs.loc['S1', 'External_ID'] == 100001
    assert obs['libsize_input'].tolist() == [100, 101] and obs['libsize_assigned'].tolist() == [70, 71]
    mir_counts = pd.read_csv(base / 'mir_counts.tsv', sep='\t', index_col=0)
    np.testing.assert_allclose(obs['libsize_mirna'].to_numpy(), mir_counts.sum().to_numpy())
    alone = mudata.read_h5ad(base / 'unitas.h5mu', 'mirna')
    assert list(alone.obs.columns) == list(obs.columns)
    assert set(mdata.uns['library_sizes']) == {'libsize_input', 'libsize_assigned', 'libsize_mirna'}


def test_provenance_and_reference_are_recorded(built):
    _, mdata = built
    assert mdata.uns['route'] == 'unitas' and mdata.uns['contract']['version'] == '0'
    assert mdata.uns['reference']['mirna_database'] == 'mirbase' and mdata.uns['reference']['mirna_release'] == '22'
    provenance = mdata.uns['provenance']
    assert (provenance['image'], provenance['workflow_commit']) == ('gcfntnu/unitas:test', 'abc123')
    assert provenance['mirgff3']['mirGFF3'] == '1.2' and 'MAX_OFFSET 3' in provenance['mirgff3']['PLACEMENT']
    assert 'annotation matrix' in mdata.uns['route_counting']['multi_hits']
    assert 'count as one' in mdata.uns['route_counting']['identical_mature_sequences']


def test_unitas_delivered_tables_are_reproduced_from_the_object(built):
    """The delivered mir_counts.tsv and isomir_counts.tsv (links to UNITAS's tables) hold the same counts as the object."""
    base, mdata = built
    for export, name in ((smallrna_mudata.unitas_mir_counts, 'mir_counts.tsv'), (smallrna_mudata.unitas_isomir_counts, 'isomir_counts.tsv')):
        delivered = pd.read_csv(base / name, sep='\t', index_col=0)
        exported = export(mdata)
        assert list(exported.index) == list(delivered.index), name
        assert list(exported.columns) == list(delivered.columns), name
        np.testing.assert_allclose(exported.to_numpy(), delivered.to_numpy(dtype=float), rtol=1e-12, err_msg=name)


def test_a_read_unitas_lists_under_two_names_is_one_isomir_and_the_route_tables_still_come_back(tmp_path):
    """UNITAS can list one read under two names that resolve to the same mature (here let-7z-1-5p and let-7z-2-5p, both
    let-7z-5p): the object has one isomiR row for it, and its own tables are rebuilt from the route rows it keeps."""
    files = inputs(tmp_path, extra=[('let-7z-2-5p ', LET7[1:], {"+N0-3'": 0.5})])
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    var = mdata.mod['isomir'].var
    both = var[var['read'] == LET7[1:]]
    assert len(both) == 1 and both['route_name'].iloc[0].count(',') == 1
    np.testing.assert_allclose(_dense(mdata.mod['isomir'][:, both.index].X).ravel(), [4.5, 8.5])
    for export, name in ((smallrna_mudata.unitas_mir_counts, 'mir_counts.tsv'), (smallrna_mudata.unitas_isomir_counts, 'isomir_counts.tsv')):
        delivered, exported = pd.read_csv(tmp_path / name, sep='\t', index_col=0), export(mdata)
        assert list(exported.index) == list(delivered.index) and list(exported.columns) == list(delivered.columns), name
        np.testing.assert_allclose(exported.to_numpy(), delivered.to_numpy(dtype=float), rtol=1e-12, err_msg=name)


def test_the_isomir_table_export_sorts_samples_as_unitas_isomirtable_does(built):
    """unitas_isomirtable.py's pivot sorts the sample columns; the object keeps the sample sheet's order."""
    base, mdata = built
    exported = smallrna_mudata.unitas_isomir_counts(mdata[SAMPLES[::-1]].copy())
    assert list(exported.columns) == sorted(SAMPLES)
    delivered = pd.read_csv(base / 'isomir_counts.tsv', sep='\t', index_col=0)
    np.testing.assert_allclose(exported.to_numpy(), delivered.to_numpy(dtype=float), rtol=1e-12)


def switched(tmp_path):
    files = inputs(tmp_path, extra=EVIDENCE_9001, per_sample=switch_rows, labels={SWITCH_READ: SWITCH_LABELS})
    mdata = build_object(files)
    return tmp_path, mdata


def test_a_read_unitas_names_differently_per_sample_has_one_share_per_feature(tmp_path):
    """#554: the read UNITAS's tables list under miR-9001-5p in S1 and miR-9002-5p in S2 is split evenly in both samples;
    UNITAS's own tables are still reproduced from the route rows."""
    base, mdata = switched(tmp_path)
    assert smallrna_mudata.check(mdata) == []
    var, isomir = mdata.mod['isomir'].var, mdata.mod['isomir']
    rows = var[var['read'] == SWITCH_READ]
    assert sorted(rows['mirna']) == ['miR-9001-5p', 'miR-9002-5p'] and set(rows['weight']) == {0.5} and set(rows['route_hits']) == {2}
    np.testing.assert_allclose(_dense(isomir[:, rows.index].X), [[4.0, 4.0], [4.0, 4.0]])
    for export, name in ((smallrna_mudata.unitas_mir_counts, 'mir_counts.tsv'), (smallrna_mudata.unitas_isomir_counts, 'isomir_counts.tsv')):
        delivered, exported = pd.read_csv(base / name, sep='\t', index_col=0), export(mdata)
        np.testing.assert_allclose(exported.to_numpy(), delivered.loc[exported.index, exported.columns].to_numpy(dtype=float), rtol=1e-12)


def test_a_share_that_differs_between_samples_fails_validation(tmp_path):
    _, mdata = switched(tmp_path)
    isomir = mdata.mod['isomir']
    rows = np.flatnonzero((isomir.var['read'] == SWITCH_READ).to_numpy())
    X = isomir.X.tolil()
    X[0, rows[0]], X[0, rows[1]] = 6.0, 2.0  # S1 only: the read's total stays, its shares change
    isomir.X = sp.csr_matrix(X)
    assert any("share on a feature differs between samples" in e for e in smallrna_mudata.check(mdata))


def test_route_hits_below_hits_fail_validation(tmp_path):
    _, mdata = switched(tmp_path)
    assert "route_hits'] must be at least" in errors_after(mdata, lambda m: set_var(m, 'isomir', 'route_hits', m.mod['isomir'].var['route_hits'] * 0 + 1))


def test_route_rows_that_do_not_add_up_to_the_isomirs_fail_validation(fresh):
    isomir = fresh.mod['isomir']
    isomir.obsm['route_rows'] = isomir.obsm['route_rows'] * 2
    assert any('route_rows' in e for e in smallrna_mudata.check(fresh))


def test_reads_are_accounted_from_the_filter_reports(built):
    """#549: reads entering and leaving the filter per sample, what it discarded by reason, and the merged files."""
    _, mdata = built
    obs = mdata.obs
    assert obs['reads_sequenced'].tolist() == [135.0, 136.0] and obs['reads_filtered'].tolist() == [100.0, 101.0]
    discarded = mdata.obsm['filter_discarded']
    assert list(discarded.columns) == ['too_short', 'gcf_reagent_oligos'] and discarded.sum(axis=1).tolist() == [35.0, 35.0]
    assert mdata.uns['read_accounting']['filter'] == 'cutadapt'
    files = mdata.uns['sample_files']
    assert list(files['sample']) == SAMPLES and all(f.endswith('.fastq.gz') and '/' not in f for f in files['file'])


def test_fastp_reports_are_read_as_well(tmp_path):
    files = inputs(tmp_path, filter_name='fastp')
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    assert list(mdata.obsm['filter_discarded'].columns) == ['too_short_reads', 'low_quality_reads']


def test_without_a_filter_there_is_no_read_accounting(tmp_path):
    """filter.trim.quantifier: skip runs no filter: no reads_* columns, and uns['read_accounting'] says so."""
    files = dict(inputs(tmp_path), filter='none', filter_reports=[])
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    assert 'reads_sequenced' not in mdata.obs.columns and 'filter_discarded' not in mdata.obsm
    assert mdata.uns['read_accounting']['filter'] == 'none'


def test_a_filter_report_that_does_not_add_up_stops(tmp_path):
    files = inputs(tmp_path)
    report = json.loads(files['filter_reports'][0].read_text())
    report['read_counts']['output'] += 1
    files['filter_reports'][0].write_text(json.dumps(report))
    result = build_cli(files, tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'reads in, but' in result.stderr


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


def test_sample_ids_are_read_as_written(tmp_path):
    write_sheet(tmp_path / 'ids.tsv', samples=['007', '8'])
    assert list(smallrna_mudata.sample_obs(tmp_path / 'ids.tsv', ['007', '8']).index) == ['007', '8']


def test_build_stops_on_unresolved_samples(tmp_path):
    files = inputs(tmp_path)
    write_sheet(tmp_path / 'other.tsv', samples=['S1', 'S9'])
    result = build_cli(dict(files, sample_info=tmp_path / 'other.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "no row for samples ['S2']" in result.stderr and not (tmp_path / 'x.h5mu').exists()
    write_classes(tmp_path / 'classes.tsv', samples=['S1'])
    result = build_cli(dict(files, class_summary=tmp_path / 'classes.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'no classes for sample S2' in result.stderr
    write_sheet(tmp_path / 'nor1.tsv', drop_r1=True)
    result = build_cli(dict(files, sample_info=tmp_path / 'nor1.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'no R1 column' in result.stderr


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
    (lambda m: m.uns['reference'].__setitem__('dump', '/storage/dump'), "uns['reference'] holds a storage path"),
    (lambda m: m.mod['mirna'].__setattr__('X', np.asarray(m.mod['mirna'].layers['all_forms']).copy()), 'X must equal its default layer'),
    (lambda m: m.uns.__setitem__('mirna_default_layer', 'raw'), "uns['mirna_default_layer'] must name a layer"),
    (lambda m: set_var(m, 'isomir', 'mirna', ['unknown'] + list(m.mod['isomir'].var['mirna'][1:])), "var['mirna'] not in the mirna features"),
    (lambda m: set_var(m, 'mirna', 'accession', [None] + list(m.mod['mirna'].var['accession'][1:])), 'mirna: var has missing values'),
    (lambda m: setattr(m.mod['isomir'], 'X', np.asarray(m.mod['isomir'].X.todense())), 'isomir: X must be sparse'),
    (lambda m: set_var(m, 'isomir', 'hits', m.mod['isomir'].var['hits'] + 1), "var['hits'] must be the number of rows"),
    (lambda m: set_var(m, 'isomir', 'weight', m.mod['isomir'].var['weight'] * 0.5), "weights must add up to 1"),
    (lambda m: set_var(m, 'isomir', 'iso_5p', m.mod['isomir'].var['iso_5p'].fillna(0)), 'a row without placement has variant fields'),
    (lambda m: set_var(m, 'isomir', 'cigar', m.mod['isomir'].var['cigar'].where(m.mod['isomir'].var['placement'] != 'placed')),
     'a placed row has missing variant fields'),
    (lambda m: set_var(m, 'mirna', 'counted_in', ['none'] * m.mod['mirna'].n_vars), "var['counted_in'] must follow kind and route_reads"),
    (lambda m: set_var(m, 'mirna', 'hairpin_accessions', [''] * m.mod['mirna'].n_vars), "must list as many items"),
    (lambda m: set_var(m, 'mirna', 'hairpin_accessions', ['' if ',' not in h else a for h, a in  # one-hairpin rows without MI
                                                          zip(m.mod['mirna'].var['mirbase_hairpins'], m.mod['mirna'].var['hairpin_accessions'])]),
     "must list as many items"),
    (lambda m: set_var(m, 'mirna', 'mirbase_accession', ['MI0000001' if k == 'mature' else '' for k in m.mod['mirna'].var['kind']]),
     "var['mirbase_accession'] must be MIMAT"),
    (lambda m: set_var(m, 'mirna', 'mirbase_name', ['mmu-x'] * m.mod['mirna'].n_vars), 'an arm feature has a miRBase mature name'),
    (lambda m: set_var(m, 'mirna', 'mirbase_name', [''] * m.mod['mirna'].n_vars), 'every mature has its miRBase name'),
    (lambda m: set_obs(m, [m], 'libsize_mirna', 1), 'differs from the shared obs'),
    (lambda m: m.uns['reference'].pop('mirna_release'), "uns['reference'] must record"),
    (lambda m: m.uns['provenance'].pop('workflow_commit'), "lacks 'workflow_commit'"),
    (lambda m: m.uns.pop('library_sizes'), "uns lacks 'library_sizes'"),
    (lambda m: set_all_obs(m, 'reads_filtered', [1e9, 1e9]), 'reads must not grow'),
    (lambda m: m.obsm.__setitem__('filter_discarded', m.obsm['filter_discarded'] * 2), "obsm['filter_discarded'] and reads_filtered must add up"),
    (lambda m: m.uns['sample_files'].__setitem__('file', m.uns['sample_files']['file'][:1]), "uns['sample_files'] must list n_fastq files"),
    (lambda m: set_all_obs(m, 'donor', ['d1', '']), "obs['donor'] is reserved"),
    (lambda m: set_x(m, 'mirna', np.nan), 'mirna: X must be finite and non-negative'),
    (lambda m: set_x(m, 'isomir', -1.0), 'isomir: X must be finite and non-negative'),
    (lambda m: setattr(m.mod['mirna'], 'var_names', [m.mod['mirna'].var_names[0]] * 2 + list(m.mod['mirna'].var_names[2:])),
     'mirna: var_names must be unique'),
    (first_row_as_second, '(read, mirna) must be unique'),
    (lambda m: setattr(m.mod['mirna'], 'var', m.mod['mirna'].var.drop(columns='arm')), "mirna: var lacks ['arm']"),
    (lambda m: set_all_obs(m, 'R1', [None, 'x']), "obs['R1'] has missing values"),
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


def test_reference_paths_keep_only_their_names(built):
    _, mdata = built
    assert mdata.uns['reference']['dump'] == 'dump'
    assert not any(str(v).startswith('/') for v in mdata.uns['reference'].values())


def test_libsize_mirna_must_match_the_isomirs(fresh):
    change = lambda m: set_obs(m, [m, m.mod['mirna'], m.mod['isomir']], 'libsize_mirna', 1)
    assert "obs['libsize_mirna'] must be the sum" in errors_after(fresh, change)


def test_modality_order_and_a_mature_without_sequence_fail(fresh):
    reordered = mudata.MuData({'isomir': fresh.mod['isomir'], 'mirna': fresh.mod['mirna']})
    assert smallrna_mudata.check(reordered) == ["modalities must start with mirna, isomir; got ['isomir', 'mirna']"]
    var = fresh.mod['mirna'].var
    set_var(fresh, 'mirna', 'sequence', np.where(var.index == var.index[var['kind'] == 'mature'][0], '', var['sequence']))
    assert 'a mature feature without sequence or accession' in ' | '.join(smallrna_mudata.check(fresh))
