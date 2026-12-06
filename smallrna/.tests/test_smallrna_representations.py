"""Analytical representations of the smallrna MuData object (#578 task 1, smallrna/docs/analytical-representations.md):
isomir_usage and canonical_usage on the synthetic UNITAS object of test_smallrna_mudata.py, also written and read back,
and on hand-changed copies of it. Needs mudata; skipped without it."""
import copy
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from test_smallrna_mudata import build_object, inputs  # noqa: E402
from unitas_fixture import EVIDENCE_9001, H1, H9001, LET7, SCRIPTS, SWITCH_LABELS, SWITCH_READ, switch_rows  # noqa: E402

sys.path.insert(0, str(SCRIPTS))
import mirgff3  # noqa: E402
import smallrna_mudata  # noqa: E402
import smallrna_representations as rep  # noqa: E402
from smallrna_mudata import _dense  # noqa: E402

RULES = list(mirgff3.LAYER_RULES)
BUILDERS = {'isomir_usage': rep.isomir_usage, 'canonical_usage': rep.canonical_usage}
# The fixture's reads (unitas_fixture.py): miR-9001-5p has none in the plain object. The extended object adds reads on
# it, a read 5 nt upstream of let-7z-5p (outside the window: beyond_limits) and a read shared half and half by
# miR-9002-5p (a non-templated tail: placed) and miR-9001-5p (outside the window), 8 reads in each sample.
FAR = H1[7:34]
SHARED_ON = {'miR-9002-5p': 'placed', 'miR-9001-5p': 'beyond_limits'}


@pytest.fixture(scope='module')
def objects(tmp_path_factory):
    """{plain, extended, written}: the fixture's object, one with a shared read and a read outside the window, and that
    one written to .h5mu and read back (text columns become categoricals)."""
    base = tmp_path_factory.mktemp('representations')
    plain = build_object(inputs(base / 'plain'))
    extended = build_object(inputs(base / 'extended', extra=EVIDENCE_9001 + [('let-7z-5p', FAR, {"+N0-3'": 0.5})], per_sample=switch_rows,
                                   labels={SWITCH_READ: SWITCH_LABELS}))
    extended.write(base / 'extended.h5mu')
    return {'plain': plain, 'extended': extended, 'written': mudata.read_h5mu(base / 'extended.h5mu')}


def cases():
    return [(b, layer) for b in BUILDERS for layer in RULES if not (b == 'canonical_usage' and layer == 'all_forms')]


def per_parent(result):
    """The components summed per parent, samples by the parents of result.mod['parents']."""
    components, parents = result.mod['components'], result.mod['parents']
    return _dense(components.X @ rep.grouping(parents.var_names.get_indexer(components.var['parent'].astype(str)), parents.n_vars))


@pytest.mark.parametrize('name', ['plain', 'extended', 'written'])
@pytest.mark.parametrize('builder, layer', cases())
def test_the_components_add_up_to_the_layer_per_parent_and_the_universe_per_sample(objects, name, builder, layer):
    mdata = objects[name]
    result = BUILDERS[builder](mdata, layer)
    mirna, components, parents = mdata.mod['mirna'], result.mod['components'], result.mod['parents']
    layer_counts = _dense(mirna.layers[layer])
    np.testing.assert_array_equal(_dense(parents.X), layer_counts[:, mirna.var_names.get_indexer(parents.var_names)])
    np.testing.assert_allclose(per_parent(result), _dense(parents.X), rtol=1e-12)
    np.testing.assert_allclose(np.asarray(components.X.sum(axis=1)).ravel(), layer_counts.sum(axis=1), rtol=1e-12)
    assert sp.issparse(components.X) and components.X.format == 'csr' and components.X.dtype == np.float64
    assert isinstance(parents.X, np.ndarray) and parents.X.dtype == np.float64
    keys = list(zip(components.var['parent'].astype(str), components.var['component'].astype(str)))
    assert keys == sorted(keys) and list(parents.var_names) == sorted(parents.var_names)


def test_isomir_usage_takes_the_rows_of_the_universe_as_they_are(objects):
    """X as it is: the shared read keeps its share (4 of 8) on its eligible miRNA, the other share is outside the
    default universe; fractional counts are not rounded. The components are the isomiRs, with their annotation."""
    mdata = objects['extended']
    isomir, result = mdata.mod['isomir'], rep.isomir_usage(mdata)
    components = result.mod['components']
    rows = np.flatnonzero(rep.eligible(isomir.var, 'templated_tails'))
    assert sorted(components.var_names) == sorted(isomir.var_names[rows])
    order = isomir.var_names.get_indexer(components.var_names)
    np.testing.assert_array_equal(_dense(components.X), _dense(isomir.X)[:, order])
    var = isomir.var.iloc[order].drop(columns=['read', 'mirna'])
    pd.testing.assert_frame_equal(components.var.drop(columns=['parent', 'component']), var)
    assert (components.var['component'] == isomir.var['read'].iloc[order]).all() and (components.var['parent'] == isomir.var['mirna'].iloc[order]).all()
    shared = '{}|miR-9002-5p'.format(SWITCH_READ)
    assert components[:, shared].X.toarray().ravel().tolist() == [4.0, 4.0] and components.var.loc[shared, 'weight'] == 0.5
    assert '{}|miR-9001-5p'.format(SWITCH_READ) not in components.var_names
    tail = components[:, (components.var['parent'] == 'miR-9002-3p').to_numpy()]
    assert sorted(tail.X.toarray()[0].tolist()) == [0.25, 1.0]
    everything = rep.isomir_usage(mdata, 'all_forms').mod['components']
    for mirna, placement in SHARED_ON.items():
        name = '{}|{}'.format(SWITCH_READ, mirna)
        assert everything[:, name].X.toarray().ravel().tolist() == [4.0, 4.0] and everything.var.loc[name, 'placement'] == placement


@pytest.mark.parametrize('layer', mirgff3.LAYER_RULES)
def test_identical_matures_have_one_parent(objects, layer):
    """UNITAS counts miR-9003a-3p's sequence under miR-9003b-3p: miR-9003a-3p (counted_in none) is no parent."""
    for builder in [b for b, l in cases() if l == layer]:
        result = BUILDERS[builder](objects['plain'], layer)
        assert 'miR-9003b-3p' in result.mod['parents'].var_names and 'miR-9003a-3p' not in result.mod['parents'].var_names
        assert 'miR-9003a-3p' not in set(result.mod['components'].var['parent'])


@pytest.mark.parametrize('layer', rep.PLACED_RULES)
def test_reads_without_placement_on_arms_or_substituted_are_in_no_placed_universe(objects, layer):
    mdata = objects['extended']
    var = mdata.mod['isomir'].var
    outside = {'{}|let-7z-5p'.format(FAR), '{}|miR-9001-5p'.format(SWITCH_READ)} | set(var.index[var['iso_snv'].fillna(0).to_numpy() == 1]) | \
        set(var.index[var['placement'] == 'no_mature'])
    assert len(outside) == 4
    result = rep.isomir_usage(mdata, layer)
    assert not outside & set(result.mod['components'].var_names)
    assert not {'miR-9001-3p', 'let-7z-1-3p'} & set(result.mod['parents'].var_names)
    # miR-9002-5p: the substituted read is out, the shared read's tailed share in templated_tails only
    canonical = rep.canonical_usage(mdata, layer).mod['components']
    expected = {'canonical': [[0, 0], [0, 0]], 'templated': [[0, 0], [0, 0]], 'templated_tails': [[0, 4], [0, 4]]}[layer]
    assert canonical[:, ['miR-9002-5p|canonical', 'miR-9002-5p|non_canonical']].X.toarray().tolist() == expected


def test_all_forms_has_the_arms_as_parents(objects):
    result = rep.isomir_usage(objects['extended'], 'all_forms')
    parents, components = result.mod['parents'], result.mod['components']
    arms = objects['extended'].mod['mirna'].var.index[objects['extended'].mod['mirna'].var['counted_in'] == 'all_forms']
    assert set(arms) <= set(parents.var_names) and 'miR-9003a-3p' not in parents.var_names
    assert _dense(parents[:, 'let-7z-1-3p'].X).ravel().tolist() == [0, 0]  # an arm without reads: a parent with zero
    arm = components[:, components.var['parent'] == 'miR-9001-3p']
    assert arm.n_vars == 1 and arm.var['placement'].tolist() == ['no_mature'] and arm.X.toarray().ravel().tolist() == [2, 2]


def test_canonical_usage_divides_the_layer_by_the_canonical_rule(objects):
    """canonical is the canonical rule's rows of the universe, non_canonical the others: the layer's difference, computed
    from the rows."""
    mdata = objects['written']
    mirna = mdata.mod['mirna']
    for layer in rep.PLACED_RULES:
        components = rep.canonical_usage(mdata, layer).mod['components']
        parents = components.var['parent'].astype(str)
        for category in rep.CANONICAL:
            part = components[:, (components.var['component'] == category).to_numpy()]
            expected = _dense(mirna.layers['canonical'])[:, mirna.var_names.get_indexer(part.var['parent'].astype(str))]
            if category == 'non_canonical':
                expected = _dense(mirna.layers[layer])[:, mirna.var_names.get_indexer(part.var['parent'].astype(str))] - expected
            np.testing.assert_allclose(part.X.toarray(), expected, atol=1e-12)
        assert (components.X.toarray() >= 0).all() and list(parents.unique()) == sorted(parents.unique())
    templated = rep.canonical_usage(mdata, 'templated').mod['components']
    assert templated[:, 'let-7z-5p|non_canonical'].X.toarray().ravel().tolist() == [4, 8]  # the 5' trimmed read
    canonical = rep.canonical_usage(mdata, 'canonical').mod['components']
    assert not canonical[:, (canonical.var['component'] == 'non_canonical').to_numpy()].X.toarray().any()


def test_a_parent_without_reads_has_its_categories_and_a_zero_total(objects):
    result = rep.canonical_usage(objects['plain'])
    components, parents = result.mod['components'], result.mod['parents']
    assert list(components.var_names[components.var['parent'] == 'miR-9001-5p']) == ['miR-9001-5p|canonical', 'miR-9001-5p|non_canonical']
    assert not components[:, components.var['parent'] == 'miR-9001-5p'].X.toarray().any()
    assert _dense(parents[:, 'miR-9001-5p'].X).ravel().tolist() == [0, 0]
    assert components.n_vars == 2 * parents.n_vars
    usage = rep.isomir_usage(objects['plain'])
    assert 'miR-9001-5p' in usage.mod['parents'].var_names and 'miR-9001-5p' not in set(usage.mod['components'].var['parent'])


def test_canonical_usage_refuses_all_forms_and_a_layer_that_is_no_rule(objects):
    with pytest.raises(rep.RepresentationError, match='canonical_usage needs placed rows'):
        rep.canonical_usage(objects['plain'], 'all_forms')
    with pytest.raises(rep.RepresentationError, match="no layer rule 'vsd'"):
        rep.isomir_usage(objects['plain'], 'vsd')


def test_an_invalid_object_stops_the_build(objects):
    """A placed row with a missing variant field breaks the contract: the validator stops the build."""
    mdata = objects['plain'].copy()
    var = mdata.mod['isomir'].var.copy()
    var.loc[var.index[(var['placement'] == 'placed').to_numpy()][0], 'iso_5p'] = pd.NA
    mdata.mod['isomir'].var = var
    for builder in BUILDERS.values():
        with pytest.raises(smallrna_mudata.ContractError, match='a placed row has missing variant fields'):
            builder(mdata)


def test_rows_and_features_in_another_order_give_the_same_result(objects):
    mdata, shuffled = objects['extended'], objects['extended'].copy()
    rng = np.random.default_rng(578)
    for name in ('isomir', 'mirna'):
        shuffled.mod[name] = shuffled.mod[name][:, rng.permutation(shuffled.mod[name].n_vars)].copy()
    assert smallrna_mudata.check(shuffled) == []
    for builder, layer in cases():
        a, b = BUILDERS[builder](mdata, layer), BUILDERS[builder](shuffled, layer)
        for name in ('components', 'parents'):
            pd.testing.assert_frame_equal(a.mod[name].var, b.mod[name].var)
            np.testing.assert_array_equal(_dense(a.mod[name].X), _dense(b.mod[name].X))


def test_dropping_components_leaves_the_parent_totals(objects):
    result = rep.isomir_usage(objects['extended'])
    totals = _dense(result.mod['parents'].X).copy()
    kept = (result.mod['components'].var['iso_5p'] == 0).to_numpy(dtype=bool)
    result.mod['components'] = result.mod['components'][:, kept].copy()
    result.update()
    np.testing.assert_array_equal(_dense(result.mod['parents'].X), totals)
    assert (per_parent(result) <= totals + 1e-12).all() and (per_parent(result) < totals).any()


def state(mdata):
    """Everything of an object a build could change, copied."""
    return {'obs': mdata.obs.copy(), 'uns': copy.deepcopy(dict(mdata.uns)),
            'mod': {name: {'obs': mod.obs.copy(), 'var': mod.var.copy(), 'X': _dense(mod.X).copy(), 'uns': copy.deepcopy(dict(mod.uns)),
                           'layers': {k: _dense(v).copy() for k, v in mod.layers.items() if k is not None}} for name, mod in mdata.mod.items()}}


def assert_same(a, b):
    if isinstance(a, dict):
        assert set(a) == set(b)
        for key in a:
            assert_same(a[key], b[key])
    elif isinstance(a, pd.DataFrame):
        pd.testing.assert_frame_equal(a, b)
    elif isinstance(a, np.ndarray):
        np.testing.assert_array_equal(a, b)
    else:
        assert a == b


def test_the_object_is_not_changed(objects):
    """Neither by the build nor through the result: its X, var, obs and uns are copies."""
    mdata = objects['extended']
    before = state(mdata)
    results = [BUILDERS[b](mdata, layer) for b, layer in cases()]
    assert_same(before, state(mdata))
    for result in results:
        for mod in result.mod.values():
            if sp.issparse(mod.X):
                mod.X.data[:] += 1
            else:
                mod.X += 1
            mod.var.iloc[0, 0] = 'changed'
            mod.obs.iloc[0, 0] = 'changed'
        result.obs.iloc[0, 0] = 'changed'
        result.uns['reference']['mirna_release'] = 'changed'
        result.uns['contract']['version'] = 'changed'
    assert_same(before, state(mdata))


def by_offset(rows):
    """Components by 5' offset, indexed by the rows' IDs as compose() requires."""
    return rows['iso_5p'].astype(str)


OFFSETS = ['-1', '0', '1']


def test_a_row_without_a_component_or_outside_the_categories_stops_the_build(objects):
    """However small its count: a lost row is named before anything is summed, not left to the sum check's tolerance."""
    mdata, trimmed = objects['plain'], '{}|let-7z-5p'.format(LET7[1:])
    whole = rep.compose(mdata, 'templated', 'test', by_offset, categories=OFFSETS)
    assert list(whole.mod['components'].var_names[:3]) == ['let-7z-5p|-1', 'let-7z-5p|0', 'let-7z-5p|1']
    for lost in (None, np.nan, pd.NA):
        with pytest.raises(rep.RepresentationError, match=r"test: rows without a component: \['{}'\]".format(trimmed)):
            rep.compose(mdata, 'templated', 'test', lambda rows: by_offset(rows).where(rows.index != trimmed, lost))
    with pytest.raises(rep.RepresentationError, match=r"test: rows whose component is not one of \['1', '-1'\]: \['{}\|let-7z-5p'".format(LET7)):
        rep.compose(mdata, 'templated', 'test', by_offset, categories=['1', '-1'])


def test_the_components_are_paired_with_their_rows_by_id(objects):
    """A callback may return its rows in another order; one that loses their IDs, misses a row, names one twice or names
    another stops the build."""
    mdata = objects['plain']
    expected = rep.compose(mdata, 'templated', 'test', by_offset, categories=OFFSETS)
    for reorder in (lambda labels: labels[::-1], lambda labels: labels.sort_values()):
        result = rep.compose(mdata, 'templated', 'test', lambda rows: reorder(by_offset(rows)), categories=OFFSETS)
        pd.testing.assert_frame_equal(result.mod['components'].var, expected.mod['components'].var)
        np.testing.assert_array_equal(result.mod['components'].X.toarray(), expected.mod['components'].X.toarray())
    assert result.mod['components'][:, 'let-7z-5p|1'].X.toarray().ravel().tolist() == [4, 8]  # the trimmed read's, not a sorted neighbour's
    broken = {'positions': lambda labels: labels.reset_index(drop=True), 'missing': lambda labels: labels.iloc[1:],
              'named twice': lambda labels: pd.concat([labels, labels.iloc[:1]]),
              'not rows of it': lambda labels: pd.concat([labels, pd.Series(['0'], index=['ACGT|let-7z-5p'])])}
    for what, change in broken.items():
        with pytest.raises(rep.RepresentationError, match='test: the components must be given by row ID') as error:
            rep.compose(mdata, 'templated', 'test', lambda rows: change(by_offset(rows)), categories=OFFSETS)
        assert {'positions': 'not rows of it [0, 1, 2]', 'missing': 'missing [', 'named twice': 'named twice [',
                'not rows of it': "not rows of it ['ACGT|let-7z-5p']"}[what] in str(error.value), what


def test_the_sum_check_stops_sums_that_differ_from_the_layer(objects, monkeypatch):
    """The last guard, behind the validator, which already compares the layers with the rows: here it is switched off
    and a layer value changed."""
    mdata = objects['plain'].copy()
    layer = np.asarray(mdata.mod['mirna'].layers['templated']).copy()
    layer[0, mdata.mod['mirna'].var_names.get_loc('let-7z-5p')] += 0.5
    mdata.mod['mirna'].layers['templated'] = layer
    monkeypatch.setattr(smallrna_mudata, 'validate', lambda mdata: None)
    with pytest.raises(rep.RepresentationError, match=r"test: the components of 1 parent\(s\) do not add up to their count in "
                                                      r"layers\['templated'\]: \['let-7z-5p'\]"):
        rep.compose(mdata, 'templated', 'test', by_offset, categories=OFFSETS)


def placed_on_an_arm(mdata):
    """A copy whose read on the arm feature miR-9001-3p (counted_in all_forms) is marked placed as that arm's exact
    sequence, its layers summed again: the validator does not compare placement with the feature's kind."""
    mdata = mdata.copy()
    var = mdata.mod['isomir'].var.copy()
    row = var.index[(var['placement'] == 'no_mature').to_numpy()][0]
    var.loc[row, ['placement', 'variant', 'iso_add3p_nt', 'iso_snv_region', 'iso_snv_ref', 'iso_snv_alt']] = ['placed', 'NA', '', '', '', '']
    var.loc[row, ['iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv', 'iso_snv_pos']] = 0
    mdata.mod['isomir'].var = var
    layers = smallrna_mudata.layer_sums(mdata.mod['isomir'], mdata.mod['mirna'].var_names)
    for name, values in layers.items():
        mdata.mod['mirna'].layers[name] = values
    mdata.mod['mirna'].X = layers[mirgff3.DEFAULT_LAYER].copy()
    return mdata, row


def test_a_row_the_layer_counts_on_a_feature_that_is_no_parent_stops_the_build(objects):
    """Leaving it out would lose its counts unseen: the sum check covers the parents only."""
    mdata, row = placed_on_an_arm(objects['extended'])
    assert row == '{}|miR-9001-3p'.format(H9001[60:81]) and smallrna_mudata.check(mdata) == []
    assert _dense(mdata.mod['mirna'][:, 'miR-9001-3p'].layers['templated_tails']).ravel().tolist() == [2, 2]
    for builder, layer in cases():
        if layer == 'all_forms':  # the arm is a parent there
            assert row in BUILDERS[builder](mdata, layer).mod['components'].var_names
            continue
        with pytest.raises(rep.RepresentationError, match=r"layer '{}' counts isomiR rows on features that are no parent under it "
                                                          r"\(counted_in not all\): \['{}'\] on \['miR-9001-3p'\]".format(layer, row.replace('|', r'\|'))):
            BUILDERS[builder](mdata, layer)


def test_a_component_has_one_annotation(objects):
    def by_parent(rows):
        return pd.DataFrame({'component': 'all', 'read': rows['read'].to_numpy()}, index=rows.index)

    with pytest.raises(rep.RepresentationError, match='a component whose rows have different annotations'):
        rep.compose(objects['plain'], 'templated_tails', 'test', by_parent)


def test_the_result_records_its_universe_and_the_objects_samples_and_reference(objects, tmp_path):
    """And it writes to .h5mu and reads back as it was."""
    mdata = objects['written']
    result = rep.canonical_usage(mdata, 'templated')
    assert {k: result.uns[k] for k in ('representation', 'version', 'universe')} == {
        'representation': 'canonical_usage', 'version': 1, 'universe': {'layer': 'templated', 'rule': mirgff3.LAYER_RULES['templated']}}
    for key in ('contract', 'route', 'reference', 'obs_column_names'):
        assert result.uns[key] == mdata.uns[key], key
    for holder in [result] + list(result.mod.values()):
        assert smallrna_mudata.same_values(holder.obs, mdata.obs)
    assert list(result.obs.columns) == list(mdata.obs.columns) and 'Ratio 260%2F280' in result.obs.columns
    parents = result.mod['parents']
    pd.testing.assert_frame_equal(parents.var, mdata.mod['mirna'].var.loc[parents.var_names])
    result.write(tmp_path / 'canonical_usage.h5mu')
    back = mudata.read_h5mu(tmp_path / 'canonical_usage.h5mu')
    for name in ('components', 'parents'):
        assert list(back.mod[name].var_names) == list(result.mod[name].var_names)
        np.testing.assert_array_equal(_dense(back.mod[name].X), _dense(result.mod[name].X))
    assert back.uns['universe'] == result.uns['universe'] and back.uns['reference'] == result.uns['reference'] and back.uns['version'] == 1
