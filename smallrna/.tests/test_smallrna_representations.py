"""Analytical representations of the smallrna MuData object (#578, #695, smallrna/docs/analytical-representations.md):
the compositions of smallrna_representations.py and smallrna_processing.py, and the precursor-level measurements of
smallrna_processing.py, on the synthetic UNITAS object of test_smallrna_mudata.py, also written and read back, on
hand-changed copies of it and on hand-made tables. Needs mudata; skipped without it."""
import copy
from pathlib import Path
import re
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from test_smallrna_mudata import build_object, inputs, mirgenedb_object, refresh_geometry  # noqa: E402
from unitas_fixture import EVIDENCE_9001, H1, H9001, H9002, LET7, SAMPLES, SCRIPTS, SWITCH_LABELS, SWITCH_READ, switch_rows, tail_for  # noqa: E402

sys.path.insert(0, str(SCRIPTS))
import mirgff3  # noqa: E402
import smallrna_mudata  # noqa: E402
import smallrna_processing as proc  # noqa: E402
import smallrna_representations as rep  # noqa: E402
from smallrna_mudata import _dense  # noqa: E402

RULES = list(mirgff3.LAYER_RULES)
PLACED = list(rep.PLACED_RULES)
# the compositions, with the rules each takes
BUILDERS = {'isomir_usage': rep.isomir_usage, 'canonical_usage': rep.canonical_usage, 'processing_5p': proc.processing_5p,
            'processing_3p': proc.processing_3p, 'processing_joint': proc.processing_joint, 'tailing': proc.tailing, 'form_usage': proc.form_usage}
LAYERS = dict({b: PLACED for b in BUILDERS}, isomir_usage=RULES, form_usage=['all_forms'])
OFFSETS_3 = [proc.label(k) for k in range(-3, 4)]
# the fixed categories, in the order a parent's components have them; the others are observed and sorted
CATEGORIES = {'canonical_usage': rep.CANONICAL, 'processing_5p': OFFSETS_3, 'processing_3p': OFFSETS_3, 'tailing': proc.TAILS, 'form_usage': proc.FORMS}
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
    return [(b, layer) for b in BUILDERS for layer in LAYERS[b]]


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
    rank = list(CATEGORIES[builder]).index if builder in CATEGORIES else str
    assert keys == sorted(keys, key=lambda k: (k[0], rank(k[1]))) and list(parents.var_names) == sorted(parents.var_names)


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
        if builder == 'form_usage':  # the arm is a parent under all_forms, but a placed row is a form it cannot have
            with pytest.raises(rep.RepresentationError, match=r"form_usage: rows whose placement their feature's kind cannot have .*\['{}'\]"
                               .format(row.replace('|', r'\|'))):
                BUILDERS[builder](mdata, layer)
            continue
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


# Processing representations (#695, smallrna_processing.py). The fixture's miR-9002 is two identical miRBase hairpins;
# single_locus() keeps the first, so that it is the one hairpin with both arms annotated that the object ties to one
# locus. duplex_samples() puts reads at known ends on both of its arms.

def duplex_samples(sample):
    """In S1 the 5p arm's product is 0:+1 and the 3p arm's -1:0: both loop-side ends one base into the loop. In S2 the
    5p arm has two products of one count (a tie) and the 3p arm's product is +1:0."""
    five = [('miR-9002-5p ', H9002[12:35], {"+N0-3'": 10})]
    if sample == SAMPLES[0]:
        return five + [('miR-9002-3p ', H9002[55:78], {"+N0-3'": 10})]
    return five + [('miR-9002-5p ', H9002[11:34], {"+N0-3'": 10}), ('miR-9002-3p ', H9002[57:78], {"+N0-3'": 20})]


def single_locus(mdata, hairpin='miR-9002'):
    """A copy in which `hairpin` is the first of its miRBase hairpins only, with that one's locus."""
    mdata = mdata.copy()
    mirna = mdata.mod['mirna']
    table = mirna.uns['hairpins'].copy()
    at = table.index[table['hairpin'] == hairpin][0]
    first = {c: table.at[at, c].split(',')[0] for c in ('mirbase_hairpins', 'hairpin_accessions')}
    table.loc[at, list(first)] = list(first.values())
    mirna.uns['hairpins'] = table
    var = mirna.var.copy()
    on = (var['hairpins'].astype(str) == hairpin).to_numpy()
    for column, value in first.items():
        var[column] = var[column].astype(str).where(~on, value)
    mirna.var = var
    loci = mirna.uns['mirna_loci']
    mirna.uns['mirna_loci'] = loci[(loci['hairpin'] != hairpin) | (loci['mirbase_hairpin'] == first['mirbase_hairpins'])].reset_index(drop=True)
    assert smallrna_mudata.check(refresh_geometry(mdata)) == []
    return mdata


@pytest.fixture(scope='module')
def duplex(tmp_path_factory):
    return single_locus(build_object(inputs(tmp_path_factory.mktemp('duplex'), per_sample=duplex_samples)))


def pairs_on(mature, hairpins):
    """allowed_pairs() from the anchors the object stores for `mature` on `hairpins` (#704)."""
    return proc.allowed_pairs(mature, [(h, *smallrna_mudata.anchor(mature, h)) for h in hairpins], 3)


def test_the_possible_offsets_are_those_mirgff3_place_gives():
    """A read for every pair of 5' and 3' offsets of the window: where it lies in the hairpin, place() gives it exactly
    those offsets and allowed_pairs() lists the pair with the read's seed; where it does not, allowed_pairs() leaves
    the pair out. The matures lie 1 nt from the hairpin's start, 2 nt from its end, and in the middle."""
    rng = np.random.default_rng(695)
    hairpin = ''.join(rng.choice(list('ACGT'), 60))
    for mature in (hairpin[1:23], hairpin[36:58], hairpin[19:41]):
        found, at = pairs_on(mature, [hairpin]), hairpin.find(mature)
        for start in range(-3, 4):
            for end in range(-3, 4):
                begin, stop = at + start, at + len(mature) + end
                fits = begin >= 0 and stop <= len(hairpin)
                assert ((start, end) in found) == fits, (at, start, end)
                if fits:
                    placed = mirgff3.place(hairpin[begin:stop], mature, {'h': hairpin})
                    assert (placed.iso_5p, placed.iso_3p, placed.add) == (start, end, '')
                    assert found[(start, end)] == [hairpin[begin + 1:begin + 8]]
    assert {s for s, _ in pairs_on(hairpin[1:23], [hairpin])} == {-1, 0, 1, 2, 3}
    assert {e for _, e in pairs_on(hairpin[36:58], [hairpin])} == {-3, -2, -1, 0, 1, 2}


def test_a_joint_product_needs_both_ends_on_one_hairpin():
    """A mature on two hairpins, one with 3 bases before it and none after, the other the reverse: the 5' offset -3 and
    the 3' offset +3 are each possible, the product (-3, +3) is not."""
    rng = np.random.default_rng(6950)
    mature, flanks = (''.join(rng.choice(list('ACGT'), n)) for n in (22, 6))
    found = pairs_on(mature, [flanks[:3] + mature, mature + flanks[3:]])
    assert {s for s, _ in found} == set(range(-3, 4)) and {e for _, e in found} == set(range(-3, 4))
    assert (-3, 0) in found and (0, 3) in found and (-3, 3) not in found and (-1, 1) not in found


@pytest.mark.parametrize('layer', PLACED)
def test_components_the_layer_cannot_count_are_outside_the_universe(objects, layer):
    """Apart from the reference geometry (`possible`) and from an observed zero: under canonical every offset but 0,
    under canonical and templated every tail category but none, are zero by definition (`in_universe` False)."""
    rules = {'processing_5p': lambda c: layer != 'canonical' or c == '0', 'processing_3p': lambda c: layer != 'canonical' or c == '0',
             'tailing': lambda c: layer == 'templated_tails' or c == 'none'}
    for builder, rule in rules.items():
        components = BUILDERS[builder](objects['extended'], layer).mod['components']
        inside = components.var['in_universe'].to_numpy(dtype=bool)
        assert inside.tolist() == [rule(c) for c in components.var['component'].astype(str)], builder
        assert not components.X.toarray()[:, ~inside].any()
        if builder != 'tailing':  # the fixture's matures are far from their hairpins' ends: every offset possible
            assert components.var['possible'].all()


@pytest.mark.parametrize('name', ['plain', 'extended', 'written'])
def test_the_seed_of_a_5p_component_is_that_of_its_reads(objects, name):
    mdata = objects[name]
    components = proc.processing_5p(mdata).mod['components'].var
    assert components['possible'].all()  # the fixture's matures lie far from their hairpins' ends
    seeds = {(p, int(o)): s.split(',') for p, o, s in zip(components['parent'].astype(str), components['offset'], components['seed'].astype(str))}
    var = mdata.mod['isomir'].var
    rows = var[rep.eligible(var, 'templated_tails')]
    for read, mirna, offset in zip(rows['read'].astype(str), rows['mirna'].astype(str), rows['iso_5p'].astype(int)):
        assert read[1:8] in seeds[(mirna, offset)], (read, mirna)
    assert seeds[('let-7z-5p', 0)] == [LET7[1:8]] and len(seeds[('let-7z-5p', -3)]) == 2  # the two hairpins differ upstream


@pytest.mark.parametrize('layer', PLACED)
def test_the_joint_products_add_up_to_the_5p_and_3p_usage(objects, duplex, layer):
    for mdata in (objects['extended'], objects['written'], duplex):
        joint = proc.processing_joint(mdata, layer).mod['components']
        for builder, side in ((proc.processing_5p, 'iso_5p'), (proc.processing_3p, 'iso_3p')):
            marginal = builder(mdata, layer).mod['components']
            at = marginal.var_names.get_indexer(['{}|{}'.format(p, proc.label(o)) for p, o in zip(joint.var['parent'].astype(str), joint.var[side])])
            assert (at >= 0).all() and marginal.var['possible'].to_numpy()[at].all()
            np.testing.assert_allclose(_dense(joint.X) @ rep.grouping(at, marginal.n_vars), _dense(marginal.X), atol=1e-12)


def test_endpoint_usage_counts_the_reads_at_each_end(duplex):
    """The 3' offset is the templated end's: the AA-tailed read on miR-9002-3p ends at the mature's end."""
    five, three = proc.processing_5p(duplex).mod['components'], proc.processing_3p(duplex).mod['components']
    assert five[:, ['miR-9002-5p|-1', 'miR-9002-5p|0']].X.toarray().tolist() == [[0, 10], [10, 10]]
    assert three[:, ['miR-9002-5p|0', 'miR-9002-5p|+1']].X.toarray().tolist() == [[0, 10], [10, 10]]
    assert five[:, ['miR-9002-3p|-1', 'miR-9002-3p|0', 'miR-9002-3p|+1']].X.toarray().tolist() == [[10, 1.25, 0], [0, 1.5, 20]]
    assert three[:, 'miR-9002-3p|0'].X.toarray().ravel().tolist() == [11.25, 21.5]
    joint = proc.processing_joint(duplex).mod['components']
    assert list(joint.var_names[(joint.var['parent'] == 'miR-9002-5p').to_numpy()]) == ['miR-9002-5p|-1:0', 'miR-9002-5p|0:+1']
    assert joint.var.loc['miR-9002-5p|-1:0', ['iso_5p', 'iso_3p']].tolist() == [-1, 0]


def test_tail_categories():
    expected = {'': 'none', 'A': 'A', 'AAA': 'A', 'T': 'U', 'TT': 'U', 'C': 'other', 'GG': 'other', 'AT': 'mixed', 'CAG': 'mixed',
                'N': 'ambiguous', 'AN': 'ambiguous'}
    assert {t: proc.tail_category(t) for t in expected} == expected


@pytest.mark.parametrize('name', ['plain', 'extended', 'written'])
def test_tailing_divides_the_tailed_reads_and_none_is_the_templated_layer(objects, name):
    mdata = objects[name]
    mirna = mdata.mod['mirna']
    for layer in PLACED:
        components = proc.tailing(mdata, layer).mod['components']
        none = components[:, (components.var['component'] == 'none').to_numpy()]
        templated = _dense(mirna.layers['templated' if layer == 'templated_tails' else layer])
        np.testing.assert_allclose(none.X.toarray(), templated[:, mirna.var_names.get_indexer(none.var['parent'].astype(str))], atol=1e-12)
    tails = proc.tailing(mdata).mod['components']
    assert tails[:, 'miR-9002-3p|A'].X.toarray().ravel().tolist() == [1, 1]  # AA
    assert tails[:, 'let-7z-5p|{}'.format(proc.tail_category(tail_for(LET7, H1)))].X.toarray().ravel().tolist() == [3, 6]


def test_a_substituted_read_with_a_tail_is_substituted():
    rows = pd.DataFrame({'placement': ['placed', 'placed', 'placed', 'placed', 'beyond_limits', 'no_mature'],
                         'iso_snv': pd.array([0, 0, 1, 1, None, None], dtype='Int64'),
                         'iso_add3p': pd.array([0, 2, 0, 1, None, None], dtype='Int64')}, index=list('abcdef'))
    assert proc.form(rows).tolist() == ['templated', 'tailed', 'substituted', 'substituted', 'beyond_limits', 'no_mature']


def test_a_mismatch_in_the_last_three_bases_is_a_shorter_end_and_a_tail():
    """place() prefers no substitution: a read whose last base, or third-last, differs from the mature's is a templated
    end that many bases short plus a tail, so form() calls it tailed; a mismatch further in is a substitution. Only
    within the window: a read 3 bases short with a mismatch at its end stays substituted (a tail would leave -4), one 3
    bases long with a mismatch at its end is tailed at +2."""
    rng = np.random.default_rng(3)
    hairpin = ''.join(rng.choice(list('ACGT'), 80))
    mature = hairpin[20:42]
    other = lambda base: 'ACGT'[('ACGT'.index(base) + 1) % 4]  # noqa: E731
    reads = {position: mature[:position - 1] + other(mature[position - 1]) + mature[position:] for position in (22, 20, 19)}
    reads.update({'short': mature[:18] + other(mature[18]), 'long': mature + hairpin[42:44] + other(hairpin[44])})
    for position, expected in ((22, ('tailed', -1, 1)), (20, ('tailed', -3, 3)), (19, ('substituted', 0, 0)), ('short', ('substituted', -3, 0)),
                               ('long', ('tailed', 2, 1))):
        read = reads[position]
        placed = mirgff3.place(read, mature, {'h': hairpin})
        rows = pd.DataFrame({'placement': ['placed'], 'iso_snv': pd.array([int(placed.snv_pos > 0)], dtype='Int64'),
                             'iso_add3p': pd.array([len(placed.add)], dtype='Int64')}, index=['r'])
        assert (proc.form(rows).iloc[0], placed.iso_3p, len(placed.add)) == expected, position


@pytest.mark.parametrize('name', ['plain', 'extended', 'written'])
def test_form_usage_divides_all_forms_as_the_layers_do(objects, name):
    """templated is the templated layer, templated and tailed add up to the default layer, and the other forms are what
    the placed rules leave out of all_forms; an arm feature's reads are no_mature, the only form possible for it."""
    mdata = objects[name]
    mirna, result = mdata.mod['mirna'], proc.form_usage(mdata)
    components, parents = result.mod['components'], list(result.mod['parents'].var_names)
    part = {f: components[:, ['{}|{}'.format(p, f) for p in parents]].X.toarray() for f in proc.FORMS}
    layer = {k: _dense(mirna.layers[k])[:, mirna.var_names.get_indexer(parents)] for k in mirgff3.LAYER_RULES}
    np.testing.assert_allclose(part['templated'], layer['templated'], atol=1e-12)
    np.testing.assert_allclose(part['templated'] + part['tailed'], layer['templated_tails'], atol=1e-12)
    np.testing.assert_allclose(part['substituted'] + part['beyond_limits'] + part['no_mature'], layer['all_forms'] - layer['templated_tails'], atol=1e-12)
    kind = mirna.var['kind'].astype(str)
    expected = [(c in proc.MATURE_FORMS) == (kind[p] == 'mature') for p, c in zip(*(components.var[k].astype(str) for k in ('parent', 'component')))]
    assert components.var['possible'].tolist() == expected
    assert components[:, 'miR-9002-5p|substituted'].X.toarray().ravel().tolist() == [1.5, 3]
    if name != 'plain':
        assert components[:, ['let-7z-5p|beyond_limits', 'miR-9001-5p|beyond_limits']].X.toarray().tolist() == [[0.5, 4], [0.5, 4]]


def test_the_processing_representations_refuse_rules_they_are_not_defined_for(objects):
    for builder in (proc.processing_5p, proc.processing_3p, proc.processing_joint, proc.tailing, proc.arm_usage, proc.duplex_offsets):
        with pytest.raises(rep.RepresentationError, match='needs placed rows'):
            builder(objects['plain'], 'all_forms')
    with pytest.raises(rep.RepresentationError, match='the layer must be all_forms'):
        proc.form_usage(objects['plain'], 'templated_tails')


def identity_of(hairpins, matures, loci):
    """(hairpin_identity() table by hairpin, var with the reference geometry), as the writer computes them, from
    {hairpin: sequence}, {mature: (sequence, [hairpins])} and {hairpin: [(chromosome, start, strand)]}."""
    var = pd.DataFrame({'kind': 'mature', 'sequence': [s for s, _ in matures.values()], 'hairpins': [','.join(h) for _, h in matures.values()]},
                       index=list(matures))
    table = pd.DataFrame({'hairpin': list(hairpins), 'sequence': list(hairpins.values())})
    rows = [(h, chromosome, start, start + 79, strand) for h, places in loci.items() for chromosome, start, strand in places]
    loci = pd.DataFrame(rows, columns=['hairpin', 'chromosome', 'hairpin_start', 'hairpin_end', 'strand'])
    var = var.join(smallrna_mudata.reference_geometry(var, table, loci, 3))
    return smallrna_mudata.hairpin_identity(var, table['hairpin'], loci).set_index('hairpin'), var


def test_a_hairpin_that_holds_the_core_of_a_mature_listed_elsewhere_is_not_identifiable():
    """#701's shape: a paralog holds a mature's sequence but its last base, and the mature is listed on the other
    hairpin only. A placed read of the mature can come from either, so neither is identifiable. A hairpin that holds
    less than the core is."""
    rng = np.random.default_rng(701)
    seq = lambda n: ''.join(rng.choice(list('ACGT'), n))  # noqa: E731
    mature = seq(23)
    other = 'ACGT'.replace(mature[-1], '')[0]
    hairpins = {'mir-a-1': seq(7) + mature + seq(50), 'mir-a-2': seq(7) + mature[:22] + other + seq(50), 'mir-b': seq(10) + mature[:12] + seq(58),
                'mir-c': seq(80)}
    matures = {'miR-a-5p': (mature, ['mir-a-1']), 'miR-a-2-3p': (hairpins['mir-a-2'][58:80], ['mir-a-2']), 'miR-c-3p': (hairpins['mir-c'][55:77], ['mir-c'])}
    loci = {'mir-a-1': [('1', 100, '+')], 'mir-a-2': [('2', 100, '-')], 'mir-b': [('3', 100, '+')], 'mir-c': [('1', 900, '-')]}
    identity, var = identity_of(hairpins, matures, loci)
    assert identity['identifiable'].to_dict() == {'mir-a-1': False, 'mir-a-2': False, 'mir-b': True, 'mir-c': True}
    assert identity.loc['mir-a-2', ['matures', 'shares_with', 'reason']].tolist() == ['miR-a-2-3p', 'mir-a-1', 'shares a mature core']
    assert identity.loc['mir-a-1', ['matures', 'shares_with']].tolist() == ['miR-a-5p', 'mir-a-2']
    # in var: the paralog holds miR-a-5p's core; miR-a-2-3p's own core is on its hairpin only, which is not identifiable
    assert var[['shares_with', 'identity']].to_dict('index') == {'miR-a-5p': {'shares_with': 'mir-a-2', 'identity': 'shares a mature core'},
                                                                 'miR-a-2-3p': {'shares_with': '', 'identity': 'shares a mature core'},
                                                                 'miR-c-3p': {'shares_with': '', 'identity': 'identifiable'}}
    # identifiable is relative to the hairpins the reference represents: without the paralog, mir-a-1 is
    kept = ({k: v for k, v in table.items() if k != 'mir-a-2'} for table in (hairpins, loci))
    alone = dict(zip(['hairpins', 'loci'], kept))
    identity, var = identity_of(alone['hairpins'], {k: v for k, v in matures.items() if k != 'miR-a-2-3p'}, alone['loci'])
    assert identity.loc['mir-a-1', ['identifiable', 'shares_with']].tolist() == [True, ''] and var.at['miR-a-5p', 'identity'] == 'identifiable'


def test_hairpin_identity_of_the_fixture(objects):
    """let-7z-5p and the miR-9003 3p sequence are on two hairpins each; miR-9002 is two miRBase hairpins and miR-9004
    has loci on both strands: several loci. Two matures at one locus count it once; a hairpin without a locus is not
    identifiable either."""
    mirna = objects['plain'].mod['mirna']
    identity = proc.hairpin_identity(objects['plain']).set_index('hairpin')
    shared = 'shares a mature core'
    assert identity['reason'].to_dict() == {'let-7z-1': shared, 'let-7z-2': shared, 'miR-9001': '', 'miR-9002': 'several loci',
                                            'miR-9003a': shared, 'miR-9003b': shared, 'miR-9004': 'several loci'}
    assert identity['loci'].to_dict() == {'let-7z-1': 1, 'let-7z-2': 1, 'miR-9001': 1, 'miR-9002': 2, 'miR-9003a': 1, 'miR-9003b': 1, 'miR-9004': 2}
    # the matures' var['identity'] is that of their hairpins, the reasons of all of them
    identities = mirna.var.loc[mirna.var['kind'] == 'mature', 'identity'].to_dict()
    assert identities['miR-9001-5p'] == 'identifiable' and identities['let-7z-5p'] == shared
    assert {identities[m] for m in identity.loc['miR-9002', 'matures'].split(',')} == {'several loci'}
    mdata = objects['plain'].copy()
    loci = mdata.mod['mirna'].uns['mirna_loci']
    mdata.mod['mirna'].uns['mirna_loci'] = loci[loci['hairpin'] != 'miR-9001'].reset_index(drop=True)
    assert any("var['identity']" in e for e in smallrna_mudata.check(mdata))  # the stored identity no longer fits
    without = proc.hairpin_identity(refresh_geometry(mdata)).set_index('hairpin')
    assert without.loc['miR-9001', ['loci', 'identifiable', 'reason']].tolist() == [0, False, 'no locus']
    assert mdata.mod['mirna'].var.at['miR-9001-5p', 'identity'] == 'no locus'


def test_arm_usage_divides_an_identifiable_hairpins_count_by_arm(duplex):
    """miR-9001 (on the minus strand, no reads under the placed rules) has no 3p mature: that arm is not measured;
    miR-9002 has both. The other hairpins are not parents, with their reasons."""
    result = proc.arm_usage(duplex)
    components, parents = result.mod['components'], result.mod['parents']
    assert list(parents.var_names) == ['miR-9001', 'miR-9002']
    assert list(components.var_names) == ['miR-9001|5p', 'miR-9001|3p', 'miR-9002|5p', 'miR-9002|3p']
    assert components.var['possible'].tolist() == [True, False, True, True]
    assert components.var['matures'].tolist() == ['miR-9001-5p', '', 'miR-9002-5p', 'miR-9002-3p']
    mirna = duplex.mod['mirna']
    counts = _dense(mirna.layers['templated_tails'])[:, mirna.var_names.get_indexer(['miR-9001-5p', 'miR-9002-5p', 'miR-9002-3p'])]
    assert counts[:, 0].tolist() == [0, 0] and counts[:, 1:].tolist() == [[10, 11.25], [20, 21.5]]
    np.testing.assert_array_equal(components.X.toarray(), np.column_stack([counts[:, 0], np.zeros(2), counts[:, 1], counts[:, 2]]))
    np.testing.assert_array_equal(_dense(parents.X), np.column_stack([counts[:, 0], counts[:, 1] + counts[:, 2]]))
    assert parents.var.loc['miR-9001', ['chromosome', 'start', 'end', 'strand']].tolist() == ['1', 30000, 30089, '-']
    assert parents.var.loc['miR-9002', 'mirbase_hairpins'] == 'mmu-mir-9002-1'
    left_out = result.uns['not_identifiable'].set_index('hairpin')['reason'].to_dict()
    assert left_out == {'let-7z-1': 'shares a mature core', 'let-7z-2': 'shares a mature core', 'miR-9003a': 'shares a mature core',
                        'miR-9003b': 'shares a mature core', 'miR-9004': 'several loci'}


def test_arm_usage_records_as_the_compositions_do_and_writes(duplex, tmp_path):
    result, composition = proc.arm_usage(duplex, 'templated'), rep.canonical_usage(duplex, 'templated')
    assert set(result.uns) == set(composition.uns) | {'not_identifiable'} and result.uns['representation'] == 'arm_usage'
    for key in ('version', 'universe', 'contract', 'route', 'reference', 'obs_column_names'):
        assert result.uns[key] == composition.uns[key], key
    for holder in [result] + list(result.mod.values()):
        assert smallrna_mudata.same_values(holder.obs, duplex.obs)
    result.write(tmp_path / 'arm_usage.h5mu')
    back = mudata.read_h5mu(tmp_path / 'arm_usage.h5mu')
    for name in ('components', 'parents'):
        assert list(back.mod[name].var_names) == list(result.mod[name].var_names)
        np.testing.assert_array_equal(_dense(back.mod[name].X), _dense(result.mod[name].X))
    assert back.uns['not_identifiable'].astype(str).equals(result.uns['not_identifiable'].astype(str))


def test_duplex_offsets_of_the_dominant_products(duplex):
    """S1: both loop-side ends one base into the loop keep the annotated spacing (offset 0). S2: the 5p arm's two
    products of one count are a tie, both named, without offsets. Pooled, the products add up over the samples first.
    miR-9001, with one arm annotated, has no row."""
    table = proc.duplex_offsets(duplex).set_index('sample')
    assert table['hairpin'].tolist() == ['miR-9002', 'miR-9002']
    s1, s2 = table.loc['S1'], table.loc['S2']
    assert s1[['arm5p_mature', 'arm5p_product', 'arm5p_count', 'arm5p_total', 'arm5p_iso_5p', 'arm5p_iso_3p', 'arm5p_tied']].tolist() == \
        ['miR-9002-5p', '0:+1', 10, 10, 0, 1, False]
    assert s1[['arm3p_mature', 'arm3p_product', 'arm3p_count', 'arm3p_total', 'arm3p_iso_5p', 'arm3p_iso_3p']].tolist() == \
        ['miR-9002-3p', '-1:0', 10, 11.25, -1, 0]
    assert s1[['loop_offset', 'base_offset']].tolist() == [0, 0]
    assert s2[['arm5p_product', 'arm5p_count', 'arm5p_tied', 'arm3p_product']].tolist() == ['-1:0,0:+1', 10, True, '+1:0']
    assert s2[['arm5p_iso_5p', 'arm5p_iso_3p', 'loop_offset', 'base_offset']].isna().all()
    pooled = proc.duplex_offsets(duplex, pooled=True)
    assert pooled.loc[0, ['pool', 'samples', 'hairpin', 'arm5p_product', 'arm5p_count', 'arm5p_total', 'arm3p_product', 'arm3p_count', 'loop_offset',
                          'base_offset']].tolist() == ['all', 2, 'miR-9002', '0:+1', 20, 30, '+1:0', 20, 2, 0]
    # a pool per sample is the table per sample
    each = proc.duplex_offsets(duplex, pooled={'S1': 'b', 'S2': 'a'}).set_index('pool').loc[['b', 'a']]
    assert each['samples'].tolist() == [1, 1]
    pd.testing.assert_frame_equal(each.drop(columns='samples').reset_index(drop=True), table.reset_index(drop=True), check_names=False)
    with pytest.raises(rep.RepresentationError, match=r"a pool for each sample of the object and no other: missing \['S2'\], unknown \['S3'\]"):
        proc.duplex_offsets(duplex, pooled={'S1': 'a', 'S3': 'a'})
    with pytest.raises(rep.RepresentationError, match='pool names must be text'):
        proc.duplex_offsets(duplex, pooled={'S1': 1, 'S2': '1'})


def test_a_tie_is_counts_closer_than_the_tie_tolerance():
    """Shares summed in another order are tied; counts that differ by more than proc.TIE reads are not."""
    names = np.array(['0:0', '0:+1'])
    assert proc.dominant(np.array([0.1 + 0.2, 0.3]), names) == ('0:0,0:+1', 0.1 + 0.2, True)
    assert proc.dominant(np.array([99.99999995, 100.0]), names) == ('0:+1', 100.0, False)
    assert proc.dominant(np.array([0.0, 0.0]), names) == ('', 0.0, False)


def test_a_mature_annotated_on_its_second_copy_is_not_where_place_anchors_it(objects):
    """annotated_at() is the strand-relative offset of the annotated span; in the fixture it is where the mature's first
    copy lies, on both strands. A mature twice in a hairpin, annotated on its second copy, is not: duplex_offsets
    leaves such a hairpin out, as its offsets would be against the other copy."""
    mirna = objects['plain'].mod['mirna']
    sequence = dict(zip(mirna.uns['hairpins']['hairpin'], mirna.uns['hairpins']['sequence']))
    loci = mirna.uns['mirna_loci']
    for row in loci.itertuples(index=False):
        assert proc.annotated_at(row.start, row.end, row.hairpin_start, row.hairpin_end, row.strand) == \
            sequence[row.hairpin].find(mirna.var.at[row.mirna, 'sequence']), row
    assert set(loci['strand']) == {'+', '-'}
    rng = np.random.default_rng(7031)
    mature, a, b, c = (''.join(rng.choice(list('ACGT'), n)) for n in (22, 5, 10, 15))
    hairpin = a + mature + b + mature + c  # copies at 5 and 37; annotated on the second, minus strand at 1000..1073
    assert proc.annotated_at(1000 + len(c), 1000 + len(c) + 21, 1000, 1000 + len(hairpin) - 1, '-') == 37 != hairpin.find(mature)


def test_an_arm_without_reads_has_no_product_and_no_offsets(duplex):
    """Under the canonical rule miR-9002-5p has no reads: an arm total of zero, no product and NaN offsets, not zeros."""
    table = proc.duplex_offsets(duplex, 'canonical').set_index('sample')
    for sample in SAMPLES:
        row = table.loc[sample]
        assert row[['arm5p_total', 'arm5p_product', 'arm5p_count', 'arm5p_tied', 'arm3p_product']].tolist() == [0, '', 0, False, '0:0']
        assert row[['arm5p_iso_5p', 'arm5p_iso_3p', 'loop_offset', 'base_offset']].isna().all()


def test_the_precursor_builders_need_the_genome_loci_and_leave_the_object_as_it_was(duplex, tmp_path):
    before = state(duplex)
    proc.arm_usage(duplex), proc.duplex_offsets(duplex), proc.duplex_offsets(duplex, pooled=True)
    assert_same(before, state(duplex))
    mdata = mirgenedb_object(inputs(tmp_path))
    assert smallrna_mudata.check(mdata) == []
    for builder in (proc.arm_usage, proc.duplex_offsets):
        with pytest.raises(rep.RepresentationError, match=r"needs mod\['mirna'\].uns\['mirna_loci'\]"):
            builder(mdata)


# The representations doc's filters and sums (#704): its code, run on the object's file, against the builders.
DOC = Path(__file__).resolve().parents[1] / 'docs/analytical-representations.md'
EDGE = [(1, 40), (30, 2)]  # anchors of a mature 1 nt from one hairpin's start and 2 nt from another's end


def recipe(language):
    """The `language` code block of the doc's section on filters and sums."""
    section = DOC.read_text().split('\n## Without the builders: filters and sums\n')[1].split('\n## ')[0]
    return re.search(r'```{}\n(.*?)```'.format(language), section, re.S).group(1)


def recipe_matches(mdata, by_5p, possible, arms):
    """The recipe's results, as plain values, against the builders: `by_5p` {'<miRNA>|<offset>': counts per sample},
    `possible` {mature: {'5p': offsets, '3p': offsets, 'joint': [(iso_5p, iso_3p)]}} with an 'edge' mature of 22 nt at
    EDGE's anchors and, in a window of 8, a 'wide' one of 16 nt (#706 review: a pair without templated bases is not
    possible), and `arms` {'<hairpin>|<arm>': counts per sample}."""
    five, three = (getattr(proc, name)(mdata).mod['components'] for name in ('processing_5p', 'processing_3p'))
    keys = five.var['parent'].astype(str) + '|' + five.var['offset'].astype(int).astype(str)
    counts = dict(zip(keys, _dense(five.X).T.tolist()))
    assert set(by_5p) <= set(counts) and by_5p
    for key, values in counts.items():
        np.testing.assert_allclose(by_5p.get(key, [0.0] * len(values)), values, rtol=1e-12, atol=1e-9, err_msg=key)
    for comp, side in ((five, '5p'), (three, '3p')):
        expected = {}
        for parent, offset, ok in zip(comp.var['parent'].astype(str), comp.var['offset'].astype(int), comp.var['possible']):
            expected.setdefault(parent, [])
            if ok:
                expected[parent].append(offset)
        assert {n: sorted(possible[n][side]) for n in expected} == {n: sorted(v) for n, v in expected.items()}, side
    placements = proc.mature_placements(mdata)
    assert {n: sorted(map(tuple, possible[n]['joint'])) for n in placements} == {n: sorted(v) for n, v in placements.items()}
    mature = 'ACGT' * 5 + 'AC'
    edge = proc.allowed_pairs(mature, [('A' * a + mature + 'A' * b, a, b) for a, b in EDGE], 3)
    assert sorted(map(tuple, possible['edge']['joint'])) == sorted(edge) and (-3, 3) not in edge
    short = mature[:16]
    wide = proc.allowed_pairs(short, [('A' * a + short + 'A' * b, a, b) for a, b in EDGE], 8)
    assert sorted(map(tuple, possible['wide']['joint'])) == sorted(wide) and (8, -8) not in wide and (-1, 8) in wide
    arm = proc.arm_usage(mdata).mod['components']
    built = dict(zip(arm.var_names, _dense(arm.X).T.tolist()))
    assert set(arms) == {f for f, ok in zip(arm.var_names, arm.var['possible']) if ok} and arms
    for key, values in arms.items():
        np.testing.assert_allclose(values, built[key], rtol=1e-12, atol=1e-9, err_msg=key)


def test_the_documented_filters_and_sums_give_the_builders_results(objects, tmp_path):
    """#704: the doc's Python, on the object's file, gives processing_5p's counts, the possible offsets of processing_5p,
    processing_3p and processing_joint from var's anchors, and arm_usage's counts from var['identity']."""
    objects['extended'].write(tmp_path / 'object.h5mu')
    ns = {'path': str(tmp_path / 'object.h5mu')}
    exec(recipe('python'), ns)
    ns['anchors']['edge'], ns['lengths']['edge'] = EDGE, 22
    window = range(-3, 4)
    possible = {n: {'5p': [s for s in window if ns['possible'](n, iso_5p=s)], '3p': [e for e in window if ns['possible'](n, iso_3p=e)],
                    'joint': [(s, e) for s in window for e in window if ns['possible'](n, s, e)]} for n in ns['anchors']}
    ns['window'], ns['lengths']['edge'] = 8, 16
    possible['wide'] = {'joint': [(s, e) for s in range(-8, 9) for e in range(-8, 9) if ns['possible']('edge', s, e)]}
    by_5p = {'{}|{}'.format(m, int(o)): ns['by_5p'][(m, o)].tolist() for m, o in ns['by_5p'].columns}
    arms = {'{}|{}'.format(h, a): ns['arms'][(h, a)].tolist() for h, a in ns['arms'].columns}
    recipe_matches(objects['extended'], by_5p, possible, arms)


def test_the_documented_arm_recipe_stops_without_genome_loci(tmp_path):
    """#706 review: on an object from MirGeneDB every identity is empty, so the recipe stops, as arm_usage does, rather
    than give no hairpins."""
    mirgenedb_object(inputs(tmp_path)).write(tmp_path / 'mirgenedb.h5mu')
    with pytest.raises(ValueError, match='arm_usage needs the genome loci'):
        exec(recipe('python'), {'path': str(tmp_path / 'mirgenedb.h5mu')})
