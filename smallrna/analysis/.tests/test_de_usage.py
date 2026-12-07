"""The DE engine's isomir and usage model types (#566): smallrna/analysis/scripts/de.R on a synthetic object and its
representations, written as representation.py writes them (smallrna/docs/analytical-representations.md; that
test_representation.py checks the script against). Parents have negative binomial totals and per-sample Dirichlet
shares over their components; a planted usage change moves a non-dominant component's share in `treated`. Needs mudata
and DE_RSCRIPT, as test_de_engine.py."""
import csv
import hashlib
import json
import math
import os
import subprocess

import numpy as np
import pytest

mudata = pytest.importorskip('mudata')
import anndata as ad  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from test_de_engine import DEFAULTS, ENGINE, between, needs_r, paired, write_object  # noqa: E402

PARENTS = 40
NAMES = {'isomir': 'isomir_usage', 'canonical': 'canonical_usage'}
LAYER = 'templated_tails'


def simulate(design, changed=(), shift=2.0, seed=3):
    """{parent: components by samples} of integer counts. Every parent but the special ones has 2-5 components, the first
    dominant. Special: mir-single (one component), mir-rare (a total of 0-2 reads), mir-drop (a third component of one
    read in two samples, which every filter drops) and mir-canonical-only (one component with reads, so canonical alone
    under canonical_usage). A parent of `changed` has its second component's odds multiplied by 2**shift in `treated`."""
    rng = np.random.default_rng(seed)
    subjects = sorted({d[2] for d in design})
    effect = {s: rng.normal(0, 0.3, PARENTS) for s in subjects}
    out = {}
    for i in range(PARENTS):
        k = 2 + i % 4
        base = np.sort(rng.dirichlet(np.ones(k) * 2))[::-1]
        mu = rng.lognormal(6, 0.8)
        table = []
        for sample, condition, subject, _ in design:
            shares = rng.dirichlet(base * 150)
            if f'mir-{i}' in changed and condition == 'treated':
                odds = shares / (1 - shares)
                odds[1] *= 2 ** shift
                shares[1] = odds[1] / (1 + odds[1])
                rest = np.delete(np.arange(k), 1)
                shares[rest] = shares[rest] / shares[rest].sum() * (1 - shares[1])
            total = rng.negative_binomial(10, 10 / (10 + mu * math.exp(effect[subject][i])))
            table.append(rng.multinomial(total, shares))
        out[f'mir-{i}'] = np.array(table, dtype=float).T
    n = len(design)
    out['mir-single'] = rng.poisson(300, (1, n)).astype(float)
    out['mir-rare'] = np.vstack([rng.integers(0, 2, n), np.zeros(n)]).astype(float)
    drop = rng.poisson([[400], [200]], (2, n)).astype(float)
    out['mir-drop'] = np.vstack([drop, np.where(np.arange(n) < 2, 1.0, 0.0)])
    out['mir-canonical-only'] = np.vstack([rng.poisson(250, n), np.zeros(n)]).astype(float)
    return out


def write_usage(path, design, edit=None, **simulation):
    """The miRNA tables of `design` (as test_de_engine.write_data writes them, for write_object) with the parents' totals
    as their counts, the arms with zeros; returns the components {parent: components by samples}, changed by `edit`
    (a function of them) first."""
    components = simulate(design, **simulation)
    components = edit(components) if edit else components
    path.mkdir(parents=True, exist_ok=True)
    with open(path / 'sample_info.tsv', 'w') as fh:
        fh.write('Sample_ID\tSample_Group\tsubject\tbatch\n' + ''.join('\t'.join(d) + '\n' for d in design))
    parents = sorted(components)
    with open(path / 'mir_counts.tsv', 'w') as fh:
        fh.write('mirna_id\t' + '\t'.join(d[0] for d in design) + '\n')
        for parent in parents:
            fh.write(parent + '\t' + '\t'.join(f'{v:g}' for v in components[parent].sum(axis=0)) + '\n')
        for arm in ('arm-1-5p', 'arm-2-3p'):
            fh.write(arm + '\t' + '\t'.join('0' for _ in design) + '\n')
    with open(path / 'mir_features.tsv', 'w') as fh:
        fh.write('mirna_id\tcounted_in\n' + ''.join(f'{p}\tall\n' for p in parents) + 'arm-1-5p\tall_forms\narm-2-3p\tall_forms\n')
    return components


def write_representation(data, components, composition, path=None, order=None, without_parent=None, source=None, drop=None,
                         more_reads=None):
    """The representation of composition `composition` of data's object (written first), as representation.py writes
    it: components (CSR; var parent and component) and parents (the totals; the parents' var of the object), obs copied
    from the object, uns with the name, universe and source (MD5 and layer). For the checks: the samples in `order`
    (positions), a parent left out of mod['parents'], `source` updating uns['source'], a parent left out of both
    modalities (`drop`), or a parent whose total in the first sample has five reads more (`more_reads`)."""
    object_path = data / 'unitas.h5mu'
    mdata = mudata.read_h5mu(object_path)
    parents = [p for p in sorted(components) if p != drop]
    rows, var = [], []
    for parent in parents:
        table = components[parent]
        if composition == 'isomir':
            for j, row in enumerate(table):
                rows.append(row)
                var.append((f'r{j}|{parent}', parent, f'r{j}'))
        else:
            rows += [table[0], table[1:].sum(axis=0)]
            var += [(f'{parent}|canonical', parent, 'canonical'), (f'{parent}|non_canonical', parent, 'non_canonical')]
    component_var = pd.DataFrame([v[1:] for v in var], index=[v[0] for v in var], columns=['parent', 'component'])
    order = list(range(mdata.n_obs)) if order is None else order
    listed = [p for p in parents if p != without_parent]
    totals = np.array([components[p].sum(axis=0) for p in listed]).T[order]
    if more_reads:
        totals[0, listed.index(more_reads)] += 5
    obs = mdata.obs.iloc[order].copy()
    out = mudata.MuData({'components': ad.AnnData(X=sp.csr_matrix(np.array(rows).T[order]), obs=obs.copy(), var=component_var),
                         'parents': ad.AnnData(X=totals, obs=obs.copy(), var=mdata.mod['mirna'].var.loc[listed].copy())})
    out.obs = obs
    out.uns.update(representation=NAMES[composition], version=1, universe={'layer': LAYER, 'rule': 'placed, without substitutions'},
                   source={'md5': hashlib.md5(object_path.read_bytes()).hexdigest(), 'layer': LAYER, **(source or {})})
    path = path or data / 'representations' / f'{composition}.h5mu'
    path.parent.mkdir(parents=True, exist_ok=True)
    out.write(path)
    return path


def setup(tmp_path, design=None, edit=None, **simulation):
    """data with its object and both representations; returns (data, components)."""
    data = tmp_path / 'd'
    components = write_usage(data, design or paired(), edit=edit, **simulation)
    write_object(data)
    for composition in NAMES:
        write_representation(data, components, composition)
    return data, components


def run(data, out='out', type='usage', composition='DEFAULT', representation=True, parents=None, raw=None, **model):
    """de.R on data's object: type `type` (usage: with --composition=isomir unless given, None leaves it out, and with
    --parents unless False), the model over DEFAULTS (a value None drops the flag); `representation`: True for the type's
    file in data/representations, a path, or None."""
    if composition == 'DEFAULT':
        composition = 'isomir' if type == 'usage' else None
    flags = {**DEFAULTS, 'type': type, 'ref_level': 'control', 'composition': composition, **model}
    if representation is True:
        representation = None if type == 'mirna' else data / 'representations' / f"{composition or 'isomir'}.h5mu"
    if parents is None and type == 'usage':
        parents = data / out / 'parents.tsv'
    results = data / out / ('components.tsv' if type == 'usage' else 'results.tsv')
    args = raw if raw is not None else (
        [f'--name=m', f'--object={data}/unitas.h5mu'] + ([f'--representation={representation}'] if representation else [])
        + [f'--results={results}'] + ([f'--parents={parents}'] if parents else [])
        + [f'--volcano={data}/{out}/volcano.pdf', f'--record={data}/{out}/record.json']
        + [f'--{k}={v}' for k, v in sorted(flags.items()) if v is not None])
    result = subprocess.run([os.environ['DE_RSCRIPT'], str(ENGINE)] + args, cwd=data, capture_output=True, text=True, timeout=300)
    return result.returncode, result.stderr


def table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def record(data, out='out'):
    with open(data / out / 'record.json') as fh:
        return json.load(fh)


def log_odds(y, n):
    return np.log2((y + 0.5) / (np.maximum(n - y, 0) + 0.5))


# --- isomiR abundance -----------------------------------------------------------------------------------------------

@needs_r
def test_isomir_models_test_the_components_with_the_mirna_models_library_sizes_and_factors(tmp_path):
    data, components = setup(tmp_path)
    assert run(data, out='mirna', type='mirna')[0] == 0
    code, err = run(data, type='isomir')
    assert code == 0, err
    mirna, isomir = record(data, 'mirna'), record(data)
    assert isomir['library_size'] == mirna['library_size'] and isomir['norm_factors'] == mirna['norm_factors']
    assert isomir['features']['mirna']['kept_for_normalization'] == mirna['features']['tested']
    assert isomir['type'] == 'isomir' and 'composition' not in isomir and 'voomLmFit' in isomir['method']
    path = data / 'representations' / 'isomir.h5mu'
    assert isomir['input']['representation'] == {'path': str(path), 'resolved': str(path), 'md5': hashlib.md5(path.read_bytes()).hexdigest(),
                                                 'name': 'isomir_usage', 'source_md5': mirna['input']['object']['md5'], 'layer': LAYER}
    rows = table(data / 'out' / 'results.tsv')
    assert list(rows[0]) == ['contrast', 'component', 'parent', 'logFC', 'AveExpr', 't', 'P.Value', 'adj.P.Val', 'significant']
    assert all(r['component'].endswith('|' + r['parent']) for r in rows)
    assert len(rows) == isomir['features']['tested'] < sum(len(c) for c in components.values())  # the filter removed some
    assert 'r2|mir-drop' not in {r['component'] for r in rows}
    assert (data / 'out' / 'volcano.pdf').read_bytes()[:4] == b'%PDF'


# --- usage ----------------------------------------------------------------------------------------------------------

@needs_r
@pytest.mark.parametrize('composition', ['isomir', 'canonical'])
def test_usage_models_list_every_parent_and_their_tested_components(tmp_path, composition):
    data, components = setup(tmp_path)
    code, err = run(data, composition=composition)
    assert code == 0, err
    rec = record(data)
    parents = table(data / 'out' / 'parents.tsv')
    tested = table(data / 'out' / 'components.tsv')
    assert list(parents[0]) == ['contrast', 'parent', 'status', 'components_tested', 'P.Value', 'adj.P.Val', 'significant', 'top_component', 'top_logFC']
    assert list(tested[0]) == ['contrast', 'component', 'parent', 'logFC', 'AveExpr', 't', 'P.Value']
    assert sorted(p['parent'] for p in parents) == sorted(components)
    status = {p['parent']: p['status'] for p in parents}
    assert status['mir-rare'] == 'not testable: no component kept'
    assert status['mir-single'] == status['mir-canonical-only'] == 'not testable: one component kept'
    assert status['mir-drop'] == 'tested'
    for p in parents:
        if p['status'] != 'tested':
            assert p['components_tested'] == '0' and {p[k] for k in ('P.Value', 'adj.P.Val', 'significant', 'top_component', 'top_logFC')} == {'NA'}
    per_parent = {name: sum(1 for c in tested if c['parent'] == name) for name in components}
    assert all(int(p['components_tested']) == per_parent[p['parent']] for p in parents)
    if composition == 'canonical':
        assert {c['component'].rsplit('|', 1)[1] for c in tested} == {'canonical'} and set(per_parent.values()) <= {0, 1}
    else:
        assert 'r2|mir-drop' not in {c['component'] for c in tested} and per_parent['mir-drop'] == 2
    assert rec['type'] == 'usage' and rec['composition'] == composition and rec['input']['representation']['name'] == NAMES[composition]
    assert rec['testing']['family'].startswith('the tested parents of one contrast') and 'log odds' in rec['method']
    assert rec['norm_factors'].startswith('not used') and rec['features']['parents'] == len(components)
    assert rec['features']['parents_not_testable'] == {'not testable: no component kept': 1, 'not testable: one component kept': 2}
    assert (data / 'out' / 'volcano.pdf').read_bytes()[:4] == b'%PDF'


@needs_r
def test_the_denominator_is_the_parents_total_not_the_kept_components(tmp_path):
    """mir-drop's third component is filtered out; its read still counts in N. Without block or covariates, AveExpr is
    the mean log odds and logFC the difference of the groups' means."""
    data, components = setup(tmp_path)
    assert run(data)[0] == 0
    rows = {r['component']: r for r in table(data / 'out' / 'components.tsv')}
    groups = np.array([d[1] for d in paired()])
    table_ = components['mir-drop']
    for j in (0, 1):
        y, total, kept = table_[j], table_.sum(axis=0), table_[:2].sum(axis=0)
        assert not np.array_equal(total, kept)  # the premise
        row = rows[f'r{j}|mir-drop']
        e = log_odds(y, total)
        assert float(row['AveExpr']) == pytest.approx(e.mean(), abs=1e-9)
        assert float(row['logFC']) == pytest.approx(e[groups == 'treated'].mean() - e[groups == 'control'].mean(), abs=1e-9)
        assert float(row['AveExpr']) != pytest.approx(log_odds(y, kept).mean(), abs=1e-6)


@needs_r
def test_a_component_without_reads_in_the_used_samples_is_not_kept_whatever_the_filter(tmp_path):
    """mir-0 (two components) has its second form only in S01, which the model excludes: with --filter=none it still has
    one component in the analysis, not two."""
    def only_in_s01(components):
        components['mir-0'][1, 1:] = 0
        components['mir-0'][1, 0] = 40
        return components
    data, components = setup(tmp_path, edit=only_in_s01)
    assert len(components['mir-0']) == 2  # the premise
    code, err = run(data, filter='none', exclude='S01')
    assert code == 0, err
    status = {p['parent']: p['status'] for p in table(data / 'out' / 'parents.tsv')}
    assert status['mir-0'] == 'not testable: one component kept'
    assert status['mir-1'] == 'tested' and status['mir-canonical-only'] == 'not testable: one component kept'
    assert not [c for c in table(data / 'out' / 'components.tsv') if c['parent'] == 'mir-0']


@needs_r
@pytest.mark.parametrize('tested', [0, 1])
def test_a_usage_model_with_fewer_than_two_components_to_fit_runs_no_tests_and_lists_every_parent(tmp_path, tested):
    """A canonical composition without non-canonical reads in any parent (or in one only, one component): every parent
    is listed with its status and no statistics, the components table holds its header, and the record says why."""
    def canonical_only(components):
        return {p: c if p == 'mir-1' and tested else c[:1] for p, c in components.items()}
    data, components = setup(tmp_path, edit=canonical_only)
    code, err = run(data, composition='canonical')
    assert code == 0, err
    assert 'no tests ran' in err
    parents = table(data / 'out' / 'parents.tsv')
    assert sorted(p['parent'] for p in parents) == sorted(components)
    for p in parents:
        assert p['components_tested'] == '0' and {p[k] for k in ('P.Value', 'adj.P.Val', 'significant', 'top_component', 'top_logFC')} == {'NA'}
    status = {p['parent']: p['status'] for p in parents}
    assert status['mir-rare'] == 'not testable: no component kept' and status['mir-2'] == 'not testable: one component kept'
    assert status['mir-1'] == ('not tested: fewer than two components to fit' if tested else 'not testable: one component kept')
    with open(data / 'out' / 'components.tsv') as fh:
        assert fh.read() == 'contrast\tcomponent\tparent\tlogFC\tAveExpr\tt\tP.Value\n'
    assert (data / 'out' / 'volcano.pdf').read_bytes()[:4] == b'%PDF'
    rec = record(data)
    assert rec['testing']['tests_ran'] is False
    assert rec['testing']['no_tests_because'] == (f"{tested} component{'' if tested else 's'} of {tested} parent{'' if tested else 's'} passed "
                                                  "--filter=filterByExpr and the composition's rules; the fit needs at least two")
    assert rec['features']['components_tested'] == rec['features']['parents_tested'] == 0
    assert rec['features']['significant_parents'] == {'treated - control': 0}


@needs_r
@pytest.mark.parametrize('composition', ['isomir', 'canonical'])
def test_a_planted_usage_change_is_the_top_parent_and_a_null_object_has_no_calls(tmp_path, composition):
    data, _ = setup(tmp_path / 'changed', changed={'mir-5'})
    code, err = run(data, composition=composition)
    assert code == 0, err
    parents = table(data / 'out' / 'parents.tsv')
    assert parents[0]['parent'] == 'mir-5' and parents[0]['significant'] == 'TRUE', parents[:3]
    if composition == 'isomir':
        assert parents[0]['top_component'] == 'r1|mir-5' and float(parents[0]['top_logFC']) > 1
    data, _ = setup(tmp_path / 'null')
    code, err = run(data, composition=composition)
    assert code == 0, err
    assert not [p for p in table(data / 'out' / 'parents.tsv') if p['significant'] == 'TRUE']


@needs_r
def test_the_parents_p_values_are_simes_over_their_components_and_adjusted_over_the_parents(tmp_path):
    """Three levels, so two contrasts: each adjusted over its own tested parents."""
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'treated', 'high')) for i in range(4)]
    data, _ = setup(tmp_path, design, changed={'mir-5', 'mir-9'})
    code, err = run(data, adjust='BH')
    assert code == 0, err
    components, parents = table(data / 'out' / 'components.tsv'), table(data / 'out' / 'parents.tsv')
    assert {p['contrast'] for p in parents} == {'high - control', 'treated - control'}
    for contrast in ('high - control', 'treated - control'):
        tested = [p for p in parents if p['contrast'] == contrast and p['status'] == 'tested']
        simes = {}
        for p in tested:
            q = sorted((float(c['P.Value']), c['component'], float(c['logFC'])) for c in components if c['contrast'] == contrast and c['parent'] == p['parent'])
            simes[p['parent']] = min(len(q) * v / (i + 1) for i, (v, _, _) in enumerate(q))
            # a parent of two components has two mirrored log odds, so their p-values tie: the top is one at the smallest
            top = {name: lfc for v, name, lfc in q if v == pytest.approx(q[0][0], rel=1e-9)}
            assert int(p['components_tested']) == len(q) and p['top_component'] in top and float(p['top_logFC']) == pytest.approx(top[p['top_component']], rel=1e-9)
        order = sorted(simes, key=simes.get)
        m = len(order)
        bh, running = {}, 1.0
        for rank in range(m, 0, -1):  # Benjamini-Hochberg, step-up
            running = min(running, simes[order[rank - 1]] * m / rank)
            bh[order[rank - 1]] = running
        for p in tested:
            assert float(p['P.Value']) == pytest.approx(simes[p['parent']], rel=1e-9)
            assert float(p['adj.P.Val']) == pytest.approx(bh[p['parent']], rel=1e-9)
            assert p['significant'] == ('TRUE' if bh[p['parent']] < 0.05 else 'FALSE')
        values = [float(p['P.Value']) for p in parents if p['contrast'] == contrast and p['status'] == 'tested']
        assert values == sorted(values)  # sorted by p-value, the untested last


@needs_r
@pytest.mark.parametrize('design, block, handling', [(paired, 'subject', 'fixed term'), (between, 'subject', 'duplicateCorrelation')])
def test_usage_handles_block_as_the_mirna_model_does(tmp_path, design, block, handling):
    data, _ = setup(tmp_path, design())
    code, err = run(data, block=block)
    assert code == 0, err
    rec = record(data)
    assert rec['design']['block_handling'] == handling
    assert (handling == 'duplicateCorrelation') == isinstance(rec['design']['consensus_correlation'], float)
    assert rec['testing']['tests_ran'] is True and rec['testing']['no_tests_because'] is None


def design_of(*samples):
    """[(condition, subject), ...] as a design of samples S01, S02, ..."""
    return [(f'S{i + 1:02d}', c, s, 'b1') for i, (c, s) in enumerate(samples)]


@needs_r
@pytest.mark.parametrize('design, leaves', [
    # one repeated subject, the others once: one residual degree of freedom within blocks, and duplicateCorrelation gives NaN
    (design_of(('control', 'p1'), ('control', 'p1'), ('control', 'p2'), ('control', 'p3'), ('treated', 'p4'), ('treated', 'p5')),
     'leaves 1 residual degree of freedom within blocks and 3 between them'),
    # one subject per condition: nothing between blocks (duplicateCorrelation gives 0)
    (design_of(('control', 'p1'), ('control', 'p1'), ('control', 'p1'), ('treated', 'p2'), ('treated', 'p2'), ('treated', 'p2')),
     'leaves 4 residual degrees of freedom within blocks and 0 between them'),
    # no subject repeated: nothing within blocks (duplicateCorrelation gives 0)
    (design_of(*[('control', f'p{i}') for i in range(3)], *[('treated', f'p{i}') for i in range(3, 6)]),
     'leaves 0 residual degrees of freedom within blocks and 4 between them'),
])
def test_a_usage_block_whose_correlation_cannot_be_estimated_stops_naming_the_block(tmp_path, design, leaves):
    data, _ = setup(tmp_path, design)
    code, err = run(data, block='subject')
    assert code == 1, err
    assert '--block=subject: ' in err and leaves in err and 'leave --block out, or use more samples per block' in err, err
    assert not (data / 'out').exists()


# --- what stops ---------------------------------------------------------------------------------------------------

@needs_r
@pytest.mark.parametrize('model, message', [
    ({'type': None}, 'missing --type'),  # the engine has no defaults: de.defaults.yaml gives the entry's
    ({'lfc': '0.5'}, "--lfc=0.5: TREAT is not implemented for usage models (limma's treat() takes no numeric trend for the prior); use --lfc=0"),
    ({'composition': None}, '--type=usage needs --composition (isomir or canonical)'),
    ({'composition': 'seed'}, '--composition=seed must be one of isomir, canonical'),
    ({'type': 'isomirs'}, '--type=isomirs must be one of mirna, isomir, usage'),
    ({'type': 'mirna', 'composition': 'isomir'}, '--composition is used only with --type=usage, not --type=mirna'),
    ({'type': 'mirna', 'representation': 'REPRESENTATION'}, '--representation is read only by --type=isomir and --type=usage'),
    ({'type': 'isomir', 'representation': None}, '--type=isomir needs --representation'),
    ({'type': 'isomir', 'parents': 'PARENTS'}, '--parents is written only by --type=usage, not --type=isomir'),
    ({'parents': 'OMIT'}, '--type=usage needs --parents'),
    ({'type': 'isomir', 'representation': 'CANONICAL'}, 'canonical.h5mu: it holds canonical_usage; --type=isomir reads isomir_usage'),
    ({'composition': 'canonical', 'representation': 'REPRESENTATION'}, 'isomir.h5mu: it holds isomir_usage; --type=usage --composition=canonical reads canonical_usage'),
])
def test_the_engine_checks_the_types_and_their_files(tmp_path, model, message):
    data, _ = setup(tmp_path)
    special = {'REPRESENTATION': data / 'representations' / 'isomir.h5mu', 'CANONICAL': data / 'representations' / 'canonical.h5mu',
               'PARENTS': data / 'out' / 'parents.tsv', 'OMIT': False}
    model = {k: special.get(v, v) for k, v in model.items()}
    code, err = run(data, **model)
    assert code == 1, err
    assert message in err, err


@needs_r
def test_a_representation_of_another_object_other_samples_or_other_totals_stops(tmp_path):
    data, components = setup(tmp_path)
    md5 = hashlib.md5((data / 'unitas.h5mu').read_bytes()).hexdigest()
    cases = [({'source': {'md5': '0' * 32}}, f'built from another object (MD5 {"0" * 32}) than {data}/unitas.h5mu (MD5 {md5}): build it again'),
             ({'order': list(range(len(paired())))[::-1]}, "its samples are not the object's, in the object's order"),
             ({'source': {'layer': 'canonical'}}, "built on layer canonical, not on the object's default layer templated_tails"),
             ({'without_parent': 'mir-7'}, "components of parents that are not in mod['parents']: mir-7"),
             # the right MD5 and layer, but not the object's parents or totals
             ({'drop': 'mir-7'}, 'features layer templated_tails counts that are not parents: mir-7'),
             ({'more_reads': 'mir-7'}, "parent totals that are not the object's counts in layer templated_tails: mir-7")]
    for i, (change, message) in enumerate(cases):
        path = write_representation(data, components, 'isomir', path=data / f'changed{i}.h5mu', **change)
        code, err = run(data, representation=path)
        assert code == 1 and f'changed{i}.h5mu: {message}' in err, err
