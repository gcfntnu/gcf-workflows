"""The differential-expression engine (#564): smallrna/analysis/scripts/de.R on synthetic counts with known differences,
read from a route's MuData object through its adapter (scripts/de_object.R). The objects are written with the
production writer's sample-table code (smallrna_mudata.sample_obs and encode_column_names), so the sample columns are
stored as a route's object stores them. Needs mudata (to write the objects) and DE_RSCRIPT: an Rscript with edgeR,
limma, jsonlite, anndataR and rhdf5, as in the r-analysis image the entry runs."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

mudata = pytest.importorskip('mudata')
import anndata as ad  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
ENGINE = ROOT / 'smallrna' / 'analysis' / 'scripts' / 'de.R'
ENGINE_FILES = {'de': ENGINE, 'adapter': ENGINE.with_name('de_object.R'), 'reader': ROOT / 'common' / 'scripts' / 'read_h5mu.R'}
sys.path.insert(0, str(ROOT / 'smallrna' / 'rules' / 'quant' / 'scripts'))
import smallrna_mudata  # noqa: E402

needs_r = pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript with edgeR, limma, jsonlite, anndataR and rhdf5 (the r-analysis image)')
N, DIFFERENT = 120, 12


def write_data(path, design, seed=1, shift=1.5):
    """Synthetic miRNA tables, which engine() writes into an object: negative binomial counts, a fifth of the nonzero
    ones fractional (a shared read), the first DIFFERENT features higher in `treated` (and `high`), a subject effect,
    and two arm features with zeros only. `design`: (sample, condition, subject, batch) tuples."""
    rng = np.random.default_rng(seed)
    base = rng.lognormal(4, 1.2, N)
    subjects = sorted({d[2] for d in design})
    effect = {s: rng.normal(0, 0.4, N) for s in subjects}
    path.mkdir(parents=True, exist_ok=True)
    with open(path / 'sample_info.tsv', 'w') as fh:
        fh.write('Sample_ID\tSample_Group\tsubject\tbatch\n' + ''.join('\t'.join(d) + '\n' for d in design))
    names = [f'mir-{i}' for i in range(N)]
    with open(path / 'mir_counts.tsv', 'w') as fh:
        fh.write('mirna_id\t' + '\t'.join(d[0] for d in design) + '\n')
        for j, name in enumerate(names):
            row = []
            for sample, condition, subject, _ in design:
                mu = base[j] * np.exp(effect[subject][j]) * (2 ** shift if condition in ('treated', 'high') and j < DIFFERENT else 1)
                k = int(rng.negative_binomial(10, 10 / (10 + mu)))
                row.append(k + 0.5 if k and rng.random() < 0.2 else k)
            fh.write(name + '\t' + '\t'.join(f'{v:g}' for v in row) + '\n')
        for arm in ('arm-1-5p', 'arm-2-3p'):
            fh.write(arm + '\t' + '\t'.join('0' for _ in design) + '\n')
    with open(path / 'mir_features.tsv', 'w') as fh:
        fh.write('mirna_id\tcounted_in\n' + ''.join(f'{n}\tall\n' for n in names) + 'arm-1-5p\tall_forms\narm-2-3p\tall_forms\n')
    return path


def paired(n=6):
    return [(f'S{2 * i + j + 1:02d}', c, f'p{i + 1}', f'b{i % 2 + 1}') for i in range(n) for j, c in enumerate(('control', 'treated'))]


def between():
    """Three subjects per condition, two samples of each: the condition varies between subjects."""
    return [(f'S{6 * g + 2 * i + r + 1:02d}', c, f'{c[0]}{i + 1}', f'b{r + 1}') for g, c in enumerate(('control', 'treated'))
            for i in range(3) for r in range(2)]


DEFAULTS = {'type': 'mirna', 'condition': 'Sample_Group', 'method': 'limma-voom', 'normalization': 'tmmwsp', 'filter': 'filterByExpr',
            'alpha': '0.05', 'adjust': 'BH', 'lfc': '0'}


SAME = 'mir-same'  # a feature the route counts under another name of the same sequence: counted_in 'none', zeros in X


def write_object(data, path=None):
    """data's tables as a route's object, as smallrna_mudata.build assembles one: the miRNA modality only (X, var with
    counted_in, one feature counted elsewhere), obs from the sample sheet's rows of the counted samples, column names
    escaped, and the uns the adapter reads."""
    counts = pd.read_csv(data / 'mir_counts.tsv', sep='\t', index_col=0)
    features = pd.read_csv(data / 'mir_features.tsv', sep='\t', index_col=0, dtype=str)
    obs = smallrna_mudata.sample_obs(str(data / 'sample_info.tsv'), list(counts.columns))
    names = smallrna_mudata.encode_column_names(obs)
    x = np.vstack([counts.to_numpy(dtype=np.float64), np.zeros((1, counts.shape[1]))]).T
    var = pd.concat([features.loc[counts.index], pd.DataFrame({'counted_in': ['none']}, index=[SAME])])
    mdata = mudata.MuData({'mirna': ad.AnnData(X=x, obs=obs.copy(), var=var)})
    mdata.obs = obs.copy()
    mdata.uns.update(route='unitas', mirna_default_layer='templated_tails', **({'obs_column_names': names} if names else {}))
    path = Path(path or data / 'unitas.h5mu')
    path.parent.mkdir(parents=True, exist_ok=True)
    mdata.write(path)
    return path


def engine(data, out='out', raw=None, write=True, **model):
    """Run de.R on `data` written as an object (write=False: the object already there) with the model over DEFAULTS (a
    value None drops the flag); `raw` replaces all arguments."""
    if write and raw is None:
        write_object(data)
    flags = {**DEFAULTS, **model}
    args = raw if raw is not None else (
        [f'--name=m', f'--object={data}/unitas.h5mu',
         f'--results={data}/{out}/results.tsv', f'--volcano={data}/{out}/volcano.pdf', f'--record={data}/{out}/record.json']
        + [f'--{k}={v}' for k, v in sorted(flags.items()) if v is not None])
    result = subprocess.run([os.environ['DE_RSCRIPT'], str(ENGINE)] + args, cwd=data, capture_output=True, text=True, timeout=300)
    return result.returncode, result.stderr


def outputs(data, out='out'):
    with open(data / out / 'results.tsv') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    with open(data / out / 'record.json') as fh:
        return rows, json.load(fh)


@needs_r
def test_the_record_names_the_object_as_given_as_read_and_by_content(tmp_path):
    """A project's delivered object is a link to the route's (#656): the record keeps the route through the resolved
    path and uns, the content through its MD5, and the modality and rule it read."""
    data = write_data(tmp_path / 'd', paired())
    made = write_object(data, data / 'quant' / 'unitas' / 'unitas.h5mu')
    (data / 'unitas.h5mu').symlink_to(Path('quant', 'unitas', 'unitas.h5mu'))
    code, err = engine(data, write=False, ref_level='control', block='subject')
    assert code == 0, err
    _, record = outputs(data)
    assert record['input'] == {'object': {'path': f'{data}/unitas.h5mu', 'resolved': str(made.resolve()),
                                          'md5': hashlib.md5(made.read_bytes()).hexdigest()},
                               'route': 'unitas', 'modality': 'mirna', 'layer': 'templated_tails'}


@needs_r
def test_pairs_get_a_fixed_subject_term_and_the_differences_are_found(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, ref_level='control', pairs='subject')
    assert code == 0, err
    rows, record = outputs(data)
    assert record['design']['pairs'] == 'subject' and record['design']['consensus_correlation'] is None
    assert record['design']['columns'][:2] == ['control', 'treated'] and 'subjectp2' in record['design']['columns']
    assert {r['contrast'] for r in rows} == {'treated - control'}
    assert not {r['mirna_id'] for r in rows} & {'arm-1-5p', 'arm-2-3p'}
    assert record['features']['in_table'] == N + 2 and record['features']['countable'] == N  # not SAME, as exprs/mir_counts.tsv
    called = {r['mirna_id'] for r in rows if r['significant'] == 'TRUE'}
    truth = {f'mir-{i}' for i in range(DIFFERENT)}
    assert len(called & truth) >= DIFFERENT - 2 and len(called - truth) <= 1
    with open(data / 'mir_counts.tsv') as fh:
        table = list(csv.reader(fh, delimiter='\t'))
    sums = [sum(float(row[i]) for row in table[1:]) for i in range(1, len(table[0]))]
    assert record['library_size']['values'] == dict(zip(table[0][1:], sums))
    assert record['versions']['limma'] and record['versions']['edgeR']
    assert (data / 'out' / 'volcano.pdf').read_bytes()[:4] == b'%PDF'


@needs_r
def test_repeated_samples_of_subjects_use_the_correlation_within_blocks(tmp_path):
    data = write_data(tmp_path / 'd', between())
    code, err = engine(data, ref_level='control', block='subject')
    assert code == 0, err
    _, record = outputs(data)
    assert record['design']['block'] == 'subject' and record['design']['pairs'] is None
    assert isinstance(record['design']['consensus_correlation'], float)
    assert record['design']['columns'] == ['control', 'treated']


def fit(data, out, **model):
    code, err = engine(data, out=out, write=False, ref_level='control', **model)
    assert code == 0, err
    rows, record = outputs(data, out)
    return [(r['mirna_id'], r['logFC'], r['t'], r['P.Value']) for r in rows], record


@needs_r
def test_pairs_and_batch_are_the_fixed_terms_a_covariate_gives(tmp_path):
    """pairs is the fixed unit term the earlier block gave a paired design (every unit under several levels), and batch
    a covariate recorded as batch: the same design, the same numbers."""
    data = write_data(tmp_path / 'd', paired())
    write_object(data)
    rows, _ = fit(data, 'pairs', pairs='subject')
    assert fit(data, 'covariate', covariates='subject')[0] == rows
    rows, record = fit(data, 'batch', batch='batch')
    assert record['design']['batch'] == ['batch'] and record['design']['covariates'] == []
    assert fit(data, 'batch_covariate', covariates='batch')[0] == rows
    set_column(data, 'visit', ['00', '06', '24'] * 4)  # a covariate stays text in subset: '00' is not read as 0
    write_object(data)
    assert fit(data, 'visit', covariates='visit', subset="visit != '00'")[1]['samples']['removed_by_subset'] == ['S01', 'S04', 'S07', 'S10']


@needs_r
def test_block_on_a_paired_design_fits_the_correlation_not_a_fixed_term(tmp_path):
    """The earlier block made a fixed term of a paired design's units; block is now always the correlation within units."""
    data = write_data(tmp_path / 'd', paired())
    write_object(data)
    _, record = fit(data, 'block', block='subject')
    assert record['design']['columns'] == ['control', 'treated'] and isinstance(record['design']['consensus_correlation'], float)


@needs_r
def test_pairs_stops_on_a_unit_with_one_level_of_the_condition(tmp_path):
    data = write_data(tmp_path / 'd', paired()[:-1])  # p6 has a control only
    code, err = engine(data, ref_level='control', pairs='subject')
    assert code == 1
    assert "--pairs=subject: units with one level of 'Sample_Group' only (leave their samples out with --exclude): p6" in err
    code, err = engine(data, write=False, ref_level='control', pairs='subject', exclude='S11')
    assert code == 0, err
    set_column(data, 'subject', ['NA' if i == 2 else d[2] for i, d in enumerate(paired()[:-1])])  # a unit written as missing
    code, err = engine(data, ref_level='control', pairs='subject', exclude='S11')
    assert code == 1 and "'subject' has no value for S03" in err


@needs_r
def test_continuous_columns_are_numeric_slopes_and_a_value_that_is_not_a_number_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES)
    write_object(data)
    rows, record = fit(data, 'continuous', continuous='age')
    assert record['design']['columns'] == ['control', 'treated', 'age'] and record['design']['continuous'] == ['age']
    expected = fit(data, 'formula', formula='~ Sample_Group + as.numeric(age)')[0]
    assert rows == expected  # the same slope, written in the formula
    set_column(data, 'age', AGES[:2] + ['abc'] + AGES[3:])
    code, err = engine(data, ref_level='control', continuous='age')
    assert code == 1 and '--continuous=age: not a number for S03 (abc)' in err


@needs_r
def test_three_levels_default_and_explicit_contrasts_and_treat(tmp_path):
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'low', 'high')) for i in range(4)]
    data = write_data(tmp_path / 'd', design)
    code, err = engine(data, ref_level='control', covariates='batch')
    assert code == 0, err
    rows, record = outputs(data)
    assert record['contrasts'] == ['high - control', 'low - control']
    assert 'batchb2' in record['design']['columns']
    code, err = engine(data, out='explicit', ref_level='control', contrasts='(low + high)/2 - control,high - low', lfc='0.5', adjust='holm')
    assert code == 0, err
    rows, record = outputs(data, 'explicit')
    assert record['contrasts'] == ['(low + high)/2 - control', 'high - low']
    assert len(rows) == 2 * record['features']['tested']


@needs_r
@pytest.mark.parametrize('model, message', [
    ({'level': 'control'}, 'unknown flag --level'),
    ({'ref_level': 'Control'}, "--ref_level=Control is not a value of 'Sample_Group' (control, treated)"),
    ({'exclude': 'S01,S03,S05,S07,S09,S11'}, '--ref_level=control has no samples in the counts after --subset and --exclude'),
    ({'contrasts': 'treated - placebo'}, "--contrasts: placebo is not a level of 'Sample_Group'"),
    ({'subset': "batch == 'b1'", 'contrasts': 'treated - control', 'exclude': 'S02'}, None),
    ({'subset': 'batch'}, "--subset=batch: must give TRUE or FALSE for every sample"),
    ({'alpha': 'Inf'}, '--alpha=Inf must be a finite number between 0 and 1'),
    ({'lfc': '-1'}, '--lfc=-1 must be a finite number of at least 0'),
    ({'method': 'deseq2'}, '--method=deseq2: this engine fits limma-voom'),
    ({'filter': 'counts', 'min_count': '5'}, '--filter=counts needs --min_samples'),
    ({'min_count': '5'}, '--min_count is used only with --filter=counts'),
    ({'formula': '~ Sample_Group * batch'}, "the term 'Sample_Group:batch' combines the condition with another variable"),
    ({'formula': '~ batch', 'covariates': 'batch'}, '--formula replaces --covariates: give one of them'),
    ({'formula': '~ Sample_Group', 'pairs': 'subject'}, '--formula replaces --pairs: give one of them'),
    ({'pairs': 'subject', 'block': 'subject'}, '--pairs and --block in one model: give one of them'),
    ({'batch': 'Sample_Group'}, 'a column has one role: Sample_Group is named twice'),
    ({'formula': '~ `Sample_Group` + batch'}, None),
    ({'formula': '~ 0 + Sample_Group + batch'}, None),
    ({'formula': '~ batch'}, "--formula=~ batch: the formula must contain the condition 'Sample_Group' as a term of its own"),
    ({'formula': '~ factor(Sample_Group) + batch'}, "the term 'factor(Sample_Group)' transforms the condition"),
    ({'formula': '~ I(Sample_Group)'}, "the term 'I(Sample_Group)' transforms the condition"),
    ({'formula': '~ Sample_Group + offset(batch)'}, 'offset() is not supported'),
    ({'formula': '~ Sample_Group + stats::offset(batch)'}, 'offset() is not supported'),
    ({'formula': "~ Sample_Group + I((batch == 'b1') | (subject == 'p1'))"}, None),
    ({'formula': '~ Sample_Group + (1 | subject)'}, 'random-effect terms are not supported; use --block'),
    ({'formula': '~ Sample_Group + (1 || subject)'}, 'random-effect terms are not supported; use --block'),
    ({'formula': '~ .'}, "'.' is not supported: name the variables"),
    ({'covariates': 'tissue'}, "--covariates: 'tissue' is not a sample-sheet column"),
    ({'normalization': None}, 'missing --normalization'),
])
def test_the_engine_checks_its_arguments(tmp_path, model, message):
    code, err = engine(write_data(tmp_path / 'd', paired()), **{'ref_level': 'control', **model})
    if message is None:
        assert code == 0, err
    else:
        assert code == 1, err
        assert message in err


@needs_r
def test_contrasts_name_levels_that_are_r_names_while_other_levels_need_not_be(tmp_path):
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'treated', 'CTRL/G1')) for i in range(4)]
    data = write_data(tmp_path / 'd', design)
    code, err = engine(data, ref_level='control', contrasts='treated - control')
    assert code == 0, err
    rows, record = outputs(data)
    assert record['contrasts'] == ['treated - control'] and {r['contrast'] for r in rows} == {'treated - control'}
    code, err = engine(data, out='default', ref_level='control')
    assert code == 0, err
    assert outputs(data, 'default')[1]['contrasts'] == ['CTRL/G1 - control', 'treated - control']
    code, err = engine(data, out='bad', ref_level='control', contrasts='CTRL/G1 - control')
    assert code == 1
    assert "--contrasts: CTRL is not a level of 'Sample_Group'" in err and 'the levels CTRL/G1 are not R names' in err


@needs_r
def test_a_covariate_nested_in_the_condition_cannot_be_estimated(tmp_path):
    code, err = engine(write_data(tmp_path / 'd', between()), ref_level='control', covariates='subject')
    assert code == 1
    assert 'the design cannot be estimated: ' in err and 'depend on other columns' in err


@needs_r
def test_a_used_sample_without_a_condition_value_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    sheet = (data / 'sample_info.tsv').read_text().replace('S03\tcontrol', 'S03\t')
    (data / 'sample_info.tsv').write_text(sheet)
    code, err = engine(data, ref_level='control')
    assert code == 1 and "'Sample_Group' has no value for S03: leave them out with --exclude or --subset" in err
    code, err = engine(data, ref_level='control', exclude='S03')
    assert code == 0, err


@needs_r
def test_flags_must_be_exact_given_once_and_not_empty(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, raw=['--ref_level', 'control'])
    assert code == 1 and "'--ref_level' is not --<key>=<value>" in err
    code, err = engine(data, raw=['--alpha=0.05', '--alpha=0.1'])
    assert code == 1 and '--alpha is given twice' in err
    code, err = engine(data, ref_level='control', exclude='')
    assert code == 1 and '--exclude has an empty value: leave the flag out instead' in err


def rename_level(data, old, new):
    sheet = (data / 'sample_info.tsv').read_text().replace(f'\t{old}\t', f'\t{new}\t')
    (data / 'sample_info.tsv').write_text(sheet)


@needs_r
@pytest.mark.parametrize('level', ['batchb2', '..column1', 'coef3'])
def test_a_level_named_like_a_design_column_tests_the_same_coefficients(tmp_path, level):
    """A condition level that shares its name with a covariate's column (batchb2), an internal coefficient name or a
    former placeholder gives the same results as when it is called treated."""
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, out='treated', ref_level='control', covariates='batch')
    assert code == 0, err
    expected = [(r['mirna_id'], r['logFC'], r['P.Value']) for r in outputs(data, 'treated')[0]]
    rename_level(data, 'treated', level)
    for out, contrasts in (('default', None), ('explicit', f'{level} - control')):
        code, err = engine(data, out=out, ref_level='control', covariates='batch', contrasts=contrasts)
        assert code == 0, err
        rows, record = outputs(data, out)
        assert record['design']['columns'] == ['control', level, 'batchb2']
        assert [(r['mirna_id'], r['logFC'], r['P.Value']) for r in rows] == expected


@needs_r
def test_a_contrast_must_be_a_difference_between_levels(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, ref_level='control', contrasts='treated')
    assert code == 1 and '--contrasts: treated: not a difference between levels (its weights sum to 1)' in err
    code, err = engine(data, ref_level='control', contrasts='treated - control,treated - control')
    assert code == 1 and '--contrasts: treated - control is there twice' in err


@needs_r
def test_a_pairs_column_named_like_the_internal_condition_stays_a_fixed_term(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    sheet = (data / 'sample_info.tsv').read_text().replace('\tsubject\t', '\t.condition\t')
    (data / 'sample_info.tsv').write_text(sheet)
    code, err = engine(data, ref_level='control', pairs='.condition')
    assert code == 0, err
    _, record = outputs(data)
    assert record['design']['pairs'] == '.condition' and len(record['design']['columns']) == 7


@needs_r
def test_a_level_holding_quotes_is_read_as_written(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    rename_level(data, 'control', '"say ""hi"""')  # pandas' to_csv quotes a field holding a quote and doubles it
    code, err = engine(data, ref_level='say "hi"')
    assert code == 0, err
    assert outputs(data)[1]['contrasts'] == ['treated - say "hi"']


@needs_r
def test_sample_ids_stay_text_in_subset(tmp_path):
    data = write_data(tmp_path / 'd', [(f'{i:02d}',) + d[1:] for i, d in enumerate(paired(), 1)])
    code, err = engine(data, ref_level='control', subset="Sample_ID != '01' & Sample_ID != '02'")
    assert code == 0, err
    assert outputs(data)[1]['samples']['removed_by_subset'] == ['01', '02']


@needs_r
def test_the_record_names_the_engines_files(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    assert engine(data, ref_level='control')[0] == 0
    assert outputs(data)[1]['engine'] == {name: {'path': str(path.resolve()), 'md5': hashlib.md5(path.read_bytes()).hexdigest()}
                                          for name, path in ENGINE_FILES.items()}


@needs_r
def test_a_missing_object_or_one_without_a_mirna_modality_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    code, err = engine(data, write=False, ref_level='control')
    assert code == 1 and f'{data}/unitas.h5mu: no such file' in err
    mudata.MuData({'isomir': ad.AnnData(X=np.zeros((2, 1)))}).write(data / 'unitas.h5mu')
    code, err = engine(data, write=False, ref_level='control')
    assert code == 1 and f'{data}/unitas.h5mu: ' in err


def set_column(data, name, values):
    """Add or replace a sample-sheet column, `values` in the sheet's row order."""
    lines = (data / 'sample_info.tsv').read_text().splitlines()
    header = lines[0].split('\t')
    rows = [line.split('\t') for line in lines[1:]]
    if name in header:
        i = header.index(name)
        for row, value in zip(rows, values):
            row[i] = value
    else:
        header.append(name)
        for row, value in zip(rows, values):
            row.append(value)
    (data / 'sample_info.tsv').write_text('\n'.join('\t'.join(r) for r in [header] + rows) + '\n')


@needs_r
def test_a_numeric_coded_covariate_is_a_factor(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'batch', ['1', '2', '3'] * 4)
    code, err = engine(data, ref_level='control', covariates='batch')
    assert code == 0, err
    assert outputs(data)[1]['design']['columns'] == ['control', 'treated', 'batch2', 'batch3']


AGES = ['10', '2', '30', '4', '50', '6', '7', '80', '9', '11', '25', '3']


@needs_r
def test_a_slope_written_in_the_formula_converts_the_values_not_factor_codes(tmp_path):
    """as.numeric(age) and as.numeric(age + 100) span the same design, so the condition's log fold changes are equal. The
    two columns' text sorts in different orders, so factor codes would span different designs and differ. (The
    t-statistics differ slightly: contrasts.fit's standard errors are approximate when precision weights meet a
    non-orthogonal design, and the approximation depends on the parametrization.)"""
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES)
    set_column(data, 'age_shifted', [str(int(a) + 100) for a in AGES])
    results = {}
    for column in ('age', 'age_shifted'):
        code, err = engine(data, out=column, ref_level='control', formula=f'~ Sample_Group + as.numeric({column})')
        assert code == 0, err
        rows, record = outputs(data, column)
        assert record['design']['columns'] == ['control', 'treated', f'as.numeric({column})']
        assert record['samples']['used'] == [d[0] for d in paired()]
        results[column] = {r['mirna_id']: float(r['logFC']) for r in rows}
    assert results['age'].keys() == results['age_shifted'].keys()
    for mirna, lfc in results['age'].items():
        assert lfc == pytest.approx(results['age_shifted'][mirna], rel=1e-9, abs=1e-9)
    code, err = engine(data, out='factor', ref_level='control', formula='~ Sample_Group + age')
    assert code == 1 and 'the design cannot be estimated' in err  # without as.numeric, age is a factor of 12 levels


@needs_r
@pytest.mark.parametrize('value, message', [
    ('abc', 'the design has no usable value for S03 (NAs introduced by coercion'),
    ('NA', 'the design has no usable value for S03'),
    ('', "'age' has no value for S03"),
])
def test_a_value_the_formula_cannot_use_stops_instead_of_dropping_the_sample(tmp_path, value, message):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES[:2] + [value] + AGES[3:])
    code, err = engine(data, ref_level='control', formula='~ Sample_Group + as.numeric(age)')
    assert code == 1 and message in err


def drop_count_columns(data, samples):
    lines = [line.split('\t') for line in (data / 'mir_counts.tsv').read_text().splitlines()]
    keep = [i for i, name in enumerate(lines[0]) if name not in samples]
    (data / 'mir_counts.tsv').write_text(''.join('\t'.join(row[i] for i in keep) + '\n' for row in lines))


@needs_r
@pytest.mark.parametrize('axis', ['obs', 'var'])
def test_a_sample_or_feature_named_twice_in_the_object_stops(tmp_path, axis):
    """The validator rules it out, but anndata writes such an object with a warning: reading it stops (R's row names are
    unique), naming the object and the name."""
    data = write_data(tmp_path / 'd', paired())
    mdata = mudata.read_h5mu(write_object(data))
    mirna = mdata.mod['mirna'].copy()
    names = list(getattr(mirna, f'{axis}_names'))
    names[1] = names[0]
    setattr(mirna, f'{axis}_names', names)
    with pytest.warns(UserWarning):
        twice = mudata.MuData({'mirna': mirna})
    twice.uns.update(mdata.uns)
    twice.write(data / 'unitas.h5mu')
    code, err = engine(data, write=False, ref_level='control')
    assert code == 1 and f'{data}/unitas.h5mu: ' in err and names[0] in err, err


def rewrite(data, change):
    """The object of data, changed by change(mdata) and written again (an object production's validator would reject)."""
    path = write_object(data)
    mdata = mudata.read_h5mu(path)
    change(mdata)
    mdata.write(path)


def number_batch(mdata):
    for frame in [mdata.obs, mdata.mod['mirna'].obs]:
        frame['batch'] = [int(b[1:]) for b in frame['batch']]


def regroup_shared(mdata):
    mdata.obs['Sample_Group'] = mdata.obs['Sample_Group'].astype(str).where(mdata.obs_names != 'S01', 'treated')


def rename_counted_in(mdata):
    mdata.mod['mirna'].var = mdata.mod['mirna'].var.rename(columns={'counted_in': 'counted_in_notes'})


def misspell_counted_in(mdata):
    var = mdata.mod['mirna'].var
    var['counted_in'] = var['counted_in'].astype(str).where(var.index != 'mir-0', 'All')


@needs_r
@pytest.mark.parametrize('change, message', [
    (number_batch, "mod['mirna'].obs holds batch as numbers or logicals, not as the sample sheet's text"),
    (regroup_shared, "the shared obs and mod['mirna'].obs differ in Sample_Group"),
    (rename_counted_in, "mod['mirna'].var has no counted_in column"),
    (misspell_counted_in, "mod['mirna'].var's counted_in holds All; it takes all, all_forms or none"),
], ids=['numeric obs', 'shared obs differs', 'no exact counted_in', 'unknown counted_in'])
def test_an_object_the_validator_would_reject_stops(tmp_path, change, message):
    data = write_data(tmp_path / 'd', paired())
    rewrite(data, change)
    code, err = engine(data, write=False, ref_level='control', covariates='batch')
    assert code == 1 and f'{data}/unitas.h5mu: {message}' in err, err


def drop_uns(name):
    return lambda mdata: mdata.uns.pop(name)


def nest_uns(name):
    def change(mdata):
        mdata.uns[name] = {'name': mdata.uns[name]}
    return change


@needs_r
@pytest.mark.parametrize('change, message', [
    (drop_uns('route'), "no uns['route']"),
    (drop_uns('mirna_default_layer'), "no uns['mirna_default_layer']"),
    (nest_uns('route'), "uns['route'] must be one text value"),
], ids=['no route', 'no default layer', 'nested route'])
def test_an_object_without_the_records_the_fit_names_stops(tmp_path, change, message):
    """The route and the rule in X, which the record names, come from the object's uns (smallrna_mudata.build)."""
    data = write_data(tmp_path / 'd', paired())
    rewrite(data, change)
    code, err = engine(data, write=False, ref_level='control')
    assert code == 1 and f'{data}/unitas.h5mu: {message}' in err, err


@needs_r
def test_the_object_holds_the_counted_samples_only(tmp_path):
    """A sample the route did not count has no obs row (the MuData contract), so a level without counted samples is no
    level of the condition."""
    design = [(f'S{4 * g + i + 1:02d}', c, f'q{4 * g + i}', f'b{i % 2 + 1}') for g, c in enumerate(('control', 'low', 'high')) for i in range(4)]
    data = write_data(tmp_path / 'd', design)
    drop_count_columns(data, {'S03', 'S09', 'S10', 'S11', 'S12'})  # every sample of 'high'
    code, err = engine(data, ref_level='control')
    assert code == 0, err
    record = outputs(data)[1]
    assert record['contrasts'] == ['low - control'] and len(record['samples']['used']) == 7 and 'not_in_input' not in record['samples']
    code, err = engine(data, out='bad', ref_level='control', contrasts='high - control')
    assert code == 1 and "--contrasts: high is not a level of 'Sample_Group'" in err


@needs_r
def test_a_condition_named_like_an_interaction_must_be_quoted(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    groups = [d[1] for d in paired()]
    set_column(data, 'treatment:visit', groups)
    set_column(data, 'treatment', groups)
    set_column(data, 'visit', ['v1', 'v2', 'v3'] * 4)
    code, err = engine(data, condition='treatment:visit', ref_level='control', formula='~ treatment:visit')
    assert code == 1 and "the formula must contain the condition 'treatment:visit' as a term of its own" in err
    code, err = engine(data, out='quoted', condition='treatment:visit', ref_level='control', formula='~ `treatment:visit`')
    assert code == 0, err


@needs_r
def test_a_value_that_is_not_finite_in_the_design_stops(tmp_path):
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'age', AGES[:2] + ['0'] + AGES[3:])
    code, err = engine(data, ref_level='control', formula='~ Sample_Group + log(as.numeric(age))')
    assert code == 1 and 'the design has a value that is not finite for S03' in err


@needs_r
def test_subset_types_are_inferred_over_the_objects_samples(tmp_path):
    """'01' and '1' both become the number 1, so batch == 1 keeps them all; text keeps a value that is not a number."""
    data = write_data(tmp_path / 'd', paired())
    set_column(data, 'batch', ['01', '01', '1', '1'] * 2 + ['2', '2', '2', '2'])
    code, err = engine(data, ref_level='control', subset='batch == 1')
    assert code == 0, err
    assert outputs(data)[1]['samples']['removed_by_subset'] == ['S09', 'S10', 'S11', 'S12']


# --- a route's object as the production writer stores it (also run in CI's anndata-regression job) -------------------

@needs_r
def test_an_object_with_categorical_and_escaped_sample_columns_fits_their_text(tmp_path):
    """anndata stores a text column with repeated values as categories (R: a factor, its levels in natural order, so its
    codes are the values' ranks) and the writer escapes '/' in column names. A slope on such a column fits the values:
    `age` (categorical) gives the same fit as `age_text`, the same numbers spelled differently in every sample (9, 9.0,
    9.00), which anndata stores as plain text. Level codes would fit the ranks 1-4 instead of 9, 10, 25 and 100. A
    covariate named with '/' is found by its name as written."""
    data = write_data(tmp_path / 'd', paired())
    ages = ['9', '10', '9', '10', '25', '100', '25', '100', '9', '10', '25', '100']
    set_column(data, 'age', ages)
    set_column(data, 'age_text', [a + ('', '.0', '.00')[ages[:i].count(a)] for i, a in enumerate(ages)])  # each spelling once
    set_column(data, 'batch/lane', ['l1', 'l1', 'l2', 'l2'] * 3)  # a pair shares its lane
    obs = mudata.read_h5mu(write_object(data)).mod['mirna'].obs
    assert isinstance(obs['age'].dtype, pd.CategoricalDtype) and not isinstance(obs['age_text'].dtype, pd.CategoricalDtype)
    assert 'batch%2Flane' in obs.columns  # the premise
    results = {}
    for column in ('age', 'age_text'):
        code, err = engine(data, out=column, write=False, ref_level='control', formula=f'~ Sample_Group + as.numeric({column}) + `batch/lane`')
        assert code == 0, err
        rows, record = outputs(data, column)
        assert record['design']['columns'] == ['control', 'treated', f'as.numeric({column})', '`batch/lane`l2']
        results[column] = [(r['mirna_id'], r['logFC'], r['P.Value']) for r in rows]
    assert results['age'] == results['age_text']
