"""rnaseq's exploratory transforms (scripts/explore.R and its method files) and the common figures step on a file built by
the rnaseq writer (test_de_engine.py's builder) with a planted condition and batch. Needs mudata and the Rscripts of test_de_engine.py: DE_RSCRIPT
(r-analysis: logcpm, the figures) and DESEQ2_RSCRIPT (deseq2: vst, rlog); a transform without its Rscript is skipped. rlog,
slow, runs in the first test only."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).parent))
from test_de_engine import write_object  # noqa: E402

RSCRIPT = {'logcpm': 'DE_RSCRIPT', 'vst': 'DESEQ2_RSCRIPT', 'rlog': 'DESEQ2_RSCRIPT'}
NEEDS = {m: pytest.mark.skipif(not (os.environ.get(v) and os.environ.get('DE_RSCRIPT')), reason=v + ' and DE_RSCRIPT') for m, v in RSCRIPT.items()}
TRANSFORMS = [pytest.param(m, marks=NEEDS[m]) for m in ('logcpm', 'vst')]
SAMPLES = ['S{:02d}'.format(i) for i in range(1, 13)]


def plant(mu):
    """Plate 2 eight-fold up in 60 of 200 genes, group B four-fold up in 30 others, Plate crossed with the group: the batch
    leads the variance as measured and the condition after its removal."""
    mu[:60, [3, 4, 5, 9, 10, 11]] *= 8
    mu[60:90, 6:] *= 4


@pytest.fixture(scope='module')
def objects(tmp_path_factory):
    return {key: write_object(tmp_path_factory.mktemp(key) / 'salmon.h5mu', key == 'lengths', plant=plant) for key in ('object', 'lengths')}


def run(variable, script, *args):
    result = subprocess.run([os.environ[variable], str(ROOT / script)] + list(args), capture_output=True, text=True, timeout=900)
    return result.returncode, result.stderr


def transform(method, object_path, out, *model, condition='Sample_Group'):
    out.mkdir(parents=True, exist_ok=True)
    return run(RSCRIPT[method], 'rnaseq/analysis/scripts/explore.R', '--name=m', '--object={}'.format(object_path), '--transformed={}'.format(out / 'transformed.tsv'),
               '--samples={}'.format(out / 'samples.tsv'), '--record={}'.format(out / 'record.json'), '--transform=' + method, '--condition=' + condition, *model)


def figures(out, *roles, condition='Sample_Group'):
    return run('DE_RSCRIPT', 'common/scripts/explore_figures.R', '--transformed={}'.format(out / 'transformed.tsv'), '--samples={}'.format(out / 'samples.tsv'),
               *('--{}={}'.format(f.split('.')[0], out / f) for f in ('pca.pdf', 'scores.tsv', 'loadings.tsv', 'mds.pdf', 'distances.pdf', 'associations.tsv')),
               '--condition=' + condition, '--top=500', *roles)


@pytest.mark.parametrize('method', TRANSFORMS + [pytest.param('rlog', marks=NEEDS['rlog'])])
def test_the_batch_leads_as_measured_and_the_condition_after_its_removal(method, objects, tmp_path):
    code, err = transform(method, objects['object'], tmp_path, '--batch=Plate', '--continuous=RIN')
    assert code == 0, err
    code, err = figures(tmp_path, '--batch=Plate', '--continuous=RIN')
    assert code == 0, err
    table = pd.read_csv(tmp_path / 'associations.tsv', sep='\t').set_index(['view', 'component', 'column']).variance_explained
    assert table['measured', 'PC1', 'Plate'] > 0.9 and table['measured', 'PC1', 'Sample_Group'] < 0.2, table.loc['measured', 'PC1']
    assert table['batch_removed', 'PC1', 'Sample_Group'] > 0.9 and table['batch_removed', 'PC1', 'Plate'] < 0.01, table.loc['batch_removed', 'PC1']
    record = json.loads((tmp_path / 'record.json').read_text())
    assert record['transform']['name'] == method and record['design']['terms'] == ['(Intercept)', 'Sample_Group', 'RIN', 'Plate']
    assert (record['genes']['transformed'] < 200) == (method == 'logcpm')  # filterByExpr; vst and rlog keep every gene
    assert list(pd.read_csv(tmp_path / 'samples.tsv', sep='\t', dtype=str).columns) == ['Sample_ID', 'Sample_Group', 'RIN', 'Plate']
    loadings = pd.read_csv(tmp_path / 'loadings.tsv', sep='\t')
    assert set(loadings.view) == {'measured', 'batch_removed'} and (loadings.gene_name == 'name' + loadings.gene_id).all()
    assert all((tmp_path / f).stat().st_size > 0 for f in ('pca.pdf', 'mds.pdf', 'distances.pdf'))


@pytest.mark.parametrize('method', TRANSFORMS)
def test_the_lengths_enter_each_transform(method, objects, tmp_path):
    tables = []
    for key in ('object', 'lengths'):
        code, err = transform(method, objects[key], tmp_path / key)
        assert code == 0, err
        tables.append(pd.read_csv(tmp_path / key / 'transformed.tsv', sep='\t', index_col='gene_id').drop(columns='gene_name'))
    shared = tables[0].index.intersection(tables[1].index)
    assert (tables[0].loc[shared, SAMPLES[6:]] - tables[1].loc[shared, SAMPLES[6:]]).abs().max().max() > 0.5


@NEEDS['logcpm']
def test_without_batch_one_view_and_a_one_level_condition_is_left_out_of_the_design(objects, tmp_path):
    code, err = transform('logcpm', objects['object'], tmp_path, "--subset=Sample_Group == 'A'", '--pairs=Batch')
    assert code == 0, err
    assert json.loads((tmp_path / 'record.json').read_text())['design']['terms'] == ['(Intercept)', 'Batch']
    code, err = figures(tmp_path, '--pairs=Batch')
    assert code == 0, err
    assert set(pd.read_csv(tmp_path / 'scores.tsv', sep='\t').view) == {'measured'}


@pytest.mark.parametrize('method', TRANSFORMS)
def test_all_is_blind_and_runs_on_a_group_per_sample_and_a_blank(method, objects, tmp_path):
    code, err = transform(method, objects['object'], tmp_path, '--blind=true', condition='Label')
    assert code == 0 and json.loads((tmp_path / 'record.json').read_text())['design']['terms'] == ['(Intercept)'], err
    assert pd.read_csv(tmp_path / 'samples.tsv', sep='\t', dtype=str).Label.iloc[-1] == '(blank)'
    code, err = figures(tmp_path, condition='Label')
    assert code == 0 and pd.read_csv(tmp_path / 'associations.tsv', sep='\t').variance_explained.isna().all(), err


@NEEDS['logcpm']
@pytest.mark.parametrize('model, message', [
    (['--batch=Run'], 'cannot be estimated: Run confounded'),
    (['--batch=Batch', '--covariates=Batch'], 'Batch is named twice'),
    (['--batch=Flowcell'], 'not sample-sheet columns: Flowcell'),
    (['--ref_level=A'], 'not one of'),
    (['--exclude=S01,S02,S03,S04,S05,S06,S07,S08,S09,S10'], 'fewer than three samples'),
])
def test_a_transform_that_is_not_valid_stops_naming_its_cause(model, message, objects, tmp_path):
    code, err = transform('logcpm', objects['object'], tmp_path, *model)
    assert code == 1 and message in err, err
