"""rnaseq's exploratory transforms (rnaseq/analysis/scripts/explore.R and its method files) and the common figures step
(common/scripts/explore_figures.R) on a small file built by the rnaseq writer with a planted condition and a planted batch.
Needs mudata, DE_RSCRIPT (an Rscript in the r-analysis image: logcpm, the figures) and DESEQ2_RSCRIPT (the deseq2 image: vst),
as test_de_engine.py; a transform without its Rscript is skipped."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'rnaseq/rules/quant/scripts'))
import rnaseq_mudata  # noqa: E402

RSCRIPT = {'logcpm': 'DE_RSCRIPT', 'vst': 'DESEQ2_RSCRIPT'}
NEEDS = {m: pytest.mark.skipif(not (os.environ.get(v) and os.environ.get('DE_RSCRIPT')), reason=v + ' and DE_RSCRIPT') for m, v in RSCRIPT.items()}
TRANSFORMS = [pytest.param(m, marks=NEEDS[m]) for m in RSCRIPT]
GENES = 1500  # vst needs 1000 genes with a mean normalized count above 5
SAMPLES = ['S{:02d}'.format(i) for i in range(1, 13)]
SHEET = {'Sample_ID': SAMPLES, 'Sample_Group': ['A'] * 6 + ['B'] * 6, 'Batch': ['1', '1', '1', '2', '2', '2'] * 2, 'Lane': ['L1', 'L2'] * 6,
         'Run': ['r1'] * 6 + ['r2'] * 6, 'RIN': ['7.5', '8', '9.1', '6.8', '8.4', '7.2'] * 2}


def write_object(path, scale_b_lengths=False):
    """Batch 2 is eight-fold up in 500 genes, group B four-fold up in 150 others, batch crossed with group: the batch
    leads the variance as measured and the condition after its removal. scale_b_lengths changes group B's lengths."""
    rng = np.random.default_rng(3)
    genes = ['G{:04d}'.format(i) for i in range(GENES)]
    length = rng.uniform(500, 3000, (GENES, 1)) * rng.uniform(0.8, 1.25, (GENES, 12))
    mu = rng.gamma(2, 150, (GENES, 1)) * length / 1500
    batch2, group_b = np.array(SHEET['Batch']) == '2', np.array(SHEET['Sample_Group']) == 'B'
    mu[:500, batch2] *= 8
    mu[500:650, group_b] *= 4
    mu[-20:] = 0.05  # filtered out by filterByExpr
    counts = rng.negative_binomial(20, 20 / (20 + mu)).astype(float)
    if scale_b_lengths:
        length[:, group_b] *= rng.uniform(0.3, 3, (GENES, 1))
    tpm = counts / length
    tpm = 1e6 * tpm / tpm.sum(axis=0)
    tables = []
    for level in ('tx', 'gene'):
        for name, values in (('counts', counts), ('abundance', tpm), ('length', length)):
            tables.append(path.parent / '{}_{}.tsv'.format(level, name))
            pd.DataFrame(values, index=[g.replace('G', 'T') if level == 'tx' else g for g in genes], columns=SAMPLES).to_csv(tables[-1], sep='\t')
    pd.DataFrame({'transcript_id': [g.replace('G', 'T') for g in genes], 'gene_id': genes}).to_csv(path.parent / 'transcripts.tsv', sep='\t', index=False)
    pd.DataFrame({'gene_id': genes, 'gene_name': ['name' + g for g in genes]}).to_csv(path.parent / 'genes.tsv', sep='\t', index=False)
    pd.DataFrame(SHEET).to_csv(path.parent / 'sample_info.tsv', sep='\t', index=False)
    rnaseq_mudata.build(tables, 'example/tximport:test', 'salmon', SAMPLES, path.parent / 'sample_info.tsv', path.parent / 'transcripts.tsv',
                        path.parent / 'genes.tsv', ('synthetic', '', 'ref_dir')).write(path)
    return path


@pytest.fixture(scope='module')
def objects(tmp_path_factory):
    return {key: write_object(tmp_path_factory.mktemp(key) / 'salmon.h5mu', key == 'lengths') for key in ('object', 'lengths')}


def run(variable, script, *args):
    result = subprocess.run([os.environ[variable], str(ROOT / script)] + list(args), capture_output=True, text=True, timeout=900)
    return result.returncode, result.stderr


def transform(method, object_path, out, *model):
    out.mkdir(parents=True, exist_ok=True)
    return run(RSCRIPT[method], 'rnaseq/analysis/scripts/explore.R', '--name=m', '--object={}'.format(object_path), '--transformed={}'.format(out / 'transformed.tsv'),
               '--samples={}'.format(out / 'samples.tsv'), '--record={}'.format(out / 'record.json'), '--transform=' + method, '--condition=Sample_Group', *model)


def figures(out, *roles):
    return run('DE_RSCRIPT', 'common/scripts/explore_figures.R', '--transformed={}'.format(out / 'transformed.tsv'), '--samples={}'.format(out / 'samples.tsv'),
               *('--{}={}'.format(f.split('.')[0], out / f) for f in ('pca.pdf', 'scores.tsv', 'loadings.tsv', 'mds.pdf', 'distances.pdf', 'associations.tsv')),
               '--condition=Sample_Group', '--top=500', *roles)


@pytest.mark.parametrize('method', TRANSFORMS)
def test_the_batch_leads_as_measured_and_the_condition_after_its_removal(method, objects, tmp_path):
    code, err = transform(method, objects['object'], tmp_path, '--batch=Batch', '--continuous=RIN')
    assert code == 0, err
    code, err = figures(tmp_path, '--batch=Batch', '--continuous=RIN')
    assert code == 0, err
    table = pd.read_csv(tmp_path / 'associations.tsv', sep='\t').set_index(['view', 'component', 'column']).variance_explained
    assert table['measured', 'PC1', 'Batch'] > 0.9 and table['measured', 'PC1', 'Sample_Group'] < 0.2, table.loc['measured', 'PC1']
    assert table['batch_removed', 'PC1', 'Sample_Group'] > 0.9 and table['batch_removed', 'PC1', 'Batch'] < 0.01, table.loc['batch_removed', 'PC1']
    record = json.loads((tmp_path / 'record.json').read_text())
    assert record['transform']['name'] == method and record['design']['terms'] == ['(Intercept)', 'Sample_Group', 'RIN', 'Batch']
    assert (record['genes']['transformed'] < GENES) == (method == 'logcpm')  # filterByExpr; vst keeps every gene
    assert list(pd.read_csv(tmp_path / 'samples.tsv', sep='\t', dtype=str).columns) == ['Sample_ID', 'Sample_Group', 'RIN', 'Batch']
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
    code, err = transform('logcpm', objects['object'], tmp_path, "--subset=Sample_Group == 'A'", '--pairs=Lane')
    assert code == 0, err
    assert json.loads((tmp_path / 'record.json').read_text())['design']['terms'] == ['(Intercept)', 'Lane']
    code, err = figures(tmp_path, '--pairs=Lane')
    assert code == 0, err
    assert set(pd.read_csv(tmp_path / 'scores.tsv', sep='\t').view) == {'measured'}


@NEEDS['logcpm']
@pytest.mark.parametrize('model, message', [
    (['--batch=Run'], 'cannot be estimated: Run confounded'),
    (['--batch=Batch', '--covariates=Batch'], 'Batch is named twice'),
    (['--batch=Plate'], 'not sample-sheet columns: Plate'),
    (['--ref_level=A'], 'not one of'),
    (['--exclude=S01,S02,S03,S04,S05,S06,S07,S08,S09,S10'], 'fewer than three samples'),
])
def test_a_transform_that_is_not_valid_stops_naming_its_cause(model, message, objects, tmp_path):
    code, err = transform('logcpm', objects['object'], tmp_path, *model)
    assert code == 1 and message in err, err
