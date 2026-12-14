"""rnaseq's differential expression engine (rnaseq/analysis/scripts/de.R and its method files) on small files built by the
rnaseq writer (rnaseq_mudata.build), each method in its image, gene and transcript level (with synthetic Salmon folders). Needs mudata, and DE_RSCRIPT (an Rscript in the r-analysis
image: limma-voom, edgeR) and DESEQ2_RSCRIPT (in the deseq2 image); CI: .github/scripts/Rscript-r-analysis and
Rscript-deseq2, whose mounts need pytest's temporary directory under RUNNER_TEMP. A method without its Rscript is skipped."""
import gzip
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
ENGINE = ROOT / 'rnaseq/analysis/scripts/de.R'
sys.path.insert(0, str(ROOT / 'rnaseq/rules/quant/scripts'))
import rnaseq_mudata  # noqa: E402

RSCRIPT = {'limma-voom': 'DE_RSCRIPT', 'edger-qlf': 'DE_RSCRIPT', 'deseq2': 'DESEQ2_RSCRIPT'}
METHODS = [pytest.param(m, marks=pytest.mark.skipif(not os.environ.get(v), reason=v + ': an Rscript in its image')) for m, v in RSCRIPT.items()]
GENES, DE = 200, 20  # the first DE genes are four-fold up in group B
SAMPLES = ['S{:02d}'.format(i) for i in range(1, 13)]


def write_object(path, scale_b_lengths=False, n_genes=GENES, plant=None):
    """Twelve libraries, six per group, one transcript per gene. plant(mu) changes the expected counts (by default the
    first DE genes four-fold up in group B). Group B's lengths change gene by gene with scale_b_lengths (the counts stay)."""
    rng = np.random.default_rng(1)
    genes = ['G{:03d}'.format(i) for i in range(n_genes)]
    length = rng.uniform(500, 3000, (n_genes, 1)) * rng.uniform(0.8, 1.25, (n_genes, 12))
    mu = rng.gamma(2, 150, (n_genes, 1)) * length / 1500  # reads in proportion to the effective length
    if plant:
        plant(mu)
    else:
        mu[:DE, 6:] *= 4
    mu[-10:] = 0.05  # filtered out by filterByExpr
    counts = rng.negative_binomial(10, 10 / (10 + mu)).astype(float)
    if scale_b_lengths:
        length[:, 6:] *= rng.uniform(0.3, 3, (n_genes, 1))
    tpm = counts / length
    tpm = 1e6 * tpm / tpm.sum(axis=0)
    for j, sample in enumerate(SAMPLES):  # Salmon's quant.sf per library, in its folder
        (path.parent / sample).mkdir(exist_ok=True)
        pd.DataFrame({'Name': [g.replace('G', 'T') for g in genes], 'Length': np.ceil(length[:, j]).astype(int), 'EffectiveLength': length[:, j],
                      'TPM': tpm[:, j], 'NumReads': counts[:, j]}).to_csv(path.parent / sample / 'quant.sf', sep='\t', index=False)
    pd.DataFrame({'transcript_id': [g.replace('G', 'T') for g in genes], 'gene_id': genes}).to_csv(path.parent / 'transcripts.tsv', sep='\t', index=False)
    pd.DataFrame({'gene_id': genes, 'gene_name': ['name' + g for g in genes]}).to_csv(path.parent / 'genes.tsv', sep='\t', index=False)
    pd.DataFrame({'Sample_ID': SAMPLES, 'Sample_Group': ['A'] * 6 + ['B'] * 6, 'Time': ['0h'] * 4 + ['24h'] * 4 + ['48h'] * 4, 'Batch': ['1', '2'] * 6,
                  'Unit': ['u1', 'u2', 'u3', 'u4', 'u5', 'u6'] * 2, 'Run': ['r1'] * 6 + ['r2'] * 6, 'Plate': ['1', '1', '1', '2', '2', '2'] * 2, 'Label': ['x{:02d}'.format(i) for i in range(11)] + [''], 'RIN': ['7.5', '8', '9.1', '6.8', '8.4', '7.2'] * 2, 'Dose': ['lo'] * 4 + ['mid'] * 4 + ['hi'] * 4}).to_csv(path.parent / 'sample_info.tsv', sep='\t', index=False)
    rnaseq_mudata.build([path.parent / s / 'quant.sf' for s in SAMPLES], 'salmon', SAMPLES, path.parent / 'sample_info.tsv',
                        path.parent / 'transcripts.tsv', path.parent / 'genes.tsv', ('synthetic', '', 'ref_dir')).write(path)
    return path


@pytest.fixture(scope='module')
def objects(tmp_path_factory):
    return {key: write_object(tmp_path_factory.mktemp(key) / 'salmon.h5mu', key == 'lengths') for key in ('object', 'lengths')}


def engine(method, object_path, out, *model):
    out.mkdir(parents=True, exist_ok=True)
    args = ['--name=m', '--object={}'.format(object_path), '--results={}'.format(out / 'results.tsv'), '--volcano={}'.format(out / 'volcano.pdf'),
            '--record={}'.format(out / 'record.json'), '--method=' + method, '--alpha=0.05', '--adjust=BH'] + list(model)
    args += [a for a in ('--condition=Sample_Group', '--ref_level=A', '--lfc=0', '--feature=gene') if a.split('=')[0] not in ' '.join(model)]
    result = subprocess.run([os.environ[RSCRIPT[method]], str(ENGINE)] + args, capture_output=True, text=True, timeout=600)
    return result.returncode, result.stderr, out


@pytest.mark.parametrize('method', METHODS)
def test_each_method_finds_the_changed_genes_and_writes_the_shared_columns(method, objects, tmp_path):
    code, err, out = engine(method, objects['object'], tmp_path, '--batch=Batch')
    assert code == 0, err
    results = pd.read_csv(out / 'results.tsv', sep='\t', keep_default_na=False, na_values=[''])
    assert list(results.columns[:8]) == ['contrast', 'gene_id', 'log2FC', 'mean', 'statistic', 'pvalue', 'padj', 'significant']
    called = set(results.gene_id[results.significant])  # 200 genes: a loose bound (DESeq2 calls 5 of 25 false here)
    truth = {'G{:03d}'.format(i) for i in range(DE)}
    assert len(called & truth) >= DE - 2 and len(called - truth) <= len(called) // 4, (sorted(called - truth), sorted(truth - called))
    assert (results.set_index('gene_id').loc[sorted(truth), 'log2FC'] > 1).all()
    record = json.loads((out / 'record.json').read_text())
    assert record['method']['name'] == method and record['design']['batch'] == ['Batch'] and record['contrasts'] == ['B - A']
    assert (out / 'volcano.pdf').stat().st_size > 0


@pytest.mark.parametrize('method', METHODS)
def test_the_lengths_enter_each_fit(method, objects, tmp_path):
    """The same counts with other lengths give other results: the offset (limma-voom, edgeR, kept through filterByExpr) and
    DESeq2's normalization factors are the stored lengths."""
    tables = [pd.read_csv(engine(method, objects[key], tmp_path / key)[2] / 'results.tsv', sep='\t').set_index('gene_id').sort_index()
              for key in ('object', 'lengths')]
    shared = tables[0].index.intersection(tables[1].index)
    if method != 'deseq2':  # the offset is subset with the genes filterByExpr keeps
        assert json.loads((tmp_path / 'object/record.json').read_text())['genes']['tested'] < GENES
    assert (tables[0].loc[shared, 'log2FC'] - tables[1].loc[shared, 'log2FC']).abs().max() > 0.1


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
@pytest.mark.parametrize('model, method, message', [
    (['--pairs=Run'], 'limma-voom', 'units with one level of the condition only (leave their samples out with --exclude): r1, r2'),
    (['--block=Unit'], 'edger-qlf', 'fitted by limma-voom only'),
    (['--batch=Run'], 'limma-voom', 'cannot be estimated: Run confounded'),
    (['--batch=Batch', '--covariates=Batch'], 'limma-voom', 'Batch is named twice'),
    (['--pairs=Unit', '--block=Unit'], 'limma-voom', '--pairs and --block in one model'),
    (['--normalization=TMM'], 'limma-voom', 'not one of'),
    (['--continuous=Unit'], 'edger-qlf', '--continuous=Unit: not a number for S01 (u1)'),
    (['--continuous=RIN', '--covariates=RIN'], 'limma-voom', 'RIN is named twice'),
    (['--formula=~ Sample_Group', '--batch=Batch'], 'limma-voom', '--formula replaces --batch: give one of them'),
    (['--formula=~ Sample_Group * Batch'], 'limma-voom', "the term 'Sample_Group:Batch' combines the condition with another variable"),
    (['--formula=~ Batch'], 'limma-voom', "the formula must contain the condition 'Sample_Group' as a term of its own"),
    (['--formula=~ Sample_Group + (1 | Unit)'], 'limma-voom', 'random-effect terms are not supported; use --block'),
    (['--formula=~ Sample_Group + as.numeric(Unit)'], 'edger-qlf', 'the design has no usable value for S01, S02'),
    (['--formula=~ Sample_Group + Run'], 'limma-voom', 'cannot be estimated: Run confounded'),
])
def test_a_design_that_is_not_valid_stops_naming_its_cause(model, method, message, objects, tmp_path):
    code, err, _ = engine(method, objects['object'], tmp_path, *model)
    assert code == 1 and message in err, err


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
@pytest.mark.parametrize('key', ['pairs', 'block'])
def test_pairs_enter_the_design_and_a_block_its_correlation(key, objects, tmp_path):
    code, err, out = engine('limma-voom', objects['object'], tmp_path, '--{}=Unit'.format(key))
    assert code == 0, err
    record = json.loads((out / 'record.json').read_text())
    assert any(c.startswith('Unit') for c in record['design']['columns']) == (key == 'pairs')
    assert (record['method']['block_correlation'] is None) == (key == 'pairs')


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
def test_the_default_contrasts_take_levels_that_are_not_r_names(objects, tmp_path):
    code, err, out = engine('limma-voom', objects['object'], tmp_path, '--condition=Time', '--ref_level=0h')
    assert code == 0, err
    record = json.loads((out / 'record.json').read_text())
    assert record['contrasts'] == ['24h - 0h', '48h - 0h'] and set(record['versions']) == {'R', 'edgeR', 'limma'}


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
def test_edgers_treat_reports_no_statistic(objects, tmp_path):
    code, err, out = engine('edger-qlf', objects['object'], tmp_path, '--lfc=1')
    assert code == 0 and pd.read_csv(out / 'results.tsv', sep='\t').statistic.isna().all(), err


@pytest.mark.parametrize('method', METHODS)
def test_a_continuous_slope_and_written_contrasts_over_three_levels_enter_each_fit(method, objects, tmp_path):
    code, err, out = engine(method, objects['object'], tmp_path, '--continuous=RIN', '--condition=Dose', '--ref_level=lo', '--contrasts=hi - lo,(mid + hi)/2 - lo')
    assert code == 0, err
    record = json.loads((out / 'record.json').read_text())
    assert record['design']['columns'] == ['lo', 'hi', 'mid', 'RIN'] and record['design']['continuous'] == ['RIN']
    assert set(pd.read_csv(out / 'results.tsv', sep='\t').contrast) == set(record['genes']['significant']) == {'hi - lo', '(mid + hi)/2 - lo'}


FORMULA = '~ Sample_Group + as.numeric(RIN) + Batch'


@pytest.mark.parametrize('method', METHODS)
def test_a_formula_with_the_keys_terms_gives_the_keys_numbers(method, objects, tmp_path):
    keys = engine(method, objects['object'], tmp_path / 'keys', '--continuous=RIN', '--batch=Batch')
    formula = engine(method, objects['object'], tmp_path / 'formula', '--formula=' + FORMULA)
    assert keys[0] == 0 and formula[0] == 0, keys[1] + formula[1]
    pd.testing.assert_frame_equal(*[pd.read_csv(out / 'results.tsv', sep='\t') for _, _, out in (keys, formula)], check_exact=False, rtol=1e-10)
    record = json.loads((formula[2] / 'record.json').read_text())
    assert record['design']['formula'] == FORMULA and record['design']['columns'] == ['A', 'B', 'as.numeric.RIN.', 'Batch2']


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
def test_a_formula_fits_a_nuisance_interaction_and_a_transformed_slope_with_a_block(objects, tmp_path):
    code, err, out = engine('limma-voom', objects['object'], tmp_path, '--formula=~ Sample_Group + Batch * Time + log(as.numeric(RIN))', '--block=Unit')
    assert code == 0, err
    record = json.loads((out / 'record.json').read_text())
    assert {'Batch:Time', 'log(as.numeric(RIN))'} <= set(record['design']['terms']) and 'Batch2.Time24h' in record['design']['columns']
    assert isinstance(record['method']['block_correlation'], float)


# --- transcript level ---------------------------------------------------------------------------------------------------
TX_DE, NOISY = 20, 0  # transcripts 0, 2, ..., 38 (one of each of the first 20 genes) four-fold up in group B; 0 has noisy draws


def write_salmon_folders(root, counts, draws):
    """Salmon's folders <root>/<sample>: quant.sf, aux_info/meta_info.json and Gibbs draws in aux_info/bootstrap/bootstraps.gz
    (doubles, one block of every transcript's value per draw, as Salmon writes them); draws(j) gives sample j's draws ×
    transcripts, or None for a folder without draws."""
    names = ['T{:04d}'.format(i) for i in range(counts.shape[0])]
    for j, sample in enumerate(SAMPLES):
        folder = root / sample
        (folder / 'aux_info' / 'bootstrap').mkdir(parents=True, exist_ok=True)
        length = 1000.0 + 10 * np.arange(len(names))
        tpm = 1e6 * (counts[:, j] / length) / (counts[:, j] / length).sum()
        pd.DataFrame({'Name': names, 'Length': (length + 200).astype(int), 'EffectiveLength': length, 'TPM': tpm,
                      'NumReads': counts[:, j]}).to_csv(folder / 'quant.sf', sep='\t', index=False)
        d = draws(j)
        (folder / 'aux_info' / 'meta_info.json').write_text(json.dumps({'num_targets': len(names), 'num_bootstraps': 0 if d is None else len(d), 'samp_type': 'gibbs'}))
        if d is not None:
            with gzip.open(folder / 'aux_info' / 'bootstrap' / 'bootstraps.gz', 'wb') as fh:
                fh.write(np.ascontiguousarray(d, dtype='<f8').tobytes())


@pytest.fixture(scope='module')
def tx(tmp_path_factory):
    """An object with two transcripts per gene built from the folders in <dir>/salmon (Poisson draws, transcript 0's draws
    very spread), and folder sets over the same quant.sf: flat (constant draws, overdispersion 1), nodraws (S03 has none),
    other (S05's counts differ from the object's)."""
    root = tmp_path_factory.mktemp('tx')
    rng = np.random.default_rng(2)
    n = 200
    mu = rng.gamma(2, 150, (n, 1)) * np.ones((1, 12))
    mu[0:2 * TX_DE:2, 6:] *= 4
    counts = rng.negative_binomial(10, 10 / (10 + mu)).astype(float)
    def poisson(j):
        d = rng.poisson(counts[:, j], (30, n)).astype(float)
        d[:, NOISY] = counts[NOISY, j] * rng.uniform(0, 2, 30)
        return d
    write_salmon_folders(root / 'salmon', counts, poisson)
    write_salmon_folders(root / 'flat', counts, lambda j: np.tile(counts[:, j], (30, 1)))
    write_salmon_folders(root / 'nodraws', counts, lambda j: None if SAMPLES[j] == 'S03' else np.tile(counts[:, j], (30, 1)))
    other = counts.copy()
    other[5, 4] += 1
    write_salmon_folders(root / 'other', other, lambda j: np.tile(other[:, j], (30, 1)))
    names = ['T{:04d}'.format(i) for i in range(n)]
    pd.DataFrame({'transcript_id': names, 'gene_id': ['G{:03d}'.format(i // 2) for i in range(n)]}).to_csv(root / 'transcripts.tsv', sep='\t', index=False)
    pd.DataFrame({'gene_id': ['G{:03d}'.format(i) for i in range(n // 2)]}).to_csv(root / 'genes.tsv', sep='\t', index=False)
    pd.DataFrame({'Sample_ID': SAMPLES, 'Sample_Group': ['A'] * 6 + ['B'] * 6}).to_csv(root / 'sample_info.tsv', sep='\t', index=False)
    rnaseq_mudata.build([root / 'salmon' / s / 'quant.sf' for s in SAMPLES], 'salmon', SAMPLES, root / 'sample_info.tsv',
                        root / 'transcripts.tsv', root / 'genes.tsv', ('synthetic', '', 'ref_dir')).write(root / 'salmon.h5mu')
    return root


def tx_engine(method, tx, out, quant='salmon'):
    return engine(method, tx / 'salmon.h5mu', out, '--feature=transcript', *(['--quant={}'.format(tx / quant)] if method != 'deseq2' else []))


@pytest.mark.parametrize('method', METHODS)
def test_each_method_finds_the_changed_transcripts_at_transcript_level(method, tx, tmp_path):
    code, err, out = tx_engine(method, tx, tmp_path)
    assert code == 0, err
    results = pd.read_csv(out / 'results.tsv', sep='\t', keep_default_na=False, na_values=[''])
    assert list(results.columns[:9]) == ['contrast', 'transcript_id', 'gene_id', 'log2FC', 'mean', 'statistic', 'pvalue', 'padj', 'significant']
    assert (results.gene_id == results.transcript_id.map(lambda t: 'G{:03d}'.format(int(t[1:]) // 2))).all()
    truth = {'T{:04d}'.format(i) for i in range(2, 2 * TX_DE, 2)}  # all but the noisy transcript
    called = set(results.transcript_id[results.significant])
    assert len(called & truth) >= len(truth) - 2 and len(called - truth - {'T0000'}) <= len(called) // 4, (sorted(called - truth), sorted(truth - called))
    record = json.loads((out / 'record.json').read_text())
    assert record['input']['modality'] == 'transcript' and record['transcripts']['in_object'] == 200 and 'genes' not in record
    assert (record['input']['draws'] is None) == (method == 'deseq2')
    assert ('use limma-voom or edger-qlf for transcript models' in record['method'].get('warning', '')) == (method == 'deseq2')
    assert ('de.R: warning: deseq2 does not use' in err) == (method == 'deseq2'), err


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
@pytest.mark.parametrize('method', ['limma-voom', 'edger-qlf'])
def test_a_transcript_with_spread_draws_loses_significance_against_the_same_counts_undivided(method, tx, tmp_path):
    """Constant draws give an overdispersion of 1, so the flat folders fit the counts as they are."""
    tables, records = {}, {}
    for quant in ('salmon', 'flat'):
        code, err, out = tx_engine(method, tx, tmp_path / quant, quant)
        assert code == 0, err
        tables[quant] = pd.read_csv(out / 'results.tsv', sep='\t').set_index('transcript_id')
        records[quant] = json.loads((out / 'record.json').read_text())['input']['draws']['overdispersion']
    assert records['flat']['min'] == records['flat']['max'] == 1 and records['salmon']['max'] > 20
    assert tables['flat'].loc['T0000', 'significant'] and not tables['salmon'].significant.get('T0000', False)  # not called, or filtered out


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
@pytest.mark.parametrize('quant, message', [('nodraws', 'nodraws/S03: no Gibbs draws'),
                                            ('other', "counts differ from the object's transcript X for 1 transcripts (T0005)")])
def test_folders_without_draws_or_of_another_quantification_stop(quant, message, tx, tmp_path):
    code, err, _ = tx_engine('edger-qlf', tx, tmp_path, quant)
    assert code == 1 and message in err, err
