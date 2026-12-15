"""rnaseq's differential transcript usage engine (rnaseq/analysis/scripts/dtu.R and its method files) on a transcript object
built by the rnaseq writer from synthetic Salmon folders (quant.sf, meta_info.json, Gibbs draws), each method in its image.
Needs mudata, and DE_RSCRIPT (an Rscript in the r-analysis image: limma-diffsplice, edger-diffsplice) and SATURN_RSCRIPT
(in the saturn image); CI: .github/scripts/Rscript-r-analysis and Rscript-saturn. A method without its Rscript is skipped."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_de_engine import ROOT, SAMPLES, rnaseq_mudata, write_salmon_folders  # noqa: E402

ENGINE = ROOT / 'rnaseq/analysis/scripts/dtu.R'
RSCRIPT = {'limma-diffsplice': 'DE_RSCRIPT', 'edger-diffsplice': 'DE_RSCRIPT', 'saturn': 'SATURN_RSCRIPT', 'limma-logodds': 'DE_RSCRIPT'}
METHODS = [pytest.param(m, marks=pytest.mark.skipif(not os.environ.get(v), reason=v + ': an Rscript in its image')) for m, v in RSCRIPT.items()]
DIFFSPLICE = [p for p in METHODS if p.values[0] != 'saturn']
GENES, SWITCH, WHOLE = 300, range(0, 20), range(20, 40)  # three transcripts per gene; switches: B swaps the shares of the first two; whole: B four-fold, shares kept
TRIPLED = range(GENES - 20, GENES - 10)  # the first transcript three-fold in B, the others unchanged


def gene(i):
    return 'G{:03d}'.format(i // 3)


def build(root, n_genes=GENES):
    rng = np.random.default_rng(3)
    share = np.tile([0.7, 0.2, 0.1], n_genes).reshape(n_genes, 3)
    mu = rng.gamma(2, 300, (n_genes, 1, 1)) * share[:, :, None] * np.ones((1, 1, 12))
    mu[list(SWITCH), 0, 6:], mu[list(SWITCH), 1, 6:] = mu[list(SWITCH), 1, 6:], mu[list(SWITCH), 0, 6:].copy()
    mu[list(WHOLE), :, 6:] *= 4
    mu[-20:-10, 0, 6:] *= 3  # TRIPLED
    mu[-10:] = 0.05  # filtered out
    mu = mu.reshape(3 * n_genes, 12)
    counts = rng.negative_binomial(20, 20 / (20 + mu)).astype(float)
    write_salmon_folders(root / 'salmon', counts, lambda j: rng.poisson(counts[:, j], (30, len(counts))).astype(float))
    write_salmon_folders(root / 'nodraws', counts, lambda j: None if SAMPLES[j] == 'S02' else np.tile(counts[:, j], (30, 1)))
    names = ['T{:04d}'.format(i) for i in range(3 * n_genes)]
    pd.DataFrame({'transcript_id': names, 'gene_id': [gene(i) for i in range(3 * n_genes)]}).to_csv(root / 'transcripts.tsv', sep='\t', index=False)
    pd.DataFrame({'gene_id': sorted({gene(i) for i in range(3 * n_genes)})}).to_csv(root / 'genes.tsv', sep='\t', index=False)
    pd.DataFrame({'Sample_ID': SAMPLES, 'Sample_Group': ['A'] * 6 + ['B'] * 6, 'Batch': ['1', '2'] * 6,
                  'Unit': ['u1', 'u2', 'u3', 'u4', 'u5', 'u6'] * 2}).to_csv(root / 'sample_info.tsv', sep='\t', index=False)
    rnaseq_mudata.build([root / 'salmon' / s / 'quant.sf' for s in SAMPLES], 'salmon', SAMPLES, root / 'sample_info.tsv',
                        root / 'transcripts.tsv', root / 'genes.tsv', ('synthetic', '', 'ref_dir')).write(root / 'salmon.h5mu')
    return root


@pytest.fixture(scope='module')
def tx(tmp_path_factory):
    return build(tmp_path_factory.mktemp('dtu'))


def engine(method, root, out, *model, quant='salmon'):
    out.mkdir(parents=True, exist_ok=True)
    args = ['--name=m', '--object={}'.format(root / 'salmon.h5mu'), '--transcripts={}'.format(out / 'transcripts.tsv'), '--figures={}'.format(out / 'usage.pdf'),
            '--record={}'.format(out / 'record.json'), '--dtu_method=' + method, '--alpha=0.05', '--adjust=BH', '--condition=Sample_Group', '--ref_level=A']
    args += ['--quant={}'.format(root / quant)] if method.endswith('diffsplice') else []
    args += ['--genes={}'.format(out / 'genes.tsv')] if method != 'saturn' else []
    result = subprocess.run([os.environ[RSCRIPT[method]], str(ENGINE)] + args + list(model), capture_output=True, text=True, timeout=600)
    return result.returncode, result.stderr, out


@pytest.mark.parametrize('method', METHODS)
def test_each_method_calls_the_switches_and_not_a_gene_whose_total_changes(method, tx, tmp_path):
    code, err, out = engine(method, tx, tmp_path, '--batch=Batch')
    assert code == 0, err
    t = pd.read_csv(out / 'transcripts.tsv', sep='\t', keep_default_na=False, na_values=[''])
    assert list(t.columns[:8]) == ['contrast', 'transcript_id', 'gene_id', 'usage_change', 'statistic', 'pvalue', 'padj', 'significant']
    assert (t.gene_id == t.transcript_id.map(lambda x: gene(int(x[1:])))).all()
    switches = {'T{:04d}'.format(3 * g + k) for g in SWITCH for k in (0, 1)}
    whole = {'T{:04d}'.format(3 * g + k) for g in WHOLE for k in range(3)}
    tripled = {gene(3 * i) for i in TRIPLED}
    called = set(t.transcript_id[t.significant & ~t.gene_id.isin(tripled)])
    # at about 5% of 40 calls: satuRn calls two false here, one of them in a whole-gene change; the diffSplice methods none
    assert len(called & switches) >= len(switches) - 2 and len(called & whole) <= 1 and len(called - switches) <= 2, (sorted(called - switches), sorted(switches - called))
    up = t.set_index('transcript_id').loc[['T{:04d}'.format(3 * g + 1) for g in SWITCH], 'usage_change']
    assert (up > 0).all()  # the second transcript gains share in B
    # three-fold against the rest of its gene, as a fold change and as an odds ratio: 1.58 in log2, 1.10 in satuRn's natural log
    change = t.set_index('transcript_id').loc[['T{:04d}'.format(3 * g) for g in TRIPLED], 'usage_change'].median()
    assert change == pytest.approx(np.log(3) if method == 'saturn' else np.log2(3), abs=0.2)
    record = json.loads((out / 'record.json').read_text())
    assert record['method']['name'] == method and record['contrasts'] == ['B - A'] and record['transcripts']['in_object'] == 3 * GENES
    assert record['transcripts']['left_out_by_filter'] >= 30 and record['transcripts']['tested'] == len(t) and record['genes']['tested'] == t.gene_id.nunique()
    assert (record['input']['draws'] is None) == (method in ('saturn', 'limma-logodds')) and (out / 'usage.pdf').stat().st_size > 0
    assert ('use edger-diffsplice or saturn' in record['method'].get('warning', '')) == ('dtu.R: warning: limma-diffsplice' in err) == (method == 'limma-diffsplice'), err
    if method == 'saturn':
        assert not (out / 'genes.tsv').exists() and record['method']['pvalue'] == {'B - A': 'empirical (empirical_pval)'}
    else:
        g = pd.read_csv(out / 'genes.tsv', sep='\t', keep_default_na=False, na_values=[''])
        assert list(g.columns) == ['contrast', 'gene_id', 'statistic', 'pvalue', 'padj', 'significant']
        called = set(g.gene_id[g.significant]) - tripled
        assert {gene(3 * i) for i in SWITCH} <= called and not called & {gene(3 * i) for i in WHOLE} and len(called) <= len(SWITCH) + 2, sorted(called)


@pytest.mark.skipif(not os.environ.get('SATURN_RSCRIPT'), reason='SATURN_RSCRIPT: an Rscript in the saturn image')
def test_saturn_below_500_tested_transcripts_reports_its_regular_p_values(tmp_path):
    code, err, out = engine('saturn', build(tmp_path / 'small', n_genes=60), tmp_path / 'out')
    assert code == 0, err
    assert json.loads((out / 'record.json').read_text())['method']['pvalue'] == {'B - A': 'regular (pval): fewer than 500 tested transcripts'}


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript in the r-analysis image')
def test_a_block_enters_limmas_fit_as_a_correlation(tx, tmp_path):
    code, err, out = engine('limma-diffsplice', tx, tmp_path, '--block=Unit')
    assert code == 0, err
    assert isinstance(json.loads((out / 'record.json').read_text())['method']['block_correlation'], float)


@pytest.mark.parametrize('method, model, quant, message', [
    ('edger-diffsplice', ['--block=Unit'], 'salmon', 'fitted by limma-diffsplice only, not by edger-diffsplice'),
    ('limma-diffsplice', [], 'nodraws', 'nodraws/S02: no Gibbs draws'),
    ('limma-diffsplice', ['--batch=Sample_Group'], 'salmon', 'Sample_Group is named twice'),
    ('saturn', ['--quant=x'], 'salmon', '--quant is read by limma-diffsplice and edger-diffsplice'),
    ('saturn', ['--lfc=1'], 'salmon', 'not one of'),
])
def test_what_a_method_cannot_fit_stops_naming_its_cause(method, model, quant, message, tx, tmp_path):
    if not os.environ.get(RSCRIPT[method]):
        pytest.skip(RSCRIPT[method] + ': an Rscript in its image')
    code, err, _ = engine(method, tx, tmp_path, *model, quant=quant)
    assert code == 1 and message in err, err
