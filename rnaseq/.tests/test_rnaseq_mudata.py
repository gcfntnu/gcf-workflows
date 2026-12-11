"""The bulk RNA-seq object (#605, rnaseq/docs/anndata-contract.md) from the synthetic Salmon fixture (fixture/README.md):
rnaseq_object_inputs.R in the tximport image, then rnaseq_mudata.py build here; the object is compared by ID with a
separate R tximport call.

Runs with TXIMPORT_RSCRIPT, an Rscript in the `tximport` image of docker.config (CI: .github/scripts/Rscript-tximport,
whose mounts need pytest's temporary directory under RUNNER_TEMP), and mudata; skipped without them."""
import os
from pathlib import Path
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
RSCRIPT = os.environ.get('TXIMPORT_RSCRIPT')
if not RSCRIPT:
    pytest.skip('TXIMPORT_RSCRIPT: an Rscript in the tximport image of docker.config', allow_module_level=True)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SCRIPTS = Path(__file__).resolve().parents[1] / 'rules/quant/scripts'
FIXTURE = Path(__file__).resolve().parent / 'fixture'
sys.path.insert(0, str(SCRIPTS))
import rnaseq_mudata  # noqa: E402

LIBRARIES = ['L1', 'L2', 'L3', 'L4']
ORDER = ['L3', 'L1', 'L4', 'L2']  # the workflow's order here: neither sorted nor the sample sheet's (L2, L4, L1, L3)


def run(*argv):
    return subprocess.run([str(a) for a in argv], capture_output=True, text=True, timeout=600)


def supply(out, libraries=ORDER, base=FIXTURE / 'salmon', txinfo=FIXTURE / 'transcripts.tsv', samples=None):
    return run(RSCRIPT, SCRIPTS / 'rnaseq_object_inputs.R', '--samples', *(samples or libraries), '--txinfo', txinfo,
               '--outdir', out, *[base / lib / 'quant.sf' for lib in libraries])


@pytest.fixture(scope='module')
def written(tmp_path_factory):
    """The writer's file."""
    out = tmp_path_factory.mktemp('object')
    result = supply(out)
    assert result.returncode == 0, result.stderr
    result = run(sys.executable, SCRIPTS / 'rnaseq_mudata.py', 'build', '--tables', *[out / (t + '.tsv.gz') for t in rnaseq_mudata.TABLES],
                 '--importer-image', 'example/tximport:test', '--route', 'salmon2', '--samples', *ORDER, '--sample-info', FIXTURE / 'sample_info.tsv',
                 '--transcript-info', FIXTURE / 'transcripts.tsv', '--gene-info', FIXTURE / 'genes.tsv', '--organism', 'synthetic',
                 '--genome-assembly=', '--gene-annotation=ref_dir', '--output', out / 'salmon.h5mu')
    assert result.returncode == 0, result.stderr
    return out / 'salmon.h5mu'


@pytest.fixture(scope='module')
def built(written):
    return mudata.read_h5mu(written)


# R tximport's own result on the same libraries, gene level by tximport's tx2gene path, written at 17 digits
REFERENCE_R = r'''
suppressPackageStartupMessages(library(tximport))
a <- commandArgs(TRUE); out <- a[1]; files <- a[-(1:2)]; names(files) <- basename(dirname(files))
t2g <- read.delim(a[2], colClasses = "character")[, c("transcript_id", "gene_id")]
txi <- list(tx = tximport(files, type = "salmon", txOut = TRUE), gene = tximport(files, type = "salmon", tx2gene = t2g))
for (l in names(txi)) for (k in c("counts", "abundance", "length")) { m <- txi[[l]][[k]]
  write.table(cbind(id = rownames(m), apply(m, 2, sprintf, fmt = "%.17g")), file.path(out, paste0(l, "_", k, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE) }
'''


def frame(mod, layer=None):
    """A modality's matrix as features × samples, by ID."""
    x = mod.X if layer is None else mod.layers[layer]
    return pd.DataFrame(rnaseq_mudata._dense(x).T, index=mod.var_names, columns=mod.obs_names)


def test_the_object_is_r_tximports_result_by_id(built, tmp_path):
    (tmp_path / 'reference.R').write_text(REFERENCE_R)
    result = run(RSCRIPT, tmp_path / 'reference.R', tmp_path, FIXTURE / 'transcripts.tsv', *[FIXTURE / 'salmon' / lib / 'quant.sf' for lib in LIBRARIES])
    assert result.returncode == 0, result.stderr
    for level, mod in (('tx', built.mod['transcript']), ('gene', built.mod['gene'])):
        for kind, layer in (('counts', None), ('abundance', 'abundance'), ('length', 'length')):
            theirs = pd.read_csv(tmp_path / f'{level}_{kind}.tsv', sep='\t', index_col=0, dtype={'id': str}, float_precision='round_trip')
            ours = frame(mod, layer)
            assert sorted(ours.index) == sorted(theirs.index) and sorted(ours.columns) == sorted(theirs.columns)
            np.testing.assert_array_equal(ours.loc[theirs.index, theirs.columns].to_numpy(), theirs.to_numpy(), err_msg=f'{level} {kind}')
    assert list(built.obs_names) == ORDER and rnaseq_mudata.check(built) == [] and built.uns['route'] == 'salmon2'


def test_the_supplier_stops_on_misaligned_libraries(tmp_path):
    for lib in LIBRARIES:  # one library's targets in another order
        table = (FIXTURE / 'salmon' / lib / 'quant.sf').read_text().splitlines(True)
        (tmp_path / 'mixed' / lib).mkdir(parents=True)
        (tmp_path / 'mixed' / lib / 'quant.sf').write_text(''.join(table[:1] + table[:0:-1] if lib == 'L4' else table))
    result = supply(tmp_path / 'out', base=tmp_path / 'mixed')
    assert result.returncode != 0 and 'a library whose targets differ' in result.stderr


def test_the_supplier_stops_on_a_target_without_a_gene(tmp_path):
    lines = (FIXTURE / 'transcripts.tsv').read_text().splitlines(True)
    (tmp_path / 'short.tsv').write_text(''.join(line for line in lines if not line.startswith('SYNT0010.1\t')))
    result = supply(tmp_path / 'out', txinfo=tmp_path / 'short.tsv')
    assert result.returncode != 0 and '1 quantified targets have no gene in' in result.stderr and 'SYNT0010.1' in result.stderr


def test_the_supplier_stops_when_the_folders_are_not_the_samples_in_order(tmp_path):
    result = supply(tmp_path / 'out', samples=LIBRARIES)
    assert result.returncode != 0 and "the quantification folders must be the workflow's samples in its order" in result.stderr


def test_the_sample_sheet_is_carried_as_written(built):
    obs = built.obs.astype(object)
    assert list(obs.columns) == ['Sample_Group', 'Source', 'Batch', 'Dose', 'RIN', 'Comment', 'Ratio 260%2F280']
    assert obs.loc['L2'].tolist() == ['short', 'SRC1', '010', '2.10', 'NA', '', '2.0']
    assert dict(built.uns['obs_column_names']) == {'Ratio 260%2F280': 'Ratio 260/280'}
    # two submitted items of one source (an ordinary column): two rows, never merged
    assert obs.loc[['L1', 'L2'], 'Source'].tolist() == ['SRC1', 'SRC1']
    assert not np.array_equal(frame(built.mod['gene'])['L1'], frame(built.mod['gene'])['L2'])


def test_a_broken_gene_sum_fails_validation(built, tmp_path):
    mdata = built.copy()
    x = np.array(mdata.mod['gene'].X)
    x[0, 3] *= 1 + 1e-9
    mdata.mod['gene'].X = x
    mdata.write(tmp_path / 'broken.h5mu')
    result = run(sys.executable, SCRIPTS / 'rnaseq_mudata.py', 'validate', tmp_path / 'broken.h5mu')
    assert result.returncode != 0 and "gene: X must be the sum of its transcripts'" in result.stderr


def test_the_export_is_r_tximports_result(written, built, tmp_path):
    """The five value tables equal R tximport's own result by ID, as a customer reads the delivered tables (features as
    rows, samples as columns); the info tables are gcfdb's rows as written."""
    result = run(sys.executable, SCRIPTS / 'rnaseq_mudata.py', 'export', written, '--outdir', tmp_path / 'export')
    assert result.returncode == 0, result.stderr
    (tmp_path / 'reference.R').write_text(REFERENCE_R)
    result = run(RSCRIPT, tmp_path / 'reference.R', tmp_path, FIXTURE / 'transcripts.tsv', *[FIXTURE / 'salmon' / lib / 'quant.sf' for lib in LIBRARIES])
    assert result.returncode == 0, result.stderr
    reference = {'gene_counts': 'gene_counts', 'gene_tpm': 'gene_abundance', 'gene_lengths': 'gene_length',
                 'transcript_counts': 'tx_counts', 'transcript_tpm': 'tx_abundance'}
    for stem, _, _ in rnaseq_mudata.EXPORTS:
        theirs = pd.read_csv(tmp_path / (reference[stem] + '.tsv'), sep='\t', index_col=0, float_precision='round_trip')
        ours = pd.read_csv(tmp_path / 'export' / (stem + '.tsv'), sep='\t', index_col=0, float_precision='round_trip')
        assert list(ours.columns) == ORDER and sorted(ours.index) == sorted(theirs.index), stem
        # the export writes 15 significant digits, as today's tables did
        np.testing.assert_allclose(ours.loc[theirs.index, theirs.columns].to_numpy(), theirs.to_numpy(), rtol=1e-14, atol=0, err_msg=stem)
    for stem, name, id_column in rnaseq_mudata.INFO:
        ours = pd.read_csv(tmp_path / 'export' / (stem + '.tsv'), sep='\t', dtype=str, keep_default_na=False)
        gcfdb = pd.read_csv(FIXTURE / ('genes.tsv' if name == 'gene' else 'transcripts.tsv'), sep='\t', dtype=str, keep_default_na=False)
        assert ours.columns[0] == id_column and list(ours[id_column]) == list(built.mod[name].var_names), stem
        pd.testing.assert_frame_equal(ours, gcfdb.set_index(id_column).loc[ours[id_column]].reset_index()[ours.columns])


@pytest.mark.skipif(not os.environ.get('ANNDATA_RSCRIPT'), reason='ANNDATA_RSCRIPT: an Rscript with anndataR, rhdf5 and jsonlite (the r-analysis image)')
def test_r_reads_the_object_as_python_does(written, built, tmp_path):
    """common/scripts/read_h5mu.R reads both modalities (X, layers, obs and var as text) and the file-level obs as mudata does."""
    sys.path.insert(0, str(SCRIPTS.parents[3] / 'common/.tests'))
    import anndata_r
    r = anndata_r.read_in_r(written, tmp_path / 'r.json')
    assert list(r['mod']) == list(built.mod) == ['gene', 'transcript']
    for name, mod in built.mod.items():
        anndata_r.assert_conforms(mod, r['mod'][name], name)
    assert r['obs_names'] == list(built.obs_names) and r['obs']['Batch']['values'][list(built.obs_names).index('L2')] == '010'
    anndata_r.assert_same_columns(built.obs, r['obs'], 'obs')
