"""The bulk RNA-seq object (#605, rnaseq/docs/anndata-contract.md) from the synthetic Salmon fixture (fixture/README.md):
rule salmon_object_inputs' command in the tximport image, then rule salmon_mudata's command here. The reopened object is
compared by ID with R tximport's own result (the production salmon_tximport RDS, summarized to genes by a separate R
call); every rule of the validator fails when its condition is broken; libraries and targets in another order give the
same object by ID; the sample sheet is carried as written.

Runs with TXIMPORT_RSCRIPT, an Rscript in the `tximport` image of docker.config (CI: .github/scripts/Rscript-tximport,
whose mounts need pytest's temporary directory under RUNNER_TEMP), and mudata; skipped without them."""
import copy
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
import scipy.sparse as sp  # noqa: E402

from rule_shell import rule_argv  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
QUANT = ROOT / 'rnaseq/rules/quant'
SCRIPTS = QUANT / 'scripts'
FIXTURE = Path(__file__).resolve().parent / 'fixture'
sys.path.insert(0, str(SCRIPTS))
import rnaseq_mudata  # noqa: E402

LIBRARIES = ['L1', 'L2', 'L3', 'L4']
ORDER = ['L3', 'L1', 'L4', 'L2']  # the workflow's order here: neither sorted nor the sample sheet's (L2, L4, L1, L3)
TABLES = ('tx_counts', 'tx_abundance', 'tx_length', 'gene_counts', 'gene_abundance', 'gene_length')
IMAGE = 'example/tximport:test'


def quant(libraries, base=FIXTURE / 'salmon'):
    return [str(base / lib / 'quant.sf') for lib in libraries]


def run(argv, executable):
    result = subprocess.run([executable, *argv[1:]], capture_output=True, text=True, timeout=600)
    return result


def supply(out, libraries=ORDER, base=FIXTURE / 'salmon', txinfo=FIXTURE / 'transcripts.tsv', samples=None):
    """Rule salmon_object_inputs' command on the libraries' quant.sf, in their order (the workflow's samples unless
    `samples`); the CompletedProcess."""
    out.mkdir(parents=True, exist_ok=True)
    argv = rule_argv(QUANT / 'salmon.smk', 'salmon_object_inputs', {
        'input': {'quant': quant(libraries, base), 'txinfo': txinfo},
        'params': {'script': SCRIPTS / 'rnaseq_object_inputs.R', 'outdir': out, 'samples': samples or libraries}})
    assert argv[0] == 'Rscript', argv
    return run(argv, RSCRIPT)


def write(supplied, output, samples=ORDER, sheet=FIXTURE / 'sample_info.tsv', geneinfo=FIXTURE / 'genes.tsv',
          txinfo=FIXTURE / 'transcripts.tsv', importer=None, assembly='SYN1', annotation='Synthetic 1'):
    """Rule salmon_mudata's command on a supplier's folder; the CompletedProcess."""
    argv = rule_argv(QUANT / 'salmon.smk', 'salmon_mudata', {
        'input': dict({t: supplied / (t + '.tsv.gz') for t in TABLES}, importer=importer or supplied / 'importer.tsv',
                      sample_info=sheet, txinfo=txinfo, geneinfo=geneinfo),
        'params': {'script': SCRIPTS / 'rnaseq_mudata.py', 'image': IMAGE, 'samples': samples, 'organism': 'synthetic',
                   'assembly': assembly, 'annotation': annotation},
        'output': output})
    assert argv[0] == 'python', argv
    return run(argv, sys.executable)


# R tximport's own result on the same libraries: the production rule salmon_tximport (draws included) and
# summarizeToGene on its RDS with the RDS's own map, written at 17 digits by this separate call.
REFERENCE_R = r'''
suppressPackageStartupMessages(library(tximport))
a <- commandArgs(TRUE); txi <- readRDS(a[1]); out <- a[2]
g <- summarizeToGene(txi, txi$tx2gene)
w <- function(m, f) write.table(cbind(id = rownames(m), matrix(sprintf("%.17g", m), nrow(m), dimnames = list(NULL, colnames(m)))),
                                file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
for (k in c("counts", "abundance", "length")) { w(txi[[k]], paste0("tx_", k, ".tsv")); w(g[[k]], paste0("gene_", k, ".tsv")) }
write.table(txi$tx2gene, file.path(out, "tx2gene.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(as.character(packageVersion("tximport")), file = file.path(out, "version"))
'''


@pytest.fixture(scope='module')
def reference(tmp_path_factory):
    base = tmp_path_factory.mktemp('reference')
    argv = rule_argv(QUANT / 'salmon.smk', 'salmon_tximport', {
        'input': {'files': ' '.join(quant(LIBRARIES)), 'txinfo': FIXTURE / 'transcripts.tsv'},
        'params': {'script': SCRIPTS / 'tximport.R'}, 'output': base / 'transcriptome_salmon.rds'})
    result = run(argv, RSCRIPT)
    assert result.returncode == 0, result.stderr
    (base / 'reference.R').write_text(REFERENCE_R)
    result = subprocess.run([RSCRIPT, str(base / 'reference.R'), str(base / 'transcriptome_salmon.rds'), str(base)],
                            capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr
    read = lambda name: pd.read_csv(base / name, sep='\t', index_col=0, dtype={'id': str}, float_precision='round_trip')
    tables = {name: read(name + '.tsv') for name in TABLES}
    tables['tx2gene'] = pd.read_csv(base / 'tx2gene.tsv', sep='\t', dtype=str, keep_default_na=False)
    tables['version'] = (base / 'version').read_text()
    return tables


@pytest.fixture(scope='module')
def supplied(tmp_path_factory):
    out = tmp_path_factory.mktemp('object')
    result = supply(out / 'inputs')
    assert result.returncode == 0, result.stderr
    return out / 'inputs'


@pytest.fixture(scope='module')
def built(supplied):
    output = supplied.parent / 'salmon.h5mu'
    result = write(supplied, output)
    assert result.returncode == 0, result.stderr
    return mudata.read_h5mu(output)


def frame(mod, layer=None):
    """A modality's matrix as features × samples, by ID."""
    x = mod.X if layer is None else mod.layers[layer]
    return pd.DataFrame(rnaseq_mudata._dense(x).T, index=mod.var_names, columns=mod.obs_names)


def test_the_object_is_r_tximports_result_by_id(built, reference):
    """Independent of the supplier's tables: every matrix equals R tximport's own, by feature and sample ID."""
    for level, mod in (('tx', built.mod['transcript']), ('gene', built.mod['gene'])):
        for kind, layer in (('counts', None), ('abundance', 'abundance'), ('length', 'length')):
            ours, theirs = frame(mod, layer), reference['{}_{}'.format(level, kind)]
            assert sorted(ours.index) == sorted(theirs.index) and sorted(ours.columns) == sorted(theirs.columns)
            np.testing.assert_array_equal(ours.loc[theirs.index, theirs.columns].to_numpy(), theirs.to_numpy(), err_msg=f'{level} {kind}')
    tx2gene = reference['tx2gene'].set_index('transcript_id')['gene_id']
    tx = built.mod['transcript']
    assert tx.var['gene_id'].astype(str).to_dict() == tx2gene.loc[tx.var_names].to_dict()
    assert built.uns['importer']['version'] == reference['version'] and built.uns['importer']['image'] == IMAGE


def test_the_object_has_its_modalities_layers_and_records(built):
    assert list(built.mod) == ['gene', 'transcript'] and list(built.obs_names) == ORDER
    gene, tx = built.mod['gene'], built.mod['transcript']
    assert gene.shape == (4, 36) and tx.shape == (4, 70)
    assert not sp.issparse(gene.X) and sp.issparse(tx.X) and sp.issparse(tx.layers['abundance']) and not sp.issparse(tx.layers['length'])
    # transcripts in Salmon's order, genes in code-point order
    assert list(tx.var_names) == pd.read_csv(FIXTURE / 'salmon/L1/quant.sf', sep='\t')['Name'].tolist()
    assert list(gene.var_names) == sorted(gene.var_names)
    assert dict(built.uns['contract']) == rnaseq_mudata.CONTRACT and built.uns['route'] == 'salmon'
    assert built.uns['counts_from_abundance'] == 'no' and all(m.uns['counts_from_abundance'] == 'no' for m in built.mod.values())
    assert dict(built.uns['reference']) == {'organism': 'synthetic', 'genome_assembly': 'SYN1', 'gene_annotation': 'Synthetic 1'}
    assert dict(built.uns['importer']) == {'name': 'tximport', 'version': '1.42.0', 'image': IMAGE}
    assert rnaseq_mudata.check(built) == []


def test_the_cases_of_the_fixture_have_rs_values(built, reference):
    """The isoform switch, the genes without reads and the isoform never expressed (fixture/README.md)."""
    gene, tx = built.mod['gene'], built.mod['transcript']
    glen, tlen, gab = frame(gene, 'length'), frame(tx, 'length'), frame(gene, 'abundance')
    # isoform switch: the gene's length follows the dominant isoform (500 bp in L1, L2; 3,000 bp in L3, L4)
    assert glen.loc['SYNG0001', ['L1', 'L2']].max() < 1000 < 2000 < glen.loc['SYNG0001', ['L3', 'L4']].min()
    # zero everywhere: no counts; length is the mean over its transcripts of their mean effective length
    assert (frame(gene).loc['SYNG0002'] == 0).all() and (gab.loc['SYNG0002'] == 0).all()
    assert glen.loc['SYNG0002'].tolist() == [tlen.loc[['SYNT0003.1', 'SYNT0004.1']].mean(axis=1).mean()] * 4
    # zero in L4 only: L4's length is the geometric mean of the other three
    assert gab.loc['SYNG0003', 'L4'] == 0 and (gab.loc['SYNG0003', ['L1', 'L2', 'L3']] > 0).all()
    np.testing.assert_allclose(glen.loc['SYNG0003', 'L4'], np.exp(np.log(glen.loc['SYNG0003', ['L1', 'L2', 'L3']]).mean()), rtol=1e-15)
    # never expressed, in an expressed gene: kept, with zeros and Salmon's effective length
    assert (frame(tx).loc['SYNT0010.1'] == 0).all() and (frame(gene).loc['SYNG0006'] > 0).all()
    efflen = pd.read_csv(FIXTURE / 'salmon/L1/quant.sf', sep='\t', index_col=0)['EffectiveLength']
    assert tlen.loc['SYNT0010.1', 'L1'] == efflen['SYNT0010.1']
    for name in ('gene_length', 'gene_counts'):  # the same values as R, at these features
        mod, layer = (gene, 'length') if name == 'gene_length' else (gene, None)
        ours = frame(mod, layer).loc[['SYNG0001', 'SYNG0002', 'SYNG0003', 'SYNG0006'], LIBRARIES]
        np.testing.assert_array_equal(ours.to_numpy(), reference[name].loc[ours.index, LIBRARIES].to_numpy())


def test_the_sample_sheet_is_carried_as_written(built):
    obs = built.obs.astype(object)
    assert list(obs.columns) == ['Sample_Group', 'Source', 'Batch', 'Dose', 'RIN', 'Comment', 'Ratio 260%2F280']
    assert obs.loc['L2'].tolist() == ['short', 'SRC1', '010', '2.10', 'NA', '', '2.0']
    assert obs.loc['L3', 'Comment'] == 'NA' and obs.loc['L1', 'Dose'] == '' and obs.loc['L4', 'Ratio 260%2F280'] == ''
    assert dict(built.uns['obs_column_names']) == {'Ratio 260%2F280': 'Ratio 260/280'}
    for mod in built.mod.values():
        assert mod.obs.astype(object).equals(obs)
    # two submitted items of one source (an ordinary column): two rows, never merged
    assert obs.loc[['L1', 'L2'], 'Source'].tolist() == ['SRC1', 'SRC1']
    counts = frame(built.mod['gene'])
    assert counts['L1'].sum() != counts['L2'].sum() and not np.array_equal(counts['L1'], counts['L2'])


def test_var_is_gcfdbs_text_as_written(built):
    gene, tx = built.mod['gene'], built.mod['transcript']
    genes = pd.read_csv(FIXTURE / 'genes.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('gene_id')
    txs = pd.read_csv(FIXTURE / 'transcripts.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('transcript_id')
    assert gene.var.astype(object).to_dict('index') == genes.loc[gene.var_names].to_dict('index')
    assert tx.var.astype(object).to_dict('index') == txs.loc[tx.var_names].to_dict('index')
    assert tx.var.loc['SYNT0001.1', 'transcript_support_level'] == 'NA' and tx.var.loc['SYNT0002.1', 'transcript_support_level'] == ''
    assert gene.var.loc['SYNG0002', 'gene_name'] == '' and gene.var.loc['SYNG0001', 'gc_content'] == genes.loc['SYNG0001', 'gc_content']


def same_by_id(a, b, gene_rtol=0):
    """The same object by ID; a gene's sums may differ in the last bits when R summed its transcripts in another order."""
    for name in ('gene', 'transcript'):
        x, y = a.mod[name], b.mod[name]
        assert sorted(x.var_names) == sorted(y.var_names) and sorted(x.obs_names) == sorted(y.obs_names)
        y = y[list(x.obs_names), list(x.var_names)]
        for layer in (None, 'abundance', 'length'):
            np.testing.assert_allclose(frame(x, layer).to_numpy(), frame(y, layer).to_numpy(), rtol=gene_rtol if name == 'gene' else 0, atol=0)
        assert x.var.astype(object).equals(y.var.astype(object)) and x.obs.astype(object).equals(y.obs.astype(object))


def test_libraries_and_targets_in_another_order_give_the_same_object_by_id(built, tmp_path):
    # libraries in another order: obs follow it
    out = tmp_path / 'sorted'
    assert supply(out, LIBRARIES).returncode == 0
    result = write(out, tmp_path / 'sorted.h5mu', samples=LIBRARIES)
    assert result.returncode == 0, result.stderr
    other = mudata.read_h5mu(tmp_path / 'sorted.h5mu')
    assert list(other.obs_names) == LIBRARIES
    same_by_id(built, other)
    # targets in another order in every quant.sf, and the reference tables' rows shuffled: transcripts follow Salmon's
    # order, genes stay in code-point order, values equal by ID
    rng = np.random.default_rng(1)
    order = None
    for lib in LIBRARIES:
        table = pd.read_csv(FIXTURE / 'salmon' / lib / 'quant.sf', sep='\t', dtype=str, keep_default_na=False)
        order = rng.permutation(len(table)) if order is None else order
        (tmp_path / 'perm' / lib).mkdir(parents=True)
        table.iloc[order].to_csv(tmp_path / 'perm' / lib / 'quant.sf', sep='\t', index=False)
    for name in ('transcripts.tsv', 'genes.tsv'):
        table = pd.read_csv(FIXTURE / name, sep='\t', dtype=str, keep_default_na=False)
        table.sample(frac=1, random_state=2).to_csv(tmp_path / name, sep='\t', index=False)
    result = supply(tmp_path / 'perm-inputs', base=tmp_path / 'perm', txinfo=tmp_path / 'transcripts.tsv')
    assert result.returncode == 0, result.stderr
    result = write(tmp_path / 'perm-inputs', tmp_path / 'perm.h5mu', txinfo=tmp_path / 'transcripts.tsv', geneinfo=tmp_path / 'genes.tsv')
    assert result.returncode == 0, result.stderr
    permuted = mudata.read_h5mu(tmp_path / 'perm.h5mu')
    tx_names = pd.read_csv(tmp_path / 'perm/L1/quant.sf', sep='\t')['Name'].tolist()
    assert list(permuted.mod['transcript'].var_names) == tx_names != list(built.mod['transcript'].var_names)
    assert list(permuted.mod['gene'].var_names) == list(built.mod['gene'].var_names)
    same_by_id(built, permuted, gene_rtol=1e-15)


def test_the_supplier_stops_on_misaligned_libraries_and_unmapped_targets(tmp_path):
    for lib in LIBRARIES:  # one library's targets in another order
        table = pd.read_csv(FIXTURE / 'salmon' / lib / 'quant.sf', sep='\t', dtype=str, keep_default_na=False)
        (tmp_path / 'mixed' / lib).mkdir(parents=True)
        (table.iloc[::-1] if lib == 'L4' else table).to_csv(tmp_path / 'mixed' / lib / 'quant.sf', sep='\t', index=False)
    result = supply(tmp_path / 'out1', base=tmp_path / 'mixed')
    assert result.returncode != 0 and 'a library whose targets differ' in result.stderr
    assert not (tmp_path / 'out1' / 'tx_counts.tsv.gz').exists()
    lines = (FIXTURE / 'transcripts.tsv').read_text().splitlines(True)
    (tmp_path / 'short.tsv').write_text(''.join(line for line in lines if not line.startswith('SYNT0010.1\t')))
    result = supply(tmp_path / 'out2', txinfo=tmp_path / 'short.tsv')
    assert result.returncode != 0 and '1 quantified targets have no gene in' in result.stderr and 'SYNT0010.1' in result.stderr
    (tmp_path / 'twice.tsv').write_text(''.join(lines + lines[1:2]))
    result = supply(tmp_path / 'out3', txinfo=tmp_path / 'twice.tsv')
    assert result.returncode != 0 and 'transcripts listed twice: SYNT0001.1' in result.stderr
    # the folders must be the workflow's samples in its order (tables from an earlier order are never reused)
    result = supply(tmp_path / 'out4', samples=LIBRARIES)
    assert result.returncode != 0 and "the quantification folders must be the workflow's samples in its order" in result.stderr


def test_any_sample_name_and_sheet_column_name_is_carried(tmp_path):
    """A library named like the tables' ID columns, and a sheet column named like anndata's reserved `_index`."""
    names = {'L1': 'gene_id', 'L2': 'transcript_id'}
    for lib, name in names.items():
        (tmp_path / 'q' / name).mkdir(parents=True)
        (tmp_path / 'q' / name / 'quant.sf').write_bytes((FIXTURE / 'salmon' / lib / 'quant.sf').read_bytes())
    samples = list(names.values())
    assert supply(tmp_path / 'inputs', samples, base=tmp_path / 'q').returncode == 0
    sheet = 'Sample_ID\t_index\tSource\n' + ''.join('{}\tx{}\tSRC1\n'.format(s, i) for i, s in enumerate(samples))
    (tmp_path / 'sheet.tsv').write_text(sheet)
    result = write(tmp_path / 'inputs', tmp_path / 'x.h5mu', samples=samples, sheet=tmp_path / 'sheet.tsv')
    assert result.returncode == 0, result.stderr
    mdata = mudata.read_h5mu(tmp_path / 'x.h5mu')
    assert list(mdata.obs_names) == samples and list(mdata.obs.columns) == ['%5Findex', 'Source']
    assert dict(mdata.uns['obs_column_names']) == {'%5Findex': '_index'} and mdata.obs['%5Findex'].astype(str).tolist() == ['x0', 'x1']
    assert frame(mdata.mod['gene']).columns.tolist() == samples
    # small RNA's writer, whose DE reader undoes only %2F and %25, leaves `_index` to anndata (it stops the write)
    import sample_sheet
    names = pd.DataFrame(columns=['Ratio 260/280', '50%', '_index', 'index'])
    assert sample_sheet.encode_column_names(names.copy()) == {'Ratio 260%2F280': 'Ratio 260/280', '50%25': '50%'}
    assert sample_sheet.encode_column_names(names, escape_index=True) == {'Ratio 260%2F280': 'Ratio 260/280', '50%25': '50%', '%5Findex': '_index'}


def test_the_writer_stops_on_inputs_that_disagree(supplied, tmp_path):
    out = tmp_path / 'x.h5mu'
    cases = [
        (dict(samples=LIBRARIES), "the libraries must be the samples in the workflow's order"),
        (dict(samples=['L3', 'L1', 'L4']), "the libraries must be the samples in the workflow's order"),
    ]
    sheet = (FIXTURE / 'sample_info.tsv').read_text().splitlines(True)
    (tmp_path / 'sheet.tsv').write_text(''.join(line for line in sheet if not line.startswith('L4\t')))
    cases.append((dict(sheet=tmp_path / 'sheet.tsv'), "no row for samples ['L4']"))
    (tmp_path / 'dup.tsv').write_text(''.join(sheet + sheet[1:2]))
    cases.append((dict(sheet=tmp_path / 'dup.tsv'), "duplicate samples ['L2']"))
    genes = (FIXTURE / 'genes.tsv').read_text().splitlines(True)
    (tmp_path / 'genes.tsv').write_text(''.join(line for line in genes if not line.startswith('SYNG0002\t')))
    cases.append((dict(geneinfo=tmp_path / 'genes.tsv'), "no row for 1 gene_id of the quantification: ['SYNG0002']"))
    txs = (FIXTURE / 'transcripts.tsv').read_text().splitlines(True)
    (tmp_path / 'txs.tsv').write_text(''.join(line for line in txs if not line.startswith('SYNT0005.1\t')))
    cases.append((dict(txinfo=tmp_path / 'txs.tsv'), "no row for 1 transcript_id of the quantification: ['SYNT0005.1']"))
    record = (supplied / 'importer.tsv').read_text()
    (tmp_path / 'scaled.tsv').write_text(record.replace('gene_counts_from_abundance\tno', 'gene_counts_from_abundance\tlengthScaledTPM'))
    cases.append((dict(importer=tmp_path / 'scaled.tsv'), "gene_counts_from_abundance must be 'no' (the original counts), got 'lengthScaledTPM'"))
    (tmp_path / 'other.tsv').write_text(record.replace('importer\ttximport', 'importer\tpytximport'))
    cases.append((dict(importer=tmp_path / 'other.tsv'), 'the importer must be tximport, got pytximport'))
    for kwargs, message in cases:
        result = write(supplied, out, **kwargs)
        assert result.returncode != 0 and message in result.stderr, (kwargs, result.stderr)
        assert not out.exists()
    # the gene tables must hold the same genes, and the values must parse
    bad = tmp_path / 'bad'
    bad.mkdir()
    for t in TABLES:
        (bad / (t + '.tsv.gz')).write_bytes((supplied / (t + '.tsv.gz')).read_bytes())
    pd.read_csv(supplied / 'gene_length.tsv.gz', sep='\t', dtype=str).iloc[1:].to_csv(bad / 'gene_length.tsv.gz', sep='\t', index=False)
    result = write(bad, out, importer=supplied / 'importer.tsv')
    assert result.returncode != 0 and 'the gene_ids differ from' in result.stderr


# The validator: each broken object breaks exactly its own rule.

def set_all_obs(mdata, column, values):
    for obs in [mdata.obs] + [mod.obs for mod in mdata.mod.values()]:
        obs[column] = values


def replace_mod(mdata, name, mod):
    mods = {k: (mod if k == name else v) for k, v in mdata.mod.items()}
    other = mudata.MuData(mods)
    other.obs = mdata.obs.copy()
    other.uns.update(copy.deepcopy(dict(mdata.uns)))
    return other


def scale_cell(x, i, j, factor):
    x = x.toarray() if sp.issparse(x) else np.array(x)
    x[i, j] *= factor
    return x


def gene_index(mdata, gene):
    return list(mdata.mod['gene'].var_names).index(gene)


BREAKS = [
    ('modalities', lambda m: mudata.MuData({'transcript': m.mod['transcript'], 'gene': m.mod['gene']}),
     'modalities must be gene, transcript, in that order'),
    ('obs text', lambda m: set_all_obs(m, 'Batch', [10, 11, 7, 10]), "obs['Batch'] must hold the sample sheet as written"),
    ('modality obs', lambda m: m.mod['gene'].obs.__setitem__('Source', ['x'] * 4), 'gene: obs differs from the shared obs'),
    ('var missing', lambda m: m.mod['gene'].var.__setitem__('gene_name', [None] + [''] * 35), 'gene: var has missing values'),
    ('var text', lambda m: m.mod['transcript'].var.__setitem__('length', m.mod['transcript'].var['length'].astype(int)),
     "transcript: var['length'] must hold the reference table as written: text"),
    ('layers', lambda m: m.mod['transcript'].layers.pop('length'), 'transcript: layers must be abundance, length'),
    ('float64', lambda m: setattr(m.mod['gene'], 'X', m.mod['gene'].X.astype(np.float32)), 'gene: X must be float64'),
    ('sparse', lambda m: setattr(m.mod['transcript'], 'X', m.mod['transcript'].X.toarray()), 'transcript: X must be sparse CSR'),
    ('dense', lambda m: m.mod['gene'].layers.__setitem__('length', sp.csr_matrix(m.mod['gene'].layers['length'])), 'gene: length must be dense'),
    ('negative', lambda m: m.mod['gene'].layers.__setitem__('abundance', scale_cell(m.mod['gene'].layers['abundance'], 0, 0, -1)),
     'gene: abundance must be finite and non-negative'),
    ('length positive', lambda m: m.mod['transcript'].layers.__setitem__('length', scale_cell(m.mod['transcript'].layers['length'], 0, 0, 0)),
     'transcript: length must be finite and positive'),
    ('mode per modality', lambda m: m.mod['transcript'].uns.__setitem__('counts_from_abundance', 'scaledTPM'),
     "transcript: uns['counts_from_abundance'] must be 'no'"),
    ('gene order', lambda m: replace_mod(m, 'gene', m.mod['gene'][:, list(m.mod['gene'].var_names[::-1])].copy()),
     'gene: var_names must be in code-point order of gene_id'),
    ('gene_id column', lambda m: m.mod['transcript'].var.drop(columns='gene_id', inplace=True), 'transcript: var lacks gene_id'),
    ('unknown gene', lambda m: m.mod['transcript'].var.__setitem__('gene_id', ['SYNG9999'] + list(m.mod['transcript'].var['gene_id'][1:])),
     "transcript: var['gene_id'] names genes the gene modality lacks: ['SYNG9999']"),
    ('contract', lambda m: m.uns.__setitem__('contract', dict(m.uns['contract'], version='9')), "uns['contract'] must be"),
    ('mode', lambda m: m.uns.__setitem__('counts_from_abundance', 'lengthScaledTPM'), "uns['counts_from_abundance'] must be 'no'"),
    ('reference', lambda m: m.uns.__setitem__('reference', {'organism': 'synthetic'}), "uns['reference'] must have organism, genome_assembly, gene_annotation"),
    ('importer', lambda m: m.uns.__setitem__('importer', {'name': 'tximport', 'version': '1.42.0'}), "uns['importer'] must name tximport with its version and image"),
    ('gene counts', lambda m: setattr(m.mod['gene'], 'X', scale_cell(m.mod['gene'].X, 0, gene_index(m, 'SYNG0004'), 1 + 1e-9)),
     "gene: X must be the sum of its transcripts'"),
    ('gene abundance', lambda m: m.mod['gene'].layers.__setitem__('abundance', scale_cell(m.mod['gene'].layers['abundance'], 1, 0, 1 + 1e-9)),
     "gene: abundance must be the sum of its transcripts'"),
    ('gene length', lambda m: m.mod['gene'].layers.__setitem__('length', scale_cell(m.mod['gene'].layers['length'], ORDER.index('L4'), gene_index(m, 'SYNG0003'), 1.01)),
     "gene: layers['length'] must be its transcripts' abundance-weighted length"),
]


@pytest.mark.parametrize('name,breaks,message', BREAKS, ids=[b[0] for b in BREAKS])
def test_each_validator_rule_fails_alone(built, name, breaks, message):
    mdata = built.copy()
    result = breaks(mdata)
    mdata = result if isinstance(result, mudata.MuData) else mdata
    errors = rnaseq_mudata.check(mdata)
    assert len(errors) == 1 and errors[0].startswith(message), errors


def test_genes_without_transcripts_and_duplicate_names_fail(built):
    mdata = built.copy()
    keep = [t for t, g in zip(mdata.mod['transcript'].var_names, mdata.mod['transcript'].var['gene_id']) if g != 'SYNG0004']
    other = replace_mod(mdata, 'transcript', mdata.mod['transcript'][:, keep].copy())
    assert rnaseq_mudata.check(other) == ["gene: genes without a transcript: ['SYNG0004']"]
    tx = mdata.mod['transcript'].copy()
    tx.var_names = ['SYNT0001.1'] + list(tx.var_names[1:-1]) + ['SYNT0001.1']
    errors = rnaseq_mudata.check(replace_mod(mdata, 'transcript', tx))
    assert errors[0] == 'transcript: var_names must be unique and non-empty'


def test_validate_reads_a_written_file(built, supplied, tmp_path):
    result = subprocess.run([sys.executable, str(SCRIPTS / 'rnaseq_mudata.py'), 'validate', str(supplied.parent / 'salmon.h5mu')],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    mdata = built.copy()
    mdata.uns['counts_from_abundance'] = 'scaledTPM'
    mdata.write(tmp_path / 'broken.h5mu')
    result = subprocess.run([sys.executable, str(SCRIPTS / 'rnaseq_mudata.py'), 'validate', str(tmp_path / 'broken.h5mu')],
                            capture_output=True, text=True)
    assert result.returncode != 0 and "breaks the contract: uns['counts_from_abundance'] must be 'no'" in result.stderr


def test_a_project_ref_dir_records_no_release_or_path(supplied, tmp_path):
    result = write(supplied, tmp_path / 'ref.h5mu', assembly='', annotation='ref_dir')
    assert result.returncode == 0, result.stderr
    assert dict(mudata.read_h5mu(tmp_path / 'ref.h5mu').uns['reference']) == {'organism': 'synthetic', 'genome_assembly': '', 'gene_annotation': 'ref_dir'}
