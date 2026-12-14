#!/usr/bin/env python
"""The bulk RNA-seq MuData object of a quantification (`quant/salmon/salmon.h5mu`, #605; rnaseq/docs/anndata-contract.md):
modalities `gene` and `transcript` over one sample table, each with Salmon's estimated counts in X and TPM and effective
length as layers. The transcripts' values are every sample's `quant.sf` as read; the genes' are computed here by
tximport's published method (summarizeToGene, countsFromAbundance 'no'): to_genes().

    rnaseq_mudata.py build --quant S1/quant.sf S2/quant.sf [...] --route salmon --samples S1 S2 [...] \\
        --sample-info sample_info.tsv --transcript-info transcripts.tsv --gene-info genes.tsv \\
        --organism homo_sapiens --genome-assembly GRCh38 --gene-annotation 'Ensembl 116' --output salmon.h5mu
    rnaseq_mudata.py validate salmon.h5mu
    rnaseq_mudata.py export salmon.h5mu --outdir export

`build` validates the object (check()) before it writes it; `validate` checks a written file; `export` writes the
delivered tables (EXPORTS and the two var tables).
Needs anndata, mudata, numpy, pandas and scipy (the `scanpy` image).
"""
import argparse
import math
import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'common', 'scripts'))
import sample_sheet  # noqa: E402

CONTRACT_VERSION = '0'  # 0: the draft (#605)
CONTRACT = {'name': 'rnaseq MuData', 'version': CONTRACT_VERSION, 'document': 'rnaseq/docs/anndata-contract.md'}
# the matrices (X or a layer) and the quant.sf column each is read from
QUANT = (('X', 'NumReads'), ('abundance', 'TPM'), ('length', 'EffectiveLength'))
REFERENCE_KEYS = ('organism', 'genome_assembly', 'gene_annotation')
# export's value tables: file stem, modality, layer (None: X); features as rows, samples as columns, as tximport2csv.R wrote them
EXPORTS = (('gene_counts', 'gene', None), ('gene_tpm', 'gene', 'abundance'), ('gene_lengths', 'gene', 'length'),
           ('transcript_counts', 'transcript', None), ('transcript_tpm', 'transcript', 'abundance'))
INFO = (('gene_info', 'gene', 'gene_id'), ('transcript_info', 'transcript', 'transcript_id'))
# validate: the gene modality agrees with the transcripts it sums to this relative tolerance (any order of summing)
RELATIVE = 1e-12


class ContractError(ValueError):
    pass


def fail(message):
    sys.exit('rnaseq_mudata.py: ' + message)


def read_quant(paths, samples):
    """(targets, {matrix: obs × targets float64}) of every sample's quant.sf (QUANT), in `samples`' order. A sample is
    named by its quantification folder: the folders must be `samples`, in order, and every file's targets the first's.
    Values are converted correctly rounded (round_trip), so the transcripts' values are Salmon's text as written."""
    folders = [os.path.basename(os.path.dirname(os.path.abspath(p))) for p in paths]
    if folders != list(samples):
        fail("the quantification folders must be the workflow's samples in its order {}, got {}".format(list(samples), folders))
    targets, values = None, {key: [] for key, _ in QUANT}
    for path in paths:
        table = pd.read_csv(path, sep='\t', usecols=['Name'] + [column for _, column in QUANT], dtype={'Name': str}, float_precision='round_trip')
        if targets is None:
            targets = pd.Index(table['Name'])
        elif not targets.equals(pd.Index(table['Name'])):
            fail("{}: the targets differ from {}'s (Salmon's target order must be the same in every sample)".format(path, paths[0]))
        for key, column in QUANT:
            values[key].append(table[column].to_numpy(np.float64))
    return targets, {key: np.vstack(v) for key, v in values.items()}


def r_mean(x, group, n):
    """R's mean of `x` within each of `n` groups, as tapply(x, group, mean) gives it: a long double sum, divided, then
    corrected by a second pass (mean.default for doubles); NaN for an empty group."""
    x, count = x.astype(np.longdouble), np.bincount(group, minlength=n)
    s, t = np.zeros(n, np.longdouble), np.zeros(n, np.longdouble)
    np.add.at(s, group, x)
    with np.errstate(invalid='ignore'):
        s /= count
        np.add.at(t, group, x - s[group])
        return (s + t / count).astype(np.float64)


def to_genes(gene_of, tx):
    """(gene IDs in code-point order, {matrix: obs × genes}) of the transcript matrices `tx` (QUANT's keys), by tximport's
    summarizeToGene: X and abundance are the sums of the gene's transcripts, added in target order as R's rowsum adds;
    length is the abundance-weighted mean of their effective lengths. Where a gene's abundance is 0 in a sample, its
    length is the geometric mean of its lengths in the other samples; where it is 0 in every sample, the mean over the
    gene's transcripts of their mean effective length over the samples. The arithmetic follows R's (rowsum's order,
    r_mean, libm): counts and abundance equal tximport's exactly, and the lengths to rounding (bit for bit in the
    development runs)."""
    genes = sorted(set(gene_of))
    g = pd.Index(genes).get_indexer(gene_of)

    def rowsum(m):
        out = np.zeros((m.shape[0], len(genes)))
        np.add.at(out, (slice(None), g), m)
        return out

    counts, abundance = rowsum(tx['X']), rowsum(tx['abundance'])
    missing = abundance == 0
    with np.errstate(invalid='ignore'):
        length = rowsum(tx['abundance'] * tx['length']) / abundance
    # R's rowMeans: a long double sum over the samples
    tx_mean = np.zeros(tx['length'].shape[1], np.longdouble)
    for row in tx['length']:
        tx_mean += row
    average = r_mean((tx_mean / len(tx['length'])).astype(np.float64), g, len(genes))
    cell = np.nonzero((~missing & missing.any(axis=0)).T)  # (gene, sample) of the measured cells of a gene with imputed ones
    log = np.array([math.log(v) for v in length.T[cell]])  # libm's log and exp, as R's: numpy's own can differ in the last bit
    geometric = np.array([math.exp(v) for v in r_mean(log, cell[0], len(genes))])
    length = np.where(missing, np.where(missing.all(axis=0), average, geometric), length)
    return genes, {'X': counts, 'abundance': abundance, 'length': length}


def read_info(path, id_column, ids):
    """gcfdb's table rows of `ids`, in that order, every value its text as written; the ID column becomes the index."""
    table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False).set_index(id_column)
    table.index.name = None
    missing = [i for i in ids if i not in table.index]
    if missing:
        fail('{}: no row for {} {} of the quantification: {}'.format(path, len(missing), id_column, missing[:10]))
    return table.loc[list(ids)]


def build(quant, route, samples, sample_info, transcript_info, gene_info, reference):
    """The object of quantifier `route` from every sample's `quant` file (paths, in `samples`' order, the workflow's), with
    `reference` = (organism, genome assembly, gene annotation)."""
    import anndata as ad
    import mudata

    targets, tx = read_quant(quant, samples)
    tx_var = read_info(transcript_info, 'transcript_id', targets)
    no_gene = [t for t, gene in zip(targets, tx_var['gene_id']) if gene == '']
    if no_gene:
        fail('{}: {} quantified targets have no gene: {}'.format(transcript_info, len(no_gene), no_gene[:10]))
    genes, gene = to_genes(tx_var['gene_id'].tolist(), tx)
    try:
        obs = sample_sheet.read_sample_sheet(sample_info, samples)
    except sample_sheet.SampleSheetError as error:
        fail(str(error))
    names = sample_sheet.encode_column_names(obs)
    mods = {'gene': ad.AnnData(X=gene['X'], obs=obs.copy(), var=read_info(gene_info, 'gene_id', genes),
                               layers={'abundance': gene['abundance'], 'length': gene['length']}),
            'transcript': ad.AnnData(X=tx['X'], obs=obs.copy(), var=tx_var, layers={'abundance': tx['abundance'], 'length': tx['length']})}
    mdata = mudata.MuData(mods)
    mdata.obs = obs.copy()
    mdata.uns['contract'] = dict(CONTRACT)
    mdata.uns['route'] = route
    mdata.uns['counts_from_abundance'] = 'no'
    mdata.uns['reference'] = dict(zip(REFERENCE_KEYS, reference))
    if names:
        mdata.uns['obs_column_names'] = names
    return mdata


def check(mdata):
    """The contract's rules that `mdata` breaks, as messages (empty: valid)."""
    errors = []
    contract = {k: str(v) for k, v in dict(mdata.uns.get('contract', {})).items()}
    if (contract.get('name'), contract.get('version')) != (CONTRACT['name'], CONTRACT_VERSION):
        errors.append("uns['contract'] must be {} version {}, got {}".format(CONTRACT['name'], CONTRACT_VERSION, contract))
    for name, mod in mdata.mod.items():
        if not pd.Index(mod.obs_names).equals(pd.Index(mdata.obs_names)):
            errors.append('{}: obs_names differ from the shared obs'.format(name))
    gene, tx = mdata.mod['gene'], mdata.mod['transcript']
    gene_of = tx.var['gene_id'].astype(str)
    unknown = sorted(set(gene_of) - set(gene.var_names))
    if unknown:
        errors.append("transcript: var['gene_id'] names genes the gene modality lacks: {}".format(unknown[:10]))
    if errors:
        return errors
    # The gene modality is the transcripts summed to their genes (summarizeToGene)
    g = pd.Index(gene.var_names).get_indexer(gene_of)
    member = sp.csr_matrix((np.ones(len(g)), (np.arange(len(g)), g)), shape=(len(g), gene.n_vars))
    for key, a, b in (('X', gene.X, tx.X @ member), ('abundance', gene.layers['abundance'], tx.layers['abundance'] @ member)):
        if not np.all(np.abs(a - b) <= RELATIVE * np.maximum(np.abs(a), np.abs(b))):
            errors.append("gene: {} must be the sum of its transcripts'".format(key))
    return errors


def validate(mdata):
    errors = check(mdata)
    if errors:
        raise ContractError('; '.join(errors))


def export(mdata, outdir):
    """The delivered tables: EXPORTS at 15 significant digits (write.table's), and each modality's var as written, its ID
    column first (INFO)."""
    os.makedirs(outdir, exist_ok=True)
    for stem, name, layer in EXPORTS:
        mod = mdata.mod[name]
        values = (mod.X if layer is None else mod.layers[layer]).T
        pd.DataFrame(values, index=mod.var_names, columns=mod.obs_names).to_csv(os.path.join(outdir, stem + '.tsv'), sep='\t', float_format='%.15g')
    for stem, name, id_column in INFO:
        mdata.mod[name].var.to_csv(os.path.join(outdir, stem + '.tsv'), sep='\t', index_label=id_column)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    b = sub.add_parser('build')
    b.add_argument('--quant', nargs='+', required=True, help="every sample's quant.sf, in its quantification folder (the Sample_ID), in --samples' order")
    b.add_argument('--route', required=True, help="the quantifier, quant.method: salmon or salmon2")
    b.add_argument('--samples', nargs='+', required=True, help="the workflow's samples, in its order")
    b.add_argument('--sample-info', required=True, help='the sample sheet, sample_info.tsv')
    b.add_argument('--transcript-info', required=True, help="gcfdb's transcripts.tsv")
    b.add_argument('--gene-info', required=True, help="gcfdb's genes.tsv")
    b.add_argument('--organism', required=True)
    b.add_argument('--genome-assembly', required=True, help="the reference's assembly; '' with a project ref_dir")
    b.add_argument('--gene-annotation', required=True, help="e.g. 'Ensembl 116'; 'ref_dir' with a project ref_dir")
    b.add_argument('--output', required=True)
    sub.add_parser('validate').add_argument('h5mu')
    e = sub.add_parser('export')
    e.add_argument('h5mu')
    e.add_argument('--outdir', required=True)
    args = parser.parse_args(argv)
    import mudata
    if args.command == 'build':
        mdata = build(args.quant, args.route, args.samples, args.sample_info, args.transcript_info, args.gene_info,
                      (args.organism, args.genome_assembly, args.gene_annotation))
        try:
            validate(mdata)
        except ContractError as error:
            fail('the object breaks the contract: {}'.format(error))
        mdata.write(args.output)
    elif args.command == 'export':
        export(mudata.read_h5mu(args.h5mu), args.outdir)
    else:
        try:
            validate(mudata.read_h5mu(args.h5mu))
        except ContractError as error:
            fail('{} breaks the contract: {}'.format(args.h5mu, error))


if __name__ == '__main__':
    main()
