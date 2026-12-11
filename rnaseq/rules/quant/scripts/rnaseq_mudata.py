#!/usr/bin/env python
"""The bulk RNA-seq MuData object of a quantification (`quant/salmon/salmon.h5mu`, #605; rnaseq/docs/anndata-contract.md):
modalities `gene` and `transcript` over one sample table, each with Salmon's estimated counts in X and TPM and effective
length as layers, as tximport gives them (countsFromAbundance 'no'). It packages the six tables of
rnaseq_object_inputs.R with gcfdb's transcript and gene tables and the sample sheet; it computes no values.

    rnaseq_mudata.py build --tables tx_counts.tsv.gz tx_abundance.tsv.gz tx_length.tsv.gz gene_counts.tsv.gz \\
        gene_abundance.tsv.gz gene_length.tsv.gz --importer-image gcfntnu/tximport:1.42.0-1 --route salmon --samples S1 S2 [...] \\
        --sample-info sample_info.tsv --transcript-info transcripts.tsv --gene-info genes.tsv \\
        --organism homo_sapiens --genome-assembly GRCh38 --gene-annotation 'Ensembl 116' --output salmon.h5mu
    rnaseq_mudata.py validate salmon.h5mu
    rnaseq_mudata.py export salmon.h5mu --outdir export

`build` validates the object (check()) before it writes it; `validate` checks a written file; `export` writes the
delivered tables (EXPORTS and the two var tables).
Needs anndata, mudata, numpy, pandas and scipy (the `scanpy` image).
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'common', 'scripts'))
import sample_sheet  # noqa: E402

CONTRACT_VERSION = '0'  # 0: the draft (#605)
CONTRACT = {'name': 'rnaseq MuData', 'version': CONTRACT_VERSION, 'document': 'rnaseq/docs/anndata-contract.md'}
TABLES = ('tx_counts', 'tx_abundance', 'tx_length', 'gene_counts', 'gene_abundance', 'gene_length')
REFERENCE_KEYS = ('organism', 'genome_assembly', 'gene_annotation')
# export's value tables: file stem, modality, layer (None: X); features as rows, samples as columns, as tximport2csv.R wrote them
EXPORTS = (('gene_counts', 'gene', None), ('gene_tpm', 'gene', 'abundance'), ('gene_lengths', 'gene', 'length'),
           ('transcript_counts', 'transcript', None), ('transcript_tpm', 'transcript', 'abundance'))
INFO = (('gene_info', 'gene', 'gene_id'), ('transcript_info', 'transcript', 'transcript_id'))
# The gene modality agrees with the transcripts it sums to this relative tolerance (the sums' order differs from R's)
RELATIVE = 1e-12


class ContractError(ValueError):
    pass


def fail(message):
    sys.exit('rnaseq_mudata.py: ' + message)


def read_values(path, samples):
    """(feature IDs, obs × features float64) of one of the supplier's tables; its libraries must be `samples`, in order.
    The values are read as text and converted by Python, which rounds the 17 digits written correctly."""
    frame = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, index_col=0)
    if list(frame.columns) != list(samples):
        fail('{}: the libraries must be the samples in the workflow\'s order {}, got {}'.format(path, list(samples), list(frame.columns)))
    return frame.index, np.ascontiguousarray(frame.to_numpy(dtype=np.float64).T)


def read_info(path, id_column, ids):
    """gcfdb's table rows of `ids`, in that order, every value its text as written; the ID column becomes the index."""
    table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False).set_index(id_column)
    table.index.name = None
    missing = [i for i in ids if i not in table.index]
    if missing:
        fail('{}: no row for {} {} of the quantification: {}'.format(path, len(missing), id_column, missing[:10]))
    return table.loc[list(ids)]


def build(tables, importer_image, route, samples, sample_info, transcript_info, gene_info, reference):
    """The object of quantifier `route` from the supplier's six `tables` (paths, in TABLES' order), for `samples` in the
    workflow's order, with `reference` = (organism, genome assembly, gene annotation)."""
    import anndata as ad
    import mudata

    values = {}
    for name, path in zip(TABLES, tables):
        ids, values[name] = read_values(path, samples)
        level = name.split('_')[0]
        if level in values and not ids.equals(values[level]):
            fail('{}: the features differ from {}_counts'.format(path, level))
        values[level] = ids
    try:
        obs = sample_sheet.read_sample_sheet(sample_info, samples)
    except sample_sheet.SampleSheetError as error:
        fail(str(error))
    names = sample_sheet.encode_column_names(obs)
    mods = {'gene': ad.AnnData(X=values['gene_counts'], obs=obs.copy(), var=read_info(gene_info, 'gene_id', values['gene']),
                               layers={'abundance': values['gene_abundance'], 'length': values['gene_length']}),
            'transcript': ad.AnnData(X=sp.csr_matrix(values['tx_counts']), obs=obs.copy(),
                                     var=read_info(transcript_info, 'transcript_id', values['tx']),
                                     layers={'abundance': sp.csr_matrix(values['tx_abundance']), 'length': values['tx_length']})}
    mdata = mudata.MuData(mods)
    mdata.obs = obs.copy()
    mdata.uns['contract'] = dict(CONTRACT)
    mdata.uns['route'] = route
    mdata.uns['importer'] = {'name': 'tximport', 'image': importer_image}
    mdata.uns['counts_from_abundance'] = 'no'
    mdata.uns['reference'] = dict(zip(REFERENCE_KEYS, reference))
    if names:
        mdata.uns['obs_column_names'] = names
    return mdata


def _dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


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
    for key, gx, txx in (('X', gene.X, tx.X), ('abundance', gene.layers['abundance'], tx.layers['abundance'])):
        a, b = _dense(gx), _dense(txx @ member)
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
        values = _dense(mod.X if layer is None else mod.layers[layer]).T
        pd.DataFrame(values, index=mod.var_names, columns=mod.obs_names).to_csv(os.path.join(outdir, stem + '.tsv'), sep='\t', float_format='%.15g')
    for stem, name, id_column in INFO:
        mdata.mod[name].var.to_csv(os.path.join(outdir, stem + '.tsv'), sep='\t', index_label=id_column)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    b = sub.add_parser('build')
    b.add_argument('--tables', nargs=6, required=True, help="rnaseq_object_inputs.R's tables: " + ', '.join(TABLES))
    b.add_argument('--importer-image', required=True, help='the image tximport ran in')
    b.add_argument('--route', required=True, help="the quantifier, quant.method: salmon or salmon2")
    b.add_argument('--samples', nargs='+', required=True, help="the workflow's samples, in its order (the tables' columns)")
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
        mdata = build(args.tables, args.importer_image, args.route, args.samples, args.sample_info, args.transcript_info, args.gene_info,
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
