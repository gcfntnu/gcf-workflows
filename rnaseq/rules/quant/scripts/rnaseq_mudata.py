#!/usr/bin/env python
"""The bulk RNA-seq MuData object of a quantification (`quant/salmon/salmon.h5mu`, #605; rnaseq/docs/anndata-contract.md):
modalities `gene` and `transcript` over one sample table, each with Salmon's estimated counts in X and TPM and effective
length as layers, as tximport gives them (`counts_from_abundance` 'no'). It is built from the six tables of
rnaseq_object_inputs.R, gcfdb's transcript and gene tables and the sample sheet, and holds what downstream analysis
needs: counts, the sample design and the features' annotation. Library totals are sums of `mod['gene'].X`, taken at
analysis time. The Gibbs draws are not in the object (the tximport RDS holds them).

    rnaseq_mudata.py build --tx-counts tx_counts.tsv.gz --tx-abundance tx_abundance.tsv.gz --tx-length tx_length.tsv.gz \\
        --gene-counts gene_counts.tsv.gz --gene-abundance gene_abundance.tsv.gz --gene-length gene_length.tsv.gz \\
        --importer importer.tsv --importer-image gcfntnu/tximport:1.42.0-1 --samples S1 S2 [...] \\
        --sample-info sample_info.tsv --transcript-info transcripts.tsv --gene-info genes.tsv \\
        --organism homo_sapiens --genome-assembly GRCh38 --gene-annotation 'Ensembl 116' --output salmon.h5mu
    rnaseq_mudata.py validate salmon.h5mu

`build` validates the object (check()) before it writes it and stops on any failed rule; `validate` checks a written
file. Needs anndata, mudata, numpy, pandas and scipy (the `scanpy` image).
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
MODALITIES = ('gene', 'transcript')
LAYERS = ('abundance', 'length')
# What X and each layer hold (uns['values']), for a reader without the contract at hand
VALUES = {'X': "estimated counts (Salmon's NumReads; fractional, never rounded)", 'abundance': 'TPM',
          'length': 'effective length in bases (gene: abundance-weighted mean of its transcripts; imputed where the gene\'s abundance is 0)'}
COUNTS_FROM_ABUNDANCE = 'no'
IMPORTER = 'tximport'
REFERENCE_KEYS = ('organism', 'genome_assembly', 'gene_annotation')
IMPORTER_FIELDS = ('importer', 'importer_version', 'counts_from_abundance', 'gene_counts_from_abundance')
# The gene modality agrees with the transcripts it sums to this relative tolerance (the sums' order differs from R's)
RELATIVE = 1e-12


class ContractError(ValueError):
    pass


def fail(message):
    sys.exit('rnaseq_mudata.py: ' + message)


# Building

def read_values(path, id_column, samples):
    """(feature IDs, obs × features float64) of one of the supplier's tables, its IDs as written, its values parsed
    exactly (Python's correctly rounded conversion of the 17 digits written); the columns must be `samples`, in order."""
    frame = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, header=None)  # read as written: no renaming
    frame = frame.iloc[1:].set_axis(frame.iloc[0].tolist(), axis=1)
    if list(frame.columns[:1]) != [id_column]:
        fail('{}: the first column must be {}, got {}'.format(path, id_column, list(frame.columns[:1])))
    if list(frame.columns[1:]) != list(samples):
        fail('{}: the libraries must be the samples in the workflow\'s order {}, got {}'.format(path, list(samples), list(frame.columns[1:])))
    ids = pd.Index(frame.iloc[:, 0])
    if ids.has_duplicates or (ids == '').any():
        fail('{}: {} must be unique and non-empty'.format(path, id_column))
    try:
        values = np.array(frame.iloc[:, 1:].to_numpy(), dtype=np.float64).T
    except ValueError as error:
        fail('{}: {}'.format(path, error))
    if not np.isfinite(values).all():
        fail('{}: values must be finite'.format(path))
    return ids, np.ascontiguousarray(values)


def read_importer(path):
    with open(path) as fh:
        rows = [line.rstrip('\n').split('\t') for line in fh if line.strip()]
    record = dict(rows[1:]) if rows and rows[0] == ['field', 'value'] else {}
    missing = [k for k in IMPORTER_FIELDS if not record.get(k)]
    if missing:
        fail('{}: no {}'.format(path, ', '.join(missing)))
    if record['importer'] != IMPORTER:
        fail('{}: the importer must be {}, got {}'.format(path, IMPORTER, record['importer']))
    for key in ('counts_from_abundance', 'gene_counts_from_abundance'):
        if record[key] != COUNTS_FROM_ABUNDANCE:
            fail("{}: {} must be '{}' (the original counts), got '{}'".format(path, key, COUNTS_FROM_ABUNDANCE, record[key]))
    return record


def read_info(path, id_column, ids):
    """gcfdb's table rows of `ids`, in that order, every value its text as written; the ID column becomes the index."""
    table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    if id_column not in table.columns:
        fail('{}: no {} column'.format(path, id_column))
    table = table.set_index(id_column)
    table.index.name = None
    if table.index.has_duplicates:
        fail('{}: {} listed twice: {}'.format(path, id_column, sorted(set(table.index[table.index.duplicated()]))[:10]))
    missing = [i for i in ids if i not in table.index]
    if missing:
        fail('{}: no row for {} {} of the quantification: {}'.format(path, len(missing), id_column, missing[:10]))
    return table.loc[list(ids)]


def build(tables, importer, importer_image, samples, sample_info, transcript_info, gene_info, reference):
    """The object from the supplier's `tables` ({'tx_counts': path, ...}) and `importer` record, for `samples` in the
    workflow's order (the supplier's columns), with `reference` = (organism, genome assembly, gene annotation)."""
    import anndata as ad
    import mudata

    samples = [str(s) for s in samples]
    if not samples or len(set(samples)) != len(samples):
        fail('the samples must be unique and at least one: {}'.format(samples))
    record = read_importer(importer)
    values = {}
    for level, id_column in (('tx', 'transcript_id'), ('gene', 'gene_id')):
        names = None
        for kind in ('counts', 'abundance', 'length'):
            ids, x = read_values(tables['{}_{}'.format(level, kind)], id_column, samples)
            if names is not None and not ids.equals(names):
                fail('{}: the {}s differ from {}'.format(tables['{}_{}'.format(level, kind)], id_column, tables['{}_counts'.format(level)]))
            names, values[level, kind] = ids, x
        values[level, 'ids'] = names
    tvar = read_info(transcript_info, 'transcript_id', values['tx', 'ids'])
    if 'gene_id' not in tvar.columns:
        fail('{}: no gene_id column'.format(transcript_info))
    gvar = read_info(gene_info, 'gene_id', values['gene', 'ids'])
    try:
        obs = sample_sheet.read_sample_sheet(sample_info, samples)
    except sample_sheet.SampleSheetError as error:
        fail(str(error))
    names = sample_sheet.encode_column_names(obs, escape_index=True)
    tx_layers = {'abundance': sp.csr_matrix(values['tx', 'abundance']), 'length': values['tx', 'length']}
    gene_layers = {'abundance': values['gene', 'abundance'], 'length': values['gene', 'length']}
    mods = {'gene': ad.AnnData(X=values['gene', 'counts'], obs=obs.copy(), var=gvar, layers=gene_layers),
            'transcript': ad.AnnData(X=sp.csr_matrix(values['tx', 'counts']), obs=obs.copy(), var=tvar, layers=tx_layers)}
    for mod in mods.values():
        mod.uns['counts_from_abundance'] = COUNTS_FROM_ABUNDANCE
    mdata = mudata.MuData(mods)
    mdata.obs = obs.copy()
    mdata.uns['contract'] = dict(CONTRACT)
    mdata.uns['route'] = 'salmon'
    mdata.uns['importer'] = {'name': IMPORTER, 'version': record['importer_version'], 'image': importer_image}
    mdata.uns['counts_from_abundance'] = COUNTS_FROM_ABUNDANCE
    mdata.uns['values'] = dict(VALUES)
    mdata.uns['reference'] = dict(zip(REFERENCE_KEYS, reference))
    if names:
        mdata.uns['obs_column_names'] = names
    return mdata


# Validation

def _dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def close(a, b):
    """a equals b to RELATIVE (elementwise, of the larger magnitude); exact zeros must agree."""
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= RELATIVE * np.maximum(np.abs(a), np.abs(b))))


def gene_length(abundance, length, gene_of, genes):
    """tximport's summarizeToGene length (1.42.0, as 1.18.0): the abundance-weighted mean of the transcripts' effective
    lengths; where the gene's abundance is 0 (NaN in R), its geometric mean over the samples where it is not, or, when
    it is 0 in every sample, the mean over its transcripts of their mean length over the samples (replaceMissingLength)."""
    g = pd.Index(genes).get_indexer(gene_of)
    member = sp.csr_matrix((np.ones(len(g)), (np.arange(len(g)), g)), shape=(len(g), len(genes)))
    total = _dense(member.T @ _dense(abundance).T).T
    weighted = _dense(member.T @ (_dense(abundance) * length).T).T
    with np.errstate(invalid='ignore', divide='ignore'):
        result = weighted / total
    missing = total == 0
    mean_tx = length.mean(axis=0)
    mean_gene = np.asarray(member.T @ mean_tx).ravel() / np.asarray(member.sum(axis=0)).ravel()
    for j in np.flatnonzero(missing.any(axis=0)):
        rows = missing[:, j]
        result[rows, j] = mean_gene[j] if rows.all() else np.exp(np.mean(np.log(result[~rows, j])))
    return result


def check(mdata):
    """The contract's rules that `mdata` breaks, as messages (empty: valid)."""
    if tuple(mdata.mod) != MODALITIES:
        return ['modalities must be {}, in that order; got {}'.format(', '.join(MODALITIES), list(mdata.mod))]
    errors = []
    obs_names = pd.Index(mdata.obs_names)
    if obs_names.has_duplicates or any(not str(n) for n in obs_names):
        errors.append('obs_names must be unique and non-empty')
    errors += sample_sheet.text_errors(mdata.obs)
    for name, mod in mdata.mod.items():
        if not pd.Index(mod.obs_names).equals(obs_names):
            errors.append('{}: obs_names differ from the shared obs'.format(name))
        elif not mod.obs.astype(object).equals(mdata.obs.astype(object)):
            errors.append('{}: obs differs from the shared obs'.format(name))
        if pd.Index(mod.var_names).has_duplicates or any(not str(v) for v in mod.var_names):
            errors.append('{}: var_names must be unique and non-empty'.format(name))
        if mod.var.isna().any().any():
            errors.append('{}: var has missing values; a gap is an empty string'.format(name))
        else:
            errors += ['{}: var[{!r}] must hold the reference table as written: text'.format(name, column) for column in mod.var.columns
                       if not all(isinstance(v, str) for v in mod.var[column].astype(object))]
        layers = sorted(k for k in mod.layers.keys() if k is not None)  # anndata 0.13 lists X as the layer None
        if layers != sorted(LAYERS):
            errors.append('{}: layers must be {}, got {}'.format(name, ', '.join(LAYERS), layers))
            continue
        for key, x in [('X', mod.X)] + [(k, mod.layers[k]) for k in LAYERS]:
            sparse = name == 'transcript' and key != 'length'
            if x is None or x.dtype != np.float64:
                errors.append('{}: {} must be float64'.format(name, key))
                continue
            if sparse != sp.issparse(x) or (sparse and x.format != 'csr'):
                errors.append('{}: {} must be {}'.format(name, key, 'sparse CSR' if sparse else 'dense'))
                continue
            values = x.data if sp.issparse(x) else np.asarray(x)
            if not np.isfinite(values).all() or (values < 0).any() or (key == 'length' and (values <= 0).any()):
                errors.append('{}: {} must be finite and {}'.format(name, key, 'positive' if key == 'length' else 'non-negative'))
        if mod.uns.get('counts_from_abundance') != COUNTS_FROM_ABUNDANCE:
            errors.append("{}: uns['counts_from_abundance'] must be '{}'".format(name, COUNTS_FROM_ABUNDANCE))
    gene, tx = mdata.mod['gene'], mdata.mod['transcript']
    genes = [str(g) for g in gene.var_names]
    if genes != sorted(genes):
        errors.append('gene: var_names must be in code-point order of gene_id')
    if 'gene_id' not in tx.var.columns:
        errors.append("transcript: var lacks gene_id")
    else:
        gene_of = tx.var['gene_id'].astype(str)
        if not set(gene_of) <= set(genes):
            errors.append("transcript: var['gene_id'] names genes the gene modality lacks: {}".format(sorted(set(gene_of) - set(genes))[:10]))
        if not set(genes) <= set(gene_of):
            errors.append("gene: genes without a transcript: {}".format(sorted(set(genes) - set(gene_of))[:10]))
    uns = mdata.uns
    contract = dict(uns.get('contract', {}))
    if {k: str(v) for k, v in contract.items()} != CONTRACT:
        errors.append("uns['contract'] must be {}, got {}".format(CONTRACT, contract))
    if uns.get('counts_from_abundance') != COUNTS_FROM_ABUNDANCE:
        errors.append("uns['counts_from_abundance'] must be '{}'".format(COUNTS_FROM_ABUNDANCE))
    if sorted(dict(uns.get('reference', {}))) != sorted(REFERENCE_KEYS):
        errors.append("uns['reference'] must have {}".format(', '.join(REFERENCE_KEYS)))
    importer = dict(uns.get('importer', {}))
    if importer.get('name') != IMPORTER or not importer.get('version') or not importer.get('image'):
        errors.append("uns['importer'] must name {} with its version and image".format(IMPORTER))
    if errors:
        return errors

    # The gene modality is the transcripts summed to their genes (summarizeToGene)
    g = pd.Index(genes).get_indexer(tx.var['gene_id'].astype(str))
    member = sp.csr_matrix((np.ones(len(g)), (np.arange(len(g)), g)), shape=(len(g), len(genes)))
    for key, gx, txx in (('X', gene.X, tx.X), ('abundance', gene.layers['abundance'], tx.layers['abundance'])):
        if not close(_dense(gx), _dense(txx @ member)):
            errors.append('gene: {} must be the sum of its transcripts\''.format(key))
    expected = gene_length(tx.layers['abundance'], np.asarray(tx.layers['length']), tx.var['gene_id'].astype(str), genes)
    if not close(np.asarray(gene.layers['length']), expected):
        errors.append("gene: layers['length'] must be its transcripts' abundance-weighted length (tximport's rule)")
    return errors


def validate(mdata):
    errors = check(mdata)
    if errors:
        raise ContractError('; '.join(errors))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    b = sub.add_parser('build')
    for name in ('tx-counts', 'tx-abundance', 'tx-length', 'gene-counts', 'gene-abundance', 'gene-length'):
        b.add_argument('--' + name, required=True, help='rnaseq_object_inputs.R\'s {}.tsv.gz'.format(name.replace('-', '_')))
    b.add_argument('--importer', required=True, help="rnaseq_object_inputs.R's importer.tsv")
    b.add_argument('--importer-image', required=True, help='the image the importer ran in')
    b.add_argument('--samples', nargs='+', required=True, help="the workflow's samples, in its order (the tables' columns)")
    b.add_argument('--sample-info', required=True, help='the sample sheet, sample_info.tsv')
    b.add_argument('--transcript-info', required=True, help="gcfdb's transcripts.tsv")
    b.add_argument('--gene-info', required=True, help="gcfdb's genes.tsv")
    b.add_argument('--organism', required=True)
    b.add_argument('--genome-assembly', required=True, help="the reference's assembly; '' with a project ref_dir")
    b.add_argument('--gene-annotation', required=True, help="e.g. 'Ensembl 116'; 'ref_dir' with a project ref_dir")
    b.add_argument('--output', required=True)
    v = sub.add_parser('validate')
    v.add_argument('h5mu')
    args = parser.parse_args(argv)
    import mudata
    if args.command == 'build':
        tables = {k: getattr(args, k) for k in ('tx_counts', 'tx_abundance', 'tx_length', 'gene_counts', 'gene_abundance', 'gene_length')}
        mdata = build(tables, args.importer, args.importer_image, args.samples, args.sample_info, args.transcript_info,
                      args.gene_info, (args.organism, args.genome_assembly, args.gene_annotation))
        try:
            validate(mdata)
        except ContractError as error:
            fail('the object breaks the contract: {}'.format(error))
        mdata.write(args.output)
    else:
        try:
            validate(mudata.read_h5mu(args.h5mu))
        except ContractError as error:
            fail('{} breaks the contract: {}'.format(args.h5mu, error))


if __name__ == '__main__':
    main()
