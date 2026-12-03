#!/usr/bin/env python
"""The smallrna MuData object of a route (`quant/<route>/<route>.h5mu`, #549; smallrna/docs/anndata-contract.md):
modalities `mirna` and `isomir` over one sample table, built from the route's mirGFF3 and miRNA features.

    smallrna_mudata.py build --route unitas --gff unitas.mirgff3.gff --features unitas_mirna_features.tsv \\
        --sample-info sample_info.tsv --class-summary annotations.tsv --reference reference.tsv \\
        --image IMAGE --workflow-commit COMMIT --output unitas.h5mu
    smallrna_mudata.py validate unitas.h5mu
    smallrna_mudata.py export unitas.h5mu --mir-counts mir_counts.tsv --mir-features mir_features.tsv \
        --isomir-counts isomir_counts.tsv --isomir-anno isomir_counts_anno.tsv

`build` validates the object (validate()) before it writes it and stops on any failed rule; `validate` checks a written
file; `export` writes the delivered tables from a valid object (#560), so they cannot disagree with it. Needs anndata,
mudata, numpy, pandas and scipy (the `scanpy` image).
"""
import argparse
import collections
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

import mirgff3

CONTRACT_VERSION = '0'
MODALITIES = ('mirna', 'isomir')
MIRNA_COLUMNS = {'name': str, 'kind': str, 'accession': str, 'mirbase_name': str, 'mirbase_accession': str, 'sequence': str,
                 'hairpins': str, 'mirbase_hairpins': str, 'hairpin_accessions': str, 'arm': str, 'same_sequence': str,
                 'route_reads': bool, 'counted_in': str}
MIMAT = re.compile(r'MIMAT\d{7}')
MI = re.compile(r'MI\d{7}')
# Where a miRNA feature can have counts: `all` layers; only `all_forms` (an arm feature: its reads have no placement);
# `none` (a mature whose identical sequence the route counts under another name of `same_sequence`). A zero in a layer
# the feature cannot be counted in is not a measurement.
COUNTED_IN = ('all', 'all_forms', 'none')
# The variant fields describe a read's placement on its miRNA: missing (NA) on a row without placement, never 0 or empty
# there, so that a filter on them alone cannot take an unplaced read for the mature sequence.
VARIANT_FIELDS = ('iso_5p', 'iso_3p', 'iso_add3p', 'iso_add3p_nt', 'iso_snv', 'iso_snv_pos', 'iso_snv_region', 'iso_snv_ref',
                  'iso_snv_alt', 'variant', 'cigar')
ISOMIR_COLUMNS = {'read': str, 'mirna': str, 'hairpin': str, 'start': int, 'end': int, 'placement': str, 'iso_5p': int,
                  'iso_3p': int, 'iso_add3p': int, 'iso_add3p_nt': str, 'iso_snv': int, 'iso_snv_pos': int,
                  'iso_snv_region': str, 'iso_snv_ref': str, 'iso_snv_alt': str, 'variant': str, 'cigar': str, 'hits': int,
                  'weight': float, 'route_name': str, 'route_hits': int}
LIBRARY_SIZES = collections.OrderedDict([
    ('libsize_input', "reads the route classified: the sum of UNITAS's top-level classes (annotations.tsv), i.e. its "
                      "input after the workflow's filters"),
    ('libsize_assigned', "libsize_input without UNITAS's `no annotation` and `low_complexity` classes"),
    ('libsize_mirna', "reads on the organism's miRNAs, every form: the sum of mod['isomir'].X, also "
                      "mod['mirna'].layers['all_forms'] and UNITAS's mir_counts.tsv per sample")])
UNASSIGNED = ('no annotation', 'low_complexity')
# Reads through the workflow's filter, per sample, from its merged report (cutadapt or fastp): obs columns, and the
# reads it discarded by reason in obsm['filter_discarded'] (columns as the filter names them).
READ_ACCOUNTING = collections.OrderedDict([
    ('reads_sequenced', 'reads entering the filter: all FASTQ files of the sample merged (after any subsampling)'),
    ('reads_filtered', "reads leaving the filter; the route's input after any spike-in removal is libsize_input")])
FILTERS = ('cutadapt', 'fastp', 'none')  # none: filter.trim.quantifier skip, no filter and no report
# Sample sheet columns with a reserved meaning when present (filled by the project, never invented here).
RESERVED_OBS = collections.OrderedDict([
    ('sample_key', 'the identifier this sample has in other assays of the same material (e.g. its RNA-seq library)'),
    ('donor', 'the individual or source the sample comes from, for paired or repeated designs')])
ROUTE_COUNTING = {
    'unitas': {
        'multi_hits': "The read's miRNA is derived from UNITAS's annotation matrix, which lists all best hits of each "
                      "read the same in every sample, not from its miR table, which pools reads that trim to one sequence "
                      "under the miRNA whose hairpin comes first in the reference file (#554). A read whose hits go to "
                      "several miRNAs is shared in proportion to their reads from reads on one miRNA alone, summed over "
                      "all samples (an equal share per hit when none has any). `route_hits` is the read's number of "
                      "hits, `hits` the number of miRNA features they go to and `weight` this feature's share, the same "
                      "in every sample.",
        'identical_mature_sequences': "miRNAs with identical mature sequences count as one: all their reads go to the last "
                                      "of them in the dump's mature file (mod['mirna'].var['route_reads'] true), the name "
                                      "UNITAS keeps for the sequence; the others (`same_sequence`) get no reads.",
        'tails': "Reads keep their non-templated 3' tails; UNITAS's own rows, split by tail, are kept in "
                 "mod['isomir'].obsm['route_rows'].",
        'names': "A hit names a mature, or the hairpin arm UNITAS placed the read on (route_name); an arm name goes to the "
                 "mature on the arm, or to the arm's own feature (kind `arm`) when the arm has no mature, or several and "
                 "the read places on none of them."}}


class ContractError(ValueError):
    pass


def fail(message):
    sys.exit('smallrna_mudata.py: ' + message)


# Building

def encode_column_names(frame):
    """Escape HDF5 path separators in column names: {safe name: original} of the changed ones."""
    changed = {name: name.replace('%', '%25').replace('/', '%2F') for name in frame.columns}
    changed = {safe: name for name, safe in changed.items() if safe != name}
    frame.rename(columns={name: safe for safe, name in changed.items()}, inplace=True)
    return changed


def sample_obs(path, samples):
    """The sample sheet rows of `samples`, in that order. Text columns get '' for a gap, numeric columns NaN; n_fastq is
    the number of R1 FASTQ files (runs and lanes) merged into the sample."""
    with open(path) as fh:
        first = fh.readline().rstrip('\n').split('\t')[0]
    sheet = pd.read_csv(path, sep='\t', index_col=0, dtype={first: str})  # sample IDs as written (007 stays 007)
    sheet.index.name = None
    if sheet.index.duplicated().any():
        fail('{}: duplicate samples {}'.format(path, sorted(set(sheet.index[sheet.index.duplicated()]))))
    missing = [s for s in samples if s not in sheet.index]
    if missing:
        fail('{}: no row for samples {}'.format(path, missing))
    if 'R1' not in sheet.columns:
        fail('{}: no R1 column, so the FASTQ files of each sample cannot be recorded'.format(path))
    obs = sheet.loc[list(samples)].copy()
    for column in obs.columns:
        if pd.api.types.is_bool_dtype(obs[column]):
            continue
        if pd.api.types.is_numeric_dtype(obs[column]):
            obs[column] = obs[column].astype('float64') if obs[column].isna().any() else obs[column]
        else:
            obs[column] = [('' if pd.isna(v) else str(v)) for v in obs[column]]
    obs['n_fastq'] = [len([f for f in r.split(',') if f.strip()]) for r in obs['R1']]
    return obs


def filter_reads(filter_name, paths):
    """{sample: (reads in, reads out, {reason: reads discarded})} of the merged filter reports, one per sample (the
    sample is the file name without .json). Stops unless the discarded reads and the reads out add up to the reads in."""
    if filter_name not in FILTERS:
        fail('--filter must be one of {}, got {!r}'.format(', '.join(FILTERS), filter_name))
    if filter_name == 'none':
        if paths:
            fail('--filter none takes no filter reports, got {}'.format(len(paths)))
        return {}
    out = {}
    for path in paths:
        sample = os.path.basename(path)[:-len('.json')] if path.endswith('.json') else fail('{}: not a .json report'.format(path))
        with open(path) as fh:
            report = json.load(fh)
        try:
            if filter_name == 'cutadapt':
                counts = report['read_counts']
                reads_in, reads_out = counts['input'], counts['output']
                discarded = {k: v for k, v in counts['filtered'].items() if v is not None}
            else:
                reads_in = report['summary']['before_filtering']['total_reads']
                reads_out = report['summary']['after_filtering']['total_reads']
                discarded = {k: v for k, v in report['filtering_result'].items() if k != 'passed_filter_reads'}
        except (KeyError, TypeError) as error:
            fail('{}: not a merged {} report ({!r} missing)'.format(path, filter_name, error))
        if reads_out + sum(discarded.values()) != reads_in:
            fail('{}: {} reads in, but {} out and {} discarded'.format(path, reads_in, reads_out, sum(discarded.values())))
        out[sample] = (reads_in, reads_out, discarded)
    return out


def sample_files(obs):
    """{'sample': [...], 'file': [...]}: the FASTQ files (names without directories) merged into each sample, in order."""
    table = {'sample': [], 'file': []}
    for sample, r1 in zip(obs.index, obs['R1']):
        for path in (f.strip() for f in str(r1).split(',') if f.strip()):
            table['sample'].append(str(sample))
            table['file'].append(os.path.basename(path))
    return {k: np.array(v, dtype=object) for k, v in table.items()}


def class_sizes(path, samples):
    """{sample: (libsize_input, libsize_assigned)} from UNITAS's class table (annotations.tsv)."""
    table = pd.read_csv(path, sep='\t', keep_default_na=False, dtype={'Sample_ID': str})
    top = table[(table.Level2 == '') & (table.Level3 == '')]
    out = {}
    for sample in samples:
        rows = top[top.Sample_ID == sample]
        if rows.empty:
            fail('{}: no classes for sample {}'.format(path, sample))
        total = float(rows.Count.astype(float).sum())
        out[sample] = (total, total - float(rows[rows.Level1.isin(UNASSIGNED)].Count.astype(float).sum()))
    return out


def read_features(path):
    var = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False).set_index('mirna_id')
    var.index.name = None
    absent = [c for c in MIRNA_COLUMNS if c not in var.columns and c != 'counted_in']
    if absent:
        fail('{}: no columns {}'.format(path, absent))
    if var.index.duplicated().any():
        fail('{}: duplicate miRNA features {}'.format(path, sorted(set(var.index[var.index.duplicated()]))[:5]))
    if set(var['route_reads']) - {'True', 'False'}:
        fail('{}: route_reads must be True or False'.format(path))
    var['route_reads'] = var['route_reads'] == 'True'
    var['counted_in'] = [counted_in(k, r) for k, r in zip(var['kind'], var['route_reads'])]
    return var[list(MIRNA_COLUMNS)]


def identifier_errors(var, database):
    """The contract's rules for the miRBase columns of mod['mirna'].var."""
    errors = []
    # Written objects store string columns as categoricals: compare them as plain strings.
    var = var[['kind', 'accession', 'mirbase_name', 'mirbase_accession', 'mirbase_hairpins', 'hairpin_accessions']].astype(str)
    items = lambda s: s.split(',') if s else []  # an empty field is an empty list; an empty item is an error
    names, accessions = [items(s) for s in var['mirbase_hairpins']], [items(s) for s in var['hairpin_accessions']]
    if [len(n) for n in names] != [len(a) for a in accessions] or any('' in n for n in names):
        errors.append("mirna: var['mirbase_hairpins'] and var['hairpin_accessions'] must list as many items")
    if not all(MI.fullmatch(a) for a_list in accessions for a in a_list) or \
            not all(MIMAT.fullmatch(a) for a in var['mirbase_accession'] if a):
        errors.append("mirna: var['mirbase_accession'] must be MIMAT and var['hairpin_accessions'] MI accessions")
    arms, matures = var[var['kind'] == 'arm'], var[var['kind'] == 'mature']
    if (arms['mirbase_name'] != '').any() or (arms['mirbase_accession'] != '').any():
        errors.append('mirna: an arm feature has a miRBase mature name or accession')
    if database == 'mirbase' and ((matures['mirbase_name'] == '').any() or (matures['mirbase_accession'] != matures['accession']).any()
                                  or (var['mirbase_hairpins'] == '').any()):
        errors.append('mirna: from a miRBase reference, every mature has its miRBase name and accession, and every feature its miRBase hairpins')
    if database == 'mirgenedb' and ((var['mirbase_name'] != '') | (var['mirbase_hairpins'] != '') | (var['hairpin_accessions'] != '')).any():
        errors.append('mirna: a MirGeneDB reference records no miRBase names or hairpins')
    return errors


def counted_in(kind, route_reads):
    """COUNTED_IN of a miRNA feature, by its kind and whether the route counts its sequence's reads under its name."""
    if not route_reads:
        return 'none'
    return 'all_forms' if kind == 'arm' else 'all'


def isomir_var(rows):
    var = pd.DataFrame({c: [row[c] for row in rows] for c in ISOMIR_COLUMNS}, index=['{}|{}'.format(r['read'], r['mirna']) for r in rows])
    unplaced = (var['placement'] != mirgff3.PLACED).to_numpy()
    for column, kind in ISOMIR_COLUMNS.items():
        if column in VARIANT_FIELDS:  # nullable: missing on unplaced rows
            var[column] = var[column].astype({int: 'Int64', str: 'string'}[kind])
            var.loc[unplaced, column] = pd.NA
        else:
            var[column] = var[column].astype({int: 'int64', float: 'float64', str: str}[kind])
    return var


def grouping(isomirs, mirna_names):
    """Sparse isomiR-by-miRNA indicator matrix."""
    index = pd.Index(mirna_names)
    cols = index.get_indexer(isomirs['mirna'])
    if (cols < 0).any():
        raise ContractError("isomir var['mirna'] not in the mirna features: {}".format(sorted(set(isomirs['mirna'][cols < 0]))[:5]))
    return sp.csr_matrix((np.ones(len(cols)), (np.arange(len(cols)), cols)), shape=(len(cols), len(index)))


def layer_sums(isomir, mirna_names):
    """{layer: samples-by-miRNA float64 array}: each LAYER_RULES sum of the isomiR counts per miRNA."""
    var = isomir.var
    group = grouping(var, mirna_names)
    out = {}
    for layer in mirgff3.LAYER_RULES:
        keep = np.array([mirgff3.in_layer(layer, row) for row in var[['placement', 'iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv']].to_dict('records')], dtype=bool)
        out[layer] = np.asarray((sp.csr_matrix(isomir.X) @ sp.diags(keep.astype(float)) @ group).todense(), dtype='float64')
    return out


def read_route_rows(path, samples):
    """(names, sequences, samples-by-rows sparse float64) of the route's own rows (unitas_mirgff3.py --route-rows)."""
    table = pd.read_csv(path, sep='\t', dtype={'route_name': str, 'route_sequence': str}, keep_default_na=False)
    if list(table.columns[:2]) != ['route_name', 'route_sequence'] or list(table.columns[2:]) != list(samples):
        fail('{}: expected route_name, route_sequence and the samples {}, got {}'.format(path, list(samples), list(table.columns)))
    counts = sp.csr_matrix(table[list(samples)].to_numpy(dtype='float64').T)
    return table['route_name'].tolist(), table['route_sequence'].tolist(), counts


def build(gff, features, sample_info, class_summary, reference, route, image, workflow_commit, route_rows, filter_name,
          filter_reports):
    import anndata as ad
    import mudata

    header, samples, rows = mirgff3.read(gff)
    if not samples:
        fail('{}: no samples'.format(gff))
    obs = sample_obs(sample_info, samples)
    sizes = class_sizes(class_summary, samples)
    mvar = read_features(features)
    ivar = isomir_var(rows)
    cells = [(j, i, c) for i, r in enumerate(rows) for j, c in r['counts'].items()]
    counts = sp.csr_matrix((np.array([c for _, _, c in cells], dtype='float64'), ([j for j, _, _ in cells], [i for _, i, _ in cells])),
                           shape=(len(samples), len(rows)), dtype='float64')
    obs['libsize_input'] = [sizes[s][0] for s in samples]
    obs['libsize_assigned'] = [sizes[s][1] for s in samples]
    obs['libsize_mirna'] = np.asarray(counts.sum(axis=1), dtype='float64').ravel()
    reads = filter_reads(filter_name, filter_reports)
    discarded = None
    if filter_name != 'none':
        absent = [s for s in samples if s not in reads]
        if absent:
            fail('no {} report for samples {}'.format(filter_name, absent))
        obs['reads_sequenced'] = [float(reads[s][0]) for s in samples]
        obs['reads_filtered'] = [float(reads[s][1]) for s in samples]
        discarded = pd.DataFrame([reads[s][2] for s in samples], index=obs.index).fillna(0).astype('float64')
    names = encode_column_names(obs)
    isomir = ad.AnnData(X=counts, obs=obs.copy(), var=ivar)
    # The route's own rows, kept as the route counted them (one read can be in several rows, which the isomiR rows add
    # up): its own tables are exported from these, not from the isomiR rows.
    rr_names, rr_sequences, rr_counts = read_route_rows(route_rows, samples)
    isomir.obsm['route_rows'] = rr_counts
    isomir.uns['route_rows'] = {'route_name': np.array(rr_names, dtype=object), 'route_sequence': np.array(rr_sequences, dtype=object)}
    layers = layer_sums(isomir, mvar.index)
    mirna = ad.AnnData(X=layers[mirgff3.DEFAULT_LAYER].copy(), obs=obs.copy(), var=mvar, layers=layers)
    with open(reference, newline='') as fh:
        ref = dict(line.rstrip('\n').split('\t')[:2] for line in list(fh)[1:] if line.strip())
    # A deliverable names its references, not the facility's storage: a path keeps only its file or folder name
    # (the dump's name with its release, the content-named annotation GFF3).
    ref = {k: os.path.basename(v.rstrip('/')) if v.startswith('/') else v for k, v in ref.items()}
    mdata = mudata.MuData({'mirna': mirna, 'isomir': isomir})
    mdata.obs = obs.copy()
    mdata.uns['contract'] = {'name': 'smallrna MuData', 'version': CONTRACT_VERSION, 'document': 'smallrna/docs/anndata-contract.md'}
    mdata.uns['route'] = route
    mdata.uns['provenance'] = {'tool': route, 'image': image, 'workflow_commit': workflow_commit,
                               'mirgff3': {k: v for k, v in header.items() if k != 'COLDATA'}}
    mdata.uns['reference'] = ref
    mdata.uns['mirna_layers'] = dict(mirgff3.LAYER_RULES)
    mdata.uns['mirna_default_layer'] = mirgff3.DEFAULT_LAYER
    mdata.uns['library_sizes'] = dict(LIBRARY_SIZES)
    if discarded is None:
        mdata.uns['read_accounting'] = {'filter': 'none', 'note': 'no filter ran (filter.trim.quantifier: skip), so no read accounting'}
    else:
        mdata.obsm['filter_discarded'] = discarded
        mdata.uns['read_accounting'] = dict(READ_ACCOUNTING, filter=filter_name,
                                            filter_discarded="obsm['filter_discarded']: reads the filter discarded, by its reason")
    mdata.uns['sample_files'] = sample_files(obs)
    mdata.uns['reserved_obs'] = dict(RESERVED_OBS)
    mdata.uns['route_counting'] = ROUTE_COUNTING.get(route, {})
    if names:
        mdata.uns['obs_column_names'] = names
    return mdata


# Validation

def _dense(x):
    return np.asarray(x.todense() if sp.issparse(x) else x)


def same_values(a, b):
    """Whether two obs frames hold the same columns and values; the dtypes a reader gives may differ (str or
    categorical text, int or float numbers)."""
    if list(a.columns) != list(b.columns) or not pd.Index(a.index).equals(pd.Index(b.index)):
        return False
    for column in a.columns:
        x, y = a[column], b[column]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            if not np.array_equal(x.to_numpy(dtype=float), y.to_numpy(dtype=float), equal_nan=True):
                return False
        elif x.astype(object).tolist() != y.astype(object).tolist():
            return False
    return True


def check(mdata):
    """The contract's rules that `mdata` breaks, as messages (empty: valid)."""
    errors = []
    mods = list(mdata.mod)
    if tuple(mods[:2]) != MODALITIES:
        return ['modalities must start with mirna, isomir; got {}'.format(mods)]
    obs_names = pd.Index(mdata.obs_names)
    if obs_names.has_duplicates or any(not str(n) for n in obs_names):
        errors.append('obs_names must be unique and non-empty')
    for name in MODALITIES:
        mod = mdata.mod[name]
        if not pd.Index(mod.obs_names).equals(obs_names):
            errors.append('{}: obs_names differ from the shared obs'.format(name))
        elif not same_values(mod.obs, mdata.obs):
            errors.append('{}: obs differs from the shared obs'.format(name))
        if mod.X is None or mod.X.dtype != np.float64:
            errors.append('{}: X must be float64, got {}'.format(name, None if mod.X is None else mod.X.dtype))
            continue
        values = mod.X.data if sp.issparse(mod.X) else np.asarray(mod.X)
        if not np.isfinite(values).all() or (values < 0).any():
            errors.append('{}: X must be finite and non-negative'.format(name))
        if pd.Index(mod.var_names).has_duplicates or any(not str(v) for v in mod.var_names):
            errors.append('{}: var_names must be unique and non-empty'.format(name))
        allowed = [c for c in VARIANT_FIELDS if c in mod.var.columns] if name == 'isomir' else []
        missing = mod.var.drop(columns=allowed).isna().any()
        if missing.any():
            errors.append('{}: var has missing values in {}'.format(name, list(missing.index[missing])))
        required = MIRNA_COLUMNS if name == 'mirna' else ISOMIR_COLUMNS
        absent = [c for c in required if c not in mod.var.columns]
        if absent:
            errors.append('{}: var lacks {}'.format(name, absent))
    for column in mdata.obs.columns:
        if not pd.api.types.is_numeric_dtype(mdata.obs[column]) and mdata.obs[column].isna().any():
            errors.append('obs[{!r}] has missing values; text gaps are empty strings'.format(column))
    filtered = mdata.uns.get('read_accounting', {}).get('filter') != 'none'
    for column in list(LIBRARY_SIZES) + (list(READ_ACCOUNTING) if filtered else []):
        if column not in mdata.obs.columns or not np.isfinite(mdata.obs[column].to_numpy(dtype=float)).all():
            errors.append('obs[{!r}] must be present and finite'.format(column))
    for column in RESERVED_OBS:
        if column in mdata.obs.columns and (mdata.obs[column].astype(str) == '').any():
            errors.append('obs[{!r}] is reserved and, when present, has a value for every sample'.format(column))
    if errors:
        return errors

    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    if not sp.issparse(isomir.X):
        errors.append('isomir: X must be sparse')
    if set(mirna.var['kind']) - {'mature', 'arm'}:
        errors.append("mirna: var['kind'] must be mature or arm")
    expected_in = [counted_in(k, bool(r)) for k, r in zip(mirna.var['kind'], mirna.var['route_reads'])]
    if list(mirna.var['counted_in']) != expected_in:
        errors.append("mirna: var['counted_in'] must follow kind and route_reads ({})".format(', '.join(COUNTED_IN)))
    matures = mirna.var[mirna.var['kind'] == 'mature']
    if (matures['sequence'] == '').any() or (matures['accession'] == '').any():
        errors.append('mirna: a mature feature without sequence or accession')
    errors += identifier_errors(mirna.var, mdata.uns.get('reference', {}).get('mirna_database'))
    var = isomir.var
    unknown = sorted(set(var['mirna']) - set(mirna.var_names))
    if unknown:
        errors.append("isomir: var['mirna'] not in the mirna features: {}".format(unknown[:5]))
    if var.duplicated(['read', 'mirna']).any():
        errors.append('isomir: (read, mirna) must be unique')
    if set(var['placement']) - {mirgff3.PLACED, mirgff3.BEYOND, mirgff3.NO_MATURE}:
        errors.append("isomir: var['placement'] must be placed, beyond_limits or no_mature")
    unplaced = (var['placement'] != mirgff3.PLACED).to_numpy()
    fields = var[list(VARIANT_FIELDS)]
    if fields[unplaced].notna().any().any():
        errors.append('isomir: a row without placement has variant fields (they must be missing)')
    if fields[~unplaced].isna().any().any():
        errors.append('isomir: a placed row has missing variant fields')
    placed = var[~unplaced]
    if (placed['iso_add3p'].astype('int64') != placed['iso_add3p_nt'].astype(str).str.len()).any() or \
            (placed['iso_snv'].astype('int64') != (placed['iso_snv_pos'].astype('int64') > 0)).any():
        errors.append('isomir: iso_add3p or iso_snv disagree with their details')
    if ((var['weight'] <= 0) | (var['weight'] > 1 + 1e-12)).any():
        errors.append("isomir: var['weight'] must be in (0, 1]")
    per_read = var.groupby('read', sort=False)
    if (per_read['mirna'].transform('size') != var['hits']).any():
        errors.append("isomir: var['hits'] must be the number of rows of the read")
    if not np.allclose(per_read['weight'].sum().to_numpy(), 1.0, rtol=0, atol=1e-9):
        errors.append("isomir: a read's weights must add up to 1")
    if (var['route_hits'] < var['hits']).any():
        errors.append("isomir: var['route_hits'] must be at least var['hits']")
    shared = np.flatnonzero(var['hits'].to_numpy() > 1)
    if len(shared):
        # A read's share on each feature is the same in every sample: X of the row = weight x the read's total there.
        sub = sp.csc_matrix(isomir.X)[:, shared]
        codes = pd.factorize(var['read'].to_numpy()[shared])[0]
        to_read = sp.csr_matrix((np.ones(len(shared)), (np.arange(len(shared)), codes)))
        expected = (sub @ to_read @ to_read.T) @ sp.diags(var['weight'].to_numpy()[shared])
        excess = abs(sub - expected) - 1e-9 * abs(expected)  # sparse: within atol 1e-6 + rtol 1e-9
        if excess.nnz and excess.data.max() > 1e-6:
            errors.append("isomir: a read's share on a feature differs between samples from var['weight']")
    if errors:
        return errors

    expected = layer_sums(isomir, mirna.var_names)
    layers = {k for k in mirna.layers.keys() if k is not None}  # anndata 0.13 lists X as layers[None]
    if set(expected) - layers:  # further named layers (normalized values) are allowed beside the rule layers
        errors.append('mirna: layers lack {}'.format(sorted(set(expected) - layers)))
        return errors
    for layer, values in expected.items():
        if not np.allclose(_dense(mirna.layers[layer]), values, rtol=1e-12, atol=1e-9):
            errors.append("mirna: layers[{!r}] is not the sum of the isomiRs under its rule".format(layer))
    default = mdata.uns.get('mirna_default_layer')
    if default not in expected:
        errors.append("uns['mirna_default_layer'] must name a layer, got {!r}".format(default))
    elif not np.array_equal(_dense(mirna.X), _dense(mirna.layers[default])):
        errors.append('mirna: X must equal its default layer {}'.format(default))
    if not np.allclose(mdata.obs['libsize_mirna'].to_numpy(dtype=float), _dense(mirna.layers['all_forms']).sum(axis=1), rtol=1e-12, atol=1e-6):
        errors.append("obs['libsize_mirna'] must be the sum of the isomiR counts")
    if dict(mdata.uns.get('mirna_layers', {})) != dict(mirgff3.LAYER_RULES):
        errors.append("uns['mirna_layers'] must record the layer rules")
    for key in ('contract', 'route', 'provenance', 'reference', 'library_sizes'):
        if key not in mdata.uns:
            errors.append('uns lacks {!r}'.format(key))
    reference = mdata.uns.get('reference', {})
    if not reference.get('mirna_database') or not reference.get('mirna_release'):
        errors.append("uns['reference'] must record mirna_database and mirna_release")
    if any(str(v).startswith('/') for v in mdata.uns.get('reference', {}).values()):
        errors.append("uns['reference'] holds a storage path; a deliverable names its references by file name")
    if 'route_rows' in isomir.obsm:
        rows = isomir.uns.get('route_rows', {})
        n = isomir.obsm['route_rows'].shape[1]
        if not sp.issparse(isomir.obsm['route_rows']):
            errors.append("isomir: obsm['route_rows'] must be sparse")
        if any(len(rows.get(k, [])) != n for k in ('route_name', 'route_sequence')):
            errors.append("isomir: uns['route_rows'] must name every column of obsm['route_rows']")
        elif not np.allclose(np.asarray(isomir.obsm['route_rows'].sum(axis=1)).ravel(), np.asarray(isomir.X.sum(axis=1)).ravel(),
                             rtol=1e-9, atol=1e-6):
            errors.append("isomir: the route's own rows (obsm['route_rows']) do not add up to the isomiR counts per sample")
    obs = mdata.obs
    if mdata.uns.get('read_accounting', {}).get('filter') not in FILTERS:
        errors.append("uns['read_accounting'] must name the filter ({})".format(', '.join(FILTERS)))
    elif mdata.uns['read_accounting']['filter'] != 'none':
        if not (obs['reads_sequenced'] >= obs['reads_filtered']).all() or not (obs['reads_filtered'] >= obs['libsize_input'] * (1 - 1e-9) - 1e-3).all():  # libsize_input is a float sum
            errors.append('obs: reads must not grow from reads_sequenced to reads_filtered to libsize_input')
        discarded = mdata.obsm.get('filter_discarded')
        if discarded is None or not np.allclose(np.asarray(discarded, dtype=float).sum(axis=1) + obs['reads_filtered'].to_numpy(dtype=float),
                                                obs['reads_sequenced'].to_numpy(dtype=float)):
            errors.append("obsm['filter_discarded'] and reads_filtered must add up to reads_sequenced")
    files = mdata.uns.get('sample_files', {})
    per_sample = pd.Series(list(files.get('sample', []))).value_counts()
    if len(files.get('sample', [])) != len(files.get('file', [])) or \
            [int(per_sample.get(str(s), 0)) for s in obs.index] != [int(n) for n in obs['n_fastq']]:
        errors.append("uns['sample_files'] must list n_fastq files for every sample")
    for key in ('image', 'workflow_commit'):
        if key not in mdata.uns.get('provenance', {}):
            errors.append("uns['provenance'] lacks {!r}".format(key))
    return errors


def validate(mdata):
    errors = check(mdata)
    if errors:
        raise ContractError('; '.join(errors))


# Exports of the route's own tables (UNITAS)

def route_rows(mdata):
    """(route names, route sequences, samples-by-rows counts) of the route's own rows (mod['isomir'].obsm['route_rows'])."""
    isomir = mdata.mod['isomir']
    if 'route_rows' not in isomir.obsm:
        raise ContractError("mod['isomir'] has no obsm['route_rows']: the route's own tables cannot be exported")
    rows = isomir.uns['route_rows']
    return [str(n) for n in rows['route_name']], [str(s) for s in rows['route_sequence']], _dense(isomir.obsm['route_rows'])


def unitas_mir_counts(mdata):
    """mir_counts.tsv (unitas_mirtable.py) from the object: the isomiR counts per UNITAS name, as its simplified table."""
    from unitas_mirgff3 import simplified
    names, _, X = route_rows(mdata)
    frame = pd.DataFrame(X.T, index=[simplified(n) for n in names], columns=mdata.obs_names)
    table = frame.groupby(level=0, sort=True).sum()
    table.index.name = 'mirna_id'
    return table


def unitas_isomir_counts(mdata):
    """isomir_counts.tsv (unitas_isomirtable.py) from the object: counts per UNITAS row, `sequence|miR-name`, with the
    samples sorted by name as that script's pivot writes them."""
    names, sequences, X = route_rows(mdata)
    frame = pd.DataFrame(X.T, index=['{}|{}'.format(s, n) for s, n in zip(sequences, names)], columns=mdata.obs_names)
    return frame.groupby(level=0, sort=True).sum().sort_index(axis=1)


# The delivered tables (#560): features as rows, samples as columns in the object's sample order.

def delivered_mir_counts(mdata):
    """mir_counts.tsv: mod['mirna'].X (the default rule) for every feature that can have counts (`counted_in` not
    `none`), zeros included, so the rows are the same in every project of one reference."""
    mirna = mdata.mod['mirna']
    keep = (mirna.var['counted_in'].astype(str) != 'none').to_numpy()
    table = pd.DataFrame(_dense(mirna.X)[:, keep].T, index=mirna.var_names[keep], columns=mdata.obs_names)
    table.index.name = 'mirna_id'
    return table


def delivered_mir_features(mdata):
    """mir_features.tsv: mod['mirna'].var, every feature."""
    var = mdata.mod['mirna'].var[list(MIRNA_COLUMNS)].copy()
    var.index.name = 'mirna_id'
    return var


def write_isomir_counts(mdata, path, chunk=50000):
    """isomir_counts.tsv: mod['isomir'].X, rows `read|mirna` (its var_names), written in chunks of rows so a large
    sparse matrix is never dense in full. Counts as mirgff3.number writes them: whole numbers without a decimal point,
    others exactly, so the table reads back to the object's values."""
    isomir = mdata.mod['isomir']
    X = isomir.X.T.tocsr() if sp.issparse(isomir.X) else np.asarray(isomir.X).T
    with open(path, 'w') as out:
        out.write('\t'.join(['isomir_id'] + [str(s) for s in mdata.obs_names]) + '\n')
        for start in range(0, X.shape[0], chunk):
            block = X[start:start + chunk]
            frame = pd.DataFrame(block.toarray() if sp.issparse(block) else block, index=isomir.var_names[start:start + chunk])
            frame.to_csv(out, sep='\t', header=False, float_format=mirgff3.number)


def delivered_isomir_anno(mdata):
    """isomir_counts_anno.tsv: mod['isomir'].var; variant fields of unplaced rows are NA."""
    var = mdata.mod['isomir'].var[list(ISOMIR_COLUMNS)].copy()
    var.index.name = 'isomir_id'
    return var


def export(mdata, mir_counts, mir_features, isomir_counts, isomir_anno):
    validate(mdata)
    delivered_mir_counts(mdata).to_csv(mir_counts, sep='\t', float_format=mirgff3.number)
    delivered_mir_features(mdata).to_csv(mir_features, sep='\t')
    write_isomir_counts(mdata, isomir_counts)
    delivered_isomir_anno(mdata).to_csv(isomir_anno, sep='\t', na_rep='NA')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    b = sub.add_parser('build')
    for name in ('gff', 'features', 'sample-info', 'class-summary', 'reference', 'route', 'image', 'workflow-commit', 'route-rows', 'output'):
        b.add_argument('--' + name, required=True)
    b.add_argument('--filter', required=True, choices=FILTERS, help="the workflow's filter (filter.trim.quantifier)")
    b.add_argument('--filter-reports', nargs='*', default=[], help='the merged filter report of each sample, <sample>.json (none with --filter none)')
    v = sub.add_parser('validate')
    v.add_argument('h5mu')
    e = sub.add_parser('export')
    e.add_argument('h5mu')
    for name in ('mir-counts', 'mir-features', 'isomir-counts', 'isomir-anno'):
        e.add_argument('--' + name, required=True)
    args = parser.parse_args(argv)
    import mudata
    if args.command == 'build':
        mdata = build(args.gff, args.features, args.sample_info, args.class_summary, args.reference, args.route, args.image,
                      args.workflow_commit, args.route_rows, args.filter, args.filter_reports)
        try:
            validate(mdata)
        except ContractError as error:
            fail('the object breaks the contract: {}'.format(error))
        mdata.write(args.output)
    else:
        try:
            mdata = mudata.read_h5mu(args.h5mu)
            if args.command == 'export':
                export(mdata, args.mir_counts, args.mir_features, args.isomir_counts, args.isomir_anno)
            else:
                validate(mdata)
        except ContractError as error:
            fail('{} breaks the contract: {}'.format(args.h5mu, error))


if __name__ == '__main__':
    main()
