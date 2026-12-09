#!/usr/bin/env python
"""The smallrna MuData object of a route (`quant/<route>/<route>.h5mu`, #549; smallrna/docs/anndata-contract.md):
modalities `mirna`, `isomir`, `classes`, `ncrna` and, when the route has tRNA fragments, `trf`, and, when the project
lists spike-ins, `spikein`, then `lengths` (#666), the reads by read length, over one sample table.
They are built from the route's mirGFF3 and miRNA features, and from its RNA classes, ncRNA features and tRNA fragments
in the writer's input format v1 (#555). It holds what downstream analysis needs: counts, the sample design, and
the features' and isomiRs' annotation; library sizes are sums of the classes, taken at analysis time. Provenance and QC (images, commits, files, filter reports) are
recorded elsewhere, not in the object.

    smallrna_mudata.py build --route unitas --gff unitas.mirgff3.gff --features unitas_mirna_features.tsv \\
        --sample-info sample_info.tsv --totals ncrna/totals.tsv --ncrna-features ncrna/features.tsv \\
        --ncrna-counts ncrna/counts.tsv [--trf ncrna/trf.tsv] [--loci isomir_loci.tsv] --reference reference.tsv \
        --hairpin-table unitas_hairpins.tsv [--mirna-loci mirna_loci.tsv --genome-assembly GRCh38 \\
        --gene-annotation 'Ensembl 116'] [--spikein-counts spikeins.tsv --spikein-sets ERCC92.fa [...]
        --spikein-set-names ERCC92 [...] [--spikein-prefiltered [--spikein-lengths spikein_lengths.tsv]]] \
        [--lengths ncrna/lengths.tsv] --output unitas.h5mu
    smallrna_mudata.py validate unitas.h5mu
    smallrna_mudata.py export unitas.h5mu --mir-counts mir_counts.tsv --mir-features mir_features.tsv \
        --isomir-counts isomir_counts.tsv --isomir-anno isomir_counts_anno.tsv [--class-counts class_counts.tsv] \
        [--ncrna-counts ncrna_counts.tsv] [--ncrna-features ncrna_features.tsv] [--misc-rna-families misc_rna_families.tsv] \
        [--trf-counts trf_counts.tsv] [--trf-fragment-counts trf_fragment_counts.tsv] \
        [--trf-fragment-absolute trf_fragment_absolute.tsv] [--isomir-loci isomir_loci.tsv] [--mirna-loci mirna_loci.tsv]
        [--spikein-counts spikein_counts.tsv] [--report-logs DIR --trim-route cutadapt \
        --trim-reports S1.json [...] --report-samples S1 [...]]

`build` validates the object (validate()) before it writes it and stops on any failed rule; `validate` checks a written
file; `export` writes the delivered tables from a valid object (#560, #555), so they cannot disagree with it, and with
--report-logs a report log per sample for the report (#664, report_logs()). Needs anndata,
mudata, numpy, pandas and scipy (the `scanpy` image).
"""
import argparse
import collections
import collections.abc
import csv
import json
import math
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

import mirgff3
from rna_families import FAMILIES, FAMILY_NAMES, family  # noqa: F401 (the routes' copy too, #666)

CONTRACT_VERSION = '2'  # 1: the lengths modality (#666); 2: the matures' reference geometry in mod['mirna'].var (#704)
# Every object has these modalities in this order; `trf` follows them when the route has tRNA fragments, then `spikein`
# when the project lists spike-ins (#574), then `lengths` when the writer is given the reads by length (#666).
MODALITIES = ('mirna', 'isomir', 'classes', 'ncrna')
OPTIONAL_MODALITIES = ('trf', 'spikein', 'lengths')
MIRNA_COLUMNS = {'name': str, 'kind': str, 'accession': str, 'mirbase_name': str, 'mirbase_accession': str, 'sequence': str,
                 'hairpins': str, 'mirbase_hairpins': str, 'hairpin_accessions': str, 'arm': str, 'same_sequence': str,
                 'counted_in': str}
# The matures' reference geometry (#704), which the writer computes from uns['hairpins'], uns['mirna_loci'] and the
# placement window (reference_geometry()): text, empty for an arm feature; a list follows var['hairpins'], comma-separated.
GEOMETRY_COLUMNS = ('hairpin_offsets', 'hairpin_after', 'identity', 'shares_with')
IDENTIFIABLE = 'identifiable'
IDENTITY_REASONS = ('no locus', 'several loci', 'shares a mature core')
MIMAT = re.compile(r'MIMAT\d{7}')
MI = re.compile(r'MI\d{7}')
# Where a miRNA feature can have counts: `all` layers; only `all_forms` (an arm feature: its reads have no placement);
# `none` (a mature whose identical sequence the route counts under another name of `same_sequence`; no counts in any
# layer). A zero in a layer the feature cannot be counted in is not a measurement.
COUNTED_IN = ('all', 'all_forms', 'none')
# The variant fields describe a read's placement on its miRNA: missing (NA) on a row without placement, never 0 or empty
# there, so that a filter on them alone cannot take an unplaced read for the mature sequence.
VARIANT_FIELDS = ('iso_5p', 'iso_3p', 'iso_add3p', 'iso_add3p_nt', 'iso_snv', 'iso_snv_pos', 'iso_snv_region', 'iso_snv_ref',
                  'iso_snv_alt', 'variant')
ISOMIR_COLUMNS = {'read': str, 'mirna': str, 'hairpin': str, 'start': int, 'end': int, 'placement': str, 'iso_5p': int,
                  'iso_3p': int, 'iso_add3p': int, 'iso_add3p_nt': str, 'iso_snv': int, 'iso_snv_pos': int,
                  'iso_snv_region': str, 'iso_snv_ref': str, 'iso_snv_alt': str, 'variant': str, 'hits': int,
                  'weight': float}
MIRNA_CLASS = 'miRNA'
TRNA_CLASS = 'tRNA'  # the class of the trf modality's features
# The writer's input format v1 (#555; unitas_ncrna.py, biocore_tables.py) and the var columns it gives.
TOTALS_COLUMNS = ('sample', 'class', 'part', 'count')
CLASSES_COLUMNS = {'class': str, 'part': str}
NCRNA_COLUMNS = {'class': str, 'compartment': str, 'gene_id': str, 'name': str}
COMPARTMENTS = ('nuclear', 'mitochondrial')
TRF_COLUMNS = {'ncrna': str, 'fragment_type': str}
# mod['spikein'] (#574): a feature per spike-in of the project's sets, then AMBIGUOUS, the reads on more than one; the
# class row they add up to; and who counted them (uns['counted_by']): the route itself, or the bowtie spike-in filter
# before the route, which removed them from the route's reads.
SPIKEIN_COLUMNS = {'set': str, 'sequence': str}
# a spike-in's sequence as its set's FASTA has it, in DNA letters: IUPAC ambiguity codes included, as published sets
# hold them (ERCC92's ERCC-00138 has a Y, #681)
SPIKEIN_SEQUENCE = '[ACGTRYSWKMBDHVN]+'
SPIKEIN_CLASS = 'spike-in'
NO_ANNOTATION = 'no annotation'
AMBIGUOUS = '__ambiguous'
COUNTED_BY = ('route', 'spike-in filter')
# mod['lengths'] (#666): the reads of each class row and misc ncRNA family by read length, from the routes' length tables
# (LENGTH_INPUT: unitas_ncrna.py --lengths, biocore_lengths.py) and, when the spike-in filter counted the spike-ins before
# the route, the filter's (spikein_bowtie.py lengths). A feature per (kind, row, length) with reads in some sample, named
# `<kind>|<row>|<length>`: kind `class` with a row of mod['classes'], kind `family` with a misc ncRNA family (FAMILY_NAMES).
LENGTHS_COLUMNS = {'kind': str, 'row': str, 'length': int}
LENGTH_KINDS = ('class', 'family')
LENGTH_INPUT = ('sample', 'kind', 'row', 'length', 'reads')
VAR_COLUMNS = {'classes': CLASSES_COLUMNS, 'ncrna': NCRNA_COLUMNS, 'trf': TRF_COLUMNS, 'spikein': SPIKEIN_COLUMNS,
               'lengths': LENGTHS_COLUMNS}
# mod['mirna'] of a route whose low-complexity filter removes reads before its miRNA search (UNITAS, #559):
# var['low_complexity'], whether the filter removes the mature's own sequence, and uns['low_complexity'], the removed reads
# that fit a mature, removed or not (placed as mirgff3.place, which is the object's window, not the route's miRNA search),
# a row per read, counted mature and sample with reads. The name of the var column and uns key is also the class row of
# those reads.
LOW_COMPLEXITY = 'low_complexity'
LOW_COMPLEXITY_READS = {'read': str, 'mirna': str, 'hairpin': str, 'start': int, 'end': int, 'iso_5p': int, 'iso_3p': int,
                        'iso_add3p': int, 'iso_add3p_nt': str, 'iso_snv': int, 'iso_snv_pos': int, 'iso_snv_region': str,
                        'iso_snv_ref': str, 'iso_snv_alt': str, 'variant': str, 'hits': int}
LOW_COMPLEXITY_COLUMNS = dict(LOW_COMPLEXITY_READS, sample=str, count=float)
# mod['isomir'].uns['loci'], when a route records where its reads lie (biocore 2.0, #628)
LOCI_COLUMNS = ('read', 'mirna', 'reference', 'start', 'end', 'strand')
# Sample sheet columns with a reserved meaning when present (filled by the project, never invented here).
RESERVED_OBS = ('sample_key', 'donor')
# Sample sheet columns that describe files, not the design: not carried.
FILE_COLUMNS = ('R1', 'R2', 'paired_end')
class ContractError(ValueError):
    pass


class ExportError(ValueError):
    """A table export cannot write from a valid object (one it lacks the data for, a tRNA it cannot place)."""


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
    """The sample sheet rows of `samples`, in that order, without its file columns (FILE_COLUMNS). Every value is the
    sheet's text as written (010 stays 010, a gap is ''): no type is inferred, and an analysis that needs a number
    converts it (#604)."""
    sheet = pd.read_csv(path, sep='\t', index_col=0, dtype=str, keep_default_na=False)
    sheet.index.name = None
    if sheet.index.duplicated().any():
        fail('{}: duplicate samples {}'.format(path, sorted(set(sheet.index[sheet.index.duplicated()]))))
    missing = [s for s in samples if s not in sheet.index]
    if missing:
        fail('{}: no row for samples {}'.format(path, missing))
    return sheet.loc[list(samples)].drop(columns=[c for c in FILE_COLUMNS if c in sheet.columns])


def read_v1(path, columns):
    """A table of the writer's input format v1 (#555): tab-separated with a header, every value read as written. Stops
    on a column named twice and on a row with more or fewer fields than the header, which pandas would rename or pad."""
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    if not rows:
        fail('{}: no header'.format(path))
    header = rows[0]
    twice = sorted({c for c in header if header.count(c) > 1})
    if twice:
        fail('{}: columns named twice: {}'.format(path, twice))
    ragged = next((n for n, row in enumerate(rows[1:], 2) if len(row) != len(header)), None)
    if ragged:
        fail('{}: line {} has {} fields, the header has {}'.format(path, ragged, len(rows[ragged - 1]), len(header)))
    table = pd.DataFrame(rows[1:], columns=header, dtype=str)
    absent = [c for c in columns if c not in table.columns]
    if absent:
        fail('{}: no columns {}'.format(path, absent))
    return table


def read_loci(path):
    """mod['isomir'].uns['loci'] from a route's table of LOCI_COLUMNS (biocore_mirgff3.py), read as format v1, start and
    end as integers (so an empty table has them too)."""
    table = read_v1(path, LOCI_COLUMNS)[list(LOCI_COLUMNS)].reset_index(drop=True)
    try:
        return table.astype({'start': 'int64', 'end': 'int64'})
    except ValueError:
        fail('{}: start and end must be integers'.format(path))


def read_hairpins(path):
    """mod['mirna'].uns['hairpins'] from a route's table of mirgff3.HAIRPIN_COLUMNS (unitas_mirgff3.py,
    biocore_mirgff3.py), read as format v1: every value text, an empty one an empty string."""
    return read_v1(path, mirgff3.HAIRPIN_COLUMNS)[list(mirgff3.HAIRPIN_COLUMNS)].reset_index(drop=True)


def read_mirna_loci(path):
    """mod['mirna'].uns['mirna_loci'] from mirna_loci.py's table of mirgff3.MIRNA_LOCI_COLUMNS, read as format v1, the
    positions as integers (so an empty table has them too)."""
    table = read_v1(path, mirgff3.MIRNA_LOCI_COLUMNS)[list(mirgff3.MIRNA_LOCI_COLUMNS)].reset_index(drop=True)
    try:
        return table.astype({c: 'int64' for c in mirgff3.MIRNA_LOCI_INTEGERS})
    except ValueError:
        fail('{}: {} must be integers'.format(path, ', '.join(mirgff3.MIRNA_LOCI_INTEGERS)))


def hairpin_list(value):
    """The hairpins of a var['hairpins'] value, in order; an empty name is kept, so that the validator rejects it."""
    return value.split(',') if value else []


def anchor(mature, hairpin):
    """(offset, after) of the first copy of `mature` in `hairpin`, where mirgff3.place() anchors a read: its 0-based start
    and the number of hairpin bases after it; None when the hairpin does not hold the mature."""
    at = hairpin.find(mature)
    return None if at < 0 else (at, len(hairpin) - at - len(mature))


def core_holders(var, hairpins, max_offset):
    """{mature feature of `var`: the hairpins of `hairpins` (uns['hairpins']) other than its own that hold its core or
    list a feature of its sequence}, sorted. A mature's core is its sequence without the first and last `max_offset`
    bases: every placed templated read of the mature holds it, so each of these hairpins can give the mature's reads,
    whichever hairpin the route names. This includes a hairpin that holds the core but not the whole mature (a paralog
    whose copy differs at an end, #701)."""
    names, sequences = hairpins['hairpin'].astype(str).tolist(), hairpins['sequence'].astype(str).tolist()
    matures = var.loc[var['kind'].astype(str) == 'mature', ['sequence', 'hairpins']].astype(str)
    own = {name: set(hairpin_list(on)) for name, on in zip(matures.index, matures['hairpins'])}
    listed = {}
    for name, sequence in zip(matures.index, matures['sequence']):
        listed.setdefault(sequence, set()).update(own[name])
    holding = {}
    for sequence, on in listed.items():
        core = sequence[max_offset:len(sequence) - max_offset] if len(sequence) > 2 * max_offset else sequence
        holding[sequence] = on | {h for h, hairpin in zip(names, sequences) if core in hairpin}
    return {name: sorted(holding[sequence] - own[name]) for name, sequence in zip(matures.index, matures['sequence'])}


def hairpin_identity(var, hairpins, loci):
    """Whether the object ties each hairpin's reads to one locus, from its columns: a row per hairpin of `hairpins` (the
    names of uns['hairpins'], in order) with `loci` (its distinct genome loci in `loci`, uns['mirna_loci']), `matures`
    (the mature features on it), `shares_with` (the other hairpins that, by var['hairpins'] and var['shares_with'], can
    give the reads of a mature that it can give), `identifiable`, and `reason` (IDENTITY_REASONS that apply,
    comma-separated; empty when identifiable).

    Identifiable is relative to the reference the object represents: its hairpins and their annotated loci. It does not
    establish a unique genomic or molecular origin: identical or similar sequence elsewhere in the genome (#693),
    unannotated loci and reads of other origin that the route counts as the mature are not seen here."""
    names = [str(h) for h in hairpins]
    matures = var.loc[var['kind'].astype(str) == 'mature', ['hairpins', 'shares_with']].astype(str)
    shares, on = {h: set() for h in names}, {h: [] for h in names}
    for name, own, others in zip(matures.index, matures['hairpins'], matures['shares_with']):
        own = hairpin_list(own)
        holding = set(own) | set(hairpin_list(others))
        for h in own:
            if h in on:
                on[h].append(str(name))
        for h in holding & set(shares):
            shares[h] |= holding - {h}
    count = loci[['hairpin', 'chromosome', 'hairpin_start', 'hairpin_end', 'strand']].astype(str).drop_duplicates().groupby('hairpin').size()
    rows = []
    for h in names:
        n = int(count.get(h, 0))
        reasons = [r for r, broken in zip(IDENTITY_REASONS, (n == 0, n > 1, bool(shares[h]))) if broken]
        rows.append((h, n, ','.join(sorted(on[h])), ','.join(sorted(shares[h])), not reasons, ', '.join(reasons)))
    table = pd.DataFrame(rows, columns=['hairpin', 'loci', 'matures', 'shares_with', 'identifiable', 'reason'])
    return table.astype({'loci': 'int64', 'identifiable': bool})


def mature_identity(var, table):
    """{mature feature: var['identity']} from a hairpin_identity() `table`: IDENTIFIABLE where each of its hairpins is,
    else the reasons of its hairpins, in IDENTITY_REASONS' order, joined by '; '."""
    reasons = {h: set(r.split(', ')) - {''} for h, r in zip(table['hairpin'], table['reason'])}
    out = {}
    for name, kind, on in zip(var.index, var['kind'].astype(str), var['hairpins'].astype(str)):
        if kind == 'mature':
            found = set().union(*(reasons.get(h, set()) for h in hairpin_list(on)))
            out[name] = '; '.join(r for r in IDENTITY_REASONS if r in found) or IDENTIFIABLE
    return out


def reference_geometry(var, hairpins, loci, max_offset):
    """mod['mirna'].var's GEOMETRY_COLUMNS for the features `var` (#704). For a mature: on each hairpin of
    var['hairpins'] (their sequences in `hairpins`, uns['hairpins']) its first copy's offset and the hairpin bases after
    it (anchor()); `shares_with`, the other hairpins that can give its reads (core_holders()); and with genome loci
    (`loci`, uns['mirna_loci']; None without) `identity`, whether each of its hairpins is identifiable
    (hairpin_identity(), mature_identity()). Empty for an arm feature, and identity without loci. Raises ValueError for
    a mature that a hairpin of it does not hold."""
    sequence = dict(zip(hairpins['hairpin'].astype(str), hairpins['sequence'].astype(str)))
    holders = core_holders(var, hairpins, max_offset)
    out = pd.DataFrame('', columns=list(GEOMETRY_COLUMNS), index=var.index)
    outside = []
    for name, kind, mature, on in zip(var.index, var['kind'].astype(str), var['sequence'].astype(str), var['hairpins'].astype(str)):
        if kind != 'mature':
            continue
        anchors = [anchor(mature, sequence[h]) if h in sequence else None for h in hairpin_list(on)]
        if not anchors or None in anchors:
            outside.append(name)
            continue
        out.loc[name, ['hairpin_offsets', 'hairpin_after', 'shares_with']] = [
            ','.join(str(a) for a, _ in anchors), ','.join(str(b) for _, b in anchors), ','.join(holders[name])]
    if outside:
        raise ValueError('matures whose sequence is not in each of their hairpins: {}'.format(outside[:5]))
    if loci is not None:
        table = hairpin_identity(var.assign(shares_with=out['shares_with']), hairpins['hairpin'], loci)
        identity = mature_identity(var, table)
        out['identity'] = [identity.get(name, '') for name in var.index]
    return out


def read_low_complexity(matures, reads, mvar, samples):
    """(var['low_complexity'], uns['low_complexity']) of mod['mirna'] from unitas_low_complexity.py's tables (#559): the
    mature sequences the route's filter removes, with their features (`sequence`, `mirna_ids`), and the removed reads that
    fit a mature (LOW_COMPLEXITY_READS, then a count per sample, read by position: a sample may have a column's name).
    Stops on a feature the miRNA features lack or of another sequence, a read on a feature that is not a counted mature,
    a read and feature on two rows, other samples than the object's, and counts that are not non-negative numbers."""
    table = read_v1(matures, ('sequence', 'mirna_ids'))
    kinds, sequences = mvar['kind'].astype(str), mvar['sequence'].astype(str)
    listed = set()
    for seq, ids in zip(table['sequence'], table['mirna_ids']):
        names = [i for i in ids.split(',') if i]
        wrong = [i for i in names if i not in mvar.index or kinds[i] != 'mature' or sequences[i] != seq]
        if not names or wrong:
            fail('{}: sequence {} names no matures, or matures the miRNA features lack or of another sequence: {}'.format(matures, seq, wrong or ids))
        listed.update(names)
    flag = ((kinds == 'mature') & sequences.isin(set(table['sequence']))).to_numpy(dtype=bool)
    if set(mvar.index[flag]) != listed:
        fail('{}: matures of these sequences are not listed: {}'.format(matures, sorted(set(mvar.index[flag]) - listed)[:5]))
    with open(reads, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    n = len(LOW_COMPLEXITY_READS)
    if not rows or tuple(rows[0][:n]) != tuple(LOW_COMPLEXITY_READS):
        fail('{}: expected the columns {}, then the samples'.format(reads, ', '.join(LOW_COMPLEXITY_READS)))
    header = rows[0][n:]
    if len(set(header)) != len(header) or set(header) != set(samples):
        fail('{}: the samples must be the object\'s, each once: {}'.format(reads, header[:5]))
    ragged = next((i for i, row in enumerate(rows[1:], 2) if len(row) != len(rows[0])), None)
    if ragged:
        fail('{}: line {} has {} fields, the header has {}'.format(reads, ragged, len(rows[ragged - 1]), len(rows[0])))
    column = {sample: n + header.index(sample) for sample in samples}
    counted, out, pairs = set(mvar.index[((kinds == 'mature') & (mvar['counted_in'].astype(str) == 'all')).to_numpy()]), [], set()
    for i, row in enumerate(rows[1:], 2):
        if row[1] not in counted:
            fail('{}: line {}: {} is not a mature the route counts reads under'.format(reads, i, row[1]))
        if (row[0], row[1]) in pairs:
            fail('{}: line {}: read {} on {} has an earlier row'.format(reads, i, row[0], row[1]))
        pairs.add((row[0], row[1]))
        for sample in samples:
            try:
                count = float(row[column[sample]])
            except ValueError:
                count = float('nan')
            if not math.isfinite(count) or count < 0:
                fail('{}: line {}: counts must be non-negative numbers'.format(reads, i))
            if count:
                out.append(row[:n] + [sample, count])
    frame = pd.DataFrame(out, columns=list(LOW_COMPLEXITY_COLUMNS))
    try:
        frame = frame.astype({c: {int: 'int64', float: 'float64', str: str}[k] for c, k in LOW_COMPLEXITY_COLUMNS.items()})
    except ValueError:
        fail('{}: {} must be integers'.format(reads, ', '.join(c for c, k in LOW_COMPLEXITY_READS.items() if k is int)))
    return flag, frame


def counts_of(table, column, path):
    values = pd.to_numeric(table[column], errors='coerce').to_numpy(dtype='float64')
    if not np.isfinite(values).all() or (values < 0).any():
        fail('{}: {} must be non-negative numbers'.format(path, column))
    return values


def positions(values, index, path, what):
    """The positions of `values` in `index`; stops on a value it lacks."""
    found = pd.Index(index).get_indexer(values)
    if (found < 0).any():
        fail('{}: {} not in {}'.format(path, sorted(set(np.asarray(values)[found < 0]))[:5], what))
    return found


def read_totals(path, samples):
    """mod['classes'] from the route's totals.tsv: var (class, part) in the file's order, named `<class>` or
    `<class>|<part>`, and X, samples by rows. Every sample has the same rows; the file names no other sample."""
    table = read_v1(path, TOTALS_COLUMNS)
    table['count'] = counts_of(table, 'count', path)
    if (table['class'] == '').any():
        fail('{}: a row without a class'.format(path))
    positions(table['sample'].unique(), samples, path, 'the samples of the mirGFF3')
    groups = dict(list(table.groupby('sample', sort=False)))
    rows, X = None, None
    for i, sample in enumerate(samples):
        if sample not in groups:
            fail('{}: no classes for sample {}'.format(path, sample))
        part = groups[sample]
        keys = list(zip(part['class'], part['part']))
        if len(set(keys)) != len(keys):
            fail('{}: sample {} has a class row twice'.format(path, sample))
        if rows is None:
            rows, X = keys, np.zeros((len(samples), len(keys)), dtype='float64')
        elif set(keys) != set(rows):
            fail('{}: sample {} has other class rows than sample {}'.format(path, sample, samples[0]))
        values = dict(zip(keys, part['count']))
        X[i] = [values[k] for k in rows]
    var = pd.DataFrame({'class': [c for c, _ in rows], 'part': [p for _, p in rows]},
                       index=[c if not p else '{}|{}'.format(c, p) for c, p in rows])
    return var, X


def read_ncrna(features, counts, samples):
    """mod['ncrna'] from the route's features.tsv and counts.tsv: var in the feature table's order, X sparse."""
    table = read_v1(features, ('feature_id',) + tuple(NCRNA_COLUMNS))
    if table['feature_id'].duplicated().any():
        fail('{}: duplicate features {}'.format(features, sorted(set(table['feature_id'][table['feature_id'].duplicated()]))[:5]))
    var = table.set_index('feature_id')[list(NCRNA_COLUMNS)]
    var.index.name = None
    cells = read_v1(counts, ('sample', 'feature_id', 'count'))
    if cells.duplicated(['sample', 'feature_id']).any():
        fail('{}: a feature counted twice in a sample'.format(counts))
    X = sp.csr_matrix((counts_of(cells, 'count', counts),
                       (positions(cells['sample'], samples, counts, 'the samples of the mirGFF3'),
                        positions(cells['feature_id'], var.index, counts, features))),
                      shape=(len(samples), len(var)), dtype='float64')
    return var, X


def read_trf(path, ncrna_var, samples):
    """mod['trf'] from the route's trf.tsv: a row per tRNA feature and fragment type, named `<feature>|<type>`, in the
    ncRNA features' order; X the fragments' counts, layers['absolute'] each read in full on every unit it has."""
    cells = read_v1(path, ('sample', 'feature_id', 'fragment_type', 'count', 'absolute'))
    if (cells['fragment_type'] == '').any():
        fail('{}: a row without a fragment type'.format(path))
    if cells.duplicated(['sample', 'feature_id', 'fragment_type']).any():
        fail('{}: a fragment type counted twice in a sample'.format(path))
    order = positions(cells['feature_id'], ncrna_var.index, path, 'the ncRNA features')
    units = sorted(set(zip(order, cells['fragment_type'])))
    var = pd.DataFrame({'ncrna': [ncrna_var.index[f] for f, _ in units], 'fragment_type': [t for _, t in units]},
                       index=['{}|{}'.format(ncrna_var.index[f], t) for f, t in units])
    rows = positions(cells['sample'], samples, path, 'the samples of the mirGFF3')
    cols = var.index.get_indexer(['{}|{}'.format(ncrna_var.index[f], t) for f, t in zip(order, cells['fragment_type'])])
    matrix = lambda column: sp.csr_matrix((counts_of(cells, column, path), (rows, cols)), shape=(len(samples), len(var)), dtype='float64')
    return var, matrix('count'), matrix('absolute')


def read_spikein_sets(sets):
    """{spike-in: [set, sequence]} of the project's spike-in sets, [(set, FASTA)] in their order: named by the header
    up to the first whitespace and in upper-case DNA (U as T), as the bowtie spike-in filter reads them
    (spikein_bowtie.py fasta)."""
    out = {}
    for label, path in sets:
        name = None
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if line.startswith('>'):
                    if not line[1:].split():
                        fail('{}: a record without a name'.format(path))
                    name = line[1:].split()[0]
                    if name in out or name == AMBIGUOUS:
                        fail('{}: spike-in {!r} is in the sets twice'.format(path, name))
                    out[name] = [label, '']
                elif line:
                    if name is None:
                        fail('{}: not a FASTA file (sequence before the first header)'.format(path))
                    out[name][1] += line.upper().replace('U', 'T')
    if not out:
        fail('the spike-in sets have no records: {}'.format(', '.join(path for _, path in sets)))
    return out


def read_spikeins(path, sets, samples):
    """mod['spikein'] from a table of spike-in reads (spikein_bowtie.py's matrix, unitas_ncrna.py --spikeins): a row
    per spike-in of `sets` (read_spikein_sets()) in their order, then AMBIGUOUS; a column per sample of the object.
    The first column is the spike-ins by position, so a sample may be called `spikein` (#647 review)."""
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    if not rows or rows[0][:1] != ['spikein']:
        fail('{}: not a spike-in table (a header of spikein, then the samples)'.format(path))
    header = rows[0][1:]
    twice = sorted({c for c in header if header.count(c) > 1})
    if twice:
        fail('{}: samples named twice: {}'.format(path, twice))
    ragged = next((n for n, row in enumerate(rows[1:], 2) if len(row) != len(rows[0])), None)
    if ragged:
        fail('{}: line {} has {} fields, the header has {}'.format(path, ragged, len(rows[ragged - 1]), len(rows[0])))
    names, listed = list(sets) + [AMBIGUOUS], [row[0] for row in rows[1:]]
    if listed != names:
        fail('{}: the rows must be the spike-ins of the sets in their order, then {}; got {}'.format(path, AMBIGUOUS, listed[:5]))
    extra, absent = [c for c in header if c not in samples], [s for s in samples if s not in header]
    if extra:
        fail('{}: samples the mirGFF3 lacks: {}'.format(path, extra[:5]))
    if absent:
        fail('{}: no column for samples {}'.format(path, absent[:5]))
    table = pd.DataFrame([row[1:] for row in rows[1:]], columns=header, dtype=str)
    var = pd.DataFrame({'set': [sets[n][0] for n in sets] + [''], 'sequence': [sets[n][1] for n in sets] + ['']}, index=names)
    return var, np.vstack([counts_of(table, sample, path) for sample in samples])


def length_name(kind, row, length):
    return '{}|{}|{}'.format(kind, row, length)


def read_lengths(path, samples, cvar, spikein_path=None):
    """mod['lengths'] from a route's length table (LENGTH_INPUT) and, with `spikein_path`, the spike-in filter's, which
    gives the spike-in row and only it (the route's then has none): var (kind, row, length), the class rows in
    mod['classes'] order (`cvar`), then the families in FAMILY_NAMES order, each by length; X sparse. Stops on a kind,
    row, length, sample or count the object cannot have, and on a cell given twice."""
    cells, class_rows = {}, {c: i for i, c in enumerate(cvar.index)}
    for source in [path] + ([spikein_path] if spikein_path else []):
        table = read_v1(source, LENGTH_INPUT)
        kinds, rows = table['kind'], table['row']
        if (~kinds.isin(LENGTH_KINDS)).any():
            fail('{}: kind must be {}, got {}'.format(source, ' or '.join(LENGTH_KINDS), sorted(set(kinds[~kinds.isin(LENGTH_KINDS)]))[:5]))
        known = np.where(kinds == 'class', rows.isin(list(class_rows)), rows.isin(FAMILY_NAMES))
        if not known.all():
            fail("{}: rows neither of mod['classes'] nor a misc ncRNA family: {}".format(source, sorted(set(rows[~known]))[:5]))
        spikein = ((kinds == 'class') & (rows == SPIKEIN_CLASS)).to_numpy()
        if spikein_path and (spikein.any() if source == path else not spikein.all()):
            fail('{}: the spike-in row\'s lengths come from the spike-in filter\'s table ({}), and only they'.format(source, spikein_path))
        if (~table['length'].str.fullmatch('[1-9][0-9]*')).any():
            fail('{}: lengths must be positive whole numbers, got {}'.format(source, sorted(set(table['length'][~table['length'].str.fullmatch('[1-9][0-9]*')]))[:5]))
        reads = counts_of(table, 'reads', source)
        at = positions(table['sample'], samples, source, 'the samples of the mirGFF3')
        for i, kind, row, length, n in zip(at, kinds, rows, table['length'].astype(int), reads):
            if (i, kind, row, length) in cells:
                fail('{}: {} {} at length {} of sample {} twice'.format(source, kind, row, length, samples[i]))
            cells[(i, kind, row, length)] = n
    order = lambda k: (LENGTH_KINDS.index(k[0]), class_rows[k[1]] if k[0] == 'class' else FAMILY_NAMES.index(k[1]), k[2])  # noqa: E731
    keys = sorted({key[1:] for key in cells}, key=order)
    column = {k: j for j, k in enumerate(keys)}
    var = pd.DataFrame({'kind': [k for k, _, _ in keys], 'row': [r for _, r, _ in keys],
                        'length': np.array([n for _, _, n in keys], dtype='int64')}, index=[length_name(*k) for k in keys])
    X = sp.csr_matrix((np.array(list(cells.values()), dtype='float64'),
                       ([key[0] for key in cells], [column[key[1:]] for key in cells])), shape=(len(samples), len(keys)), dtype='float64')
    return var, X


def read_features(path):
    var = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False).set_index('mirna_id')
    var.index.name = None
    absent = [c for c in list(MIRNA_COLUMNS) + ['route_reads'] if c not in var.columns and c != 'counted_in']
    if absent:
        fail('{}: no columns {}'.format(path, absent))
    if var.index.duplicated().any():
        fail('{}: duplicate miRNA features {}'.format(path, sorted(set(var.index[var.index.duplicated()]))[:5]))
    if set(var['route_reads']) - {'True', 'False'}:
        fail('{}: route_reads must be True or False'.format(path))
    var['counted_in'] = [counted_in(k, r == 'True') for k, r in zip(var['kind'], var['route_reads'])]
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
        errors.append('mirna: from a miRBase reference, every mature has its miRBase name, its miRBase accession equal to its accession, '
                      'and every feature its miRBase hairpins')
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


def window_errors(window, placed):
    """The contract's rules for uns['placement_window'] (mirgff3.WINDOW_KEYS, each a non-negative integer, not a
    Boolean) and the placed isomiR rows, whose signed-integer variant fields must lie inside it."""
    fields = ['iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv']
    if not isinstance(window, collections.abc.Mapping) or set(window) != set(mirgff3.WINDOW_KEYS) or \
            not all(isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_)) and v >= 0 for v in window.values()):
        return ["uns['placement_window'] must record {} as non-negative integers".format(', '.join(mirgff3.WINDOW_KEYS))]
    if not all(pd.api.types.is_signed_integer_dtype(placed[c]) for c in fields):  # unsigned would wrap in int64
        return ['isomir: the variant fields {} must be signed integers'.format(', '.join(fields))]
    if placed[fields].isna().any().any():
        return []  # reported as missing variant fields
    offset, added, snv = (int(window[k]) for k in mirgff3.WINDOW_KEYS)
    values = {c: placed[c].to_numpy(dtype='int64') for c in fields}  # signed bounds, no abs(): no overflow at the minimum
    if any(((values[c] < -offset) | (values[c] > offset)).any() for c in ('iso_5p', 'iso_3p')) or \
            ((values['iso_add3p'] < 0) | (values['iso_add3p'] > added)).any() or ((values['iso_snv'] < 0) | (values['iso_snv'] > snv)).any():
        return ["isomir: a placed row lies outside uns['placement_window']"]
    return []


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


def build(gff, features, sample_info, totals, ncrna_features, ncrna_counts, trf, reference, route, loci=None, *, hairpins,
          mirna_loci=None, genome=None, spikein_counts=None, spikein_sets=(), spikein_prefiltered=False, low_complexity=None,
          lengths=None, spikein_lengths=None):
    """The object; `trf` is None for a route without tRNA fragments, `loci` for one that records no loci; `hairpins` is
    the route's table of the hairpins its reads are placed on; `mirna_loci` the genome loci of its matures (a miRBase
    reference), with `genome` = (assembly, gene annotation) they are on. `spikein_counts`, the spike-in reads of the
    project's spike-in sets ([(set, FASTA)], in order), gives mod['spikein']: counted by the route, whose totals have
    their spike-in row, or, `spikein_prefiltered`, by the spike-in filter before it, which adds the spike-in row (#574).
    `low_complexity`, (matures, reads) of unitas_low_complexity.py, gives mod['mirna'].var['low_complexity'] and
    uns['low_complexity'] for a route whose low-complexity filter removes reads before its miRNA search (#559).
    `lengths`, the route's reads by length (LENGTH_INPUT), gives mod['lengths'] (#666); with spike-ins counted before the
    route, `spikein_lengths`, the spike-in filter's, gives the spike-in row's."""
    import anndata as ad
    import mudata

    try:
        header, samples, rows = mirgff3.read(gff)
    except ValueError as error:  # names the file and line
        fail(str(error))
    # The window the reads were placed in (the mirGFF3 header's record): it bounds the offsets and tails a placed row can
    # have, and decides which reads are beyond_limits, so an analysis of the variant fields needs it.
    try:
        window = mirgff3.window(header)
    except ValueError as error:
        fail('{}: {}'.format(gff, error))
    if not samples:
        fail('{}: no samples'.format(gff))
    obs = sample_obs(sample_info, samples)
    cvar, cx = read_totals(totals, samples)
    if spikein_counts:
        svar, sx = read_spikeins(spikein_counts, read_spikein_sets(spikein_sets), samples)
        if spikein_prefiltered:  # removed before the route: its totals lack them; their row goes before no annotation
            if (cvar['class'] == SPIKEIN_CLASS).any():
                fail('{}: a spike-in row, but the spike-ins were counted before the route (--spikein-prefiltered)'.format(totals))
            at = next((i for i, c in enumerate(cvar['class']) if c == NO_ANNOTATION), len(cvar))
            cvar = pd.concat([cvar.iloc[:at], pd.DataFrame({'class': [SPIKEIN_CLASS], 'part': ['']}, index=[SPIKEIN_CLASS]), cvar.iloc[at:]])
            cx = np.insert(cx, at, sx.sum(axis=1), axis=1)
    if (spikein_lengths is not None) != bool(lengths and spikein_counts and spikein_prefiltered):
        fail('the read lengths of spike-ins counted before the route (--spikein-prefiltered) come from the spike-in '
             'filter (--spikein-lengths), beside the route\'s (--lengths), and only then')
    if lengths:
        lvar, lx = read_lengths(lengths, samples, cvar, spikein_lengths)
    nvar, nx = read_ncrna(ncrna_features, ncrna_counts, samples)
    mvar = read_features(features)
    if low_complexity:
        mvar[LOW_COMPLEXITY], removed = read_low_complexity(*low_complexity, mvar, samples)
    ivar = isomir_var(rows)
    cells = [(j, i, c) for i, r in enumerate(rows) for j, c in r['counts'].items()]
    counts = sp.csr_matrix((np.array([c for _, _, c in cells], dtype='float64'), ([j for j, _, _ in cells], [i for _, i, _ in cells])),
                           shape=(len(samples), len(rows)), dtype='float64')
    names = encode_column_names(obs)
    isomir = ad.AnnData(X=counts, obs=obs.copy(), var=ivar)
    if loci is not None:
        isomir.uns['loci'] = read_loci(loci)
    layers = layer_sums(isomir, mvar.index)
    hairpin_table = read_hairpins(hairpins)
    loci_table = read_mirna_loci(mirna_loci) if mirna_loci is not None else None
    try:
        geometry = reference_geometry(mvar, hairpin_table, loci_table, window['max_offset'])
    except ValueError as error:
        fail('{}: {}'.format(hairpins, error))
    mvar = pd.concat([mvar[list(MIRNA_COLUMNS)], geometry, mvar.drop(columns=list(MIRNA_COLUMNS))], axis=1)
    mirna = ad.AnnData(X=layers[mirgff3.DEFAULT_LAYER].copy(), obs=obs.copy(), var=mvar, layers=layers)
    mirna.uns['hairpins'] = hairpin_table
    if loci_table is not None:
        mirna.uns['mirna_loci'] = loci_table
    if low_complexity:
        mirna.uns[LOW_COMPLEXITY] = removed
    mods = {'mirna': mirna, 'isomir': isomir, 'classes': ad.AnnData(X=cx, obs=obs.copy(), var=cvar),
            'ncrna': ad.AnnData(X=nx, obs=obs.copy(), var=nvar)}
    if trf is not None:
        tvar, tx, absolute = read_trf(trf, nvar, samples)
        mods['trf'] = ad.AnnData(X=tx, obs=obs.copy(), var=tvar, layers={'absolute': absolute})
    if spikein_counts:
        mods['spikein'] = ad.AnnData(X=sx, obs=obs.copy(), var=svar)
        mods['spikein'].uns['counted_by'] = COUNTED_BY[bool(spikein_prefiltered)]
    if lengths:
        mods['lengths'] = ad.AnnData(X=lx, obs=obs.copy(), var=lvar)
    with open(reference, newline='') as fh:
        ref = dict(line.rstrip('\n').split('\t')[:2] for line in list(fh)[1:] if line.strip())
    mdata = mudata.MuData(mods)
    mdata.obs = obs.copy()
    mdata.uns['contract'] = {'name': 'smallrna MuData', 'version': CONTRACT_VERSION, 'document': 'smallrna/docs/anndata-contract.md'}
    mdata.uns['route'] = route
    # The miRNA reference the names come from; the rest of the route's reference record is provenance, kept elsewhere.
    missing = [k for k in ('mirna_database', 'mirna_release') if not ref.get(k)]
    if missing:
        fail('{}: no {}'.format(reference, ', '.join(missing)))
    mdata.uns['reference'] = {'mirna_database': ref['mirna_database'], 'mirna_release': ref['mirna_release']}
    if (mirna_loci is None) != (genome is None):
        fail('the genome loci of the matures need the genome assembly and gene annotation they are on, and those the loci')
    if (mirna_loci is not None) != (ref['mirna_database'] == 'mirbase'):
        fail('the genome loci of the matures (--mirna-loci) come with a miRBase reference, and only with one; the '
             'reference is {}'.format(ref['mirna_database']))
    if genome is not None:
        mdata.uns['reference'].update(zip(('genome_assembly', 'gene_annotation'), genome))
    mdata.uns['mirna_layers'] = dict(mirgff3.LAYER_RULES)
    mdata.uns['mirna_default_layer'] = mirgff3.DEFAULT_LAYER
    mdata.uns['placement_window'] = window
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


def close(a, b):
    """Counts agree: within 1e-6 absolute plus 1e-9 relative (sums of exact decimals in another order)."""
    return np.allclose(np.asarray(a, dtype=float), np.asarray(b, dtype=float), rtol=1e-9, atol=1e-6)


def below(x, tolerance):
    """Whether a sparse matrix has a value below -tolerance (its implicit zeros are not)."""
    return x.nnz > 0 and x.min() < -tolerance


def above(x, tolerance):
    """Whether a sparse matrix has a value above tolerance (its implicit zeros are not)."""
    return x.nnz > 0 and x.max() > tolerance


def level_errors(mdata):
    """The contract's rules between the classes, the isomiRs, the ncRNA features and the tRNA fragments."""
    errors = []
    classes, ncrna = mdata.mod['classes'], mdata.mod['ncrna']
    cvar, nvar = classes.var[list(CLASSES_COLUMNS)].astype(str), ncrna.var[list(NCRNA_COLUMNS)].astype(str)
    if list(classes.var_names) != [c if not p else '{}|{}'.format(c, p) for c, p in zip(cvar['class'], cvar['part'])] or \
            (cvar['class'] == '').any():
        errors.append("classes: var_names must be <class>, or <class>|<part> with a part")
    cx = _dense(classes.X)
    mirna_class = (cvar['class'] == MIRNA_CLASS).to_numpy()
    isomirs = np.asarray(mdata.mod['isomir'].X.sum(axis=1), dtype=float).ravel()
    if not mirna_class.any() or not close(isomirs, cx[:, mirna_class].sum(axis=1)):
        errors.append("classes: the miRNA class must equal the sum of mod['isomir'].X")
    if (~nvar['compartment'].isin(COMPARTMENTS)).any():
        errors.append("ncrna: var['compartment'] must be {}".format(' or '.join(COMPARTMENTS)))
    if list(ncrna.var_names) != ['{}|{}'.format(c, g or n) for c, g, n in zip(nvar['class'], nvar['gene_id'], nvar['name'])] or \
            ((nvar['gene_id'] == '') & (nvar['name'] == '')).any():
        errors.append("ncrna: var_names must be <class>|<gene_id>, or <class>|<name> without a gene ID")
    # Each class and compartment of the features is a classes row, which their counts add up to; a classes row with a
    # compartment as its part has features (zero without).
    row = {(c, p): i for i, (c, p) in enumerate(zip(cvar['class'], cvar['part']))}
    members = collections.defaultdict(list)
    for j, key in enumerate(zip(nvar['class'], nvar['compartment'])):
        members[key].append(j)
    lacking = sorted(set(members) - set(row))
    if lacking:
        errors.append('ncrna: features of class and compartment that mod[\'classes\'] lacks: {}'.format(lacking[:5]))
    nx = sp.csc_matrix(ncrna.X)
    unequal = sorted(key for key in set(row) & (set(members) | {k for k in row if k[1] in COMPARTMENTS})
                     if not close(np.asarray(nx[:, members.get(key, [])].sum(axis=1)).ravel(), cx[:, row[key]]))
    if unequal:
        errors.append("ncrna: the features' counts must add up to their class and compartment in mod['classes']: {}".format(unequal[:5]))
    if 'trf' in mdata.mod:
        trf = mdata.mod['trf']
        tvar = trf.var[list(TRF_COLUMNS)].astype(str)
        if list(trf.var_names) != ['{}|{}'.format(f, t) for f, t in zip(tvar['ncrna'], tvar['fragment_type'])] or (tvar['fragment_type'] == '').any():
            errors.append("trf: var_names must be <ncrna feature>|<fragment type>")
        parent = ncrna.var_names.get_indexer(tvar['ncrna'])
        if (parent < 0).any():
            errors.append("trf: var['ncrna'] not in the ncrna features: {}".format(sorted(set(tvar['ncrna'][parent < 0]))[:5]))
            return errors
        trna = (nvar['class'] == TRNA_CLASS).to_numpy()
        if not trna[parent].all():
            errors.append("trf: var['ncrna'] must be tRNA features: {}".format(sorted(set(tvar['ncrna'][~trna[parent]]))[:5]))
        absolute = trf.layers['absolute'] if 'absolute' in trf.layers else None
        if absolute is None or absolute.dtype != np.float64 or not sp.issparse(absolute):
            errors.append("trf: layers['absolute'] must be sparse float64")
        elif not np.isfinite(absolute.data).all() or below(sp.csr_matrix(absolute) - sp.csr_matrix(trf.X), 1e-9):
            errors.append("trf: layers['absolute'] must be finite and at least X")
        # every tRNA feature, with or without fragment rows: its fragments (none: zero) add up to its count
        group = sp.csr_matrix((np.ones(len(parent)), (np.arange(len(parent)), parent)), shape=(len(parent), ncrna.n_vars))
        sums = (sp.csr_matrix(trf.X) @ group).tocsc()[:, trna]
        counts = nx[:, trna]
        if above(abs(sums - counts) - 1e-9 * abs(counts), 1e-6):
            errors.append("trf: every tRNA feature's fragments must add up to its count in mod['ncrna']")
    return errors


def low_complexity_errors(mdata):
    """The contract's rules for mod['mirna'].var['low_complexity'] and uns['low_complexity'] (#559): both or neither;
    a Boolean flag on matures only; the table's columns, its features counted matures, its samples the object's, its counts
    positive and one per read and sample, one placement per read and feature, on a hairpin of the feature and inside
    uns['placement_window']; a read on the same features in every sample, `hits` of them; per sample, the distinct
    reads add up to at most the classes' low_complexity row."""
    mirna, classes = mdata.mod['mirna'], mdata.mod['classes']
    flag, table = mirna.var.get(LOW_COMPLEXITY), mirna.uns.get(LOW_COMPLEXITY)
    if flag is None and table is None:
        return []
    if flag is None or table is None:
        return ["mirna: var['low_complexity'] and uns['low_complexity'] come both or neither"]
    if flag.dtype != bool:
        return ["mirna: var['low_complexity'] must be Boolean"]
    errors = []
    if (flag.to_numpy() & (mirna.var['kind'].astype(str) != 'mature').to_numpy()).any():
        errors.append("mirna: var['low_complexity'] flags matures only")
    if not isinstance(table, pd.DataFrame) or list(table.columns) != list(LOW_COMPLEXITY_COLUMNS):
        return errors + ["mirna: uns['low_complexity'] must be a table of {}".format(', '.join(LOW_COMPLEXITY_COLUMNS))]
    if table.isna().any().any():
        return errors + ["mirna: uns['low_complexity'] has missing values"]
    names, samples = table['mirna'].astype(str), table['sample'].astype(str)
    counted = set(mirna.var_names[((mirna.var['kind'].astype(str) == 'mature') & (mirna.var['counted_in'].astype(str) == 'all')).to_numpy()])
    if not set(names) <= counted:
        errors.append("mirna: uns['low_complexity'] must name matures the route counts reads under (counted_in all): {}".format(
            sorted(set(names) - counted)[:5]))
    if not set(samples) <= set(mdata.obs_names):
        errors.append("mirna: uns['low_complexity'] names samples the object lacks")
    counts = pd.to_numeric(table['count'], errors='coerce').to_numpy(dtype=float)
    if not np.isfinite(counts).all() or (counts <= 0).any():
        return errors + ["mirna: uns['low_complexity'] counts must be positive numbers"]
    keys = pd.DataFrame({'read': table['read'].astype(str), 'mirna': names, 'sample': samples, 'count': counts})
    if keys.duplicated(['read', 'mirna', 'sample']).any() or (keys.groupby(['read', 'sample'])['count'].nunique() > 1).any():
        errors.append("mirna: uns['low_complexity'] must have one row per read, feature and sample, and one count per read and sample")
    if table[list(LOW_COMPLEXITY_READS)].astype(str).drop_duplicates().duplicated(['read', 'mirna']).any():
        errors.append("mirna: uns['low_complexity'] must place a read on a feature one way in every sample")
    if len(table):
        per = pd.DataFrame({'read': keys['read'], 'sample': samples, 'mirna': names, 'hits': pd.to_numeric(table['hits'], errors='coerce')})
        g = per.groupby(['read', 'sample']).agg(n=('mirna', 'size'), low=('hits', 'min'), high=('hits', 'max'),
                                                features=('mirna', lambda m: ','.join(sorted(m))))
        if ((g['n'] != g['low']) | (g['low'] != g['high'])).any() or (g.groupby(level='read')['features'].nunique() > 1).any():
            errors.append("mirna: uns['low_complexity'] must list a read on the same features in every sample, `hits` of them")
    holders = {k: set(str(h).split(',')) for k, h in zip(mirna.var_names, mirna.var['hairpins'].astype(str))}
    if any(h not in holders.get(m, ()) for m, h in set(zip(names, table['hairpin'].astype(str)))):
        errors.append("mirna: uns['low_complexity'] places a read on a hairpin that does not hold its feature")
    if window_errors(mdata.uns.get('placement_window'), table):
        errors.append("mirna: uns['low_complexity'] variant fields must be signed integers inside uns['placement_window']")
    rows = np.flatnonzero((classes.var['class'].astype(str) == LOW_COMPLEXITY).to_numpy())
    if len(rows) != 1:
        return errors + ["mirna: uns['low_complexity'] needs the classes' low_complexity row"]
    total = _dense(classes.X)[:, rows[0]]
    per = keys.drop_duplicates(['read', 'sample']).groupby('sample')['count'].sum()
    over = [s for s, v in per.items() if s in mdata.obs_names and v > total[mdata.obs_names.get_loc(s)] + 1e-6]
    if over:
        errors.append("mirna: uns['low_complexity'] holds more reads than the classes' low_complexity row in {}".format(over[:5]))
    return errors


def spikein_errors(mdata):
    """mod['spikein'] and the spike-in row of mod['classes']: either both or neither. A feature per spike-in, with its
    set and DNA sequence, then AMBIGUOUS without them; per sample they add up to the spike-in row; uns['counted_by']
    says who counted them (COUNTED_BY)."""
    cvar = mdata.mod['classes'].var[list(CLASSES_COLUMNS)].astype(str)
    rows = np.flatnonzero((cvar['class'] == SPIKEIN_CLASS).to_numpy())
    if 'spikein' not in mdata.mod:
        return ["classes: a spike-in row needs mod['spikein']"] if len(rows) else []
    errors = []
    spikein = mdata.mod['spikein']
    var = spikein.var[list(SPIKEIN_COLUMNS)].astype(str)
    names = list(spikein.var_names)
    if names.count(AMBIGUOUS) != 1 or names[-1] != AMBIGUOUS or len(names) < 2:
        errors.append('spikein: at least one spike-in, then {} as the last feature and only there'.format(AMBIGUOUS))
    else:
        if len(names) == 2 and _dense(spikein.X)[:, -1].any():
            errors.append('spikein: with one spike-in, no read can be on several ({} must be zero)'.format(AMBIGUOUS))
        spikes = var.iloc[:-1]
        if (spikes['set'] == '').any() or not spikes['sequence'].str.fullmatch(SPIKEIN_SEQUENCE).all() or (var.iloc[-1] != '').any():
            errors.append('spikein: every spike-in must have its set and a DNA sequence (IUPAC codes allowed), and {} '
                          'neither'.format(AMBIGUOUS))
    if spikein.uns.get('counted_by') not in COUNTED_BY:
        errors.append("spikein: uns['counted_by'] must be {}".format(' or '.join(COUNTED_BY)))
    if len(rows) != 1 or cvar['part'].iloc[rows[0]] != '':
        errors.append("classes: with mod['spikein'], one spike-in row, without a part")
    elif not close(_dense(spikein.X).sum(axis=1), _dense(mdata.mod['classes'].X)[:, rows[0]]):
        errors.append("spikein: the spike-ins must add up to the spike-in row of mod['classes']")
    return errors


def lengths_errors(mdata):
    """mod['lengths'], when present (#666): features named `<kind>|<row>|<length>` in the writer's order (the class rows
    of mod['classes'] in its order, then the misc ncRNA families in FAMILY_NAMES order, each by length), lengths of 1 or
    more. Per sample, each class row's lengths add up to it in mod['classes'] (every row, zero ones included), each
    family's to misc_rna_families.tsv (delivered_misc_rna_families), and at each length the families to the misc ncRNA
    class rows."""
    if 'lengths' not in mdata.mod:
        return []
    lengths, classes = mdata.mod['lengths'], mdata.mod['classes']
    var = lengths.var
    kinds, rows = var['kind'].astype(str).to_numpy(), var['row'].astype(str).to_numpy()
    # the stored column itself must be whole numbers: a cast would truncate 22.5 to 22
    if not pd.api.types.is_integer_dtype(var['length'].dtype):
        return ["lengths: var['length'] must be an integer column, got {}".format(var['length'].dtype)]
    try:
        sizes = var['length'].to_numpy(dtype='int64')
    except (TypeError, ValueError):
        return ["lengths: var['length'] must be whole numbers"]
    class_rows = {c: i for i, c in enumerate(classes.var_names)}
    if not set(kinds) <= set(LENGTH_KINDS) or (sizes < 1).any() or \
            not all(r in class_rows if k == 'class' else r in FAMILY_NAMES for k, r in zip(kinds, rows)):
        return ["lengths: kind must be class (a row of mod['classes']) or family (a misc ncRNA family), the length 1 or more"]
    keys = [(LENGTH_KINDS.index(k), class_rows[r] if k == 'class' else FAMILY_NAMES.index(r), n) for k, r, n in zip(kinds, rows, sizes)]
    if list(lengths.var_names) != [length_name(k, r, n) for k, r, n in zip(kinds, rows, sizes)] or \
            any(a >= b for a, b in zip(keys, keys[1:])):
        return ['lengths: features must be <kind>|<row>|<length>, once each, the class rows in the order of mod[\'classes\'], '
                'then the families, each by length']
    errors = []
    X = sp.csr_matrix(lengths.X)
    is_class, is_family = kinds == 'class', kinds == 'family'
    to = lambda pick, n, index: sp.csr_matrix((np.ones(int(pick.sum())), (np.flatnonzero(pick), index)), shape=(len(kinds), n))  # noqa: E731
    by_class = _dense(X @ to(is_class, len(class_rows), [class_rows[r] for r in rows[is_class]]))
    wrong = [c for j, c in enumerate(classes.var_names) if not close(by_class[:, j], _dense(classes.X)[:, j])]
    if wrong:
        errors.append("lengths: the lengths of {} do not add up to mod['classes']".format(wrong[:5]))
    by_family = _dense(X @ to(is_family, len(FAMILY_NAMES), [FAMILY_NAMES.index(r) for r in rows[is_family]]))
    families, _ = delivered_misc_rna_families(mdata)
    wrong = [f for j, f in enumerate(FAMILY_NAMES) if not close(by_family[:, j], _dense(families)[:, j])]
    if wrong:
        errors.append('lengths: the lengths of the families {} do not add up to misc_rna_families'.format(wrong))
    misc = set(classes.var_names[(classes.var['class'].astype(str) == rna_classes_misc()).to_numpy()])
    sizes_all = sorted(set(sizes))
    at = {n: i for i, n in enumerate(sizes_all)}
    misc_rows = is_class & np.isin(rows, list(misc))
    by_length = lambda pick: _dense(X @ to(pick, len(sizes_all), [at[n] for n in sizes[pick]]))  # noqa: E731
    if not close(by_length(is_family), by_length(misc_rows)):
        errors.append('lengths: at some length the misc ncRNA families do not add up to the misc ncRNA class rows')
    return errors


def rna_classes_misc():
    """The class the misc ncRNA families divide (rna_classes.Y_RNA_CLASS)."""
    import rna_classes
    return rna_classes.Y_RNA_CLASS


def loci_errors(isomir, mirna_names):
    """mod['isomir'].uns['loci'], when present: a table of LOCI_COLUMNS, one row per read, miRNA and locus (a read and
    miRNA can have several loci), whose miRNAs are features and whose (read, miRNA) pairs are isomiRs of the modality;
    coordinates 1-based and inclusive, strand + or -."""
    loci = isomir.uns.get('loci')
    if loci is None:
        return []
    if not isinstance(loci, pd.DataFrame) or [c for c in LOCI_COLUMNS if c not in loci.columns]:
        return ["isomir: uns['loci'] must be a table with the columns {}".format(', '.join(LOCI_COLUMNS))]
    errors = []
    text = {c: loci[c].astype(object) for c in ('read', 'mirna', 'reference', 'strand')}
    if any(not all(isinstance(v, str) and v for v in values) for values in text.values()):
        errors.append("isomir: uns['loci'] must have a read, miRNA, reference and strand in every row")
    unknown = sorted(set(loci['mirna'].astype(str)) - set(mirna_names))
    if unknown:
        errors.append("isomir: uns['loci'] names miRNAs that are not features: {}".format(unknown[:5]))
    stray = sorted(set(zip(loci['read'].astype(str), loci['mirna'].astype(str))) -
                   set(zip(isomir.var['read'].astype(str), isomir.var['mirna'].astype(str))))
    if stray:
        errors.append("isomir: uns['loci'] has reads and miRNAs that are not isomiRs: {}".format(stray[:3]))
    if not (pd.api.types.is_integer_dtype(loci['start']) and pd.api.types.is_integer_dtype(loci['end'])) or \
            not ((loci['start'] >= 1) & (loci['start'] <= loci['end'])).all():
        errors.append("isomir: uns['loci'] start and end must be integers, 1 <= start <= end")
    if not loci['strand'].astype(str).isin(['+', '-']).all():
        errors.append("isomir: uns['loci'] strand must be + or -")
    if loci.duplicated(subset=list(LOCI_COLUMNS)).any():
        errors.append("isomir: uns['loci'] has a row twice")
    return errors


def hairpin_errors(mirna, isomir, database):
    """mod['mirna'].uns['hairpins']: a table of mirgff3.HAIRPIN_COLUMNS, all text, with one row for each hairpin that
    var['hairpins'] names and no other; a DNA sequence in each that holds the mature sequence of every feature on it and,
    at a placed isomiR's span, the read's templated part (with its one substitution); one MI accession per miRBase
    hairpin, miRBase hairpins on every row from miRBase and on none from MirGeneDB (`database`), and for each feature the
    pairs of its var['mirbase_hairpins'] and var['hairpin_accessions'] over its hairpins' rows; every isomiR's hairpin
    among them."""
    table, columns = mirna.uns.get('hairpins'), list(mirgff3.HAIRPIN_COLUMNS)
    if not isinstance(table, pd.DataFrame) or [c for c in columns if c not in table.columns]:
        return ["mirna: uns['hairpins'] must be a table with the columns {}".format(', '.join(columns))]
    if not all(isinstance(v, str) for v in table[columns].astype(object).to_numpy().ravel()):
        return ["mirna: uns['hairpins'] must be text in every cell (an empty string for no value)"]
    errors = []
    if (table['hairpin'] == '').any() or table['hairpin'].duplicated().any():
        errors.append("mirna: uns['hairpins'] must name each hairpin once")
    if not table['sequence'].str.fullmatch('[ACGTN]+').all():
        errors.append("mirna: uns['hairpins'] sequences must be DNA (A, C, G, T, N)")
    items = lambda s: s.split(',') if s else []  # as identifier_errors(): an empty item is an error
    names, accessions = [items(s) for s in table['mirbase_hairpins']], [items(s) for s in table['hairpin_accessions']]
    if [len(n) for n in names] != [len(a) for a in accessions] or any('' in n for n in names) or \
            not all(MI.fullmatch(a) for a_list in accessions for a in a_list):
        errors.append("mirna: uns['hairpins'] must give one MI accession per miRBase hairpin")
    if database == 'mirbase' and not all(names):
        errors.append("mirna: from a miRBase reference, every row of uns['hairpins'] names its miRBase hairpins")
    if database == 'mirgenedb' and any(names + accessions):
        errors.append("mirna: a MirGeneDB reference records no miRBase hairpins in uns['hairpins']")
    sequence = dict(zip(table['hairpin'], table['sequence']))
    named = {h for value in mirna.var['hairpins'].astype(str) for h in value.split(',') if h}
    if named - set(sequence) or set(sequence) - named:
        errors.append("mirna: uns['hairpins'] must have a row for each hairpin of var['hairpins'] and no other; missing {}, "
                      "extra {}".format(sorted(named - set(sequence))[:5], sorted(set(sequence) - named)[:5]))
    var = mirna.var[['kind', 'sequence', 'hairpins', 'mirbase_hairpins', 'hairpin_accessions']].astype(str)
    outside = [n for n, kind, mature, on in zip(mirna.var_names, var['kind'], var['sequence'], var['hairpins'])
               if kind == 'mature' and any(h in sequence and mature not in sequence[h] for h in on.split(',') if h)]
    if outside:
        errors.append("mirna: matures whose sequence is not in each of their hairpins in uns['hairpins']: {}".format(outside[:5]))
    pairs = {h: set(zip(n, a)) for h, n, a in zip(table['hairpin'], names, accessions)}
    differ = [f for f, on, n, a in zip(mirna.var_names, var['hairpins'], var['mirbase_hairpins'], var['hairpin_accessions'])
              if all(h in pairs for h in items(on)) and set().union(*(pairs[h] for h in items(on))) != set(zip(items(n), items(a)))]
    if differ:
        errors.append("mirna: features whose var['mirbase_hairpins'] and var['hairpin_accessions'] are not those of their hairpins' "
                      "rows in uns['hairpins']: {}".format(differ[:5]))
    unknown = sorted(set(isomir.var['hairpin'].astype(str)) - set(sequence))
    if unknown:
        errors.append("isomir: var['hairpin'] names hairpins without a row in mirna.uns['hairpins']: {}".format(unknown[:5]))
    placed = isomir.var[isomir.var['placement'] == mirgff3.PLACED]
    fields = placed[['iso_add3p', 'iso_snv_pos', 'iso_snv_ref', 'iso_snv_alt']]
    if not fields.isna().any().any():  # else reported as missing variant fields
        wrong = []
        for name, read, hairpin, start, added, position, ref, alt in zip(
                placed.index, placed['read'].astype(str), placed['hairpin'].astype(str), placed['start'].astype('int64'),
                fields['iso_add3p'].astype('int64'), fields['iso_snv_pos'].astype('int64'), fields['iso_snv_ref'].astype(str),
                fields['iso_snv_alt'].astype(str)):
            if hairpin not in sequence:
                continue
            templated = read[:len(read) - added] if 0 <= added < len(read) else ''
            span = sequence[hairpin][start - 1:start - 1 + len(templated)] if start >= 1 else ''
            if position:  # the hairpin base there is iso_snv_ref, the read base iso_snv_alt, the rest is equal
                k = position - 1
                same = 0 <= k < len(templated) == len(span) and span[k] == ref and templated[k] == alt and \
                    span[:k] == templated[:k] and span[k + 1:] == templated[k + 1:]
            else:
                same = templated != '' and span == templated
            if not same:
                wrong.append(name)
        if wrong:
            errors.append("isomir: placed reads whose templated part is not their hairpin's sequence in mirna.uns['hairpins'] "
                          "at their span: {}".format(wrong[:5]))
    errors += span_errors(isomir.var, sequence)
    return errors


def span_errors(var, sequence):
    """An isomiR's `start` and `end` (#700): within its hairpin (`sequence`, {hairpin: DNA}), but for a placed read's
    non-templated 3' bases, which can run past the hairpin's last base; a placed read's span is the whole read, its
    added bases included; a read without placement spans at most the read, and less only where it runs past its hairpin,
    clipped to its bases on it (mirgff3.locate()): then they match the hairpin's first or last bases exactly, or the
    read spans the whole hairpin."""
    try:
        start, end = var['start'].astype('int64').to_numpy(), var['end'].astype('int64').to_numpy()
    except (TypeError, ValueError):
        return []  # reported by the type checks
    names, reads = var['hairpin'].astype(str).to_numpy(), var['read'].astype(str).to_numpy()
    placed = (var['placement'].astype(str) == mirgff3.PLACED).to_numpy()
    added = var['iso_add3p'].fillna(0).astype('int64').to_numpy() if 'iso_add3p' in var.columns else np.zeros(len(var), dtype='int64')
    outside, partial, clipped = [], [], []
    for i, (h, read) in enumerate(zip(names, reads)):
        if h not in sequence:
            continue  # reported by hairpin_errors()
        hairpin, on = sequence[h], end[i] - start[i] + 1
        if start[i] < 1 or end[i] - (added[i] if placed[i] else 0) > len(hairpin) or on < 1 or on > len(read):
            outside.append(var.index[i])
        elif placed[i] and on != len(read):
            partial.append(var.index[i])
        elif on < len(read) and not (
                (start[i] == 1 and end[i] == len(hairpin)) or
                (start[i] == 1 and read[-on:] == hairpin[:on]) or
                (end[i] == len(hairpin) and read[:on] == hairpin[start[i] - 1:])):
            clipped.append(var.index[i])
    errors = []
    if outside:
        errors.append("isomir: rows whose start and end are not within their hairpin (a placed read's added bases aside), or span "
                      "more than the read: {}".format(outside[:5]))
    if partial:
        errors.append("isomir: placed rows whose start and end do not span the whole read: {}".format(partial[:5]))
    if clipped:
        errors.append("isomir: rows clipped to part of the read that neither match their hairpin's first or last bases "
                      "nor span the whole hairpin: {}".format(clipped[:5]))
    return errors


def geometry_errors(mirna):
    """mod['mirna'].var's GEOMETRY_COLUMNS (#704): text; empty for an arm feature. For a mature: hairpin_offsets and
    hairpin_after those of anchor() on each hairpin of var['hairpins'] in uns['hairpins'], in that order; shares_with
    other hairpins of uns['hairpins'], the same with var['hairpins'] for every feature of one sequence; and `identity`
    what mature_identity() gives from hairpin_identity() of these columns and uns['mirna_loci'], empty without that
    table. Which hairpins hold a mature's core (core_holders()) is not recomputed here: the writer finds them, and the
    tests check it."""
    var = mirna.var
    absent = [c for c in GEOMETRY_COLUMNS if c not in var.columns]
    if absent:
        return ['mirna: var lacks {}'.format(absent)]
    if not all(isinstance(v, str) for v in var[list(GEOMETRY_COLUMNS)].astype(object).to_numpy().ravel()):
        return ["mirna: var's {} must be text".format(', '.join(GEOMETRY_COLUMNS))]
    table = mirna.uns.get('hairpins')
    if not isinstance(table, pd.DataFrame) or [c for c in mirgff3.HAIRPIN_COLUMNS if c not in table.columns]:
        return []  # reported by hairpin_errors()
    sequence = dict(zip(table['hairpin'].astype(str), table['sequence'].astype(str)))
    items = hairpin_list
    columns = var[['kind', 'sequence', 'hairpins'] + list(GEOMETRY_COLUMNS)].astype(str)
    arms, anchors, shares, holding = [], [], [], {}
    for name, row in zip(columns.index, columns.itertuples(index=False)):
        if row.kind != 'mature':
            if row.hairpin_offsets or row.hairpin_after or row.identity or row.shares_with:
                arms.append(name)
            continue
        on, others = items(row.hairpins), items(row.shares_with)
        if not on or not all(h in sequence for h in on):  # an empty or unknown name (unknown: also hairpin_errors())
            anchors.append(name)
        else:
            expected = [anchor(row.sequence, sequence[h]) for h in on]
            if None in expected or row.hairpin_offsets != ','.join(str(a) for a, _ in expected) or \
                    row.hairpin_after != ','.join(str(b) for _, b in expected):
                anchors.append(name)
        if any(h not in sequence for h in others) or set(others) & set(on) or len(set(others)) < len(others) or \
                holding.setdefault(row.sequence, set(on) | set(others)) != set(on) | set(others):
            shares.append(name)
    errors = []
    if arms:
        errors.append("mirna: arm features with reference geometry in var (it is the matures'): {}".format(arms[:5]))
    if anchors:
        errors.append("mirna: var['hairpin_offsets'] and var['hairpin_after'] must give each mature's first copy in each of its "
                      "hairpins in uns['hairpins']: {}".format(anchors[:5]))
    if shares:
        errors.append("mirna: var['shares_with'] must name other hairpins of uns['hairpins'] than the mature's own, once each, the "
                      "same with var['hairpins'] for each feature of a sequence: {}".format(shares[:5]))
    loci = mirna.uns.get('mirna_loci')
    if loci is None:
        expected = {}
    elif isinstance(loci, pd.DataFrame) and not [c for c in mirgff3.MIRNA_LOCI_COLUMNS if c not in loci.columns] and not errors:
        expected = mature_identity(var, hairpin_identity(var, table['hairpin'], loci))
    else:
        return errors  # identity needs a well-formed loci table (mirna_loci_errors()) and shares_with
    wrong = [n for n, kind, value in zip(columns.index, columns['kind'], columns['identity']) if kind == 'mature' and value != expected.get(n, '')]
    if wrong:
        errors.append("mirna: var['identity'] must be {} or the reasons its hairpins are not ({}) by uns['mirna_loci'] and "
                      "var['shares_with'], and empty without uns['mirna_loci']: {}".format(IDENTIFIABLE, ', '.join(IDENTITY_REASONS), wrong[:5]))
    return errors


def mirna_loci_errors(mirna, reference):
    """mod['mirna'].uns['mirna_loci'], present exactly for a miRBase reference, with the genome assembly and gene
    annotation in uns['reference']: a table of mirgff3.MIRNA_LOCI_COLUMNS, the positions int64 and the rest text; a row
    per mature feature, miRBase hairpin and locus, once; the feature's hairpin and one of that hairpin's miRBase pairs
    in uns['hairpins']; a strand and SPAN_FROM; a hairpin span of the hairpin's length holding a mature span of the
    mature's, at an offset where the hairpin's sequence is the mature's; as many host gene names as host genes."""
    table, database = mirna.uns.get('mirna_loci'), reference.get('mirna_database')
    if table is None:
        return ["mirna: an object from miRBase needs uns['mirna_loci']"] if database == 'mirbase' else []
    if database != 'mirbase':
        return ["mirna: uns['mirna_loci'] comes with a miRBase reference only"]
    columns, integers = list(mirgff3.MIRNA_LOCI_COLUMNS), list(mirgff3.MIRNA_LOCI_INTEGERS)
    if not isinstance(table, pd.DataFrame) or [c for c in columns if c not in table.columns]:
        return ["mirna: uns['mirna_loci'] must be a table with the columns {}".format(', '.join(columns))]
    text = [c for c in columns if c not in integers]
    if any(table[c].dtype != np.int64 for c in integers) or \
            not all(isinstance(v, str) for v in table[text].astype(object).to_numpy().ravel()):
        return ["mirna: uns['mirna_loci'] must have {} as int64 and text in the other columns".format(', '.join(integers))]
    errors = []
    if not all(isinstance(reference.get(k), str) and reference.get(k).strip() for k in ('genome_assembly', 'gene_annotation')):
        errors.append("uns['reference'] must record the genome_assembly and gene_annotation of mirna.uns['mirna_loci']")
    if table.duplicated(['mirna', 'hairpin_accession', 'chromosome', 'hairpin_start', 'hairpin_end', 'strand']).any():
        errors.append("mirna: uns['mirna_loci'] must list each mature, miRBase hairpin and locus once")
    items = lambda s: s.split(',') if s else []
    var = mirna.var[['kind', 'sequence', 'hairpins']].astype(str)
    hairpins = mirna.uns.get('hairpins')
    usable = isinstance(hairpins, pd.DataFrame) and not [c for c in mirgff3.HAIRPIN_COLUMNS if c not in hairpins.columns]
    sequence = dict(zip(hairpins['hairpin'], hairpins['sequence'].astype(str))) if usable else {}
    pairs = {h: set(zip(items(str(n)), items(str(a)))) for h, n, a in
             zip(hairpins['hairpin'], hairpins['mirbase_hairpins'], hairpins['hairpin_accessions'])} if usable else {}
    unknown, foreign, misplaced = [], [], []
    for row in table.itertuples(index=False):
        if row.mirna not in var.index or var.at[row.mirna, 'kind'] != 'mature':
            unknown.append(row.mirna)
            continue
        if row.hairpin not in items(var.at[row.mirna, 'hairpins']) or \
                (usable and (row.mirbase_hairpin, row.hairpin_accession) not in pairs.get(row.hairpin, set())):
            foreign.append(row.mirna)
            continue
        mature, hairpin = var.at[row.mirna, 'sequence'], sequence.get(row.hairpin)
        offset = row.start - row.hairpin_start if row.strand == '+' else row.hairpin_end - row.end
        if not row.chromosome.strip() or row.strand not in ('+', '-') or row.span_from not in mirgff3.SPAN_FROM or \
                not 1 <= row.hairpin_start <= row.start <= row.end <= row.hairpin_end or row.end - row.start + 1 != len(mature) or \
                (usable and (row.hairpin_end - row.hairpin_start + 1 != len(hairpin) or hairpin[offset:offset + len(mature)] != mature)):
            misplaced.append(row.mirna)
    if unknown:
        errors.append("mirna: uns['mirna_loci'] names miRNAs that are not mature features: {}".format(sorted(set(unknown))[:5]))
    if foreign:
        errors.append("mirna: uns['mirna_loci'] rows whose hairpin or miRBase hairpin is not the feature's in var['hairpins'] "
                      "and uns['hairpins']: {}".format(sorted(set(foreign))[:5]))
    if misplaced:
        errors.append("mirna: uns['mirna_loci'] rows without a chromosome, strand and span_from, or whose spans do not hold the "
                      "mature's and hairpin's sequences: {}".format(sorted(set(misplaced))[:5]))
    blank = lambda value: any(not item.strip() for item in items(value))  # noqa: E731
    if any(blank(g) or blank(n) or len(items(g)) != len(items(n)) for g, n in zip(table['host_genes'], table['host_gene_names'])) or \
            any(blank(g) for g in table['mirna_genes']):
        errors.append("mirna: uns['mirna_loci'] must list as many host gene names as host genes, without empty items")
    return errors


def check(mdata):
    """The contract's rules that `mdata` breaks, as messages (empty: valid)."""
    errors = []
    mods = list(mdata.mod)
    if tuple(mods[:len(MODALITIES)]) != MODALITIES or mods[len(MODALITIES):] != [m for m in OPTIONAL_MODALITIES if m in mods[len(MODALITIES):]]:
        return ['modalities must be {}, then those of {} present, in that order; got {}'.format(
            ', '.join(MODALITIES), ', '.join(OPTIONAL_MODALITIES), mods)]
    obs_names = pd.Index(mdata.obs_names)
    if obs_names.has_duplicates or any(not str(n) for n in obs_names):
        errors.append('obs_names must be unique and non-empty')
    for name in mods:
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
        required = dict(VAR_COLUMNS, mirna=MIRNA_COLUMNS, isomir=ISOMIR_COLUMNS)[name]
        absent = [c for c in required if c not in mod.var.columns]
        if absent:
            errors.append('{}: var lacks {}'.format(name, absent))
    for column in mdata.obs.columns:
        # the sample sheet's columns are text as written (stored as categoricals once written)
        if not all(isinstance(v, str) for v in mdata.obs[column].astype(object)):
            errors.append('obs[{!r}] must hold the sample sheet as written: text, a gap an empty string'.format(column))
    for column in RESERVED_OBS:
        if column in mdata.obs.columns and (mdata.obs[column].astype(str) == '').any():
            errors.append('obs[{!r}] is reserved and, when present, has a value for every sample'.format(column))
    if errors:
        return errors

    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    for name in [n for n in mods if n in ('isomir', 'ncrna', 'trf', 'lengths')]:
        if not sp.issparse(mdata.mod[name].X):
            errors.append('{}: X must be sparse'.format(name))
    if set(mirna.var['kind']) - {'mature', 'arm'}:
        errors.append("mirna: var['kind'] must be mature or arm")
    kinds, where = mirna.var['kind'].astype(str), mirna.var['counted_in'].astype(str)
    if (~where.isin(COUNTED_IN)).any() or ((kinds == 'mature') & (where == 'all_forms')).any() or ((kinds == 'arm') & (where == 'all')).any():
        errors.append("mirna: var['counted_in'] must be all or none for a mature, all_forms or none for an arm")
    # a feature in no layer names a counted feature of its own sequence, which counts its reads (#575 review)
    sequence = dict(zip(mirna.var_names, mirna.var['sequence'].astype(str)))
    counted = set(mirna.var_names[(where != 'none').to_numpy()])
    unresolved = [n for n, s in zip(mirna.var_names[(where == 'none').to_numpy()], mirna.var['same_sequence'].astype(str)[(where == 'none').to_numpy()])
                  if not sequence[n] or not any(sequence.get(m) == sequence[n] for m in counted & set(s.split(',')))]
    if unresolved:
        errors.append("mirna: a feature counted in no layer must name, in same_sequence, the feature that counts its "
                      "sequence: {}".format(unresolved[:5]))
    if mdata.uns.get('route') == 'unitas':   # UNITAS counts matures of one sequence as one: one counted member per group (#575 review)
        groups = collections.defaultdict(list)
        for n, k, s, w in zip(mirna.var_names, kinds, mirna.var['sequence'].astype(str), where):
            if k == 'mature' and s:
                groups[s].append(w != 'none')
        several = [s for s, members in groups.items() if len(members) > 1 and sum(members) != 1]
        if several:
            errors.append('mirna: matures that share a sequence must have exactly one counted member (UNITAS counts them as '
                          'one); {} sequence(s) have none or several'.format(len(several)))
    matures = mirna.var[kinds == 'mature']
    if (matures['sequence'].astype(str) == '').any() or (matures['accession'].astype(str) == '').any():
        errors.append('mirna: a mature feature without sequence or accession')
    if (mirna.var.loc[kinds == 'arm', 'accession'].astype(str) != '').any():
        errors.append('mirna: an arm feature has an accession')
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
    errors += window_errors(mdata.uns.get('placement_window'), placed)
    errors += loci_errors(isomir, mirna.var_names)
    errors += hairpin_errors(mirna, isomir, mdata.uns.get('reference', {}).get('mirna_database'))
    errors += mirna_loci_errors(mirna, mdata.uns.get('reference', {}))
    errors += geometry_errors(mirna)
    if ((var['weight'] <= 0) | (var['weight'] > 1 + 1e-12)).any():
        errors.append("isomir: var['weight'] must be in (0, 1]")
    per_read = var.groupby('read', sort=False)
    if (per_read['mirna'].transform('size') != var['hits']).any():
        errors.append("isomir: var['hits'] must be the number of rows of the read")
    if not np.allclose(per_read['weight'].sum().to_numpy(), 1.0, rtol=0, atol=1e-9):
        errors.append("isomir: a read's weights must add up to 1")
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
    errors += level_errors(mdata)
    errors += spikein_errors(mdata)
    errors += lengths_errors(mdata)
    errors += low_complexity_errors(mdata)
    none = (mirna.var['counted_in'].astype(str) == 'none').to_numpy()
    if none.any() and _dense(mirna.layers['all_forms'])[:, none].any():
        errors.append("mirna: a feature counted in no layer (counted_in none) has counts")
    if dict(mdata.uns.get('mirna_layers', {})) != dict(mirgff3.LAYER_RULES):
        errors.append("uns['mirna_layers'] must record the layer rules")
    for key in ('contract', 'route', 'reference'):
        if key not in mdata.uns:
            errors.append('uns lacks {!r}'.format(key))
    reference = mdata.uns.get('reference', {})
    if not reference.get('mirna_database') or not reference.get('mirna_release'):
        errors.append("uns['reference'] must record mirna_database and mirna_release")
    for name, mod in mdata.mod.items():  # Bioconductor's MuData cannot read a sparse obsm (#549 readers)
        for key, value in mod.obsm.items():
            if sp.issparse(value):
                errors.append("{}: obsm[{!r}] is a sparse obsm, which R's MuData cannot read".format(name, key))
    return errors


def validate(mdata):
    errors = check(mdata)
    if errors:
        raise ContractError('; '.join(errors))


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
    """mir_features.tsv: mod['mirna'].var, every feature, with the matures' reference geometry (#704); `low_complexity`
    last where the object has it (#559)."""
    var = mdata.mod['mirna'].var
    var = var[list(MIRNA_COLUMNS) + list(GEOMETRY_COLUMNS) + [c for c in (LOW_COMPLEXITY,) if c in var.columns]].copy()
    var.index.name = 'mirna_id'
    return var


def write_counts(X, names, samples, path, index_name, chunk=50000):
    """A delivered count table: a row per feature (`names`, the columns of X), a column per sample, written in chunks
    of rows so a large sparse matrix is never dense in full. Counts as mirgff3.number writes them: whole numbers
    without a decimal point, others exactly, so the table reads back to the object's values."""
    X = sp.csr_matrix(X).T.tocsr() if sp.issparse(X) else np.asarray(X).T
    with open(path, 'w') as out:
        out.write('\t'.join([index_name] + [str(s) for s in samples]) + '\n')
        for start in range(0, X.shape[0], chunk):
            block = X[start:start + chunk]
            frame = pd.DataFrame(block.toarray() if sp.issparse(block) else block, index=names[start:start + chunk])
            frame.to_csv(out, sep='\t', header=False, float_format=mirgff3.number)


def write_low_complexity(mdata, path):
    """mirna_low_complexity.tsv (#559): mod['mirna'].uns['low_complexity'] with a column per sample in the object's
    order: a row per read and feature, its placement, then its reads in each sample (0 where it has none)."""
    table = mdata.mod['mirna'].uns[LOW_COMPLEXITY]
    keys = list(LOW_COMPLEXITY_READS)
    rows = collections.OrderedDict()
    for record in table.astype({'count': float}).to_dict('records'):
        rows.setdefault(tuple(record[k] for k in keys), {})[str(record['sample'])] = record['count']
    with open(path, 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(keys + [str(s) for s in mdata.obs_names])
        for key, counts in rows.items():
            writer.writerow(list(key) + [mirgff3.number(counts.get(str(s), 0.0)) for s in mdata.obs_names])


def write_isomir_counts(mdata, path, chunk=50000):
    """isomir_counts.tsv: mod['isomir'].X, rows `read|mirna` (its var_names)."""
    isomir = mdata.mod['isomir']
    write_counts(isomir.X, isomir.var_names, mdata.obs_names, path, 'isomir_id', chunk)


def delivered_isomir_anno(mdata):
    """isomir_counts_anno.tsv: mod['isomir'].var; variant fields of unplaced rows are NA."""
    var = mdata.mod['isomir'].var[list(ISOMIR_COLUMNS)].copy()
    var.index.name = 'isomir_id'
    return var


def delivered_ncrna_features(mdata):
    """ncrna_features.tsv: mod['ncrna'].var, every feature."""
    var = mdata.mod['ncrna'].var[list(NCRNA_COLUMNS)].astype(str)
    var.index.name = 'ncrna_id'
    return var


# A GtRNAdb tRNA name and its isoacceptor (tRNA-<amino acid>-<anticodon>), the gene copies -<n>-<n> dropped
NUCLEAR_TRNA = re.compile(r'(tRNA-[A-Za-z]+-[ACGTN]{3})(?:-\d+){0,2}')


def isoacceptor(name, gene_id, compartment):
    """The trf_counts.tsv row of a tRNA feature: a nuclear tRNA's isoacceptor; a mitochondrial tRNA by its name (MT-TL1,
    rat's GenBank accession; #627), or its gene ID without one. Stops on a nuclear name of another form."""
    if compartment == 'mitochondrial':
        return name or gene_id
    match = NUCLEAR_TRNA.fullmatch(name)
    if not match:
        raise ExportError('trf_counts: cannot place the nuclear tRNA {!r} in an isoacceptor'.format(name or gene_id))
    return match.group(1)


def delivered_trf_counts(mdata):
    """trf_counts.tsv: the tRNA fragments' reads (mod['trf'].X) summed per isoacceptor and sample (#558 layout: rows
    TRNA_ID, sorted). The fragments of a tRNA add up to its count in mod['ncrna'] (the validator's rule), so per sample
    the table adds up to the tRNA class."""
    trf, nvar = mdata.mod['trf'], mdata.mod['ncrna'].var[list(NCRNA_COLUMNS)].astype(str)
    parents = nvar.loc[trf.var['ncrna'].astype(str)]
    rows = [isoacceptor(n, g, c) for n, g, c in zip(parents['name'], parents['gene_id'], parents['compartment'])]
    names = sorted(set(rows))
    position = {n: i for i, n in enumerate(names)}
    group = sp.csr_matrix((np.ones(len(rows)), (np.arange(len(rows)), [position[r] for r in rows])), shape=(len(rows), len(names)))
    return (sp.csr_matrix(trf.X) @ group), pd.Index(names)


def delivered_misc_rna_families(mdata):
    """misc_rna_families.tsv: the reads of the misc ncRNA features (both compartments) summed by family (family(), with
    the Y RNA genes of rna_classes.Y_RNA_GENES; #379, #423), a row per family in FAMILY_NAMES order. They add up to the
    misc ncRNA class rows of mod['classes'] (the validator's rule)."""
    import rna_classes
    ncrna = mdata.mod['ncrna']
    nvar = ncrna.var[list(NCRNA_COLUMNS)].astype(str)
    misc = (nvar['class'] == rna_classes.Y_RNA_CLASS).to_numpy()
    rows = [FAMILY_NAMES.index(family(n, g, rna_classes.Y_RNA_GENES)) for n, g in zip(nvar['name'][misc], nvar['gene_id'][misc])]
    group = sp.csr_matrix((np.ones(len(rows)), (np.arange(len(rows)), rows)), shape=(len(rows), len(FAMILY_NAMES)))
    return sp.csr_matrix(ncrna.X)[:, misc] @ group, pd.Index(FAMILY_NAMES)


# The report logs (#664): a JSON file per sample, <sample>.smallrna.json, that the report's gcf_smallrna module reads
# (gcf-multiqc, log version 1; gcfntnu/gcf-multiqc#13), so the report's numbers are those of the delivered tables. With
# mod['lengths'] (#666) also `lengths` and `misc_rna_family_lengths`.
REPORT_TAG = "GCF small-RNA report data, from the route's MuData object"
REPORT_VERSION = 1
REPORT_SUFFIX = '.smallrna.json'
REPORT_DETECTED = (3, 10)  # mirna_detected: the miRNAs of mir_counts.tsv with at least this many reads
REPORT_TOP = 10  # mirna_top10_reads: the reads of the sample's this many largest miRNAs in mir_counts.tsv
# Where the trim route's report has the reads it passes on: the merged cutadapt report (merge_cutadapt.py), the merged
# fastp report (merge_fastp.py), or with skip (reads passed on unchanged) a file holding their number.
TRIM_ROUTES = ('cutadapt', 'fastp', 'skip')
CUTADAPT_TAG = 'Cutadapt report, merged from the passes in gcf_passes'


def filtered_reads(path, trim_route):
    """A sample's reads after trimming and filtering, from its trim route's report (TRIM_ROUTES), not from the object, so
    the report's read accounting checks the object against them."""
    try:
        with open(path) as fh:
            if trim_route == 'skip':
                value = fh.read().strip()
                value = int(value) if value.isascii() and value.isdigit() else value
            else:
                report = json.load(fh)
                if trim_route == 'cutadapt':
                    if report.get('tag') != CUTADAPT_TAG:
                        raise ExportError('{}: not a merged cutadapt report (tag {!r})'.format(path, CUTADAPT_TAG))
                    value = report['read_counts']['output']
                else:
                    value = report['summary']['after_filtering']['total_reads']
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        raise ExportError('{}: no reads after filtering in this {} report ({}: {})'.format(
            path, trim_route, type(error).__name__, error)) from None
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ExportError('{}: the {} report gives {!r} reads after filtering, not a count'.format(path, trim_route, value))
    return value


def read_filtered(trim_route, reports, samples):
    """{sample: filtered reads} from the trim reports, one per sample, in the order of `samples`."""
    if trim_route not in TRIM_ROUTES:
        raise ExportError('--trim-route must be one of {}, got {!r}'.format(', '.join(TRIM_ROUTES), trim_route))
    if len(reports) != len(samples) or len(set(samples)) != len(samples):
        raise ExportError('--trim-reports and --report-samples must name each sample once, in the same order')
    return {sample: filtered_reads(path, trim_route) for sample, path in zip(samples, reports)}


def json_count(value):
    """A count for JSON: whole numbers as integers, others as the float itself (shortest exact form)."""
    value = float(value)
    return int(value) if value.is_integer() else value


def report_logs(mdata, filtered):
    """{sample: report log} of a valid object, for the samples of `filtered` ({sample: filtered reads}), which must be
    the object's. Fields (log version 1, gcfntnu/gcf-multiqc#13): `classes` from mod['classes'] in its order, as
    class_counts.tsv; `misc_rna_families` as misc_rna_families.tsv; `mirna_table_reads`, `mirna_detected` (at least 3 and
    10 reads) and `mirna_top10_reads` from mir_counts.tsv; `spikein_counted_by` with a spike-in class; with mod['lengths']
    `lengths` (every class, {} without reads) and `misc_rna_family_lengths` (the four families). Stops when a
    sample's classes do not add up to its filtered reads, with the report's tolerance (math.isclose, 1e-6 relative and
    absolute), so the workflow fails here rather than in the report."""
    samples = [str(s) for s in mdata.obs_names]
    if sorted(filtered) != sorted(samples):
        raise ExportError('report logs: the trim reports are of samples {}, the object has {}'.format(sorted(filtered), samples))
    classes = mdata.mod['classes']
    class_x = _dense(classes.X)
    families, _ = delivered_misc_rna_families(mdata)
    family_x = _dense(families)
    mir = delivered_mir_counts(mdata).to_numpy(dtype=float)
    counted_by = mdata.mod['spikein'].uns['counted_by'] if 'spikein' in mdata.mod else None
    by_length = report_lengths(mdata) if 'lengths' in mdata.mod else None
    logs, wrong = {}, []
    for i, sample in enumerate(samples):
        total = float(class_x[i].sum())
        if not math.isclose(total, filtered[sample], rel_tol=1e-6, abs_tol=1e-6):
            wrong.append('{} (classes {}, filtered reads {})'.format(sample, mirgff3.number(total), filtered[sample]))
        reads = mir[:, i]
        log = {'tag': REPORT_TAG, 'version': REPORT_VERSION, 'route': str(mdata.uns['route']), 'sample': sample,
               'filtered_reads': filtered[sample],
               'classes': [[str(c), json_count(n)] for c, n in zip(classes.var_names, class_x[i])],
               'misc_rna_families': [[f, json_count(n)] for f, n in zip(FAMILY_NAMES, family_x[i])],
               'mirna_table_reads': json_count(reads.sum()),
               'mirna_detected': {str(k): int((reads >= k).sum()) for k in REPORT_DETECTED},
               'mirna_top10_reads': json_count(np.sort(reads)[::-1][:REPORT_TOP].sum())}
        if counted_by is not None:
            log['spikein_counted_by'] = str(counted_by)
        if by_length is not None:
            log['lengths'] = {str(c): by_length[i].get(('class', str(c)), {}) for c in classes.var_names}
            log['misc_rna_family_lengths'] = {f: by_length[i].get(('family', f), {}) for f in FAMILY_NAMES}
        logs[sample] = log
    if wrong:
        raise ExportError("the classes do not add up to the trim route's reads after filtering: {}".format('; '.join(wrong)))
    return logs


def report_lengths(mdata):
    """[{(kind, row): {length: reads}}] per sample of mod['lengths'], as the report logs give them (#666): lengths as
    decimal text, ascending, the counts as json_count(), lengths without reads left out."""
    lengths = mdata.mod['lengths']
    keys = list(zip(lengths.var['kind'].astype(str), lengths.var['row'].astype(str)))
    sizes = [str(int(n)) for n in lengths.var['length']]
    X = sp.csr_matrix(lengths.X, copy=True)
    X.sum_duplicates()  # canonical, whatever the stored form: each cell once, a row's features in var order (lengths ascending)
    out = []
    for i in range(X.shape[0]):
        sample = collections.defaultdict(dict)
        for j, value in zip(X.indices[X.indptr[i]:X.indptr[i + 1]], X.data[X.indptr[i]:X.indptr[i + 1]]):
            if value:
                sample[keys[j]][sizes[j]] = json_count(value)
        out.append(sample)
    return out


def write_report_logs(logs, directory):
    os.makedirs(directory, exist_ok=True)
    for sample, log in logs.items():
        with open(os.path.join(directory, sample + REPORT_SUFFIX), 'w') as out:
            json.dump(log, out, indent=1)
            out.write('\n')


# export's optional outputs, and what the object needs for those it can lack (the trf modality, uns['loci'])
EXPORT_OPTIONAL = ('class_counts', 'ncrna_counts', 'ncrna_features', 'misc_rna_families', 'trf_counts', 'trf_fragment_counts',
                   'trf_fragment_absolute', 'isomir_loci', 'mirna_loci', 'spikein_counts', 'mirna_low_complexity')
NEEDS = {'trf_counts': 'trf', 'trf_fragment_counts': 'trf', 'trf_fragment_absolute': 'trf', 'isomir_loci': 'loci',
         'mirna_loci': 'mirna_loci', 'spikein_counts': 'spikein', 'mirna_low_complexity': 'low_complexity'}
NEEDED = {'trf': 'trf modality', 'loci': "mod['isomir'].uns['loci']", 'mirna_loci': "mod['mirna'].uns['mirna_loci']",
          'spikein': 'spikein modality', 'low_complexity': "mod['mirna'].uns['low_complexity']"}


def export(mdata, mir_counts, mir_features, isomir_counts, isomir_anno, class_counts=None, ncrna_counts=None,
           ncrna_features=None, misc_rna_families=None, trf_counts=None, trf_fragment_counts=None,
           trf_fragment_absolute=None, isomir_loci=None, mirna_loci=None, spikein_counts=None, mirna_low_complexity=None,
           report_logs_dir=None, filtered=None):
    """Writes the delivered tables from a valid object. The tRNA tables need its trf modality, isomir_loci.tsv its
    mod['isomir'].uns['loci'], mirna_loci.tsv its mod['mirna'].uns['mirna_loci'] (a miRBase reference, #556) and
    spikein_counts.tsv its spikein modality (#574), mirna_low_complexity.tsv its mod['mirna'].uns['low_complexity']
    (#559): asking for one the object lacks stops before anything is written. With `report_logs_dir`, also the report
    logs (#664) into it, from `filtered` ({sample: reads after filtering}); a sample whose classes do not add up to them
    stops before anything is written."""
    validate(mdata)
    if bool(report_logs_dir) != (filtered is not None):
        raise ExportError('the report logs need their directory and the filtered reads of every sample')
    asked = {k: v for k, v in dict(trf_counts=trf_counts, trf_fragment_counts=trf_fragment_counts,
                                   trf_fragment_absolute=trf_fragment_absolute, isomir_loci=isomir_loci,
                                   mirna_loci=mirna_loci, spikein_counts=spikein_counts,
                                   mirna_low_complexity=mirna_low_complexity).items() if v}
    has = {'trf': 'trf' in mdata.mod, 'loci': mdata.mod['isomir'].uns.get('loci') is not None,  # None: no loci, as in loci_errors
           'mirna_loci': mdata.mod['mirna'].uns.get('mirna_loci') is not None, 'spikein': 'spikein' in mdata.mod,
           'low_complexity': mdata.mod['mirna'].uns.get(LOW_COMPLEXITY) is not None}
    lacking = sorted(k for k in asked if not has[NEEDS[k]])
    if lacking:
        raise ExportError('the object has no {} for {}'.format(
            ' or '.join(sorted({NEEDED[NEEDS[k]] for k in lacking})), ', '.join(k + '.tsv' for k in lacking)))
    samples = mdata.obs_names
    trf_table = delivered_trf_counts(mdata) if trf_counts else None  # stops on a tRNA it cannot place, before writing
    logs = report_logs(mdata, filtered) if report_logs_dir else None  # stops on classes that do not add up, before writing
    delivered_mir_counts(mdata).to_csv(mir_counts, sep='\t', float_format=mirgff3.number)
    delivered_mir_features(mdata).to_csv(mir_features, sep='\t')
    write_isomir_counts(mdata, isomir_counts)
    delivered_isomir_anno(mdata).to_csv(isomir_anno, sep='\t', na_rep='NA')
    if class_counts:
        write_counts(mdata.mod['classes'].X, mdata.mod['classes'].var_names, samples, class_counts, 'class_id')
    if ncrna_counts:
        write_counts(mdata.mod['ncrna'].X, mdata.mod['ncrna'].var_names, samples, ncrna_counts, 'ncrna_id')
    if ncrna_features:
        delivered_ncrna_features(mdata).to_csv(ncrna_features, sep='\t')
    if misc_rna_families:
        write_counts(*delivered_misc_rna_families(mdata), samples, misc_rna_families, 'family')
    if trf_counts:
        write_counts(*trf_table, samples, trf_counts, 'TRNA_ID')
    if trf_fragment_counts:
        write_counts(mdata.mod['trf'].X, mdata.mod['trf'].var_names, samples, trf_fragment_counts, 'trf_id')
    if trf_fragment_absolute:
        write_counts(mdata.mod['trf'].layers['absolute'], mdata.mod['trf'].var_names, samples, trf_fragment_absolute, 'trf_id')
    if isomir_loci:
        mdata.mod['isomir'].uns['loci'].to_csv(isomir_loci, sep='\t', index=False)  # as stored, any further columns too
    if mirna_loci:
        mdata.mod['mirna'].uns['mirna_loci'].to_csv(mirna_loci, sep='\t', index=False)
    if spikein_counts:
        write_counts(mdata.mod['spikein'].X, mdata.mod['spikein'].var_names, samples, spikein_counts, 'spikein')
    if mirna_low_complexity:
        write_low_complexity(mdata, mirna_low_complexity)
    if logs is not None:
        write_report_logs(logs, report_logs_dir)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    b = sub.add_parser('build')
    for name in ('gff', 'features', 'sample-info', 'totals', 'ncrna-features', 'ncrna-counts', 'reference', 'route', 'output'):
        b.add_argument('--' + name, required=True)
    b.add_argument('--trf', help="the route's tRNA fragments (trf.tsv); without it the object has no trf modality")
    b.add_argument('--loci', help="where the route's isomiRs lie (LOCI_COLUMNS); without it the object has no uns['loci']")
    b.add_argument('--hairpin-table', required=True, help="the hairpins the route places its reads on (mirgff3.HAIRPIN_COLUMNS)")
    b.add_argument('--mirna-loci', help="the matures' genome loci (mirna_loci.py); a miRBase reference only, with the next two")
    b.add_argument('--genome-assembly', help='the genome assembly of --mirna-loci')
    b.add_argument('--gene-annotation', help="the gene annotation of --mirna-loci's genes (e.g. 'Ensembl 116')")
    b.add_argument('--spikein-counts', help="the spike-in reads per spike-in and sample; without it the object has no spikein modality")
    b.add_argument('--spikein-sets', nargs='+', default=[], help="the project's spike-in sets as FASTA, in the order listed")
    b.add_argument('--spikein-set-names', nargs='+', default=[], help='their names, as the project lists them')
    b.add_argument('--spikein-prefiltered', action='store_true',
                   help="the spike-ins were counted and removed before the route, whose totals lack them")
    b.add_argument('--low-complexity-matures', help="the matures the route's low-complexity filter removes (unitas_low_complexity.py), with the next")
    b.add_argument('--low-complexity-reads', help='the removed reads that fit a mature (unitas_low_complexity.py)')
    b.add_argument('--lengths', help="the route's reads by length (LENGTH_INPUT); without it the object has no lengths modality")
    b.add_argument('--spikein-lengths', help="the spike-in filter's reads by length, with --spikein-prefiltered and --lengths")
    v = sub.add_parser('validate')
    v.add_argument('h5mu')
    e = sub.add_parser('export')
    e.add_argument('h5mu')
    for name in ('mir-counts', 'mir-features', 'isomir-counts', 'isomir-anno'):
        e.add_argument('--' + name, required=True)
    for name in EXPORT_OPTIONAL:
        e.add_argument('--' + name.replace('_', '-'), help='{}.tsv'.format(name))
    e.add_argument('--report-logs', help='a directory for the report logs, <sample>{} (#664), with the next three'.format(REPORT_SUFFIX))
    e.add_argument('--trim-route', choices=TRIM_ROUTES, help="the trim route whose reports give the samples' reads after filtering")
    e.add_argument('--trim-reports', nargs='+', default=[], help="the samples' trim reports (TRIM_ROUTES), in the order of --report-samples")
    e.add_argument('--report-samples', nargs='+', default=[], help="the samples of --trim-reports, the object's")
    args = parser.parse_args(argv)
    import mudata
    if args.command == 'build':
        if bool(args.spikein_counts) != bool(args.spikein_sets) or len(args.spikein_sets) != len(args.spikein_set_names) or \
                (args.spikein_prefiltered and not args.spikein_counts):
            fail('--spikein-counts needs --spikein-sets and as many --spikein-set-names, and they and --spikein-prefiltered '
                 'need --spikein-counts')
        if bool(args.low_complexity_matures) != bool(args.low_complexity_reads):
            fail('--low-complexity-matures and --low-complexity-reads come together')
        mdata = build(args.gff, args.features, args.sample_info, args.totals, args.ncrna_features, args.ncrna_counts, args.trf,
                      args.reference, args.route, args.loci, hairpins=args.hairpin_table, mirna_loci=args.mirna_loci,
                      genome=(args.genome_assembly, args.gene_annotation) if args.genome_assembly or args.gene_annotation else None,
                      spikein_counts=args.spikein_counts, spikein_sets=list(zip(args.spikein_set_names, args.spikein_sets)),
                      spikein_prefiltered=args.spikein_prefiltered,
                      low_complexity=(args.low_complexity_matures, args.low_complexity_reads) if args.low_complexity_matures else None,
                      lengths=args.lengths, spikein_lengths=args.spikein_lengths)
        try:
            validate(mdata)
        except ContractError as error:
            fail('the object breaks the contract: {}'.format(error))
        mdata.write(args.output)
    else:
        try:
            mdata = mudata.read_h5mu(args.h5mu)
            if args.command == 'export':
                if bool(args.report_logs) != bool(args.trim_route) or bool(args.report_logs) != bool(args.trim_reports):
                    fail('--report-logs needs --trim-route, --trim-reports and --report-samples, and they need it')
                filtered = read_filtered(args.trim_route, args.trim_reports, args.report_samples) if args.report_logs else None
                export(mdata, args.mir_counts, args.mir_features, args.isomir_counts, args.isomir_anno,
                       **{name: getattr(args, name) for name in EXPORT_OPTIONAL}, report_logs_dir=args.report_logs,
                       filtered=filtered)
            else:
                validate(mdata)
        except ContractError as error:
            fail('{} breaks the contract: {}'.format(args.h5mu, error))
        except ExportError as error:
            fail('{}: {}'.format(args.h5mu, error))


if __name__ == '__main__':
    main()
