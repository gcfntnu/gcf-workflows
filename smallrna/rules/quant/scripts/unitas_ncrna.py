#!/usr/bin/env python
"""UNITAS's reads per RNA class, ncRNA feature and tRNA fragment (#555), re-assigned from each sample's annotation matrix.

    unitas_ncrna.py --dump UNITAS_refdump_<organism> --organism <genus_species> --classes rna_classes.tsv
        --annotation-matrices S1/unitas.full_annotation_matrix.txt [...] --summaries S1/unitas.annotation_summary.txt [...]
        --features features.tsv --counts counts.tsv --trf trf.tsv --totals totals.tsv
        [--spikein-sets SET.fa [...] --spikeins spikeins.tsv]

A sample is the folder of its files; the summaries must be of the same samples, in the same order.

Labels: unitas.pl lists each read's annotations in the matrix, a label per column:
- a miRNA of the organism, as unitas_mirgff3.py recognizes it: the read counts for miRNA, and must have no other label;
- `<biotype>|<reference name> (<start>-<end>)`: an Ensembl ncRNA or cDNA record, a SILVA record (`rRNA|SSU:...`,
  `rRNA|LSU:...`) or the 45S pre-rRNA (`rRNA|45S_pre-rRNA-<accession>`);
- `<fragment type> from <tRNA> (<start>-<end>)`, the fragment types of FRAGMENT_TYPES;
- `Spikein|<name> (<start>-<end>)`, `Contaminant|<name> (<start>-<end>)`: the project's spike-in and contaminant
  sequences, which the workflow adds to UNITAS's references (filter.spikein quantifier native, filter.contaminants
  quantifier unitas). The read counts for `spike-in` or `contaminant` in full, whatever else it matches: those
  sequences are added to catch exactly these reads. A read with both is split evenly between the two. A spike-in
  label names its record as spikein_unitas.py wrote it from the spike-in sets (--spikein-sets);
- `low_complexity`, alone;
- `piR-cluster:<locus>`: a read without other annotation inside a piRNA cluster (no annotation, part `piRNA cluster`);
- none: no annotation (part `unannotated`).
Any other label, a name that does not parse and a tRNA label without a tRNA name stop the script.

Features: one per class and gene, `<class>|<key>`. The key is the unversioned Ensembl gene ID where the reference
name carries one (`<name>-<gene>.<version>[_(n)]`, `<transcript>-<gene>.<version>`, `<gene>.<version>`), and otherwise
the name (the symbol of a cDNA record, the GtRNAdb name of a tRNA). The class comes from the biotype through
rna_classes.py (Y RNA filed elsewhere goes to misc ncRNA). rRNA of the 45S rDNA unit is one feature, `rRNA|45S rDNA`: the
45S pre-rRNA, the SILVA records and the Ensembl 18S, 5.8S, 28S and 45S genes (RDNA_GENE); 5S and mitochondrial rRNA
genes keep their own. A feature is mitochondrial when its biotype is Mt_rRNA or Mt_tRNA, its tRNA is one of the dump's
Mt_tRNA records, or its gene name starts with MT- (rna_classes.is_mitochondrial). A tRNA's fragments of one type are
a unit within its feature.

Counting (#555; the rule biocore 2.0 shares, #526):
1. A mitochondrial tRF-1 or tRF-leader label (the end of the neighbouring mitochondrial gene) drops out when the read
   also has a label on a mitochondrial gene's own body.
2. Of the remaining units, those of the classes with the lowest level (rna_classes.tsv) take the read.
3. Among them the read goes in proportion to each unit's reads from reads on that unit alone, summed over all samples,
   with equal shares when none has any (the #554 rule).
A tRNA unit's `absolute` count takes each of its reads in full, as UNITAS's tRF table does, so it is not additive.

Outputs, tab-separated with a header, counts as plain decimals in their shortest exact form:
- --features: feature_id, class, compartment (nuclear, mitochondrial), gene_id, name; the features with reads in
  --counts or --trf (a tRNA can have an absolute count without a share).
- --counts: sample, feature_id, count; rows with reads.
- --trf: sample, feature_id, fragment_type, count, absolute; per sample and tRNA feature the counts add up to --counts.
- --totals: sample, class, part, count; every sample has the same rows, zeros included: miRNA, each class and
  compartment of the features, `spike-in` and `contaminant` when a sample has them, `no annotation` (parts
  `piRNA cluster`, `unannotated`) and `low_complexity`. A sample's rows add up to its reads. With --spikein-sets,
  every sample has the `spike-in` row, zero included.
- --spikeins, with --spikein-sets (the project's spike-in sets, in the order UNITAS's reference took them, #574): the
  spike-in reads per spike-in and sample, as the bowtie spike-in filter's matrix (spikein_bowtie.py): a row per
  spike-in of the sets in their order, named as there (the header up to the first whitespace), then `__ambiguous`, the
  reads on more than one spike-in; a column per sample. Per sample it adds up to the `spike-in` row of --totals.
The files are written beside their paths and moved into place only when every sample has passed its checks.

Checks: per sample, the reads, miRNA, low_complexity, no annotation and its piRNA-cluster part must equal UNITAS's
summary (precedence cannot move them). Memory follows the units and labels, not the reads: a read's labels are not
compared between samples, as every sample's UNITAS run reads the same reference dump (a new dump reruns them all).
"""
import argparse
import collections
import csv
import decimal
import math
import os
from pathlib import Path
import re
import sys

import rna_classes
import unitas_mirgff3

FRAGMENT_TYPES = ('5p-tR-half', '5p-tRF', '3p-tR-half', '3p-CCA-tRF', '3p-tRF', 'tRF-1', 'tRF-leader', 'misc-tRF')
FLANKS = frozenset({'tRF-1', 'tRF-leader'})
MATRIX_HEADER = ['sequence', 'reads', 'annotation(s)']
POSITION = re.compile(r'(.+) \((\d+)-(\d+)\)')
FRAGMENT = re.compile(r'({}) from (.*)'.format('|'.join(re.escape(t) for t in FRAGMENT_TYPES)))
GENE = re.compile(r'(?:(?P<name>.+?)-)?(?P<gene>ENS[A-Z]*G\d+)(?:\.\d+)?(?:_\(\d+\))?')
TRANSCRIPT = re.compile(r'ENS[A-Z]*T\d+(?:\.\d+)?')
SYMBOL = re.compile(r'[A-Za-z0-9][A-Za-z0-9._@-]*')
RDNA_RECORD = re.compile(r'(?:SSU|LSU):\S+|45S_pre-rRNA-\S+')
RDNA_GENE = re.compile(r'(?:RNA|Rn)?(?:5[-_.]?8S|18S|28S|45S)(?:N\d*)?(?:_?rRNA)?', re.IGNORECASE)
RDNA = '45S rDNA'
TRNA_PREFIX = re.compile(r'^(?:tRF-1|tRNA-leader)_\[*\d*\]*_*')  # unitas.pl's flank record names
MIRNA, LOW_COMPLEXITY, NO_ANNOTATION = 'miRNA', 'low_complexity', 'no annotation'
ADDED = {'Spikein': 'spike-in', 'Contaminant': 'contaminant'}  # the classes of spikein_unitas.py and contaminants_unitas.py
SPIKEIN = 'spike-in'
AMBIGUOUS = '__ambiguous'  # reads on more than one spike-in, as spikein_bowtie.py names them
PIRNA_PART, UNANNOTATED_PART = 'piRNA cluster', 'unannotated'
COMPARTMENTS = ('nuclear', 'mitochondrial')
FEATURE_COLUMNS = ['feature_id', 'class', 'compartment', 'gene_id', 'name']
REL_TOL, ABS_TOL = 1e-9, 1e-6

Unit = collections.namedtuple('Unit', 'feature fragment')


def fail(message):
    sys.exit('unitas_ncrna.py: ' + message)


def plain(value):
    """A count as a plain decimal in its shortest exact form (`3.0`, `0.00001`)."""
    text = format(decimal.Decimal(repr(float(value))), 'f')
    return text if '.' in text else text + '.0'


def number(text, where):
    try:
        value = float(text)
    except ValueError:
        value = math.nan
    if not math.isfinite(value) or value < 0:
        fail('{}: {!r} is not a read count'.format(where, text))
    return value


def mitochondrial_trnas(dump):
    """{tRNA name: unversioned Ensembl gene ID or ''} of the dump's Mt_tRNA records (body, tRF-1 and leader)."""
    out = {}
    with open(Path(dump) / 'ncRNA.fas') as fh:
        for line in fh:
            if line.startswith('>Mt_tRNA|'):
                name = TRNA_PREFIX.sub('', line.rstrip('\n').split('|', 1)[1])
                match = GENE.fullmatch(name)
                if match:
                    out[match['name'] or match['gene']] = match['gene']
                else:
                    out.setdefault(name, '')
    return out


def spikein_names(paths):
    """([spike-in], {UNITAS's name: spike-in}) of the spike-in sets, in their order. A spike-in is named by its header
    up to the first whitespace, as the bowtie spike-in filter names it. UNITAS's name is the one spikein_unitas.py gave
    the record (the whole header, `|` as `::`, `_` dropped). Stops on a name that two records share."""
    names, unitas = [], {}
    for path in paths:
        with open(path) as fh:
            for line in fh:
                if not line.startswith('>'):
                    continue
                if not line[1:].split():
                    fail('{}: a spike-in record without a name'.format(path))
                name, theirs = line[1:].split()[0], line.split('>')[-1].replace('|', '::').replace('_', '').strip()
                if name in names:
                    fail('{}: spike-in {!r} is in the sets twice'.format(path, name))
                if theirs in unitas:
                    fail('{}: spike-ins {!r} and {!r} have the same name in UNITAS\'s reference, {!r}'.format(path, unitas[theirs], name, theirs))
                names.append(name)
                unitas[theirs] = name
    if not names:
        fail('the spike-in sets have no records: {}'.format(', '.join(map(str, paths))))
    return names, unitas


class Labels:
    """The units of a read's labels, and the features they belong to."""

    def __init__(self, classes, feats, hairpins, mt_trnas, spikeins=None):
        self.classes, self.feats, self.hairpins, self.names = classes, feats, hairpins, unitas_mirgff3.named(feats)
        self.mt_trnas = mt_trnas
        self.spikeins = spikeins  # {UNITAS's name: spike-in} (spikein_names()), or None without spike-in sets
        self.features = {}  # feature_id: {'class', 'level', 'compartment', 'gene_id', 'name'}
        self.cache = {}

    def feature(self, class_, level, compartment, gene_id, name, where):
        feature_id = '{}|{}'.format(class_, gene_id or name)
        new = {'class': class_, 'level': level, 'compartment': compartment, 'gene_id': gene_id, 'name': name}
        old = self.features.setdefault(feature_id, new)
        if old is not new:
            if (old['compartment'], old['gene_id']) != (compartment, gene_id) or (old['name'] and name and old['name'] != name):
                fail('{}: feature {} as {} and as {}'.format(where, feature_id, old, new))
            old['name'] = old['name'] or name
        return feature_id

    def classify(self, biotype, gene_id, where):
        try:
            class_, level = rna_classes.classify(biotype, gene_id, self.classes)
        except ValueError as error:
            fail('{}: {}'.format(where, error))
        if class_ == MIRNA:
            fail('{}: biotype {} is miRNA, whose reads UNITAS labels by miRNA name'.format(where, biotype))
        return class_, level

    def record(self, biotype, name, where):
        """The unit of `<biotype>|<name>`."""
        if biotype in ('tRNA', 'Mt_tRNA'):
            fail('{}: a tRNA record outside the tRNA fragment labels'.format(where))
        if RDNA_RECORD.fullmatch(name):
            gene_id, gene = '', RDNA
        elif GENE.fullmatch(name):
            match = GENE.fullmatch(name)
            gene_id, gene = match['gene'], match['name'] or ''
            if TRANSCRIPT.fullmatch(gene):
                gene = ''
        elif SYMBOL.fullmatch(name):
            gene_id, gene = '', name
        else:
            fail('{}: reference name {!r} does not parse'.format(where, name))
        class_, level = self.classify(biotype, gene_id, where)
        if gene == RDNA or (class_ == 'rRNA' and RDNA_GENE.fullmatch(gene)):
            if class_ != 'rRNA':
                fail('{}: an rDNA record of biotype {}'.format(where, biotype))
            gene_id, gene = '', RDNA
        mt = biotype.startswith('Mt_') or rna_classes.is_mitochondrial(gene)
        return Unit(self.feature(class_, level, COMPARTMENTS[mt], gene_id, gene, where), '')

    def fragment(self, fragment_type, source, where):
        """The unit of `<fragment type> from <tRNA>`."""
        if not source:
            fail('{}: no tRNA name (a reference tRNA record without one)'.format(where))
        match = GENE.fullmatch(source)
        name = (match['name'] or match['gene']) if match else source
        mt = name in self.mt_trnas
        gene_id = match['gene'] if match else self.mt_trnas.get(name, '')
        class_, level = self.classify('Mt_tRNA' if mt else 'tRNA', gene_id, where)
        mt = mt or rna_classes.is_mitochondrial(name)
        return Unit(self.feature(class_, level, COMPARTMENTS[mt], gene_id, name, where), fragment_type)

    def parse(self, label, where):
        """MIRNA, LOW_COMPLEXITY, PIRNA_PART or a Unit."""
        position = POSITION.fullmatch(label)
        name = position.group(1) if position else label
        key = (name, bool(position))  # a label without its position is not the positioned one (#625 review)
        if key not in self.cache:
            if label == LOW_COMPLEXITY:
                self.cache[key] = LOW_COMPLEXITY
            elif label.startswith('piR-cluster:'):
                self.cache[key] = PIRNA_PART
            elif position and FRAGMENT.fullmatch(name):
                fragment_type, source = FRAGMENT.fullmatch(name).groups()
                self.cache[key] = self.fragment(fragment_type, source, where)
            elif position and '|' in name and name.partition('|')[0] in ADDED:
                self.cache[key] = ADDED[name.partition('|')[0]]
            elif position and '|' in name:
                self.cache[key] = self.record(*name.split('|', 1), where)
            elif unitas_mirgff3.is_mirna_label(label, self.feats, self.hairpins, self.names):
                self.cache[key] = MIRNA
            else:
                fail('{}: label {!r} is none of the forms this script reads'.format(where, label))
        return self.cache[key]

    def read(self, labels, where):
        """(kind, winners): kind MIRNA, LOW_COMPLEXITY, PIRNA_PART or UNANNOTATED_PART without winners; 'added' with the
        spike-in and contaminant rows of the read; or 'units' with the winning units."""
        parsed = {self.parse(label, where) for label in labels}
        if not parsed:
            return UNANNOTATED_PART, ()
        units = {p for p in parsed if isinstance(p, Unit)}
        added = tuple(sorted(p for p in parsed if p in ADDED.values()))
        if len(parsed) > 1 and len(units) + len(added) != len(parsed):
            fail('{}: labels of more than one kind: {}'.format(where, labels))
        if added:
            return 'added', added
        if not units:
            return next(iter(parsed)), ()
        info = self.features
        if any(info[u.feature]['compartment'] == 'mitochondrial' and u.fragment not in FLANKS for u in units):
            units = {u for u in units if not (u.fragment in FLANKS and info[u.feature]['compartment'] == 'mitochondrial')}
        level = min(info[u.feature]['level'] for u in units)
        return 'units', tuple(sorted(u for u in units if info[u.feature]['level'] == level))

    def spikein(self, labels, where):
        """The spike-in of a read with spike-in labels (read() gave it the spike-in row): the one its labels name, or
        AMBIGUOUS when they name several. Stops on a name the spike-in sets lack, and when there are no sets."""
        if self.spikeins is None:
            fail('{}: a spike-in label, but no spike-in sets (--spikein-sets)'.format(where))
        found = set()
        for label in labels:
            position = POSITION.fullmatch(label)
            prefix, _, name = (position.group(1) if position else '').partition('|')
            if prefix == 'Spikein':
                if name.strip() not in self.spikeins:
                    fail('{}: spike-in label {!r} names no record of the spike-in sets'.format(where, label))
                found.add(self.spikeins[name.strip()])
        return found.pop() if len(found) == 1 else AMBIGUOUS


def matrix_rows(path):
    """(line, read, count, labels) of a unitas.full_annotation_matrix.txt."""
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if header[:3] != MATRIX_HEADER:
            fail('{}: expected {}, got {}'.format(path, ', '.join(MATRIX_HEADER), header[:3]))
        for line, row in enumerate(reader, 2):
            if not row:
                continue
            if len(row) < 2:
                fail('{}:{}: no read count'.format(path, line))
            yield line, row[0], number(row[1], '{}:{}'.format(path, line)), list(dict.fromkeys(a for a in row[2:] if a))


def summary(path):
    """({top-level class: reads}, reads mapped to piRNA producing loci) of a unitas.annotation_summary.txt. UNITAS
    leaves the rows under a row of 0 reads empty (the tRF types of a sample without tRNA reads, #644): read as 0."""
    top, pirna, current, parents = {}, 0.0, None, []  # parents: (indent, reads) of the rows enclosing this one
    with open(path) as fh:
        for line, text in enumerate(fh, 1):
            text = text.rstrip('\n')
            if not text.strip():
                continue
            name, tab, value = text.rpartition('\t')
            if not tab:
                fail('{}:{}: expected <class>\\t<reads>'.format(path, line))
            indent = len(name) - len(name.lstrip(' '))
            while parents and parents[-1][0] >= indent:
                parents.pop()
            pirna_row = indent and current == NO_ANNOTATION and name.strip() == 'mapped to piRNA producing loci'
            # the piRNA-cluster row is checked, so it needs its count (UNITAS leaves it out when no annotation has 0 reads)
            empty = value == '' and parents and parents[-1][1] == 0 and not pirna_row
            count = 0.0 if empty else number(value, '{}:{}'.format(path, line))
            parents.append((indent, count))
            if not name.startswith(' '):
                if name in top:
                    fail('{}:{}: {} twice'.format(path, line, name))
                top[name], current = count, name
            elif pirna_row:
                pirna = count
    return top, pirna


def close(a, b):
    return math.isclose(a, b, rel_tol=REL_TOL, abs_tol=ABS_TOL)


def check_summary(sample, path, reads, totals):
    top, pirna = summary(path)
    expected = [('reads', sum(top.values()), reads), (MIRNA, top.get(MIRNA, 0.0), totals[(MIRNA, '')]),
                (LOW_COMPLEXITY, top.get(LOW_COMPLEXITY, 0.0), totals[(LOW_COMPLEXITY, '')]),
                (NO_ANNOTATION, top.get(NO_ANNOTATION, 0.0), totals[(NO_ANNOTATION, PIRNA_PART)] + totals[(NO_ANNOTATION, UNANNOTATED_PART)]),
                ('no annotation, ' + PIRNA_PART, pirna, totals[(NO_ANNOTATION, PIRNA_PART)])]
    for what, theirs, ours in expected:
        if not close(theirs, ours):
            fail('{}: {} {!r} in the annotation matrix, {!r} in {}'.format(sample, what, ours, theirs, path))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--dump', required=True, type=Path)
    parser.add_argument('--organism', required=True)
    parser.add_argument('--classes', required=True, type=Path, help='rna_classes.tsv')
    parser.add_argument('--annotation-matrices', nargs='+', required=True, type=Path)
    parser.add_argument('--summaries', nargs='+', required=True, type=Path, help='in the order of --annotation-matrices')
    parser.add_argument('--features', required=True)
    parser.add_argument('--counts', required=True)
    parser.add_argument('--trf', required=True)
    parser.add_argument('--totals', required=True)
    parser.add_argument('--spikein-sets', nargs='+', type=Path, help="the project's spike-in sets, in the order UNITAS's reference took them")
    parser.add_argument('--spikeins', help='spike-in reads per spike-in and sample; with --spikein-sets')
    args = parser.parse_args(argv)
    if bool(args.spikein_sets) != bool(args.spikeins):
        fail('--spikein-sets and --spikeins go together')

    samples = [m.parent.name for m in args.annotation_matrices]
    if len(set(samples)) != len(samples):
        fail('sample folders are not unique: {}'.format(samples))
    if [s.parent.name for s in args.summaries] != samples:
        fail('the summaries are not the samples of the annotation matrices, in their order')
    try:
        rna_classes.load(args.classes)
    except (OSError, ValueError) as error:
        fail(str(error))
    matures = unitas_mirgff3.dump_matures(args.dump, args.organism.lower())
    _, hairpins = unitas_mirgff3.dump_hairpins(args.dump)
    feats, _ = unitas_mirgff3.features(matures, hairpins)
    spikeins, unitas_names = spikein_names(args.spikein_sets) if args.spikein_sets else ([], None)
    labels = Labels(args.classes, feats, hairpins, mitochondrial_trnas(args.dump), unitas_names)

    # Pass 1: each unit's reads from reads on it alone, over all samples.
    alone = collections.defaultdict(float)
    for path in args.annotation_matrices:
        for line, read, count, names in matrix_rows(path):
            kind, units = labels.read(names, '{}:{}'.format(path, line))
            if kind == 'units' and len(units) == 1:
                alone[units[0]] += count

    # Pass 2: each sample's reads to their units, written as each sample is done.
    order = lambda f: (labels.features[f]['level'], labels.features[f]['class'], f)  # noqa: E731
    listed, totals = set(), {}
    outputs = [args.features, args.counts, args.trf, args.totals] + ([args.spikeins] if args.spikeins else [])
    partial = {path: '{}.partial'.format(path) for path in outputs}
    try:
        write(args, labels, samples, alone, order, listed, totals, partial, spikeins)
        for path in outputs:
            os.replace(partial[path], path)
    finally:
        for path in partial.values():
            if os.path.exists(path):
                os.remove(path)


def write(args, labels, samples, alone, order, listed, totals, partial, spikeins=()):
    """Pass 2 and the outputs, into the `partial` paths; `spikeins` the spike-ins of the sets, in their order."""
    per_spikein = {}  # sample: {spike-in or AMBIGUOUS: reads}
    with open(partial[args.counts], 'w', newline='') as counts_out, open(partial[args.trf], 'w', newline='') as trf_out:
        counts_writer = csv.writer(counts_out, delimiter='\t', lineterminator='\n')
        trf_writer = csv.writer(trf_out, delimiter='\t', lineterminator='\n')
        counts_writer.writerow(['sample', 'feature_id', 'count'])
        trf_writer.writerow(['sample', 'feature_id', 'fragment_type', 'count', 'absolute'])
        for sample, path, summary_path in zip(samples, args.annotation_matrices, args.summaries):
            per_feature, per_unit, absolute = collections.defaultdict(float), collections.defaultdict(float), collections.defaultdict(float)
            sample_totals = collections.defaultdict(float, {(MIRNA, ''): 0.0, (LOW_COMPLEXITY, ''): 0.0,
                                                            (NO_ANNOTATION, PIRNA_PART): 0.0, (NO_ANNOTATION, UNANNOTATED_PART): 0.0})
            reads, spikein_reads = 0.0, per_spikein.setdefault(sample, collections.defaultdict(float))
            for line, read, count, names in matrix_rows(path):
                reads += count
                where = '{}:{}'.format(path, line)
                kind, units = labels.read(names, where)
                if kind == 'added':
                    for row in units:
                        sample_totals[(row, '')] += count / len(units)
                    if SPIKEIN in units:  # the spike-in row's share, on the read's spike-in
                        spikein_reads[labels.spikein(names, where)] += count / len(units)
                    continue
                if kind != 'units':
                    sample_totals[{MIRNA: (MIRNA, ''), LOW_COMPLEXITY: (LOW_COMPLEXITY, '')}.get(kind, (NO_ANNOTATION, kind))] += count
                    continue
                evidence = [alone.get(u, 0.0) for u in units]
                total = sum(evidence)
                for unit, weight in zip(units, evidence):
                    share = count * (weight / total if total else 1 / len(units))
                    per_feature[unit.feature] += share
                    if unit.fragment:
                        per_unit[unit] += share
                        absolute[unit] += count
            for feature in sorted((f for f, c in per_feature.items() if c), key=order):
                info = labels.features[feature]
                counts_writer.writerow([sample, feature, plain(per_feature[feature])])
                sample_totals[(info['class'], info['compartment'])] += per_feature[feature]
                listed.add(feature)
            for unit in sorted(absolute, key=lambda u: (order(u.feature), FRAGMENT_TYPES.index(u.fragment))):
                trf_writer.writerow([sample, unit.feature, unit.fragment, plain(per_unit[unit]), plain(absolute[unit])])
                listed.add(unit.feature)  # a tRNA's absolute count without a share still names its feature (#625 review)
            if not close(sum(sample_totals.values()), reads):
                fail('{}: classes add up to {!r}, the matrix has {!r} reads'.format(sample, sum(sample_totals.values()), reads))
            check_summary(sample, summary_path, reads, sample_totals)
            totals[sample] = sample_totals

    with open(partial[args.features], 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(FEATURE_COLUMNS)
        for feature in sorted(listed, key=order):
            info = labels.features[feature]
            writer.writerow([feature, info['class'], info['compartment'], info['gene_id'], info['name']])
    levels = rna_classes.load(args.classes)
    level_of = {class_: level for class_, level in levels.values()}
    keys = {k for t in totals.values() for k in t if k[0] in level_of and k[0] != MIRNA}
    # every listed feature's class and compartment has a row, zero where its features got no share (a tRNA named only by
    # its fragments' absolute count, e.g. a mitochondrial tRNA whose reads all went to a nuclear one)
    keys |= {(labels.features[f]['class'], labels.features[f]['compartment']) for f in listed}
    added = [(row, '') for row in ADDED.values() if any((row, '') in t for t in totals.values()) or (row == SPIKEIN and args.spikeins)]
    rows = [(MIRNA, '')] + sorted(keys, key=lambda k: (level_of[k[0]], k[0], COMPARTMENTS.index(k[1]))) + added + \
        [(NO_ANNOTATION, PIRNA_PART), (NO_ANNOTATION, UNANNOTATED_PART), (LOW_COMPLEXITY, '')]
    with open(partial[args.totals], 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample', 'class', 'part', 'count'])
        for sample in samples:
            for class_, part in rows:
                writer.writerow([sample, class_, part, plain(totals[sample].get((class_, part), 0.0))])
    if args.spikeins:
        with open(partial[args.spikeins], 'w', newline='') as out:
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            writer.writerow(['spikein'] + samples)
            for name in list(spikeins) + [AMBIGUOUS]:
                writer.writerow([name] + [plain(per_spikein[sample].get(name, 0.0)) for sample in samples])


if __name__ == '__main__':
    main()
