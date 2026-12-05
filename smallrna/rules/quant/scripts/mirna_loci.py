#!/usr/bin/env python
"""The genome loci of a route's mature miRNAs (#556): a row per mature feature and genome locus of a miRBase hairpin it
lies in, with the hairpin's span, the Ensembl miRNA genes there and its host genes. smallrna_mudata.py build
--mirna-loci reads it into mod['mirna'].uns['mirna_loci'].

Inputs: the route's feature table (--features, unitas_mirgff3.FEATURE_COLUMNS, from unitas_mirgff3.py or
biocore_mirgff3.py) and hairpin table (--hairpin-table, mirgff3.HAIRPIN_COLUMNS); miRBase's annotation on the genome
(--gff: the release's corrected GFF3 for human and mouse, the placement by sequence for rat, #587); the genome's Ensembl
GTF (--gtf). Both files must name the genome assembly --assembly (the GFF3's `# genome-build-id`, the GTF's
`#!genome-version`).

Rows (mirgff3.MIRNA_LOCI_COLUMNS), for each mature feature, each miRBase hairpin of each of its hairpins (the hairpin
table's pairs) and each locus of that hairpin (the GFF3's miRNA_primary_transcript rows by Alias; the rat placement can
give a hairpin several):
- mirna, hairpin (the route's name), mirbase_hairpin, hairpin_accession;
- chromosome: the GTF's name of the GFF3's sequence (`1` for `chr1`, `MT` for `chrM`);
- start, end, strand: the mature on the genome, 1-based and inclusive. span_from `annotation`: the GFF3's row of the
  mature's accession in that locus. `hairpin_sequence`: the release annotates the mature on another hairpin of the same
  sequence (a UNITAS dump keeps one of identical hairpins), so its position in the hairpin's sequence, the first of two
  copies for a 5p arm and the last for a 3p arm;
- hairpin_start, hairpin_end: the hairpin locus;
- mirna_genes: Ensembl genes of biotype miRNA that overlap the hairpin locus on its strand;
- host_genes, host_gene_names: Ensembl genes of other biotypes that contain the hairpin locus on its strand, and their
  gene_name (else their ID). Gene columns are comma-separated, empty for none.
Arm features (no sequence) have no rows, nor do matures whose miRBase hairpins have no locus in the GFF3 (a hairpin that
miRBase or the placement leaves off the genome); those are listed on stderr.

Stops: an assembly that differs; a GFF3 sequence the GTF lacks; a mature without miRBase hairpins (a MirGeneDB
reference); a mature span outside its hairpin locus or of another length than its sequence; two rows of a mature in one
hairpin locus; a mature twice in a hairpin's sequence whose arm does not say which; a gene name with a comma. The output
appears under its name only when complete.

Usage: mirna_loci.py --features TSV --hairpin-table TSV --gff GFF3 --gtf GTF --assembly NAME --output TSV
"""
import argparse
import collections
import csv
import os
import re
import sys

import mirgff3

FEATURE_COLUMNS = ('mirna_id', 'kind', 'sequence', 'hairpins', 'mirbase_accession', 'arm')
GTF_ATTRIBUTE = re.compile(r'\s*([^\s;]+)\s+"([^"]*)"')


def fail(message):
    sys.exit('mirna_loci.py: ' + message)


def items(value):
    return value.split(',') if value else []


def read_table(path, columns):
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    if not rows or [c for c in columns if c not in rows[0]]:
        fail('{}: expected the columns {}'.format(path, ', '.join(columns)))
    header = rows[0]
    ragged = next((n for n, row in enumerate(rows[1:], 2) if len(row) != len(header)), None)
    if ragged:
        fail('{}: line {} has {} fields, the header has {}'.format(path, ragged, len(rows[ragged - 1]), len(header)))
    return [dict(zip(header, row)) for row in rows[1:]]


def read_gff(path, assembly):
    """{MI accession: [locus]} of the hairpin rows, and {(MIMAT, MI, seqid, strand): [(start, end)]} of the mature rows
    (Derives_from names a hairpin row by its ID, or the rat placement by its accession)."""
    build, accession_of, loci, rows = None, {}, collections.defaultdict(list), []
    with open(path) as fh:
        for number, line in enumerate(fh, 1):
            if line.startswith('# genome-build-id:'):
                build = line.split(':', 1)[1].strip()
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                fail('{} line {}: not a GFF3 row'.format(path, number))
            attributes = dict(part.split('=', 1) for part in fields[8].strip().rstrip(';').split(';') if '=' in part)
            if fields[2] in ('miRNA_primary_transcript', 'miRNA') and not all(attributes.get(k) for k in ('ID', 'Alias')):
                fail('{} line {}: no ID or Alias'.format(path, number))
            if fields[2] == 'miRNA_primary_transcript':
                accession_of[attributes['ID']] = attributes['Alias']
                loci[attributes['Alias']].append({'seqid': fields[0], 'start': int(fields[3]), 'end': int(fields[4]), 'strand': fields[6]})
            elif fields[2] == 'miRNA':
                rows.append((attributes['Alias'], attributes.get('Derives_from', ''), fields[0], int(fields[3]), int(fields[4]), fields[6]))
    if build != assembly:
        fail('{}: genome-build-id {!r}, not the genome assembly {!r}'.format(path, build, assembly))
    annotated = collections.defaultdict(list)
    for mature, parent, seqid, start, end, strand in rows:
        annotated[(mature, accession_of.get(parent, parent), seqid, strand)].append((start, end))
    return loci, annotated


def read_gtf(path, assembly):
    """{sequence name: [(start, end, strand, gene_id, biotype, name)]} of the GTF's gene rows."""
    version, genes = None, collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                if line.startswith('#!genome-version'):
                    version = line.split(None, 1)[1].strip()
                continue
            fields = line.split('\t', 9)
            if len(fields) < 9 or fields[2] != 'gene':
                continue
            attributes = dict(GTF_ATTRIBUTE.findall(fields[8]))
            name = attributes.get('gene_name') or attributes['gene_id']
            if ',' in name:
                fail('{}: gene name {!r} has a comma'.format(path, name))
            genes[fields[0]].append((int(fields[3]), int(fields[4]), fields[6], attributes['gene_id'], attributes.get('gene_biotype', ''), name))
    if version != assembly:
        fail('{}: genome-version {!r}, not the genome assembly {!r}'.format(path, version, assembly))
    return genes


def genome_name(seqid, names):
    """The GTF's name of a GFF3 sequence: its own, `MT` for `chrM`, or without `chr`."""
    for name in (seqid, 'MT' if seqid == 'chrM' else None, seqid[3:] if seqid.startswith('chr') else None):
        if name in names:
            return name
    fail('the GFF3 sequence {} is not in the GTF'.format(seqid))


def position(feature, hairpin, sequence):
    """The 0-based start of the mature in the hairpin's sequence."""
    found = [m.start() for m in re.finditer('(?={})'.format(re.escape(feature['sequence'])), sequence)]
    if len(found) == 1 or (found and feature['arm'] == '5p'):
        return found[0]
    if found and feature['arm'] == '3p':
        return found[-1]
    fail('{}: {} times in hairpin {}, arm {!r}'.format(feature['mirna_id'], len(found), hairpin, feature['arm']))


def genes_at(genes, chromosome, locus):
    """The miRNA genes that overlap the locus and the other genes that contain it, on its strand."""
    mirna, hosts = [], []
    for start, end, strand, gene_id, biotype, name in genes[chromosome]:
        if strand != locus['strand'] or end < locus['start'] or start > locus['end']:
            continue
        if biotype == 'miRNA':
            mirna.append(gene_id)
        elif start <= locus['start'] and locus['end'] <= end:
            hosts.append((gene_id, name))
    hosts.sort()
    return ','.join(sorted(mirna)), ','.join(g for g, _ in hosts), ','.join(n for _, n in hosts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--features', required=True, help="the route's miRNA feature table")
    parser.add_argument('--hairpin-table', required=True, help="the route's hairpin table (mirgff3.HAIRPIN_COLUMNS)")
    parser.add_argument('--gff', required=True, help="miRBase's annotation on the genome")
    parser.add_argument('--gtf', required=True, help="the genome's Ensembl GTF")
    parser.add_argument('--assembly', required=True, help='the genome assembly both files must name')
    parser.add_argument('--output', required=True)
    args = parser.parse_args(argv)
    features = read_table(args.features, FEATURE_COLUMNS)
    hairpins = {row['hairpin']: row for row in read_table(args.hairpin_table, mirgff3.HAIRPIN_COLUMNS)}
    loci, annotated = read_gff(args.gff, args.assembly)
    genes = read_gtf(args.gtf, args.assembly)
    rows, without, at = {}, [], {}
    for feature in features:
        if feature['kind'] != 'mature':
            continue
        before, length = len(rows), len(feature['sequence'])
        for hairpin in items(feature['hairpins']):
            if hairpin not in hairpins:
                fail('{}: hairpin {} is not in {}'.format(feature['mirna_id'], hairpin, args.hairpin_table))
            row = hairpins[hairpin]
            if not row['hairpin_accessions']:
                fail('{}: hairpin {} has no miRBase hairpins (a MirGeneDB reference?)'.format(feature['mirna_id'], hairpin))
            for name, accession in zip(items(row['mirbase_hairpins']), items(row['hairpin_accessions'])):
                for locus in loci.get(accession, []):
                    chromosome = genome_name(locus['seqid'], genes)
                    spans = [s for s in annotated.get((feature['mirbase_accession'], accession, locus['seqid'], locus['strand']), [])
                             if locus['start'] <= s[0] and s[1] <= locus['end']]
                    if len(spans) > 1:
                        fail('{}: {} rows in the locus {}:{}-{} of {}'.format(feature['mirna_id'], len(spans), chromosome,
                                                                              locus['start'], locus['end'], accession))
                    if spans:
                        (start, end), span_from = spans[0], 'annotation'
                    else:
                        offset, span_from = position(feature, hairpin, row['sequence']), 'hairpin_sequence'
                        start = locus['start'] + offset if locus['strand'] == '+' else locus['end'] - offset - length + 1
                        end = start + length - 1
                    if not locus['start'] <= start <= end <= locus['end'] or end - start + 1 != length:
                        fail('{}: {}:{}-{} is not a span of its length ({}) in the locus {}:{}-{} of {}'.format(
                            feature['mirna_id'], chromosome, start, end, length, chromosome, locus['start'], locus['end'], accession))
                    key = (feature['mirna_id'], accession, chromosome, locus['start'], locus['end'], locus['strand'])
                    if key in rows:
                        fail('{}: the locus {}:{}-{} of {} twice'.format(feature['mirna_id'], chromosome, locus['start'], locus['end'], accession))
                    place = (chromosome, locus['start'], locus['end'], locus['strand'])
                    if place not in at:
                        at[place] = genes_at(genes, chromosome, locus)
                    rows[key] = [feature['mirna_id'], hairpin, name, accession, chromosome, start, end, locus['strand'],
                                 locus['start'], locus['end'], span_from, *at[place]]
        if len(rows) == before:
            without.append(feature['mirna_id'])
    if without:
        print('mirna_loci.py: {} matures without a locus in {}: {}'.format(len(without), os.path.basename(args.gff), ', '.join(without)),
              file=sys.stderr)
    with open(args.output + '.tmp', 'w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(mirgff3.MIRNA_LOCI_COLUMNS)
        writer.writerows(sorted(rows.values(), key=lambda r: (r[0], r[4], r[5], r[3])))
    os.replace(args.output + '.tmp', args.output)


if __name__ == '__main__':
    main()
