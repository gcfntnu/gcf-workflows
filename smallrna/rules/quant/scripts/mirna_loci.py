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
  mature's accession in that locus (Derives_from the locus's ID or the bare accession, inside the locus, where the
  hairpin's sequence is the mature's). `hairpin_sequence`: the release annotates the mature on another hairpin of the
  same sequence (a UNITAS dump keeps one of identical hairpins), so the place it annotates there; else the mature's
  only place in the hairpin's sequence; else, of several copies, the first when it lies on the 5p arm (as the feature
  writers name the arm) and the last otherwise. Where several rows of the mature fit one locus (overlapping loci of a
  repeat whose rows name the bare accession), the row at the place the mature has in every such locus;
- hairpin_start, hairpin_end: the hairpin locus;
- mirna_genes: Ensembl genes of biotype miRNA that overlap the hairpin locus on its strand;
- host_genes, host_gene_names: Ensembl genes of other biotypes that contain the hairpin locus on its strand, and their
  gene_name (else their ID). Gene columns are comma-separated, empty for none.
Arm features (no sequence) have no rows, nor do matures whose miRBase hairpins have no locus in the GFF3 (a hairpin that
miRBase or the placement leaves off the genome); those are listed on stderr.

Stops: an assembly that differs; a GFF3 sequence the GTF lacks; a mature without miRBase hairpins (a MirGeneDB
reference); a mature span outside its hairpin locus or of another length than its sequence; two rows of a mature in one
hairpin locus that the place in every locus does not settle; a mature twice annotated in hairpins of one sequence;
a gene name with a comma. The output appears
under its name only when complete.

Usage: mirna_loci.py --features TSV --hairpin-table TSV --gff GFF3 --gtf GTF --assembly NAME --output TSV
"""
import argparse
import collections
import csv
import os
import re
import sys

import mirgff3
import unitas_mirgff3

FEATURE_COLUMNS = ('mirna_id', 'kind', 'sequence', 'hairpins', 'mirbase_accession')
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
    """{MI accession: [locus with its ID]} of the hairpin rows, and {(MIMAT, MI, seqid, strand): [(start, end, parent)]}
    of the mature rows; Derives_from (the parent) names a hairpin row by its ID, or by the bare accession (the rat
    placement names every locus so)."""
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
                loci[attributes['Alias']].append({'id': attributes['ID'], 'seqid': fields[0], 'start': int(fields[3]), 'end': int(fields[4]),
                                                  'strand': fields[6]})
            elif fields[2] == 'miRNA':
                rows.append((attributes['Alias'], attributes.get('Derives_from', ''), fields[0], int(fields[3]), int(fields[4]), fields[6]))
    if build != assembly:
        fail('{}: genome-build-id {!r}, not the genome assembly {!r}'.format(path, build, assembly))
    annotated = collections.defaultdict(list)
    for mature, parent, seqid, start, end, strand in rows:
        annotated[(mature, accession_of.get(parent, parent), seqid, strand)].append((start, end, parent))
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


def offset(locus, start, end):
    """The 0-based place of a span in its locus, counted along the locus's strand (as in the hairpin's sequence)."""
    return start - locus['start'] if locus['strand'] == '+' else locus['end'] - end


def annotated_spans(annotated, mature, accession, locus, sequence, hairpin):
    """miRBase's rows of the mature in the locus: inside it, Derives_from this locus's ID or the bare accession (a row
    of another locus's own ID is that locus's), and where the hairpin's sequence is the mature's, so a row inside two
    overlapping loci of one hairpin goes to the locus whose sequence it fits. A further locus (`<accession>_2`) with rows
    of its own ID takes only those: the bare accession's rows are then the first locus's (miRBase's GFF3); the rat
    placement names the bare accession at every locus (#642 reviews)."""
    rows = [(start, end, parent) for start, end, parent in annotated.get((mature, accession, locus['seqid'], locus['strand']), [])
            if parent in (locus['id'], accession) and locus['start'] <= start <= end <= locus['end']
            and hairpin[offset(locus, start, end):][:len(sequence)] == sequence]
    own = [row for row in rows if row[2] == locus['id'] != accession]
    return [(start, end) for start, end, _ in own or rows]


def resolved_spans(annotated, feature, accession, loci, sequence, genes):
    """[(locus, spans)] of one miRBase hairpin's loci: miRBase's rows of the mature in each (annotated_spans). Where
    several fit one locus (a row inside two overlapping loci of a repeat; the rat placement's rows name the bare
    accession), the one at the place the mature has in every locus with rows of it; else stop. A row is one locus's:
    one that two loci would take stops (#642 reviews)."""
    spans_of = [(locus, annotated_spans(annotated, feature['mirbase_accession'], accession, locus, feature['sequence'], sequence))
                for locus in loci.get(accession, [])]
    places = [{offset(locus, *span) for span in spans} for locus, spans in spans_of if spans]
    common = set.intersection(*places) if places else set()
    out = []
    for locus, spans in spans_of:
        if len(spans) > 1:
            settled = [span for span in spans if offset(locus, *span) in common]
            if len(settled) != 1:
                fail('{}: {} rows in the locus {}:{}-{} of {}'.format(feature['mirna_id'], len(spans), genome_name(locus['seqid'], genes),
                                                                      locus['start'], locus['end'], accession))
            spans = settled
        out.append((locus, spans))
    owner = {}
    for locus, spans in out:
        for span in spans:
            other = owner.setdefault((locus['seqid'], locus['strand'], *span), locus)
            if other is not locus:
                fail('{}: its row {}:{}-{} lies in two loci of {}, {}-{} and {}-{}, as the only row of the mature that fits them'.format(
                    feature['mirna_id'], genome_name(locus['seqid'], genes), *span, accession, other['start'], other['end'], locus['start'], locus['end']))
    return out


def sequence_offset(feature, hairpin, sequence, known):
    """The mature's 0-based place in the hairpin's sequence, for a locus where miRBase has no row of it: where miRBase
    annotates it on a hairpin of the same sequence (`known`); else its only place in the sequence; else, of several
    copies, the first when the first lies on the 5p arm and the last otherwise. The feature writers name the mature's arm
    in a hairpin by its first copy (unitas_mirgff3.arm_of()), so this is the first copy on that arm (a near-palindromic
    hairpin has one per arm) or the last (a repeat can hold several on one arm). Anything else stops."""
    if len(known) > 1:
        fail('{}: miRBase annotates it at {} places in hairpins of the sequence of {}'.format(feature['mirna_id'], len(known), hairpin))
    if known:
        return next(iter(known))
    found = [m.start() for m in re.finditer('(?={})'.format(re.escape(feature['sequence'])), sequence)]
    if not found:
        fail('{}: not in the sequence of hairpin {}'.format(feature['mirna_id'], hairpin))
    return found[0] if unitas_mirgff3.arm_of(found[0], len(feature['sequence']), len(sequence)) == '5p' else found[-1]


def genes_at(genes, chromosome, locus):
    """The miRNA genes that overlap the locus and the other genes that contain it, on its strand."""
    mirna, hosts = [], []
    for start, end, strand, gene_id, biotype, name in genes[chromosome]:
        if strand != locus['strand'] or end < locus['start'] or start > locus['end']:
            continue
        if biotype == 'miRNA':
            mirna.append(gene_id)
        elif start <= locus['start'] and locus['end'] <= end:
            if ',' in name:  # the column's separator; checked on the hosts only, so an unused name does not stop the table
                fail('host gene {}: its name {!r} has a comma'.format(gene_id, name))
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
    # the miRBase hairpins of each sequence over the whole table: a route may keep identical hairpins as separate rows
    # (biocore 2.0), so the places miRBase annotates come from all of them (#642 review)
    holders = collections.defaultdict(set)
    for row in hairpins.values():
        holders[row['sequence']].update(items(row['hairpin_accessions']))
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
            pairs = list(zip(items(row['mirbase_hairpins']), items(row['hairpin_accessions'])))
            # the mature's places in the identical hairpins where miRBase annotates it, after overlapping loci are resolved
            known = {offset(locus, *spans[0]) for accession in sorted(holders[row['sequence']])
                     for locus, spans in resolved_spans(annotated, feature, accession, loci, row['sequence'], genes) if spans}
            for name, accession in pairs:
                for locus, spans in resolved_spans(annotated, feature, accession, loci, row['sequence'], genes):
                    chromosome = genome_name(locus['seqid'], genes)
                    if spans:
                        (start, end), span_from = spans[0], 'annotation'
                    else:
                        index, span_from = sequence_offset(feature, hairpin, row['sequence'], known), 'hairpin_sequence'
                        start = locus['start'] + index if locus['strand'] == '+' else locus['end'] - index - length + 1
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
