#!/usr/bin/env python
"""featureCounts' annotation of the extended genome (#620, biocore 2.0 #526): the extended GTF's genes and miRBase's
mature arms on the genome, in one SAF, with a table of the features and a record of the arms' check on the genome.

SAF (--out-saf, featureCounts -F SAF): every `gene` row of the extended GTF (--gtf, #585: Ensembl's genes, GtRNAdb's
genomic tRNA genes, the 45S unit's parts and the added mature tRNAs), named by its gene_id, then every mature arm
(`miRNA` rows) of the miRBase GFF3 (--arms), named `<mature accession>@<hairpin accession>`: miRBase 23.1 reuses
mature accessions across hairpins, and a hairpin placed at several loci gives its arms one feature over all of them.
Accessions are the rows' Alias: IDs of further rows carry a suffix (`MIMAT0000001_1`, `MI0000001_2`; #587).
An arm on a sequence the genome names without `chr` (`chr1` for `1`, `chrM` for `MT`) gets the genome's name.
A nuclear genomic tRNA gene (gene_biotype tRNA, compartment nuclear: GtRNAdb's genes) has two further rows under its
own gene_id, on its strand (#679): its leader, the FLANK bases before its 5' end, and its trailer, from the base after
its 3' end to the end of the first run of at least TERMINATOR_T T (the Pol III terminator) within FLANK bases, else
FLANK bases; both clipped to the sequence. Their reads (tRF-leader, tRF-1) count for the tRNA gene, as in UNITAS,
whose flank records these follow (50-nt leaders; trailers to the terminator). Mitochondrial tRNA genes have none:
the mitochondrial genes abut (#555).

Features (--out-features, TSV, one row per feature): feature, name, biotype (the GTF's gene_biotype; `mature_miRNA`
for an arm), source (the row's `source` attribute, else --gtf-source; `miRBase <--release>` for an arm), added (1 for
a gene on a sequence the genome (--genome) lacks: the extended genome's added sequences), mature_sequence (the added
sequence of a genomic tRNA gene's mature tRNA: named by GtRNAdb's genes, and given to the Ensembl gene an added
mitochondrial tRNA copies), copy_of (the genome genes an added tRNA sequence copies, comma-separated:
its `members`, or a mitochondrial one's `ensembl_gene_id`), mirbase_accession, mirbase_hairpin, mirbase_hairpin_accession,
leader and trailer (a nuclear tRNA gene's flank rows in the SAF, `<start>-<end>` on its sequence, else empty: the
assignment tells a gene's flanks from its body by them).

Arms (--out-arms, TSV, one row per arm locus): feature, name, sequence, start, end, strand, mismatches (between the
genome's sequence at the arm and miRBase's mature sequence of the arm's accession, --mature), masked (1 when the arm overlaps a span of the
rDNA mask, --mask, BED: those bases are N in the extended genome).

Stops: an arm on a sequence the genome lacks or outside it, without a strand or Alias, of a hairpin the GFF3 lacks or
with an accession the mature FASTA lacks; an arm whose genome sequence differs from its mature sequence in length or in more than MAX_MISMATCHES
positions (a wrong assembly or wrong coordinates; paralogous loci that miRBase gives one mature sequence differ in a
base or two, and are kept and recorded); a gene without gene_id, gene_biotype or strand, a gene_id given twice; a
feature name with a comma or whitespace (featureCounts lists a read's features comma-separated). Outputs appear under
their names only when complete.

Usage: extended_features.py --gtf GTF --arms GFF3 --mature FA --genome FA --mask BED --gtf-source TEXT --release R
                            --out-saf SAF --out-features TSV --out-arms TSV
"""
import argparse
import os
import re
import sys

MAX_MISMATCHES = 2
FLANK, TERMINATOR_T = 50, 4  # tRNA leaders and trailers (#679)
TERMINATOR = re.compile('T{{{},}}'.format(TERMINATOR_T))
GTF_ATTRIBUTE = re.compile(r'\s*([^\s;]+)\s+"([^"]*)"')
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
FEATURE_COLUMNS = ('feature', 'name', 'biotype', 'source', 'added', 'mature_sequence', 'copy_of', 'mirbase_accession',
                   'mirbase_hairpin', 'mirbase_hairpin_accession', 'leader', 'trailer')
ARM_COLUMNS = ('feature', 'name', 'sequence', 'start', 'end', 'strand', 'mismatches', 'masked')


def fail(message):
    sys.exit('extended_features.py: ' + message)


def read_mature(path):
    """{accession: sequence}, DNA letters, of miRBase's mature FASTA (`>name accession ...`; miRBase 23.1 gives one
    name to two rat accessions with different sequences)."""
    sequences, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                name = line[1:].split()[1]
                sequences[name] = []
            elif name is not None:
                sequences[name].append(line.strip().upper().replace('U', 'T'))
    return {name: ''.join(parts) for name, parts in sequences.items()}


def gff_attributes(field):
    return dict(part.split('=', 1) for part in field.strip().rstrip(';').split(';') if '=' in part)


def read_arms(path, mature):
    """[{feature, name, accession, hairpin, hairpin_accession, sequence, start, end, strand}] of the GFF3's miRNA rows."""
    hairpins, rows = {}, []
    with open(path) as fh:
        for number, line in enumerate(fh, 1):
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                fail('{} line {}: not a GFF3 row'.format(path, number))
            attributes = gff_attributes(fields[8])
            if fields[2] == 'miRNA_primary_transcript':
                for key in ('ID', 'Alias'):  # Derives_from names a hairpin by its accession (#587) or its ID
                    hairpins[attributes[key]] = (attributes['Alias'], attributes['Name'])
            elif fields[2] == 'miRNA':
                rows.append((number, fields, attributes))
    arms = []
    for number, fields, attributes in rows:
        name, accession, hairpin = attributes.get('Name'), attributes.get('Alias'), attributes.get('Derives_from')
        where = '{} line {} ({})'.format(path, number, name)
        if not accession:
            fail('{}: no Alias (the mature accession)'.format(where))
        if hairpin not in hairpins:
            fail('{}: its hairpin {} is not in the GFF3'.format(where, hairpin))
        hairpin_accession, hairpin_name = hairpins[hairpin]
        if fields[6] not in ('+', '-'):
            fail('{}: no strand ({!r})'.format(where, fields[6]))
        if accession not in mature:
            fail('{}: no mature sequence of accession {} in the mature FASTA'.format(where, accession))
        arms.append({'feature': '{}@{}'.format(accession, hairpin_accession), 'name': name, 'accession': accession,
                     'hairpin': hairpin_name, 'hairpin_accession': hairpin_accession, 'sequence': fields[0],
                     'start': int(fields[3]), 'end': int(fields[4]), 'strand': fields[6]})
    return arms


def read_mask(path):
    spans = {}
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith(('#', 'track', 'browser')):
                fields = line.split('\t')
                spans.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    return spans


def genome_names(name):
    """The arm sequence names a genome sequence takes: its own, `chr` + it, and `chrM` for MT."""
    return [name, 'chr' + name] + (['chrM'] if name == 'MT' else [])


def flanks(sequence, start, end, strand):
    """[(part, start, end, terminated)] of a tRNA gene at start-end (1-based, inclusive) on strand: its leader and
    trailer (module text) on the sequence, clipped to it and left out when empty; terminated: the trailer ends at a
    terminator."""
    if strand == '+':
        leader = (max(1, start - FLANK), start - 1)
        window = sequence[end:end + FLANK]  # on the gene's strand, from its 3' end outwards
        run = TERMINATOR.search(window)
        trailer = (end + 1, end + (run.end() if run else len(window)))
    else:
        leader = (end + 1, min(len(sequence), end + FLANK))
        window = sequence[max(0, start - 1 - FLANK):start - 1].translate(COMPLEMENT)[::-1]
        run = TERMINATOR.search(window)
        trailer = (start - (run.end() if run else len(window)), start - 1)
    return [(part, a, b, part == 'trailer' and run is not None) for part, (a, b) in (('leader', leader), ('trailer', trailer)) if a <= b]


def check_arms(genome, arms, mature, mask, trnas=()):
    """Read the genome one sequence at a time; give each arm the genome's sequence name and its mismatches with its
    mature sequence, and whether it overlaps the mask; give each tRNA gene (trnas: dicts with sequence, start, end and
    strand) its flanks (flanks()). Returns the genome's sequence names."""
    by_name, trnas_on = {}, {}
    for arm in arms:
        by_name.setdefault(arm['sequence'], []).append(arm)
    for trna in trnas:
        trnas_on.setdefault(trna['sequence'], []).append(trna)
    names, problems = set(), []

    def check(name, parts):
        sequence = ''.join(parts).upper()
        for trna in trnas_on.get(name, ()):
            trna['flanks'] = flanks(sequence, trna['start'], trna['end'], trna['strand'])
        for alias in genome_names(name):
            for arm in by_name.pop(alias, []):
                arm['sequence'] = name
                if not 1 <= arm['start'] <= arm['end'] <= len(sequence):
                    problems.append('{} at {}:{}-{} lies outside {} ({} bases)'.format(
                        arm['name'], name, arm['start'], arm['end'], name, len(sequence)))
                    continue
                found = sequence[arm['start'] - 1:arm['end']]
                if arm['strand'] == '-':
                    found = found.translate(COMPLEMENT)[::-1]
                expected = mature[arm['accession']]
                mismatches = sum(a != b for a, b in zip(found, expected)) if len(found) == len(expected) else None
                if mismatches is None or mismatches > MAX_MISMATCHES:
                    problems.append('{} at {}:{}-{}{}: the genome reads {}, miRBase {}'.format(
                        arm['name'], name, arm['start'], arm['end'], arm['strand'], found, expected))
                arm['mismatches'] = mismatches
                arm['masked'] = int(any(start < arm['end'] and arm['start'] - 1 < end for start, end in mask.get(name, ())))

    name, parts, keep = None, [], False
    with open(genome) as fh:
        for line in fh:
            if line.startswith('>'):
                if keep:
                    check(name, parts)
                name, parts = line[1:].split()[0], []
                names.add(name)
                # only sequences with arms or tRNA genes are held
                keep = name in trnas_on or any(alias in by_name for alias in genome_names(name))
            elif keep:
                parts.append(line.strip())
    if keep:
        check(name, parts)
    if by_name:
        fail('arms on sequences the genome lacks: {}'.format(', '.join('{} ({})'.format(n, len(a)) for n, a in sorted(by_name.items()))))
    if problems:
        fail('{} arms differ from their mature sequence in length or in more than {} positions (a wrong assembly or '
             'coordinates?):\n  {}'.format(len(problems), MAX_MISMATCHES, '\n  '.join(problems[:20])))
    return names


def read_genes(path, gtf_source):
    """[(feature row, SAF row)] of the GTF's gene rows; main sets `added` once the genome's names are known, and gives
    the nuclear tRNA genes (`trna`) their flanks."""
    genes, seen = [], set()
    with open(path) as fh:
        for number, line in enumerate(fh, 1):
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9 or fields[2] != 'gene':
                continue
            attributes = dict(GTF_ATTRIBUTE.findall(fields[8]))
            gene_id, biotype = attributes.get('gene_id'), attributes.get('gene_biotype')
            if not gene_id or not biotype or fields[6] not in ('+', '-'):
                fail('{} line {}: a gene row needs gene_id, gene_biotype and a strand'.format(path, number))
            if gene_id in seen:
                fail('{} line {}: gene_id {} is given twice'.format(path, number, gene_id))
            seen.add(gene_id)
            feature = {'feature': gene_id, 'name': attributes.get('gene_name', gene_id), 'biotype': biotype,
                       'source': attributes.get('source', gtf_source), 'added': None,
                       'mature_sequence': attributes.get('mature_sequence', ''),
                       'copy_of': attributes.get('members', attributes.get('ensembl_gene_id', '')),
                       'trna': biotype == 'tRNA' and attributes.get('compartment') == 'nuclear'}
            genes.append((feature, (gene_id, fields[0], fields[3], fields[4], fields[6])))
    return genes


def write(path, header, rows):
    """A TSV under the temporary name <path>.tmp; main moves the outputs to their names once all are written."""
    with open(path + '.tmp', 'w') as out:
        out.write('\t'.join(header) + '\n')
        for row in rows:
            out.write('\t'.join(str(value) for value in row) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for option in ('--gtf', '--arms', '--mature', '--genome', '--mask', '--gtf-source', '--release', '--out-saf',
                   '--out-features', '--out-arms'):
        parser.add_argument(option, required=True)
    args = parser.parse_args()
    mature = read_mature(args.mature)
    arms = read_arms(args.arms, mature)
    genes = read_genes(args.gtf, args.gtf_source)
    trnas = [{'sequence': row[1], 'start': int(row[2]), 'end': int(row[3]), 'strand': row[4], 'flanks': [], 'id': row[0]}
             for feature, row in genes if feature['trna']]
    genome = check_arms(args.genome, arms, mature, read_mask(args.mask), trnas)  # genes on added sequences: no flanks
    flank_rows = {trna['id']: trna['flanks'] for trna in trnas}
    for feature, row in genes:
        feature['added'] = int(row[1] not in genome)
    by_id = {feature['feature']: feature for feature, _ in genes}
    for feature, _ in genes:  # Ensembl's Mt_tRNA genes learn their added copy from it (GtRNAdb's genes name theirs)
        for gene_id in filter(None, feature['copy_of'].split(',')):
            if gene_id in by_id and not by_id[gene_id]['mature_sequence']:
                by_id[gene_id]['mature_sequence'] = feature['feature']
    features, saf = [], []
    for feature, row in genes:
        parts = {part: '{}-{}'.format(start, end) for part, start, end, _ in flank_rows.get(row[0], ())}
        features.append([feature[c] for c in FEATURE_COLUMNS[:7]] + ['', '', '', parts.get('leader', ''), parts.get('trailer', '')])
        saf.append(row)
        saf += [(row[0], row[1], start, end, row[4]) for _, start, end, _ in flank_rows.get(row[0], ())]
    seen = set()
    for arm in arms:
        saf.append((arm['feature'], arm['sequence'], arm['start'], arm['end'], arm['strand']))
        if arm['feature'] not in seen:
            seen.add(arm['feature'])
            features.append([arm['feature'], arm['name'], 'mature_miRNA', 'miRBase ' + args.release, 0, '', '',
                             arm['accession'], arm['hairpin'], arm['hairpin_accession'], '', ''])
    clash = seen & {feature['feature'] for feature, _ in genes}
    if clash:
        fail('arm features named like genes: {}'.format(', '.join(sorted(clash))))
    bad = sorted({row[0] for row in saf if re.search(r'[,\s]', row[0])})
    if bad:
        fail('feature names with a comma or whitespace: {}'.format(', '.join(bad[:20])))
    outputs = ((args.out_saf, ('GeneID', 'Chr', 'Start', 'End', 'Strand'), saf), (args.out_features, FEATURE_COLUMNS, features),
               (args.out_arms, ARM_COLUMNS, [[arm[c] for c in ARM_COLUMNS] for arm in arms]))
    for path, header, rows in outputs:
        write(path, header, rows)
    for path, _, _ in outputs:
        os.replace(path + '.tmp', path)
    near = [arm for arm in arms if arm['mismatches']]
    parts = [flank for trna in trnas for flank in trna['flanks']]
    print('genes: {} ({} on added sequences); arms: {} loci of {} features, {} exact, {} with 1-{} mismatches ({}), {} in '
          'masked spans; tRNA flanks of {} nuclear tRNA genes: {} leaders, {} trailers ({} at a terminator)'.format(
              len(genes), sum(f['added'] for f, _ in genes), len(arms), len(seen), len(arms) - len(near), len(near),
              MAX_MISMATCHES, ', '.join(sorted({arm['name'] for arm in near})) or '-', sum(arm['masked'] for arm in arms),
              sum(trna['sequence'] in genome for trna in trnas), sum(p[0] == 'leader' for p in parts),
              sum(p[0] == 'trailer' for p in parts), sum(p[3] for p in parts)))


if __name__ == '__main__':
    main()
