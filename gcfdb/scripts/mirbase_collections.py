#!/usr/bin/env python
"""miRNA collections computed from one miRBase release itself (#582, smallrna/docs/knowledge-resources.md): seed
families and genomic clusters of one organism, written as a knowledge resource with mirna_knowledge.write.

    mirbase_collections.py --release 23.1 --organism homo_sapiens --species hsa --matures release-23.1/mature.fa \\
        --gff3 genes.<id>.gff3 --names mirbase_names.<id>.tsv --links mirbase_hairpin_matures.<id>.tsv \\
        --output <directory> --record record.tsv

- `seed_family` (level mature): one set per seed, positions 2 to 8 of the mature sequence (DNA), with every mature of
  the organism in the release's mature.fa that has it. A seed held by one mature is a set of one: every mature is in
  exactly one family.
- `genomic_cluster` (level hairpin): the hairpin loci of the GFF3 (the corrected file of mirbase.db) on one chromosome
  and strand, chained while the gap from the end of the cluster so far to the start of the next locus is at most
  CLUSTER_GAP; a cluster holds two or more different hairpins (two loci of one hairpin are not a cluster). Its members
  are the matures of its hairpins by the miRBase name table's links of the release, as for every hairpin-level source.
  A set is named by its first and last hairpin in the order of transcription (`hsa-mir-17~hsa-mir-92a-1`); a name
  given to two clusters stops the build. Without any cluster the collection is left out (the record counts 0 sets).

The record (`--record`) counts the sets and their members. A mature that is not ACGT or shorter than 8 nt, a hairpin
locus without a strand, a GFF3 of another release or a hairpin without matures in the name table stops the build.
UTF-8 throughout; standard library only.
"""
import argparse
import collections
import hashlib
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mirbase_names import ACCESSION, NameTable, NamesError, read_fasta  # noqa: E402
from mirna_knowledge import ContractError, write  # noqa: E402

CLUSTER_GAP = 10000  # bp, as miRBase's pages use (#582)
SEED = slice(1, 8)  # positions 2 to 8
HAIRPIN_ROW = 'miRNA_primary_transcript'
TERMS = 'miRBase is in the public domain. It is not copyrighted.'
TERMS_URL = 'https://mirbase.org/download/LICENSE'


class CollectionsError(ValueError):
    pass


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def record(collection, release, organism, level, what, rule, sources):
    return dict(collection=collection, resource='miRBase', release=release, organism=organism, level=level, set=what, rule=rule,
                signed='no', names_release='', names=0, resolved=0, unresolved=0, ambiguous=0,
                sources=','.join('{}={}'.format(os.path.basename(p), sha256(p)) for p in sources), terms=TERMS, terms_url=TERMS_URL)


# Seed families

def seed_families(matures):
    """{seed: [mature accessions]} of [(name, accession, sequence)]."""
    families = collections.defaultdict(set)
    for name, accession, sequence in matures:
        if len(sequence) < 8 or not re.fullmatch('[ACGT]+', sequence):
            raise CollectionsError('{} {}: a seed needs a mature of 8 nt or more, of A, C, G and T, not {!r}'.format(name, accession, sequence))
        families[sequence[SEED]].add(accession)
    return {seed: sorted(members) for seed, members in families.items()}


# Genomic clusters

Locus = collections.namedtuple('Locus', 'chrom strand start end accession name')


def read_hairpin_loci(path, release):
    """[Locus] of the hairpin rows of a miRBase GFF3 of `release`."""
    loci, stated = [], None
    with open(path, encoding='utf-8') as fh:
        for number, line in enumerate(fh, 1):
            if line.startswith('#'):
                match = re.match(r'# microRNAs:\s+miRBase v(\S+)\s*$', line)
                stated = match.group(1) if match else stated
                continue
            fields = line.rstrip('\r\n').split('\t')
            if not line.strip() or len(fields) < 9 or fields[2] != HAIRPIN_ROW:
                continue
            attributes = dict(kv.split('=', 1) for kv in fields[8].split(';') if '=' in kv)
            accession = ACCESSION['hairpin'].match(attributes.get('Alias', attributes.get('ID', '')))
            if not accession or not attributes.get('Name'):
                raise CollectionsError('{}: line {}: a hairpin row without its accession or name'.format(path, number))
            if fields[6] not in ('+', '-'):
                raise CollectionsError('{}: line {}: hairpin {} has no strand ({!r})'.format(path, number, attributes['Name'], fields[6]))
            loci.append(Locus(fields[0], fields[6], int(fields[3]), int(fields[4]), accession.group(0), attributes['Name']))
    if stated != release:
        raise CollectionsError('{}: not miRBase release {} (its header says {})'.format(path, release, stated or 'nothing'))
    return loci


def chain(loci, gap=CLUSTER_GAP):
    """The loci in clusters: per chromosome and strand, a locus joins the cluster so far when its start is at most `gap`
    after the cluster's end. Clusters of one hairpin (one or more of its loci) are left out."""
    clusters = []
    by_strand = collections.defaultdict(list)
    for locus in loci:
        by_strand[(locus.chrom, locus.strand)].append(locus)
    for key in sorted(by_strand):
        current, end = [], None
        for locus in sorted(by_strand[key], key=lambda l: (l.start, l.end, l.accession)):
            if current and locus.start - end > gap:
                clusters.append(current)
                current = []
            end = max(end, locus.end) if current else locus.end
            current.append(locus)
        clusters.append(current)
    return [c for c in clusters if len({l.accession for l in c}) > 1]


def cluster_name(cluster):
    """First and last hairpin in the order of transcription: by start on +, by end backwards on -."""
    minus = cluster[0].strand == '-'
    ordered = sorted(cluster, key=lambda l: (-l.end, -l.start) if minus else (l.start, l.end))
    return '{}~{}'.format(ordered[0].name, ordered[-1].name)


def genomic_clusters(loci, table, release):
    """{name: [mature accessions]} of the clusters of `loci`, members by the name table's hairpin links."""
    sets = {}
    for cluster in chain(loci):
        name = cluster_name(cluster)
        if name in sets:
            raise CollectionsError('two clusters are named {}: name them otherwise'.format(name))
        matures = table.matures({l.accession for l in cluster}, release)
        sets[name] = sorted({m for found in matures.values() for m in found})
    return sets


def build(release, organism, species, matures_path, gff3_path, names_path, links_path, output, record_path):
    matures = read_fasta(matures_path, species, 'mature')
    families = seed_families(matures)
    loci = read_hairpin_loci(gff3_path, release)
    clusters = genomic_clusters(loci, NameTable(names_path, links_path), release)
    records = [r for r in [
        record('seed_family', release, organism, 'mature', 'the matures sharing a seed, positions 2 to 8 of the mature sequence',
               'every mature of the organism in the release\'s mature.fa, by the seed at positions 2 to 8 of its sequence (DNA); '
               'a seed held by one mature is a set of one', [matures_path]),
        record('genomic_cluster', release, organism, 'hairpin',
               'the matures of a cluster of hairpin loci, named by its first and last hairpin in the order of transcription',
               'hairpin loci of the corrected GFF3 on one chromosome and strand, chained while the gap from the end of the cluster so '
               'far to the start of the next locus is at most {} bp; two or more different hairpins; members are the matures of its '
               'hairpins by the miRBase name table\'s links of the release'.format(CLUSTER_GAP), [gff3_path, links_path])]
               if r['collection'] != 'genomic_cluster' or clusters]  # a collection has sets
    sets = [dict(collection='seed_family', source=seed, target=m, weight=1) for seed, members in families.items() for m in members] + \
           [dict(collection='genomic_cluster', source=name, target=m, weight=1) for name, members in clusters.items() for m in members]
    write(output, records, sets)
    in_clusters = {l.accession for c in chain(loci) for l in c}
    counts = [('seed_family', 'matures', len(matures)), ('seed_family', 'sets', len(families)),
              ('seed_family', 'sets of two or more matures', sum(1 for m in families.values() if len(m) > 1)),
              ('seed_family', 'largest set', max(len(m) for m in families.values())),
              ('genomic_cluster', 'hairpin loci', len(loci)), ('genomic_cluster', 'sets', len(clusters)),
              ('genomic_cluster', 'hairpins in a set', len(in_clusters)),
              ('genomic_cluster', 'matures in a set', len({m for members in clusters.values() for m in members})),
              ('genomic_cluster', 'largest set (matures)', max((len(m) for m in clusters.values()), default=0))]
    with open(record_path, 'w', encoding='utf-8') as fh:
        fh.write('collection\twhat\tcount\n')
        fh.writelines('{}\t{}\t{}\n'.format(*row) for row in counts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for name, help_text in (('release', 'the miRBase release, e.g. 23.1'), ('organism', 'as in the workflow configuration, e.g. homo_sapiens'),
                            ('species', 'miRBase species code, e.g. hsa'), ('matures', "the release's mature.fa, as downloaded"),
                            ('gff3', "the organism's corrected GFF3 of the release"), ('names', 'the miRBase name table'),
                            ('links', "the name table's hairpin links"), ('output', 'the directory of the tables'),
                            ('record', 'the counts')):
        parser.add_argument('--' + name, required=True, help=help_text)
    args = parser.parse_args(argv)
    try:
        build(args.release, args.organism, args.species, args.matures, args.gff3, args.names, args.links, args.output, args.record)
    except (CollectionsError, NamesError, ContractError, OSError) as error:
        sys.exit('mirbase_collections.py: {}'.format(error))


if __name__ == '__main__':
    main()
