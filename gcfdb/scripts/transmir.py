#!/usr/bin/env python
"""TransmiR's literature set (#582, smallrna/docs/knowledge-resources.md): the transcription factor → miRNA statements of
one organism, written as a knowledge resource with mirna_knowledge.write.

    transmir.py --release 3.0 --organism homo_sapiens --source db_literaturev3.txt \\
        --names mirbase_names.<id>.tsv --links mirbase_hairpin_matures.<id>.tsv --output <directory> --record record.tsv

The source is tab-separated without a header, one statement per line in nine fields (COLUMNS). Every line must have
them, an action of ACTIONS and a PubMed ID, or the build stops.

- Statements: the lines of the organism (`species`), the TF and miRNA name without surrounding blanks. The TF is kept as
  TransmiR writes it; gene identifiers are not mapped.
- Names are hairpin names of miRBase 22, as TransmiR states (NAMES_RELEASE), resolved exactly in that release with the
  miRBase name table. A name that is not a hairpin name there but the stem of numbered loci (`hsa-mir-1` for
  `hsa-mir-1-1` and `hsa-mir-1-2`) stands for the matures all its loci share: miRBase numbers loci with identical
  matures so, and a mature of one locus only is not what the stem names. Loci that share no mature stop the build.
  Other names, those of another species too, are listed in unresolved.tsv; a share of names not resolved above LIMIT
  stops the build.
- Direction: 1 for an activation, -1 for a repression, 0 for a statement without a direction (ACTIONS); the
  qualifier in brackets (`(feedback)`) is not kept.
- interactions.tsv: one row per statement and target: the hairpin it names (level hairpin), or for a stem each shared
  mature (level mature); `evidence`, `reference` and `context` are TransmiR's kind of evidence, PubMed ID and tissue.
- Sets, by TF: a hairpin stands for its matures, both arms, by the name table's links of release 22, a stem for its
  shared matures; one member per TF and mature. Every pair is in `transmir_literature` (weight 1). A pair is in
  `transmir_literature_signed` with that direction when its statements give one direction and none the other, also
  through two hairpins of one mature.

The record (`--record`) counts statements, names, rows, pairs and sets, and lists the loci of each stem. UTF-8
throughout; standard library only.
"""
import argparse
import collections
import hashlib
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mirbase_names import NameTable, NamesError, Resolution  # noqa: E402
from mirna_knowledge import ContractError, write  # noqa: E402

COLUMNS = ('tf', 'mir', 'tss', 'site', 'action', 'pmid', 'evidence', 'tissue', 'species')
NAMES_RELEASE = {'3.0': '22'}  # the miRBase release of the names, as TransmiR states it per release
SPECIES = {'homo_sapiens': 'H.sapiens', 'mus_musculus': 'M.musculus', 'rattus_norvegicus': 'R.norvegicus'}
# Every action of the 3.0 literature set, as written, and the direction it states for the TF on the miRNA
ACTIONS = {
    'Activation': 1, 'Activation(feedback)': 1, 'Activation(a negative feedback loop)': 1, 'Activation(negative regulatory loop)': 1,
    'Repression': -1, 'Repression(feedback)': -1,
    'Regulation': 0, 'Regulation(feedback)': 0, 'Regulation(Double-Negative Feedback Loop)': 0, 'regulatory loop': 0,
    'regulatory network': 0, 'auto-regulatory feedback circuit': 0, 'autoregulatory negative feedback loop(feedback)': 0,
    'A negative regulatory loop(feedback)': 0,
}
# The share of an organism's names that may stay unresolved: above the 11.9 % of human in 3.0 with the rule for loci
LIMIT = 0.15
UNSIGNED, SIGNED = 'transmir_literature', 'transmir_literature_signed'
TERMS = 'TransmiR v3.0 is freely available for academic usage.'
TERMS_URL = 'http://www.cuilab.cn/transmir'

Statement = collections.namedtuple('Statement', 'tf name direction evidence reference context')


class TransmirError(ValueError):
    pass


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def read_statements(path, species):
    """[Statement] of the organism's lines; every line of the file is checked."""
    with open(path, encoding='utf-8', newline='') as fh:
        text = fh.read()
    statements, errors = [], []
    for number, line in enumerate(text.split('\n'), 1):
        if line == '' and number == text.count('\n') + 1:
            continue  # after the last line feed
        fields = [f.strip() for f in line.split('\t')]
        if len(fields) != len(COLUMNS):
            errors.append('line {}: {} fields, not {}'.format(number, len(fields), len(COLUMNS)))
            continue
        row = dict(zip(COLUMNS, fields))
        if row['action'] not in ACTIONS:
            errors.append('line {}: an action not in ACTIONS: {!r}'.format(number, row['action']))
        elif not re.fullmatch('[0-9]+', row['pmid']):
            errors.append('line {}: a PubMed ID of digits, not {!r}'.format(number, row['pmid']))
        elif not row['tf'] or not row['mir']:
            errors.append('line {}: no TF or no miRNA'.format(number))
        elif row['species'] == species:
            statements.append(Statement(row['tf'], row['mir'], ACTIONS[row['action']], row['evidence'], row['pmid'], row['tissue']))
    if errors:
        raise TransmirError('{}: not a TransmiR literature file: {}{}'.format(
            path, '; '.join(errors[:5]), ' ... ({} lines in all)'.format(len(errors)) if len(errors) > 5 else ''))
    if not statements:
        raise TransmirError('{}: no statement for {}'.format(path, species))
    return statements


def resolve(table, names, release):
    """({name: [hairpin accessions]}, {name: [locus names]}, Resolution) of hairpin names in `release`: exact names, then
    a name not in the release as the stem of its numbered loci."""
    exact = table.resolve(names, release, 'hairpin')
    known = table.names[(release, 'hairpin')]
    accessions = {name: [accession] for name, accession in exact.resolved.items()}
    loci = {}
    for name in exact.unresolved:
        found = sorted(k for k in known if re.fullmatch(re.escape(name) + '-[0-9]+', k))
        if not found:
            continue
        repeated = [k for k in found if len(known[k]) > 1]
        if repeated:
            raise TransmirError('{}: its loci {} have more than one accession in miRBase {}'.format(name, ', '.join(repeated), release))
        loci[name] = found
        accessions[name] = sorted(a for k in found for a in known[k])
    # A Resolution for the record's counts, unresolved.tsv and the limit; its resolved names map to lists here
    resolution = Resolution(release, 'hairpin', accessions, [n for n in exact.unresolved if n not in loci], exact.ambiguous)
    return accessions, loci, resolution


def targets_of(accessions, loci, matures, release):
    """{name: [(accession, level)]}: the hairpin a name resolves to, or for a stem of numbered loci the matures all its
    loci share."""
    targets = {}
    for name, found in accessions.items():
        if name not in loci:
            targets[name] = [(found[0], 'hairpin')]
            continue
        shared = sorted(set.intersection(*(set(matures[a]) for a in found)))
        if not shared:
            raise TransmirError('{}: its loci {} share no mature in miRBase {}'.format(name, ', '.join(loci[name]), release))
        targets[name] = [(m, 'mature') for m in shared]
    return targets


def pairs_of(statements, targets, matures):
    """{(tf, mature): {directions}} of the resolved statements."""
    pairs = collections.defaultdict(set)
    for s in statements:
        for target, level in targets.get(s.name, ()):
            for mature in (matures[target] if level == 'hairpin' else [target]):
                pairs[(s.tf, mature)].add(s.direction)
    return pairs


def signed_direction(directions):
    """The one direction the statements give, or None when they give none or both."""
    stated = set(directions) - {0}
    return stated.pop() if len(stated) == 1 else None


RULE = ('the lines of the organism in TransmiR\'s literature set, the TF and the miRNA name without surrounding blanks; '
        'names resolved as miRBase {names_release} hairpin names, a name not in that release standing for the matures all '
        'its numbered loci (<name>-<n>) share when it has them; a hairpin stands for its matures, both arms, by the name '
        'table\'s links of that release; one member per TF and mature')
SIGNED_RULE = ('; the direction TransmiR\'s action states (an activation 1, a repression -1, any other wording none); a pair '
               'is in the collection when its statements give one direction and none the other')


def build(release, organism, source, names_path, links_path, output, record_path):
    if release not in NAMES_RELEASE:
        raise TransmirError('TransmiR release {} is not known here (releases {})'.format(release, ', '.join(NAMES_RELEASE)))
    if organism not in SPECIES:
        raise TransmirError('TransmiR has no statements for {} here (organisms {})'.format(organism, ', '.join(SPECIES)))
    names_release = NAMES_RELEASE[release]
    statements = read_statements(source, SPECIES[organism])
    table = NameTable(names_path, links_path)
    accessions, loci, resolution = resolve(table, {s.name for s in statements}, names_release)
    resolution.check(LIMIT)
    matures = table.matures({a for found in accessions.values() for a in found}, names_release)
    targets = targets_of(accessions, loci, matures, names_release)
    pairs = pairs_of(statements, targets, matures)
    signed = {pair: signed_direction(d) for pair, d in pairs.items()}
    signed = {pair: d for pair, d in signed.items() if d is not None}
    interactions = [dict(regulator=s.tf, regulator_type='tf', target=target, target_level=level, direction=s.direction,
                         evidence=s.evidence, reference=s.reference, context=s.context)
                    for s in statements for target, level in targets.get(s.name, ())]
    sets = [dict(collection=UNSIGNED, source=tf, target=mature, weight=1) for tf, mature in pairs] + \
           [dict(collection=SIGNED, source=tf, target=mature, weight=d) for (tf, mature), d in signed.items()]
    rule = RULE.format(names_release=names_release)
    files = ','.join('{}={}'.format(os.path.basename(p), sha256(p)) for p in (source, names_path, links_path))
    common = dict(resource='TransmiR', release=release, organism=organism, level='hairpin',
                  set='the matures of the miRNA genes a transcription factor regulates, as the literature reports',
                  names_release=names_release, **resolution.counts(), sources=files, terms=TERMS, terms_url=TERMS_URL)
    records = [dict(collection=UNSIGNED, signed='no', rule=rule, **common),
               dict(collection=SIGNED, signed='yes', rule=rule + SIGNED_RULE, **common)]
    records = [r for r in records if any(s['collection'] == r['collection'] for s in sets)]  # a collection has sets
    unresolved = [row for r in records for row in resolution.record_rows(r['collection'])]
    write(output, records, sets, interactions, unresolved)
    resolved = [s for s in statements if s.name in accessions]
    counts = [('statements', len(statements)), ('statements resolved', len(resolved)),
              ('statements not resolved', len(statements) - len(resolved)),
              ('names', resolution.counts()['names']), ('names resolved exactly', len(accessions) - len(loci)),
              ('names resolved by their numbered loci', len(loci)), ('names not resolved', len(resolution.unresolved) + len(resolution.ambiguous)),
              ('interactions rows', len(interactions)), ('TF-mature pairs', len(pairs)), ('signed pairs', len(signed)),
              ('pairs with both directions', sum(1 for d in pairs.values() if {1, -1} <= d)),
              ('TFs', len({tf for tf, _ in pairs})), ('matures in a set', len({m for _, m in pairs}))]
    with open(record_path, 'w', encoding='utf-8') as fh:
        fh.write('what\tvalue\n')
        fh.writelines('{}\t{}\n'.format(*row) for row in counts)
        fh.writelines('numbered loci of {}\t{}\n'.format(name, ','.join(found)) for name, found in sorted(loci.items()))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for name, help_text in (('release', 'the TransmiR release, e.g. 3.0'), ('organism', 'as in the workflow configuration, e.g. homo_sapiens'),
                            ('source', "TransmiR's literature set, as downloaded"), ('names', 'the miRBase name table'),
                            ('links', "the name table's hairpin links"), ('output', 'the directory of the tables'),
                            ('record', 'the counts')):
        parser.add_argument('--' + name, required=True, help=help_text)
    args = parser.parse_args(argv)
    try:
        build(args.release, args.organism, args.source, args.names, args.links, args.output, args.record)
    except (TransmirError, NamesError, ContractError, OSError, UnicodeDecodeError) as error:
        sys.exit('transmir.py: {}'.format(error))


if __name__ == '__main__':
    main()
