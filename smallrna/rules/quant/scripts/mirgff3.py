#!/usr/bin/env python
"""isomiRs in one definition for every smallrna route (#549): a read placed on its miRNA's hairpin, the variant fields
taken from that placement, and the mirGFF3 file written from them and read back.

A route decides which reads count and on which miRNA; this module only describes each counted read against that
miRNA's mature sequence. place() puts the read on each hairpin that holds the mature sequence and keeps the best
placement within the window: the read's templated part starts and ends at most MAX_OFFSET nt from the mature's ends,
at most MAX_ADDED non-templated 3' bases follow it, and it has at most MAX_SUBSTITUTIONS substitutions. Of several
placements: the fewest substitutions, then the fewest added bases, then the smallest offsets, then the first hairpin by
name. Bases that match the hairpin are templated: the first added base differs from the hairpin (or lies beyond its
end), so a templated extension beyond the window is not called an addition. As substitutions rank first, a mismatch in
the last MAX_ADDED bases of a read is a 3' trim with a tail when that keeps the read in the window. A read outside the window is still counted
on its miRNA, with no variant fields (placement `beyond_limits`); a read on a hairpin arm without an annotated mature has
none either (`no_mature`). It starts from the benchmark's isomirs.variant(), which agrees inside the window.

Variant fields (mirGFF3 1.2 conventions: `+` is a shift to the right, towards the 3' end):
- iso_5p: start of the read against the mature's start; -1 starts one base upstream, +1 one base downstream;
- iso_3p: end of the templated part against the mature's end; +1 is one templated base longer, -1 one shorter;
- iso_add3p: non-templated 3' bases, and iso_add3p_nt their sequence;
- iso_snv: substitutions (0 or 1), with iso_snv_pos the 1-based position on the read, iso_snv_region its mirGFF3 region
  by that position (seed 2-7, central_offset 8, central 9-12, central_supp 13-17, other), iso_snv_ref the hairpin base
  and iso_snv_alt the read base.
A read without any of them is the mature sequence (mirGFF3 type ref_miRNA, Variant NA).

mirGFF3 (Desvignes et al. 2019): one line per (read, miRNA), seqid the hairpin, start/end the read's 1-based span on it
(end = start + read length - 1, the added bases included), attributes Read, Name (the miRNA feature), Parent (hairpin),
Variant, Cigar, Hits, Expression (one count per sample, in COLDATA order) and Filter. Cigar is `M` runs over the
templated part, the hairpin base at a substitution, then `<n>I` for the added bases. A read without variant fields
has no Cigar (`.`), unless it runs past its hairpin (locate(), #700): then start/end span only its bases on the
hairpin, and the Cigar soft-clips the others (`12M10S`: its last 10 bases lie after the hairpin's last base). Filter
PASS; PASS:ignore for a read without variant fields. No UID: mirtop's copy of the file (unitas_mirtop.py) adds them.
Attributes of this workflow, lower case: `placement`, `weight`, the route's own names for the read on this miRNA
(`route_name`) and its number of hits in the route (`route_hits`).
"""
import collections
import math
import re
from urllib.parse import quote, unquote

MAX_OFFSET = 3  # nt from either end of the mature sequence
MAX_ADDED = 3  # non-templated 3' bases
MAX_SUBSTITUTIONS = 1
GFF_VERSION = '1.2'
SNV_REGIONS = ((2, 7, 'seed'), (8, 8, 'central_offset'), (9, 12, 'central'), (13, 17, 'central_supp'))
PLACED, BEYOND, NO_MATURE = 'placed', 'beyond_limits', 'no_mature'
SOURCE_ONTOLOGY = {'mirbase': ('miRBase', 'doi:10.25504/fairsharing.hmgte8'), 'mirgenedb': ('MirGeneDB', 'http://mirgenedb.org')}

# The miRNA-level totals (layers of mod['mirna']): which isomiRs each sums, as a filter on the variant fields. X is
# DEFAULT_LAYER: templated forms and non-templated 3' tails, without substitutions and reads outside the window.
LAYER_RULES = collections.OrderedDict([
    ('canonical', "placement == 'placed' and iso_5p == 0 and iso_3p == 0 and iso_add3p == 0 and iso_snv == 0"),
    ('templated', "placement == 'placed' and iso_add3p == 0 and iso_snv == 0"),
    ('templated_tails', "placement == 'placed' and iso_snv == 0"),
    ('all_forms', 'every isomiR row')])
DEFAULT_LAYER = 'templated_tails'
# The hairpins a route places its reads on (#556), the table each route writes beside its mirGFF3 for the MuData writer
# (mod['mirna'].uns['hairpins']): the route's name (as the features' `hairpins` and the lines' Parent), the DNA sequence
# the reads are placed on, and the miRBase hairpins with that sequence and their MI accessions (comma-separated; empty
# from MirGeneDB).
HAIRPIN_COLUMNS = ('hairpin', 'sequence', 'mirbase_hairpins', 'hairpin_accessions')
# The genome loci of the mature features (#556), mirna_loci.py's table for the MuData writer (mod['mirna'].uns['mirna_loci']):
# a row per mature, miRBase hairpin and locus of it; the mature's span, from the annotation's row of it or from its
# position in the hairpin's sequence (SPAN_FROM), and the hairpin's; the Ensembl genes there.
MIRNA_LOCI_COLUMNS = ('mirna', 'hairpin', 'mirbase_hairpin', 'hairpin_accession', 'chromosome', 'start', 'end', 'strand',
                      'hairpin_start', 'hairpin_end', 'span_from', 'mirna_genes', 'host_genes', 'host_gene_names')
MIRNA_LOCI_INTEGERS = ('start', 'end', 'hairpin_start', 'hairpin_end')
SPAN_FROM = ('annotation', 'hairpin_sequence')


def in_layer(layer, row):
    """Whether an isomiR (a mapping with the variant fields) counts in `layer` (LAYER_RULES)."""
    placed = row['placement'] == PLACED
    if layer == 'all_forms':
        return True
    if layer == 'templated_tails':
        return placed and row['iso_snv'] == 0
    if layer == 'templated':
        return placed and row['iso_snv'] == 0 and row['iso_add3p'] == 0
    if layer == 'canonical':
        return placed and row['iso_snv'] == 0 and row['iso_add3p'] == 0 and row['iso_5p'] == 0 and row['iso_3p'] == 0
    raise ValueError('unknown layer {!r}'.format(layer))


WINDOW_KEYS = ('max_offset', 'max_added', 'max_substitutions')


def window_header():
    """The header line (without `## `) that records the window place() works in."""
    return 'PLACEMENT: gcf-workflows mirgff3.py, MAX_OFFSET {}, MAX_ADDED {}, MAX_SUBSTITUTIONS {}'.format(MAX_OFFSET, MAX_ADDED, MAX_SUBSTITUTIONS)


def window(header):
    """The placement window a mirGFF3 file was written with, from the PLACEMENT line of its read() header: {max_offset:
    nt from either end of the mature, max_added: non-templated 3' bases, max_substitutions}. The file's own record, not
    this module's constants: the reads were placed when the file was written."""
    match = re.fullmatch(r'.*\bMAX_OFFSET (\d+), MAX_ADDED (\d+), MAX_SUBSTITUTIONS (\d+)', header.get('PLACEMENT', ''))
    if not match:
        raise ValueError('no placement window in the header (## PLACEMENT: ..., MAX_OFFSET n, MAX_ADDED n, MAX_SUBSTITUTIONS n)')
    return dict(zip(WINDOW_KEYS, (int(n) for n in match.groups())))


Placement = collections.namedtuple('Placement', 'hairpin start end iso_5p iso_3p add snv_pos snv_ref snv_alt')


def snv_region(position):
    """mirGFF3 region of a substitution at a 1-based read position: seed, central_offset, central, central_supp or other."""
    for low, high, name in SNV_REGIONS:
        if low <= position <= high:
            return name
    return 'other'


def place(read, mature, hairpins):
    """The read as a variant of `mature` (Placement), or None outside the window. `hairpins` is {name: sequence} of
    the hairpins to place it on (DNA); only those that hold the mature sequence are used."""
    best = None
    for name in sorted(hairpins):
        hairpin = hairpins[name]
        at = hairpin.find(mature) if mature else -1
        if at < 0:
            continue
        for added in range(MAX_ADDED + 1):
            core = read[:len(read) - added]
            for shift in range(-MAX_OFFSET, MAX_OFFSET + 1):
                begin, end = at + shift, shift + len(core) - len(mature)
                if not core or begin < 0 or begin + len(core) > len(hairpin) or abs(end) > MAX_OFFSET:
                    continue
                after = begin + len(core)
                if added and after < len(hairpin) and read[len(core)] == hairpin[after]:
                    continue  # the first added base is templated: a longer templated part, not an addition
                diffs = [i for i, (a, b) in enumerate(zip(core, hairpin[begin:after])) if a != b]
                if len(diffs) > MAX_SUBSTITUTIONS:
                    continue
                rank = (len(diffs), added, abs(shift) + abs(end))
                if best is None or rank < best[0]:
                    pos = diffs[0] if diffs else None
                    best = rank, Placement(name, begin + 1, begin + len(read), shift, end, read[len(core):],
                                           pos + 1 if diffs else 0, hairpin[begin + pos] if diffs else '', core[pos] if diffs else '')
    return best[1] if best else None


MIN_OVERLAP = 12  # nt of a read that must match a hairpin end exactly for the rest to be taken as running past it (#700)


def clipped(clip_5p, on, clip_3p):
    """The Cigar of a read without variant fields that runs past its hairpin: soft-clipped (`S`) bases before and
    after the `on` bases on the hairpin (#700)."""
    return ''.join('{}{}'.format(n, op) for n, op in ((clip_5p, 'S'), (on, 'M'), (clip_3p, 'S')) if n)


def locate(read, hairpins):
    """(hairpin, start, end, cigar) of a read without variant fields on `hairpins` (first hairpin by name on a tie);
    None without hairpins. `start` and `end` are the 1-based span of the read's bases that lie on the hairpin; `cigar`
    is empty when that is the whole read, else clipped():
    - a read that matches a hairpin exactly somewhere lies there (the leftmost such place);
    - else, a read whose first or last MIN_OVERLAP or more bases are a hairpin's last or first bases exactly runs past
      that end (a route can count a read that only overlaps an arm, #700): the longest such overlap, its other bases
      soft-clipped;
    - else, the ungapped position with the fewest mismatches (leftmost on a tie);
    - a read longer than every hairpin spans a whole hairpin: the one it holds with the fewest mismatches, its other
      bases soft-clipped."""
    best = None
    for name in sorted(hairpins):
        hairpin = hairpins[name]
        for begin in range(len(hairpin) - len(read) + 1):
            mismatches = sum(a != b for a, b in zip(read, hairpin[begin:begin + len(read)]))
            if best is None or mismatches < best[0]:
                best = mismatches, (name, begin + 1, begin + len(read), '')
    if best is not None and best[0] == 0:
        return best[1]
    overhang = None
    for name in sorted(hairpins):
        hairpin = hairpins[name]
        for k in range(min(len(read) - 1, len(hairpin)), MIN_OVERLAP - 1, -1):
            if overhang is not None and k <= overhang[0]:
                break
            if read[:k] == hairpin[-k:]:  # runs past the hairpin's last base
                overhang = k, (name, len(hairpin) - k + 1, len(hairpin), clipped(0, k, len(read) - k))
            elif read[-k:] == hairpin[:k]:  # starts before its first base
                overhang = k, (name, 1, k, clipped(len(read) - k, k, 0))
    if overhang is not None:
        return overhang[1]
    if best is not None:
        return best[1]
    for name in sorted(hairpins):
        hairpin = hairpins[name]
        for offset in range(len(read) - len(hairpin) + 1):
            mismatches = sum(a != b for a, b in zip(hairpin, read[offset:offset + len(hairpin)]))
            if best is None or mismatches < best[0]:
                best = mismatches, (name, 1, len(hairpin), clipped(offset, len(hairpin), len(read) - offset - len(hairpin)))
    return best[1] if best else None


def fields(read, placement, status):
    """The variant fields of a read: a dict with placement, iso_5p, iso_3p, iso_add3p, iso_add3p_nt, iso_snv,
    iso_snv_pos, iso_snv_region, iso_snv_ref, iso_snv_alt, variant (mirGFF3) and cigar. A read without a placement has
    zeros and empty strings, and its `placement` says why."""
    if placement is None:
        return dict(placement=status, iso_5p=0, iso_3p=0, iso_add3p=0, iso_add3p_nt='', iso_snv=0, iso_snv_pos=0,
                    iso_snv_region='', iso_snv_ref='', iso_snv_alt='', variant='NA', cigar='')
    p = placement
    row = dict(placement=PLACED, iso_5p=p.iso_5p, iso_3p=p.iso_3p, iso_add3p=len(p.add), iso_add3p_nt=p.add,
               iso_snv=1 if p.snv_pos else 0, iso_snv_pos=p.snv_pos, iso_snv_region=snv_region(p.snv_pos) if p.snv_pos else '',
               iso_snv_ref=p.snv_ref, iso_snv_alt=p.snv_alt)
    row['variant'] = variant_string(row)
    row['cigar'] = cigar(len(read) - len(p.add), p.snv_pos, p.snv_ref, len(p.add))
    return row


def variant_string(row):
    """mirGFF3 Variant of the variant fields, the terms sorted as mirtop writes them; NA for the mature sequence."""
    terms = []
    if row['iso_snv']:
        region = row['iso_snv_region']
        terms.append('iso_snv' if region == 'other' else 'iso_snv_' + region)
    if row['iso_add3p']:
        terms.append('iso_add3p:{}'.format(row['iso_add3p']))
    if row['iso_5p']:
        terms.append('iso_5p:{:+d}'.format(row['iso_5p']))
    if row['iso_3p']:
        terms.append('iso_3p:{:+d}'.format(row['iso_3p']))
    return ','.join(sorted(terms)) or 'NA'


def cigar(templated, snv_pos, snv_ref, added):
    """`M` runs over the templated part with the hairpin base at a substitution, then `<n>I` for the added bases."""
    def run(n):
        return '{}M'.format(n) if n else ''
    text = run(snv_pos - 1) + snv_ref + run(templated - snv_pos) if snv_pos else run(templated)
    return text + ('{}I'.format(added) if added else '')


def parse_variant(variant, cigar_text, read):
    """The variant fields of a mirGFF3 line (Variant, Cigar and Read), as fields() gives them: the inverse used when
    reading the file back."""
    row = dict(iso_5p=0, iso_3p=0, iso_add3p=0, iso_add3p_nt='', iso_snv=0, iso_snv_pos=0, iso_snv_region='',
               iso_snv_ref='', iso_snv_alt='')
    for term in ([] if variant == 'NA' else variant.split(',')):
        key, _, value = term.partition(':')
        if key in ('iso_5p', 'iso_3p', 'iso_add3p'):
            row[key] = int(value)
        elif key == 'iso_snv' or key.startswith('iso_snv_'):
            row['iso_snv'] = 1
        else:
            raise ValueError('unknown Variant term {!r}'.format(term))
    if row['iso_add3p']:
        row['iso_add3p_nt'] = read[-row['iso_add3p']:]
    match = re.fullmatch(r'(?:(\d+)M)?([ACGTN])(?:\d+M)?(?:\d+I)?', cigar_text)
    if row['iso_snv']:
        if not match:
            raise ValueError('Variant {!r} has a substitution, but Cigar {!r} has none'.format(variant, cigar_text))
        row['iso_snv_pos'] = int(match.group(1) or 0) + 1
        row['iso_snv_region'] = snv_region(row['iso_snv_pos'])
        row['iso_snv_ref'], row['iso_snv_alt'] = match.group(2), read[row['iso_snv_pos'] - 1]
    row['variant'], row['cigar'] = variant, cigar_text
    return row


def number(value):
    """A count as text: whole numbers without a decimal point, others exactly (repr)."""
    value = float(value)
    return str(int(value)) if value.is_integer() else repr(value)


def isomir_rows(counted, features, hairpins):
    """The isomiR rows of a route: one per (read, miRNA feature), with the variant fields.

    `counted` is an iterable of (read, mirna, counts, route_name, route_hits): what the route counted, a read
    sequence on the miRNA feature it was assigned to, with its counts as {sample index: count} (or a list, one count
    per sample), the route's name for it and the read's number of hits in the route; rows of the same read and miRNA
    are added up (several hits of a read can go to one feature). A row's `counts` are {sample index: count} of its
    nonzero counts, so memory follows the reads, not reads by samples.
    `features` is {mirna: {'kind': 'mature' or 'arm', 'sequence': mature sequence, 'hairpins': [names]}} and
    `hairpins` {name: sequence}. `hits` is the number of miRNA features the read is counted on and `weight` the share
    of the read's counts in this row, so that a read's rows add up to its count once."""
    merged = collections.OrderedDict()
    route_hits = {}
    for read, mirna, counts, route_name, hits_in_route in counted:
        if mirna not in features:
            raise ValueError('{}: not a miRNA feature of the reference'.format(mirna))
        if route_hits.setdefault(read, int(hits_in_route)) != int(hits_in_route):
            raise ValueError('{}: given {} and {} hits in the route'.format(read, route_hits[read], hits_in_route))
        row = merged.get((read, mirna))
        if row is None:
            merged[(read, mirna)] = row = {'read': read, 'mirna': mirna, 'counts': {}, 'route_name': []}
        for j, count in (counts.items() if isinstance(counts, dict) else enumerate(counts)):
            if count:
                row['counts'][j] = row['counts'].get(j, 0.0) + float(count)
        if route_name not in row['route_name']:
            row['route_name'].append(route_name)
    per_read = collections.defaultdict(float)
    hits = collections.Counter()
    for (read, _), row in merged.items():
        per_read[read] += sum(row['counts'].values())
        hits[read] += 1
    rows = []
    for (read, mirna), row in sorted(merged.items()):
        feature = features[mirna]
        own = {h: hairpins[h] for h in feature['hairpins']}
        if feature['kind'] == 'mature':
            placement = place(read, feature['sequence'], own)
            status = PLACED if placement else BEYOND
        else:
            placement, status = None, NO_MATURE
        row.update(fields(read, placement, status))
        where = (placement.hairpin, placement.start, placement.end, row['cigar']) if placement else locate(read, own)
        if where is None:
            raise ValueError('{}|{}: the miRNA has no hairpin'.format(read, mirna))
        row['hairpin'], row['start'], row['end'], row['cigar'] = where
        row['hits'] = hits[read]
        row['weight'] = sum(row['counts'].values()) / per_read[read] if per_read[read] else 1.0 / hits[read]
        row['route_name'] = ','.join(row['route_name'])
        row['route_hits'] = route_hits[read]
        rows.append(row)
    return rows


SAFE = "()-+>|_.:*'/![],"  # ',' separates values (Expression, merged route names)


def escape(value):
    """An attribute value with GFF3's reserved characters (and whitespace) percent-encoded."""
    return quote(str(value), safe=SAFE)


def write(path, rows, samples, database, release, tools, extra_header=()):
    """mirGFF3 of isomir_rows() over `samples` (COLDATA order). `database` is mirbase or mirgenedb."""
    label, ontology = SOURCE_ONTOLOGY[database]
    with open(path, 'w') as out:
        out.write('## mirGFF3. VERSION {}\n'.format(GFF_VERSION))
        out.write('## source-ontology: {} {} {}\n'.format(label, release, ontology))
        out.write('## TOOLS: {}\n'.format(','.join(tools)))
        for line in extra_header:
            out.write('## {}\n'.format(line))
        out.write('## COLDATA: {}\n'.format(','.join(samples)))
        for row in rows:
            canonical = row['placement'] == PLACED and row['variant'] == 'NA'
            attrs = [('Read', row['read']), ('Name', row['mirna']), ('Parent', row['hairpin']), ('Variant', row['variant']),
                     ('Cigar', row['cigar'] or '.'), ('Hits', row['hits']),
                     ('Expression', ','.join(number(row['counts'].get(j, 0)) for j in range(len(samples)))),
                     ('Filter', 'PASS' if row['placement'] == PLACED else 'PASS:ignore'), ('placement', row['placement']),
                     ('weight', repr(float(row['weight']))), ('route_name', row['route_name']), ('route_hits', row['route_hits'])]
            out.write('\t'.join([escape(row['hairpin']), label, 'ref_miRNA' if canonical else 'isomiR', str(row['start']),
                                 str(row['end']), '.', '+', '.', ';'.join('{}={}'.format(k, escape(v)) for k, v in attrs)]) + '\n')


def write_hairpins(path, features, hairpins, identifiers=None):
    """The table of HAIRPIN_COLUMNS for the hairpins `features` name (their `hairpins` lists), sorted by name: each one's
    sequence in `hairpins` ({name: DNA sequence}, what isomir_rows() places on) and, for miRBase, its miRBase hairpins in
    `identifiers` ({name: [(ID, MI accession)]}). ValueError for a named hairpin without a sequence or identifiers."""
    named = sorted({h for feature in features.values() for h in feature['hairpins']})
    missing = [h for h in named if not hairpins.get(h) or (identifiers is not None and not identifiers.get(h))]
    if missing:
        raise ValueError('hairpins without a sequence{}: {}'.format('' if identifiers is None else ' or miRBase hairpin', missing[:5]))
    with open(path, 'w') as out:
        out.write('\t'.join(HAIRPIN_COLUMNS) + '\n')
        for h in named:
            ids = [] if identifiers is None else identifiers[h]
            out.write('\t'.join([h, hairpins[h], ','.join(i for i, _ in ids), ','.join(a for _, a in ids)]) + '\n')


def read(path):
    """(header, samples, rows) of a mirGFF3 file written by write(): header {key: text} from the `## key: value` lines,
    the COLDATA samples, and rows with the fields isomir_rows() gives (counts: {sample index: nonzero count})."""
    header, samples, rows = {}, None, []
    with open(path) as fh:
        for number_, line in enumerate(fh, 1):
            line = line.rstrip('\n')
            if line.startswith('##'):
                key, _, value = line[2:].strip().partition(':')
                if line.startswith('## mirGFF3'):
                    key, value = 'mirGFF3', line.split('VERSION', 1)[-1].strip()
                if key.strip() in header:  # e.g. two PLACEMENT lines: which one the reads were placed with is unknown
                    raise ValueError('{}:{}: header line {!r} is repeated'.format(path, number_, key.strip()))
                header[key.strip()] = value.strip()
                if key.strip() == 'COLDATA':
                    samples = value.strip().split(',') if value.strip() else []
                continue
            if not line:
                continue
            cols = line.split('\t')
            if len(cols) != 9:
                raise ValueError('{}:{}: {} columns, expected 9'.format(path, number_, len(cols)))
            if samples is None:
                raise ValueError('{}: no COLDATA line before the first feature'.format(path))
            attrs = {k: unquote(v) for k, _, v in (a.partition('=') for a in cols[8].split(';') if a)}
            values = attrs['Expression'].split(',') if samples else []
            if len(values) != len(samples):
                raise ValueError('{}:{}: {} counts for {} samples'.format(path, number_, len(values), len(samples)))
            counts = {j: float(v) for j, v in enumerate(values) if v != '0'}
            row = {'read': attrs['Read'], 'mirna': attrs['Name'], 'hairpin': attrs['Parent'], 'start': int(cols[3]),
                   'end': int(cols[4]), 'counts': counts, 'hits': int(attrs['Hits']), 'weight': float(attrs['weight']),
                   'placement': attrs['placement'], 'route_name': attrs.get('route_name', ''),
                   'route_hits': int(attrs['route_hits'])}
            row.update(parse_variant(attrs['Variant'], '' if attrs['Cigar'] == '.' else attrs['Cigar'], attrs['Read']))
            if not all(math.isfinite(c) for c in counts.values()):
                raise ValueError('{}:{}: counts must be finite'.format(path, number_))
            rows.append(row)
    if samples is None:
        raise ValueError('{}: no COLDATA line'.format(path))
    return header, samples, rows
