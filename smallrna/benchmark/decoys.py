"""Decoy reads of other RNA classes for the genome-wide synthetic dataset (#412 PR 2), declared under `synthetic.decoys`.

Decoys are reads of other RNA classes, which no method should count as miRNAs. They are scored, not as classes of
their own, but as reads counted as miRNAs; the truth keeps each read's class and source, so the classes can be scored
later without new data.

- **Units:** a class and the source its molecules come from (UNITS), e.g. `tRNA-gtrnadb`. Each unit reads one filled
  source file (SOURCES; `precursor-mirbase` reads the miRBase hairpins the generator already has).
- **Fragments:** each unit draws a fixed catalogue of `fragments` distinct fragment species once, with lognormal
  weights (`weight_sd`), as degradation favours some fragments; reads are then drawn from the catalogue. Fragment
  types follow the class: tRNA 5' and 3' halves (cut in the anticodon loop), 5'-tRFs, 3'-tRFs ending in the added CCA
  and internal i-tRFs, a share `modification` of the reads of fragments that cover m1A58 or m1G9 with a mismatch there
  (m1A58 where a fragment covers both: the common read-through); rRNA by molecule, with the 5' end of the 5.8S long
  form (starting 5-7 nt before the 5.8S) and reads one nt before the 28S start, cut from the 45S, beside the matures
  and the spacers; Y RNA 3'-region pieces ending a few nt before the annotated end, 5' ends and internal pieces;
  snoRNA 5'- and 3'-end and internal fragments; piRNAs 24-32 nt, starting with U (T) in a share `pirna_5u`; the other
  classes uniform fragments of `length`. Precursor fragments come from the hairpins outside every mature.
- **Parts per read (#509):** a unit with parts (PARTS: tRNA fragment types, rRNA molecules, Y RNA and snoRNA pieces,
  the other ncRNA's gene families;
  `parts` overrides them per unit) draws its catalogue part by part and scales each part's weights to its share, so the
  shares hold for reads, not for distinct fragments (a part with few distinct fragments, such as Y RNA ends, is not
  thinned out by deduplication). The default shares are a middle mix of cell, plasma and tissue libraries.
- **No miRBase look-alikes:** a fragment that shares OVERLAP nucleotides with any of the organism's miRBase hairpins
  (shorter ones: that lies inside one; precursor fragments: that overlaps a mature), or equals a read a miRNA could
  give, is drawn again, so these decoys
  measure reads unrelated to miRBase. The miRBase matures that lie in other-class molecules are found instead
  (`embedded`) and probed from both sides: their canonical reads (embedded probes), and fragments of their host
  molecules that cover at least half the mature without being a read any miRNA could give (overlap probes; #412's
  class of fragments overlapping a miRBase hairpin, reported on its own and not as false positives).
- **Mixed samples:** unit u gets `load[u]` decoy reads per read of the sample's miRNA library size (the miRNA reads the
  sample is drawn with, #509: not its miRNA reads after the design, so decoys do not follow the miRNA design), times
  2^(`nuisance` x the sample's nuisance score), Poisson, added to the miRNA reads: a load of 0.4 in all makes decoys about
  0.29 of the sample's reads. Reads carry sequencing errors as miRNA reads do.
- **Probe samples** (`probe.reads` per unit and replicate) hold the carrier and one unit's reads, without errors.

Everything is drawn from its own stream (Decoys.rng), so the miRNA reads of a declaration stay the same with or
without decoys.
"""
import collections
import gzip
import re

import numpy as np

SOURCES = ('refseq_rrna', 'gtrnadb', 'ensembl_ncrna', 'ensembl_cdna', 'pirnaclusterdb', 'trna_trailers')
DERIVED = {'trna_trailers': 'gtrnadb'}   # sources fill cuts from the reference genome at another source's coordinates (#509)
TRAILER_FLANK = 60    # genomic bases after a tRNA gene searched for its Pol III terminator
UNITS = {'rRNA-refseq': 'refseq_rrna', 'rRNA-ensembl': 'ensembl_ncrna', 'tRNA-gtrnadb': 'gtrnadb', 'tRNA-trailer': 'trna_trailers', 'tRNA-ensembl': 'ensembl_ncrna',
         'Y_RNA-ensembl': 'ensembl_ncrna', 'snoRNA-ensembl': 'ensembl_ncrna', 'other_ncRNA-ensembl': 'ensembl_ncrna',
         'mRNA-ensembl': 'ensembl_cdna', 'piRNA-pirnaclusterdb': 'pirnaclusterdb', 'precursor-mirbase': None}
EMBEDDING = ('rRNA', 'tRNA', 'Y_RNA', 'snoRNA', 'other_ncRNA')  # classes searched for miRBase matures inside their molecules
REFSEQ_RRNA = {'NR_003286': '18S', 'NR_003287': '28S', 'NR_003285': '5.8S', 'NR_023363': '5S', 'NR_046235': '45S'}
Y_RNAS = ('RNY1', 'RNY3', 'RNY4', 'RNY5')
OTHER_NCRNA = re.compile(r'RN7SK|RN7SL[12]|VTRNA\d-\d')  # 7SK, 7SL and vault RNAs; snRNAs by biotype (functional genes only)
OVERLAP = 18
MAX_LENGTH = 45  # inserts longer than this are not drawn (a 3' tRNA half with CCA is about 40 nt)
END_LENGTHS = {'Y_RNA': (22, 33), 'snoRNA': (17, 30)}   # Y RNA: its 3'-region pieces are 22-27 nt, its 5' ends longer
Y_RNA_3P_GAP = 7            # Y RNA 3'-region pieces end about this many nt before the annotated end (+-2)
TRNA_MODIFIED = (8, 57)     # 0-based positions of m1G9 and m1A58 in the mature tRNA
RRNA_SPACERS = ('5ETS', 'ITS1', 'ITS2', '3ETS')
# Parts and their shares of a unit's reads (#509): the mean over five libraries of the route-independent composition (every
# filtered read matched exactly, or after a 3' tail or with one mismatch, to each class's molecules): HCT116 cells, plasma,
# lung tissue, fibroblasts and mouse liver/spleen tissue. They differ widely (tRNA 5' halves are 0.89 of tRNA reads in
# lung tissue and under 0.02 in cells; the 5.8S long form's 5' end 0.49 of rRNA reads in cells and none in plasma), so the
# mean is a middle mix, not any one sample type. Overridden per unit by `parts`.
TRNA_PARTS = {'3p_tRF': 0.40, '5p_half': 0.28, 'i_tRF': 0.22, '5p_tRF': 0.08, '3p_half': 0.02}
PARTS = {'tRNA-gtrnadb': TRNA_PARTS, 'tRNA-ensembl': TRNA_PARTS,
         'rRNA-refseq': {'28S': 0.52, '18S': 0.16, '5.8S_L': 0.14, '5S': 0.07, '5.8S': 0.07, '28S_5p': 0.02, 'spacers': 0.02},
         'Y_RNA-ensembl': {'3p_region': 0.62, 'internal': 0.26, '5p_end': 0.12},
         'snoRNA-ensembl': {'3p_end': 0.50, 'internal': 0.34, '5p_end': 0.16},
         # families, so that few-copy genes (7SL, vault) get their share beside the many U1 variant genes (RNVU1)
         'other_ncRNA-ensembl': {'U1': 0.56, '7SL': 0.19, 'U4': 0.06, 'U2': 0.05, 'U5': 0.04, 'vault': 0.03, 'U11_U12': 0.03,
                                 '7SK': 0.02, 'U6': 0.01, 'other': 0.01}}
OTHER_NCRNA_FAMILIES = {'U1': r'RNV?U1-.*', 'U2': r'RNV?U2-.*', 'U4': r'RNU4.*', 'U5': r'RNU5.*', 'U6': r'RNU6.*', 'U11_U12': r'RNU1[12]',
                        '7SK': r'RN7SK', '7SL': r'RN7SL[12]', 'vault': r'VTRNA.*'}
DEFAULTS = {'fragments': 2000, 'weight_sd': 1.5, 'length': [16, 40], 'modification': 0.2, 'pirna_5u': 0.85, 'nuisance': 0.0, 'parts': {}}


def fai_sequence(genome, index, chrom, start, end):
    """Bases [start, end) (0-based) of a chromosome of an indexed FASTA ({chrom: (length, offset, bases per line, bytes
    per line)}, its .fai), upper case."""
    length, offset, per_line, line_bytes = index[chrom]
    start, end = max(0, start), min(end, length)
    first = offset + start // per_line * line_bytes + start % per_line
    last = offset + (end - 1) // per_line * line_bytes + (end - 1) % per_line
    genome.seek(first)
    return genome.read(last - first + 1).replace(b'\n', b'').replace(b'\r', b'').decode().upper()


GENE_SPAN = re.compile(r'\b(chr[^:\s]+):(\d+)-(\d+) \(([+-])\)')
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def trailers(mature_fa, genome_fa):
    """FASTA text of the pre-tRNA 3' trailers (tRF-1, #509): for each GtRNAdb tRNA (its header's genomic span and strand;
    not `Undet`), the genome after the gene's 3' end up to the end of the first run of at least four T (RNA polymerase
    III's terminator), within TRAILER_FLANK bases; a trailer without one in reach is left out. GtRNAdb's hg38 names are
    Ensembl's without `chr` (chrM: MT)."""
    index = {}
    with open(str(genome_fa) + '.fai') as fh:
        for line in fh:
            name, length, offset, per_line, line_bytes = line.split('\t')[:5]
            index[name] = (int(length), int(offset), int(per_line), int(line_bytes))
    out = []
    with open(genome_fa, 'rb') as genome:
        for header, _ in fasta(mature_fa):
            name, span = header.split()[0].replace('Homo_sapiens_', ''), GENE_SPAN.search(header)
            if 'Undet' in name or not span:
                continue
            chrom, start, end, strand = span.group(1)[3:], int(span.group(2)), int(span.group(3)), span.group(4)
            chrom = 'MT' if chrom == 'M' else chrom
            if chrom not in index:
                continue
            if strand == '+':
                flank = fai_sequence(genome, index, chrom, end, end + TRAILER_FLANK)
            else:
                flank = fai_sequence(genome, index, chrom, start - 1 - TRAILER_FLANK, start - 1)[::-1].translate(COMPLEMENT)
            stop = flank.find('TTTT')
            if stop >= 0:
                stop += 4
                while stop < len(flank) and flank[stop] == 'T':   # the whole T run: reads carry part of it
                    stop += 1
                out.append('>{}_trailer {}:{}-{}({})\n{}\n'.format(name, span.group(1), start, end, strand, flank[:stop]))
    return ''.join(out)


def unit_class(unit):
    return unit.rsplit('-', 1)[0]


def fasta(path):
    """[(header, DNA sequence)] of a FASTA file, gzipped or not; RNA and lower case become upper-case DNA."""
    out, header, parts = [], None, []
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)) as fh:
        for line in fh:
            if line.startswith('>'):
                if header is not None:
                    out.append((header, ''.join(parts)))
                header, parts = line[1:].strip(), []
            else:
                parts.append(line.strip().upper().replace('U', 'T'))
    if header is not None:
        out.append((header, ''.join(parts)))
    return out


def ensembl_fields(header):
    """{field: value} of an Ensembl FASTA header (`transcript_biotype:snoRNA gene_symbol:SNORD3A ...`), with `id`."""
    tokens = header.split()
    fields = dict(t.split(':', 1) for t in tokens[1:] if ':' in t)
    fields['id'] = tokens[0]
    return fields


def molecules(unit, path, hairpins=None, functional_only=False):
    """[(name, sequence, anticodon)] of a unit's molecules (anticodon: tRNAs whose header names it, else None).
    `hairpins` [(name, sequence, mature spans)] gives the precursor unit's. `functional_only`: the other ncRNA's functional
    genes alone, no pseudogenes (the decoy catalogues, #509; the biological evaluation's flag keeps every gene)."""
    if unit == 'precursor-mirbase':
        return [(name, seq, spans) for name, seq, spans in hairpins]
    records = fasta(path)
    if unit == 'rRNA-refseq':
        by_kind = {}
        for header, seq in records:
            kind = REFSEQ_RRNA.get(header.split()[0].split('.')[0])
            if kind:
                by_kind[kind] = seq
        missing = sorted(set(REFSEQ_RRNA.values()) - set(by_kind))
        if missing:
            raise ValueError('{}: no {} rRNA record'.format(path, ', '.join(missing)))
        out = [(kind, by_kind[kind], None) for kind in ('18S', '5.8S', '28S', '5S')]
        pre, cuts = by_kind['45S'], []
        for kind in ('18S', '5.8S', '28S'):  # the spacers: the 45S outside its matures
            at = pre.find(by_kind[kind])
            if at < 0:
                raise ValueError('{}: the {} rRNA is not in the 45S pre-rRNA'.format(path, kind))
            cuts.append((at, at + len(by_kind[kind])))
        bounds = [0] + [x for cut in sorted(cuts) for x in cut] + [len(pre)]
        out += [(name, pre[bounds[2 * i]:bounds[2 * i + 1]], None) for i, name in enumerate(RRNA_SPACERS)]
        # the 5.8S long form's 5' end (from 7 nt before the 5.8S) and reads from one nt before the 28S start (#509)
        at58, at28 = pre.find(by_kind['5.8S']), pre.find(by_kind['28S'])
        out += [('5.8S_L', pre[max(0, at58 - 7):at58 + 20], None), ('28S_5p', pre[max(0, at28 - 1):at28 + 20], None)]
        return [m for m in out if m[1]]
    if unit == 'tRNA-gtrnadb':
        out = []
        for header, seq in records:
            name = header.split()[0].replace('Homo_sapiens_', '')
            codon = re.search(r'\(([ACGTU]{3})\)', header)
            if 'Undet' in name or not codon:
                continue
            out.append((name, seq if seq.endswith('CCA') else seq + 'CCA', codon.group(1).replace('U', 'T')))
        return out
    if unit in ('piRNA-pirnaclusterdb', 'tRNA-trailer'):
        return [(header.split()[0], seq, None) for header, seq in records]
    pick = {'rRNA-ensembl': lambda f: f.get('transcript_biotype') in ('rRNA', 'Mt_rRNA'),
            'tRNA-ensembl': lambda f: f.get('transcript_biotype') == 'Mt_tRNA',
            'Y_RNA-ensembl': lambda f: f.get('gene_symbol') in Y_RNAS,
            'snoRNA-ensembl': lambda f: f.get('transcript_biotype') in ('snoRNA', 'scaRNA'),
            'other_ncRNA-ensembl': lambda f: (f.get('transcript_biotype') == 'snRNA' or bool(OTHER_NCRNA.fullmatch(f.get('gene_symbol', ''))))
                                             and (not functional_only or functional(f.get('gene_symbol') or f['id'])),
            'mRNA-ensembl': lambda f: f.get('transcript_biotype') == 'protein_coding'}[unit]
    out = []
    for header, seq in records:
        fields = ensembl_fields(header)
        if pick(fields):
            seq = seq + 'CCA' if unit == 'tRNA-ensembl' and not seq.endswith('CCA') else seq
            out.append((fields.get('gene_symbol') or fields['id'], seq, None))
    return out


def embedded(molecules_by_unit, matures):
    """{class: {key: [molecule names]}}: the matures ({key: sequence}) that lie exactly inside a molecule of a unit of an
    EMBEDDING class ({unit: [(name, sequence, extra)]}); the synthetic generator's embedded matures (#412) and the
    biological evaluation's flag (#415)."""
    by_length = collections.defaultdict(dict)
    for key, seq in matures.items():
        by_length[len(seq)].setdefault(seq, key)
    out = collections.defaultdict(lambda: collections.defaultdict(list))
    for unit, mols in molecules_by_unit.items():
        cls = unit_class(unit)
        if cls not in EMBEDDING:
            continue
        for name, seq, _ in mols:
            for length, by_seq in by_length.items():
                for i in range(len(seq) - length + 1):
                    key = by_seq.get(seq[i:i + length])
                    if key and name not in out[cls][key]:
                        out[cls][key].append(name)
    return {cls: dict(keys) for cls, keys in out.items() if keys}


def allowed_differences(length):
    """Differences a mature of this length may have from a molecule and still be flagged as its fragment (#415): none
    under 18 nt, one at 18-19 nt, two from 20 nt; a chance match in the classes' few megabases stays unlikely."""
    return 0 if length < 18 else 1 if length < 20 else 2


GENERIC_LOCUS = re.compile(r'ENS[A-Z]*T\d+.*|.*(\dP|P\d+)|U\d+(atac)?|Y_RNA|7SK|Metazoa_SRP|snoU\d+\w*')


def functional(name):
    """A named gene that is not a pseudogene or a generic Rfam locus (RNU6-346P, U4, Y_RNA, an unnamed Ensembl
    transcript of any species: ENST, ENSMUST, ENSRNOT)."""
    return not GENERIC_LOCUS.fullmatch(name)


def kmer_index(mols):
    """{5-mer: [(molecule index, offset)]} of molecules [(name, sequence, extra)]."""
    index = collections.defaultdict(list)
    for m, (_, seq, _) in enumerate(mols):
        for i in range(len(seq) - 4):
            index[seq[i:i + 5]].append((m, i))
    return index


def candidates(index, query):
    """The distinct (molecule index, offset) at which `query` (at least 15 nt) may lie with at most two differences in its
    first 15 bases: one of its three disjoint 5-mers there is exact."""
    tried = set()
    for start in (0, 5, 10):
        for m, i in index.get(query[start:start + 5], ()):
            if (m, i - start) not in tried:
                tried.add((m, i - start))
                yield m, i - start


def near_embedded(molecules_by_unit, matures):
    """{class: {key: [(molecule name, differences)]}}: the matures ({key: sequence}) that lie inside a molecule of an
    EMBEDDING class exactly or with at most allowed_differences: mismatches, or bases beyond either end of the
    molecule (a mature on a tRNA's added CCA end, an entry with an extra base). The biological evaluation's flag (#415):
    miRBase holds entries from such molecules that differ from them by a base or two (sequencing errors, modifications,
    another copy). Differences only against functional genes: pseudogenes and generic loci overlap repeats that give
    miRBase families (miR-548 and RNU6 pseudogenes), so there only exact matches count. Candidates come from three
    disjoint 5-mers of the mature, of which one is exact."""
    out = collections.defaultdict(lambda: collections.defaultdict(dict))
    for unit, mols in molecules_by_unit.items():
        cls = unit_class(unit)
        if cls not in EMBEDDING:
            continue
        index = kmer_index(mols)
        for key, mature in matures.items():
            length, limit = len(mature), allowed_differences(len(mature))
            if length < 15:  # too short for the three seeds; exact only, as allowed_differences gives
                for name, seq, _ in mols:
                    if mature in seq:
                        out[cls][key][name] = 0
                continue
            for m, offset in candidates(index, mature):
                name, seq, _ = mols[m]
                if not functional(name):
                    limit_here = 0
                else:
                    limit_here = limit
                diff = 0
                for j, base in enumerate(mature):
                    k = offset + j
                    if not 0 <= k < len(seq) or seq[k] != base:
                        diff += 1
                        if diff > limit_here:
                            break
                if diff <= limit_here and diff < out[cls][key].get(name, limit + 1):
                    out[cls][key][name] = diff
    return {cls: {key: sorted(names.items()) for key, names in keys.items() if names} for cls, keys in out.items()
            if any(keys.values())}


def common_prefix(a, b):
    n = 0
    for x, y in zip(a, b):
        if x != y:
            break
        n += 1
    return n


def scan(mols, matures, downstream, substitutions=1, templated=2, tail=3):
    """{window: [(key, kind, molecule name)]}: the windows of molecules [(name, sequence, extra)] that a substitution- or
    tail-tolerant route could count as a mature ({key: sequence}; `downstream` {key: [the bases after the mature in each
    of its hairpins]}), #550:

    - `sub<k>`: the mature's length with k (1 to `substitutions`, at most 2) mismatches, from 15 nt (the seeds);
    - `tail<t>`: the mature, exact, then up to `templated` bases its hairpin has next (a templated extension), then t (1 to
      `tail`) bases that do not continue it.

    Exact matures are not windows (they are the embedded matures); a window may resemble several matures."""
    if not 1 <= substitutions <= 2:
        raise ValueError('scan: substitutions must be 1 or 2 (the seeds find no more), got {!r}'.format(substitutions))
    out = collections.defaultdict(list)
    index = kmer_index(mols)
    for key, mature in sorted(matures.items()):
        length = len(mature)
        for m, offset in (candidates(index, mature) if length >= 15 else ()):
            name, seq, _ = mols[m]
            if offset < 0 or offset + length > len(seq):
                continue
            window = seq[offset:offset + length]
            diff = sum(a != b for a, b in zip(window, mature))
            if 1 <= diff <= substitutions and (key, 'sub{}'.format(diff), name) not in out[window]:
                out[window].append((key, 'sub{}'.format(diff), name))
        nexts = [d or '' for d in downstream.get(key) or []]
        for m, (name, seq, _) in enumerate(mols):
            at = seq.find(mature)
            while at >= 0:
                after = seq[at + length:at + length + templated + tail]
                for e in range(1, len(after) + 1):
                    ext = after[:e]
                    k = max((common_prefix(ext, d) for d in nexts), default=0)   # its templated bases
                    if k <= templated and 1 <= e - k <= tail:
                        entry = (key, 'tail{}'.format(e - k), name)
                        if entry not in out[mature + ext]:
                            out[mature + ext].append(entry)
                at = seq.find(mature, at + 1)
    return dict(out)


def contained(molecules_by_unit, sequences):
    """{sequence: [classes]}: the sequences (reads) that lie exactly inside a molecule of a unit of an EMBEDDING class
    (#415). One length at a time: the set of every substring of that length of a unit's molecules, built and dropped."""
    by_length = collections.defaultdict(set)
    for seq in sequences:
        by_length[len(seq)].add(seq)
    out = collections.defaultdict(set)
    for length, wanted in sorted(by_length.items()):
        for unit, mols in molecules_by_unit.items():
            if unit_class(unit) not in EMBEDDING:
                continue
            present = {seq[i:i + length] for _, seq, _ in mols for i in range(len(seq) - length + 1)}
            for seq in wanted & present:
                out[seq].add(unit_class(unit))
    return {seq: sorted(classes) for seq, classes in out.items()}


def shares_of(parts):
    """{part: share} normalised to sum to 1, the parts with a share above 0."""
    kept = {p: float(s) for p, s in parts.items() if float(s) > 0}
    total = sum(kept.values())
    return {p: s / total for p, s in kept.items()} if total else {}


class Decoys:
    """The declared units' fragment catalogues, the embedded miRNAs, and the decoy rows of mixed and probe samples."""

    def __init__(self, spec, sources, universe, hairpins, reads, seed, avoid=()):
        self.spec = dict(DEFAULTS, **spec)
        self.rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(1,)))
        self.reads = reads.fork(self.rng)  # the miRNA reads' error and quality model, on this stream
        # `avoid`: the designed edited reads (#577 review), which no fragment and none of its error reads may be
        self.forbidden, self.min_length = reads.forbidden | set(avoid), reads.min_length
        self.reads.forbidden = self.forbidden
        if self.spec['length'][0] < self.min_length:
            raise ValueError('decoys: length starts at {}, below the filter\'s minimum read length {}; such reads never reach '
                             'a route'.format(self.spec['length'][0], self.min_length))
        self.kmers = {seq[i:i + OVERLAP] for _, seq, _ in hairpins for i in range(len(seq) - OVERLAP + 1)}
        # shorter fragments must not lie inside a hairpin (#509: 16-17 nt reads are the likeliest chance matches)
        self.site = {}   # per unit: the catalogue's fragments that cover a tRNA modification site
        self.short = {seq[i:i + k] for _, seq, _ in hairpins for k in range(self.min_length, OVERLAP) for i in range(len(seq) - k + 1)}
        self.units = list(self.spec['load'])
        declared = self.spec.get('parts') or {}
        self.parts = {u: shares_of(dict(PARTS.get(u) or {}, **(declared.get(u) or {}))) for u in self.units if PARTS.get(u) or declared.get(u)}
        self.molecules = {u: molecules(u, sources.get(UNITS[u]) if UNITS[u] else None, hairpins, functional_only=True) for u in self.units}
        empty = [u for u in self.units if not self.molecules[u]]
        if empty:
            raise ValueError('decoys: no molecules for {}'.format(', '.join(empty)))
        self.catalogue = {u: self.draw_catalogue(u) for u in self.units}
        self.embedded = self.find_embedded(universe)
        self.matures = {rep: universe.mirnas[rep]['sequence'] for reps in self.embedded.values() for rep in reps}

    def lengths(self, low=None, high=None):
        lo, hi = self.spec['length']
        return int(self.rng.integers(low or lo, (high or hi) + 1))

    def fragment(self, unit, name, seq, extra, kind=None):
        """(fragment, type) of one molecule, or None; `kind`: the part drawn (tRNA fragment type, Y RNA or snoRNA piece)."""
        cls, rng = unit_class(unit), self.rng
        n = len(seq)
        if unit == 'tRNA-trailer':  # tRF-1: from RNase Z's cut after the gene into the terminator's U tract
            end = n - int(rng.integers(0, 3))
            return (seq[:end], 'tRF-1') if end <= MAX_LENGTH else (seq[:self.lengths(16, 30)], 'tRF-1')
        if cls == 'tRNA':
            near = [i for i in range(28, min(40, n - 3)) if seq[i:i + 3] == extra] if extra else []
            anticodon = min(near, key=lambda i: abs(i - 33)) if near else min(33, n // 2)
            cut = anticodon + int(rng.integers(0, 3))  # angiogenin cuts in the anticodon loop
            start, end = {'5p_half': (0, cut), '3p_half': (cut, n)}.get(kind, (None, None))
            if kind == '5p_tRF':
                start, end = 0, self.lengths(16, 30)
            elif kind == '3p_tRF':
                start, end = n - self.lengths(18, 22), n
            elif kind == 'i_tRF':
                length = self.lengths(16, 30)
                if n - length - 20 < 10:
                    return None
                start = int(rng.integers(10, n - length - 10))
                end = start + length
            fragment = seq[start:end]
            inside = [p for p in TRNA_MODIFIED if start <= p < end]
            self.covers_site = bool(inside)   # whether the fragment can carry a modification (draw_catalogue's weights)
            if inside and rng.random() < float(self.spec['modification']):  # the read share is set by the weights
                p = max(inside) - start   # m1A58 where both: the common read-through
                fragment = fragment[:p] + rng.choice([b for b in 'ACGT' if b != fragment[p]]) + fragment[p + 1:]
                kind += ':m1A58' if p + start == TRNA_MODIFIED[1] else ':m1G9'
            return fragment, kind
        if cls == 'rRNA' and name in ('5.8S_L', '28S_5p'):  # the 5.8S long form's 5' end, reads from one nt before the 28S
            start = int(rng.integers(0, 3)) if name == '5.8S_L' else 0
            length = self.lengths(16, 19 if name == '5.8S_L' else 20)
            return seq[start:start + length], 'end'
        if cls in END_LENGTHS:
            lo, hi = END_LENGTHS[cls]
            if kind == '3p_region':  # Y RNA: 22-27 nt ending a few nt before the annotated end
                length = self.lengths(22, 27)
                end = n - Y_RNA_3P_GAP + int(rng.integers(-2, 3))
                if end - length < 0:
                    return None
                return seq[end - length:end], kind
            length = min(self.lengths(lo, hi), n)
            start = {'5p_end': 0, '3p_end': n - length}.get(kind)
            if start is None:
                start = int(rng.integers(0, n - length + 1))
            return seq[start:start + length], kind
        if cls == 'piRNA':
            length = self.lengths(24, 32)
            if n < length:
                return None
            if rng.random() < float(self.spec['pirna_5u']):
                ts = [m.start() for m in re.finditer('T', seq[:n - length + 1])]
                start = int(rng.choice(ts)) if ts else 0
            else:
                start = int(rng.integers(0, n - length + 1))
            return seq[start:start + length], '5U' if seq[start] == 'T' else 'other'
        if cls == 'precursor':
            free = []  # stretches of the hairpin outside its matures
            last = 0
            for a, b in sorted(extra) + [(n, n)]:
                if a - last >= 16:
                    free.append((last, a))
                last = max(last, b)
            if not free:
                return None
            a, b = free[int(rng.integers(len(free)))]
            length = min(self.lengths(), b - a)
            start = int(rng.integers(a, b - length + 1))
            return seq[start:start + length], 'loop' if 0 < start and start + length < n else 'flank'
        length = self.lengths()
        if n < length:
            return None
        start = int(rng.integers(0, n - length + 1))
        return seq[start:start + length], 'fragment'

    def acceptable(self, unit, fragment):
        if not self.min_length <= len(fragment) <= MAX_LENGTH or set(fragment) - set('ACGT') or fragment in self.forbidden:
            return False
        if unit == 'precursor-mirbase':
            return True  # outside the matures by construction
        if len(fragment) < OVERLAP:
            return fragment not in self.short
        return not any(fragment[i:i + OVERLAP] in self.kmers for i in range(len(fragment) - OVERLAP + 1))

    def part_molecules(self, unit, part):
        """The molecules a part draws from: an rRNA part its molecule (the spacers: the four), other parts all of the unit's."""
        mols = self.molecules[unit]
        if unit == 'rRNA-refseq':
            names = RRNA_SPACERS if part == 'spacers' else (part,)
            return [m for m in mols if m[0] in names]
        if unit == 'other_ncRNA-ensembl':
            family = lambda name: next((f for f, pat in OTHER_NCRNA_FAMILIES.items() if re.fullmatch(pat, name)), 'other')
            return [m for m in mols if family(m[0]) == part]
        return mols

    def draw_catalogue(self, unit):
        """[(fragment, origin)] and their weights: up to `fragments` distinct fragments of a unit. A unit with parts
        (self.parts) draws each part's share of them, at least one, and scales the part's weights to its share of the
        reads; within a tRNA part, the fragments with a modification mismatch to `modification` of it."""
        wanted, seen, out, part_of, eligible = int(self.spec['fragments']), set(), [], [], []
        parts = self.parts.get(unit) or {None: 1.0}
        for part, share in parts.items():
            mols = self.part_molecules(unit, part) if part else self.molecules[unit]
            target, found = max(1, round(wanted * share)), 0
            for _ in range(50 * target if mols else 0):
                if found >= target:
                    break
                name, seq, extra = mols[int(self.rng.integers(len(mols)))]
                self.covers_site = False
                drawn = self.fragment(unit, name, seq, extra, part)
                if drawn is None or drawn[0] in seen or not self.acceptable(unit, drawn[0]):
                    continue
                seen.add(drawn[0])
                out.append((drawn[0], '{}:{}'.format(name, drawn[1])))
                part_of.append(part)
                eligible.append(self.covers_site)
                found += 1
        if not out:
            raise ValueError('decoys: no acceptable fragment of {}'.format(unit))
        weights = np.exp(self.rng.normal(0, float(self.spec['weight_sd']), len(out)))
        if None in parts:
            return out, weights / weights.sum()
        present = {p: s for p, s in parts.items() if p in part_of}
        total = sum(present.values())
        modified = np.array([o.endswith((':m1G9', ':m1A58')) for _, o in out])
        covers = np.array(eligible)
        self.site[unit] = covers   # the fragments that cover m1A58 or m1G9
        share = float(self.spec['modification'])
        for part, s in present.items():
            idx = np.array([p == part for p in part_of])
            weights[idx] *= s / total / weights[idx].sum()
            # tRNA: of the reads of fragments that cover m1A58 or m1G9, the share `modification` carries the mismatch; the
            # fragments that cover neither keep their weight (#538 review)
            site = idx & covers
            if unit_class(unit) == 'tRNA' and (site & modified).any() and (site & ~modified).any():
                mass = weights[site].sum()
                for mask, fraction in ((site & modified, share), (site & ~modified, 1 - share)):
                    weights[mask] *= mass * fraction / weights[mask].sum()
        return out, weights / weights.sum()

    def find_embedded(self, universe):
        """{class: {miRNA representative: [molecule names]}}: the organism's miRBase matures that lie exactly inside a
        molecule of an EMBEDDING class's declared units."""
        return embedded({u: self.molecules[u] for u in self.units},
                        {rep: m['sequence'] for rep, m in universe.mirnas.items() if m['loci']})

    def draw_overlaps(self, excluded=()):
        """{class: ([(fragment, origin, source)], weights)}: up to `fragments` distinct fragments per EMBEDDING class of the
        host molecules of its embedded matures (not those `excluded`, the carrier), each covering at least half of the
        mature and no read a miRNA could give; origin `<molecule>:overlap:<mature representative>`."""
        out = {}
        for cls in sorted(self.embedded):
            hosts = []
            for unit in self.units:
                if unit_class(unit) != cls:
                    continue
                for name, seq, _ in self.molecules[unit]:
                    for rep, names in self.embedded[cls].items():
                        if rep in excluded or name not in names:
                            continue
                        mature = self.matures[rep]
                        at = seq.find(mature)
                        while at >= 0:
                            hosts.append((name, seq, rep, at, at + len(mature), unit.rsplit('-', 1)[1]))
                            at = seq.find(mature, at + 1)
            if not hosts:
                continue
            wanted, seen, found = int(self.spec['fragments']), set(), []
            for _ in range(50 * wanted):
                if len(found) >= wanted:
                    break
                name, seq, rep, a, b, source = hosts[int(self.rng.integers(len(hosts)))]
                length, cover = self.lengths(), (b - a + 1) // 2
                low, high = max(0, a + cover - length), min(len(seq) - length, b - cover)
                if high < low:
                    continue
                start = int(self.rng.integers(low, high + 1))
                fragment = seq[start:start + length]
                if fragment in seen or fragment in self.forbidden or set(fragment) - set('ACGT'):
                    continue
                seen.add(fragment)
                found.append((fragment, '{}:overlap:{}'.format(name, rep), source))
            if found:
                weights = np.exp(self.rng.normal(0, float(self.spec['weight_sd']), len(found)))
                out[cls] = (found, weights / weights.sum())
        return out

    def draw(self, unit, n):
        """{catalogue index: reads} of n reads of a unit."""
        drawn = self.rng.multinomial(n, self.catalogue[unit][1])
        return {i: int(k) for i, k in enumerate(drawn) if k}

    def mixed(self, library, nuisance):
        """[(class, source, origin, read, count, error positions)] of a mixed sample of library size `library` (#509: its
        library, not its miRNA reads after the design)."""
        rows = []
        factor = 2 ** (float(self.spec['nuisance']) * nuisance)
        for unit in self.units:
            n = int(self.rng.poisson(float(self.spec['load'][unit]) * library * factor))
            cls, source = unit.rsplit('-', 1)
            for i, k in self.draw(unit, n).items():
                fragment, origin = self.catalogue[unit][0][i]
                rows += [(cls, source, origin, read, c, hits) for read, c, hits in self.reads.with_errors(fragment, k)]
        return rows

    def probe(self, unit, n):
        """[(class, source, origin, read, count, ())] of a probe sample's n reads of one unit, without errors."""
        cls, source = unit.rsplit('-', 1)
        return [(cls, source, self.catalogue[unit][0][i][1], self.catalogue[unit][0][i][0], k, ()) for i, k in self.draw(unit, n).items()]


# Near look-alike decoys (#550): the classes' windows that a substitution- or tail-tolerant route could count as a
# miRBase mature (scan), a unit `<class>-lookalike` per class, declared under `synthetic.lookalikes`.
LOOKALIKE_UNITS = {'tRNA-lookalike': ('tRNA-gtrnadb', 'tRNA-trailer'), 'rRNA-lookalike': ('rRNA-refseq',), 'Y_RNA-lookalike': ('Y_RNA-ensembl',),
                   'snoRNA-lookalike': ('snoRNA-ensembl',), 'other_ncRNA-lookalike': ('other_ncRNA-ensembl',)}
LOOKALIKE_DEFAULTS = {'substitutions': 1, 'templated': 2, 'tail': 3, 'weight_sd': 1.5, 'modification': 0.2, 'nuisance': 0.0, 'group': 0.0}
LOOKALIKE_COLUMNS = ('unit', 'read', 'molecules', 'kind', 'resembles', 'resembles_name', 'weight')


class LookAlikes:
    """The look-alike units (#550): each unit's windows (scan over its classes' molecules, functional genes only) that
    are not a read any miRNA could give, a tRNA window that covers m1A58 or m1G9 also with a mismatch there (a share
    `modification` of its reads), with lognormal weights (`weight_sd`). Mixed samples get `load[unit]` reads per read of
    the library, times 2^(`nuisance` x the nuisance score) and 2^(`group` x the group score, -1/2 or +1/2: a change between
    the groups, #550's DE scenario), Poisson, with sequencing errors; probe samples the unit's reads without errors. All
    drawn from a stream of their own, after every other draw, so the other reads are the same with or without them."""

    def __init__(self, spec, sources, universe, hairpins, reads, seed, avoid=()):
        self.spec = dict(LOOKALIKE_DEFAULTS, **spec)
        self.rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(5,)))
        self.reads = reads.fork(self.rng)
        # the probe samples draw and write from a stream of their own, so a scenario's mixed samples (their load, their
        # number) leave them as they are, read for read and in their qualities (#577 review)
        self.probe_rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(8,)))
        self.probe_reads = reads.fork(self.probe_rng)
        # `avoid`: the designed edited reads (#577 review): no window, modified window or error read of one may be such a
        # read, or a route that counts it on the miRNA would seem to recover the edit
        self.forbidden, self.min_length = reads.forbidden | set(avoid), reads.min_length
        self.reads.forbidden = self.probe_reads.forbidden = self.forbidden
        self.units = list(self.spec['load'])
        self.names = {rep: m['name'] for rep, m in universe.mirnas.items()}
        matures = {rep: m['sequence'] for rep, m in universe.mirnas.items() if m['loci']}
        downstream = {rep: [f[1] if f else None for f in m['flanks']] for rep, m in universe.mirnas.items()}
        self.catalogue, self.table = {}, []
        for unit in self.units:
            mols = [m for u in LOOKALIKE_UNITS[unit] for m in molecules(u, sources.get(UNITS[u]), hairpins, functional_only=True)]
            found = scan(mols, matures, downstream, int(self.spec['substitutions']), int(self.spec['templated']), int(self.spec['tail']))
            entries = []   # (read, origin, resembled representatives, modified, hits)
            settings = (int(self.spec['substitutions']), int(self.spec['templated']), int(self.spec['tail']))
            for window in sorted(found):
                if not self.acceptable(window):
                    continue
                hits = found[window]
                reps = sorted({k for k, _, _ in hits})
                origin = '{}:{}:{}'.format(hits[0][2], hits[0][1], ','.join(reps))
                entries.append((window, origin, reps, False, hits))
                sites = self.sites(unit, mols, window)
                if sites:
                    p = max(sites)   # m1A58 where both, as decoys draw them
                    modified = window[:p] + self.rng.choice([b for b in 'ACGT' if b != window[p]]) + window[p + 1:]
                    if self.acceptable(modified):
                        # the matures the modified read itself resembles, with the same tolerances: the substitution can
                        # move it away from the window's mature or towards another (#577 review); the origin keeps the
                        # window it came from
                        mhits = [(k, kind, hits[0][2]) for k, kind, _ in
                                 scan([('modified', modified, None)], matures, downstream, *settings).get(modified, [])]
                        entries.append((modified, origin + ':modified', sorted({k for k, _, _ in mhits}), True, mhits))
            if not entries:
                raise ValueError('lookalikes: no window of {} resembles a miRBase mature'.format(unit))
            weights = np.exp(self.rng.normal(0, float(self.spec['weight_sd']), len(entries)))
            share = float(self.spec['modification'])
            for i, (_, origin, _, modified, _) in enumerate(entries):   # a modified window takes its share of the window's weight
                if modified:
                    weights[i] = weights[i - 1] * share
                    weights[i - 1] *= 1 - share
            weights /= weights.sum()
            self.catalogue[unit] = ([(read, origin, reps) for read, origin, reps, _, _ in entries], weights)
            for (read, origin, reps, modified, hits), w in zip(entries, weights):
                kinds = sorted({kind for _, kind, _ in hits})
                self.table.append((unit, read, ','.join(sorted({n for _, _, n in hits})) or origin.split(':', 1)[0],
                                   ','.join((['modified'] if modified else []) + kinds), ','.join(reps),
                                   ','.join(self.names[r] for r in reps), round(float(w), 6)))

    def acceptable(self, read):
        return self.min_length <= len(read) <= MAX_LENGTH and not set(read) - set('ACGT') and read not in self.forbidden

    @staticmethod
    def sites(unit, mols, window):
        """0-based positions in the window of m1G9 and m1A58 of a mature tRNA (gtrnadb) it lies in; none for other units."""
        if unit != 'tRNA-lookalike':
            return []
        for name, seq, extra in mols:
            if extra is None:   # trailers
                continue
            at = seq.find(window)
            if at >= 0:
                return [p - at for p in TRNA_MODIFIED if at <= p < at + len(window)]
        return []

    def draw(self, unit, n, excluded=(), rng=None):
        """{catalogue index: reads} of n reads of a unit; windows resembling an `excluded` miRNA (the carrier) left out;
        drawn from `rng` (default the mixed samples' stream)."""
        reads, weights = self.catalogue[unit]
        weights = np.array([0.0 if set(reps) & set(excluded) else w for (_, _, reps), w in zip(reads, weights)])
        if not weights.sum():
            return {}
        drawn = (rng or self.rng).multinomial(n, weights / weights.sum())
        return {i: int(k) for i, k in enumerate(drawn) if k}

    def mixed(self, library, group, nuisance):
        """[(class, source, origin, read, count, error positions)] of a mixed sample of library size `library`, its group
        score (-1/2 or +1/2) and nuisance score."""
        rows = []
        factor = 2 ** (float(self.spec['nuisance']) * nuisance + float(self.spec['group']) * group)
        for unit in self.units:
            n = int(self.rng.poisson(float(self.spec['load'][unit]) * library * factor))
            cls, source = unit.rsplit('-', 1)
            for i, k in self.draw(unit, n).items():
                read, origin, _ = self.catalogue[unit][0][i]
                rows += [(cls, source, origin, r, c, hits) for r, c, hits in self.reads.with_errors(read, k)]
        return rows

    def probe(self, unit, n, excluded=()):
        """[(class, source, origin, read, count, ())] of a probe sample's n reads of one unit, without errors, from the
        probe stream."""
        cls, source = unit.rsplit('-', 1)
        return [(cls, source, self.catalogue[unit][0][i][1], self.catalogue[unit][0][i][0], k, ())
                for i, k in self.draw(unit, n, excluded, self.probe_rng).items()]
