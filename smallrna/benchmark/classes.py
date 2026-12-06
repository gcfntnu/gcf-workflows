"""RNA classes and read lengths across routes (#504).

Each route's own class assignment, read from the files it writes per read sequence, mapped to one common set of
classes, with read lengths, so routes can be compared beyond miRNA. Nothing is quantified again.

Routes and their sources (`quant/<route>/` for UNITAS and biocore 2.0, the benchmark's `benchmark/<route>/` for the
others, #659; project_files.route_dir):
- UNITAS: `unitas/<sample>/unitas.full_annotation_matrix.txt` (sequence, reads, annotations), read as the route's
  object counts it (unitas_ncrna.py, #555), with that script's own code and the dump the run recorded
  (`quant/unitas/reference.tsv`): a read's labels go to the units of the classes with the lowest level, shared in
  proportion to each unit's reads alone over the samples the route counted; miRNA, low complexity, piRNA-cluster
  (the object's `no annotation` part, here piRNA), spike-in and contaminant reads as the script counts them;
  unannotated reads are unassigned. Each sample's classes must be the object's exported `class_counts.tsv`. UNITAS's
  own even split over a read's annotations (its `annotation_summary.txt`) is kept for the depth series (#409,
  unitas_sequences below).
- miRge3: `mapped.csv`, one class column filled per sequence (miRge3 assigns sequentially); exact and isomiR miRNA are
  miRNA. `mapped.csv` and `unmapped.csv` together hold every filtered read, so they are also the reads' lengths when
  miRge3 is evaluated (the baseline below).
- TEsmall: `<sample>/<sample>.anno.rlen.info` (its classes by read length); `<sample>.rRNA.bam`, the reads TEsmall's
  rRNA filter removed before mapping (rRNA, by length); `count_summary.txt` for its structural RNA by type (`tRNA:`,
  `snoRNA`, …), totals only: TEsmall's lengths have structural RNA as one class. Its 3' tRF pass is left out.
- tiny-count: `<sample>/assigned_nt_len_dist.csv`, its assigned reads (miRNA features only) by length.
- nf-core/smrnaseq: `joined_samples_mirtop.tsv`, or each sample's `mirtop/<sample>/counts/mirtop.tsv` where a
  project's cleanup removed the joined table; one row per collapsed read, its first, as the route counts (adapters.py).
- biocore_miraligner: its isomiR tables (adapters.py), a read divided between its miRNAs; miRNA only.
- biocore 2.0 (`biocore`): `<sample>/assigned.tsv.gz`, its assignment of each read sequence (status, candidates and
  their classes, which are the common ones). A read with several candidates is shared among them by the route's own
  rule (biocore_tables.shares, in proportion to each candidate's reads alone over the samples the route counted), so
  each sample's classes are the route's `class_counts.tsv`; the parser checks that. Reads without a feature, without
  a usable alignment or without an alignment are unassigned. With native spike-ins the baseline holds the spike-in
  reads the bowtie filter removed before the route: they are its `spike-in` class, by length from the filter's
  alignments (filter_spikeins, #649). So for every route that reads the filter's reads (FILTER_SPIKEIN_ROUTES, #651).
- biocore_htseq: `<sample>/isomir.tsv` (miRBase miRNAs) and, where the route writes them (#503), `<sample>/ncrna.tsv`,
  each sequence's reads divided between the distinct types of its features, as the earlier pipeline's class totals.
  A read can be in both (the pipeline's split per alignment record), so its unassigned reads are those of sequences
  in neither table.

Common classes (CLASSES) and states per route (STATES): `reported`; `lumped` into a coarser class the route reports
instead (miRge3's `ncrna others`, TEsmall's structural RNA and gene exons); `totals only` (TEsmall's structural RNA by
type); FILTER_SPIKEIN_STATE (`other` of a route that reports none, holding only the filter's spike-in reads, #651);
`not reported`; `not available` (a route's file missing, e.g. TEsmall's rRNA BAM). A native class the mapping does not know becomes `unmapped`, with its name kept.

Baseline: each sample's filtered reads by length, from miRge3's tables or else the filtered FASTQ; `unassigned` is the
baseline minus the reads a route assigned. Shares are of the baseline's reads.
"""
import collections
import csv
import functools
import gzip
import re
import struct
from pathlib import Path

import adapters
# the official routes' own code (adapters puts the route scripts on the path): biocore 2.0's share rule and UNITAS's
# class precedence, so the classes here are their objects'
import biocore_tables
import project_files  # the command that remakes the spike-in filter's files
import unitas_mirgff3
import unitas_ncrna

CLASS_MAP = Path(__file__).resolve().parents[1] / 'rules' / 'quant' / 'rna_classes.tsv'

CLASSES = ('miRNA', 'miRNA (other species)', 'hairpin', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'misc ncRNA', 'piRNA',
           'lncRNA', 'mRNA', 'intron', 'pseudogene', 'TE', 'low complexity', 'ncRNA (miRge3, lumped)',
           'structural RNA (TEsmall, lumped)', 'gene exons (TEsmall, lumped)', 'other', 'unmapped', 'unassigned')
LUMP_MIRGE3, LUMP_TESMALL, LUMP_EXONS = 'ncRNA (miRge3, lumped)', 'structural RNA (TEsmall, lumped)', 'gene exons (TEsmall, lumped)'
ROUTES = ('unitas', 'biocore', 'mirge3', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')

NATIVE = {
    'miRNA': 'miRNA', 'exact miRNA': 'miRNA', 'isomiR miRNA': 'miRNA', 'miRBase miRNA': 'miRNA', 'mature_miRNA': 'miRNA',
    'miRNA (other species)': 'miRNA (other species)',
    'hairpin': 'hairpin', 'hairpin miRNA': 'hairpin', 'pre_miRNA': 'hairpin', 'precursor_RNA': 'hairpin',
    'miRNA (RNAcentral/Ensembl)': 'hairpin',
    'tRNA': 'tRNA', 'Mt_tRNA': 'tRNA', 'mature tRNA': 'tRNA', 'primary tRNA': 'tRNA',
    'rRNA': 'rRNA', 'Mt_rRNA': 'rRNA', 'rRNA_pseudogene': 'rRNA', 'rRNA (pre-filter)': 'rRNA',
    'snoRNA': 'snoRNA', 'scaRNA': 'snoRNA', 'snRNA': 'snRNA',
    'misc_RNA': 'misc ncRNA', 'misc ncRNA': 'misc ncRNA', 'Y_RNA': 'misc ncRNA', 'vault_RNA': 'misc ncRNA', 'scRNA': 'misc ncRNA',
    'SRP_RNA': 'misc ncRNA', 'RNase_P_RNA': 'misc ncRNA', 'RNase_MRP_RNA': 'misc ncRNA', 'ribozyme': 'misc ncRNA',
    'hammerhead_ribozyme': 'misc ncRNA', 'telomerase_RNA': 'misc ncRNA', 'sRNA': 'misc ncRNA', 'guide_RNA': 'misc ncRNA',
    'autocatalytically_spliced_intron': 'misc ncRNA', '7SK': 'misc ncRNA', '7SK_RNA': 'misc ncRNA',
    'piRNA': 'piRNA', 'piRNA_cluster': 'piRNA', 'piRNA cluster': 'piRNA',
    'lncRNA': 'lncRNA', 'lincRNA': 'lncRNA', 'antisense': 'lncRNA', 'antisense_RNA': 'lncRNA',
    'processed_transcript': 'lncRNA', 'sense_intronic': 'lncRNA', 'sense_overlapping': 'lncRNA',
    '3prime_overlapping_ncRNA': 'lncRNA', 'bidirectional_promoter_lncRNA': 'lncRNA', 'macro_lncRNA': 'lncRNA',
    'non_coding': 'lncRNA', 'TEC': 'lncRNA',
    'protein_coding': 'mRNA', 'mRNA': 'mRNA', 'exon': LUMP_EXONS, 'nonsense_mediated_decay': 'mRNA',
    'non_stop_decay': 'mRNA', 'retained_intron': 'mRNA', 'protein_coding_CDS_not_defined': 'mRNA',
    'protein_coding_LoF': 'mRNA',
    'intron': 'intron', 'sense_TE': 'TE', 'anti_TE': 'TE', 'low_complexity': 'low complexity',
    'ncrna others': LUMP_MIRGE3, 'structural_RNA': LUMP_TESMALL,
    'ncRNA': 'other', 'other': 'other', 'spike-in': 'other', 'contaminant': 'other', 'artifact': 'other', 'misc_rna': 'other',
}
TRF_NAME = re.compile(r"^(\d+p-tR-half|tRF-1|misc-tRF|tRNA-leader|\d'tRF|\d'CCA-tRF|\d'tR-half|\d+p-tRF|3p-CCA-tRF)")

ALL = set(CLASSES)
STATES = {
    # UNITAS's ncRNA references have no Ensembl miRNA genes, so no hairpin class (its miRBase hairpins are miRNA)
    'unitas': {c: 'reported' for c in ('miRNA', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'misc ncRNA', 'piRNA', 'lncRNA', 'mRNA',
                                        'pseudogene', 'low complexity', 'other')},
    'mirge3': {**{c: 'reported' for c in ('miRNA', 'hairpin', 'tRNA', 'rRNA', 'snoRNA', 'mRNA', LUMP_MIRGE3, 'other')},
               **{c: 'lumped in ' + LUMP_MIRGE3 for c in ('snRNA', 'misc ncRNA', 'lncRNA', 'pseudogene')}},
    'tesmall': {**{c: 'reported' for c in ('miRNA', 'hairpin', 'rRNA', 'piRNA', 'intron', 'TE', LUMP_TESMALL, LUMP_EXONS)},
                **{c: 'totals only (in {})'.format(LUMP_TESMALL) for c in ('tRNA', 'snoRNA', 'snRNA', 'misc ncRNA')},
                **{c: 'lumped in ' + LUMP_EXONS for c in ('mRNA', 'lncRNA', 'pseudogene')}},
    'biocore': {c: 'reported' for c in ('miRNA', 'hairpin', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'misc ncRNA', 'lncRNA', 'mRNA',
                                         'pseudogene', 'other')},
    'tinyrna': {'miRNA': 'reported'}, 'smrnaseq': {'miRNA': 'reported'}, 'biocore_miraligner': {'miRNA': 'reported'},
    'biocore_htseq': {c: 'reported' for c in ('miRNA', 'hairpin', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'misc ncRNA', 'lncRNA',
                                               'mRNA', 'pseudogene', 'other')},
}


def common(native):
    """The common class of a native class name; `unmapped` for one the mapping does not know."""
    if native in NATIVE:
        return NATIVE[native]
    if native.endswith('pseudogene'):
        return 'pseudogene'
    if re.match(r'^(IG|TR)_[A-Z]+_gene$', native):
        return 'mRNA'
    if native.startswith('structural_RNA:'):  # TEsmall's structural RNA by type (totals only)
        return common(native.split(':', 1)[1])
    return 'unmapped'


def _float(text):
    return float(text) if text not in ('', 'NA') else 0.0


class Counts:
    """A route's reads per sample: by (native class, length) (length None: a total without lengths) and the reads it
    assigned at all, by length (for `unassigned`)."""

    def __init__(self):
        self.classes = collections.defaultdict(collections.Counter)
        self.assigned = collections.defaultdict(collections.Counter)
        self.unavailable = {}  # {class: reason}: a file the route writes is missing, so its reads would look unassigned

    def add(self, sample, native, length, reads):
        if reads:
            self.classes[sample][(native, length)] += reads


# --- the routes

def unitas_native(head, vocabulary, mirna):
    """UNITAS's native class of an annotation head. A tRNA fragment (`<type> from <tRNA>`: the fragment types of
    unitas_ncrna.py, `tRF-leader` included, #632) is Mt_tRNA by its tRNA's name (MT-, mt-), else tRNA. Rat's
    accession-named mitochondrial tRNAs (`AY172581.1-ENSRNOG…`) read as tRNA here: common() joins both into tRNA,
    the only use of this class (the depth series, unitas_feature), so they need no dump. UNITAS's heads of the
    workflow's added references (`Spikein`, `Contaminant`) are the object's classes of them (unitas_ncrna.ADDED).
    miRNA labels are those `mirna` accepts, the run's dump's (mirna_labels; #648): MirGeneDB's `Let-7-P1b-5p` as much
    as miRBase's `let-7a-5p`. UNITAS runs with -species_miR_only, so a miRNA-like name outside the dump is no miRNA of
    the run; it stays its own name, which common() reports as unmapped."""
    if head in unitas_ncrna.ADDED:
        return unitas_ncrna.ADDED[head]
    if mirna(head):
        return 'miRNA'
    if head in vocabulary and head != 'miRNA':
        return head
    fragment = unitas_ncrna.FRAGMENT.fullmatch(COORDINATES.sub('', head))
    if fragment:
        return 'Mt_tRNA' if unitas_ncrna.rna_classes.is_mitochondrial(fragment.group(2)) else 'tRNA'
    if TRF_NAME.match(head) or ' from tRNA-' in head or ' from MT-' in head or ' from mt-' in head:
        return 'Mt_tRNA' if (' from MT-' in head or ' from mt-' in head) else 'tRNA'
    if head == 'Mt_rRNA':
        return 'Mt_rRNA'
    if head.startswith('piR-cluster') or head.startswith('piR-'):
        return 'piRNA cluster'
    return head


PASS1 = {}  # a route's first pass by its files (path, time, size): decoy scoring reads a route once per source and part


def files_key(*paths):
    return tuple((str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in paths)


def route_code(function):
    """The route scripts stop with sys.exit (their fail()); a ValueError here, so summarize notes the route and goes on."""
    @functools.wraps(function)
    def wrapper(*args, **kw):
        try:
            return function(*args, **kw)
        except SystemExit as error:
            raise ValueError(str(error)) from None
    return wrapper


def object_classes(path):
    """(samples, [(class_id, [counts])]) of an exported class_counts.tsv (smallrna_mudata.py export)."""
    with open(path, newline='') as fh:
        table = list(csv.reader(fh, delimiter='\t'))
    if not table or table[0][:1] != ['class_id']:
        raise ValueError('{}: expected a class_id column first'.format(path))
    return table[0][1:], [(row[0], [float(v) for v in row[1:]]) for row in table[1:]]


def check_classes(out, samples, counted, expected, where):
    """Stops unless each of `samples`' classes, by native name, are `expected` ({native: [counts]} in `counted` order;
    a class it lacks is 0), to three decimals."""
    natives = set(expected) | {n for sample in samples for n, _ in out.classes[sample]}
    for native in sorted(natives):
        values = expected.get(native, [0.0] * len(counted))
        for sample in samples:
            got = sum(r for (n, _), r in out.classes[sample].items() if n == native)
            value = values[counted.index(sample)]
            if abs(got - value) > 1e-3 + 1e-9 * abs(value):
                raise ValueError('{} {}: {:g} reads from the read table, {:g} in {}'.format(sample, native, round(got, 3), value, where))


def unitas_reference(quant):
    """(dump, organism) of the project's UNITAS run: the `dump` row of quant/unitas/reference.tsv, the run's own record,
    and the organism its name carries (UNITAS_refdump_<organism>, gcfdb/unitas.db)."""
    record = Path(quant) / 'unitas' / 'reference.tsv'
    with open(record, newline='') as fh:
        rows = {row['field']: row['value'] for row in csv.DictReader(fh, delimiter='\t')}
    dump = Path(rows.get('dump') or '')
    match = re.fullmatch(r'UNITAS_refdump_([a-z]+_[a-z_]+)', dump.name)
    if not match:
        raise ValueError('{}: no dump row naming a UNITAS_refdump_<organism> folder'.format(record))
    return (dump if dump.is_absolute() else Path(quant).parents[3] / dump), match.group(1)


def unitas_counted_spikeins(quant):
    """Whether UNITAS counted the spike-ins itself (filter.spikein.quantifier: native): its totals (unitas/ncrna/
    totals.tsv, an input of its object) have a spike-in row, zero included, exactly then (unitas_ncrna.py --totals).
    With the bowtie spike-in filter they have none, and the object's spike-in row is the filter's (#574)."""
    path = Path(quant) / 'unitas' / 'ncrna' / 'totals.tsv'
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        if 'class' not in (reader.fieldnames or ()):
            raise ValueError('{}: no class column'.format(path))
        return any(row['class'] == unitas_ncrna.SPIKEIN for row in reader)


@route_code
def unitas(quant, samples, skip=frozenset()):
    quant = Path(quant)
    exported = quant / 'unitas' / 'export' / 'class_counts.tsv'
    counted, table = object_classes(exported)
    matrix = lambda sample: quant / 'unitas' / 'unitas' / sample / 'unitas.full_annotation_matrix.txt'  # noqa: E731
    key = ('unitas', files_key(quant / 'unitas' / 'reference.tsv', *map(matrix, counted)))
    if key not in PASS1:
        dump, organism = unitas_reference(quant)
        _, hairpins = unitas_mirgff3.dump_hairpins(dump)
        feats, _ = unitas_mirgff3.features(unitas_mirgff3.dump_matures(dump, organism), hairpins)
        labels = unitas_ncrna.Labels(CLASS_MAP, feats, hairpins, unitas_ncrna.mitochondrial_trnas(dump))
        alone = collections.defaultdict(float)
        for path in map(matrix, counted):
            for line, _, count, names in unitas_ncrna.matrix_rows(path):
                kind, units = labels.read(names, '{}:{}'.format(path, line))
                if kind == 'units' and len(units) == 1:
                    alone[units[0]] += count
        PASS1[key] = labels, alone
    labels, alone = PASS1[key]
    out = Counts()
    for sample in samples:
        path = matrix(sample)
        for line, read, count, names in unitas_ncrna.matrix_rows(path):
            kind, units = labels.read(names, '{}:{}'.format(path, line))
            if read in skip or kind == unitas_ncrna.UNANNOTATED_PART:
                continue
            out.assigned[sample][len(read)] += count
            if kind == 'units':  # the #554 share, as unitas_ncrna.write()
                evidence = [alone.get(u, 0.0) for u in units]
                total = sum(evidence)
                for unit, weight in zip(units, evidence):
                    out.add(sample, labels.features[unit.feature]['class'], len(read), count * (weight / total if total else 1 / len(units)))
            elif kind == 'added':
                for row in units:
                    out.add(sample, row, len(read), count / len(units))
            else:  # miRNA, low_complexity or the piRNA-cluster part
                out.add(sample, 'piRNA cluster' if kind == unitas_ncrna.PIRNA_PART else kind, len(read), count)
    if not skip:
        # With the bowtie spike-in filter (filter.spikein.quantifier: bowtie, the default) the spike-in reads were
        # counted and removed before UNITAS read the rest, and the object's spike-in row is the filter's (#574): UNITAS's
        # reads hold none of them. The run's own totals tell which (unitas_counted_spikeins).
        prefiltered = any(c == unitas_ncrna.SPIKEIN for c, _ in table) and not unitas_counted_spikeins(quant)
        expected = collections.defaultdict(lambda: [0.0] * len(counted))
        for class_id, values in table:
            cls, _, part = class_id.partition('|')
            if (cls == unitas_ncrna.NO_ANNOTATION and part != unitas_ncrna.PIRNA_PART) or (cls == unitas_ncrna.SPIKEIN and prefiltered):
                continue
            native = 'piRNA cluster' if cls == unitas_ncrna.NO_ANNOTATION else cls
            expected[native] = [a + b for a, b in zip(expected[native], values)]
        check_classes(out, samples, counted, expected, exported)
    return out


COORDINATES = re.compile(r'\s*\(\d+-\d+\)$')       # ` (517-535)`: where the read lies in the record
ENSEMBL_GENE = re.compile(r'ENS[A-Z]*G\d+')
SILVA_SUBUNIT = re.compile(r'^(SSU|LSU):')          # SILVA records: one per genomic copy, counted by subunit
PIRNA_CLUSTER = re.compile(r'^piR-cluster:([^:]+)')  # `piR-cluster:Hsap_0125_2:24815296..24831604(17A->C)`
MISMATCH = re.compile(r'\((\d+[ACGTN]->[ACGTN],?)+\)$')
TRANSCRIPT = re.compile(r'[-_]\(\d+\)$')  # a gene's further transcripts: '<symbol>-<gene>_(n)', in dumps before 20-11-2026 '<symbol>-(n)'  # `miR-21-5p(12C->A)`: a hit with a mismatch, the same feature
UNASSIGNED = ('unassigned', 'unassigned')


def unitas_feature(annotation, vocabulary, mirna):
    """(common class, feature) of one UNITAS annotation of a read sequence (#409): the feature a class's detection
    counts. Ensembl records (`class|NAME-ENSG… (a-b)`) and tRNA fragments (`5p-tRF from MT-TS1-ENSG… (a-b)`) count
    by Ensembl gene where the record names one, else by record name without coordinates; SILVA rRNA copies by
    subunit (SSU, LSU); piRNA clusters by cluster; miRNAs and the rest by name. A mismatch UNITAS notes after a name
    (`miR-21-5p(12C->A)`) is the same feature. `mirna` as for unitas_native: a miRNA label is taken whole, since its
    mismatches can hold `|` (`miR-668-3p(22A->T|23C->A)`)."""
    annotation = annotation.strip()
    if mirna(annotation):
        return 'miRNA', annotation.split('(', 1)[0].strip()
    head, bar, record = annotation.partition('|')
    head = head.strip()
    cls = common(unitas_native(head, vocabulary, mirna))
    if bar:
        name = COORDINATES.sub('', record.strip())
        subunit = SILVA_SUBUNIT.match(name)
        if subunit:
            return cls, subunit.group(1)
    elif ' from ' in head:
        name = MISMATCH.sub('', COORDINATES.sub('', head.split(' from ', 1)[1]))
    else:
        cluster = PIRNA_CLUSTER.match(head)
        return cls, cluster.group(1) if cluster else MISMATCH.sub('', COORDINATES.sub('', head))
    gene = ENSEMBL_GENE.search(name)
    return cls, gene.group(0) if gene else TRANSCRIPT.sub('', name)


MIRNA_LABELS = {}  # (dump, organism): its miRNA-label test; the depth series reads one dump for all its samples


@route_code
def mirna_labels(dump, organism):
    """Whether a UNITAS label names a miRNA of the dump: a mature or an arm of one of its hairpins, as the route itself
    tests it (unitas_mirgff3.is_mirna_label, unitas_ncrna.Labels). A dump the route's code cannot read is a ValueError
    (route_code), not a SystemExit, which would leave a worker pool of the depth series waiting."""
    key = (str(dump), organism)
    if key not in MIRNA_LABELS:
        _, hairpins = unitas_mirgff3.dump_hairpins(dump)
        feats, _ = unitas_mirgff3.features(unitas_mirgff3.dump_matures(dump, organism), hairpins)
        names = unitas_mirgff3.named(feats)
        MIRNA_LABELS[key] = lambda label: unitas_mirgff3.is_mirna_label(label, feats, hairpins, names)
    return MIRNA_LABELS[key]


def unitas_sequences(quant, sample):
    """Iterator of (reads, {(class, feature): share}) over a sample's UNITAS read sequences (#409), from its full
    annotation matrix: each annotated sequence's reads with the share each feature gets under UNITAS's equal split over
    its annotations (one feature's records together). A sequence without annotation is ('unassigned', 'unassigned'),
    so the reads of all rows are UNITAS's input reads. miRNA labels are those of the dump the run recorded
    (unitas_reference, mirna_labels; #648). The sample's run takes that record as input, so a matrix older than it is
    from an earlier run, possibly on another dump: an error."""
    folder = Path(quant) / 'unitas' / 'unitas' / sample
    vocabulary = set()
    with open(folder / 'unitas.annotation_summary.txt') as fh:
        for line in fh:
            if line.strip() and not line[0].isspace():
                vocabulary.add(line.split('\t')[0])
    cache = {}  # by the annotation without its coordinates, so one entry per record rather than per read position
    with open(folder / 'unitas.full_annotation_matrix.txt') as fh:
        if 'annotation(s)' not in next(fh, ''):  # as the workflow's parser (unitas_feature_counts.py): empty or not a matrix
            raise ValueError('{}: no UNITAS full annotation matrix header'.format(folder / 'unitas.full_annotation_matrix.txt'))
        record = Path(quant) / 'unitas' / 'reference.tsv'
        if (folder / 'unitas.full_annotation_matrix.txt').stat().st_mtime_ns < record.stat().st_mtime_ns:
            raise ValueError('{} is older than {}, the record of the dump it was made with, as a run stopped between them '
                             'leaves it; rerun UNITAS'.format(folder / 'unitas.full_annotation_matrix.txt', record))
        mirna = mirna_labels(*unitas_reference(quant))
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 2:
                continue
            annotations = [a for a in fields[2:] if a.strip()]
            hits = collections.Counter()
            for a in annotations:
                record = a.rsplit(' (', 1)[0] if a.endswith(')') and ' (' in a else a
                key = cache.get(record)
                if key is None:
                    key = cache[record] = unitas_feature(record, vocabulary, mirna)
                hits[key] += 1
            # one division per feature: six annotations of one feature give it 1.0, not six sixths summed (0.999...)
            yield int(round(_float(fields[1]))), {k: n / len(annotations) for k, n in hits.items()} or {UNASSIGNED: 1.0}


def mirge3_tables(quant):
    """(mapped rows, unmapped rows, class columns, sample columns) of miRge3's mapped.csv and unmapped.csv."""
    tables = []
    for name in ('mapped.csv', 'unmapped.csv'):
        path = project_files.route_dir(quant, 'mirge3') / name
        try:
            with open(path, newline='') as fh:
                reader = csv.reader(fh)
                header = next(reader)
                tables.append((header, list(reader)))
        except (OSError, csv.Error, StopIteration):  # missing, empty or unreadable: each table on its own
            tables.append(None)
    return tables


def mirge3(quant, samples, tables=None, skip=frozenset()):
    out = Counts()
    mapped, _ = tables or mirge3_tables(quant)
    if mapped is None:
        raise FileNotFoundError(str(project_files.route_dir(quant, 'mirge3') / 'mapped.csv'))
    header, rows = mapped
    classes = [i for i, c in enumerate(header) if c in adapters.MIRGE3_ANNOTATION and c not in ('Sequence', 'annotFlag')]
    columns = {s: header.index(s) for s in samples if s in header}
    for row in rows:
        natives = [header[i] for i in classes if row[i]]
        if not natives or row[0] in skip:
            continue
        length = len(row[0])
        for sample, i in columns.items():
            reads = _float(row[i])
            if reads:
                out.assigned[sample][length] += reads
                for native in natives:
                    out.add(sample, native, length, reads / len(natives))
    return out


def bam_read_lengths(path):
    """{length: reads} of a BAM's mapped primary records, each read name once (a BGZF file is gzip)."""
    lengths, seen = collections.Counter(), set()
    with gzip.open(path, 'rb') as fh:
        if fh.read(4) != b'BAM\x01':
            raise ValueError('{}: not a BAM file'.format(path))
        fh.read(struct.unpack('<i', fh.read(4))[0])
        for _ in range(struct.unpack('<i', fh.read(4))[0]):
            fh.read(struct.unpack('<i', fh.read(4))[0] + 4)
        while True:
            head = fh.read(4)
            if len(head) < 4:
                break
            data = fh.read(struct.unpack('<i', head)[0])
            _, _, l_name, _, _, _, flag, l_seq = struct.unpack('<iiBBHHHi', data[:20])
            if flag & 0x904:  # unmapped, secondary, supplementary
                continue
            name = data[32:32 + l_name - 1]
            if name not in seen:
                seen.add(name)
                lengths[l_seq] += 1
    return lengths


def tesmall(quant, samples):
    out = Counts()
    for sample in samples:
        folder = project_files.route_dir(quant, 'tesmall') / sample
        with open(folder / '{}.anno.rlen.info'.format(sample), newline='') as fh:
            rows = list(csv.reader(fh, delimiter='\t'))
        header = rows[0]
        for row in rows[1:]:
            length = int(row[0])
            for native, value in zip(header[1:], row[1:]):
                reads = _float(value)
                out.add(sample, native, length, reads)
                out.assigned[sample][length] += reads
        rrna = folder / '{}.rRNA.bam'.format(sample)
        if rrna.is_file():
            for length, reads in bam_read_lengths(rrna).items():
                out.add(sample, 'rRNA (pre-filter)', length, reads)
                out.assigned[sample][length] += reads
        else:  # the reads its rRNA filter removed are unknown: neither rRNA nor unassigned can be given
            out.unavailable['rRNA'] = out.unavailable['unassigned'] = 'not available ({} missing)'.format(rrna.name)
        summary = folder / 'count_summary.txt'
        if summary.is_file():
            with open(summary, newline='') as fh:
                reader = csv.reader(fh, delimiter='\t')
                next(reader, None)
                for row in reader:
                    if len(row) >= 3 and row[1] == 'structural_RNA':
                        out.add(sample, 'structural_RNA:' + re.split(r'[:]', row[0])[0], None, _float(row[2]))
    return out


def tinyrna(quant, samples, skip=frozenset()):  # no sequences: `skip` cannot apply
    out = Counts()
    for sample in samples:
        with open(project_files.route_dir(quant, 'tinyrna') / sample / 'assigned_nt_len_dist.csv', newline='') as fh:
            reader = csv.reader(fh)
            next(reader, None)
            for row in reader:
                length, reads = int(row[0]), sum(_float(v) for v in row[1:])
                out.add(sample, 'miRNA', length, reads)
                out.assigned[sample][length] += reads
    return out


def isomir_route(method):
    def parse(quant, samples, skip=frozenset()):
        out = Counts()
        per_sequence = collections.defaultdict(float)
        for _, sample, _, _, sequence, _, count in adapters.ISOMIR_ADAPTERS[method](quant, {}):
            per_sequence[(sample, sequence)] += count  # smrnaseq: one row per read; miraligner: a read divided between names
        for (sample, sequence), reads in per_sequence.items():
            if sample in samples and sequence not in skip:
                out.add(sample, 'miRNA', len(sequence), reads)
                out.assigned[sample][len(sequence)] += reads
        return out
    return parse


def keyed_table(path):
    """{sequence: (names, count)} of a `<name>_<sequence>`, count table; a sequence's count is the same for each of its
    names (each (name, read) pair counts once), so the largest is kept."""
    out = {}
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            key, count = line.rstrip('\n').rsplit('\t', 1)
            name, sequence = key.rsplit('_', 1)
            names, value = out.get(sequence, (set(), 0.0))
            names.add(name)
            out[sequence] = (names, max(value, float(count)))
    return out


def biocore_htseq(quant, samples, skip=frozenset()):
    out = Counts()
    out.ncrna_tables = False  # written for human only (#503): miRNA only without them
    for sample in samples:
        folder = project_files.route_dir(quant, 'biocore_htseq') / sample
        assigned = {}
        for sequence, (_, reads) in keyed_table(folder / 'isomir.tsv').items():
            if sequence in skip:
                continue
            out.add(sample, 'miRBase miRNA', len(sequence), reads)
            assigned[sequence] = reads
        if (folder / 'ncrna.tsv').is_file():
            out.ncrna_tables = True  # its classes' states, also where no read is in them (#654 review)
            for sequence, (names, reads) in keyed_table(folder / 'ncrna.tsv').items():
                if sequence in skip:
                    continue
                types = sorted({name.split('-', 1)[1] if '-' in name else name for name in names})
                for kind in types:
                    out.add(sample, 'miRNA (RNAcentral/Ensembl)' if kind == 'miRNA' else kind, len(sequence), reads / len(types))
                assigned[sequence] = max(reads, assigned.get(sequence, 0.0))
        for sequence, reads in assigned.items():  # the union: a read in both paths is assigned once
            out.assigned[sample][len(sequence)] += reads
    return out


@route_code
def biocore(quant, samples, skip=frozenset()):
    """biocore 2.0's classes from its per-sample assignments; without `skip`, each sample's classes must be the route's
    own class_counts.tsv (to its three decimals)."""
    folder = Path(quant) / 'biocore'
    with open(folder / 'class_counts.tsv', newline='') as fh:
        table = list(csv.reader(fh, delimiter='\t'))
    if not table or table[0][:1] != ['class']:
        raise ValueError('{}: expected a class column first'.format(folder / 'class_counts.tsv'))
    counted = table[0][1:]  # the samples biocore_tables.py shared the reads over
    paths = [folder / s / 'assigned.tsv.gz' for s in counted]
    key = ('biocore', files_key(*paths))
    if key not in PASS1:
        PASS1[key] = biocore_tables.alone_reads(paths)
    alone = PASS1[key]
    out = Counts()
    for sample in samples:
        for row in biocore_tables.rows(folder / sample / 'assigned.tsv.gz'):
            if row['status'] != 'assigned' or row['sequence'] in skip:
                continue
            reads, length = float(row['reads']), len(row['sequence'])
            out.assigned[sample][length] += reads
            for _, cls, share in biocore_tables.shares(row, alone):
                out.add(sample, cls, length, share)
    if not skip:
        check_classes(out, samples, counted, {row[0]: [float(v) for v in row[1:]] for row in table[1:] if row[0] not in biocore_tables.STATUSES},
                      folder / 'class_counts.tsv')
    return out


def smrnaseq(quant, samples, skip=frozenset()):
    out = Counts()
    joined = project_files.route_dir(quant, 'smrnaseq') / 'joined_samples_mirtop.tsv'
    paths = [joined] if joined.is_file() else [project_files.route_dir(quant, 'smrnaseq') / 'mirtop' / s / 'counts' / 'mirtop.tsv' for s in samples]
    for path in paths:
        seen = set()
        with open(path, newline='') as fh:
            reader = csv.reader(fh, delimiter='\t')
            header = next(reader, [])
            if tuple(header[:len(adapters.MIRTOP_ANNOTATION)]) != adapters.MIRTOP_ANNOTATION:
                raise ValueError('{}: expected the mirtop columns, got {}'.format(path, header[:4]))
            columns = {s: i for i, s in enumerate(header) if i >= len(adapters.MIRTOP_ANNOTATION) and s in samples}
            for row in reader:
                if not row or row[0] in seen:  # one collapsed read annotated twice: the route counts its first row only
                    continue
                seen.add(row[0])
                if row[1] in skip:
                    continue
                for sample, i in columns.items():
                    reads = _float(row[i])
                    if reads:
                        out.add(sample, 'miRNA', len(row[1]), reads)
                        out.assigned[sample][len(row[1])] += reads
    return out


PARSERS = {'unitas': unitas, 'biocore': biocore, 'tesmall': tesmall, 'tinyrna': tinyrna, 'smrnaseq': smrnaseq,
           'biocore_htseq': biocore_htseq, 'biocore_miraligner': isomir_route('biocore_miraligner')}


# --- the baseline and the summary

def baseline(quant, samples, tables=None, fastq=None):
    """({sample: {length: reads}} of the filtered reads, source), from miRge3's mapped.csv and unmapped.csv when both
    exist, else from the filtered FASTQ (`fastq`: {sample: path}); (None, reason) when neither is there."""
    mapped, unmapped = tables or mirge3_tables(quant)
    if mapped and unmapped:
        try:
            out = {s: collections.Counter() for s in samples}
            for header, rows in (mapped, unmapped):
                columns = {s: header.index(s) for s in samples if s in header}
                for row in rows:
                    for sample, i in columns.items():
                        reads = _float(row[i])
                        if reads:
                            out[sample][len(row[0])] += reads
            return out, "miRge3's mapped.csv and unmapped.csv"
        except (ValueError, IndexError):  # a malformed table: the filtered FASTQ instead
            pass
    if fastq and all(Path(fastq.get(s, '')).is_file() for s in samples):
        out = {}
        for sample in samples:
            lengths = collections.Counter()
            with open(fastq[sample]) as fh:
                for i, line in enumerate(fh):
                    if i % 4 == 1:
                        lengths[len(line) - 1] += 1
            out[sample] = lengths
        return out, 'the filtered FASTQ'
    return None, "neither miRge3's tables nor the filtered reads are there"


# Routes that read the bowtie spike-in filter's reads also with native spike-ins (filter.spikein.quantifier: native),
# where the baseline holds the spike-in reads (miRge3 and the filtered FASTQ then read the trimmed reads, project_files):
# their spike-in reads are the filter's (#574). Every route but UNITAS and miRge3 (project_files.route_reads, the
# benchmark's get_filtered_fastq): biocore 2.0 (#649) and the benchmark's own routes (#651).
FILTER_SPIKEIN_ROUTES = ('biocore', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')
# The state of the `other` class of such a route that reports no `other` class itself (TEsmall, tiny-count,
# nf-core/smrnaseq, biocore_miraligner, biocore_htseq without ncRNA tables): the filter's spike-in reads are all it holds.
FILTER_SPIKEIN_STATE = "spike-ins only (the spike-in filter's)"


def filter_spikeins(quant, samples):
    """{sample: {length: reads}} of the reads the bowtie spike-in filter removed, for a project with native spike-ins.
    One read per name from bowtie's alignments (filter/spikein/bowtie/<sample>.hits, a line per spike-in a read matches;
    temporary in the workflow); each sample's reads must be the filter's own count (filter/spikein/spikein_counts.tsv, an
    input of biocore 2.0's object, so the freshness check covers it; the alignments are bound to it by that count)."""
    folder = Path(quant).parent / 'filter' / 'spikein'
    matrix = folder / 'spikein_counts.tsv'
    if not matrix.is_file():  # made for biocore 2.0's object; a project without it makes it only when asked (#654 review)
        raise ValueError('{}: missing; run `{}` in the project'.format(matrix, project_files.NATIVE_PREFILTER))
    recorded = adapters.read_matrix(matrix, '\t')
    out = {}
    for sample in samples:
        path = folder / 'bowtie' / '{}.hits'.format(sample)
        if not path.is_file():  # remade with the counts: kept counts alone would rebuild without them (#654 review)
            raise ValueError('{}: missing (temporary in the workflow); run `{}` in the project'.format(path, project_files.NATIVE_PREFILTER))
        seen, lengths = set(), collections.Counter()
        with open(path) as fh:
            for line in fh:
                fields = line.rstrip('\n').split('\t')
                if len(fields) < 5:
                    raise ValueError('{}: not a bowtie alignment line: {!r}'.format(path, line[:80]))
                if fields[0] not in seen:
                    seen.add(fields[0])
                    lengths[len(fields[4])] += 1
        count = sum(row.get(sample, 0.0) for row in recorded.values())
        if len(seen) != count:
            raise ValueError('{}: {} reads, {:g} in {}'.format(path, len(seen), count, matrix))
        out[sample] = lengths
    return out


def summarize(quant, methods, samples, fastq=None, native_spikeins=False):
    """(rows of classes.tsv, rows of class_states.tsv, {method: Counts}, baseline, notes). A route whose files cannot
    be read is left out with a note; the evaluation goes on. `native_spikeins`: the project's spike-ins are native
    (filter.spikein.quantifier: native with sets listed, the caller's reading of its config, from which the baseline's
    reads are chosen too): FILTER_SPIKEIN_ROUTES then get the filter's spike-in reads (filter_spikeins)."""
    tables = mirge3_tables(quant)  # the baseline too, also where miRge3 is not scored: its tables hold every filtered read
    counts, notes = {}, []
    for method in methods:
        if method not in ROUTES:
            continue
        try:
            counts[method] = mirge3(quant, samples, tables) if method == 'mirge3' else PARSERS[method](quant, samples)
        except (OSError, ValueError, IndexError, KeyError, StopIteration, struct.error, csv.Error) as e:  # csv.Error: e.g. an oversized field
            notes.append('{}: not read ({}: {})'.format(method, type(e).__name__, e))
    routes = [m for m in FILTER_SPIKEIN_ROUTES if m in counts] if native_spikeins else []
    filtered = []  # the routes given the filter's spike-in reads
    if routes:
        try:
            spikeins = filter_spikeins(quant, samples)
        except (OSError, ValueError, IndexError, KeyError, csv.Error) as e:  # their spike-in reads would look unassigned
            spikeins = None
            notes.append('spike-in filter: not read ({}: {}); no unassigned reads for {}'.format(type(e).__name__, e, ', '.join(routes)))
            for method in routes:  # its `other` class would lack them too (#654 review); its own rows stay in classes.tsv
                for cls in ('unassigned', common(unitas_ncrna.SPIKEIN)):
                    counts[method].unavailable[cls] = 'not available (the spike-in filter\'s reads not read)'
        filtered = routes if spikeins else []
        for method in filtered:
            for sample in samples:
                for length, reads in spikeins[sample].items():
                    counts[method].add(sample, unitas_ncrna.SPIKEIN, length, reads)
                    counts[method].assigned[sample][length] += reads
    try:
        base, source = baseline(quant, samples, tables, fastq)
    except (OSError, ValueError, IndexError, csv.Error) as e:
        base, source = None, 'not read ({}: {})'.format(type(e).__name__, e)
    rows, states = [], []
    for method, c in counts.items():
        for sample in samples:
            for (native, length), reads in sorted(c.classes[sample].items(), key=lambda kv: (kv[0][0], kv[0][1] or 0)):
                rows.append((method, sample, common(native), native, '' if length is None else length, reads))
            if base is not None and 'unassigned' not in c.unavailable:
                for length, total in sorted(base[sample].items()):
                    left = total - c.assigned[sample].get(length, 0.0)
                    if left > 1e-9:
                        rows.append((method, sample, 'unassigned', 'unassigned', length, left))
        known = STATES[method]
        if method == 'biocore_htseq' and not c.ncrna_tables:  # from the files, not from the classes found (#654 review)
            known = {'miRNA': 'reported'}  # no ncRNA tables (#503: human only)
        for cls in CLASSES:
            if cls in c.unavailable:
                state = c.unavailable[cls]
            elif cls == 'unassigned':
                state = 'reported' if base is not None else 'not available (no baseline)'
            elif cls == 'unmapped':
                state = 'reported' if any(common(n) == 'unmapped' for s in samples for n, _ in c.classes[s]) else 'not reported'
            else:
                state = known.get(cls, 'not reported')
                if cls == common(unitas_ncrna.SPIKEIN) and method in filtered and state == 'not reported':
                    state = FILTER_SPIKEIN_STATE
            states.append((method, cls, state))
    notes.append('baseline: ' + source)
    return rows, states, counts, base, notes


# The synthetic set's decoy probe samples (#412): each holds the carriers of P_control and the reads of one class and
# source; the common classes that are right for it (decoys.py: other_ncRNA is snRNA, 7SK, 7SL and vault RNA). piRNA is
# not scored for its class (#509): its decoys are windows of piRNAclusterDB's genomic clusters, the database UNITAS and
# TEsmall use, not piRNAs; they stay decoys that no route should count as miRNA.
DECOY_CLASSES = {'tRNA-gtrnadb': ('tRNA',), 'tRNA-trailer': ('tRNA',), 'tRNA-ensembl': ('tRNA',), 'rRNA-refseq': ('rRNA',), 'rRNA-ensembl': ('rRNA',),
                 'Y_RNA-ensembl': ('misc ncRNA',), 'snoRNA-ensembl': ('snoRNA',), 'other_ncRNA-ensembl': ('snRNA', 'misc ncRNA'),
                 'mRNA-ensembl': ('mRNA',), 'precursor-mirbase': ('hairpin',),
                 # near look-alikes of miRBase matures (#550)
                 'tRNA-lookalike': ('tRNA',), 'rRNA-lookalike': ('rRNA',), 'Y_RNA-lookalike': ('misc ncRNA',), 'snoRNA-lookalike': ('snoRNA',),
                 'other_ncRNA-lookalike': ('snRNA', 'misc ncRNA')}
# Sources scored also by molecule or fragment type, as such reads in real libraries are counted: a part's pattern is
# searched in the truth's `origin` (rRNA: `<region or gene>:...`; tRNA: `<tRNA>:<fragment type>`). The decoys' mix of
# parts follows decoys.PARTS, a middle mix of cell, plasma and tissue libraries (#509).
DECOY_PARTS = {'rRNA-refseq': {'18S': r'^18S:', '5.8S': r'^5\.8S:', '5.8S long form 5\' end': r'^5\.8S_L:', '28S': r'^28S:',
                               '28S from one nt before': r'^28S_5p:', '5S': r'^5S:', 'spacers': r'^(5ETS|ITS1|ITS2|3ETS):'},
               'Y_RNA-ensembl': {"3' region": r':3p_region$', "5' end": r':5p_end$', 'internal': r':internal$'},
               'rRNA-ensembl': {'5S': r'^(RNA5S\d*|RNA5SP\d+|5S_rRNA):', '5.8S': r'^(RNA5-8SN?\d*|RNA5-8SP\d+|5_8S_rRNA):',
                                'mitochondrial': r'^MT-RNR[12]:'},
               **{source: {"5' tRF": r':5p_tRF$', "5' half": r':5p_half$', "3' tRF": r':3p_tRF$', "3' half": r':3p_half$',
                           'i-tRF': r':i_tRF$', 'modified (m1G9, m1A58)': r':(m1G9|m1A58)$'}
                  for source in ('tRNA-gtrnadb', 'tRNA-ensembl')}}


def decoy_part(source, origin):
    """The DECOY_PARTS part of a truth row's `origin`, or None."""
    for part, pattern in DECOY_PARTS.get(source, {}).items():
        if re.search(pattern, origin or ''):
            return part
    return None


DECOY_SAMPLE = re.compile(r'^P_decoy_(.+)_\d+$')
CONTROL = 'P_control'
OUTCOMES = ('right class', 'lumped', 'miRNA', 'other class', 'unassigned')


def sample_classes(rows, method, sample):
    """{class: reads} of one route and sample; TEsmall's structural RNA lump divided by its totals by type."""
    by, types = collections.Counter(), collections.Counter()
    for m, s, cls, _, length, reads in rows:
        if m == method and s == sample:
            (types if length == '' else by)[cls] += reads
    lump = by.pop(LUMP_TESMALL, 0)
    if lump and sum(types.values()):
        for cls, reads in types.items():
            by[cls] += reads * lump / sum(types.values())
    elif lump:
        by[LUMP_TESMALL] = lump
    return by


def outcome(cls, right, lumps):
    if cls in right:
        return 'right class'
    if cls in lumps:
        return 'lumped'
    if cls in ('miRNA', 'miRNA (other species)'):
        return 'miRNA'
    return 'unassigned' if cls == 'unassigned' else 'other class'


SEQUENCE_ROUTES = ('unitas', 'biocore', 'mirge3', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')  # outputs per read sequence


def decoy_scores(quant, rows, states, base, counts, methods, samples, carriers, parts=None):
    """([(method, source, class, reads, %)], [(method, source, outcome, %)]) of the decoy probe samples: where each route
    puts a decoy class's reads, in % of the decoy reads that passed the filter (a decoy sample's baseline minus
    P_control's). Routes with outputs per sequence are read again without the `carriers` (the truth's carrier
    sequences), since a route may place a carrier differently from sample to sample (biocore_htseq picks one of a
    read's loci); TEsmall and tiny-count, without sequences, by their classes minus P_control's. Unassigned: the decoy
    reads minus those the route assigned. `outcome`: the right class, a route's coarser class holding it (`lumped`),
    miRNA, another class, unassigned. `parts`: {source: {part: {sample: {sequence: reads}}}} of the truth (decoy_part),
    scored as `<source> <part>` for the routes with sequences, each read without the other parts' sequences and with
    the part's reads as the denominator (they all pass the filter). Empty without decoy samples or baseline."""
    decoys = collections.defaultdict(list)
    for sample in samples:
        match = DECOY_SAMPLE.match(sample)
        if match and match.group(1) in DECOY_CLASSES:
            decoys[match.group(1)].append(sample)
    probes = [CONTROL, *sum(decoys.values(), [])]
    if base is None or CONTROL not in samples or not decoys or any(s not in base for s in probes):
        return [], []
    state = {(m, c): s for m, c, s in states}
    total = {s: sum(base[s].values()) - sum(base[CONTROL].values()) for s in probes}
    detail, summary = [], []
    for method in methods:
        if method not in counts:
            continue
        if method not in SEQUENCE_ROUTES and counts[method].unavailable:  # e.g. TEsmall's rRNA BAM missing: not scored
            summary += [(method, source, name, 'n/a') for source in sorted(decoys) for name in OUTCOMES]
            continue
        if method in SEQUENCE_ROUTES:
            parsed = (mirge3 if method == 'mirge3' else PARSERS[method])(quant, probes, skip=frozenset(carriers))
            got = {s: collections.Counter() for s in probes}
            for s in probes:
                for (native, _), reads in parsed.classes[s].items():
                    got[s][common(native)] += reads
            assigned = {s: sum(parsed.assigned[s].values()) for s in probes}
        else:
            control = sample_classes(rows, method, CONTROL)
            control.pop('unassigned', None)
            got, assigned = {}, {}
            for s in probes:
                mine = sample_classes(rows, method, s)
                mine.pop('unassigned', None)
                got[s] = collections.Counter({c: mine.get(c, 0.0) - control.get(c, 0.0) for c in set(mine) | set(control)})
                assigned[s] = sum(counts[method].assigned[s].values()) - sum(counts[method].assigned[CONTROL].values())
        jobs = [(source, replicates, got, assigned, {s: total[s] for s in replicates}) for source, replicates in sorted(decoys.items())]
        if method in SEQUENCE_ROUTES:
            for source, by_part in sorted((parts or {}).items()):
                for part, reads_of in by_part.items():
                    replicates = [s for s in decoys.get(source, []) if s in reads_of]
                    others = {q for other, r in by_part.items() if other != part for s in replicates for q in r.get(s, {})}
                    parsed = (mirge3 if method == 'mirge3' else PARSERS[method])(quant, replicates, skip=frozenset(carriers) | others)
                    part_got = {s: collections.Counter() for s in replicates}
                    for s in replicates:
                        for (native, _), reads in parsed.classes[s].items():
                            part_got[s][common(native)] += reads
                    jobs.append(('{} {}'.format(source, part), replicates, part_got,
                                 {s: sum(parsed.assigned[s].values()) for s in replicates},
                                 {s: sum(reads_of[s].values()) for s in replicates}))
        for source, replicates, got, assigned, decoy_reads in jobs:
            right = DECOY_CLASSES[source.split(' ', 1)[0]]
            lumps = {state.get((method, c), '')[len('lumped in '):] for c in right
                     if state.get((method, c), '').startswith('lumped in ')}
            reads, denominator = collections.Counter(), sum(decoy_reads[s] for s in replicates)
            for s in replicates:
                reads.update(got[s])
                reads['unassigned'] += decoy_reads[s] - assigned[s]
            if denominator <= 0:
                continue
            ends = collections.Counter()
            for cls, value in sorted(reads.items()):
                if abs(value) > 1e-9:
                    detail.append((method, source, cls, round(value / len(replicates), 4), round(100 * value / denominator, 4)))
                    ends[outcome(cls, right, lumps)] += value
            reported = any(not state.get((method, c), 'not reported').startswith('not ') for c in right)
            for name in OUTCOMES:
                value = 'n/r' if name == 'right class' and not reported else round(100 * ends[name] / denominator, 2)
                summary.append((method, source, name, value))
    return detail, summary


def decoy_lines(summary, methods):
    """report.md's section on the decoy probe samples' class assignment."""
    if not summary:
        return []
    by = {(m, s, o): v for m, s, o, v in summary}
    sources = sorted({s for _, s, _ in by}, key=lambda s: (list(DECOY_CLASSES).index(s.split(' ', 1)[0]), s))
    shown = [m for m in methods if any(k[0] == m for k in by)]

    def cell(m, s, o):
        v = by.get((m, s, o))
        if v is None:
            return ''
        return v if isinstance(v, str) else '{:.1f}'.format(max(v, 0.0))
    lines = ['', '### Class assignment against the truth (#504)', '',
             "The decoy probe samples each add the reads of one class and source to P_control's carriers; a route's class "
             "reads there minus P_control's give where it puts them, in % of the decoy reads that passed the filter "
             '(mean of the replicates). Right class: one of the classes in the first column; `lumped`, the route\'s coarser '
             'class that holds it (miRge3\'s `ncrna others`, TEsmall\'s gene exons); `n/r`, the route has no such class; `n/a`, a file the route writes is missing. '
             "biocore_htseq counts a read in every class it touches, so its shares can sum to more than 100. For the routes with "
             'outputs per sequence, the rRNA decoys are also scored by molecule and the tRNA and Y RNA decoys by fragment type, '
             'for the parts the truth holds: draws since #509 have the 5.8S long form\'s 5\' end and reads from one nt before '
             'the 28S, and their parts in the shares of real libraries; earlier draws have neither, and far more 45S spacers and '
             'tRNA halves. Every class is in `class_truth.tsv`.', '',
             '| decoy source (right class) | ' + ' | '.join(shown) + ' |', '|' + '---|' * (len(shown) + 1)]
    for s in sources:
        cells = []
        for m in shown:
            right, lumped = cell(m, s, 'right class'), by.get((m, s, 'lumped'), 0)
            cells.append(right + (' (+{:.1f} lumped)'.format(lumped) if isinstance(lumped, float) and lumped >= 0.05 else ''))
        lines.append('| {} ({}) | {} |'.format(s, ', '.join(DECOY_CLASSES[s.split(' ', 1)[0]]), ' | '.join(cells)))
    for name, label in (('miRNA', 'counted as miRNA'), ('other class', 'put in another class'), ('unassigned', 'left unassigned')):
        lines += ['', 'Decoy reads {}, %:'.format(label), '', '| decoy source | ' + ' | '.join(shown) + ' |',
                  '|' + '---|' * (len(shown) + 1)]
        lines += ['| {} | {} |'.format(s, ' | '.join(cell(m, s, name) for m in shown)) for s in sources]
    return lines


def table_text(header, rows):
    return '\t'.join(header) + '\n' + ''.join('\t'.join(str(v) if not isinstance(v, float) else '{:.6g}'.format(v) for v in row) + '\n'
                                              for row in rows)


def shares(rows, base, methods, samples):
    """{method: {class: median over samples of the class's share of the sample's filtered reads, %}}."""
    totals = collections.defaultdict(float)
    for method, sample, cls, _, _, reads in rows:
        totals[(method, sample, cls)] += reads
    out = {}
    for method in methods:
        out[method] = {}
        for cls in CLASSES:
            values = sorted(100 * totals.get((method, s, cls), 0.0) / sum(base[s].values()) for s in samples if base and sum(base[s].values()))
            if values:
                mid = len(values) // 2
                out[method][cls] = values[mid] if len(values) % 2 else (values[mid - 1] + values[mid]) / 2
    return out


def report_lines(rows, states, base, methods, samples, notes, plot_name=None):
    state = {(m, c): s for m, c, s in states}
    lines = ['', '## RNA classes and read lengths (#504)', '',
             "Each route's own class assignment, from the files it writes per read sequence (classes.py), mapped to common "
             'classes: the median share of each sample\'s filtered reads, %. `n/r`: the route has no such class; `lumped`: '
             'it counts these reads in a coarser class (miRge3\'s `ncrna others`, TEsmall\'s structural RNA and gene exons); `n/a`: '
             'a file the route writes is missing; '
             '`†`: TEsmall\'s structural RNA by type, totals without lengths, part of its lumped class; `‡`: only the spike-in '
             'reads the bowtie filter removed before the route, with native spike-ins. Classes come from each '
             "route's own references and precedence, so shares partly reflect those. Every row by sample and length is in "
             '`classes.tsv`, the states in `class_states.tsv`.', '']
    if base is None:
        return lines + ['Not computed: ' + '; '.join(notes) + '.']
    share = shares(rows, base, methods, samples)
    present = [c for c in CLASSES if any(state.get((m, c), 'not reported') != 'not reported' for m in methods)]
    lines += ['| class | ' + ' | '.join(methods) + ' |', '|' + '---|' * (len(methods) + 1)]
    for cls in present:
        cells = []
        for m in methods:
            s = state.get((m, cls), 'not reported')
            if s.startswith('not reported'):
                cells.append('n/r')
            elif s.startswith('not available'):
                cells.append('n/a')
            elif s.startswith('lumped'):
                cells.append('lumped')
            else:
                value = share.get(m, {}).get(cls)
                mark = '†' if s.startswith('totals only') else '‡' if s == FILTER_SPIKEIN_STATE else ''
                cells.append(('{:.2f}'.format(value) if value is not None else '0') + mark)
        lines.append('| {} | {} |'.format(cls, ' | '.join(cells)))
    lines += ['', 'Notes: ' + '; '.join(notes) + '.']
    if plot_name:
        lines += ['', 'Plots, pooled over samples as % of the filtered reads, with the classes grouped as in MultiQC\'s UNITAS section '
                  '(`other`: miRNA of other species, hairpin, piRNA, intron, pseudogene, TE, low complexity, other, unmapped): '
                  '`{}`, one bar per route by class; `{}`, reads by length per class, one line per route that reports '
                  'it.'.format(*plot_name)]
    return lines


# The plots' classes, as MultiQC's UNITAS section shows them: few groups, the rest in `other`; the detail is in the tables.
PLOT_GROUPS = (('miRNA', ('miRNA',)), ('tRNA', ('tRNA',)), ('rRNA', ('rRNA',)), ('snoRNA', ('snoRNA',)),
               ('misc ncRNA (snRNA, Y RNA, 7SK, …)', ('snRNA', 'misc ncRNA')), ('lncRNA', ('lncRNA',)), ('mRNA', ('mRNA',)),
               ('other', ('miRNA (other species)', 'hairpin', 'piRNA', 'intron', 'pseudogene', 'TE', 'low complexity', 'other',
                          'unmapped')),
               ('lumped (route-specific)', (LUMP_MIRGE3, LUMP_TESMALL, LUMP_EXONS)), ('unassigned', ('unassigned',)))
GROUP_OF = {cls: group for group, members in PLOT_GROUPS for cls in members}
SERIES = ('#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#6250d6', '#008300', '#e34948')  # a validated categorical order
GREYS = {'other': '#7d7d78', 'lumped (route-specific)': '#b4b4ae', 'unassigned': '#dededa'}
LENGTH_PANELS = ('miRNA', 'tRNA', 'rRNA', 'snoRNA', 'misc ncRNA (snRNA, Y RNA, 7SK, …)', 'unassigned')


def plot(rows, base, methods, path, lengths_path, max_length=45):
    """Two PNGs, pooled over samples as % of the filtered reads: `path` one bar per route stacked by class group, and
    `lengths_path` reads by length per class group, one line per route (a route without the group is not drawn);
    False when matplotlib is missing."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    total = sum(sum(c.values()) for c in base.values()) or 1.0
    by_group, by_length = collections.defaultdict(float), collections.defaultdict(float)
    for method, _, cls, _, length, reads in rows:
        if length != '':  # TEsmall's totals by type are part of its lumped class
            group = GROUP_OF[common(cls) if cls not in ALL else cls]
            by_group[(method, group)] += 100 * reads / total
            by_length[(method, group, min(int(length), max_length))] += 100 * reads / total
    groups = [g for g, _ in PLOT_GROUPS if any(by_group.get((m, g)) for m in methods)]
    colour = {g: GREYS.get(g) or SERIES[i] for i, (g, _) in enumerate(PLOT_GROUPS)}
    plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#9a9a94',
                         'xtick.color': '#55554f', 'ytick.color': '#55554f', 'axes.labelcolor': '#33332f'})

    fig, ax = plt.subplots(figsize=(9, 0.42 * len(methods) + 1.5))
    for y, method in enumerate(methods):
        left = 0.0
        for g in groups:
            value = by_group.get((method, g), 0.0)
            if value <= 0:
                continue
            ax.barh(y, value, left=left, height=0.62, color=colour[g], edgecolor='white', linewidth=1,
                    hatch='///' if g.startswith('lumped') else None, label=g if y == 0 or g not in ax.get_legend_handles_labels()[1] else None)
            if value >= 5:
                dark = g in ('unassigned', 'lumped (route-specific)', 'tRNA', 'snoRNA', 'misc ncRNA (snRNA, Y RNA, 7SK, …)')
                ax.text(left + value / 2, y, '{:.0f}'.format(value), ha='center', va='center', fontsize=7,
                        color='#1f1f1c' if dark else 'white')
            left += value
    ax.set_yticks(range(len(methods)), methods)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel('% of filtered reads (all samples pooled)')
    ax.grid(axis='x', color='#e6e6e1', linewidth=0.6)
    ax.set_axisbelow(True)
    handles = dict(zip(*reversed(ax.get_legend_handles_labels())))
    fig.legend([handles[g] for g in groups if g in handles], [g for g in groups if g in handles], loc='upper center',
               ncol=5, frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.55 / (0.42 * len(methods) + 1.5)))
    fig.savefig(path, dpi=120)
    plt.close(fig)

    panels = [g for g in LENGTH_PANELS if g in groups]
    lengths = list(range(min([16] + [k[2] for k in by_length]), max_length + 1))
    ncol = 3
    nrow = (len(panels) + ncol - 1) // ncol or 1
    fig, axes = plt.subplots(nrow, ncol, figsize=(10, 2.6 * nrow + 0.7), squeeze=False)
    for ax, g in zip(axes.flat, panels):
        for i, method in enumerate(methods):
            if by_group.get((method, g)):
                ax.plot(lengths, [by_length.get((method, g, n), 0.0) for n in lengths], color=SERIES[i % len(SERIES)],
                        linewidth=1.6, label=method)
        ax.set_title(g, fontsize=8.5, loc='left', color='#33332f')
        ax.grid(axis='y', color='#e6e6e1', linewidth=0.6)
        ax.set_xlim(lengths[0], max_length)
    for ax in axes.flat[len(panels):]:
        ax.axis('off')
    for ax in axes[:, 0]:
        ax.set_ylabel('% of filtered reads')
    for ax in axes[-1, :]:
        ax.set_xlabel('read length (nt; {} = {} or longer)'.format(max_length, max_length))
    fig.legend([plt.Line2D([], [], color=SERIES[i % len(SERIES)], linewidth=2) for i, _ in enumerate(methods)], methods,
               loc='upper center', ncol=len(methods), frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.45 / (2.6 * nrow + 0.7)))
    fig.savefig(lengths_path, dpi=120)
    plt.close(fig)
    return True
