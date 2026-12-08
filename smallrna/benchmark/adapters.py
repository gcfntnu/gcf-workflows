"""Turn each quantification method's native output into one common table.

Common table: method, sample, mature_name (as the method reports it), mature_id (miRBase accession, empty when the
name cannot be placed) and count, one row per method, sample and reported miRNA. Counts are each method's total for
the mature miRNA, canonical reads and isomiRs together. Matching between methods and the truth is by accession, never
by name, because the methods name miRNAs differently:

- the official routes, UNITAS and biocore 2.0 (EXPORTED), are read from their MuData objects as a project receives
  them: the tables `smallrna_mudata.py export` writes under `quant/<route>/export/` (the same code writes bfq/exprs).
  `mir_counts.tsv` is the object's `X`, the default layer (templated forms and non-templated 3' tails, without
  substitutions), by feature ID; `mir_features.tsv` gives each mature feature's miRBase accession. Features whose reads
  the route counts under another name of the same sequence (`counted_in` none) are not in the table. The route places
  reads itself (mirgff3.py), so no name needs placing here;
- miRge3 reports merge groups of identical sequences as `name1/name2`; such a count is given to the first member and
  the group is kept in `mature_name`;
- mirflowz names a miRNA after its locus (`mmu-miR-194-2-5p`) and reports isomiRs as separate rows
  (`name|5' shift|3' shift|CIGAR|length|sequence`); its own extended annotation maps names to accessions;
- TEsmall reports mature miRNAs by miRBase name (`ftype` miRNA); reads assigned to the precursor (`hairpin`, e.g.
  3' isomiRs that extend past the mature end) are not mature counts and are left out.
- tiny-count reports miRBase GFF feature IDs, one row per locus: the accession, with `_1`, `_2` for further loci of
  the same mature miRNA (`MIMAT0000416_1`); the loci are summed per accession;
- nf-core/smrnaseq's mirtop counting (`mirna.tsv`, smallrna/benchmark/rules/smrnaseq.smk) reports miRNAs by miRBase name,
  isomiRs summed.
- biocore_htseq (the genome counter of an earlier in-house pipeline, `htseq_counts.tsv`, smallrna/benchmark/rules/biocore_htseq.smk)
  reports miRNAs by miRBase name, isomiRs summed; a read counts in full for every name it overlaps.
- biocore_miraligner (`mirna.tsv`, smallrna/benchmark/rules/biocore_miraligner.smk) reports miRNAs by miRBase name, its substitution-free
  isomiRs summed; a sequence annotated to several mature miRNAs is divided between them.

Adding a method means adding one function to ADAPTERS that reads its output directory, and its count table to TABLES:
before scoring, benchmark.py checks that table's samples (an official route's export) and the miRBase release in the method's reference.tsv (#407).

isomiR table (#454): for the methods that report read sequences, one row per method, sample, reported miRNA and read
sequence (ISOMIR_COLUMNS), counted by the method's own rule, so that a miRNA's rows add up to its count in the common
table (check_isomirs). `label` is the method's own call, canonical or isomiR (empty for the official routes and
biocore_htseq):

- UNITAS and biocore 2.0: the exported `isomir_counts.tsv` (rows `read|mirna`) with `isomir_counts_anno.tsv`, the rows
  the default layer counts (mirgff3.in_layer). Their canonical call is the read against the miRBase mature, which the
  synthetic scores would find always right, so they carry no label;
- miRge3: mapped.csv, as rules/scripts/mirge3_counts.py counts miR.Counts.csv: names folded by the project
  library's merge file, a merge group's reads on its first member, and only miRNAs with at least MIRGE3_MIN_EXACT exact
  reads in the project; a read under `exact miRNA` is labelled canonical, though miRge3's exact class holds reads
  matching its library's sequences, not only the miRBase mature (82% of them on the genome-wide synthetic set);
- mirflowz: the `name|5' shift|3' shift|CIGAR|MD|sequence` rows are isomiRs, their sequence in genome orientation, so a
  locus on the minus strand (its annotation) gives the reverse complement of the read. A plain row counts the reads that
  match mirflowz's annotated mature exactly: the miRBase mature sequence of its accession, which the table does not give
  (on the Giraldez equimolar pools, every annotated mature that mirflowz's own rows cover equals miRBase's);
- nf-core/smrnaseq: joined_samples_mirtop.tsv, the first row of each UID (rules/scripts/smrnaseq_counts.py);
  `Variant` NA is canonical;
- biocore_miraligner: each sample's isomir.tsv (`<miRNA>_<sequence>_<mism;add;t5;t3>`, a sequence's reads already
  divided by its ambiguity), the rows without a substitution, as its mature table counts them; canonical when it has no
  addition and no 5' or 3' trimming;
- biocore_htseq: each sample's isomir.tsv (`<miRNA>_<sequence>`, the read in its own orientation), written from the
  same records as its mature table: a sequence counts in full for every miRNA it overlaps, a row for each. No labels:
  the route makes no canonical/isomiR call, and one derived here from the miRBase mature would score as always right.

TEsmall and tiny-count report features only.
"""
import collections
import csv
import hashlib
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rules' / 'quant' / 'scripts'))
import mirgff3  # noqa: E402  (the official routes' layer rules)
from project_files import route_dir  # noqa: E402  (quant/<route> for the production routes, the benchmark's own folder for the others, #659)

COMMON_COLUMNS = ('method', 'sample', 'mature_name', 'mature_id', 'count')


def read_matrix(path, sep):
    """Feature-by-sample count table -> {feature: {sample: count}}; empty cells and NA (mirflowz writes NA for a
    feature without reads in a sample) are 0."""
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter=sep))
    samples = rows[0][1:]
    return {row[0].strip(): {s: 0.0 if v in ('', 'NA') else float(v) for s, v in zip(samples, row[1:])} for row in rows[1:] if row}


# The official routes (#628, #641) are read from their MuData objects as a project receives them: the tables
# `smallrna_mudata.py export` writes from the object under quant/<route>/export/, the same code that writes bfq/exprs.
EXPORTED = ('unitas', 'biocore')
# The exported tables the miRNA and isomiR readers score an official route from (one export job writes them with the
# rest, and Snakemake removes a failed job's outputs), and its object under quant/
EXPORT_FILES = ('mir_counts.tsv', 'mir_features.tsv', 'isomir_counts.tsv', 'isomir_counts_anno.tsv')
OBJECTS = {'unitas': 'unitas/unitas.h5mu', 'biocore': 'biocore/biocore.h5mu'}


# Besides its count table (TABLES), what an official route's object is built from that the evaluation also reads: the
# reference record (check_methods) and the class reader's per-sample files (classes.py); globs under quant/
OBJECT_SOURCES = {'unitas': ('unitas/reference.tsv', 'unitas/unitas/*/unitas.full_annotation_matrix.txt', 'unitas/ncrna/totals.tsv'),
                  'biocore': ('biocore/reference.tsv', 'biocore/class_counts.tsv', 'biocore/*/assigned.tsv.gz',
                              # the spike-in filter's counts (the object's spikein modality), which classes.filter_spikeins
                              # reads with native spike-ins (#649); the filter's alignments it also reads are temporary and
                              # can be made again alone, so they are bound to these counts by their read count instead
                              '../filter/spikein/spikein_counts.tsv')}


def export_order(method, quant_dir):
    """'' when an official route's scored export is no older than its object, and the object no older than anything else
    the evaluation reads from the route: its count table (TABLES), which the records bind by SHA-256, and OBJECT_SOURCES.
    Else what is out of that order. A complete run writes them in it: the object is built from all of them, directly or
    through the jobs that read them, and the export from the object. A run stopped between them leaves files out of order,
    which Snakemake reruns, and the export would otherwise be scored with newer records or class inputs (#646 reviews)."""
    quant = Path(quant_dir)
    obj = quant / OBJECTS[method]
    built = obj.stat().st_mtime_ns
    sources = [route_dir(quant, method) / TABLES[method][0]] + [p for pattern in OBJECT_SOURCES[method] for p in sorted(quant.glob(pattern))]
    newer = [p for p in sources if p.stat().st_mtime_ns > built]
    if newer:
        return '{} is older than {}{}'.format(obj.relative_to(quant), newer[0].relative_to(quant),
                                             ' and {} more files'.format(len(newer) - 1) if len(newer) > 1 else '')
    export = min((quant / method / 'export' / name for name in EXPORT_FILES), key=lambda p: p.stat().st_mtime_ns)
    if export.stat().st_mtime_ns < obj.stat().st_mtime_ns:
        return '{} is older than {}'.format(export.relative_to(quant), obj.relative_to(quant))
    return ''


def export_features(method, quant_dir):
    """{feature ID: miRBase accession} of a route's exported mir_features.tsv (mod['mirna'].var): the mature features'
    `mirbase_accession`; arm features have none."""
    path = route_dir(quant_dir, method) / 'export' / 'mir_features.tsv'
    with open(path, newline='') as fh:
        return features_accessions(fh, path)


def features_accessions(lines, path):
    """export_features from mir_features.tsv's lines (an open file or the text's lines); `path` names it in errors."""
    reader = csv.DictReader(lines, delimiter='\t')
    missing = {'mirna_id', 'kind', 'mirbase_accession'} - set(reader.fieldnames or ())
    if missing:
        raise ValueError('{}: no {} column'.format(path, ', '.join(sorted(missing))))
    return {row['mirna_id']: row['mirbase_accession'] if row['kind'] == 'mature' else '' for row in reader}


def exported(method, quant_dir):
    """A route's delivered miRNA counts: its object's `X` (mirgff3.DEFAULT_LAYER), as export writes mir_counts.tsv,
    under the feature IDs, matched by their miRBase accession."""
    accession = export_features(method, quant_dir)
    rows = []
    for feature, counts in read_matrix(route_dir(quant_dir, method) / 'export' / 'mir_counts.tsv', '\t').items():
        if feature not in accession:
            raise ValueError('{}: feature {} is not in mir_features.tsv'.format(route_dir(quant_dir, method) / 'export' / 'mir_counts.tsv', feature))
        rows += [(method, s, feature, accession[feature], c) for s, c in counts.items()]
    return rows


def unitas(quant_dir, name_to_id, **_):
    """The UNITAS route's object (exported)."""
    return exported('unitas', quant_dir)


def biocore(quant_dir, name_to_id, **_):
    """The biocore 2.0 route's object (exported)."""
    return exported('biocore', quant_dir)


def mirge3(quant_dir, name_to_id, **_):
    """The workflow's miR.Counts.csv (built from miRge3's mapped.csv, #349), not miRge3's own miR.Counts.mirge3.csv."""
    rows = []
    for feature, counts in read_matrix(route_dir(quant_dir, 'mirge3') / 'miR.Counts.csv', ',').items():
        if feature.lower() in ('mirna', 'mirna_name'):
            continue
        first = feature.split('/')[0]
        rows += [('mirge3', s, feature, name_to_id.get(first, ''), c) for s, c in counts.items()]
    return rows


def mirflowz_names(gff):
    """Name -> accession from mirflowz's extended miRNA annotation (Name includes the locus, Alias is MIMAT)."""
    mapping = {}
    with open(gff) as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if not line.startswith('#') and len(fields) == 9:
                attributes = dict(a.split('=', 1) for a in fields[8].split(';') if '=' in a)
                if 'Name' in attributes and 'Alias' in attributes:
                    mapping[attributes['Name']] = attributes['Alias']
    return mapping


def mirflowz(quant_dir, name_to_id, mirflowz_gff=None, **_):
    locus_names = mirflowz_names(mirflowz_gff) if mirflowz_gff else {}
    totals = {}
    for feature, counts in read_matrix(route_dir(quant_dir, 'mirflowz') / 'all_mirna_counts.tab', '\t').items():
        name = feature.split('|')[0]
        for sample, count in counts.items():
            totals[(name, sample)] = totals.get((name, sample), 0) + count
    return [('mirflowz', s, name, locus_names.get(name) or name_to_id.get(name, ''), c) for (name, s), c in totals.items()]


def tesmall(quant_dir, name_to_id, **_):
    """TEsmall's joined table (ftype, fid, samples); mature miRNAs only, by miRBase name."""
    rows = []
    with open(route_dir(quant_dir, 'tesmall') / 'tesmall_counts.tsv', newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        samples = next(reader)[2:]
        for row in reader:
            if row and row[0] == 'miRNA':
                rows += [('tesmall', s, row[1], name_to_id.get(row[1], ''), float(c or 0)) for s, c in zip(samples, row[2:])]
    return rows


def tinyrna(quant_dir, name_to_id, **_):
    """The workflow's tinyrna_counts.tsv (tiny-count feature counts joined over samples); loci summed per accession."""
    shares, names = {}, {}
    with open(route_dir(quant_dir, 'tinyrna') / 'tinyrna_counts.tsv', newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        samples = next(reader)[3:]
        for row in reader:
            if not row or row[1] != 'miRNA':
                continue
            accession = re.sub(r'_\d+$', '', row[0])
            names.setdefault(accession, row[2].split(', ')[0])
            for sample, value in zip(samples, row[3:]):
                shares.setdefault((accession, sample), []).append(float(value or 0))
    return [('tinyrna', s, names[a], a, math.fsum(c)) for (a, s), c in shares.items()]


def smrnaseq(quant_dir, name_to_id, **_):
    """nf-core/smrnaseq's mirtop table as the route writes it (miRNA, samples), by miRBase name."""
    return named_counts('smrnaseq', route_dir(quant_dir, 'smrnaseq') / 'mirna.tsv', name_to_id)


def biocore_htseq(quant_dir, name_to_id, **_):
    """The biocore_htseq route's joined mature counts (miRNA, samples), by miRBase name."""
    return named_counts('biocore_htseq', route_dir(quant_dir, 'biocore_htseq') / 'htseq_counts.tsv', name_to_id)


def biocore_miraligner(quant_dir, name_to_id, **_):
    """The biocore_miraligner route's joined mature counts (miRNA, samples), by miRBase name."""
    return named_counts('biocore_miraligner', route_dir(quant_dir, 'biocore_miraligner') / 'mirna.tsv', name_to_id)


def named_counts(method, path, name_to_id):
    """Common rows of a table of miRNA names and one column per sample. A header without unique sample columns, or a row
    whose field count differs from the header (e.g. a truncated file), stops the evaluation."""
    rows = []
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = next(reader, None)
        samples = header[1:] if header and header[0] == 'miRNA' else []
        if not samples or len(set(samples)) != len(samples) or not all(samples):
            raise ValueError('{}: expected a miRNA column and unique sample columns, got {}'.format(path, header))
        for i, row in enumerate(reader, 2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError('{}:{}: {} fields, expected {}'.format(path, i, len(row), len(header)))
            rows += [(method, s, row[0], name_to_id.get(row[0], ''), float(c)) for s, c in zip(samples, row[1:])]
    return rows


ADAPTERS = {'unitas': unitas, 'biocore': biocore, 'mirge3': mirge3, 'mirflowz': mirflowz, 'tesmall': tesmall, 'tinyrna': tinyrna, 'smrnaseq': smrnaseq,
            'biocore_htseq': biocore_htseq, 'biocore_miraligner': biocore_miraligner}

# Each method's count table in its folder (route_dir: quant/<route>/ for the production routes, the benchmark's own
# folder for the others, #659): (path, delimiter, columns before the samples). The records bind to it (table_sha256
# in reference.tsv or settings.tsv); an official route is scored from its export (EXPORTED), whose samples
# table_samples() reads.
TABLES = {'unitas': ('mir_counts.tsv', '\t', 1), 'biocore': ('mir_counts.tsv', '\t', 1), 'mirge3': ('miR.Counts.csv', ',', 1),
          'mirflowz': ('all_mirna_counts.tab', '\t', 1), 'tesmall': ('tesmall_counts.tsv', '\t', 2),
          'tinyrna': ('tinyrna_counts.tsv', '\t', 3), 'smrnaseq': ('mirna.tsv', '\t', 1),
          'biocore_htseq': ('htseq_counts.tsv', '\t', 1), 'biocore_miraligner': ('mirna.tsv', '\t', 1)}
# Methods whose reference.tsv is written by quant_reference after their count table, with that table's SHA-256.
TABLE_BOUND_RECORDS = ('mirflowz', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner')
# Methods renamed since (#434). A project prepared earlier names them in its benchmark/dataset.yaml; evaluating it stops
# with the new names rather than reading the outputs under the old ones.
RENAMED = {'htseq': 'biocore_htseq', 'miraligner': 'biocore_miraligner'}


def table_samples(method, quant_dir):
    """The sample columns of the count table a method is scored from, in their order: an official route's exported
    mir_counts.tsv, another method's TABLES entry."""
    path, sep, skip = ('export/mir_counts.tsv', '\t', 1) if method in EXPORTED else TABLES[method]
    with open(route_dir(quant_dir, method) / path, newline='') as fh:
        header = next(csv.reader(fh, delimiter=sep), [])
    return header[skip:]  # as written: the adapters score under the literal column names


def method_record(method, quant_dir, names, name='reference.tsv'):
    """{name: value} for the named fields of a method's reference.tsv in its folder (route_dir; written by unitas_reference,
    mirge3_reference and quant_reference): unique field and value columns, rows as wide as the header, and exactly one
    non-empty row per name; ValueError otherwise."""
    path = route_dir(quant_dir, method) / name  # reference.tsv, or settings.tsv (#417)
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    header = rows[0] if rows else []
    if len(set(header)) != len(header) or 'field' not in header or 'value' not in header:
        raise ValueError('{}: expected unique field and value columns, got {}'.format(path, header))
    for i, row in enumerate(rows[1:], 2):
        if row and len(row) != len(header):
            raise ValueError('{}:{}: {} fields, expected {}'.format(path, i, len(row), len(header)))
    f, v = header.index('field'), header.index('value')
    out = {}
    for name in names:
        found = [row[v] for row in rows[1:] if row and row[f] == name]
        if len(found) != 1 or not found[0].strip():
            raise ValueError('{}: expected one non-empty {} row, found {}'.format(path, name, len(found)))
        out[name] = found[0]
    return out


def method_mirbase(method, quant_dir):
    """(miRNA database, release) a method annotated with, from its reference.tsv."""
    record = method_record(method, quant_dir, ('mirna_database', 'mirna_release'))
    return record['mirna_database'], record['mirna_release']


def table_sha256(method, quant_dir):
    """SHA-256 of a method's count table."""
    with open(route_dir(quant_dir, method) / TABLES[method][0], 'rb') as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def common_table(methods, quant_dir, name_to_id, prefix, mirflowz_gff=None, mature=None):
    unknown = [m for m in methods if m not in ADAPTERS]
    if unknown:
        raise ValueError('no benchmark adapter for method(s) {}; available: {}'.format(', '.join(unknown), ', '.join(ADAPTERS)))
    rows = []
    for method in methods:
        rows += ADAPTERS[method](quant_dir, name_to_id, prefix=prefix, mirflowz_gff=mirflowz_gff, mature=mature)
    return [row for row in rows if row[4]]


# isomiR table (#454)
ISOMIR_COLUMNS = ('method', 'sample', 'mature_name', 'mature_id', 'sequence', 'label', 'count')
CANONICAL, ISOMIR = 'canonical', 'isomiR'
MIRGE3_DATABASES = {'mirbase': 'miRBase', 'mirgenedb': 'MirGeneDB'}  # the merge files' names (rules/mirge3.smk)
MIRGE3_MIN_EXACT = 2  # MIN_PROJECT_EXACT of rules/scripts/mirge3_counts.py
MIRGE3_ANNOTATION = {'Sequence', 'annotFlag', 'exact miRNA', 'hairpin miRNA', 'mature tRNA', 'primary tRNA', 'snoRNA', 'rRNA',
                     'ncrna others', 'mRNA', 'isomiR miRNA', 'spike-in'}  # mapped.csv's columns other than the samples
MIRTOP_ANNOTATION = ('UID', 'Read', 'miRNA', 'Variant', 'iso_5p', 'iso_3p', 'iso_add3p', 'iso_snp', 'iso_5p_nt', 'iso_3p_nt',
                     'iso_add3p_nt', 'iso_snp_nt')


def exported_isomirs(method, quant_dir):
    """An official route's isomiR rows: its object's mod['isomir'] as export writes it (isomir_counts.tsv, rows
    `read|mirna`, and isomir_counts_anno.tsv), the rows mirgff3.DEFAULT_LAYER counts, which add up to `X` (the object's
    contract, section 7). No labels: the object's canonical call is the read against the miRBase mature, which the
    synthetic scores would find always right (as for biocore_htseq)."""
    base = route_dir(quant_dir, method) / 'export'
    accession = export_features(method, quant_dir)
    counted = {}
    with open(base / 'isomir_counts_anno.tsv', newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            variant = {k: int(row[k]) if row[k] not in ('', 'NA') else None for k in ('iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv')}
            variant['placement'] = row['placement']
            counted[row['isomir_id']] = (row['mirna'], row['read']) if mirgff3.in_layer(mirgff3.DEFAULT_LAYER, variant) else None
    rows = []
    with open(base / 'isomir_counts.tsv', newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        samples = next(reader)[1:]
        for i, row in enumerate(reader, 2):
            if not row:
                continue
            if row[0] not in counted or len(row) != len(samples) + 1:
                raise ValueError('{}:{}: {} is not in isomir_counts_anno.tsv, or the row has {} fields'.format(
                    base / 'isomir_counts.tsv', i, row[0], len(row)))
            if counted[row[0]]:
                mirna, read = counted[row[0]]
                rows += [(method, s, mirna, accession.get(mirna, ''), read, '', float(c)) for s, c in zip(samples, row[1:]) if float(c)]
    return rows


def unitas_isomirs(quant_dir, name_to_id, **_):
    return exported_isomirs('unitas', quant_dir)


def biocore_isomirs(quant_dir, name_to_id, **_):
    return exported_isomirs('biocore', quant_dir)


def mirge3_isomirs(quant_dir, name_to_id, **_):
    base = route_dir(quant_dir, 'mirge3')
    database = method_record('mirge3', quant_dir, ('mirna_database',))['mirna_database']
    merge_files = sorted(base.glob('lib/*/annotation.Libs/*_merges_{}.csv'.format(MIRGE3_DATABASES.get(database.lower(), database))))
    if len(merge_files) != 1:
        raise ValueError('{}: expected one merge file of the {} library under lib/*/annotation.Libs, found {}'.format(
            base, database, len(merge_files)))
    groups = {}
    with open(merge_files[0]) as fh:
        for line in fh:
            fields = line.strip().split(',')
            groups.update((member, fields[0]) for member in fields[1:])
    rows, exact = [], collections.Counter()
    with open(base / 'mapped.csv', newline='') as fh:
        reader = csv.DictReader(fh)
        samples = [c for c in reader.fieldnames or [] if c not in MIRGE3_ANNOTATION]
        for row in reader:
            exact_name, isomir_name = row['exact miRNA'], row['isomiR miRNA']
            if exact_name and isomir_name:
                raise ValueError('{}: read {} has both an exact ({}) and an isomiR ({}) miRNA'.format(
                    base / 'mapped.csv', row['Sequence'], exact_name, isomir_name))
            if not (exact_name or isomir_name):
                continue
            name = groups.get(exact_name or isomir_name, exact_name or isomir_name)
            for sample in samples:
                count = float(row[sample])
                if exact_name:
                    exact[name] += count
                if count:
                    rows.append(('mirge3', sample, name, name_to_id.get(name.split('/')[0], ''), row['Sequence'],
                                 CANONICAL if exact_name else ISOMIR, count))
    return [row for row in rows if exact[row[2]] >= MIRGE3_MIN_EXACT]


def mirflowz_strands(gff):
    """Name -> strand of the miRNAs in mirflowz's extended annotation."""
    strands = {}
    with open(gff) as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if not line.startswith('#') and len(fields) == 9:
                name = dict(a.split('=', 1) for a in fields[8].split(';') if '=' in a).get('Name')
                if name:
                    strands[name] = fields[6]
    return strands


def reverse_complement(sequence):
    return sequence[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def mirflowz_isomirs(quant_dir, name_to_id, mirflowz_gff=None, mature=None, **_):
    if not mirflowz_gff:
        raise ValueError("mirflowz's isomiR rows need its annotation, for the strand of each locus")
    locus_names, strands = mirflowz_names(mirflowz_gff), mirflowz_strands(mirflowz_gff)
    id_to_seq = {accession: seq for accession, seq in (mature or {}).values()}
    rows = []
    for feature, counts in read_matrix(route_dir(quant_dir, 'mirflowz') / 'all_mirna_counts.tab', '\t').items():
        fields = feature.split('|')
        name = fields[0]
        if strands.get(name) not in ('+', '-'):
            raise ValueError('mirflowz miRNA {} is not on a strand in {}'.format(name, mirflowz_gff))
        accession = locus_names.get(name) or name_to_id.get(name, '')
        if len(fields) == 1:
            sequence, label = id_to_seq.get(accession, ''), CANONICAL
        else:
            sequence, label = (fields[-1] if strands[name] == '+' else reverse_complement(fields[-1])), ISOMIR
        rows += [('mirflowz', s, name, accession, sequence, label, c) for s, c in counts.items()]
    return rows


def smrnaseq_isomirs(quant_dir, name_to_id, **_):
    path = route_dir(quant_dir, 'smrnaseq') / 'joined_samples_mirtop.tsv'
    rows, seen = [], set()
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = next(reader, [])
        if tuple(header[:len(MIRTOP_ANNOTATION)]) != MIRTOP_ANNOTATION or len(header) == len(MIRTOP_ANNOTATION):
            raise ValueError('{}: expected the columns {} and the samples, got {}'.format(path, ', '.join(MIRTOP_ANNOTATION), header))
        samples = header[len(MIRTOP_ANNOTATION):]
        for i, row in enumerate(reader, 2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError('{}:{}: {} fields, expected {}'.format(path, i, len(row), len(header)))
            if row[0] in seen:  # one collapsed read annotated twice: the route counts its first row only
                continue
            seen.add(row[0])
            label = CANONICAL if row[3] == 'NA' else ISOMIR
            rows += [('smrnaseq', s, row[2], name_to_id.get(row[2], ''), row[1], label, float(c))
                     for s, c in zip(samples, row[len(MIRTOP_ANNOTATION):])]
    return rows


def biocore_miraligner_isomirs(quant_dir, name_to_id, **_):
    rows = []
    for sample in table_samples('biocore_miraligner', quant_dir):
        path = route_dir(quant_dir, 'biocore_miraligner') / sample / 'isomir.tsv'
        totals = collections.defaultdict(float)
        with open(path) as fh:
            header = fh.readline().rstrip('\n').split('\t')
            if header != ['isomiR', 'count']:
                raise ValueError('{}: expected the columns isomiR, count, got {}'.format(path, header))
            for i, line in enumerate(fh, 2):
                fields = line.rstrip('\n').split('\t')
                parts = fields[0].rsplit('_', 2)
                variant = parts[-1].split(';')
                if len(fields) != 2 or len(parts) != 3 or len(variant) != 4:
                    raise ValueError('{}:{}: expected `<miRNA>_<sequence>_<mism;add;t5;t3>` and a count, got {!r}'.format(path, i, line[:100]))
                if variant[0] != '0':  # a substitution: the route leaves it out of its mature table
                    continue
                label = CANONICAL if variant[1:] == ['0', '0', '0'] else ISOMIR
                totals[(parts[0], parts[1], label)] += float(fields[1])
        rows += [('biocore_miraligner', sample, name, name_to_id.get(name, ''), sequence, label, count)
                 for (name, sequence, label), count in totals.items()]
    return rows


def biocore_htseq_isomirs(quant_dir, name_to_id, **_):
    rows = []
    for sample in table_samples('biocore_htseq', quant_dir):
        path = route_dir(quant_dir, 'biocore_htseq') / sample / 'isomir.tsv'
        with open(path) as fh:
            header = fh.readline().rstrip('\n').split('\t')
            if header != ['isomiR', 'count']:
                raise ValueError('{}: expected the columns isomiR, count, got {}'.format(path, header))
            for i, line in enumerate(fh, 2):
                fields = line.rstrip('\n').split('\t')
                name, _, sequence = fields[0].rpartition('_')
                if len(fields) != 2 or not name or not sequence:
                    raise ValueError('{}:{}: expected `<miRNA>_<sequence>` and a count, got {!r}'.format(path, i, line[:100]))
                rows.append(('biocore_htseq', sample, name, name_to_id.get(name, ''), sequence, '', float(fields[1])))
    return rows


ISOMIR_ADAPTERS = {'unitas': unitas_isomirs, 'biocore': biocore_isomirs, 'mirge3': mirge3_isomirs, 'mirflowz': mirflowz_isomirs, 'smrnaseq': smrnaseq_isomirs,
                   'biocore_htseq': biocore_htseq_isomirs, 'biocore_miraligner': biocore_miraligner_isomirs}


def isomir_table(methods, quant_dir, name_to_id, prefix, mirflowz_gff=None, mature=None):
    """(rows of ISOMIR_COLUMNS, methods without isomiR output): the rows of each method in ISOMIR_ADAPTERS, summed per
    method, sample, name, accession, sequence and label, without zero counts."""
    totals = collections.defaultdict(float)
    for method in methods:
        if method in ISOMIR_ADAPTERS:
            for *key, count in ISOMIR_ADAPTERS[method](quant_dir, name_to_id, prefix=prefix, mirflowz_gff=mirflowz_gff, mature=mature):
                totals[tuple(key)] += count
    return [key + (count,) for key, count in totals.items() if count], [m for m in methods if m not in ISOMIR_ADAPTERS]


def check_isomirs(isomirs, common, methods):
    """ValueError unless, for each of `methods`, the isomiR rows of each sample and reported miRNA add up to its count
    in the common table (relative tolerance 1e-6): the isomiR table must be the method's own counting."""
    sums, counts = collections.defaultdict(float), collections.defaultdict(float)
    for method, sample, name, _, _, _, count in isomirs:
        sums[(method, sample, name)] += count
    for method, sample, name, _, count in common:
        if method in methods:
            counts[(method, sample, name)] += float(count)
    wrong = sorted(key for key in set(sums) | set(counts) if not math.isclose(sums[key], counts[key], rel_tol=1e-6, abs_tol=1e-6))
    if wrong:
        method, sample, name = wrong[0]
        raise ValueError('{} isomiR rows do not add up to the common table ({} of {} method, sample and miRNA), e.g. {} {} {}: {:g} in '
                         'the isomiR rows, {:g} in the common table'.format(', '.join(sorted({w[0] for w in wrong})), len(wrong),
                                                                           len(set(sums) | set(counts)), method, sample, name,
                                                                           sums[wrong[0]], counts[wrong[0]]))
