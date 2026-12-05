"""Synthetic UNITAS outputs for the smallrna MuData tests (#549): a reference dump, per-sample miR tables and the
workflow's own tables made from them (test_unitas_mirgff3.py, test_smallrna_mudata.py)."""
from pathlib import Path
import random
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / 'smallrna/rules/quant/scripts'
sys.path.insert(0, str(SCRIPTS))

import unitas_mirgff3  # noqa: E402

RNG = random.Random(5490)
OTHER = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}


def rnd(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


# Synthetic hairpins: let-7z-5p on two loci, miR-9001 with only its 5p arm annotated, miR-9002 with both arms, and
# miR-9003a/b, whose 3p matures have one sequence (UNITAS counts that sequence's reads under the last, miR-9003b-3p).
H1 = rnd(90)
LET7 = H1[12:34]
H2 = rnd(14) + H1[12:]
H9001, H9002 = rnd(90), rnd(90)
SAME = rnd(22)
H9003A, H9003B = rnd(56) + SAME + rnd(12), rnd(54) + SAME + rnd(14)
H9004 = rnd(60)  # its only mature, labelled 5p, lies past the middle: the 3p arm by position, the 5p arm empty
HAIRPINS = {'let-7z-1': H1, 'let-7z-2': H2, 'miR-9001': H9001, 'miR-9002': H9002, 'miR-9003a': H9003A, 'miR-9003b': H9003B,
            'miR-9004': H9004}
MATURES = [('let-7z-5p', 'MIMAT9000001', LET7), ('miR-9001-5p', 'MIMAT9000002', H9001[12:34]),
           ('miR-9002-5p', 'MIMAT9000003', H9002[12:34]), ('miR-9002-3p', 'MIMAT9000004', H9002[56:78]),
           ('miR-9003a-3p', 'MIMAT9000005', SAME), ('miR-9003b-3p', 'MIMAT9000006', SAME), ('miR-9004-5p', 'MIMAT9000007', H9004[20:42])]
TAILS = ['A', 'C', 'G', 'T', 'AA']
SAMPLES = ['S1', 'S2']


def tail_for(seq, hairpin):
    """A one-base tail that differs from the hairpin base after `seq`."""
    return OTHER[hairpin[hairpin.find(seq) + len(seq)]]


def substitute(read, position):
    return read[:position - 1] + OTHER[read[position - 1]] + read[position:]


def unitas_rows(scale):
    """(miR-name, sequence, {column: reads}) of one sample's unitas.miR-table, as UNITAS names them; `scale` varies the
    counts, with fractions."""
    let7_tail = tail_for(LET7, H1)
    trimmed = LET7[1:]
    arm9001 = H9001[60:81]  # the 3p arm, which has no mature
    snv9002 = substitute(H9002[12:34], 5)
    ext9003 = H9003A[56:79]  # one templated base longer, on miR-9003a
    rows = [('let-7z-5p', LET7, {"+N0-3'": 7 * scale, '{}-tailed_reads'.format(let7_tail): 3 * scale}),
            ('let-7z-1-5p ', trimmed, {"+N0-3'": 4 * scale}),  # a hairpin-arm name, with UNITAS's trailing space
            ('miR-9001-3p ', arm9001, {"+N0-3'": 2}),
            ('miR-9002-5p(5{}->{}) '.format(H9002[16], snv9002[4]), snv9002, {"+N0-3'": 1.5 * scale}),
            ('miR-9002-3p', H9002[56:78], {"+N0-3'": 0.25 * scale, 'AA-tailed_reads': 1}),
            ('miR-9003b-3p', SAME, {"+N0-3'": 6 * scale}),
            ('miR-9003a-3p ', ext9003, {"+N0-3'": 1}),
            ('miR-9004-5p', H9004[20:42], {"+N0-3'": 2}),
            ('miR-9004-3p ', H9004[19:42], {"+N0-3'": 1})]  # UNITAS names the arm by position
    return rows


def write_table(path, rows):
    header = ['miR-name', 'sequence', 'total_reads', "+N0-3'", "+N1-3'", "+N2-3'"] + ['{}-tailed_reads'.format(t) for t in TAILS]
    lines = ['\t'.join(header)]
    for name, seq, values in rows:
        tails = [values.get('{}-tailed_reads'.format(t), 0) for t in TAILS]
        total = values.get("+N0-3'", 0) + sum(tails)
        n1 = sum(c for t, c in zip(TAILS, tails) if len(t) == 1)
        n2 = sum(c for t, c in zip(TAILS, tails) if len(t) == 2)
        lines.append('\t'.join([name, seq, repr(total), repr(values.get("+N0-3'", 0)), repr(n1), repr(n2)] + [repr(c) for c in tails]))
    path.write_text('\n'.join(lines) + '\n')


def rebuilt_reads(rows):
    """{read: (count, [names])} of miR-table rows: each read rebuilt as the sequence plus its tail, with the names of the
    rows that list it, as UNITAS's annotation matrix lists a read's hits."""
    out = {}
    for name, seq, values in rows:
        for column, count in values.items():
            if not count:
                continue
            read = seq if column == "+N0-3'" else seq + column[:-len('-tailed_reads')]
            total, names = out.get(read, (0, []))
            out[read] = (total + count, names + [name.strip()] if name.strip() not in names else names)
    return out


def write_matrix(path, rows, labels=None):
    """unitas.full_annotation_matrix.txt of a sample's rows; `labels` {read: [labels]} replaces a read's hits."""
    lines = ['sequence\treads\tannotation(s)']
    for read, (count, names) in rebuilt_reads(rows).items():
        lines.append('\t'.join([read, repr(count)] + list((labels or {}).get(read, names))) + '\t')
    lines.append('TTTTGGGGCCCCAAAATTTT\t3\tsnoRNA|ENST00000000001.1-ENSG00000000001.1 (1-20)\t')  # another class
    path.write_text('\n'.join(lines) + '\n')


# A read UNITAS divides between two miRNAs (miR-9002-5p with a one-base tail, miR-9001-5p with a mismatch) and lists
# under different names in different samples: in S1 half is an untailed row named after miR-9001-5p, in S2 another read
# came first and named that row after miR-9002-5p. Its hits in the annotation matrix are the same in both samples.
M5 = H9002[12:34]
SWITCH_TAIL = OTHER[H9002[34]]
SWITCH_READ = M5 + SWITCH_TAIL
SWITCH_LABELS = ['miR-9002-5p', 'miR-9001-5p(3A->C)']
# miR-9001-5p's own reads, as many over both samples (4.5) as miR-9002-5p has from reads on it alone (its substituted
# read), so the switching read is shared half and half.
EVIDENCE_9001 = [('miR-9001-5p', H9001[12:34], {"+N0-3'": 2.25})]


def switch_rows(sample, count=8):
    other = 'miR-9001-5p(3A->C) ' if sample == SAMPLES[0] else 'miR-9002-5p(23{}->C) '.format(SWITCH_TAIL)
    return [('miR-9002-5p', M5, {'{}-tailed_reads'.format(SWITCH_TAIL): count / 2}), (other, SWITCH_READ, {"+N0-3'": count / 2})]


def write_simplified(path, rows):
    counts = {}
    for name, _, values in rows:
        key = unitas_mirgff3.simplified(name)
        counts[key] = counts.get(key, 0) + sum(values.values())
    path.write_text('miR_name\tabsolute_counts' + ''.join('\n{}\t{!r}'.format(k, v) for k, v in counts.items()))


def write_dump(dump):
    dump.mkdir(parents=True)
    lines = []
    for name, accession, seq in MATURES:
        lines += ['>mmu-{} {} Mus musculus {}'.format(name, accession, name), seq.replace('T', 'U')]
        lines += ['>hsa-{} {} Homo sapiens {}'.format(name, accession.replace('MIMAT9', 'MIMAT8'), name), seq.replace('T', 'U')]
    (dump / 'miRBase_mature').write_text('\n'.join(lines) + '\n')
    (dump / 'miRBase_hairpin_Mouse.fas').write_text(''.join('>{}_stem-loop\n{}\n'.format(n, s) for n, s in HAIRPINS.items()))
    (dump / 'miRBase_hairpin_non-Mouse.fas').write_text('>hsa-mir-9001 MI8\n{}\n'.format(H9001))


# The release's hairpin.fa as gcfdb keeps it (one organism; a human line checks the organism is read from the header):
# miR-9002 stands for two miRBase hairpins of one sequence, and miR-9004 is named differently by miRBase.
RELEASE_HAIRPINS = [('mmu-let-7z-1', 'MI9000001', H1), ('mmu-let-7z-2', 'MI9000002', H2), ('mmu-mir-9001', 'MI9000003', H9001),
                    ('mmu-mir-9002-1', 'MI9000004', H9002), ('mmu-mir-9002-2', 'MI9000005', H9002),
                    ('mmu-mir-9003a', 'MI9000006', H9003A), ('mmu-mir-9003b', 'MI9000007', H9003B), ('mmu-mir-9004c', 'MI9000008', H9004)]


def write_release_hairpins(path, records=RELEASE_HAIRPINS):
    lines = ['>{} {} {} {} {} stem-loop\n{}'.format(n, a, *(('Mus', 'musculus', n[4:]) if n.startswith('mmu') else ('Homo', 'sapiens', n[4:])), s)
             for n, a, s in records]
    lines.append('>hsa-mir-9001 MI8000003 Homo sapiens mir-9001 stem-loop\n{}'.format(H9001))
    path.write_text('\n'.join(lines) + '\n')


# The release's miRBase GFF3 for those hairpins: each mature on the hairpins that hold it, except that miR-9002-3p is
# annotated on mmu-mir-9002-2 only (so the mirtop copy names that hairpin for its reads).
# As miRBase does, the GFF3 annotates a mature on its own hairpins only, not on every hairpin with its sequence: the
# identical miR-9003a-3p and miR-9003b-3p each on its own hairpin, and miR-9002-3p on the second of its two hairpins.
OWN_HAIRPINS = {'miR-9003a-3p': 'mmu-mir-9003a', 'miR-9003b-3p': 'mmu-mir-9003b', 'miR-9002-3p': 'mmu-mir-9002-2'}


def write_mirbase_gff3(path):
    lines, start = ['##gff-version 3', '# microRNAs:               miRBase v22'], 1000
    for name, accession, hairpin in RELEASE_HAIRPINS:
        lines.append('chr1\t.\tmiRNA_primary_transcript\t{}\t{}\t.\t+\t.\tID={};Alias={};Name={}'.format(
            start, start + len(hairpin) - 1, accession, accession, name))
        for mature, mimat, seq in MATURES:
            if seq in hairpin and OWN_HAIRPINS.get(mature, name) == name:
                at = start + hairpin.find(seq)
                lines.append('chr1\t.\tmiRNA\t{}\t{}\t.\t+\t.\tID={};Alias={};Name=mmu-{};Derives_from={}'.format(
                    at, at + len(seq) - 1, mimat, mimat, mature, accession))
        start += 1000
    path.write_text('\n'.join(lines) + '\n')


def write_route(base, scales=(1, 2), mutate=None, extra=(), per_sample=None, labels=None):
    """Synthetic UNITAS outputs under `base`: the dump, each sample's miR tables and annotation matrix, mir_counts.tsv and
    isomir_counts.tsv (the workflow's own scripts) and reference.tsv. `mutate(sample, rows)` changes a sample's miR
    table and matrix only (not its simplified table); `extra` rows are added to every sample's outputs and
    `per_sample(sample)` rows to that sample's, as UNITAS would write them; `labels` {read: [labels]} sets a read's hits
    in the matrices. Returns the miR tables; each sample's matrix is beside its table."""
    write_dump(base / 'dump')
    write_release_hairpins(base / 'hairpin.fa')
    write_mirbase_gff3(base / 'mirbase.gff3')
    tables, simplified = [], []
    for sample, scale in zip(SAMPLES, scales):
        out = base / 'unitas' / sample
        out.mkdir(parents=True)
        rows = unitas_rows(scale) + list(extra) + (per_sample(sample) if per_sample else [])
        write_simplified(out / 'miR-table_Mouse.simplified.txt', rows)
        listed = mutate(sample, rows) if mutate else rows
        write_table(out / 'unitas.miR-table_Mouse.txt', listed)
        write_matrix(out / 'unitas.full_annotation_matrix.txt', listed, labels)
        tables.append(out / 'unitas.miR-table_Mouse.txt')
        simplified.append(out / 'miR-table_Mouse.simplified.txt')
    with open(base / 'mir_counts.tsv', 'w') as out:
        subprocess.run([sys.executable, str(SCRIPTS / 'unitas_mirtable.py'), *map(str, simplified)], check=True, stdout=out)
    subprocess.run([sys.executable, str(SCRIPTS / 'unitas_isomirtable.py'), *map(str, tables), '--output', str(base / 'isomir_counts.tsv')], check=True)
    (base / 'reference.tsv').write_text('field\tvalue\tsource\nmirna_database\tmirbase\tgcf_mirna_db.tsv\n'
                                        'mirna_release\t22\tgcf_mirna_db.tsv\ndump\t/synthetic/dump\tconfiguration\n')
    return tables


def run(base, tables, hairpin_table=None):
    return subprocess.run([sys.executable, str(SCRIPTS / 'unitas_mirgff3.py'), '--dump', str(base / 'dump'), '--organism', 'mus_musculus',
                           '--reference', str(base / 'reference.tsv'), '--mir-counts', str(base / 'mir_counts.tsv'),
                           '--tool', 'gcfntnu/unitas:test', '--gff', str(base / 'unitas.mirgff3.gff'),
                           '--features', str(base / 'unitas_mirna_features.tsv'), '--hairpin-table', str(hairpin_table or base / 'unitas_hairpins.tsv'),
                           '--tables', *map(str, tables),
                           '--annotation-matrices', *[str(t.parent / 'unitas.full_annotation_matrix.txt') for t in tables],
                           '--mirbase-hairpins', *([str(base / 'hairpin.fa')] if (base / 'hairpin.fa').exists() else [])],
                          capture_output=True, text=True)
