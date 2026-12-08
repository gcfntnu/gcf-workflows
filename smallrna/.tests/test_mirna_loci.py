"""mirna_loci.py (#556): the genome loci of a route's mature miRNAs, on the synthetic UNITAS route and genome of
unitas_fixture.py."""
import csv
from pathlib import Path
import subprocess
import sys

import pytest

from unitas_fixture import H9001, H9004, run, run_loci, write_genome, write_route
import mirgff3  # noqa: E402  (unitas_fixture puts the scripts on the path)
import mirna_loci  # noqa: E402


def read_loci(path):
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    assert tuple(rows[0]) == mirgff3.MIRNA_LOCI_COLUMNS
    return [dict(zip(rows[0], row)) for row in rows[1:]]


@pytest.fixture
def route(tmp_path):
    tables = write_route(tmp_path)
    assert run(tmp_path, tables).returncode == 0
    write_genome(tmp_path)
    return tmp_path


def test_a_row_per_mature_and_locus_of_its_mirbase_hairpins(route):
    result = run_loci(route)
    assert result.returncode == 0 and result.stderr == ''
    rows = read_loci(route / 'mirna_loci.tsv')
    by = {(r['mirna'], r['hairpin_accession'], r['chromosome']): r for r in rows}
    assert len(by) == len(rows) == 13
    # the GFF3's own row where the release annotates the mature on that hairpin; else its place in the hairpin's sequence
    assert {k[:2] for k, r in by.items() if r['span_from'] == 'hairpin_sequence'} == {
        ('miR-9002-3p', 'MI9000004'), ('miR-9003a-3p', 'MI9000007'), ('miR-9003b-3p', 'MI9000006')}
    let7 = by[('let-7z-5p', 'MI9000001', '1')]
    assert (let7['hairpin'], let7['mirbase_hairpin'], let7['start'], let7['end'], let7['strand']) == ('let-7z-1', 'mmu-let-7z-1', '10012', '10033', '+')
    # the minus strand counts from the hairpin's end; `chr1` is the GTF's `1`
    minus = by[('miR-9001-5p', 'MI9000003', '1')]
    assert (minus['start'], minus['end'], minus['hairpin_start'], minus['hairpin_end'], minus['strand']) == (
        str(30089 - H9001.find(H9001[12:34]) - 21), str(30089 - 12), '30000', '30089', '-')
    # a further locus of a hairpin whose matures Derives_from the bare accession (the rat placement)
    second = by[('miR-9004-5p', 'MI9000008', '2')]
    assert (second['start'], second['end'], second['span_from']) == (str(5000 + len(H9004) - 1 - 20 - 21), str(5000 + len(H9004) - 1 - 20), 'annotation')
    assert all(int(r['end']) - int(r['start']) + 1 == 22 for r in rows)


def test_genes_at_a_hairpin_on_its_strand(route):
    assert run_loci(route).returncode == 0
    by = {(r['mirna'], r['hairpin_accession'], r['chromosome']): r for r in read_loci(route / 'mirna_loci.tsv')}
    let7 = by[('let-7z-5p', 'MI9000001', '1')]
    assert (let7['mirna_genes'], let7['host_genes'], let7['host_gene_names']) == (
        'ENSMUSG90000001', 'ENSMUSG8000001,ENSMUSG8000002', 'Hostgene,ENSMUSG8000002')  # an unnamed gene by its ID
    # a miRNA gene and a containing gene on the other strand, and a gene that overlaps in part, are not the hairpin's
    assert [by[('miR-9001-5p', 'MI9000003', '1')][c] for c in ('mirna_genes', 'host_genes', 'host_gene_names')] == ['', '', '']
    assert by[('miR-9002-5p', 'MI9000004', '1')]['host_genes'] == ''


def test_without_a_row_in_the_locus_the_place_comes_from_mirbase_else_from_the_sequence():
    """#642 reviews: where miRBase annotates the mature on a hairpin of the same sequence, that place, whatever its arm;
    else its only place; else of several copies the first when it lies on the 5p arm (the arm the feature writers give
    the mature in this hairpin, by its first copy, unitas_mirgff3.arm_of) and the last otherwise. The feature's own arms
    do not count: a mature can be 5p in one hairpin and 3p in another."""
    feature = {'mirna_id': 'x', 'sequence': 'ACGT'}
    assert mirna_loci.sequence_offset(feature, 'h', 'ACGTTTACGT', {6}) == 6  # miRBase's place, though on the 3p arm
    assert mirna_loci.sequence_offset(feature, 'h', 'TTACGTTT', set()) == 2
    assert mirna_loci.sequence_offset(feature, 'h', 'ACGTTTACGT', set()) == 0  # one copy per arm: the 5p one
    assert mirna_loci.sequence_offset(feature, 'h', 'ACGTACGTTTTTTTTT', set()) == 0  # twice on the 5p arm: the first
    assert mirna_loci.sequence_offset(feature, 'h', 'TTTTTTTTACGTACGT', set()) == 12  # twice on the 3p arm: the last
    assert mirna_loci.sequence_offset(feature, 'h', 'TTTTACGTACGT', set()) == 4  # a first copy centred on the midpoint is 5p
    for known, sequence, message in (({0, 6}, 'ACGTTTACGT', 'x: miRBase annotates it at 2 places in hairpins of the sequence of h'),
                                     (set(), 'TTTT', 'x: not in the sequence of hairpin h')):
        with pytest.raises(SystemExit, match=message):
            mirna_loci.sequence_offset(feature, 'h', sequence, known)


def test_identical_hairpins_in_separate_rows_share_mirbases_place(tmp_path):
    """#642 review: a route that keeps identical hairpins as separate rows (biocore 2.0). The mature is twice on the 5p
    arm; miRBase annotates it at the second copy on one hairpin only, and the other takes that place, not the first copy."""
    hairpin, mature = 'GGACGTGGACGTGG' + 'C' * 14, 'ACGTGG'
    (tmp_path / 'features.tsv').write_text('mirna_id\tkind\tsequence\thairpins\tmirbase_accession\tarm\n'
                                           'x\tmature\t{}\th-a,h-b\tMIMAT9\t5p\n'.format(mature))
    (tmp_path / 'hairpins.tsv').write_text('hairpin\tsequence\tmirbase_hairpins\thairpin_accessions\n'
                                           'h-a\t{0}\th-a\tMI91\nh-b\t{0}\th-b\tMI92\n'.format(hairpin))
    end = 1000 + len(hairpin) - 1
    (tmp_path / 'genome.gff3').write_text('##gff-version 3\n# genome-build-id: GRCm39\n'
                                          'chr1\t.\tmiRNA_primary_transcript\t1000\t{0}\t.\t+\t.\tID=MI91;Alias=MI91;Name=h-a\n'
                                          'chr1\t.\tmiRNA\t1008\t1013\t.\t+\t.\tID=MIMAT9;Alias=MIMAT9;Name=x;Derives_from=MI91\n'
                                          'chr1\t.\tmiRNA_primary_transcript\t5000\t{1}\t.\t+\t.\tID=MI92;Alias=MI92;Name=h-b\n'.format(end, end + 4000))
    (tmp_path / 'genes.gtf').write_text('#!genome-version GRCm39\n1\tensembl\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_biotype "lncRNA";\n')
    result = subprocess.run([sys.executable, str(Path(mirna_loci.__file__)), '--features', str(tmp_path / 'features.tsv'),
                             '--hairpin-table', str(tmp_path / 'hairpins.tsv'), '--gff', str(tmp_path / 'genome.gff3'),
                             '--gtf', str(tmp_path / 'genes.gtf'), '--assembly', 'GRCm39', '--output', str(tmp_path / 'out.tsv')],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert sorted((r['hairpin_accession'], r['start'], r['span_from']) for r in read_loci(tmp_path / 'out.tsv')) == [
        ('MI91', '1008', 'annotation'), ('MI92', '5008', 'hairpin_sequence')]


def test_rows_inside_two_overlapping_loci_of_a_repeat_go_to_the_place_every_locus_has(tmp_path):
    """#642 reviews: two loci of a tandem-repeat hairpin overlap by its period and the mature repeats at that period, so
    each of the placement's rows (Derives_from the bare accession) fits both loci: places 8 and 12 in the first, 4 and 8
    in the second. Each locus takes the row at the place the mature has in both, 8, and so does an identical hairpin
    without rows of the mature."""
    hairpin, mature = 'ACGT' * 7, 'ACGTAC'
    (tmp_path / 'features.tsv').write_text('mirna_id\tkind\tsequence\thairpins\tmirbase_accession\n'
                                           'x\tmature\t{}\th,h2\tMIMAT9\n'.format(mature))
    (tmp_path / 'hairpins.tsv').write_text('hairpin\tsequence\tmirbase_hairpins\thairpin_accessions\n'
                                           'h\t{0}\th\tMI91\nh2\t{0}\th2\tMI92\n'.format(hairpin))
    locus = 'chr1\t.\tmiRNA_primary_transcript\t{}\t{}\t.\t+\t.\tID={};Alias=MI91;Name=h\n'
    row = 'chr1\t.\tmiRNA\t{}\t{}\t.\t+\t.\tID={};Alias=MIMAT9;Name=x;Derives_from=MI91\n'
    (tmp_path / 'genome.gff3').write_text('##gff-version 3\n# genome-build-id: GRCm39\n' + locus.format(1000, 1027, 'MI91') +
                                          row.format(1008, 1013, 'MIMAT9') + locus.format(1004, 1031, 'MI91_2') + row.format(1012, 1017, 'MIMAT9_1') +
                                          'chr1\t.\tmiRNA_primary_transcript\t5000\t5027\t.\t+\t.\tID=MI92;Alias=MI92;Name=h2\n')
    (tmp_path / 'genes.gtf').write_text('#!genome-version GRCm39\n1\tensembl\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_biotype "lncRNA";\n')
    result = subprocess.run([sys.executable, str(Path(mirna_loci.__file__)), '--features', str(tmp_path / 'features.tsv'),
                             '--hairpin-table', str(tmp_path / 'hairpins.tsv'), '--gff', str(tmp_path / 'genome.gff3'),
                             '--gtf', str(tmp_path / 'genes.gtf'), '--assembly', 'GRCm39', '--output', str(tmp_path / 'out.tsv')],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert sorted((r['hairpin_start'], r['start'], r['span_from']) for r in read_loci(tmp_path / 'out.tsv')) == [
        ('1000', '1008', 'annotation'), ('1004', '1012', 'annotation'), ('5000', '5008', 'hairpin_sequence')]


def overlap_project(tmp_path, rows):
    """Two loci of a tandem-repeat hairpin four bases apart (MI91 at 1000, MI91_2 at 1004) and mature rows `rows`
    ([(start, Derives_from)]); returns mirna_loci.py's result."""
    hairpin, mature = 'ACGT' * 7, 'ACGTAC'
    (tmp_path / 'features.tsv').write_text('mirna_id\tkind\tsequence\thairpins\tmirbase_accession\nx\tmature\t{}\th\tMIMAT9\n'.format(mature))
    (tmp_path / 'hairpins.tsv').write_text('hairpin\tsequence\tmirbase_hairpins\thairpin_accessions\nh\t{}\th\tMI91\n'.format(hairpin))
    locus = 'chr1\t.\tmiRNA_primary_transcript\t{}\t{}\t.\t+\t.\tID={};Alias=MI91;Name=h\n'
    row = 'chr1\t.\tmiRNA\t{}\t{}\t.\t+\t.\tID=MIMAT9_{};Alias=MIMAT9;Name=x;Derives_from={}\n'
    (tmp_path / 'genome.gff3').write_text('##gff-version 3\n# genome-build-id: GRCm39\n' + locus.format(1000, 1027, 'MI91') +
                                          locus.format(1004, 1031, 'MI91_2') + ''.join(row.format(start, start + 5, n, parent) for n, (start, parent) in enumerate(rows)))
    (tmp_path / 'genes.gtf').write_text('#!genome-version GRCm39\n1\tensembl\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_biotype "lncRNA";\n')
    return subprocess.run([sys.executable, str(Path(mirna_loci.__file__)), '--features', str(tmp_path / 'features.tsv'),
                           '--hairpin-table', str(tmp_path / 'hairpins.tsv'), '--gff', str(tmp_path / 'genome.gff3'),
                           '--gtf', str(tmp_path / 'genes.gtf'), '--assembly', 'GRCm39', '--output', str(tmp_path / 'out.tsv')],
                          capture_output=True, text=True)


def test_a_further_locus_takes_its_own_row_before_the_bare_accessions(tmp_path):
    """#642 review: the bare accession's row (the first locus's in miRBase's GFF3) also fits the second locus, at place
    4; the second locus's own row, at place 12, is its row."""
    result = overlap_project(tmp_path, [(1008, 'MI91'), (1016, 'MI91_2')])
    assert result.returncode == 0, result.stderr
    assert sorted((r['hairpin_start'], r['start'], r['span_from']) for r in read_loci(tmp_path / 'out.tsv')) == [
        ('1000', '1008', 'annotation'), ('1004', '1016', 'annotation')]


def test_one_row_that_two_loci_would_take_stops(tmp_path):
    """#642 review: the only row of the mature fits both loci (places 8 and 4); a row is one locus's, so it stops."""
    result = overlap_project(tmp_path, [(1008, 'MI91')])
    assert result.returncode != 0 and 'x: its row 1:1008-1013 lies in two loci of MI91, 1000-1027 and 1004-1031' in result.stderr


@pytest.mark.parametrize('parent', ['MI9000001', 'MI9000001_2'])
def test_overlapping_loci_of_one_hairpin_each_get_their_own_row(route, parent):
    """#642 review: a second locus of let-7z-1 that overlaps the first on its strand, its mature row Derives_from the bare
    accession (the rat placement) or its own ID: inside both loci, each row goes to the locus whose sequence it fits."""
    gff = route / 'genome.gff3'
    shift, lines = 5, gff.read_text().splitlines(True)
    hairpin = next(l for l in lines if 'ID=MI9000001;' in l).split('\t')
    mature = next(l for l in lines if 'ID=MIMAT9000001;' in l).split('\t')
    moved = lambda fields, attributes: '\t'.join(fields[:3] + [str(int(fields[3]) + shift), str(int(fields[4]) + shift)] + fields[5:8] + [attributes])
    lines += [moved(hairpin, 'ID=MI9000001_2;Alias=MI9000001;Name=mmu-let-7z-1\n'),
              moved(mature, 'ID=MIMAT9000001_1;Alias=MIMAT9000001;Name=mmu-let-7z-5p;Derives_from={}\n'.format(parent))]
    gff.write_text(''.join(lines))
    result = run_loci(route)
    assert result.returncode == 0, result.stderr
    rows = [r for r in read_loci(route / 'mirna_loci.tsv') if r['mirna'] == 'let-7z-5p' and r['hairpin_accession'] == 'MI9000001']
    assert sorted((r['hairpin_start'], r['start'], r['span_from']) for r in rows) == [
        ('10000', '10012', 'annotation'), ('10005', '10017', 'annotation')]


def test_matures_whose_hairpins_have_no_locus_are_listed(route):
    gff = route / 'genome.gff3'
    gff.write_text(''.join(line for line in gff.read_text().splitlines(True) if 'MI9000003' not in line and 'MIMAT9000002' not in line))
    result = run_loci(route)
    assert result.returncode == 0
    assert result.stderr.strip() == 'mirna_loci.py: 1 matures without a locus in genome.gff3: miR-9001-5p'
    assert 'miR-9001-5p' not in {r['mirna'] for r in read_loci(route / 'mirna_loci.tsv')}


def test_a_comma_in_a_gene_name_outside_every_locus_does_not_stop(route):
    """#642 review: only the host names written to host_gene_names must be free of the column's separator."""
    assert run_loci(route).returncode == 0
    before = (route / 'mirna_loci.tsv').read_text()
    with open(route / 'genes.gtf', 'a') as fh:
        fh.write('1\tensembl\tgene\t900000\t901000\t.\t+\t.\tgene_id "ENSMUSG8000009"; gene_name "Far,away"; gene_biotype "protein_coding";\n')
    result = run_loci(route)
    assert result.returncode == 0, result.stderr
    assert (route / 'mirna_loci.tsv').read_text() == before


@pytest.mark.parametrize('change, message', [
    (lambda base: (base / 'genome.gff3').write_text((base / 'genome.gff3').read_text().replace('GRCm39', 'GRCm38')),
     "genome-build-id 'GRCm38', not the genome assembly 'GRCm39'"),
    (lambda base: (base / 'genes.gtf').write_text((base / 'genes.gtf').read_text().replace('version GRCm39', 'version GRCm38')),
     "genome-version 'GRCm38', not the genome assembly 'GRCm39'"),
    (lambda base: (base / 'genes.gtf').write_text(''.join(l for l in (base / 'genes.gtf').read_text().splitlines(True) if not l.startswith('2\t'))),
     'the GFF3 sequence chr2 is not in the GTF'),
    (lambda base: (base / 'unitas_hairpins.tsv').write_text((base / 'unitas_hairpins.tsv').read_text().replace('\tmmu-let-7z-1\tMI9000001', '\t\t')),
     'let-7z-5p: hairpin let-7z-1 has no miRBase hairpins (a MirGeneDB reference?)'),
    (lambda base: (base / 'genes.gtf').write_text((base / 'genes.gtf').read_text().replace('"Hostgene"', '"Host,gene"')),
     "host gene ENSMUSG8000001: its name 'Host,gene' has a comma"),
])
def test_it_stops(route, change, message):
    change(route)
    result = run_loci(route)
    assert result.returncode != 0 and message in result.stderr
    assert not (route / 'mirna_loci.tsv').exists()


def test_two_rows_of_a_mature_in_one_locus_stop(route):
    gff = route / 'genome.gff3'
    lines = gff.read_text().splitlines(True)
    gff.write_text(''.join(lines + [l.replace('ID=MIMAT9000001;', 'ID=MIMAT9000001_9;') for l in lines if 'ID=MIMAT9000001;' in l]))
    result = run_loci(route)
    assert result.returncode != 0 and 'let-7z-5p: 2 rows in the locus 1:10000-10089 of MI9000001' in result.stderr
