"""mirna_loci.py (#556): the genome loci of a route's mature miRNAs, on the synthetic UNITAS route and genome of
unitas_fixture.py."""
import csv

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
    """#642 review: where miRBase annotates the mature on a hairpin of the same sequence, that place, whatever its arm;
    else its only place; else of the copies on its arm by their midpoints the first on 5p, the last on 3p (a repeat)."""
    feature = {'mirna_id': 'x', 'sequence': 'ACGT', 'arm': '5p'}
    assert mirna_loci.sequence_offset(feature, 'h', 'ACGTTTACGT', {6}) == 6  # miRBase's place, though on the 3p arm
    assert mirna_loci.sequence_offset(feature, 'h', 'TTACGTTT', set()) == 2
    assert mirna_loci.sequence_offset(feature, 'h', 'ACGTTTACGT', set()) == 0
    assert mirna_loci.sequence_offset(dict(feature, arm='3p'), 'h', 'ACGTTTACGT', set()) == 6
    assert mirna_loci.sequence_offset(feature, 'h', 'ACGTACGTTTTTTTTT', set()) == 0  # twice on the 5p arm: the first
    assert mirna_loci.sequence_offset(dict(feature, arm='3p'), 'h', 'TTTTTTTTACGTACGT', set()) == 12
    for known, arm, sequence, message in (
            ({0, 6}, '5p', 'ACGTTTACGT', 'x: miRBase annotates it at 2 places in hairpins of the sequence of h'),
            (set(), '5p,3p', 'ACGTTTACGT', "x: 2 times in hairpin h, none on its arm '5p,3p', and miRBase annotates none of them"),
            (set(), '3p', 'ACGTACGTTTTTTTTT', "x: 2 times in hairpin h, none on its arm '3p'"),
            (set(), '5p', 'TTTT', "x: 0 times in hairpin h")):
        with pytest.raises(SystemExit, match=message):
            mirna_loci.sequence_offset(dict(feature, arm=arm), 'h', sequence, known)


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
     "gene name 'Host,gene' has a comma"),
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
