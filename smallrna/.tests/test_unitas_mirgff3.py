"""UNITAS's miR tables as mirGFF3 and the miRNA features of its dump (#549), on a synthetic dump and synthetic tables:
UNITAS's names resolved to miRNA features, tails rebuilt, the checks against its tables, and the rules' dry run."""
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from test_biocore_route import CLASS_FILES, classes_id, made_before, planned_files
from test_quant_methods import ROOT, configure, dry_run, rule_block, snakemake
from unitas_fixture import (EVIDENCE_9001, H1, H9001, H9002, H9003A, H9004, HAIRPINS, LET7, MATURES, RELEASE_HAIRPINS, SAME, SAMPLES, SCRIPTS, SWITCH_LABELS,
                            SWITCH_READ, run, substitute, switch_rows, tail_for, unitas_rows, write_release_hairpins, write_route,
                            write_simplified)

sys.path.insert(0, str(SCRIPTS))

import mirgff3  # noqa: E402
import unitas_mirgff3  # noqa: E402


@pytest.fixture
def route(tmp_path):
    tables = write_route(tmp_path)
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    return tmp_path


def read_features(path):
    lines = path.read_text().splitlines()
    header = lines[0].split('\t')
    return {row[0]: dict(zip(header, row)) for row in (line.split('\t') for line in lines[1:])}


def test_features_are_the_dump_matures_and_the_arms_without_one_mature(route):
    feats = read_features(route / 'unitas_mirna_features.tsv')
    matures = {k for k, f in feats.items() if f['kind'] == 'mature'}
    assert matures == {name for name, _, _ in MATURES}
    arms = {k for k, f in feats.items() if f['kind'] == 'arm'}
    # miR-9004's 5p arm has no mature by position, but a mature has its name: no arm feature
    assert arms == {'let-7z-1-3p', 'let-7z-2-3p', 'miR-9001-3p', 'miR-9003a-5p', 'miR-9003b-5p'}
    assert feats['miR-9004-5p']['kind'] == 'mature' and feats['miR-9004-5p']['arm'] == '3p'
    assert feats['let-7z-5p']['hairpins'] == 'let-7z-1,let-7z-2' and feats['let-7z-5p']['accession'] == 'MIMAT9000001'
    assert feats['miR-9002-3p']['arm'] == '3p' and feats['miR-9002-5p']['arm'] == '5p'
    assert feats['miR-9003a-3p']['same_sequence'] == 'miR-9003b-3p'
    assert (feats['miR-9003a-3p']['route_reads'], feats['miR-9003b-3p']['route_reads']) == ('False', 'True')
    assert feats['miR-9001-3p']['sequence'] == '' and feats['miR-9001-3p']['accession'] == ''


def test_features_carry_their_mirbase_identifiers(route):
    """Matures: miRBase ID and MIMAT from the dump. Hairpins: joined by sequence to the release, so a route hairpin can
    stand for several miRBase hairpins, under another name."""
    feats = read_features(route / 'unitas_mirna_features.tsv')
    let7 = feats['let-7z-5p']
    assert (let7['mirbase_name'], let7['mirbase_accession']) == ('mmu-let-7z-5p', 'MIMAT9000001')
    assert (let7['mirbase_hairpins'], let7['hairpin_accessions']) == ('mmu-let-7z-1,mmu-let-7z-2', 'MI9000001,MI9000002')
    assert (feats['miR-9002-5p']['mirbase_hairpins'], feats['miR-9002-5p']['hairpin_accessions']) == \
        ('mmu-mir-9002-1,mmu-mir-9002-2', 'MI9000004,MI9000005')
    assert feats['miR-9004-5p']['mirbase_hairpins'] == 'mmu-mir-9004c'
    arm = feats['miR-9001-3p']
    assert arm['kind'] == 'arm' and (arm['mirbase_name'], arm['mirbase_accession'], arm['mirbase_hairpins']) == ('', '', 'mmu-mir-9001')
    assert 'hairpin.fa sha256 ' in (route / 'unitas.mirgff3.gff').read_text()


def read_hairpins(path):
    lines = [line.split('\t') for line in path.read_text().splitlines()]
    assert tuple(lines[0]) == mirgff3.HAIRPIN_COLUMNS
    return {row[0]: tuple(row[1:]) for row in lines[1:]}


def test_the_hairpin_table_has_every_hairpin_of_the_features_with_the_sequence_reads_are_placed_on(route):
    """#556: each dump hairpin the features name, in DNA, with the release's hairpins of its sequence (several where the
    release has identical hairpins; the release's hairpins of other species left out)."""
    table = read_hairpins(route / 'unitas_hairpins.tsv')
    feats = read_features(route / 'unitas_mirna_features.tsv')
    assert list(table) == sorted({h for f in feats.values() for h in f['hairpins'].split(',')}) == sorted(HAIRPINS)
    assert {h: row[0] for h, row in table.items()} == HAIRPINS
    assert table['miR-9002'][1:] == ('mmu-mir-9002-1,mmu-mir-9002-2', 'MI9000004,MI9000005')
    assert table['miR-9001'][1:] == ('mmu-mir-9001', 'MI9000003') and table['miR-9004'][1:] == ('mmu-mir-9004c', 'MI9000008')


def test_outputs_replace_the_earlier_ones_only_when_all_are_written(tmp_path):
    """#640 review: a hairpin table that cannot be written leaves the earlier mirGFF3 and features as they were."""
    tables = write_route(tmp_path)
    assert run(tmp_path, tables).returncode == 0
    earlier = {name: (tmp_path / name).read_bytes() for name in ('unitas.mirgff3.gff', 'unitas_mirna_features.tsv')}
    (tmp_path / 'unitas.mirgff3.gff').write_text('earlier\n')
    result = run(tmp_path, tables, hairpin_table=tmp_path / 'missing' / 'unitas_hairpins.tsv')
    assert result.returncode != 0 and (tmp_path / 'unitas.mirgff3.gff').read_text() == 'earlier\n'
    assert (tmp_path / 'unitas_mirna_features.tsv').read_bytes() == earlier['unitas_mirna_features.tsv']


def test_matures_that_share_a_name_are_features_of_their_own(tmp_path):
    """#571: two matures named alike (miRBase 23.1, rat miR-3084b-3p): IDs by accession, and a read UNITAS labels with
    that name goes to the one it places on."""
    other = H9003A[10:32]  # on miR-9003a's 5p arm, named like miR-9001-5p
    tables = write_route(tmp_path, extra=[('miR-9001-5p', other, {"+N0-3'": 5})])
    with open(tmp_path / 'dump/miRBase_mature', 'a') as out:
        out.write('>mmu-miR-9001-5p MIMAT9000099 Mus musculus miR-9001-5p\n{}\n'.format(other.replace('T', 'U')))
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    feats = read_features(tmp_path / 'unitas_mirna_features.tsv')
    assert {'miR-9001-5p_MIMAT9000002', 'miR-9001-5p_MIMAT9000099'} <= set(feats) and 'miR-9001-5p' not in feats
    assert feats['miR-9001-5p_MIMAT9000099']['name'] == 'miR-9001-5p' and feats['miR-9001-5p_MIMAT9000099']['hairpins'] == 'miR-9003a'
    gff = (tmp_path / 'unitas.mirgff3.gff').read_text()
    assert any(other in line and 'miR-9001-5p_MIMAT9000099' in line for line in gff.splitlines())


def test_a_dump_hairpin_the_release_lacks_stops(tmp_path):
    tables = write_route(tmp_path)
    write_release_hairpins(tmp_path / 'hairpin.fa', [r for r in RELEASE_HAIRPINS if r[0] != 'mmu-mir-9004c'])
    result = run(tmp_path, tables)
    assert result.returncode != 0 and "dump hairpins ['miR-9004']" in result.stderr


def test_a_mirgenedb_dump_gives_mimat_aliases_only(tmp_path):
    tables = write_route(tmp_path)
    (tmp_path / 'hairpin.fa').unlink()
    (tmp_path / 'reference.tsv').write_text((tmp_path / 'reference.tsv').read_text().replace('\tmirbase\t', '\tmirgenedb\t'))
    (tmp_path / 'dump/gcf_mirgenedb.gff3').write_text('##gff-version 3\n'
                                                     'chr1\t.\tmiRNA\t1\t22\t.\t+\t.\tID=MIMAT9000001;Alias=MIMAT0000001\n'
                                                     'chr1\t.\tmiRNA\t1\t22\t.\t+\t.\tID=MIMAT9000002\n')
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    feats = read_features(tmp_path / 'unitas_mirna_features.tsv')
    assert feats['let-7z-5p']['mirbase_accession'] == 'MIMAT0000001' and feats['miR-9001-5p']['mirbase_accession'] == ''
    assert {f['mirbase_name'] for f in feats.values()} == {''} and {f['hairpin_accessions'] for f in feats.values()} == {''}
    # the hairpins keep their sequences, without miRBase hairpins (#556)
    table = read_hairpins(tmp_path / 'unitas_hairpins.tsv')
    assert {h: row[0] for h, row in table.items()} == HAIRPINS and {row[1:] for row in table.values()} == {('', '')}


def test_reads_go_to_the_features_unitas_names_them_after(route):
    header, samples, rows = mirgff3.read(route / 'unitas.mirgff3.gff')
    assert samples == SAMPLES and header['source-ontology'].startswith('miRBase 22')
    assert header['TOOLS'] == 'unitas gcfntnu/unitas:test' and 'sha256' in header['REFERENCE']
    assert mirgff3.window(header) == {'max_offset': mirgff3.MAX_OFFSET, 'max_added': mirgff3.MAX_ADDED, 'max_substitutions': mirgff3.MAX_SUBSTITUTIONS}
    by = {(r['read'], r['mirna']): r for r in rows}
    tail = tail_for(LET7, H1)
    assert by[(LET7, 'let-7z-5p')]['counts'] == {0: 7, 1: 14} and by[(LET7, 'let-7z-5p')]['variant'] == 'NA'
    tailed = by[(LET7 + tail, 'let-7z-5p')]
    assert tailed['counts'] == {0: 3, 1: 6} and (tailed['iso_add3p_nt'], tailed['route_name'], tailed['route_hits']) == (tail, 'let-7z-5p', 1)
    trimmed = by[(LET7[1:], 'let-7z-5p')]  # let-7z-1-5p: the hairpin arm's mature
    assert (trimmed['iso_5p'], trimmed['route_name'], trimmed['hairpin']) == (1, 'let-7z-1-5p', 'let-7z-1')
    arm = by[(H9001[60:81], 'miR-9001-3p')]
    assert (arm['placement'], arm['variant'], arm['counts']) == ('no_mature', 'NA', {0: 2, 1: 2})
    snv = by[(substitute(H9002[12:34], 5), 'miR-9002-5p')]
    assert (snv['iso_snv_pos'], snv['iso_snv_region'], snv['counts']) == (5, 'seed', {0: 1.5, 1: 3.0})
    assert by[(H9002[56:78] + 'AA', 'miR-9002-3p')]['counts'] == {0: 1, 1: 1}
    assert by[(SAME, 'miR-9003b-3p')]['counts'] == {0: 6, 1: 12}
    # named after the other mature of the sequence: identical matures count as one, on the name UNITAS keeps
    longer = by[(H9003A[56:79], 'miR-9003b-3p')]
    assert (longer['iso_3p'], longer['hairpin'], longer['route_name']) == (1, 'miR-9003a', 'miR-9003a-3p')
    assert not any(r['mirna'] == 'miR-9003a-3p' for r in rows)
    assert by[(H9004[20:42], 'miR-9004-5p')]['counts'] == {0: 2, 1: 2}
    upstream = by[(H9004[19:42], 'miR-9004-5p')]  # miR-9004-3p: the arm's one mature by position
    assert (upstream['iso_5p'], upstream['route_name']) == (-1, 'miR-9004-3p')
    assert all(r['hits'] == 1 and r['weight'] == 1.0 and r['route_hits'] == 1 for r in rows)


def test_a_read_unitas_names_differently_per_sample_is_split_the_same_in_every_sample(tmp_path):
    """#554: UNITAS's tables give half of the read to miR-9001-5p in S1 and all of it to miR-9002-5p in S2; from its
    hits in the annotation matrix it is shared by the two miRNAs' own reads (equal here), the same in both samples."""
    tables = write_route(tmp_path, extra=EVIDENCE_9001, per_sample=switch_rows, labels={SWITCH_READ: SWITCH_LABELS})
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    _, samples, rows = mirgff3.read(tmp_path / 'unitas.mirgff3.gff')
    by = {(r['read'], r['mirna']): r for r in rows}
    for mirna in ('miR-9002-5p', 'miR-9001-5p'):
        row = by[(SWITCH_READ, mirna)]
        assert row['counts'] == {0: 4.0, 1: 4.0} and (row['hits'], row['route_hits'], row['weight']) == (2, 2, 0.5)
    assert by[(SWITCH_READ, 'miR-9002-5p')]['placement'] == 'placed' and by[(SWITCH_READ, 'miR-9001-5p')]['placement'] == 'beyond_limits'


def test_a_shared_read_follows_the_miRNAs_own_reads_over_all_samples(tmp_path):
    """Without reads of its own, miR-9001-5p gets no share of the read it shares with miR-9002-5p."""
    tables = write_route(tmp_path, per_sample=switch_rows, labels={SWITCH_READ: SWITCH_LABELS})
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    _, _, rows = mirgff3.read(tmp_path / 'unitas.mirgff3.gff')
    shared = [r for r in rows if r['read'] == SWITCH_READ]
    assert [(r['mirna'], r['counts'], r['weight'], r['route_hits']) for r in shared] == [('miR-9002-5p', {0: 8.0, 1: 8.0}, 1.0, 2)]


def test_reads_without_own_evidence_split_by_their_hits():
    """No feature of the read has reads of its own: each hit takes an equal share."""
    counted = unitas_mirgff3.assign({'R': {0: 6.0}}, {'R': {'a': ['a-1', 'a-2'], 'b': ['b']}})
    assert sorted((f, c, n) for _, f, c, _, n in counted) == [('a', {0: 4.0}, 3), ('b', {0: 2.0}, 3)]


def test_a_label_with_two_mismatches_is_a_mirna_label(tmp_path):
    """UNITAS writes two mismatches as `(<pos><ref>-><alt>|<pos><ref>-><alt>)`; the `|` is not another class's."""
    read = substitute(substitute(H9002[12:34], 5), 9)
    name = 'miR-9002-5p(5{}->{}|9{}->{}) '.format(H9002[16], read[4], H9002[20], read[8])
    tables = write_route(tmp_path, extra=[(name, read, {"+N0-3'": 2})])
    result = run(tmp_path, tables)
    assert result.returncode == 0, result.stderr
    _, _, rows = mirgff3.read(tmp_path / 'unitas.mirgff3.gff')
    row = next(r for r in rows if r['read'] == read)
    assert (row['mirna'], row['route_name'], row['counts']) == ('miR-9002-5p', name.strip(), {0: 2.0, 1: 2.0})


def test_labels_that_differ_between_samples_stop(tmp_path):
    tables = write_route(tmp_path, per_sample=switch_rows)  # the matrices list the names the tables use
    result = run(tmp_path, tables)
    assert result.returncode != 0 and 'differ from another sample' in result.stderr


def test_a_read_missing_from_the_annotation_matrix_stops(tmp_path):
    tables = write_route(tmp_path)
    matrix = tables[0].parent / 'unitas.full_annotation_matrix.txt'
    matrix.write_text('\n'.join(l for l in matrix.read_text().splitlines() if not l.startswith(H9001[60:81] + '\t')) + '\n')
    result = run(tmp_path, tables)
    assert result.returncode != 0 and 'miRNA reads differ between the annotation matrix and the miR table' in result.stderr


def test_rows_add_up_to_unitas_tables(route):
    _, samples, rows = mirgff3.read(route / 'unitas.mirgff3.gff')
    totals = {}
    for r in rows:
        key = unitas_mirgff3.simplified(r['route_name'])
        totals[key] = [a + r['counts'].get(j, 0) for j, a in enumerate(totals.get(key, [0, 0]))]
    lines = (route / 'mir_counts.tsv').read_text().splitlines()
    assert lines[0].split('\t') == ['mirna_id'] + SAMPLES
    assert {line.split('\t')[0]: [float(v) for v in line.split('\t')[1:]] for line in lines[1:]} == totals


def test_an_unknown_name_stops(tmp_path):
    tables = write_route(tmp_path, mutate=lambda s, rows: rows + [('miR-77777-5p', 'ACGT' * 5, {"+N0-3'": 1})])
    write_simplified(tmp_path / 'unitas/S1/miR-table_Mouse.simplified.txt', unitas_rows(1))
    result = run(tmp_path, tables)
    # the matrix label is no miRNA of the dump, so the read is missing from the matrix's miRNA reads
    assert result.returncode != 0 and 'only in the table [\'{}\']'.format('ACGT' * 5) in result.stderr


def test_tails_that_do_not_add_up_stop(tmp_path):
    tables = write_route(tmp_path)
    text = tables[0].read_text().replace('\t10\t7\t', '\t11\t7\t')
    tables[0].write_text(text)
    result = run(tmp_path, tables)
    assert result.returncode != 0 and "+N0-3' and the tails add up to" in result.stderr


def test_rows_that_disagree_with_the_simplified_table_stop(tmp_path):
    tables = write_route(tmp_path, mutate=lambda s, rows: [r if r[0] != 'miR-9003b-3p' or s != 'S2' else (r[0], r[1], {"+N0-3'": 5})
                                                            for r in rows])
    result = run(tmp_path, tables)
    assert result.returncode != 0 and 'miR-9003b-3p in S2: the miR table rows add up to 5.0, the simplified table has 12.0' in result.stderr


def test_a_mature_outside_every_hairpin_stops(tmp_path):
    tables = write_route(tmp_path)
    with open(tmp_path / 'dump/miRBase_mature', 'a') as out:
        out.write('>mmu-miR-9999 MIMAT9000099 Mus musculus miR-9999\n' + 'ACGU' * 5 + '\n')
    result = run(tmp_path, tables)
    assert result.returncode != 0 and 'mature miR-9999 (MIMAT9000099) is in no hairpin' in result.stderr


H5MU = 'data/tmp/smallrna/quant/unitas/unitas.h5mu'


def test_a_mirgenedb_dump_plans_no_release_hairpins(tmp_path):
    def select(settings):
        settings.setdefault('db', {}).setdefault('unitas', {})['mirna_db'] = 'mirgenedb'
    returncode, output = dry_run(tmp_path, 'unitas', select, printshell=True, target=H5MU)
    assert returncode == 0, output
    assert 'hairpin.fa' not in rule_block(output, 'unitas_mirgff3')
    # no genome loci of the matures from MirGeneDB (#556)
    assert 'rule mirna_loci:' not in output and '--mirna-loci' not in rule_block(output, 'unitas_mudata')
    returncode, output = dry_run(tmp_path, 'unitas', select, target='multiqc_report')
    assert returncode == 0, output
    assert 'rule unitas_mirtop:' not in output and 'isomirs.mirtop.gff' not in output  # mirtop's copy needs miRBase names
    # an earlier miRBase run's mirtop copy would be delivered with the MirGeneDB results: stop
    stale = tmp_path / 'data/tmp/smallrna/bfq/exprs/isomirs.mirtop.gff'
    stale.parent.mkdir(parents=True, exist_ok=True)
    stale.symlink_to(tmp_path / 'gone.gff')
    returncode, output = dry_run(tmp_path, 'unitas', select, target='multiqc_report')
    assert returncode != 0 and 'the mirtop copy of an earlier miRBase run remains' in output, output[-2000:]
    returncode, output = dry_run(tmp_path, 'unitas', select)  # when delivery is planned, so quant_all still runs (#642 review)
    assert returncode == 0, output
    stale.unlink()
    returncode, output = dry_run(tmp_path, 'unitas', select, target='multiqc_report')
    assert returncode == 0, output


def test_the_mirtop_copy_is_planned_and_delivered_for_a_mirbase_dump(tmp_path):
    """#549 readers: the mirGFF3's mirtop copy, in the mirtop image, from the release's hairpins and GFF3."""
    returncode, output = dry_run(tmp_path, 'unitas', printshell=True, target='multiqc_report')
    assert returncode == 0, output
    block = rule_block(output, 'unitas_mirtop')
    assert 'unitas_mirtop.py --gff data/tmp/smallrna/quant/unitas/unitas.mirgff3.gff' in block
    assert '--features data/tmp/smallrna/quant/unitas/unitas_mirna_features.tsv' in block and '--dump data/ext/unitas/' in block
    assert '/fasta/hairpin.fa' in block and '--mirbase-gff data/ext/mirbase/mus_musculus/release-' in block and '/anno/genes.' in block
    assert '--output data/tmp/smallrna/quant/unitas/unitas.mirtop.gff' in block
    delivered = rule_block(output, 'bfq_level2_mirtop')
    assert 'data/tmp/smallrna/quant/unitas/unitas.mirtop.gff' in delivered and 'data/tmp/smallrna/bfq/exprs/isomirs.mirtop.gff' in delivered


def test_a_custom_reference_folder_records_its_gtf_not_the_configured_release(tmp_path):
    """#642 review: a ref_dir folder can hold another Ensembl release than db.ensembl.release, so the object records the
    GTF the loci came from instead of the release."""
    custom = tmp_path / 'custom' / 'GRCm39'
    (custom / 'anno').mkdir(parents=True)
    (custom / 'anno/genes.gtf').write_text('#!genome-version GRCm39\n')
    returncode, output = dry_run(tmp_path, 'unitas', update=lambda s: s.update(ref_dir=str(custom)), printshell=True, target=H5MU)
    assert returncode == 0, output
    assert "--genome-assembly GRCm39 --gene-annotation {}".format(custom / 'anno/genes.gtf') in rule_block(output, 'unitas_mudata')
    assert '--gtf {}'.format(custom / 'anno/genes.gtf') in rule_block(output, 'mirna_loci')


@pytest.mark.parametrize('how', ['ref_dir', 'GCF_REFDIR'])
def test_a_reference_folder_named_by_override_records_its_gtf_also_at_the_release_path(tmp_path, how):
    """#642 review: a folder that ref_dir or GCF_REFDIR names is the user's, even at the configured release's own path."""
    folder = 'data/ext/ensembl/release-116/mus_musculus/GRCm39'
    (tmp_path / folder / 'anno').mkdir(parents=True)
    (tmp_path / folder / 'anno/genes.gtf').write_text('#!genome-version GRCm39\n')
    configure(tmp_path, 'unitas', (lambda s: s.update(ref_dir=folder)) if how == 'ref_dir' else None)
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(tmp_path), XDG_CACHE_HOME=str(tmp_path / '.cache'), **({'GCF_REFDIR': folder} if how == 'GCF_REFDIR' else {}))
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '--cores', '1', '-n', '-p', H5MU],
                            cwd=tmp_path, env=env, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--genome-assembly GRCm39 --gene-annotation {}/anno/genes.gtf".format(folder) in rule_block(result.stdout + result.stderr, 'unitas_mudata')


def test_the_h5mu_is_planned_from_the_mirgff3_and_delivered_with_its_exports(tmp_path):
    returncode, output = dry_run(tmp_path, 'unitas', printshell=True, target=H5MU)
    assert returncode == 0, output
    gff = rule_block(output, 'unitas_mirgff3')
    assert '--dump data/ext/unitas/' in gff and '--organism mus_musculus' in gff and '--tool gcfntnu/unitas:' in gff
    assert '--tables data/tmp/smallrna/quant/unitas/unitas/SR01/unitas.miR-table_Mouse.txt' in gff
    assert '--annotation-matrices data/tmp/smallrna/quant/unitas/unitas/SR01/unitas.full_annotation_matrix.txt' in gff
    assert '--mir-counts data/tmp/smallrna/quant/unitas/mir_counts.tsv' in gff
    assert '--mirbase-hairpins data/ext/mirbase/mus_musculus/release-' in gff and '/fasta/hairpin.fa' in gff
    build = rule_block(output, 'unitas_mudata')
    # the hairpins the reads are placed on, from the mirGFF3's script to the object (#556)
    assert '--hairpin-table data/tmp/smallrna/quant/unitas/unitas_hairpins.tsv' in gff
    assert '--hairpin-table data/tmp/smallrna/quant/unitas/unitas_hairpins.tsv' in build
    assert 'smallrna_mudata.py build --route unitas' in build and '--output ' + H5MU in build
    # the matures' genome loci (#556), with the genome they are on
    assert "--mirna-loci data/tmp/smallrna/quant/unitas/mirna_loci.tsv --genome-assembly GRCm39 --gene-annotation 'Ensembl 116'" in build
    loci = rule_block(output, 'mirna_loci')
    assert '--features data/tmp/smallrna/quant/unitas/unitas_mirna_features.tsv' in loci and '--assembly GRCm39' in loci
    assert '--hairpin-table data/tmp/smallrna/quant/unitas/unitas_hairpins.tsv' in loci and '--gtf data/ext/ensembl/release-116/mus_musculus/GRCm39/anno/genes.gtf' in loci
    assert '--gff data/ext/mirbase/mus_musculus/release-23.1/anno/genes.' in loci
    for flag, name in (('--totals', 'totals'), ('--ncrna-features', 'features'), ('--ncrna-counts', 'counts'), ('--trf', 'trf')):
        assert '{} data/tmp/smallrna/quant/unitas/ncrna/{}.tsv'.format(flag, name) in build
    assert '--class-summary' not in build and 'annotations.tsv' not in build
    # the classes, ncRNA features and tRNA fragments from UNITAS's annotation matrices and summaries (#555)
    ncrna = rule_block(output, 'unitas_ncrna')
    assert 'unitas_ncrna.py --dump data/ext/unitas/' in ncrna and '--organism mus_musculus' in ncrna and 'rna_classes.tsv' in ncrna
    assert '--annotation-matrices data/tmp/smallrna/quant/unitas/unitas/SR01/unitas.full_annotation_matrix.txt' in ncrna
    assert '--summaries data/tmp/smallrna/quant/unitas/unitas/SR01/unitas.annotation_summary.txt' in ncrna
    assert '--totals data/tmp/smallrna/quant/unitas/ncrna/totals.tsv' in ncrna
    assert '--sample-info data/tmp/sample_info.tsv' in build and '--reference data/tmp/smallrna/quant/unitas/reference.tsv' in build
    assert '--workflow-commit' not in build and '--filter' not in build and '.json' not in build  # provenance and QC stay out of the object
    # the matures UNITAS's low-complexity filter removes and the removed reads that fit them (#559): UNITAS on the dump's
    # matures alone, with the route's options but no reference sequences, then the table from every sample's matrix
    run = rule_block(output, 'unitas_low_complexity_matures')
    assert '--input data/tmp/smallrna/quant/unitas/low_complexity/matures.fastq' in run and '-- -species_miR_only' in run
    assert '-refseq' not in run and '--outdir data/tmp/smallrna/quant/unitas/low_complexity/unitas ' in run
    assert 'unitas_low_complexity.py fastq --dump data/ext/unitas/' in rule_block(output, 'unitas_low_complexity_fastq')
    table = rule_block(output, 'unitas_low_complexity')
    assert '--filtered data/tmp/smallrna/quant/unitas/low_complexity/unitas/unitas.full_annotation_matrix.txt' in table
    assert '--annotation-matrices data/tmp/smallrna/quant/unitas/unitas/SR01/unitas.full_annotation_matrix.txt' in table
    assert ('--low-complexity-matures data/tmp/smallrna/quant/unitas/low_complexity/matures.tsv '
            '--low-complexity-reads data/tmp/smallrna/quant/unitas/low_complexity/reads.tsv') in build
    returncode, output = dry_run(tmp_path, 'unitas', printshell=True, target='multiqc_report')
    assert returncode == 0, output
    exported = rule_block(output, 'unitas_export')
    assert 'smallrna_mudata.py export ' + H5MU in exported and '--mir-counts data/tmp/smallrna/quant/unitas/export/mir_counts.tsv' in exported
    delivered = rule_block(output, 'bfq_level2_exprs').split('output:', 1)
    for name in ('mir_counts.tsv', 'mir_features.tsv', 'isomir_counts.tsv', 'isomir_counts_anno.tsv'):
        assert 'data/tmp/smallrna/quant/unitas/export/' + name in delivered[0] and 'data/tmp/smallrna/bfq/exprs/' + name in delivered[1]
    assert H5MU in delivered[0] and 'data/tmp/smallrna/bfq/exprs/unitas.h5mu' in delivered[1]
    assert '--mirna-low-complexity data/tmp/smallrna/quant/unitas/export/mirna_low_complexity.tsv' in exported
    assert 'data/tmp/smallrna/bfq/exprs/mirna_low_complexity.tsv' in delivered[1]
    assert 'data/tmp/smallrna/quant/unitas/mir_counts.tsv' not in delivered[0]
    for figure in ('bfq_level2_pca', 'bfq_level2_mirna_high'):
        assert H5MU in rule_block(output, figure).split('output:', 1)[0]
    assert 'rule unitas_mirna_anndata:' not in output and 'adata.h5ad' not in output


def test_a_fresh_checkout_plans_no_unitas_ncrna_or_object(tmp_path):
    """A checkout gives the repository's files the checkout time. The class map and its reader are ancient() inputs of
    unitas_ncrna (an edit reruns it through params.classes_id), so a project whose files are all older plans nothing."""
    returncode, output = dry_run(tmp_path, 'unitas', target=H5MU)
    assert returncode == 0, output
    returncode, output = snakemake(tmp_path, '-n', '--summary', H5MU)
    assert returncode == 0, output
    rows = [line.split('\t') for line in output.splitlines() if '\t' in line][1:]
    assert any(row[2] == 'unitas_ncrna' for row in rows), output
    for row in rows:  # output_file, date, rule, log-file(s), status, plan
        for name in [row[0]] + [f for f in row[3].split(',') if f != '-']:
            (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / name).touch()
    old = time.time() - 365 * 86400
    for path in tmp_path.rglob('*'):
        if '.snakemake' not in path.parts:
            os.utime(path, (old, old))
    returncode, output = snakemake(tmp_path, '-n', H5MU)
    assert returncode == 0, output
    assert 'rule unitas_ncrna:' not in output and 'rule unitas_mudata:' not in output, output


def test_an_edit_of_the_class_maps_reader_reruns_unitas_ncrna(tmp_path):
    """In a copy of the repository, a project recorded as done plans unitas_ncrna again for its changed params.classes_id
    (test_biocore_route.py's test of #634 for the UNITAS route); its own plan, as an upstream rerun would hide the reason.
    One edit (#657): of the reader here, of the table in test_biocore_route.py."""
    edited = CLASS_FILES[1]
    repo, project = tmp_path / 'repo', tmp_path / 'project'
    shutil.copytree(ROOT, repo, ignore=shutil.ignore_patterns('.git', '.dev', '.snakemake', '__pycache__', '.pytest_cache'))
    dry_run(project, 'unitas')
    (project / 'Snakefile').write_text('configfile: "config.yaml"\npepfile: "pep/pep_config.yaml"\n'
                                       f'include: {str(repo / "smallrna/smallrna.smk")!r}\n')
    returncode, plan = dry_run(project, 'unitas', target=H5MU)
    assert returncode == 0, plan
    targets = planned_files(plan, 'unitas_ncrna')[1]
    before = min((repo / name).stat().st_mtime for name in CLASS_FILES) - 86400
    made_before(project, plan, repo, before)
    returncode, output = snakemake(project, H5MU, '--touch', '--forcerun', 'unitas_ncrna')
    assert returncode == 0, output
    made_before(project, plan, repo, before)  # the recorded run removed the temporary files its consumers had read
    returncode, output = dry_run(project, 'unitas', target=H5MU)
    assert returncode == 0 and 'rule unitas_ncrna:' not in output, output
    path = repo / edited
    old = classes_id(repo)
    path.write_bytes(path.read_bytes() + b'\n')
    returncode, output = snakemake(project, '-n', *targets, '--allowed-rules', 'unitas_ncrna')
    assert returncode == 0, output
    reason = next(line for line in rule_block(output, 'unitas_ncrna').splitlines() if line.strip().startswith('reason:'))
    assert reason.split(':', 1)[1].strip() == ("Params have changed since last execution: Union of exclusive params before and now "
                                               "across all output: before: '{}' now: '{}'".format(old, classes_id(repo))), reason
