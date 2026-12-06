"""Small-RNA benchmark: synthetic truth, method adapters, metrics, pools (truth groups, oracle, fill) and the prepare/evaluate/summary steps
on synthetic tables."""
import collections
import gzip
import importlib.util
import io
import json
import math
import os
import statistics
from pathlib import Path
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
BENCH = ROOT / 'smallrna/benchmark'
sys.path.insert(0, str(BENCH))
import adapters  # noqa: E402
import benchmark  # noqa: E402
import decoys  # noqa: E402
import fill  # noqa: E402
import metrics  # noqa: E402
import pool  # noqa: E402
import resources  # noqa: E402
import synthetic  # noqa: E402

MATURE = ('>mmu-miR-192-5p MIMAT0000517 Mus musculus miR-192-5p\nCUGACCUAUGAAUUGACAGCCA\n'
          '>mmu-miR-194-5p MIMAT0000224 Mus musculus miR-194-5p\nUGUAACAGCAACUCCAUGUGGA\n'
          '>mmu-miR-204-5p MIMAT0000237 Mus musculus miR-204-5p\nUUCCCUUUGUCAUCCUAUGCCU\n'
          '>hsa-miR-192-5p MIMAT0000222 Homo sapiens miR-192-5p\nCUGACCUAUGAAUUGACAGCCA\n')
GFF = ('##gff-version 3\n# genome-build-id: GRCm39\n'
       '19\t.\tmiRNA_primary_transcript\t1\t90\t.\t+\t.\tID=MI0000234;Alias=MI0000234;Name=mmu-mir-192\n'
       '19\t.\tmiRNA\t10\t31\t.\t+\t.\tID=MIMAT0000517;Alias=MIMAT0000517;Name=mmu-miR-192-5p;Derives_from=MI0000234\n'
       '19\t.\tmiRNA\t50\t71\t.\t+\t.\tID=MIMAT0000224;Alias=MIMAT0000224;Name=mmu-miR-194-5p;Derives_from=MI0000235\n')
NAME_TO_ID = {'mmu-miR-192-5p': 'MIMAT0000517', 'mmu-miR-194-5p': 'MIMAT0000224', 'mmu-miR-204-5p': 'MIMAT0000237'}


@pytest.fixture
def ref(tmp_path):
    ref = tmp_path / 'ext/benchmark/references/mmu-test'
    ref.mkdir(parents=True)
    (ref / 'mature.fa').write_text(MATURE)
    (ref / 'mirna.gff3').write_text(GFF)
    return ref


def test_mature_fasta_keeps_the_species_and_converts_to_dna(ref):
    mature = synthetic.read_mature(ref / 'mature.fa', 'mmu-')
    assert set(mature) == {'mmu-miR-192-5p', 'mmu-miR-194-5p', 'mmu-miR-204-5p'}
    assert mature['mmu-miR-192-5p'] == ('MIMAT0000517', 'CTGACCTATGAATTGACAGCCA')


def test_truth_is_deterministic_and_covers_every_read_class(ref):
    spec = {'seed': 3, 'mirnas': {'mmu-miR-192-5p': 4}, 'random_mirnas': {'n': 1, 'count': [2, 2]},
            'isomirs': [{'mirna': 'mmu-miR-192-5p', 'change': '3p_add_A', 'count': 2},
                        {'mirna': 'mmu-miR-192-5p', 'change': '5p_trim_1', 'count': 1}],
            'random_reads': {'n': 2, 'length': 20}}
    mature = synthetic.read_mature(ref / 'mature.fa', 'mmu-')
    rows = synthetic.truth_rows(spec, mature, synthetic.gff_mature_names(ref / 'mirna.gff3'))
    assert rows == synthetic.truth_rows(spec, mature, synthetic.gff_mature_names(ref / 'mirna.gff3'))
    assert rows[0] == ('canonical', 'mmu-miR-192-5p', 'MIMAT0000517', 'CTGACCTATGAATTGACAGCCA', 4)
    assert rows[1][1] == 'mmu-miR-194-5p'  # the only annotated miRNA left to draw; miR-204 is not on the reference
    assert rows[2][3] == 'CTGACCTATGAATTGACAGCCAA' and rows[3][3] == 'TGACCTATGAATTGACAGCCA'
    assert [r[0] for r in rows[4:]] == ['random', 'random'] and all(len(r[3]) == 20 for r in rows[4:])


def test_unknown_mirna_and_repeated_sequences_fail(ref):
    mature = synthetic.read_mature(ref / 'mature.fa', 'mmu-')
    with pytest.raises(ValueError, match='not in the mature miRNA FASTA'):
        synthetic.truth_rows({'mirnas': {'mmu-miR-1-3p': 2}}, mature, set())
    with pytest.raises(ValueError, match='repeat a sequence'):
        synthetic.truth_rows({'mirnas': {'mmu-miR-192-5p': 2}, 'isomirs': [{'mirna': 'mmu-miR-192-5p', 'change': '3p_trim_1', 'count': 1},
                                                                         {'mirna': 'mmu-miR-192-5p', 'change': '3p_trim_1', 'count': 1}]},
                             mature, set())


def test_reads_carry_umis_and_the_adapter(ref, tmp_path):
    rows = [('canonical', 'mmu-miR-192-5p', 'MIMAT0000517', 'CTGACC', 2)]
    import random
    path = tmp_path / 'S01.fastq.gz'
    assert synthetic.write_sample(path, 'S01', rows, 'TGGAATT', 4, random.Random(1)) == 2
    lines = gzip.open(path, 'rt').read().splitlines()
    assert len(lines[1]) == 4 + 6 + 4 + 7 and lines[1][4:10] == 'CTGACC' and lines[1].endswith('TGGAATT')


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def unitas_dump_dir(ext, organism):
    """Where the project's db.unitas (main.config) puts the organism's UNITAS reference dump."""
    release = yaml.safe_load((BENCH.parents[1] / 'main.config').read_text())['db']['unitas']['release']
    return Path(ext) / 'unitas' / release / 'UNITAS_refdump_{}'.format(organism)


def unitas_dump(ext, organism, species, hairpins):
    """A UNITAS reference dump with only the organism's miRBase hairpins, at unitas_dump_dir."""
    return write(unitas_dump_dir(ext, organism) / 'miRBase_hairpin_{}.fas'.format(species),
                 ''.join('>{}_stem-loop\n{}\n'.format(n, s) for n, s in hairpins.items())).parent


# mmu-mir-194-2: miR-194-5p on its 5' arm, nothing on its 3' arm
MMU_HAIRPINS = {'miR-194-2': 'GGTGTGTAACAGCAACTCCATGTGGACTGTGCTCGGATTCCAGTGGGGCTGCTGTTATCTGGGGCAACC'}


def write_records(quant, methods, database='mirbase', release='23.1', dump=None):
    """Each method's reference.tsv in its folder (adapters.route_dir), as unitas_reference, mirge3_reference and quant_reference write it
    (quant_reference with the SHA-256 of the count table as it is now; UNITAS's with the dump it read, when given)."""
    for method in methods:
        text = 'field\tvalue\tsource\nmirna_database\t{}\tx\nmirna_release\t{}\tx\n'.format(database, release)
        if method == 'unitas' and dump is not None:
            text += 'dump\t{}\tconfiguration\n'.format(dump)
        if method in adapters.TABLE_BOUND_RECORDS:
            text += 'table_sha256\t{}\tx\n'.format(adapters.table_sha256(method, quant))
        write(adapters.route_dir(quant, method) / 'reference.tsv', text)
        if method in adapters.EXPORTED and (quant / adapters.OBJECTS[method]).is_file():  # an input of the object: rebuilt after it
            for path in [quant / adapters.OBJECTS[method]] + sorted((quant / method / 'export').glob('*.tsv')):
                os.utime(path)


UNITAS_MIR_TABLE = "miR-name\tsequence\ttotal_reads\t+N0-3'\t+N1-3'\t+N2-3'\tA-tailed_reads\tT-tailed_reads\n"


PREFIXES = {'homo_sapiens': 'hsa-', 'mus_musculus': 'mmu-', 'rattus_norvegicus': 'rno-'}


def mature_accessions(folder):
    """{miRBase name: accession} of the mature FASTA fixtures of this module and every mature.fa under `folder`."""
    texts = [MATURE, HSA, BLOOD] + [p.read_text() for p in Path(folder).rglob('mature.fa')]
    return {line[1:].split()[0]: line.split()[1] for text in texts for line in text.splitlines() if line.startswith('>')}


def official_outputs(quant, sequences=None, prefix=None):
    """The official routes' exports (adapters.EXPORTED) that agree with their route tables written so far
    (quant/<route>/mir_counts.tsv, names as UNITAS writes them, without the species prefix, or with it):
    export/mir_counts.tsv with the names stripped, mir_features.tsv with each name's miRBase accession (by the project's
    organism, or `prefix`), and each miRNA's reads on one read sequence as a placed, canonical isomiR."""
    quant = Path(quant)
    config = quant.parents[3] / 'config.yaml'
    prefix = prefix or (PREFIXES[yaml.safe_load(config.read_text())['organism']] if config.is_file() else 'hsa-')
    accessions = mature_accessions(quant.parents[4] if config.is_file() else quant.parent)
    def sequence(name):
        bare = name.split('-', 1)[1] if name[:4] in ('hsa-', 'mmu-') else name
        return (sequences or {}).get(bare) or ''.join('ACGT'[ord(c) % 4] for c in (bare * 3))[:22]
    for route in adapters.EXPORTED:
        table = quant / route / 'mir_counts.tsv'
        if not table.is_file():
            continue
        lines = [line.split('\t') for line in table.read_text().splitlines() if line]
        rows = [[row[0].strip()] + row[1:] for row in lines[1:]]
        names = list(dict.fromkeys(row[0] for row in rows))
        write(quant / adapters.OBJECTS[route], 'object')  # after the route's table, before its export, as a run writes them
        export = quant / route / 'export'
        write(export / 'mir_counts.tsv', '\t'.join(['mirna_id'] + lines[0][1:]) + '\n' + ''.join('\t'.join(row) + '\n' for row in rows))
        write(export / 'mir_features.tsv', 'mirna_id\tkind\tmirbase_accession\tcounted_in\n' + ''.join(
            '{}\tmature\t{}\tall\n'.format(n, accessions.get(n if n[:4] in PREFIXES.values() else prefix + n, '')) for n in names))
        write(export / 'isomir_counts_anno.tsv', 'isomir_id\tread\tmirna\tplacement\tiso_5p\tiso_3p\tiso_add3p\tiso_snv\n' + ''.join(
            '{0}|{1}\t{0}\t{1}\tplaced\t0\t0\t0\t0\n'.format(sequence(n), n) for n in names))
        write(export / 'isomir_counts.tsv', '\t'.join(['isomir_id'] + lines[0][1:]) + '\n' + ''.join(
            '{}|{}\t{}\n'.format(sequence(row[0]), row[0], '\t'.join(row[1:])) for row in rows))


def isomir_outputs(quant, sequences=None):
    """isomiR outputs that agree with the official routes' and miRge3's count tables written so far, as the routes
    write them (#454): the official routes' exports (official_outputs), each miRNA's reads on one read sequence,
    `sequences` ({name without the species prefix: sequence}) or one made from the name, all exact reads for miRge3."""
    def sequence(name):
        bare = name.strip().split('-', 1)[1] if name.strip()[:4] in ('hsa-', 'mmu-') else name.strip()
        return (sequences or {}).get(bare) or ''.join('ACGT'[ord(c) % 4] for c in (bare * 3))[:22]
    official_outputs(quant, sequences)
    mirge3 = quant.parent / 'benchmark/mirge3/miR.Counts.csv'
    if mirge3.is_file():
        lines = mirge3.read_text().splitlines()
        annotation = 'Sequence,annotFlag,exact miRNA,hairpin miRNA,mature tRNA,primary tRNA,snoRNA,rRNA,ncrna others,mRNA,isomiR miRNA'
        write(quant.parent / 'benchmark/mirge3/mapped.csv', annotation + ',' + lines[0].split(',', 1)[1] + '\n' + ''.join(
            '{},1,{},,,,,,,,,{}\n'.format(sequence(line.split(',')[0]), line.split(',')[0], line.split(',', 1)[1]) for line in lines[1:] if line))
        write(quant.parent / 'benchmark/mirge3/lib/human/annotation.Libs/human_merges_miRBase.csv', '')


def native_outputs(quant):
    # the official routes, as their objects count: UNITAS's feature IDs without the species prefix, a padded name
    write(quant / 'unitas/mir_counts.tsv', '\tS01\tS02\nmiR-192-5p\t45\t45\nmiR-194-5p \t25\t25\n')
    write(quant / 'biocore/mir_counts.tsv', '\tS01\tS02\nmmu-miR-192-5p\t45\t45\nmmu-miR-194-5p\t25\t0\n')
    official_outputs(quant, prefix='mmu-')
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,S01,S02\nmmu-miR-192-5p,45,45\nmmu-miR-194-5p/mmu-miR-204-5p,25,25\nmmu-miR-9999-5p,1,0\n')
    write(quant.parent / 'benchmark/tesmall/tesmall_counts.tsv', 'ftype\tfid\tS01\tS02\nhairpin\tmmu-mir-192\t3\t3\n'
          'miRNA\tmmu-miR-192-5p\t42\t44\nmiRNA\tmmu-miR-194-5p\t25\t0\nsense_TE\tL1:L1:LINE\t9\t9\n')
    # tiny-count: one row per locus (MIMAT0000224_1 is the second locus of miR-194-5p), fractional shares of multimappers
    write(quant.parent / 'benchmark/tinyrna/tinyrna_counts.tsv', 'Feature ID\tClassifier\tFeature Name\tS01\tS02\n'
          'MIMAT0000517\tmiRNA\tmmu-miR-192-5p\t40.0\t45.0\nMIMAT0000224\tmiRNA\tmmu-miR-194-5p\t12.5\t0.0\n'
          'MIMAT0000224_1\tmiRNA\tmmu-miR-194-5p\t12.5\t0.0\nMIMAT0000237\tmiRNA\tmmu-miR-204-5p\t0.0\t3.0\n')
    write(quant.parent / 'benchmark/smrnaseq/mirna.tsv', 'miRNA\tS02\tS01\nmmu-miR-192-5p\t44\t45\nmmu-miR-194-5p\t0\t25\nmmu-miR-9999-5p\t2\t0\n')
    # biocore_htseq: a read counts in full for every name it overlaps, so identical miR-194-5p and miR-204-5p reads count twice
    write(quant.parent / 'benchmark/biocore_htseq/htseq_counts.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\t45\nmmu-miR-194-5p\t25\t0\nmmu-miR-204-5p\t25\t0\n')
    # biocore_miraligner: a sequence annotated to two miRNAs is divided between them
    write(quant.parent / 'benchmark/biocore_miraligner/mirna.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\t44.5\nmmu-miR-194-5p\t12.5\t0\nmmu-miR-204-5p\t12.5\t0\n')
    write(quant.parent / 'benchmark/mirflowz/all_mirna_counts.tab',
          'ID\tS01\tS02\nmmu-miR-192-5p\t40\t40\nmmu-miR-192-5p|0|1|23M|23|CTGACCTATGAATTGACAGCCAA\t5\t5\nmmu-miR-194-2-5p\t25\t25\n'
          'mmu-miR-204-5p|0|0|22M|22|TTCCCTTTGTCATCCTATGCCT\tNA\t3\n')  # NA: no reads in that sample
    return write(quant.parent / 'mirflowz.gff3',
                 '19\t.\tmiRNA\t1\t30\t.\t+\t.\tID=MIMAT0000224_1;Alias=MIMAT0000224;Name=mmu-miR-194-2-5p;Derives_from=MI0000235\n')


def test_adapters_match_by_accession_whatever_the_method_names(tmp_path):
    gff = native_outputs(tmp_path / 'quant')
    rows = adapters.common_table(['unitas', 'biocore', 'mirge3', 'mirflowz', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner'],
                                 tmp_path / 'quant', NAME_TO_ID, 'mmu-', gff)
    got = {(m, s, n): (i, c) for m, s, n, i, c in rows}
    assert got[('unitas', 'S01', 'miR-194-5p')] == ('MIMAT0000224', 25)  # the exported object's feature, by its accession
    assert got[('biocore', 'S01', 'mmu-miR-194-5p')] == ('MIMAT0000224', 25) and ('biocore', 'S02', 'mmu-miR-194-5p') not in got
    assert got[('mirge3', 'S01', 'mmu-miR-194-5p/mmu-miR-204-5p')] == ('MIMAT0000224', 25)
    assert got[('mirge3', 'S01', 'mmu-miR-9999-5p')] == ('', 1)
    assert got[('mirflowz', 'S01', 'mmu-miR-192-5p')] == ('MIMAT0000517', 45)  # canonical and isomiR rows together
    assert got[('mirflowz', 'S01', 'mmu-miR-194-2-5p')] == ('MIMAT0000224', 25)
    assert got[('mirflowz', 'S02', 'mmu-miR-204-5p')] == ('MIMAT0000237', 3) and ('mirflowz', 'S01', 'mmu-miR-204-5p') not in got
    assert ('mirge3', 'S02', 'mmu-miR-9999-5p') not in got  # zero counts are dropped
    assert got[('tesmall', 'S01', 'mmu-miR-192-5p')] == ('MIMAT0000517', 42)  # mature miRNAs only, not hairpin or TE
    assert ('tesmall', 'S02', 'mmu-miR-194-5p') not in got and not any(n.startswith(('mmu-mir', 'L1')) for m, _, n in got if m == 'tesmall')
    assert got[('tinyrna', 'S01', 'mmu-miR-194-5p')] == ('MIMAT0000224', 25)  # loci summed by accession
    assert got[('tinyrna', 'S02', 'mmu-miR-192-5p')] == ('MIMAT0000517', 45) and got[('tinyrna', 'S02', 'mmu-miR-204-5p')] == ('MIMAT0000237', 3)
    assert ('tinyrna', 'S01', 'mmu-miR-204-5p') not in got
    assert got[('smrnaseq', 'S01', 'mmu-miR-192-5p')] == ('MIMAT0000517', 45)  # samples by column name, whatever their order
    assert got[('smrnaseq', 'S02', 'mmu-miR-9999-5p')] == ('', 2) and ('smrnaseq', 'S02', 'mmu-miR-194-5p') not in got
    assert got[('biocore_htseq', 'S01', 'mmu-miR-194-5p')] == ('MIMAT0000224', 25) and got[('biocore_htseq', 'S01', 'mmu-miR-204-5p')] == ('MIMAT0000237', 25)
    assert ('biocore_htseq', 'S02', 'mmu-miR-194-5p') not in got
    assert got[('biocore_miraligner', 'S02', 'mmu-miR-192-5p')] == ('MIMAT0000517', 44.5)
    assert got[('biocore_miraligner', 'S01', 'mmu-miR-204-5p')] == ('MIMAT0000237', 12.5)
    write(tmp_path / 'benchmark/smrnaseq/mirna.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\n')  # a truncated row
    with pytest.raises(ValueError, match='2 fields, expected 3'):
        adapters.smrnaseq(tmp_path / 'quant', NAME_TO_ID)
    write(tmp_path / 'benchmark/smrnaseq/mirna.tsv', 'miRNA\tS01\tS01\nmmu-miR-192-5p\t45\t44\n')
    with pytest.raises(ValueError, match='unique sample columns'):
        adapters.smrnaseq(tmp_path / 'quant', NAME_TO_ID)
    write(tmp_path / 'benchmark/biocore_htseq/htseq_counts.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\n')
    with pytest.raises(ValueError, match='htseq_counts.tsv:2: 2 fields, expected 3'):
        adapters.biocore_htseq(tmp_path / 'quant', NAME_TO_ID)
    write(tmp_path / 'benchmark/biocore_miraligner/mirna.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\n')
    with pytest.raises(ValueError, match='mirna.tsv:2: 2 fields, expected 3'):
        adapters.biocore_miraligner(tmp_path / 'quant', NAME_TO_ID)
    with pytest.raises(ValueError, match='no benchmark adapter'):
        adapters.common_table(['newtool'], tmp_path / 'quant', NAME_TO_ID, 'mmu-')


def test_count_metrics():
    truth = {('S01', 'A'): 10, ('S01', 'B'): 5}
    common = [('m', 'S01', 'a', 'A', 10), ('m', 'S01', 'b', 'B', 3), ('m', 'S01', 'c', 'C', 2), ('m', 'S01', 'x', '', 4)]
    result = metrics.count_metrics(common, truth)['m']
    assert result == {'recovered': round(13 / 15, 4), 'exact': 0.5, 'misassigned': 2, 'unplaced': 4}


def test_exact_allows_floating_point_noise_from_divided_reads(tmp_path):
    """One read divided over ten loci sums to 0.9999999999999999 with plain addition; still exact."""
    assert sum([0.1] * 10) != 1
    common = [('m', 'S01', 'a', 'A', sum([0.1] * 10)), ('m', 'S01', 'b', 'B', 2.5)]
    assert metrics.count_metrics(common, {('S01', 'A'): 1, ('S01', 'B'): 3})['m']['exact'] == 0.5
    rows = ['MIMAT0000001{}\tmiRNA\tmmu-miR-1a-3p\t0.1'.format('_{}'.format(i) if i else '') for i in range(10)]
    write(tmp_path / 'benchmark/tinyrna/tinyrna_counts.tsv', 'Feature ID\tClassifier\tFeature Name\tS01\n' + '\n'.join(rows) + '\n')
    assert adapters.tinyrna(tmp_path / 'quant', {}) == [('tinyrna', 'S01', 'mmu-miR-1a-3p', 'MIMAT0000001', 1.0)]  # fsum


def test_prepare_then_evaluate(tmp_path, ref):
    dataset = write(tmp_path / 'ds.yaml', yaml.safe_dump({
        'name': 'syn', 'kind': 'synthetic', 'organism': 'mus_musculus', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
        'adapter': 'TGGAATTCTCGGGTGCCAAGG', 'methods': ['unitas', 'mirge3', 'mirflowz'],
        'reference': {'name': 'mmu-test', 'dir': 'benchmark/references/mmu-test'},
        'synthetic': {'seed': 1, 'samples': 2, 'mirnas': {'mmu-miR-192-5p': 40, 'mmu-miR-194-5p': 25},
                      'isomirs': [{'mirna': 'mmu-miR-192-5p', 'change': '3p_add_A', 'count': 5}], 'random_reads': {'n': 2}}}))
    project = tmp_path / 'project'
    cmd = [sys.executable, str(BENCH / 'benchmark.py')]
    result = subprocess.run(cmd + ['prepare', '--dataset', str(dataset), '--project', str(project), '--ext-dir', str(tmp_path / 'ext')],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    config = yaml.safe_load((project / 'config.yaml').read_text())  # the workflow's own route; the others in the benchmark's (#598)
    assert config['quant']['method'] == 'unitas,biocore' and sorted(config['samples']) == ['S01', 'S02'] and 'db' not in config
    overlay = yaml.safe_load((project / 'benchmark/config.yaml').read_text())
    assert overlay == {'benchmark': {'routes': 'mirge3,mirflowz'}, 'db': {'mirflowz': {'custom': {
        'name': 'mmu-test', 'genome': str(ref / 'genome.fa.gz'), 'gtf': str(ref / 'genes.gtf.gz'), 'mirna_gff': str(ref / 'mirna.gff3')}}}}
    assert 'run `snakemake quant_all unitas_export biocore_export --notemp` in {}, then `snakemake -s {} -d {} benchmark_all`'.format(
        project, BENCH / 'benchmark.smk', project) in result.stdout
    assert (project / 'data/raw/fastq/syn/S02_R1.fastq.gz').is_file()
    assert (project / 'pep/sample_table.csv').read_text().splitlines()[1] == 'S01,syn/S01_R1.fastq.gz,0'

    gff = native_outputs(project / 'data/tmp/smallrna/quant')
    write_records(project / 'data/tmp/smallrna/quant', ['unitas'], dump=unitas_dump_dir(tmp_path / 'ext', 'mus_musculus'))
    unitas_dump(tmp_path / 'ext', 'mus_musculus', 'Mouse', MMU_HAIRPINS)
    for name in ('classes.png', 'class_lengths.png'):
        write(project / 'benchmark' / name, 'an earlier evaluation\'s plot')
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--mirflowz-gff', str(gff)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert (project / 'benchmark/class_states.tsv').is_file()  # #504; no baseline here, so no plot, and the earlier one is gone
    assert not [f.name for f in (project / 'benchmark').glob('*.png')] + [f.name for f in (project / 'benchmark').glob('.*.png')]
    report = (project / 'benchmark/report.md').read_text()
    assert '| recovered | 1.0 | 1.0 | 1.0 |' in report
    assert '| mmu-miR-192-5p | 45 | 45 | 45 | 45 |' in report
    assert 'mirge3: `mmu-miR-9999-5p`' in report
    assert (project / 'benchmark/common.tsv').read_text().startswith('method\tsample\tmature_name\tmature_id\tcount\n')


@pytest.mark.parametrize('method', ['tesmall', 'tinyrna', 'biocore_htseq'])
def test_tesmall_or_tinyrna_only_project_keeps_the_reduced_reference(tmp_path, ref, method):
    """TEsmall, tiny-count and biocore_htseq use the mirflowz reference, so a project whose benchmark runs any of them alone
    still gets the reduced reference, and the benchmark's dry run builds the TEsmall genome (shared by all three) from it."""
    for name in ('genome.fa.gz', 'genes.gtf.gz'):
        (ref / name).touch()  # the reduced reference's genome and annotation (reduce_reference.py)
    dataset = write(tmp_path / 'ds.yaml', yaml.safe_dump({
        'name': 'syn', 'kind': 'synthetic', 'organism': 'mus_musculus', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
        'adapter': 'TGGAATTCTCGGGTGCCAAGG', 'methods': ['unitas', method],
        'reference': {'name': 'mmu-test', 'dir': 'benchmark/references/mmu-test'},
        'synthetic': {'seed': 1, 'samples': 1, 'mirnas': {'mmu-miR-192-5p': 4}}}))
    project = tmp_path / 'project'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--project', str(project),
                             '--ext-dir', str(tmp_path / 'ext')], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    overlay = yaml.safe_load((project / 'benchmark/config.yaml').read_text())
    assert overlay['benchmark']['routes'] == method and overlay['db']['mirflowz']['custom']['genome'] == str(ref / 'genome.fa.gz')
    project_run(project, ['S01'])
    returncode, output = benchmark_dry_run(project)
    assert returncode == 0, output
    genome = output.split('rule tesmall_genome:', 1)[1].split('\nrule ', 1)[0]
    assert 'input: {}'.format(ref / 'genome.fa.gz') in genome and 'tesmall/custom-mmu-test/mus_musculus/genome/genome.fa' in genome
    if method in ('tinyrna', 'biocore_htseq'):
        gff = output.split('rule tinyrna_gff:', 1)[1].split('\nrule ', 1)[0]
        assert 'input: {}'.format(ref / 'mirna.gff3') in gff and 'tinyrna/custom-mmu-test/mus_musculus/gff-custom/mirna.v2.gff3' in gff
    if method == 'biocore_htseq':
        index = output.split('rule biocore_htseq_bowtie2_index:', 1)[1].split('\nrule ', 1)[0]
        assert 'tesmall/custom-mmu-test/mus_musculus/genome/genome.fa' in index
        assert 'biocore_htseq/custom-mmu-test/mus_musculus/genome/bowtie2/genome.1.bt2' in index


def test_prepare_refuses_an_existing_project_and_a_missing_reference(tmp_path, ref):
    dataset = write(tmp_path / 'ds.yaml', yaml.safe_dump({'name': 'syn', 'kind': 'synthetic', 'organism': 'mus_musculus',
                                                         'libprepkit': 'x', 'adapter': 'TGG', 'methods': ['unitas'],
                                                         'reference': {'name': 'n', 'dir': 'benchmark/references/missing'},
                                                         'synthetic': {'mirnas': {}}}))
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--ext-dir', str(tmp_path / 'ext')]
    result = subprocess.run(cmd + ['--project', str(tmp_path / 'p')], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'lacks mature.fa' in result.stderr
    (tmp_path / 'existing').mkdir()
    result = subprocess.run(cmd + ['--project', str(tmp_path / 'existing')], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'exists' in result.stderr


# Pools: a human miRBase subset and a composition table in the study's two formats.
HSA = ('>hsa-miR-1-3p MIMAT0000416 Homo sapiens miR-1-3p\nUGGAAUGUAAAGAAGUAUGUAU\n'
       '>hsa-miR-199a-3p MIMAT0000232 Homo sapiens miR-199a-3p\nACAGUAGUCUGCACAUUGGUUA\n'
       '>hsa-miR-199b-3p MIMAT0004563 Homo sapiens miR-199b-3p\nACAGUAGUCUGCACAUUGGUUA\n'
       '>hsa-miR-21-5p MIMAT0000076 Homo sapiens miR-21-5p\nUAGCUUAUCAGACUGAUGUUGA\n'
       '>hsa-miR-16-5p MIMAT0000069 Homo sapiens miR-16-5p\nUAGCAGCACGUAAAUAUUGGCG\n'
       '>hsa-miR-145-5p MIMAT0000437 Homo sapiens miR-145-5p\nGUCCAGUUUUCCCAGGAAUCCCU\n'
       '>mmu-miR-1a-3p MIMAT0000123 Mus musculus miR-1a-3p\nUGGAAUGUAAAGAAGUAUGUAU\n')
EQ = ('Sequence.ID\tSequence.type\tModification\tsequence\n'
      "MIR-1\tmiRNA\t5'-phosphorylation\tTGGAATGTAAAGAAGTATGTAT\n"            # exact
      "MIR-199A-3P\tmiRNA\t5'-phosphorylation\tACAGTAGTCTGCACATTGGTTA\n"      # exact, two paralog accessions
      "MIR-21\tmiRNA\t5'-phosphorylation\tTAGCTTATCAGACTGATGTTGAC\n"         # miR-21-5p + C: shifted
      "EBV-1\tmiRNA\t5'-phosphorylation\tTAACCTGATCAGCCCCGGAGTT\n"           # foreign
      "LONG-1\tother\t5'-phosphorylation\tACGTACGTACGTACGTACGTACGTACGTACG\n"  # 31 nt: excluded
      "MOD-1\tmiRNA\t5'-phosphorylation, 3'-biotin\tGGGGCCCCAAAATTTTGGGG\n")  # other modification: excluded
RATIO = ('ratio.seqID\tLength\tType\tsequence\tModification\tX.SAMPLE.A.\tX.SAMPLE.B.\n'
         "hsa-miR-1-3p\t22\tHuman miRNA\tTGGAATGTAAAGAAGTATGTAT\t5'-phosphorylation\t4x\t1x\n"
         "hsa-miR-199a-3p\t22\tHuman miRNA\tACAGTAGTCTGCACATTGGTTA\t5'-phosphorylation\t1x\t1x\n"
         "hsa-miR-21-5p\t22\tHuman miRNA\tTAGCTTATCAGACTGATGTTGA\t5'-phosphorylation\t1x\t8x\n")


def hsa_mature(tmp_path):
    return synthetic.read_mature(write(tmp_path / 'mature.fa', HSA), 'hsa-')


def test_pool_truth_groups(tmp_path):
    rows = {r[0]: r for r in pool.truth_groups(pool.read_composition(write(tmp_path / 'eq.csv', EQ)), hsa_mature(tmp_path))}
    assert {k: r[2] for k, r in rows.items()} == {'MIR-1': 'exact', 'MIR-199A-3P': 'exact', 'MIR-21': 'shifted',
                                                  'EBV-1': 'foreign', 'LONG-1': 'excluded', 'MOD-1': 'excluded'}
    assert rows['MIR-199A-3P'][3] == 'MIMAT0000232,MIMAT0004563' and rows['MIR-21'][3] == 'MIMAT0000076'
    ratio = pool.truth_groups(pool.read_composition(write(tmp_path / 'ratio.csv', RATIO)), hsa_mature(tmp_path))
    assert [(r[0], r[4], r[5]) for r in ratio] == [('hsa-miR-1-3p', '4', '1'), ('hsa-miR-199a-3p', '1', '1'), ('hsa-miR-21-5p', '1', '8')]
    assert pool.shifted('ATGGAATGTAAAGAAGTATG', 'TGGAATGTAAAGAAGTATGTAT')  # 5' end +1, 3' end -2 (older boundary)
    assert not pool.shifted('ATGGAATGTAAAGAAGTATC', 'TGGAATGTAAAGAAGTATGTAT')  # a mismatch in the overlap
    assert not pool.shifted('GGGGTGGAATGTAAAGAAGTATGTAT', 'TGGAATGTAAAGAAGTATGTAT')  # 4 nt more at the 5' end
    duplicated = EQ + "MIR-1-COPY\tmiRNA\t5'-phosphorylation\tTGGAATGTAAAGAAGTATGTAT\n"
    groups = [r[2] for r in pool.truth_groups(pool.read_composition(write(tmp_path / 'dup.csv', duplicated)), hsa_mature(tmp_path))]
    assert groups[0] == groups[-1] == 'excluded'  # a sequence repeated in the pool is not analysed


def test_oracle_counts_exact_matches_only(tmp_path):
    reads = ['TGGAATGTAAAGAAGTATGTAT'] * 3 + ['TGGAATGTAAAGAAGTATGTA', 'TGGAATGTAAAGAAGTATGTATA', 'ACAGTAGTCTGCACATTGGTTA']
    fastq = write(tmp_path / 'f.fastq', ''.join('@r{}\n{}\n+\n{}\n'.format(i, r, 'I' * len(r)) for i, r in enumerate(reads)))
    assert pool.oracle(fastq, ['TGGAATGTAAAGAAGTATGTAT', 'ACAGTAGTCTGCACATTGGTTA', 'TAACCTGATCAGCCCCGGAGTT']) == {
        'TGGAATGTAAAGAAGTATGTAT': 3, 'ACAGTAGTCTGCACATTGGTTA': 1, 'TAACCTGATCAGCCCCGGAGTT': 0}


def pool_entries(tmp_path, table):
    pool.write_pool(tmp_path / 'pool.tsv', pool.truth_groups(pool.read_composition(write(tmp_path / 'c.csv', table)), hsa_mature(tmp_path)))
    return pool.read_pool(tmp_path / 'pool.tsv')


def test_equimolar_metrics_against_the_oracle(tmp_path):
    entries = pool_entries(tmp_path, EQ)
    oracle = {'S1': {'TGGAATGTAAAGAAGTATGTAT': 100, 'ACAGTAGTCTGCACATTGGTTA': 10}}
    common = [('good', 'S1', 'miR-1-3p', 'MIMAT0000416', 100), ('good', 'S1', 'miR-199a-3p', 'MIMAT0000232', 6),
              ('good', 'S1', 'miR-199b-3p', 'MIMAT0004563', 4),  # paralog accessions of one pool sequence add up
              ('off', 'S1', 'miR-1-3p', 'MIMAT0000416', 2000), ('off', 'S1', 'miR-21-5p', 'MIMAT0000076', 50),
              ('off', 'S1', 'miR-155-5p', 'MIMAT0000646', 10),  # not in the pool: from a foreign sequence
              ('off', 'S1', 'miR-9999', '', 40)]  # a name without a miRBase accession: unplaced
    counts, reads = pool.method_counts(common, entries)
    assert counts[('good', 'S1', 'MIR-199A-3P')] == 10 and counts[('off', 'S1', 'MIR-21')] == 50
    assert reads[('off', 'S1')] == {'all': 2100, 'outside': 10, 'unplaced': 40}
    m = pool.equimolar_metrics(counts, reads, oracle, entries, ['good', 'off'], ['S1'])
    assert m['good']['median_log2_vs_oracle'] == 0 and m['good']['within_2fold'] == 1 and m['good']['outside'] == 0
    assert m['off']['beyond_10fold'] == 1 and m['off']['detected'] == 0.5
    assert m['off']['outside'] == round(10 / 2100, 4)  # among all reported reads: the shifted entry's and unplaced ones too
    assert m['off']['unplaced'] == round(40 / 2100, 4) and m['good']['unplaced'] == 0
    assert m['oracle']['detected'] == 1 and 'within_2fold' not in m['oracle']
    assert not any('.cpm_' in k for k in m['good'])   # strata only when asked for


def test_pool_metrics_per_abundance_stratum(tmp_path):
    """#519: a pool sequence's stratum is the oracle's mean reads per million over the runs (per million of its reads on
    pool sequences), the same for every method."""
    entries = pool_entries(tmp_path, EQ)
    oracle = {'S1': {'TGGAATGTAAAGAAGTATGTAT': 100, 'ACAGTAGTCTGCACATTGGTTA': 10, 'TAGCTTATCAGACTGATGTTGAC': 10 ** 7 - 110}}
    strata = pool.abundance_strata(oracle, pool.scored(entries), ['S1'])
    assert strata == {'MIR-1': 'cpm_10-100', 'MIR-199A-3P': 'cpm_1-10'}
    unseen = dict(oracle['S1'], ACAGTAGTCTGCACATTGGTTA=0)   # a sequence the oracle never sees has no stratum (review)
    assert pool.abundance_strata({'S1': unseen}, pool.scored(entries), ['S1']) == {'MIR-1': 'cpm_10-100'}
    common = [('good', 'S1', 'miR-1-3p', 'MIMAT0000416', 100), ('good', 'S1', 'miR-199a-3p', 'MIMAT0000232', 10),
              ('off', 'S1', 'miR-1-3p', 'MIMAT0000416', 2000), ('off', 'S1', 'miR-199a-3p', 'MIMAT0000232', 10)]
    counts, reads = pool.method_counts(common, entries)
    m = pool.equimolar_metrics(counts, reads, oracle, entries, ['good', 'off'], ['S1'], strata=strata)
    assert m['good']['within_2fold.cpm_10-100'] == m['good']['within_2fold.cpm_1-10'] == 1
    assert m['off']['within_2fold.cpm_10-100'] == 0 and m['off']['within_2fold.cpm_1-10'] == 1   # off only on the abundant one
    assert math.isnan(m['off']['within_2fold.cpm_100+']) and m['off']['sequences.cpm_10-100'] == 1 and m['off']['sequences.cpm_0-1'] == 0
    # a run without oracle reads on a stratum's sequences does not score it: the mean is over the runs that do
    oracle['S2'] = {'TGGAATGTAAAGAAGTATGTAT': 100, 'ACAGTAGTCTGCACATTGGTTA': 0, 'TAGCTTATCAGACTGATGTTGAC': 10 ** 7 - 100}
    common += [('good', 'S2', 'miR-1-3p', 'MIMAT0000416', 100)]
    counts, reads = pool.method_counts(common, entries)
    m = pool.equimolar_metrics(counts, reads, oracle, entries, ['good'], ['S1', 'S2'], strata=strata)
    assert m['good']['within_2fold.cpm_1-10'] == 1 and m['good']['within_2fold.cpm_10-100'] == 1


def test_abundance_strata_use_the_depth_steps_edges():
    import abundance
    import depth
    assert abundance.EDGES == depth.STRATA
    assert [abundance.stratum(v) for v in (0, 0.99, 1, 9.9, 10, 99.9, 100, 1e6)] == [
        'cpm_0-1', 'cpm_0-1', 'cpm_1-10', 'cpm_1-10', 'cpm_10-100', 'cpm_10-100', 'cpm_100+', 'cpm_100+']
    assert abundance.keys(['x'], 'n')[:2] == ['x.cpm_0-1', 'x.cpm_1-10'] and abundance.keys(['x'], 'n')[-1] == 'n.cpm_100+'
    assert abundance.is_key('x.cpm_1-10') and not abundance.is_key('x.mirgenedb') and not abundance.is_key('x')


def test_exact_entry_sharing_its_mirna_with_a_shifted_one_is_not_scored(tmp_path):
    """miR-1-3p one base shorter is a shifted entry with the exact entry's accession: a method's miR-1-3p count holds
    the reads of both sequences, the oracle of the exact entry one, so the exact entry is left out."""
    entries = pool_entries(tmp_path, EQ + "MIR-1-2\tmiRNA\t5'-phosphorylation\tTGGAATGTAAAGAAGTATGTA\n")
    assert {e['pool_id']: e['group'] for e in entries}['MIR-1-2'] == 'shifted'
    assert pool.shared(entries) == {'MIR-1': ['MIR-1-2'], 'MIR-1-2': ['MIR-1']}
    assert [e['pool_id'] for e in pool.scored(entries)] == ['MIR-199A-3P']
    oracle = {'S1': {'TGGAATGTAAAGAAGTATGTAT': 100, 'TGGAATGTAAAGAAGTATGTA': 100, 'ACAGTAGTCTGCACATTGGTTA': 10}}
    common = [('m', 'S1', 'miR-1-3p', 'MIMAT0000416', 200), ('m', 'S1', 'miR-199a-3p', 'MIMAT0000232', 10)]
    m = pool.equimolar_metrics(*pool.method_counts(common, entries), oracle, entries, ['m'], ['S1'])
    assert m['m']['median_log2_vs_oracle'] == 0 and m['m']['within_2fold'] == 1  # not 200 against 100 for MIR-1
    counts, _ = pool.method_counts(common, entries)
    kinds = pool.shift_kinds(entries, dict(hsa_mature(tmp_path).values()))
    rows = {r[1]: r for r in pool.per_sequence(counts, oracle, entries, ['m'], ['S1'], kinds)}  # per_sequence.tsv
    assert rows['MIR-1'] == ['S1', 'MIR-1', 'exact', '', 'MIR-1-2', 100, 'NA']
    assert rows['MIR-1-2'] == ['S1', 'MIR-1-2', 'shifted', '3p_shorter', 'MIR-1', 100, 'NA']
    assert rows['MIR-199A-3P'] == ['S1', 'MIR-199A-3P', 'exact', '', '', 10, '10']
    assert [e['pool_id'] for e in pool.scored(entries, 'shifted')] == ['MIR-21']  # MIR-1-2 shares miR-1-3p


SHIFTS = ("MIR-16-MOVED\tmiRNA\t5'-phosphorylation\tAGCAGCACGTAAATATTGGCG\n"     # miR-16-5p without its first base
          "MIR-145-SHORT\tmiRNA\t5'-phosphorylation\tGTCCAGTTTTCCCAGGAATCC\n")  # miR-145-5p 2 nt shorter at the 3' end


def test_shifted_entries_are_scored_by_kind_of_shift(tmp_path):
    """isomiRs of known amount: a method should count them on their miRNA; the kind of shift says whether the seed
    (5' end) is kept."""
    assert pool.shift('AGCAGCACGTAAATATTGGCG', 'TAGCAGCACGTAAATATTGGCG') == (1, 0)
    assert pool.shift('TAGCTTATCAGACTGATGTTGAC', 'TAGCTTATCAGACTGATGTTGA') == (0, 1)
    entries = pool_entries(tmp_path, EQ + SHIFTS)
    kinds = pool.shift_kinds(entries, dict(hsa_mature(tmp_path).values()))
    assert kinds == {'MIR-21': '3p_longer', 'MIR-16-MOVED': '5p_moved', 'MIR-145-SHORT': '3p_shorter'}
    two = [{'pool_id': 'X', 'group': 'shifted', 'sequence': 'ACGTACGTACGTACGTAC', 'mature_ids': ['A', 'B']}]
    assert pool.shift_kinds(two, {'A': 'ACGTACGTACGTACGTACT', 'B': 'GACGTACGTACGTACGTAC'}) == {'X': 'mixed'}
    oracle = {'S1': {'TAGCTTATCAGACTGATGTTGAC': 100, 'AGCAGCACGTAAATATTGGCG': 100, 'GTCCAGTTTTCCCAGGAATCC': 100}}
    common = [('m', 'S1', 'miR-21-5p', 'MIMAT0000076', 100), ('m', 'S1', 'miR-145-5p', 'MIMAT0000437', 40),
              ('m', 'S1', 'miR-16-2-5p', '', 100)]  # the moved 5' end counted on a name without an accession
    counts, _ = pool.method_counts(common, entries)
    shifted = pool.scored(entries, 'shifted')
    m = pool.agreement(counts, oracle, shifted, ['m'], ['S1'])
    assert m['oracle'] == {'detected': 1} and m['m']['detected'] == round(2 / 3, 4) and m['m']['within_2fold'] == round(1 / 3, 4)
    moved = pool.agreement(counts, oracle, [e for e in shifted if kinds[e['pool_id']] == '5p_moved'], ['m'], ['S1'])
    assert moved['m']['detected'] == 0 and moved['m']['beyond_10fold'] == 1


def test_ratiometric_metrics_against_the_design(tmp_path):
    entries = pool_entries(tmp_path, RATIO)
    design = {'A': (4000, 1000, 1000), 'B': (1000, 1000, 8000)}
    groups = {'A1': 'A', 'A2': 'A', 'B1': 'B'}
    seqs = [e['sequence'] for e in entries]
    oracle = {s: dict(zip(seqs, design[g])) for s, g in groups.items()}
    ids = [e['pool_id'] for e in entries]
    counts = {('flat', s, i): 100 for s in groups for i in ids}
    counts.update({('exact', s, i): v for s, g in groups.items() for i, v in zip(ids, design[g])})
    m, observed = pool.ratiometric_metrics(counts, oracle, entries, ['exact', 'flat'], list(groups.items()), pseudo=0)
    assert m['oracle'] == m['exact'] and m['exact']['median_abs_error'] == 0 and m['exact']['called'] == 1
    assert m['exact']['false_calls'] == 0 and m['flat']['called'] == 0
    assert observed['exact']['hsa-miR-21-5p'] < -2 and 'shifted_called' not in m['exact']  # no shifted entries
    strata = pool.abundance_strata(oracle, entries, list(groups))   # #519: every sequence at 100+ per million here
    assert set(strata.values()) == {'cpm_100+'}
    by = pool.ratiometric_metrics(counts, oracle, entries, ['exact', 'flat'], list(groups.items()), pseudo=0, strata=strata)[0]
    assert by['flat']['median_abs_error.cpm_100+'] == m['flat']['median_abs_error'] and by['oracle']['sequences.cpm_100+'] == 3
    assert math.isnan(by['flat']['median_abs_error.cpm_0-1']) and by['flat']['sequences.cpm_0-1'] == 0

    # A shifted entry (miR-16-5p without its first base, 1:4) is scaled and centred as the exact ones: the exact
    # group's results do not change.
    shifted = pool_entries(tmp_path, RATIO + "MIR-16-MOVED\t21\tHuman miRNA\tAGCAGCACGTAAATATTGGCG\t5'-phosphorylation\t1x\t4x\n")
    for s, g in groups.items():
        oracle[s]['AGCAGCACGTAAATATTGGCG'] = counts[('exact', s, 'MIR-16-MOVED')] = {'A': 250, 'B': 1000}[g]
        counts[('flat', s, 'MIR-16-MOVED')] = 100
    with_shifted, observed = pool.ratiometric_metrics(counts, oracle, shifted, ['exact', 'flat'], list(groups.items()), pseudo=0)
    assert {k: str(v) for k, v in with_shifted['flat'].items() if not k.startswith('shifted_')} == {k: str(v) for k, v in m['flat'].items()}
    assert with_shifted['exact']['shifted_median_abs_error'] == 0 and with_shifted['exact']['shifted_called'] == 1
    assert with_shifted['flat']['shifted_called'] == 0 and observed['exact']['MIR-16-MOVED'] == -2


def test_fill_checks_and_places_files(tmp_path):
    source = tmp_path / 'source'
    data = {'SRR1.fastq.gz': b'reads', 'eq.csv': EQ.encode(), 'mature.fa': HSA.encode()}
    for name, body in data.items():
        write(source / name, '').write_bytes(body)
    import hashlib
    spec = {'name': 'p', 'kind': 'pool', 'data': 'benchmark/smallrna/p',
            'composition': {'file': 'eq.csv', 'url': (source / 'eq.csv').as_uri(), 'sha256': hashlib.sha256(data['eq.csv']).hexdigest()},
            'mirbase': {'release': '23.1', 'url': (source / 'mature.fa').as_uri(), 'sha256': hashlib.sha256(data['mature.fa']).hexdigest()},
            'runs': [{'run': 'SRR1', 'url': (source / 'SRR1.fastq.gz').as_uri(), 'md5': hashlib.md5(b'reads').hexdigest()}]}
    ext = tmp_path / 'ext'
    assert fill.fill(spec, ext, log=lambda _: None) == 3
    out = ext / 'benchmark/smallrna/p'
    assert (out / 'fastq/SRR1.fastq.gz').read_bytes() == b'reads' and (out / 'mirbase/23.1/mature.fa').read_text() == HSA
    assert fill.fill(spec, ext, log=lambda _: None) == 0  # in place: skipped
    spec['runs'].append({'run': 'SRR2', 'url': (source / 'SRR1.fastq.gz').as_uri(), 'md5': '0' * 32})
    with pytest.raises(ValueError, match='does not match'):
        fill.fill(spec, ext, log=lambda _: None)
    assert sorted(p.name for p in (out / 'fastq').iterdir()) == ['SRR1.fastq.gz']  # no partial or failed file left


def test_concurrent_downloads_of_one_file_keep_their_own_temporary_files(tmp_path, monkeypatch):
    """A second download of the same file starts while the first is still writing (fills of two declarations sharing a
    data folder): one fails its checksum, one succeeds; the first then completes. Only verified bytes end up in place."""
    import hashlib
    import io
    import urllib.request
    good = b'reads' * 1000
    path = tmp_path / 'fastq/SRR1.fastq.gz'
    opened = urllib.request.urlopen
    log = lambda _: None

    class Interleaved(io.BytesIO):
        first = True

        def read(self, size=-1):
            if Interleaved.first:
                Interleaved.first = False
                with pytest.raises(ValueError, match='does not match'):
                    fill.download('https://x/good', 'md5', '0' * 32, path, log)
                fill.download('https://x/good', 'md5', hashlib.md5(good).hexdigest(), path, log)
            return super().read(size)

    def urlopen(request, timeout):
        assert request.get_header('User-agent') == fill.USER_AGENT  # a client name of its own: GtRNAdb refuses Python's default
        url = request.full_url
        return Interleaved(good) if url == 'https://x/first' else io.BytesIO(good) if url == 'https://x/good' else opened(request, timeout=timeout)
    monkeypatch.setattr(fill.urllib.request, 'urlopen', urlopen)
    fill.download('https://x/first', 'md5', hashlib.md5(good).hexdigest(), path, log)
    assert path.read_bytes() == good and [p.name for p in path.parent.iterdir()] == ['SRR1.fastq.gz']


def test_a_download_the_server_cuts_is_resumed_from_where_it_stopped(tmp_path, monkeypatch):
    """A server that closes a long transfer early gives fewer bytes than it announced, which reads like the end of the
    file. The rest is asked for with a Range request on a new connection; the file in place is complete and checked.
    A server that keeps cutting ends the download after fill.CONNECTIONS connections, with nothing left behind."""
    import hashlib
    import io
    good = bytes(range(256)) * 40
    path = tmp_path / 'fastq/SRR1.fastq.gz'
    asked, messages, waits = [], [], []

    class Response(io.BytesIO):
        def __init__(self, data, start, announced):
            super().__init__(data)
            self.status = 206 if start else 200
            self.headers = {'Content-Length': str(announced)}

    def urlopen(request, timeout):
        assert request.get_header('User-agent') == fill.USER_AGENT  # on the first request and the resumed ones (#412)
        start = int(request.get_header('Range')[len('bytes='):-1]) if request.get_header('Range') else 0
        asked.append(start)
        return Response(good[start:start + cut], start, len(good) - start)  # at most `cut` bytes, then the connection closes
    monkeypatch.setattr(fill.urllib.request, 'urlopen', urlopen)
    monkeypatch.setattr(fill.time, 'sleep', waits.append)
    cut = 4000
    fill.download('https://example.org/SRR1.fastq.gz', 'md5', hashlib.md5(good).hexdigest(), path, messages.append)
    assert path.read_bytes() == good and asked == [0, 4000, 8000] and waits == [30, 60]
    assert 'cut at 4000 of 10240 bytes; resuming' in messages[0] and messages[-1].endswith('md5 checked')
    path.unlink()
    cut, asked[:] = 100, []
    with pytest.raises(ValueError, match='incomplete after 20 connections \\(2000 of 10240 bytes\\)'):
        fill.download('https://example.org/SRR1.fastq.gz', 'md5', hashlib.md5(good).hexdigest(), path, messages.append)
    assert len(asked) == fill.CONNECTIONS and list(path.parent.iterdir()) == []

    class Full:  # a local write error is not a cut transfer: one connection, and the error ends the download
        def write(self, block):
            raise OSError(28, 'No space left on device')
    cut, asked[:] = 4000, []
    with pytest.raises(OSError, match='No space left'):
        fill.transfer('https://example.org/SRR1.fastq.gz', Full(), hashlib.md5(), messages.append)
    assert asked == [0]


def test_runs_filled_from_sra_are_checked_by_their_reads_not_their_file(tmp_path, monkeypatch):
    """fill --source sra: a run that declares its SRA file is downloaded in parts (range requests, a short part asked
    for again), checked against the file's md5, converted by the fasterq-dump command and written gzipped with a record
    of its source. The reads are checked by their number and by the MD5 over the sequence and quality lines, which
    does not depend on read names, block boundaries or compression. A run without `sra`, a wrong number of reads and a
    wrong content MD5 leave nothing behind."""
    import gzip
    import hashlib
    import json
    import stat
    reads = [('ACGT' * 5 + 'ACGT'[:i % 4 + 1], 'I' * (20 + i % 4 + 1)) for i in range(300)]
    fastq = ''.join('@SRR1.{0} {0} length={1}\n{2}\n+SRR1.{0} {0} length={1}\n{3}\n'.format(i + 1, len(s), s, q) for i, (s, q) in enumerate(reads)).encode()
    digest = hashlib.md5(''.join('{}\n{}\n'.format(s, q) for s, q in reads).encode()).hexdigest()
    for size in (1, 7, 4096, len(fastq)):  # blocks cut anywhere
        assert fill.content(fastq[i:i + size] for i in range(0, len(fastq), size)) == (300, digest)
    assert fill.content([fastq[:-1]]) == (300, digest)  # no newline after the last line
    with pytest.raises(ValueError, match='incomplete record after read 299'):
        fill.content([fastq[:-40]])
    with pytest.raises(ValueError, match='not FASTQ'):
        fill.content([b'>seq\nACGT\n>seq2\nACGT\n'])
    with pytest.raises(ValueError, match='one quality per base'):
        fill.content([b'@r\nACGT\n+\nIII\n'])

    sra = bytes(range(256)) * 100  # the "SRA file"; the fake fasterq-dump ignores it and prints the FASTQ
    (tmp_path / 'reads.fastq').write_bytes(fastq)
    dump = tmp_path / 'fasterq-dump'
    dump.write_text('#!/bin/sh\nif [ "$1" = --version ]; then echo; echo "fasterq-dump : 9.9.9"; exit 0; fi\n'
                    '[ -s "$1" ] || exit 3\ncat ' + str(tmp_path / 'reads.fastq') + '\n')
    dump.chmod(dump.stat().st_mode | stat.S_IXUSR)
    asked = []

    class Response(io.BytesIO):
        status = 206

    def urlopen(request, timeout):
        start, end = (int(v) for v in request.headers['Range'][len('bytes='):].split('-'))
        asked.append((request.full_url, start, end))
        short = start == 10000 and asked.count((request.full_url, start, end)) == 1
        return Response(sra[start:end + 1 - (5 if short else 0)])
    monkeypatch.setattr(fill.urllib.request, 'urlopen', urlopen)
    monkeypatch.setattr(fill.time, 'sleep', lambda seconds: None)
    monkeypatch.setattr(fill, 'PART', 10000)
    run = {'run': 'SRR1', 'reads': 300, 'md5': 'x', 'url': 'https://example.org/ena/SRR1.fastq.gz',
           'sra': {'md5': hashlib.md5(sra).hexdigest(), 'bytes': len(sra)}, 'content_md5': digest}
    spec = {'name': 'set', 'kind': 'biological', 'data': 'benchmark/set',
            'mirbase': {'release': '23.1', 'url': 'https://example.org/mature.fa', 'sha256': 'x'},
            'samples': [{'sample': 'A', 'group': 'g', 'runs': [run]}]}
    folder = tmp_path / 'ext/benchmark/set'
    (folder / 'mirbase/23.1').mkdir(parents=True)
    (folder / 'mirbase/23.1/mature.fa').write_text('>x\nACGT\n')
    messages = []
    monkeypatch.chdir(tmp_path)  # a relative EXT_DIR: the command, run in the temporary folder, still finds the file
    (tmp_path / 'link').symlink_to(tmp_path / 'ext')  # and a store reached through a link is named by the link
    dump.write_text(dump.read_text().replace('[ -s "$1" ] || exit 3', 'case "$1" in */link/*) ;; *) exit 4;; esac\n[ -s "$1" ] || exit 3'))
    assert fill.fill(spec, Path('link'), log=messages.append, source='sra', connections=3, fasterq_dump=str(dump)) == 1
    target = folder / 'fastq/SRR1.fastq.gz'
    assert sorted(p.name for p in target.parent.iterdir()) == ['SRR1.fastq.gz', 'SRR1.sra.json']
    assert fill.file_content(target) == (300, digest) and gzip.open(target, 'rt').read().split('\n')[2] == '+'
    record = json.loads((target.parent / 'SRR1.sra.json').read_text())
    assert record['source'] == fill.SRA_URL.format(run='SRR1') and record['sra_md5'] == run['sra']['md5']
    assert (record['reads'], record['content_md5'], record['fasterq_dump']) == (300, digest, '9.9.9')
    assert sorted(set(asked)) == [(fill.SRA_URL.format(run='SRR1'), start, min(start + 9999, len(sra) - 1)) for start in range(0, len(sra), 10000)]
    assert asked.count((fill.SRA_URL.format(run='SRR1'), 10000, 19999)) == 2  # the short part, asked for again
    assert fill.fill(spec, tmp_path / 'link', log=messages.append, source='sra', fasterq_dump=str(dump)) == 0  # in place

    for change, message in (({'reads': 299}, '300 reads from SRA, 299 declared'), ({'content_md5': '0' * 32}, 'content md5'),
                            ({'sra': {'md5': '0' * 32, 'bytes': len(sra)}}, 'md5 .* does not match the declared'), ({'sra': None}, 'declares `reads` and `sra')):
        target.unlink(missing_ok=True)
        (target.parent / 'SRR1.sra.json').unlink(missing_ok=True)
        spec['samples'][0]['runs'] = [dict(run, **change)]
        with pytest.raises(ValueError, match=message):
            fill.fill(spec, tmp_path / 'link', log=messages.append, source='sra', fasterq_dump=str(dump))
        assert list(target.parent.iterdir()) == []


def test_filtered_fastq_follows_the_project_filter_route(tmp_path):
    """The oracle reads the route's filtered reads: the trimming route's (cutadapt by default), or the spike-in
    prefilter's when the project lists spike-in sets, also when the trimming route's remain (quant_all --notemp)."""
    import benchmark
    filtered = tmp_path / 'data/tmp/smallrna/filter'
    config = write(tmp_path / 'config.yaml', yaml.safe_dump({'filter': {'spikein': {'ref': None}}}))
    with pytest.raises(SystemExit, match='quant_all --notemp'):
        benchmark.filtered_fastq(tmp_path, 'S1')
    write(filtered / 'cutadapt/S1_R1.fastq', '')
    assert benchmark.filtered_fastq(tmp_path, 'S1') == filtered / 'cutadapt/S1_R1.fastq'
    write(filtered / 'fastp/S1_R1.fastq', '')
    with pytest.raises(SystemExit, match='more than one trimming route'):
        benchmark.filtered_fastq(tmp_path, 'S1')
    (filtered / 'fastp/S1_R1.fastq').unlink()
    write(filtered / 'spikein/bowtie/S1_R1.fastq', '')  # left by an earlier run with spike-ins
    assert benchmark.filtered_fastq(tmp_path, 'S1') == filtered / 'cutadapt/S1_R1.fastq'
    config.write_text(yaml.safe_dump({'filter': {'spikein': {'ref': 'ercc', 'quantifier': 'bowtie'}}}))
    assert benchmark.filtered_fastq(tmp_path, 'S1') == filtered / 'spikein/bowtie/S1_R1.fastq'
    config.write_text(yaml.safe_dump({'filter': {'spikein': {'ref': 'ercc', 'quantifier': 'native'}}}))
    assert benchmark.filtered_fastq(tmp_path, 'S1') == filtered / 'cutadapt/S1_R1.fastq'  # UNITAS and miRge3 read these
    (filtered / 'spikein/bowtie/S1_R1.fastq').unlink()  # native with UNITAS and miRge3 only: no prefilter runs
    assert benchmark.filtered_fastq(tmp_path, 'S1') == filtered / 'cutadapt/S1_R1.fastq'
    config.write_text(yaml.safe_dump({'filter': {'spikein': {'ref': 'ercc', 'quantifier': 'bowtie'}}}))
    with pytest.raises(SystemExit, match='quant_all --notemp'):
        benchmark.filtered_fastq(tmp_path, 'S1')
    config.write_text(yaml.safe_dump({'filter': {'spikein': {'ref': 'ercc'}}}))  # not the workflow's default (#659)
    with pytest.raises(SystemExit, match='neither config.yaml'):
        benchmark.filtered_fastq(tmp_path, 'S1')


def fastq(seqs):
    return ''.join('@r{}\n{}\n+\n{}\n'.format(i, s, 'I' * len(s)) for i, s in enumerate(seqs))


def project_run(project, samples, min_length=16):
    """The files of a project's own run that the benchmark workflow reads (#598): the cutadapt route's reads and its
    filter pass's report, with the final minimum length."""
    for sample in samples:
        write(project / 'data/tmp/smallrna/filter/cutadapt/{}_R1.fastq'.format(sample), '')
        write(project / 'data/tmp/smallrna/filter/cutadapt_stages/{}.filter.json'.format(sample),
              json.dumps({'command_line_arguments': ['-m', str(min_length), '--max-n', '5']}))


def benchmark_dry_run(project, flags=(), target='benchmark_all'):
    """The benchmark workflow's dry run in a project (benchmark.smk, #598): (return code, output)."""
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(project), XDG_CACHE_HOME=str(project / '.cache'))
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-s', str(BENCH / 'benchmark.smk'), '-n', '--cores', '1',
                             *flags, target], cwd=project, env=env, capture_output=True, text=True, timeout=180)
    return result.returncode, result.stdout + result.stderr


def write_stages(project, sample, adapter, filtered, final, cuts=(0, 0)):
    """The cutadapt route's reads after each pass and the filter pass's report (quant_all --notemp)."""
    stages = project / 'data/tmp/smallrna/filter'
    write(stages / 'cutadapt_trimmed/{}_R1.fastq'.format(sample), fastq(adapter))
    write(stages / 'cutadapt_filtered/{}_R1.fastq'.format(sample), fastq(filtered))
    write(stages / 'cutadapt/{}_R1.fastq'.format(sample), fastq(final))
    args = ['-j', '4'] + (['-u', str(cuts[0]), '-u', str(-cuts[1])] if any(cuts) else []) + ['--action=none', '-m', '15']
    write(stages / 'cutadapt_stages/{}.filter.json'.format(sample), json.dumps({'command_line_arguments': args}))


def test_end_cuts_from_the_filter_pass_report(tmp_path):
    """The reads after the adapter pass still carry the kit's random ends; the next pass's report says how many bases
    it cuts (cutadapt -u, fastp -f/-t)."""
    import benchmark
    stages = tmp_path / 'data/tmp/smallrna/filter'
    write(stages / 'cutadapt_stages/S1.filter.json', json.dumps({'command_line_arguments': ['-j', '4', '-u', '4', '-u', '-4', '-m', '15']}))
    assert benchmark.end_cuts(tmp_path, 'cutadapt', 'S1') == (4, 4)
    write(stages / 'cutadapt_stages/S1.filter.json', json.dumps({'command_line_arguments': ['--cut=3', '-m', '15']}))
    assert benchmark.end_cuts(tmp_path, 'cutadapt', 'S1') == (3, 0)
    write(stages / 'fastp_stages/S1.filter.json', json.dumps({'command': 'fastp -i a -o b -f 4 -t 4 -l 16 -u 40 -A'}))
    assert benchmark.end_cuts(tmp_path, 'fastp', 'S1') == (4, 4)
    write(stages / 'fastp_stages/S1.filter.json', json.dumps({'command': 'fastp -i a -o b --trim_front1=2 -l 16 -A'}))
    assert benchmark.end_cuts(tmp_path, 'fastp', 'S1') == (2, 0)
    with pytest.raises(SystemExit, match='quant_all --notemp'):
        benchmark.end_cuts(tmp_path, 'cutadapt', 'S2')


def test_filter_stages_and_what_each_pass_removes(tmp_path):
    """Pool sequences counted after each pass of the route: the adapter pass's reads with the random ends cut, and
    the reads after each later pass, the last being the oracle's."""
    import benchmark
    write(tmp_path / 'config.yaml', yaml.safe_dump({'filter': {'spikein': {'ref': None}}}))
    entries = pool_entries(tmp_path, EQ)
    mir1, mir21, ebv = 'TGGAATGTAAAGAAGTATGTAT', 'TAGCTTATCAGACTGATGTTGAC', 'TAACCTGATCAGCCCCGGAGTT'
    ends = lambda s: 'ACGT' + s + 'TTGA'  # NEXTflex-like random ends, cut by the filter pass
    adapter = [ends(mir1)] * 40 + [ends(mir21)] * 30 + [ends(ebv)] * 10 + ['ACGTTT']
    write_stages(tmp_path, 'S1', adapter, [mir1] * 40 + [mir21] * 20 + [ebv] * 10, [mir1] * 40 + [mir21] * 20 + [ebv] * 5, cuts=(4, 4))
    stages = benchmark.filter_stages(tmp_path, 'S1')
    assert [(st, path.parent.name, cuts) for st, path, cuts in stages] == [
        ('adapter', 'cutadapt_trimmed', (4, 4)), ('filter', 'cutadapt_filtered', (0, 0)), ('artefacts', 'cutadapt', (0, 0))]
    sequences = [e['sequence'] for e in entries if e['group'] != 'excluded']
    counts = {'S1': {st: pool.oracle(path, sequences, *cuts) for st, path, cuts in stages}}
    assert counts['S1']['adapter'][mir1] == 40 and counts['S1']['adapter'][mir21] == 30
    groups, lossy = pool.filter_losses(counts, entries, ['adapter', 'filter', 'artefacts'])
    assert groups['exact'] == {'sequences': 2, 'adapter': 40, 'filter': 40, 'artefacts': 40}
    assert groups['shifted'] == {'sequences': 1, 'adapter': 30, 'filter': 20, 'artefacts': 20}
    assert groups['foreign'] == {'sequences': 1, 'adapter': 10, 'filter': 10, 'artefacts': 5}
    assert [(e['pool_id'], worst) for e, _, worst in lossy] == [('MIR-21', 'filter')]  # EBV-1: fewer than 20 reads

    # With Bowtie spike-ins the prefilter's reads come last; the fastp route has two passes; skip filters nothing.
    write(tmp_path / 'config.yaml', yaml.safe_dump({'filter': {'spikein': {'ref': 'ercc', 'quantifier': 'bowtie'}}}))
    write(tmp_path / 'data/tmp/smallrna/filter/spikein/bowtie/S1_R1.fastq', fastq([mir1]))
    assert [st for st, _, _ in benchmark.filter_stages(tmp_path, 'S1')] == ['adapter', 'filter', 'artefacts', 'spikein']
    write(tmp_path / 'config.yaml', yaml.safe_dump({'filter': {'spikein': {'ref': None}}}))
    filtered = tmp_path / 'data/tmp/smallrna/filter'
    for folder in ('cutadapt_trimmed', 'cutadapt_filtered', 'cutadapt'):
        (filtered / folder / 'S1_R1.fastq').unlink()
    write(filtered / 'fastp/S1_R1.fastq', '')
    with pytest.raises(SystemExit, match='reads of the filter passes missing.*fastp_trimmed'):
        benchmark.filter_stages(tmp_path, 'S1')
    write(filtered / 'fastp_trimmed/S1_R1.fastq', '')
    write(filtered / 'fastp_stages/S1.filter.json', json.dumps({'command': 'fastp -f 4 -t 4 -A'}))
    assert [(st, cuts) for st, _, cuts in benchmark.filter_stages(tmp_path, 'S1')] == [('adapter', (4, 4)), ('filter', (0, 0))]
    for folder in ('fastp', 'fastp_trimmed'):
        (filtered / folder / 'S1_R1.fastq').unlink()
    write(filtered / 'fastq/S1_R1.fastq', '')
    assert [st for st, _, _ in benchmark.filter_stages(tmp_path, 'S1')] == ['input']  # skip: no pass to compare
    write(tmp_path / 'config.yaml', yaml.safe_dump({'filter': {'spikein': {'ref': 'ercc', 'quantifier': 'bowtie'}}}))
    assert [(st, cuts) for st, _, cuts in benchmark.filter_stages(tmp_path, 'S1')] == [('input', (0, 0)), ('spikein', (0, 0))]


def test_prepare_and_evaluate_a_pool(tmp_path):
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/p'
    write(data / 'composition/ratio.csv', RATIO)
    write(data / 'mirbase/23.1/mature.fa', HSA)
    reads = {'SRRA': ['TGGAATGTAAAGAAGTATGTAT'] * 8 + ['TAGCTTATCAGACTGATGTTGA'] * 2,
             'SRRB': ['TGGAATGTAAAGAAGTATGTAT'] * 2 + ['TAGCTTATCAGACTGATGTTGA'] * 8}
    for run, seqs in reads.items():
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/{}.fastq.gz'.format(run), 'wt') as fh:
            fh.write(''.join('@r{}\n{}TGGAATTCTC\n+\n{}\n'.format(i, s, 'I' * (len(s) + 10)) for i, s in enumerate(seqs)))
    dataset = write(tmp_path / 'ds.yaml', yaml.safe_dump({
        'name': 'p', 'kind': 'pool', 'pool': 'ratiometric', 'organism': 'homo_sapiens', 'libprepkit': 'TruSeq Small RNA Library Prep Kit',
        'methods': ['unitas', 'mirge3', 'mirflowz'], 'data': 'benchmark/smallrna/p',
        'composition': {'file': 'ratio.csv', 'url': 'unused', 'sha256': 'unused'},
        'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
        'runs': [{'run': 'SRRA', 'group': 'A', 'md5': 'unused', 'url': 'unused'}, {'run': 'SRRB', 'group': 'B', 'md5': 'unused', 'url': 'unused'}]}))
    project = tmp_path / 'project'
    dump = unitas_dump(ext, 'homo_sapiens', 'Human', {})
    cmd = [sys.executable, str(BENCH / 'benchmark.py')]
    result = subprocess.run(cmd + ['prepare', '--dataset', str(dataset), '--project', str(project), '--ext-dir', str(ext),
                                   '--methods', 'unitas,mirge3', '--reads', '6'], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    config = yaml.safe_load((project / 'config.yaml').read_text())
    assert config['quant']['method'] == 'unitas,biocore' and config['read_geometry'] == [32]
    assert config['db'] == {'mirbase': {'release': '23.1'}}  # the declaration's release, for every method
    assert yaml.safe_load((project / 'benchmark/config.yaml').read_text()) == {'benchmark': {'routes': 'mirge3'}}
    with gzip.open(project / 'data/raw/fastq/p/SRRA_R1.fastq.gz', 'rt') as fh:
        assert len(fh.read().splitlines()) == 24  # first 6 reads
    assert '3 exact' in result.stdout

    quant = project / 'data/tmp/smallrna/quant'
    write(quant / 'unitas/mir_counts.tsv', '\tSRRA\tSRRB\nmiR-1-3p\t8\t2\nmiR-21-5p\t2\t8\n')
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,SRRA,SRRB\nhsa-miR-1-3p,8,2\nhsa-miR-21-5p,2,8\n')
    isomir_outputs(quant, {'miR-1-3p': 'TGGAATGTAAAGAAGTATGTAT', 'miR-21-5p': 'TAGCTTATCAGACTGATGTTGA'})
    write_records(quant, ['unitas', 'mirge3'], dump=dump)
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'quant_all --notemp' in result.stderr  # the oracle needs the filtered reads
    for run, seqs in reads.items():  # the adapter pass's reads hold one more read of each sequence, too short ones a filter removes
        write_stages(project, run, seqs + ['TGGAATGTAAAGAAGTATGTAT', 'TAGCTTATCAGACTGATGTTGA', 'ACGT'], seqs, seqs)
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    stages = (project / 'benchmark/filter_stages.tsv').read_text().splitlines()
    assert stages[0] == 'sample\tpool_id\tgroup\tadapter\tfilter\tartefacts' and 'SRRA\thsa-miR-1-3p\texact\t9\t8\t8' in stages
    report = (project / 'benchmark/report.md').read_text()
    isomir_lines = (project / 'benchmark/isomirs.tsv').read_text().splitlines()  # #454: the isomiR table and its metrics
    assert isomir_lines[0] == '\t'.join(adapters.ISOMIR_COLUMNS)
    assert 'mirge3\tSRRA\thsa-miR-1-3p\tMIMAT0000416\tTGGAATGTAAAGAAGTATGTAT\tcanonical\t8.0' in isomir_lines
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (project / 'benchmark/metrics.tsv').read_text().splitlines()}
    assert table['metric'] == ['oracle', 'unitas', 'mirge3'] and table['artefact_share'] == ['', '0.0', '0.0']
    assert table['exact_sequence_recovered'][0] == '' and all(0 < float(v) <= 1 for v in table['exact_sequence_recovered'][1:])
    assert '## isomiRs' in report and 'Without isomiR output' not in report
    ci = {(r[0], r[1]): r[2:] for r in (line.split('\t') for line in (project / 'benchmark/metrics_ci.tsv').read_text().splitlines())}
    for method in ('unitas', 'mirge3'):  # #459: intervals from the isomiR tallies, around the value
        value, low, high = ci[('exact_sequence_recovered', method)]
        assert low != '' and float(low) <= float(value) <= float(high)
    assert '| metric | oracle | unitas | mirge3 |' in report and '| called | 1.0 | 1.0 | 1.0 |' in report
    assert '| 1:8 | -3.00 | 1 |' in report
    # #519: per abundance stratum, in their own section (a few reads per run: every sequence at 100+ per million)
    # (MIR-21's 1:8 sequence has no oracle reads, so it has no stratum: it scores in no run)
    assert table['sequences.cpm_100+'] == ['2', '2', '2'] and table['sequences.cpm_0-1'] == ['0', '0', '0']
    assert table['median_abs_error.cpm_1-10'] == ['nan'] * 3 and '| sequences.cpm_1-10 |' not in report   # an empty stratum's rows are left out
    assert '## By abundance (#519)' in report and '| sequences.cpm_100+ | 2 | 2 | 2 |' in report
    assert ('median_abs_error.cpm_100+', 'unitas') in ci and ('sequences.cpm_100+', 'unitas') not in ci   # no interval for a count
    per_sequence = (project / 'benchmark/per_sequence.tsv').read_text().splitlines()
    assert per_sequence[0] == 'sample\tpool_id\tgroup\tshift\tshared_with\toracle\tunitas\tmirge3' and 'SRRA\thsa-miR-1-3p\texact\t\t\t8\t8\t8' in per_sequence
    assert '## Filter route' in report and '| exact | 3 | 24 | 16.67% | 0.00% | 83.33% |' in report

    # With spike-ins the oracle reads the prefilter's reads (here one read fewer), while the trimmed reads remain.
    config['filter'] = {'spikein': {'ref': 'ercc', 'quantifier': 'bowtie'}}
    (project / 'config.yaml').write_text(yaml.safe_dump(config))
    for run, seqs in reads.items():
        write(project / 'data/tmp/smallrna/filter/spikein/bowtie/{}_R1.fastq'.format(run),
              ''.join('@r{}\n{}\n+\n{}\n'.format(i, s, 'I' * len(s)) for i, s in enumerate(seqs[1:])))
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert 'SRRA\thsa-miR-1-3p\texact\t\t\t7\t8\t8' in (project / 'benchmark/per_sequence.tsv').read_text().splitlines()
    # The project's filter as the evaluation read it, with the sources (#659)
    recorded = [line.split('\t') for line in (project / 'benchmark/settings.tsv').read_text().splitlines() if line.startswith('filter\t')]
    assert [row[1:3] for row in recorded] == [['trimming route', 'cutadapt'], ['end cuts', 'front 0 tail 0'], ['minimum length', '15'],
                                              ['spike-in sets', 'ercc'], ['spike-in quantifier', 'bowtie']], recorded
    assert recorded[-1][3] == 'config.yaml' and "the project's filter, as its run left it" in (project / 'benchmark/report.md').read_text()


    # Native spike-ins with UNITAS only in the project: the workflow runs no prefilter, and the oracle reads the trimmed reads,
    # which miRge3 reads in the benchmark.
    config['filter'] = {'spikein': {'ref': 'ERCC92', 'quantifier': 'native'}}
    config['quant']['method'] = 'unitas'  # biocore 2.0 takes spike-ins only through the prefilter (#574)
    (project / 'config.yaml').write_text(yaml.safe_dump(config))
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(tmp_path), XDG_CACHE_HOME=str(tmp_path / '.cache'))
    def dry_run(*targets):
        result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-n', '--cores', '1', '--notemp', '--forceall', *(targets or ['quant_all'])],
                                cwd=project, env=env, capture_output=True, text=True, timeout=120)
        assert result.returncode == 0, result.stdout + result.stderr
        return result
    dry = dry_run()
    assert 'rule unitas:' in dry.stdout and 'rule smallrna_cutadapt_artefacts:' in dry.stdout  # a real plan
    assert 'rule spikein_bowtie:' not in dry.stdout and 'data/tmp/smallrna/filter/cutadapt/SRRA_R1.fastq' in dry.stdout
    write(ext / 'spikein/fasta/ERCC92.fa', '>ERCC-00002\nACGT\n')  # gcfdb's set, which the project's run read
    returncode, output = benchmark_dry_run(project, ['-p', '--forceall'])
    assert returncode == 0, output
    mirge3 = output.split('rule mirge3_quant:', 1)[1].split('\nrule ', 1)[0]
    assert 'data/tmp/smallrna/filter/cutadapt/SRRA_R1.fastq' in mirge3 and '--spikeIn' in mirge3
    config['filter']['spikein'].pop('quantifier')  # bowtie, the default: the prefilter runs
    config['quant']['method'] = 'unitas,biocore'  # as prepared, with the run step's targets: both objects and their tables
    (project / 'config.yaml').write_text(yaml.safe_dump(config))
    dry = dry_run(*[t for t in benchmark.QUANT_RUN.split()[1:] if not t.startswith('-')])
    assert all('rule {}:'.format(r) in dry.stdout for r in ('spikein_bowtie', 'unitas_mudata', 'unitas_export', 'biocore_assign', 'biocore_export'))
    config['filter']['spikein']['quantifier'] = 'native'
    config['quant']['method'] = 'unitas'
    (project / 'config.yaml').write_text(yaml.safe_dump(config))
    for run in reads:
        (project / 'data/tmp/smallrna/filter/spikein/bowtie/{}_R1.fastq'.format(run)).unlink()
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert 'SRRA\thsa-miR-1-3p\texact\t\t\t8\t8\t8' in (project / 'benchmark/per_sequence.tsv').read_text().splitlines()

    # Bootstrap intervals (#413): published with checksums, the same for the same seed, and removed with --bootstrap 0.
    bench = project / 'benchmark'
    record = json.loads((bench / 'evaluation.json').read_text())
    assert record['bootstrap'] == {'resamples': 1000, 'seed': 1, 'skipped': record['bootstrap']['skipped']}
    assert {'metrics_ci.tsv', 'differences.tsv'} <= set(record) and '## Uncertainty' in (bench / 'report.md').read_text()
    ci = (bench / 'metrics_ci.tsv').read_text()
    assert ci.startswith('metric\trow\tvalue\tlow\thigh\n') and '\toracle\t' in ci
    assert (bench / 'differences.tsv').read_text().startswith('metric\trow_a\trow_b\tdifference\tlow\thigh\n')
    assert subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, timeout=60).returncode == 0
    assert (bench / 'metrics_ci.tsv').read_text() == ci
    assert subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0'], capture_output=True, timeout=60).returncode == 0
    assert not (bench / 'metrics_ci.tsv').exists() and 'bootstrap' not in json.loads((bench / 'evaluation.json').read_text())


# Biological datasets: no truth; methods compared with each other, lane replicates, filtering and first bases.

import biological  # noqa: E402
import json  # noqa: E402
import random  # noqa: E402

BLOOD = ('>hsa-miR-16-5p MIMAT0000069 Homo sapiens miR-16-5p\nUAGCAGCACGUAAAUAUUGGCG\n'
         '>hsa-miR-21-5p MIMAT0000076 Homo sapiens miR-21-5p\nUAGCUUAUCAGACUGAUGUUGA\n'
         '>hsa-miR-451a MIMAT0001631 Homo sapiens miR-451a\nAAACCGUUACCAUUACUGAGUU\n'
         '>hsa-let-7a-5p MIMAT0000062 Homo sapiens let-7a-5p\nUGAGGUAGUAGGUUGUAUAGUU\n')


def common_rows(method, sample, counts):
    return [(method, sample, mid, mid, c) for mid, c in counts.items()]


def test_method_summary_and_agreement():
    a = {'M1': 900, 'M2': 90, 'M3': 9, 'M4': 1}
    b = {'M1': 800, 'M2': 150, 'M3': 0, 'M5': 50}
    common = common_rows('x', 'S1', a) + common_rows('y', 'S1', b)
    summary = biological.method_summary(common, ['x', 'y'], ['S1'])
    assert summary['x']['detected'] == 2 and summary['y']['detected'] == 3       # at least 10 reads
    assert summary['x']['mirna_reads'] == 1000 and summary['x']['top10_share'] == 1.0
    pair = biological.agreement(common, ['x', 'y'], ['S1'])[('x', 'y')]
    assert pair['only_a'] == 0 and pair['only_b'] == 1                            # M5 only detected by y
    assert pair['spearman_either'] > 0 and round(pair['top100_overlap'], 3) == 0.667     # top sets {M1..M4} and {M1, M2, M5}: y's 0 for M3 is not in it
    blocked = biological.blocked(common, ['x', 'y'], ['S1'], {'miR-M2': 'M2'})
    assert blocked == {'x': {'miR-M2': 90000.0}, 'y': {'miR-M2': 150000.0}}
    # a method without reads in one sample: that sample's Spearman is left out, not NaN in the median
    empty = common + common_rows('x', 'S2', {'M1': 0}) + common_rows('y', 'S2', b)
    assert biological.agreement(empty, ['x', 'y'], ['S2', 'S1'])[('x', 'y')]['spearman_either'] == pair['spearman_either']
    # #519: per abundance stratum of the pair's mean CPM, over the miRNAs both detect (M1, M2: both at 100+ per million)
    assert pair['both.cpm_100+'] == 2 and pair['median_abs_log2_ratio.cpm_100+'] == pair['median_abs_log2_ratio']
    assert pair['both.cpm_10-100'] == 0 and pair['median_abs_log2_ratio.cpm_10-100'] == ''
    deep = common_rows('x', 'S1', dict(a, M9=10 ** 7)) + common_rows('y', 'S1', dict(b, M9=10 ** 7))   # M1, M2 now about 10-90 per million
    pair = biological.agreement(deep, ['x', 'y'], ['S1'])[('x', 'y')]
    assert pair['both.cpm_10-100'] == 2 and pair['both.cpm_100+'] == 1 and pair['median_abs_log2_ratio.cpm_100+'] < 0.001
    # a stratum filled in one sample of two: its miRNAs over that sample, not a median with the empty one (review)
    two = deep + common_rows('x', 'S2', a) + common_rows('y', 'S2', b)   # S2 as S1 without M9: nothing at 10-100 there
    pair = biological.agreement(two, ['x', 'y'], ['S1', 'S2'])[('x', 'y')]
    assert pair['both.cpm_10-100'] == 2 and pair['median_abs_log2_ratio.cpm_10-100'] != ''


def test_identical_sequences_count_as_one_and_unplaced_reads_are_reported():
    common = [('a', 'S1', 'hsa-miR-199a-3p/hsa-miR-199b-3p', 'MIMAT0000232', 100), ('b', 'S1', 'miR-199b-3p', 'MIMAT0004563', 60),
              ('b', 'S1', 'miR-199a-2-3p', '', 40), ('b', 'S1', 'miR-16-5p', 'MIMAT0000069', 60)]
    seqs = {'MIMAT0000232': 'ACAGUAGUCUGCACAUUGGUUA', 'MIMAT0004563': 'ACAGUAGUCUGCACAUUGGUUA', 'MIMAT0000069': 'UAGCAGCACGUAAAUAUUGGCG'}
    collapsed, groups = biological.collapse(common, seqs)
    assert groups == [['MIMAT0000232', 'MIMAT0004563']] and {r[3] for r in collapsed} == {'MIMAT0000232', 'MIMAT0000069', ''}
    pair = biological.agreement(collapsed + [('a', 'S1', 'x', 'MIMAT0000069', 50)], ['a', 'b'], ['S1'])[('a', 'b')]
    assert pair['only_a'] == 0 and pair['only_b'] == 0
    assert biological.unplaced(common, ['a', 'b'], ['S1']) == {'a': {'share': 0.0, 'names': []},
                                                               'b': {'share': 0.25, 'names': [('miR-199a-2-3p', 40.0)]}}


def test_filtering_through_the_cutadapt_passes_and_their_chain(tmp_path):
    paths = write_cutadapt_reports(tmp_path, 'S1', 100)
    assert biological.filtering(paths) == {'reads_in': 100, 'with_3p_adapter': 95, 'discarded_5p_adapter': 1, 'too_short': 7,
                                           'too_many_n': 0, 'too_many_expected_errors': 2, 'discarded_3p_artefacts': 2,
                                           'discarded_reagent_oligos': 1, 'kept': 87}
    report = json.loads(paths['artefacts'].read_text())
    report['read_counts']['input'] = 80
    paths['artefacts'].write_text(json.dumps(report))
    with pytest.raises(ValueError, match='the artefacts pass read 80 reads, the filter pass wrote 90'):
        biological.filtering(paths)


def test_first_base_counts_substitutions_with_their_quality(tmp_path):
    reads = [('TAGCAGCACGTAAATATTGGCG', 'I'), ('AAGCAGCACGTAAATATTGGCG', '/'), ('TAGCAGCACGTAAATATTGGCGA', 'I'),
             ('CCCCCCCCCCCCCCCCCCCCCC', 'I')]
    fq = write(tmp_path / 'r.fastq', ''.join('@r{}\n{}\n+\n{}{}\n'.format(i, s, q, 'I' * (len(s) - 1)) for i, (s, q) in enumerate(reads)))
    counts, quality = biological.first_base(fq, {'hsa-miR-16-5p': 'TAGCAGCACGTAAATATTGGCG'})
    assert counts['hsa-miR-16-5p'] == {'T': 2, 'A': 1}
    assert quality == {'canonical': 40, 'substituted': 14}
    # miRNAs that differ only at the first base: each keeps its own reads, a third first base is not placed
    counts, quality = biological.first_base(fq, {'x': 'TAGCAGCACGTAAATATTGGCG', 'y': 'AAGCAGCACGTAAATATTGGCG', 'z': 'CCCCCCCCCCCCCCCCCCCCCC'})
    assert counts == {'x': {'T': 2}, 'y': {'A': 1}, 'z': {'C': 1}} and quality['substituted'] == ''


def test_lane_replicates_separate_poisson_from_overdispersion():
    rng = random.Random(5)
    def poisson(lam):  # Knuth for small lambdas, normal approximation above
        if lam > 30:
            return max(0, round(rng.gauss(lam, lam ** 0.5)))
        k, p, limit = 0, 1.0, pow(2.718281828, -lam)
        while True:
            p *= rng.random()
            if p <= limit:
                return k
            k += 1
    mirnas = {'M{}'.format(i): 20 + 30 * i for i in range(40)}
    common = []
    for lane in range(1, 5):
        common += common_rows('poisson', 'S1_L{}'.format(lane), {m: poisson(mu) for m, mu in mirnas.items()})
        common += common_rows('noisy', 'S1_L{}'.format(lane), {m: poisson(mu * rng.choice((0.5, 1.5))) for m, mu in mirnas.items()})
    rep = biological.lane_replicates(common, ['poisson', 'noisy'], {'S1': ['S1_L1', 'S1_L2', 'S1_L3', 'S1_L4']})
    assert 0.6 < rep['poisson']['dispersion_mean'] < 1.6 and rep['noisy']['dispersion_mean'] > 5
    assert rep['poisson']['expected_median'] == 0.794            # chi2(3)/3 for 4 lanes
    assert rep['poisson']['expected_overdispersed'] == round(40 * 0.0296)
    assert sum(n for _, n in rep['noisy']['overdispersed_by_mean'].values()) == 40
    median, above = biological.chi2_expectations([1, 3])         # 2 and 4 lanes: between the two medians
    assert biological.chi2_expectations([1])[0] < median < biological.chi2_expectations([3])[0] and 0.05 < above < 0.15
    assert rep['poisson']['overdispersed'] < rep['noisy']['overdispersed']


def test_fill_targets_for_a_biological_declaration(tmp_path):
    spec = {'name': 'b', 'kind': 'biological', 'data': 'benchmark/smallrna/b',
            'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 's'},
            'samples': [{'sample': 'S1', 'runs': [{'run': 'R1', 'url': 'r1', 'md5': 'm1'}, {'run': 'R2', 'url': 'r2', 'md5': 'm2'}]}]}
    paths = [str(t[3].relative_to(tmp_path)) for t in fill.targets(spec, tmp_path)]
    assert paths == ['benchmark/smallrna/b/mirbase/23.1/mature.fa', 'benchmark/smallrna/b/fastq/R1.fastq.gz',
                     'benchmark/smallrna/b/fastq/R2.fastq.gz']


def release_declaration(tmp_path, **changes):
    """A pool declaration with miRBase 23.1 and, under mirbase_releases, 22 and an incomplete 21."""
    spec = {'name': 'p', 'kind': 'pool', 'pool': 'ratiometric', 'organism': 'homo_sapiens', 'libprepkit': 'TruSeq Small RNA Library Prep Kit',
            'methods': ['unitas', 'mirge3'], 'data': 'benchmark/smallrna/p', 'composition': {'file': 'ratio.csv', 'url': 'u', 'sha256': 's'},
            'mirbase': {'release': '23.1', 'url': 'u23', 'sha256': 's23'},
            'mirbase_releases': {'22': {'url': 'u22', 'sha256': 's22'}, 21: {'url': 'u21'}},
            'runs': [{'run': 'SRRA', 'group': 'A', 'md5': 'm', 'url': 'u'}, {'run': 'SRRB', 'group': 'B', 'md5': 'm', 'url': 'u'}]}
    spec.update(changes)
    return write(tmp_path / 'ds.yaml', yaml.safe_dump(spec)), spec


def test_load_dataset_selects_a_declared_mirbase_release(tmp_path):
    path, spec = release_declaration(tmp_path)
    assert benchmark.load_dataset(path)['mirbase'] == spec['mirbase'] == benchmark.load_dataset(path, '23.1')['mirbase']
    assert benchmark.load_dataset(path, '22')['mirbase'] == {'url': 'u22', 'sha256': 's22', 'release': '22'}
    with pytest.raises(SystemExit, match='miRBase 21 is not declared with url and sha256; declared: 23.1, 21, 22'):
        benchmark.load_dataset(path, '21')  # no sha256
    with pytest.raises(SystemExit, match='miRBase 20 is not declared'):
        benchmark.load_dataset(path, '20')
    genome = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'methods': ['unitas'], 'adapter': 'A',
              'data': 'd', 'synthetic': {'mode': 'genome'},
              'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 's', 'hairpin': {'url': 'h', 'sha256': 's'}, 'gff': {'url': 'g', 'sha256': 's'}},
              'mirbase_releases': {'22': {'url': 'u22', 'sha256': 's22'}}}
    path = write(tmp_path / 'genome.yaml', yaml.safe_dump(genome))
    with pytest.raises(SystemExit, match='a genome-wide synthetic dataset needs mirbase.hairpin and mirbase.gff'):
        benchmark.load_dataset(path, '22')


def test_prepare_with_another_mirbase_release_configures_it_for_every_method(tmp_path):
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/p'
    write(data / 'composition/ratio.csv', RATIO)
    write(data / 'mirbase/22/mature.fa', HSA)
    for run in ('SRRA', 'SRRB'):
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/{}.fastq.gz'.format(run), 'wt') as fh:
            fh.write('@r\nTGGAATGTAAAGAAGTATGTATTGGAATTCTC\n+\n{}\n'.format('I' * 32))
    unitas_dump(ext, 'homo_sapiens', 'Human', {})
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--project', str(tmp_path / 'project'), '--ext-dir', str(ext),
           '--mirbase-release', '22']
    dataset, _ = release_declaration(tmp_path)
    result = subprocess.run(cmd + ['--dataset', str(dataset)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    config = yaml.safe_load((tmp_path / 'project/config.yaml').read_text())
    assert config['db']['mirbase'] == {'release': '22'}
    saved = yaml.safe_load((tmp_path / 'project/benchmark/dataset.yaml').read_text())
    assert saved['mirbase'] == {'url': 'u22', 'sha256': 's22', 'release': '22'} and 'mirbase_releases' not in saved
    dataset, _ = release_declaration(tmp_path, config={'db': {'mirbase': {'release': '23.1'}}})
    result = subprocess.run(cmd[:4] + [str(tmp_path / 'other')] + cmd[5:] + ['--dataset', str(dataset)], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and "the declaration's config sets db.mirbase.release 23.1, but the run uses miRBase 22" in result.stderr


def test_a_reduced_synthetic_dataset_keeps_its_reference_s_mirbase_release(tmp_path):
    reduced = {'name': 's', 'kind': 'synthetic', 'organism': 'mus_musculus', 'libprepkit': 'k', 'methods': ['unitas'], 'adapter': 'A',
               'synthetic': {'samples': 1}, 'reference': {'name': 'r', 'dir': 'd'},
               'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 's'}, 'mirbase_releases': {'22': {'url': 'u22', 'sha256': 's22'}}}
    path = write(tmp_path / 'reduced.yaml', yaml.safe_dump(reduced))
    assert benchmark.load_dataset(path, '23.1')['mirbase']['release'] == '23.1'
    with pytest.raises(SystemExit, match="a reduced synthetic dataset's reference fixes its miRBase release"):
        benchmark.load_dataset(path, '22')


def test_fill_targets_the_selected_mirbase_release(tmp_path):
    path, _ = release_declaration(tmp_path)
    paths = [str(t[3].relative_to(tmp_path)) for t in fill.targets(benchmark.load_dataset(path, '22'), tmp_path)]
    assert 'benchmark/smallrna/p/mirbase/22/mature.fa' in paths and not any('/23.1/' in p for p in paths)


def test_shipped_declarations_list_loadable_mirbase_releases():
    """Every release a declaration lists loads, with files from that release's miRBase folder (#431)."""
    listed = 0
    for path in sorted((BENCH / 'datasets').glob('*.yaml')):
        for release in (yaml.safe_load(path.read_text()).get('mirbase_releases') or {}):
            selected = benchmark.load_dataset(path, release)['mirbase']
            for files in [selected] + [selected[k] for k in ('hairpin', 'gff') if k in selected]:
                assert '/{}/'.format(release) in files['url'] and len(files['sha256']) == 64, (path.name, files)
            listed += 1
    assert listed


def write_cutadapt_reports(folder, sample, reads):
    """The cutadapt route's three JSON reports for a sample, chained: each pass reads what the one before wrote."""
    counts = {'adapter': {'input': reads, 'output': reads, 'read1_with_adapter': reads - 5, 'filtered': {}},
              'filter': {'input': reads, 'output': reads - 10,
                         'filtered': {'discard_trimmed': 1, 'too_short': 7, 'too_many_n': None, 'too_many_expected_errors': 2}},
              'artefacts': {'input': reads - 10, 'output': reads - 13, 'filtered': {'discard_trimmed': 3}}}
    paths = {}
    for name, c in counts.items():
        records = [{'name': 'three_prime_artefact_adapter_0_33', 'total_matches': 2}, {'name': 'reagent_oligo_1_22', 'total_matches': 1}]
        report = {'tag': 'Cutadapt report', 'command_line_arguments': [name], 'input': {'path1': 'in.fastq', 'path2': None, 'paired': False},
                  'read_counts': c, 'basepair_counts': {'input': c['input'] * 50, 'output': c['output'] * 20},
                  'adapters_read1': records if name == 'artefacts' else []}
        paths[name] = write(Path(folder) / '{}.{}.json'.format(sample, name), json.dumps(report))
    return paths


def write_benchmark(path, seconds, cpu, rss):
    """A Snakemake benchmark file (one run): wall time, peak RSS and CPU time; 'NA' as Snakemake writes it."""
    return write(path, 's\th:m:s\tmax_rss\tmax_vms\tmax_uss\tmax_pss\tio_in\tio_out\tmean_load\tcpu_time\n'
                 '{}\t0:00:{}\t{}\t1\t1\t1\t0\t0\t50\t{}\n'.format(seconds, seconds, rss, cpu))


def test_resources_per_method_from_the_benchmark_files(tmp_path):
    """Per method: quantification jobs summed, the largest job's memory, reference steps measured in this run apart;
    a method with a quantification step's file missing is not measured; a malformed file fails (#386)."""
    quant = tmp_path / 'quant'
    for sample in ('S1', 'S2'):
        for step, seconds in (('smrnaseq_collapse', 2), ('smrnaseq_align', 10), ('smrnaseq_mirtop', 20)):
            write_benchmark(quant.parent / 'benchmark/benchmarks' / step / '{}.tsv'.format(sample), seconds, seconds * 3, 100 * seconds)
        write_benchmark(quant.parent / 'benchmark/benchmarks/tesmall_quant/{}.tsv'.format(sample), 600, 590, 1500)
    write_benchmark(quant.parent / 'benchmark/benchmarks/smrnaseq_counts.tsv', 4, 'NA', 'NA')
    write_benchmark(quant.parent / 'benchmark/benchmarks/smrnaseq_hairpin_index.tsv', 3, 9, 50)
    write_benchmark(quant.parent / 'benchmark/benchmarks/tesmall_genome.tsv', 3600, 50000, 9000)   # a shared build's name: not a step here
    text, lines = resources.summarize(quant, ['smrnaseq', 'tesmall', 'tinyrna'], ['S1', 'S2'], 1000)
    table = '\n'.join(lines)
    assert '| smrnaseq | 7 | 68 | 192 | 2000 (smrnaseq_mirtop) | 14.7 |' in table
    assert '| tesmall | not measured |' in table and 'tesmall (1 missing, e.g. `tesmall_counts.tsv`)' in table
    assert 'tinyrna (7 missing, e.g. `tinyrna_collapse/S1.tsv`)' in table
    assert '| smrnaseq | smrnaseq_hairpin_index | 3 | 9 | 50 |' in table
    assert 'tesmall_genome' not in table and 'tesmall_genome' not in text
    assert text.splitlines()[0] == '\t'.join(resources.HEADER) and len(text.splitlines()) == 1 + 8 + 2  # header; smrnaseq and tesmall jobs
    _, lines = resources.summarize(quant, ['smrnaseq'], ['S1', 'S2'], None)
    assert '| smrnaseq | 7 | 68 | 192 | 2000 (smrnaseq_mirtop) |  |' in lines
    for bad in ('s\tcpu_time\n1\t2\n', 's\tmax_rss\tcpu_time\n1\t2\t3\n4\t5\t6\n', 's\tmax_rss\tcpu_time\nNA\t2\t3\n',
                's\tmax_rss\tcpu_time\n1\t-2\t3\n', 's\tmax_rss\tcpu_time\n1\tx\t3\n'):
        write(quant.parent / 'benchmark/benchmarks/smrnaseq_counts.tsv', bad)
        with pytest.raises(ValueError, match='smrnaseq_counts.tsv'):
            resources.summarize(quant, ['smrnaseq'], ['S1', 'S2'], None)



def test_resources_list_biocore_htseqs_ncrna_tables_outside_the_totals(tmp_path):
    """biocore_htseq's ncRNA tables (#503) are listed (kind classes) when present, not part of the quantification's
    totals, and not missing where the route writes none."""
    for with_classes in (False, True):
        quant = tmp_path / str(with_classes) / 'quant'
        for sample in ('S1', 'S2'):
            for step in ('biocore_htseq_collapse', 'biocore_htseq_align', 'biocore_htseq_annotate', 'biocore_htseq_count'):
                write_benchmark(quant.parent / 'benchmark/benchmarks' / step / '{}.tsv'.format(sample), 10, 10, 100)
            if with_classes:
                write_benchmark(quant.parent / 'benchmark/benchmarks/biocore_htseq_ncrna/{}.tsv'.format(sample), 5, 5, 50)
        write_benchmark(quant.parent / 'benchmark/benchmarks/biocore_htseq_counts.tsv', 1, 1, 10)
        found, missing = resources.jobs(quant, 'biocore_htseq', ['S1', 'S2'])
        assert missing == []
        assert sum(kind == 'classes' for kind, *_ in found) == (2 if with_classes else 0)
        _, lines = resources.summarize(quant, ['biocore_htseq'], ['S1', 'S2'], None)
        assert '| biocore_htseq | 9 | 81 |' in '\n'.join(lines)  # the ncRNA tables' 10 s not in the totals

def biological_dataset(tmp_path, lanes=(1, 2)):
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/bio'
    write(data / 'mirbase/23.1/mature.fa', BLOOD)
    reads = ['TAGCAGCACGTAAATATTGGCG'] * 6 + ['AAGCAGCACGTAAATATTGGCG'] + ['TAGCTTATCAGACTGATGTTGA'] * 3
    runs = []
    for lane in lanes:
        run = 'SRR{}'.format(lane)
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/{}.fastq.gz'.format(run), 'wt') as fh:
            fh.write(''.join('@{}.{} NB1:1:FC:{}:11101:1:{}/1\n{}TGGAATTCTC\n+\n{}\n'.format(run, i, lane, i, s, 'I' * (len(s) + 10))
                             for i, s in enumerate(reads)))
        runs.append({'run': run, 'lane': lane, 'reads': len(reads), 'md5': 'unused', 'url': 'unused'})
    dataset = write(tmp_path / 'bio.yaml', yaml.safe_dump({
        'name': 'bio', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
        'methods': ['unitas', 'mirge3'], 'data': 'benchmark/smallrna/bio', 'config': {'blockers': ['blood miRNA']},
        'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
        'samples': [{'sample': 'GSM1', 'group': 'control', 'runs': runs}]}))
    return ext, dataset, reads


def test_prepare_merges_runs_or_keeps_lanes_and_checks_lanes(tmp_path):
    ext, dataset, _ = biological_dataset(tmp_path)
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--ext-dir', str(ext)]
    result = subprocess.run(cmd + ['--project', str(tmp_path / 'merged'), '--reads', '4'], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    config = yaml.safe_load((tmp_path / 'merged/config.yaml').read_text())
    assert config['samples']['GSM1']['R1'] == 'bio/SRR1_R1.fastq.gz,bio/SRR2_R1.fastq.gz' and config['blockers'] == ['blood miRNA']
    assert 'GSM1,"bio/SRR1_R1.fastq.gz,bio/SRR2_R1.fastq.gz",0' in (tmp_path / 'merged/pep/sample_table.csv').read_text()
    assert (tmp_path / 'merged/benchmark/samples.tsv').read_text().splitlines()[1] == 'GSM1\tGSM1\tcontrol\tmerged\tSRR1,SRR2\t8'
    result = subprocess.run(cmd + ['--project', str(tmp_path / 'lanes'), '--lanes'], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert sorted(yaml.safe_load((tmp_path / 'lanes/config.yaml').read_text())['samples']) == ['GSM1_L1', 'GSM1_L2']
    spec = yaml.safe_load(dataset.read_text())
    spec['samples'][0]['runs'][1]['lane'] = 3
    write(dataset, yaml.safe_dump(spec))
    result = subprocess.run(cmd + ['--project', str(tmp_path / 'wrong')], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'SRR2: declared lane 3, but its reads are from lane 2' in result.stderr
    assert not (tmp_path / 'wrong').exists()                                          # checked before anything is written
    spec['samples'][0]['runs'][1]['lane'] = 1                                         # two runs in lane 1 (two flow cells)
    with gzip.open(ext / 'benchmark/smallrna/bio/fastq/SRR2.fastq.gz', 'wt') as fh:   # native Illumina read names
        fh.write('@NB1:1:FC2:1:11101:1:1 1:N:0:ACGT\nTAGCAGCACGTAAATATTGGCGTGGAATTCTC\n+\n{}\n'.format('I' * 32))
    write(dataset, yaml.safe_dump(spec))
    result = subprocess.run(cmd + ['--project', str(tmp_path / 'twice'), '--lanes'], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'two runs of GSM1 in lane 1' in result.stderr and not (tmp_path / 'twice').exists()
    for runs, message in (([{'run': 'SRR1', 'lane': '1'}], "lane must be a whole number"),
                          ([{'run': 'SRR1', 'lane': 1}, {'run': 'SRR1', 'lane': 2}], 'runs listed more than once: SRR1')):
        write(dataset, yaml.safe_dump(dict(spec, samples=[dict(spec['samples'][0], runs=runs)])))
        result = subprocess.run(cmd + ['--project', str(tmp_path / 'bad')], capture_output=True, text=True, timeout=60)
        assert result.returncode != 0 and message in result.stderr


def test_evaluate_a_biological_dataset_in_lanes(tmp_path):
    ext, dataset, reads = biological_dataset(tmp_path)
    project = tmp_path / 'project'
    cmd = [sys.executable, str(BENCH / 'benchmark.py')]
    result = subprocess.run(cmd + ['prepare', '--dataset', str(dataset), '--project', str(project), '--ext-dir', str(ext), '--lanes'],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    quant = project / 'data/tmp/smallrna/quant'
    write(quant / 'unitas/mir_counts.tsv', '\tGSM1_L1\tGSM1_L2\nmiR-16-5p\t700\t690\nmiR-21-5p\t300\t310\nmiR-451a\t1\t0\n')
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,GSM1_L1,GSM1_L2\nhsa-miR-16-5p,650,660\nhsa-miR-21-5p,320,300\n')
    write(quant / 'unitas/mir_counts.tsv', '\tGSM1_L1\tGSM1_L2\nmiR-16-5p\t700\t690\nmiR-21-5p\t300\t310\nmiR-451a\t1\t0\n'
          'miR-325-3p\t5\t0\n')  # miR-325-3p: no human mature of that name, so no accession
    isomir_outputs(quant)
    write_records(quant, ['unitas', 'mirge3'], dump=unitas_dump_dir(ext, 'homo_sapiens'))
    unitas_dump(ext, 'homo_sapiens', 'Human', {
        'miR-16-1': 'GTCAGCAGTGCCTTAGCAGCACGTAAATATTGGCGTTAAGATTCTAAAATTATCTCCAGTATTAACTGTGCTGCTGAAGTAAGGTTGAC',
        'miR-325': 'ATACAGTGCTTGGTTCCTAGTAGGTGTCCAGTAAGTGTTTGTGACATAATTTGTTTATTGAGGACCTCCTATCAATCAAGCACTGTGCTAGGCTCTGG'})
    filtered = project / 'data/tmp/smallrna/filter'
    for lane in ('GSM1_L1', 'GSM1_L2'):
        write(filtered / 'cutadapt/{}_R1.fastq'.format(lane),
              ''.join('@r{}\n{}\n+\n{}\n'.format(i, s, ('/' if s[0] == 'A' else 'I') + 'I' * (len(s) - 1)) for i, s in enumerate(reads)))
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'cutadapt reports missing' in result.stderr and not (project / 'benchmark/report.md').exists()
    for lane in ('GSM1_L1', 'GSM1_L2'):
        write_cutadapt_reports(filtered / 'cutadapt_stages', lane, 100)
    for lane, seconds in (('GSM1_L1', 30), ('GSM1_L2', 50)):   # UNITAS measured; miRge3 run before #386
        write_benchmark(quant / 'benchmarks/unitas/{}.tsv'.format(lane), seconds, 2 * seconds, 900 + seconds)
    write_benchmark(quant / 'benchmarks/unitas_mirtable.tsv', 1, 'NA', 'NA')
    for step in ('unitas_mirgff3', 'unitas_ncrna', 'unitas_low_complexity', 'mirna_loci_unitas', 'unitas_mudata', 'unitas_export'):  # the object, its tables
        write_benchmark(quant / 'benchmarks/{}.tsv'.format(step), 1, 'NA', 'NA')
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    report = (project / 'benchmark/report.md').read_text()
    assert '2 lane samples' in report and '| unitas / mirge3 |' in report
    assert '`median_abs_log2_ratio` by abundance (#519)' in report   # per stratum in a table of its own
    agreement = (project / 'benchmark/agreement.tsv').read_text().splitlines()
    assert 'median_abs_log2_ratio.cpm_100+' in agreement[0].split('\t') and 'both.cpm_0-1' in agreement[0].split('\t')
    assert '| unitas | 9 | 87 | 160 | 950 (unitas) | 2.3 |' in report    # 200 input reads over 87 s
    assert '| mirge3 | not measured |' in report and 'mirge3 (2 missing, e.g. `mirge3_quant.tsv`)' in report
    record = json.loads((project / 'benchmark/evaluation.json').read_text())
    published = {name: (project / 'benchmark' / name).read_bytes() for name in ('common.tsv', 'report.md', 'evaluation.json')}
    # a malformed benchmark file stops a new evaluation before any scoring table is rewritten
    write(quant / 'unitas/mir_counts.tsv', '\tGSM1_L1\tGSM1_L2\nmiR-16-5p\t1\t2\n')
    official_outputs(quant)  # the object and export a run makes from it
    write(quant / 'benchmarks/unitas_mirtable.tsv', 's\tmax_rss\tcpu_time\n1\tx\t1\n')
    result = subprocess.run(cmd + ['evaluate', '--project', str(project)], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'unitas_mirtable.tsv: max_rss is' in result.stderr
    assert {name: (project / 'benchmark' / name).read_bytes() for name in published} == published
    assert record['resources.tsv'] and (project / 'benchmark/resources.tsv').read_text().splitlines()[1:] == [
        'unitas\tquant\tunitas\tGSM1_L1\t30\t60\t930', 'unitas\tquant\tunitas\tGSM1_L2\t50\t100\t950',
        'unitas\tquant\tunitas_mirtable\t\t1\t\t', 'unitas\tquant\tunitas_mirgff3\t\t1\t\t', 'unitas\tquant\tunitas_ncrna\t\t1\t\t',
        'unitas\tquant\tunitas_low_complexity\t\t1\t\t', 'unitas\tquant\tmirna_loci_unitas\t\t1\t\t', 'unitas\tquant\tunitas_mudata\t\t1\t\t', 'unitas\tquant\tunitas_export\t\t1\t\t']
    assert '| unplaced | 0.0025 | 0.0 |' in report and 'unitas: `miR-325-3p` (5)' in report      # median of 5/1006 and 0/1000
    assert '| isomir_share |' in report and '## isomiRs' in report and '| unitas / mirge3 |' in report.split('## isomiRs')[1]
    ci = {(r[0], r[1]): r[2:] for r in (line.split('\t') for line in (project / 'benchmark/metrics_ci.tsv').read_text().splitlines())}
    value, low, high = ci[('isomir_share', 'unitas')]  # #459: resampled samples; the detected count has no interval
    assert low != '' and float(low) <= float(value) <= float(high) and not any(k == 'isomirs_detected' for k, _ in ci)
    assert '| miR-451a | 499.5 | 0.0 |' in report     # median CPM of the blocked miRNA: 1 of 1001 placed reads in L1, none in L2
    assert '| GSM1_L1 | 100 | 95 | 1 | 7 | 0 | 2 | 2 | 1 | 87 |' in report                   # the filtering table
    assert '| GSM1_L1 | 10 | 10.00% | 40.0 | 14.0 |' in report                       # 1 of 10 top-miRNA reads has another first base
    assert '## Lane replicates' in report and '| mirna_sample_pairs | 2 | 2 |' in report and '| 100-999 | 0.0% of 2 | 0.0% of 2 |' in report
    assert 'resamples (seed 1) of the libraries, each with all its lanes' in report   # lanes of a library are not independent


def adapter_report(project, sample, count):
    """The first cutadapt pass's JSON report of a sample, as far as the summary reads it."""
    write(project / 'data/tmp/smallrna/filter/cutadapt_stages' / f'{sample}.adapter.json', json.dumps({'read_counts': {'input': count}}))


def summary_project(root, name, spec, metrics, samples=None, truth=None, published=True, de_analysis=None):
    """An evaluated project as the summary reads it: config.yaml, benchmark/dataset.yaml, metrics.tsv, samples.tsv
    (truth.tsv for synthetic data), report.md and each sample's first cutadapt report with its `reads` (the truth
    total for synthetic data; none when empty), published with evaluation.json as `evaluate` does (an older evaluation
    without it when not `published`), with `de_analysis` recorded when given."""
    project = root / name
    names = [row[0] for row in samples[1:]] if samples else ['S01', 'S02']
    runs = {name: [name] for name in names}
    if samples and 'runs' in samples[0]:
        runs = {row[0]: row[samples[0].index('runs')].split(',') for row in samples[1:]}
    inputs = {s: {'R1': ','.join(f"{spec['name']}/{run}_R1.fastq.gz" for run in ids)} for s, ids in runs.items()}
    write(project / 'config.yaml', yaml.safe_dump({'workflow': 'smallrna', 'fastq_dir': 'data/raw/fastq', 'samples': inputs}))
    write(project / 'benchmark/dataset.yaml', yaml.safe_dump(dict(spec, organism='homo_sapiens')))
    write(project / 'benchmark/metrics.tsv', ''.join('\t'.join(row) + '\n' for row in metrics))
    report_rows = ['| ' + ' | '.join(row) + ' |' for row in metrics]
    report_rows.insert(1, '|---' * len(metrics[0]) + '|')
    write(project / 'benchmark/report.md', '# {}\n\n{}\n'.format(spec['name'], '\n'.join(report_rows)))
    if published:
        import evaluation
    if truth:
        write(project / 'benchmark/truth.tsv', 'sample\tclass\tmature_name\tmature_id\tsequence\tcount\n' + ''.join(
            '{}\tcanonical\tm\tMIMAT1\tACGT\t{}\n'.format(s, n) for s, n in truth))
        for sample, count in truth:
            adapter_report(project, sample, count)
    else:
        write(project / 'benchmark/samples.tsv', ''.join('\t'.join(row) + '\n' for row in samples))
        for row in samples[1:]:
            if row[samples[0].index('reads')]:
                adapter_report(project, row[0], int(row[samples[0].index('reads')]))
    if published:
        evaluation.publish(project / 'benchmark', metrics[0], metrics[1:], ['# {}'.format(spec['name'])],
                           evaluation.reads_processed(project), de_analysis=de_analysis)
    return project


def imbalance_scores(project, rows, analysis='preset', evaluated=None):
    """benchmark/imbalance's imbalance.tsv of `rows` (method, design, arm, set, metric, value) and its record, as
    imbalance --de writes them: of the project's evaluation now (or of the `evaluated` bytes)."""
    import hashlib
    folder = project / 'benchmark/imbalance'
    text = 'method\tdesign\tarm\tset\tmetric\tvalue\n' + ''.join('\t'.join(row) + '\n' for row in rows)
    evaluated = evaluated if evaluated is not None else (project / 'benchmark/evaluation.json').read_bytes()
    write(folder / 'imbalance.tsv', text)
    write(folder / 'imbalance.json', json.dumps({'evaluation.json': hashlib.sha256(evaluated).hexdigest(), 'analysis': analysis,
                                                 'imbalance.tsv': hashlib.sha256(text.encode()).hexdigest(), 'routes': []}))


POOL_SAMPLES = ['sample', 'group', 'lab', 'reads']


def summary_projects(root, published=True):
    kit = {'libprepkit': 'Kit A'}

    def project(*args, **kwargs):
        return summary_project(*args, published=published, **kwargs)
    return [
        project(root, 'syn', dict(kit, name='synthetic_set', kind='synthetic', methods=['unitas', 'tesmall']),
                        [['metric', 'unitas', 'tesmall'], ['recovered', '1.0', '0.9'], ['exact', '1.0', ''], ['misassigned', '0', '3']],
                        truth=[('S01', 60), ('S02', 40)]),
        project(root, 'eq3', dict(kit, name='eq_pool', kind='pool', pool='equimolar', methods=['unitas', 'mirge3', 'mirflowz']),
                        [['metric', 'oracle', 'unitas', 'mirge3', 'mirflowz'], ['detected', '0.9', '0.97', '0.95', '0.96'],
                         ['within_2fold', '', '0.77', '0.76', '0.74'], ['shifted_within_2fold', '', '0.79', '0.75', '0.79']],
                        samples=[POOL_SAMPLES, ['R1', 'EQ', 'Lab1', '500000'], ['R2', 'EQ', 'Lab2', '1500000']]),
        project(root, 'eq2', dict(libprepkit='Kit B', name='eq_pool_b', kind='pool', pool='equimolar', methods=['mirge3', 'unitas']),
                        [['metric', 'oracle', 'mirge3', 'unitas'], ['detected', '0.89', '0.89', '0.94'], ['within_2fold', '', '0.85', '0.86']],
                        samples=[POOL_SAMPLES, ['R1', 'EQ', 'Lab1', '1000'], ['R2', 'EQ', 'Lab1', '']]),
        project(root, 'ratio', dict(kit, name='ratio_pool', kind='pool', pool='ratiometric', methods=['unitas']),
                        [['metric', 'oracle', 'unitas'], ['called', '0.88', '0.89'], ['false_calls', '0.05', '0.06']],
                        samples=[POOL_SAMPLES, ['A1', 'A', 'Lab1', '10'], ['B1', 'B', 'Lab1', '10']]),
        project(root, 'bio_lanes', dict(kit, name='plasma', kind='biological', methods=['unitas', 'mirge3']),
                        [['metric', 'unitas', 'mirge3'], ['mirna_reads', '742128', '714978'], ['detected', '349.0', '373.5']],
                        samples=[['sample', 'library', 'group', 'lane', 'runs', 'reads'], ['G1_L1', 'G1', 'g', '1', 'SRR1', '100'],
                                 ['G1_L2', 'G1', 'g', '2', 'SRR2', '100'], ['G2_L1', 'G2', 'g', '1', 'SRR3', '100']]),
        project(root, 'bio_merged', dict(kit, name='plasma', kind='biological', methods=['unitas', 'mirge3', 'mirflowz']),
                        [['metric', 'unitas', 'mirge3', 'mirflowz'], ['mirna_reads', '2966861', '2858766', '2861471'], ['detected', '581.5', '640.5', '435.5']],
                        samples=[['sample', 'library', 'group', 'lane', 'runs', 'reads'], ['G1', 'G1', 'g', 'merged', 'SRR1,SRR2', '200'],
                                 ['G2', 'G2', 'g', 'merged', 'SRR3', '100']]),
    ]


def figure_projects(root):
    """Projects with the data of every section figure (#534), written with the evaluation's own writers: three seeds of
    one synthetic declaration, equal-amount pools of two kits and a set-ratio pool (pool.tsv, per_sequence.tsv), a
    mixture with linearity and replicate error per stratum, a biological project with agreement.tsv and a knockout."""
    import abundance
    import mixture
    rng = random.Random(7)
    routes = ['unitas', 'mirge3', 'tesmall']
    made = []
    for seed in (1, 2, 3):
        made.append(summary_project(root, 'syn{}'.format(seed), dict(name='synthetic_set', kind='synthetic', libprepkit='Kit A', methods=routes,
                                                                    synthetic={'mirnas': 50, 'seed': seed}),
                                    [['metric', 'truth'] + routes] + [[m, '1.0'] + ['{:.3f}'.format(base - 0.02 * seed * k) for k, base in enumerate(values)]
                                                                     for m, values in (('recovered', (0.95, 0.9, 0.8)), ('precision', (0.97, 0.93, 0.85)),
                                                                                       ('exact', (0.6, 0.5, 0.4)))],
                                    truth=[('S01', 60), ('S02', 40)]))
    samples = {'equimolar': [('R1', 'EQ'), ('R2', 'EQ'), ('R3', 'EQ')], 'ratiometric': [('A1', 'A'), ('A2', 'A'), ('B1', 'B'), ('B2', 'B')]}
    for name, kind, kit in (('eqA', 'equimolar', 'Kit A'), ('eqB', 'equimolar', 'Kit B'), ('ratio', 'ratiometric', 'Kit A')):
        designs = [(1, 1)] * 12 + [(2, 1), (1, 2), (4, 1), (1, 4), (8, 1), (1, 8)] * 3 if kind == 'ratiometric' else [(1, 1)] * 40
        entries = [{'pool_id': 'P{}'.format(i), 'sequence': 'ACGU' * 5 + 'ACGU'[i % 4] * (i // 4 + 1), 'group': 'exact', 'mature_ids': ['MIMAT{}'.format(i)],
                    'amount_a': float(a), 'amount_b': float(b)} for i, (a, b) in enumerate(designs)]
        entries += [{'pool_id': 'S0', 'sequence': 'UUUU', 'group': 'shifted', 'mature_ids': ['MIMAT0'], 'amount_a': 1.0, 'amount_b': 1.0}]  # shares MIMAT0
        oracle, counts = {}, {}
        for sample, group in samples[kind]:
            for e in entries:
                amount = e['amount_a'] if group in ('A', 'EQ') else e['amount_b']
                true = amount * 400 * rng.uniform(0.3, 3)
                oracle.setdefault(sample, {})[e['sequence']] = round(true)
                for k, m in enumerate(routes):
                    lost = k == 2 and e['pool_id'] == 'P3'   # one sequence the third route loses
                    counts[(m, sample, e['pool_id'])] = 0 if lost else round(true * (1 + 0.3 * k) ** (1 if group != 'B' else -1) * rng.uniform(0.8, 1.25))
        metrics = [['metric', 'oracle'] + routes]
        if kind == 'ratiometric':
            scores, _ = pool.ratiometric_metrics(counts, oracle, entries, routes, samples[kind])
            metrics += [[k, str(scores['oracle'][k])] + [str(scores[m][k]) for m in routes] for k in ('median_abs_error', 'called')]
        else:
            metrics += [['within_2fold', ''] + ['0.9', '0.8', '0.7']]
        project = summary_project(root, name, dict(name=name + '_pool', kind='pool', pool=kind, libprepkit=kit, methods=routes), metrics,
                                  samples=[POOL_SAMPLES] + [[s, g, 'Lab1', '1000'] for s, g in samples[kind]])
        pool.write_pool(project / 'benchmark/pool.tsv', [[e['pool_id'], e['sequence'], e['group'], ','.join(e['mature_ids']),
                                                          '{:g}'.format(e['amount_a']), '{:g}'.format(e['amount_b'])] for e in entries])
        rows = pool.per_sequence(counts, oracle, entries, routes, [s for s, _ in samples[kind]], {})
        write(project / 'benchmark/per_sequence.tsv', '\t'.join(pool.PER_SEQUENCE + routes) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
        made.append(project)
    def stratum(key):   # the lowest stratum empty, as at about 1M reads per sample; errors falling with abundance, replicates below
        metric, name = key.rsplit('.', 1)
        if name == 'cpm_0-1':
            return ['', '', '']
        if metric in ('pairs', 'replicate_pairs'):
            return ['250'] * 3
        error = 0.2 + 0.6 / (1 + abundance.NAMES.index(name))
        return ['{:.3f}'.format((error + 0.05 * j) * (0.6 if metric == 'replicate_error' else 1)) for j in range(3)]
    values = {k: stratum(k) for k in mixture.abundance_keys()}
    made.append(summary_project(root, 'mix', dict(name='mixture_set', kind='mixture', libprepkit='Kit A', methods=routes),
                                [['metric'] + routes, ['linearity_error', '0.3', '0.35', '0.4']] + [[k] + v for k, v in values.items()],
                                samples=[['sample', 'reads'], ['M1', ''], ['M2', '']]))
    bio_samples = [['sample', 'library', 'group', 'lane', 'runs', 'reads'], ['G1', 'G1', 'g', 'merged', 'SRR1', '100'],
                   ['G2', 'G2', 'g', 'merged', 'SRR2', '100']]
    bio = summary_project(root, 'bio', dict(name='plasma', kind='biological', libprepkit='Kit A', methods=routes),
                          [['metric'] + routes, ['detected', '350', '410', '290']], samples=bio_samples)
    common = [(m, s, 'miR-{}'.format(i), 'MIMAT{}'.format(i), 20 + i * 10 * (1 + 0.4 * k) * rng.uniform(0.7, 1.4))
              for k, m in enumerate(routes) for s in ('G1', 'G2') for i in range(30)]
    pairs = biological.agreement(common, routes, ['G1', 'G2'])
    keys = list(next(iter(pairs.values())))
    write(bio / 'benchmark/agreement.tsv', '\t'.join(['method_a', 'method_b'] + keys) + '\n' + ''.join(
        '\t'.join([a, b] + [str(v[k]) for k in keys]) + '\n' for (a, b), v in pairs.items()))
    made.append(bio)
    made.append(summary_project(root, 'ko', dict(name='knockout_cells', kind='biological', libprepkit='Kit A', methods=routes),
                                [['metric'] + routes, ['detected', '300', '320', '280'], ['knockout_surviving', '12', '20', '9'],
                                 ['knockout_surviving_expected', '8', '9', '7'], ['knockout_surviving_unexpected', '4', '11', '2']], samples=bio_samples))
    for project in made:   # as the evaluation writes them: the tables before evaluation.json, its completion record (#547 review)
        record = (project / 'benchmark/evaluation.json').stat().st_mtime_ns
        for name in ('per_sequence.tsv', 'pool.tsv', 'samples.tsv', 'agreement.tsv'):
            if (project / 'benchmark' / name).is_file():
                os.utime(project / 'benchmark' / name, ns=(record - 10**9, record - 10**9))
    return made


def section_of(page, title):
    """The HTML of a page's section, from its heading to the next one."""
    start = page.index('<h2>{}</h2>'.format(title))
    end = page.find('<h2>', start + 1)
    return page[start:end if end > 0 else len(page)]


def test_summary_html_has_one_figure_per_section(tmp_path):
    """#534: each section of the HTML page has its figure, after its projects' list and before their compact tables:
    synthetic seeds, equal-amount pools per kit, set-ratio pools per route, the mixture by stratum, biological detection
    and agreement, and knockouts; the set-ratio figure's ratios are the evaluation's; Markdown has none."""
    pytest.importorskip('matplotlib')
    import figures
    import overview
    import summary
    projects = figure_projects(tmp_path / 'projects')
    out = tmp_path / 'out'
    out.mkdir()
    summary.write(projects, out / 'summary.html')
    page = (out / 'summary.html').read_text()
    expected = {'Synthetic data': ['Synthetic data per seed'], 'Equal-amount pools (equimolar)': ['Equal-amount pools per sequence'],
                'Set-ratio pools (ratiometric)': ['Set-ratio pools: observed against designed'], 'Tissue mixture': ['Tissue mixture by abundance'],
                'Biological samples and knockouts': ['Biological samples: detection and agreement', 'Knockouts: miRNAs that survive']}
    for title, names in expected.items():
        section = section_of(page, title)
        assert [section.count('<figure class="section"><img src="data:image/png;base64,') for _ in names] == [len(names)] * len(names)
        assert all('alt="{}"'.format(name) in section for name in names)
        assert section.index('<figure class="section">') < section.index('<table class="compact">')   # before the projects' tables
    assert page.count('<figure class="section">') == 6
    # the set-ratio figure scores the counts of per_sequence.tsv as the evaluation did: its error is metrics.tsv's
    ratio = overview.Project(projects[5])
    designed, observed = figures.ratiometric_ratios(ratio)
    for row in ('oracle', 'unitas', 'mirge3', 'tesmall'):
        error = pool.ratio_scores([(observed[row][i], designed[i]) for i in observed[row]])['median_abs_error']
        assert error == pytest.approx(ratio.value('median_abs_error', row), abs=1e-4)
    assert len(designed) == 29 and not {'S0', 'P0'} & set(designed)   # the shifted sequence and the exact one sharing its miRNA are not scored
    built = figures.sections(projects, {p.name: ('one', i + 1) for i, p in enumerate(projects[:3])})
    assert 'Data: `synthetic_set`' in built['synthetic'][0][2] and 'Data: `eqA_pool`, `eqB_pool`' in built['equimolar'][0][2]
    summary.write(projects, out / 'summary.md')
    assert 'data:image' not in (out / 'summary.md').read_text()


def test_section_figures_read_only_inputs_of_a_completed_evaluation(tmp_path):
    """#547 review: a figure input newer than evaluation.json (an evaluation that did not complete) or a per_sequence.tsv
    with a sample missing rows is not read; the figure is left out."""
    import figures
    import overview
    projects = figure_projects(tmp_path / 'projects')
    names = [p.name for p in projects]
    ratio, bio = (overview.Project(projects[names.index(n)]) for n in ('ratio', 'bio'))
    assert figures.ratiometric_ratios(ratio) is not None and figures.agreement(bio)
    for project, name in ((ratio, 'per_sequence.tsv'), (bio, 'agreement.tsv')):
        record = (project.bench / 'evaluation.json').stat().st_mtime_ns
        os.utime(project.bench / name, ns=(record + 10**9, record + 10**9))   # rewritten after the completion record
    assert figures.ratiometric_ratios(ratio) is None and figures.agreement(bio) == {}
    record = (ratio.bench / 'evaluation.json').stat().st_mtime_ns
    path = ratio.bench / 'per_sequence.tsv'
    lines = path.read_text().splitlines()
    path.write_text('\n'.join(lines[:-1]) + '\n')   # the last sample one row short
    os.utime(path, ns=(record, record))
    assert figures.per_sequence(ratio) is None and figures.ratiometric_ratios(ratio) is None


def test_summary_section_figures_are_left_out_without_their_data(tmp_path):
    """#534: a section figure needs its data: without per_sequence.tsv no pool figure, without agreement.tsv the
    biological figure shows detection alone, without the key metrics no synthetic figure, without the strata no mixture
    figure, without knockout metrics no knockout figure; the sections and the page render with what is left."""
    pytest.importorskip('matplotlib')
    import evaluation
    import figures
    import overview
    import summary
    projects = figure_projects(tmp_path / 'projects')
    names = [p.name for p in projects]
    for project in projects[3:6]:
        (project / 'benchmark/per_sequence.tsv').unlink()
    (projects[names.index('bio')] / 'benchmark/agreement.tsv').unlink()
    dropped = {'syn': ('recovered', 'precision', 'exact'), 'mix': ('linearity_error.',), 'ko': ('knockout_',)}
    for project in projects:   # evaluated without the metrics a figure draws
        prefixes = dropped.get(project.name.rstrip('123'))
        if prefixes:
            rows = [line.split('\t') for line in (project / 'benchmark/metrics.tsv').read_text().splitlines()]
            rows = [rows[0]] + [r for r in rows[1:] if not r[0].startswith(prefixes)] + [['misassigned'] + ['0'] * (len(rows[0]) - 1)]
            evaluation.publish(project / 'benchmark', rows[0], rows[1:], ['# x'], None)
    built = figures.sections(projects)
    assert sorted(built) == ['biological'] and [t for t, _, _ in built['biological']] == ['Biological samples: detection']   # no heatmap: detection only
    assert 'heatmap' not in built['biological'][0][2] and 'right,' not in built['biological'][0][2]
    assert figures.agreement(overview.Project(projects[names.index('bio')])) == {}
    assert figures.ratiometric_ratios(overview.Project(projects[names.index('ratio')])) is None
    out = tmp_path / 'out'
    out.mkdir()
    summary.write(projects, out / 'summary.html')
    page = (out / 'summary.html').read_text()
    assert page.count('<figure class="section">') == 1
    for title in ('Synthetic data', 'Equal-amount pools (equimolar)', 'Set-ratio pools (ratiometric)', 'Tissue mixture'):
        assert '<figure class="section">' not in section_of(page, title)   # the section is there, without a figure


def test_summary_section_figures_leave_out_routes_run_in_none_of_their_projects(tmp_path, monkeypatch):
    """#534: a route declared but run in none of a figure's projects has no row or panel in it (as the overview's idle
    routes are one line); a route run in some of them shows its state where it was not run."""
    pytest.importorskip('matplotlib')
    import evaluation
    import figures
    projects = figure_projects(tmp_path / 'projects')
    for project in projects:   # mirflowz declared everywhere, never run; tesmall stopped in the knockout only
        rows = [line.split('\t') for line in (project / 'benchmark/metrics.tsv').read_text().splitlines()]
        stopped = ['tesmall'] if project.name == 'ko' else []
        keep = [i for i, c in enumerate(rows[0]) if c not in stopped]
        states = ''.join('{}\tevaluated\t\n'.format(c) for c in rows[0][1:] if c not in stopped + ['oracle', 'truth'])
        states += ''.join('{}\tstopped\tchecks failed\n'.format(c) for c in stopped) + 'mirflowz\tnot run\tnot selected\n'
        rows = [[r[i] for i in keep] for r in rows]
        evaluation.publish(project / 'benchmark', rows[0], rows[1:], ['# x'], None, {'routes.tsv': 'route\tstate\treason\n' + states})
    labelled, states = set(), []
    monkeypatch.setattr(figures, 'label', lambda route: labelled.add(route) or route)
    monkeypatch.setattr(figures, 'state', lambda ax, project, route, i: states.append((project.path.name, route, project.status.get(route))))
    built = figures.sections(projects)
    assert sum(len(v) for v in built.values()) == 6
    assert 'mirflowz' not in labelled and {'unitas', 'mirge3', 'tesmall'} <= labelled
    assert set(states) == {('ko', 'tesmall', 'stopped')}   # its row in the knockout and detection figures says so
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(8, 3))   # a subtitle wraps to its panel, not into the next one
    text = figures.wrap(axes[0], 'a_pool_with_a_long_dataset_name: 387 sequences, each the median over the samples')
    assert '\n' in text and max(map(len, text.split('\n'))) * 8.2 * 0.6 <= axes[0].get_position().width * 8 * 72
    plt.close(fig)


def test_summary_set_ratio_figure_keeps_its_panels_large_with_two_pools(tmp_path, monkeypatch):
    """#534: two set-ratio pools are a block of rows each under their kit, the panels about as wide as a quarter of the
    page (not squeezed by the headings), titled by route alone."""
    pytest.importorskip('matplotlib')
    import shutil
    import figures
    import overview
    projects = figure_projects(tmp_path / 'projects')
    second = tmp_path / 'projects/ratio_b'
    shutil.copytree(projects[5], second)
    spec = yaml.safe_load((second / 'benchmark/dataset.yaml').read_text())
    write(second / 'benchmark/dataset.yaml', yaml.safe_dump(dict(spec, name='ratio_pool_b', libprepkit='Kit B')))
    kept = []
    monkeypatch.setattr(figures, 'encoded', lambda fig: kept.append(fig) or '')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with plt.rc_context(figures.STYLE):
        made = figures.ratiometric_figure([overview.Project(p) for p in (projects[5], second)], ['unitas', 'mirge3', 'tesmall'])
    assert made and len(kept) == 1
    fig = kept[0]
    fig.canvas.draw()
    panels = [ax for sub in fig.subfigs for ax in sub.axes if ax.get_visible()]
    assert len(panels) == 6 and [ax.get_title(loc='left') for ax in panels[:3]] == ['UNITAS', 'miRge3', 'TEsmall']
    assert [sub._suptitle.get_text() for sub in fig.subfigs] == ['Kit A · ratio_pool', 'Kit B · ratio_pool_b']
    assert min(ax.get_window_extent().width for ax in panels) / fig.dpi > 1.8   # inches; squeezed panels were a fraction of that
    plt.close(fig)


def test_summary_across_kinds_and_method_sets(tmp_path):
    projects = summary_projects(tmp_path / 'projects')
    before = sorted((p, p.stat().st_mtime_ns) for project in projects for p in project.rglob('*'))
    output = tmp_path / 'out/summary.md'
    output.parent.mkdir()
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects'] + [str(p) for p in projects] +
                            ['--output', str(output)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert sorted((p, p.stat().st_mtime_ns) for project in projects for p in project.rglob('*')) == before   # nothing written into the projects
    text = output.read_text()
    assert [line for line in text.splitlines() if line.startswith('## ')] == [
        '## Overview', '## Synthetic data', '## Equal-amount pools (equimolar)', '## Set-ratio pools (ratiometric)',
        '## Biological samples and knockouts']
    # per section its projects, then per project a compact table: headline metrics as rows, routes as columns (#534)
    assert '| project | dataset | kit | samples | reads processed | reads per sample |' in text
    assert '| [syn](../projects/syn/benchmark/report.md) | synthetic_set | Kit A | 2 | 100 |  |' in text
    # synthetic: headline metrics only (misassigned is in the report), one a route lacks is an empty cell
    assert ('| [syn](../projects/syn/benchmark/report.md) | UNITAS | TEsmall |\n|---|---|---|\n'
            '| recovered: share of true reads on the right miRNA | 1 | 0.9 |\n| exact: share of counts exactly right | 1 |  |\n') in text
    assert 'misassigned:' not in text
    # equimolar: routes in order of appearance, the oracle only where a headline metric has its value, reads empty without a record
    assert '| [eq3](../projects/eq3/benchmark/report.md) | eq_pool | Kit A | 2 | 2,000,000 | 1,000,000 |' in text
    assert '| [eq2](../projects/eq2/benchmark/report.md) | eq_pool_b | Kit B | 2 |  |  |' in text
    assert ('| [eq3](../projects/eq3/benchmark/report.md) | UNITAS | miRge3 | mirflowz |\n|---|---|---|---|\n'
            '| within_2fold: share within 2-fold of the exact-match count | 0.77 | 0.76 | 0.74 |\n') in text
    assert ('| [eq2](../projects/eq2/benchmark/report.md) | UNITAS | miRge3 |\n|---|---|---|\n'
            '| within_2fold: share within 2-fold of the exact-match count | 0.86 | 0.85 |\n') in text
    assert '| called: designed 2-fold changes seen 2-fold in their direction | 0.88 | 0.89 |\n| false_calls: designed under 2-fold apart, seen 2-fold | 0.05 | 0.06 |' in text
    # biological: three significant figures, halves rounded up, counts in full with thousands separators
    assert '| [bio_lanes](../projects/bio_lanes/benchmark/report.md) | plasma | Kit A | 3 lanes of 2 samples | 300 | 100 |' in text
    assert ('| detected: miRNAs with 10+ reads (median per sample) | 582 | 641 | 436 |\n'
            '| mirna_reads: miRNA reads (median per sample) | 2,970,000 | 2,860,000 | 2,860,000 |') in text
    assert '## At matched depth' not in text   # no project with a depth series


def test_summary_compact_tables_have_headline_metrics_per_route_without_intervals(tmp_path):
    """#534: per project a compact table, its section's headline metrics as rows and its routes as columns by their names,
    three significant figures without the intervals; a metric no route has is left out, a route not run here shows its
    state when it ran in another project of the section; the wide HTML tables keep their first column in view."""
    import evaluation
    import overview
    import summary
    for kind, _, keys, _ in summary.SECTIONS:   # the headline metrics are of each kind's listed metrics
        assert {k for k, _ in summary.HEADLINE[kind]} <= set(keys) and 3 <= len(summary.HEADLINE[kind]) <= 5
    routes = ['unitas', 'mirge3', 'tesmall', 'tinyrna', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner']
    samples = [['sample', 'library', 'group', 'lane', 'runs', 'reads'], ['G1', 'G1', 'g', 'merged', 'SRR1', '100'], ['G2', 'G2', 'g', 'merged', 'SRR2', '100']]
    spec = dict(libprepkit='Kit A', kind='biological', methods=routes)
    metrics = [['metric'] + routes, ['detected', '412.5', '455.25', '301', '299.5', '410', '320', '388'],
               ['mirna_reads', '1234567', '1199999', '987654', '980001', '1230000', '991000', '1100000'],
               ['top10_share', '0.5', '0.5', '0.5', '0.5', '0.5', '0.5', '0.5'], ['voom_null_p05'] + [''] * 7]
    wide = summary_project(tmp_path / 'projects', 'wide', dict(spec, name='set_a'), metrics, samples=samples)
    evaluation.publish(wide / 'benchmark', metrics[0], metrics[1:], ['# set_a'], 200,
                       {'metrics_ci.tsv': 'metric\trow\tvalue\tlow\thigh\ndetected\tunitas\t412.5\t400\t425\n'})
    short = [[row[0]] + row[1:5] + row[6:] for row in metrics]   # nf-core/smrnaseq not run here
    narrow = summary_project(tmp_path / 'projects', 'narrow', dict(spec, name='set_b'), short, samples=samples)
    evaluation.publish(narrow / 'benchmark', short[0], short[1:], ['# set_b'], 200,
                       {'routes.tsv': 'route\tstate\treason\nsmrnaseq\tnot run\tnot selected at prepare\n'})
    text = summary.write([wide, narrow], tmp_path / 'summary.md').read_text()
    names = ' | '.join(overview.route_name(r) for r in routes)
    assert names == 'UNITAS | miRge3 | TEsmall | tiny-count | nf-core/smrnaseq | biocore HTSeq | biocore miraligner'
    assert ('| [wide](projects/wide/benchmark/report.md) | ' + names + ' |\n|---|---|---|---|---|---|---|---|\n'
            '| detected: miRNAs with 10+ reads (median per sample) | 413 | 455 | 301 | 300 | 410 | 320 | 388 |\n'
            '| mirna_reads: miRNA reads (median per sample) | 1,230,000 | 1,200,000 | 988,000 | 980,000 | 1,230,000 | 991,000 | 1,100,000 |\n\n') in text
    assert '| detected: miRNAs with 10+ reads (median per sample) | 413 | 455 | 301 | 300 | not run | 320 | 388 |' in text
    assert '400–425' not in text and 'top10_share:' not in text and 'voom_null_p05:' not in text   # intervals and other metrics stay in the reports
    assert summary.significant('0.00012345') == '0.000123' and summary.significant('2.0 (2–2)') == '2' and summary.significant('nan') == 'nan'
    # #545 review: a headline row whose cells are all nan (e.g. a correlation over one sequence) is left out
    routes, lines = summary.compact({'values': {('within_2fold', 'a'): '0.9', ('spearman_vs_oracle', 'a'): 'nan', ('cv', 'a'): 'not run'}},
                                    [('within_2fold', 'w', ['a']), ('spearman_vs_oracle', 's', ['a']), ('cv', 'c', ['a'])])
    assert [k for k, _, _ in lines] == ['within_2fold'] and routes == ['a']
    page = summary.write([wide, narrow], tmp_path / 'summary.html').read_text()
    assert ('<th><a href="projects/wide/benchmark/report.md">wide</a></th><th>UNITAS</th><th>miRge3</th>' in page
            and '<td><code>detected</code>: miRNAs with 10+ reads (median per sample)</td><td class="num">413</td>' in page)
    assert 'table thead tr:first-child th:first-child { background: var(--head)' in page   # the corner of a wide table stays in view
    assert summary.plain('Each series (`benchmark.py depth`, #409) here.') == 'Each series (`benchmark.py depth`) here.'


def test_summary_shows_projects_with_a_depth_series_at_matched_depths(tmp_path):
    """#519: each project's depth (reads per sample) in its section, and the projects with a depth series (depth.tsv)
    at matched depths of its ladder: miRNAs detected with at least 10 reads and the miRNA reads, the evaluated routes only."""
    projects = summary_projects(tmp_path / 'projects')
    merged = next(p for p in projects if p.name == 'bio_merged')
    rows = [('unitas', '500k', 'detected_10', '100'), ('unitas', '1M', 'detected_10', '150'), ('unitas', '1M', 'mirna_reads', '270000'),
            ('mirge3', '1M', 'detected_10', '160'), ('mirge3', '1M', 'mirna_reads', '250000'), ('unitas', '1M', 'replicate_cv', '0.2'),
            ('unitas', 'full', 'detected_10', '581.5'), ('unitas', 'full', 'mirna_reads', '2966861'),
            ('mirge3', 'full', 'detected_10', '640.5'), ('mirge3', 'full', 'mirna_reads', '2858766'),
            ('mirflowz', 'full', 'detected_10', '435.5'), ('mirflowz', 'full', 'mirna_reads', '2861471'),
            ('tesmall', 'full', 'detected_10', '1'), ('tesmall', 'full', 'mirna_reads', '1')]   # tesmall: not evaluated here
    write(merged / 'benchmark/depth/depth.tsv', 'method\tdepth\tmetric\tvalue\n' + ''.join('\t'.join(r) + '\n' for r in rows))
    # a series from another evaluation (its full depth's detection differs from the evaluation's) is not shown (#537 review)
    stale = [r if r[1:3] != ('full', 'detected_10') or r[0] != 'unitas' else ('unitas', 'full', 'detected_10', '999') for r in rows]
    write(merged / 'benchmark/depth/depth.tsv', 'method\tdepth\tmetric\tvalue\n' + ''.join('\t'.join(r) + '\n' for r in stale))
    benchmark.summarizer.write(projects, tmp_path / 'stale.md')
    assert '## At matched depth' not in (tmp_path / 'stale.md').read_text()
    write(merged / 'benchmark/depth/depth.tsv', 'method\tdepth\tmetric\tvalue\n' + ''.join('\t'.join(r) + '\n' for r in rows))
    for name in ('summary.md', 'summary.html'):
        benchmark.summarizer.write(projects, tmp_path / name)
    text = (tmp_path / 'summary.md').read_text()
    section = text[text.index('## At matched depth'):]
    assert '| project | depth | UNITAS | miRge3 | mirflowz |' in section and 'TEsmall' not in section
    assert '| 1M | 150 (0.27M) | 160 (0.25M) |  |' in section and '500k' not in section   # 500k is not a matched depth
    assert '| full (150 per sample) | 581.5 (3M) | 640.5 (2.9M) | 435.5 (2.9M) |' in section
    html_text = (tmp_path / 'summary.html').read_text()
    assert '<h2>At matched depth</h2>' in html_text and '<td class="num">150 (0.27M)</td>' in html_text


def test_summary_opens_with_curated_findings_checked_against_the_evaluations(tmp_path):
    """#534: findings from a file, first on the page, each cited value shown as the evaluations hold it now; a value moved
    beyond its written precision marks the finding stale, a project not in the summary leaves it unchecked."""
    import findings
    import summary
    assert findings.tolerance(0.153) == pytest.approx(0.0005) and findings.tolerance(763) == 0.5 and findings.tolerance(581.5) == pytest.approx(0.05)
    projects = summary_projects(tmp_path / 'projects')
    path = write(tmp_path / 'findings.yaml', yaml.safe_dump({'findings': [
        {'claim': 'mirge3 detects more miRNAs than unitas in plasma.', 'see': 'Biological samples', 'caveat': 'One plasma set.',
         'evidence': [{'project': 'bio_merged', 'metric': 'detected', 'route': 'mirge3', 'value': 640.5},
                      {'project': 'bio_merged', 'metric': 'detected', 'route': 'unitas', 'value': 581.5}]},
        {'claim': 'An old reading.', 'evidence': [{'project': 'bio_merged', 'metric': 'detected', 'route': 'unitas', 'value': 600}]},
        {'claim': 'From a project left out.', 'evidence': [{'project': 'elsewhere', 'metric': 'detected', 'route': 'unitas', 'value': 1}]}]}))
    out = summary.write(projects, tmp_path / 'summary.md', path)
    text = out.read_text()
    assert text.index('## Findings') < text.index('## Overview')
    assert '1. **mirge3 detects more miRNAs than unitas in plasma.**' in text and 'See: Biological samples.' in text and 'Caveat: One plasma set.' in text
    assert 'miRge3 detected (bio_merged): 640.5; UNITAS detected (bio_merged): 581.5.' in text   # the routes by their names (#534)
    assert '2. **An old reading.** (stale: a cited value has moved)' in text and 'UNITAS detected (bio_merged): 581.5 [written as 600]' in text
    assert '3. **From a project left out.** (unchecked: a cited value is not in this summary)' in text
    page = summary.write(projects, tmp_path / 'summary.html', path).read_text()
    assert '<section class="findings"><h2>Findings</h2>' in page and '<li class="finding stale">' in page
    with pytest.raises(ValueError, match='is the findings file'):
        summary.write(projects, tmp_path / 'findings.md', write(tmp_path / 'findings.md', yaml.safe_dump({'findings': [
            {'claim': 'x', 'evidence': [{'project': 'bio_merged', 'metric': 'detected', 'route': 'unitas', 'value': 581.5}]}]})))
    for bad, message in (({'findings': []}, 'needs `findings`'), ({'findings': [{'claim': 'x'}]}, 'needs `evidence`'),
                         ({'findings': [{'claim': 'x', 'evidence': [{'project': 'p', 'metric': 'm', 'route': 'r'}]}]}, 'numeric value'),
                         ({'findings': [{'claim': 'x', 'colour': 'red', 'evidence': []}]}, 'takes claim')):
        with pytest.raises(ValueError, match=message):
            findings.read(write(tmp_path / 'bad.yaml', yaml.safe_dump(bad)))


def test_findings_keep_the_written_precision_and_count_only_values_that_exist(tmp_path):
    """#542 review: a citation's precision is the text it was written as (0.80, scientific notation); a non-finite value
    is not a value (a citation of one is refused, an evaluation's nan leaves the finding unchecked); a depth value counts
    only from a series of the evaluation now."""
    import findings
    import summary
    cited = findings.read(write(tmp_path / 'f.yaml', 'findings:\n  - claim: x\n    evidence:\n'
                                '      - {project: bio_merged, metric: detected, route: unitas, value: 0.80}\n'
                                '      - {project: bio_merged, metric: detected, route: unitas, value: 5.82e+2}\n'))
    first, second = (e['value'] for e in cited[0]['evidence'])
    assert findings.tolerance(first) == pytest.approx(0.005) and '{}'.format(first) == '0.80'
    assert findings.tolerance(second) == pytest.approx(0.5) and findings.tolerance(1.0e-06) == pytest.approx(5e-07)
    assert findings.tolerance(findings.read(write(tmp_path / 'g.yaml', 'findings:\n  - claim: x\n    evidence:\n'
                              '      - {project: p, metric: m, route: r, value: 1.0e-06}\n'))[0]['evidence'][0]['value']) == pytest.approx(5e-08)
    row = {'project': 'p', 'values': {('m', 'a'): '0.82', ('n', 'a'): 'nan'}, 'depth': {('1M', 'a'): {'detected_10': '5'}}}
    sections = [(None, None, None, [row])]
    check = lambda value, metric='m', depth=None, current=lambda row: True: findings.check(
        [{'claim': 'x', 'evidence': [dict({'project': 'p', 'metric': metric, 'route': 'a', 'value': value}, **({'depth': depth} if depth else {}))]}],
        sections, current)[0][1]
    assert check(findings.Written(0.8, '0.80')) == findings.STALE and check(findings.Written(0.8, '0.8')) == findings.CURRENT
    assert check(0.5, 'n') == findings.UNCHECKED and findings.number('nan') is None
    assert check(5, 'detected_10', '1M') == findings.CURRENT and check(5, 'detected_10', '1M', lambda row: False) == findings.UNCHECKED
    with pytest.raises(ValueError, match='finite numeric value'):
        findings.read(write(tmp_path / 'nan.yaml', 'findings:\n  - claim: x\n    evidence:\n      - {project: p, metric: m, route: r, value: .nan}\n'))
    assert summary.current_depth({'values': {('detected', 'a'): '6'}, 'depth': {('full', 'a'): {'detected_10': '5'}}}) is False


def test_summary_reads_without_issue_numbers_and_says_what_the_overview_shows():
    """#534: reader-facing text without issue numbers; per route, its good and poor columns; a route with no value in any
    column is one line, not a row."""
    import summary
    assert summary.plain('Decoys (#412 PR 2, `x`): a (#527: limma-voom) and #449, b (#453).') == 'Decoys (`x`): a (limma-voom) and b.'
    import overview
    cols = [('Synthetic', 'share right', overview.UP, 0.9, 0.8, '{:.2f}'), ('Pools', 'error,', overview.DOWN, 1.0, 1.2, '{:.2f}')]
    cells = {('a', 0): ('0.95', overview.GOOD), ('a', 1): ('1.30', overview.POOR), ('b', 0): ('0.85', overview.INTERMEDIATE),
             ('b', 1): ('0.90', overview.GOOD), ('c', 0): ('not run', 'not run'), ('c', 1): ('not run', 'not run')}
    view = (['a', 'b', 'c'], cols, cells, None)
    named = (['tinyrna'], cols, {('tinyrna', 0): ('0.95', overview.GOOD), ('tinyrna', 1): ('1.30', overview.POOR)}, None)
    assert '| tiny-count | 0.95 ✓ | 1.30 ✗ |' in summary.overview_markdown(named) and any(   # the route by its name (#534)
        line.startswith('- **tiny-count**') for line in summary.overview_markdown(named))
    assert '<th class="route">tiny-count</th>' in ''.join(summary.overview_html(named)) and '<li><b>tiny-count</b>' in ''.join(summary.overview_html(named))
    assert overview.idle_routes(view) == ['c']
    assert overview.strengths(view) == [('a', ['Synthetic: share right'], ['Pools: error,']), ('b', ['Pools: error,'], [])]
    assert overview.cutoff(cols[0]) == '≥0.90 / <0.80' and overview.cutoff(cols[1]) == '≤1.00 / >1.20'
    lines = summary.overview_markdown(view)
    assert '- **a**: poor on Pools: error,; good on 1 of 2 columns.' in lines and '- **b**: no poor column; good on 1 of 2 columns.' in lines
    assert '| a | 0.95 ✓ | 1.30 ✗ |' in lines
    assert 'Declared but not run: c.' in lines and not any(line.startswith('| c |') for line in lines)
    # #542 review: a value in a uniform column is a value; a route stopped is not called not run
    assert overview.idle_routes(view + ([(cols[0], overview.GOOD, {'c': '0.99'})],)) == []
    assert overview.idle_text({'a': {'not run'}, 'b': {'stopped'}, 'c': {'stopped', 'not run'}, 'd': set()}) == \
        'Declared but not run: a, d. Stopped (a check before scoring failed): b. Not run or stopped: c.'
    # the trade-off sentence names only routes whose bins show both sides
    pools = (overview.KIND_NAMES['equimolar'], 'within 2-fold', overview.UP, 0.95, 0.8, '{:.2f}')
    syn = ('Synthetic (2 sets)', 'right', overview.UP, 0.97, 0.9, '{:.2f}')
    bins = {'unitas': (overview.POOR, overview.GOOD), 'mirge3': (overview.POOR, overview.INTERMEDIATE), 'tesmall': (overview.GOOD, overview.POOR),
            'tinyrna': (overview.INTERMEDIATE, overview.POOR)}
    trade = (list(bins), [pools, syn], {(r, j): ('x', b[j]) for r, b in bins.items() for j in (0, 1)}, None)
    assert overview.trade_offs(trade) == ['Routes that count reads with a non-templated tail or an error on their miRNA (UNITAS) are far from '
                                          'the exact-match reference on the equal-amount pools but near the truth on the synthetic sets; the '
                                          'exact-match genome routes (TEsmall) are the reverse.']
    assert overview.trade_offs((['mirge3', 'tinyrna'], [pools, syn], {k: v for k, v in trade[2].items() if k[0] in ('mirge3', 'tinyrna')}, None)) == []
    assert summary.analysis_uniform((None, None, None, [('real data: null p ≤ 0.05', '0.050', 'bio_a, bio_b')]), str) == \
        ['', 'The same in every row: real data: null p ≤ 0.05 0.050 (projects: bio_a, bio_b).']


def test_overview_bins_values_by_fixed_cut_offs_and_takes_columns_from_what_projects_hold(tmp_path):
    """#338: the summary's overview, one row per route and one column per criterion, each cell binned by fixed
    cut-offs; good is inclusive and poor strict in both directions; a column only where a project holds its metric."""
    import overview
    import summary
    assert [overview.bin_of(v, overview.UP, 0.95, 0.80) for v in (0.95, 0.9499, 0.80, 0.7999)] == ['good', 'intermediate', 'intermediate', 'poor']
    assert [overview.bin_of(v, overview.DOWN, 1.05, 1.20) for v in (1.05, 1.0501, 1.20, 1.2001)] == ['good', 'intermediate', 'intermediate', 'poor']
    assert overview.kit_label('Bioo Scientific NEXTflex Small RNA-Seq Kit v3') == 'NEXTflex v3'
    projects = summary_projects(tmp_path)
    view = overview.build(projects)
    routes, cols, cells, used, uniform = view
    # only the equimolar pools hold an overview metric here (within_2fold), one column per kit; in each, every route has one
    # bin, so neither separates routes: both go to the line below the table (#534)
    assert cols == [] and [(c[0], c[1], b) for c, b, _ in uniform] == [
        ('Equal-amount pools', 'share within 2-fold of exact matches (Kit A)', 'poor'), ('Equal-amount pools', 'share within 2-fold of exact matches (Kit B)', 'intermediate')]
    assert uniform[0][2] == {'unitas': '0.77', 'mirge3': '0.76', 'mirflowz': '0.74'} and routes[:3] == ['unitas', 'tesmall', 'mirge3']
    text = summary.markdown(summary.summarize(projects, tmp_path), view)
    assert 'No route differs on: Equal-amount pools: share within 2-fold of exact matches (Kit A) (poor; UNITAS 0.77, miRge3 0.76, mirflowz 0.74)' in text
    page = summary.html_page(summary.summarize(projects, tmp_path), view)
    assert 'No route differs on: Equal-amount pools' in page and '<table class="overview">' not in page
    # a value whose interval (or range over the sets) reaches another bin is unclear, not binned (#534)
    assert overview.binned('0.96', '{:.2f}', overview.UP, 0.95, 0.80) == 'good'
    assert overview.binned('0.96', '{:.2f}', overview.UP, 0.95, 0.80, (0.94, 0.97)) == 'unclear'
    assert overview.binned('0.70', '{:.2f}', overview.UP, 0.95, 0.80, (0.60, 0.79)) == 'poor'

    class One:
        def __init__(self, v, ci=None):
            self.v, self.intervals = v, {('m', 'a'): (v, *ci)} if ci else {}
        def value(self, metric, route):
            return self.v
    assert overview.mean_metric([One(0.9, (0.85, 0.95))], 'm').spread(['a']) == {'a': (0.85, 0.95)}   # one project: its interval
    assert overview.mean_metric([One(0.9), One(0.8)], 'm').spread(['a']) == {'a': (0.8, 0.9)}          # several: their range
    # #542 review: the projects with a value count, the spread's bounds are not rounded onto a cut-off, and the pool ratio and
    # null columns have a range over their projects too
    assert overview.mean_metric([One(0.9, (0.85, 0.95)), One(None)], 'm').spread(['a']) == {'a': (0.85, 0.95)}
    assert overview.binned('0.96', '{:.2f}', overview.UP, 0.95, 0.80, (0.946, 0.970)) == 'unclear'
    ranged = overview.per_project([One(0.04), One(0.09)], lambda p, r: p.v, lambda v: max(0.0, v - 0.05))
    assert ranged(['a']) == {'a': pytest.approx(0.015)} and ranged.spread(['a']) == {'a': (0.0, pytest.approx(0.04))}
    assert overview.build(projects[3:4]) is None   # the ratiometric pool here has no median_abs_error: no overview


def test_overview_scores_only_what_was_measured(tmp_path):
    """#338 review: the right class averages only sources a route was scored on; the decoy column needs no class tables;
    cost leaves out a route with a quantification job missing and divides by the project's samples; a value printed at
    a cut-off is binned at it; depth strata in scientific notation are read."""
    from types import SimpleNamespace
    import figures
    import overview
    bench = tmp_path / 'p' / 'benchmark'
    bench.mkdir(parents=True)
    (bench / 'class_states.tsv').write_text('method\tclass\tstate\nunitas\trRNA\treported\n')
    (bench / 'class_truth.tsv').write_text('method\tsource\tclass\tpercent\nunitas\trRNA-refseq\trRNA\t100\n')
    one = SimpleNamespace(path=tmp_path / 'p')
    assert overview.right_class([one])(['unitas', 'mirge3']) == {'unitas': 100.0, 'mirge3': None}   # not 50: rRNA-ensembl was not scored
    (bench / 'resources.tsv').write_text('method\tkind\tstep\tsample\twall_s\tcpu_s\tmax_rss_mb\n'
                                         'unitas\tquant\tunitas\tS1\t60\t\t100\nunitas\tquant\tunitas_mirtable\t\t60\t\t100\n'
                                         'mirge3\tquant\tmirge3_quant\t\t240\t\t\nmirge3\tquant\tmirge3_counts\t\t120\t\t\n')
    minutes, gb = overview.cost(SimpleNamespace(path=tmp_path / 'p', samples=2, sample_names=['S1', 'S2']))
    assert minutes == {'mirge3': 3.0} and gb == {}   # unitas lacks S2's job; mirge3's jobs are project-wide, over 2 samples
    project = summary_project(tmp_path / 'projects', 'dec', dict(name='d', kind='synthetic', libprepkit='Kit A', methods=['unitas']),
                              [['metric', 'unitas'], ['decoy_as_mirna', '0.0200000000001']], truth=[('S01', 10)])
    routes, cols, cells, used, uniform = overview.build([project])
    assert [c[1] for c in cols] == ['share counted as miRNA'] and cells[('unitas', 0)] == ('0.020', 'intermediate')
    assert figures.stratum_bounds('seen_cpm_1e-05-1', 'seen_cpm_') == ('1e-05', '1')
    assert figures.stratum_label('seen_cpm_100+', 'seen_cpm_') == '≥100 CPM'


def test_overview_groups_the_preset_columns_and_takes_only_preset_projects(tmp_path):
    """#527, #531 and #532 reviews: the synthetic set's real changes found and the real data's false changes form one
    group, from projects whose evaluation recorded the preset; one evaluated with another analysis, or before the
    analysis was recorded, is left out, whatever its DE fits' records say now."""
    import overview
    samples = [['sample', 'library', 'group', 'lane', 'runs', 'reads'], ['G1', 'G1', 'g', 'merged', 'SRR1', '100'],
               ['G2', 'G2', 'g', 'merged', 'SRR2', '100']]
    preset = ('field\tvalue\nnormalisation\tTMMwsp factors (calcNormFactors) on the library sizes\n'
              'filter\tfilterByExpr(design = model, min.count = 10) on the library sizes\n')
    made = []
    for name, analysis in (('now', 'preset'), ('before', 'other'), ('unrecorded', None)):
        project = summary_project(tmp_path / 'projects', name, dict(name='plasma_' + name, kind='biological', libprepkit='Kit A', methods=['unitas']),
                                  [['metric', 'unitas'], ['voom_null_p05', '0.07' if name == 'now' else '0.30']], samples=samples,
                                  de_analysis=analysis)
        write(project / 'benchmark/de/null/g-1/record.tsv', preset)  # fits refreshed since: not what the metrics came from
        made.append(project)
    syn = summary_project(tmp_path / 'projects', 'syn', dict(name='s', kind='synthetic', libprepkit='Kit A', methods=['unitas'],
                                                             synthetic={'mode': 'genome'}),
                          [['metric', 'truth', 'unitas'], ['recovered', '1.0', '0.95'], ['voom_called', '0.8', '0.6']], truth=[('S01', 10)],
                          de_analysis='preset')
    routes, cols, cells, used, uniform = overview.build(made + [syn])
    assert [(c[0], c[1]) for c in cols][-2:] == [('DE under the preset', "synthetic: changes found ÷ the truth's"),
                                                 ('DE under the preset', 'real data: chance calls above the 5% expected')]
    assert cells[('unitas', len(cols) - 1)][0] == '0.020' and used[-1] == ['now']   # 0.07 above 5%; the others left out
    assert cells[('unitas', len(cols) - 2)][0] == '0.75'   # 0.6 of the truth's 0.8


def test_analysis_overview_per_test_and_normalisation(tmp_path):
    """#527: the analysis overview's rows are test × normalisation; a synthetic set's main metrics are the preset's
    (tmmwsp) and its suffixed ones the arms; real data reads imbalance.tsv's unthinned null comparisons per arm.
    #532 review: imbalance.tsv only when its record is of the evaluation now and the preset, and only its routes
    evaluated now; a project with such scores counts without DE metrics of its own; a column lists only the projects
    that gave it a value, and a column without any is left out."""
    import overview
    syn = summary_project(tmp_path / 'projects', 'syn', dict(name='s', kind='synthetic', libprepkit='Kit A', methods=['unitas', 'mirge3'],
                                                             synthetic={'mode': 'genome'}),
                          [['metric', 'truth', 'unitas', 'mirge3'], ['recovered', '1.0', '0.9', '0.8'], ['voom_called', '0.8', '0.6', '0.7'],
                           ['voom_called.workflow', '0.6', '0.4', '0.5'], ['voom_fdr', '0.0', '0.1', '0.3']], truth=[('S01', 10)],
                          de_analysis='preset')
    quiet = summary_project(tmp_path / 'projects', 'quiet', dict(name='q', kind='synthetic', libprepkit='Kit A', methods=['unitas'],
                                                                 synthetic={'mode': 'genome'}),
                            [['metric', 'truth', 'unitas'], ['recovered', '1.0', '0.9'], ['voom_called', '0.8', '0.6'], ['voom_fdr', '', '']],
                            truth=[('S01', 10)], de_analysis='preset')   # no calls: no FDR
    samples = [['sample', 'library', 'group', 'lane', 'runs', 'reads'], ['G1', 'G1', 'g', 'merged', 'SRR1', '100'],
               ['G2', 'G2', 'g', 'merged', 'SRR2', '100']]
    nulls = [(m, 'none', arm, 'null', 'voom_null_p05', v) for m, arm, v in
             (('unitas', 'workflow', '0.06'), ('mirge3', 'workflow', '0.08'), ('unitas', 'tmmwsp', '0.04'), ('mirge3', 'tmmwsp', '0.05'),
              ('gone', 'tmmwsp', '0.90'))]   # a route no longer evaluated
    bio = summary_project(tmp_path / 'projects', 'bio', dict(name='b', kind='biological', libprepkit='Kit A', methods=['unitas', 'mirge3']),
                          [['metric', 'unitas', 'mirge3'], ['voom_null_p05', '0.04', '0.05']], samples=samples, de_analysis='preset')
    imbalance_scores(bio, nulls)
    plain = summary_project(tmp_path / 'projects', 'plain', dict(name='p', kind='biological', libprepkit='Kit A', methods=['unitas']),
                            [['metric', 'unitas'], ['detected', '300']], samples=samples)   # evaluated without --de
    imbalance_scores(plain, [('unitas', 'none', 'tmmwsp', 'null', 'voom_null_p05', '0.055'), ('unitas', 'none', 'workflow', 'null', 'voom_null_p05', '0.09')])
    stale = summary_project(tmp_path / 'projects', 'stale', dict(name='t', kind='biological', libprepkit='Kit A', methods=['unitas']),
                            [['metric', 'unitas'], ['voom_null_p05', '0.30']], samples=samples, de_analysis='other')
    imbalance_scores(stale, [('unitas', 'none', 'workflow', 'null', 'voom_null_p05', '0.50')], evaluated=b'an earlier evaluation')
    other = summary_project(tmp_path / 'projects', 'older', dict(name='o', kind='biological', libprepkit='Kit A', methods=['unitas']),
                            [['metric', 'unitas'], ['detected', '300']], samples=samples)
    imbalance_scores(other, [('unitas', 'none', 'workflow', 'null', 'voom_null_p05', '0.50')], analysis='other')
    header, rows, sources, uniform = overview.analysis([syn, quiet, bio, plain, stale, other])
    assert header == ['test', 'normalisation', 'synthetic: changes called', 'synthetic: FDR', 'real data: null p ≤ 0.05']
    table = {(r[0], r[1]): r[2:] for r in rows}
    assert table[('limma-voom', 'tmmwsp')] == ['0.625', '0.200', '0.050'] and table[('limma-voom', 'workflow')] == ['0.450', '', '0.080']
    assert sources == ['syn, quiet', 'syn', 'bio, plain'] and ('edgeR exact', 'tmmwsp') not in table   # rows without any value are left out
    assert uniform == []   # every column differs between rows here
    assert overview.analysis([quiet, stale, other]) == (['test', 'normalisation', 'synthetic: changes called'], [['limma-voom', 'tmmwsp', '0.600']], ['quiet'], [])


def test_summary_figures_take_projects_by_what_they_declare_and_need_matplotlib(tmp_path, monkeypatch):
    """#338: the interval figure's panels by declaration (pools by kit, one synthetic draw: the lowest seed of the
    declaration with the most draws; mixtures numbered, not named); without matplotlib the HTML page says so and
    Markdown never has figures."""
    from types import SimpleNamespace
    import figures
    import summary

    def made(name, kind, metric, **kw):
        values = {('recovered', 'truth'): 1.0} if kind == 'synthetic' else {}
        return SimpleNamespace(path=tmp_path / name, kind=kind, pool=kw.get('pool'), kit=kw.get('kit', ''), genome=kind == 'synthetic', designed=True,
                               has=lambda m, v=values: any(k[0] == m for k in v),
                               seed=kw.get('seed'), spec={'name': kw.get('dataset', name)}, intervals={(metric, 'unitas'): (1, 0, 1)},
                               value=lambda m, r, v=values: v.get((m, r)))
    projects = [made('zz', 'pool', 'within_2fold', pool='equimolar', kit='Kit B'), made('aa', 'pool', 'within_2fold', pool='equimolar', kit='Kit A'),
                made('lone', 'synthetic', 'recovered', dataset='a_set', seed=1),
                made('s3', 'synthetic', 'recovered', dataset='genome', seed=3), made('s2', 'synthetic', 'recovered', dataset='genome', seed=2),
                made('m2', 'mixture', 'within_1_5fold'), made('m1', 'mixture', 'within_1_5fold'),
                made('ratio', 'pool', 'within_2fold', pool='ratiometric')]
    assert [(p.path.name, title) for p, _, title, _ in figures.interval_panels(projects)] == [
        ('aa', 'Equal-amount pools, Kit A'), ('zz', 'Equal-amount pools, Kit B'), ('s2', 'Synthetic (seed 2)'),
        ('m1', 'Tissue mixture (1)'), ('m2', 'Tissue mixture (2)')]   # the overview's names of the kinds (#534)
    paths = summary_projects(tmp_path / 'projects')
    out = tmp_path / 'out'
    out.mkdir()
    monkeypatch.setattr(figures, 'available', lambda: False)
    assert figures.sections(paths) is None   # the section figures (#534) too
    summary.write(paths, out / 'summary.html')
    page = (out / 'summary.html').read_text()
    assert page.count(summary.FIGURES_NOTE) == 1 and '<figure' not in page
    summary.write(paths, out / 'summary.md')
    assert summary.FIGURES_NOTE not in (out / 'summary.md').read_text() and 'Figures' not in (out / 'summary.md').read_text()


def test_summary_html_embeds_figures_of_what_projects_hold(tmp_path):
    """#338: the HTML summary's figures (intervals, null comparisons, depth), each where a project holds its data,
    embedded as PNG; none without data for them, and none from a depth series without strata and gains."""
    pytest.importorskip('matplotlib')
    import evaluation
    import figures
    import summary
    projects = summary_projects(tmp_path / 'projects')
    eq3, merged = projects[1], projects[-1]
    assert figures.build(projects) == []   # no intervals, null comparisons or depth series yet
    out = tmp_path / 'out'
    out.mkdir()
    summary.write(projects, out / 'plain.html')
    assert '<h2>Figures</h2>' not in (out / 'plain.html').read_text()
    header = ['metric', 'oracle', 'unitas', 'mirge3', 'mirflowz']
    evaluation.publish(eq3 / 'benchmark', header, [['within_2fold', '', '0.77', '0.76', '0.74']], ['# eq'], None,
                       {'metrics_ci.tsv': 'metric\trow\tvalue\tlow\thigh\nwithin_2fold\tunitas\t0.77\t0.70\t0.80\n'
                                          'within_2fold\tmirge3\t0.76\t0.72\t0.79\nwithin_2fold\tmirflowz\t0.74\t\t\n',
                        'differences.tsv': 'metric\trow_a\trow_b\tdifference\tlow\thigh\n'}, {'resamples': 10, 'seed': 1, 'skipped': 0})
    evaluation.publish(merged / 'benchmark', ['metric', 'unitas', 'mirge3', 'mirflowz'],
                       [['edger_null_p05', '0.07', '0.04', ''], ['voom_null_p05', '0.05', '0.04', '']], ['# plasma'], 300)
    depth = merged / 'benchmark' / 'depth'
    depth.mkdir()
    (depth / 'depth.tsv').write_text('method\tdepth\tmetric\tvalue\nunitas\t1M\tdetected_10\t5\nunitas\tfull\tdetected_10\t9\n')
    assert [title for title, _, _ in figures.build(projects)] == ['How sure are the results?', 'Changes called where there are none']
    rows = ['method\tdepth\tmetric\tvalue']
    for method in ('mirge3', 'unitas'):
        for label, seen, gain in (('1M', 0.4, ''), ('2M', 0.7, 30), ('full', 1.0, 12)):
            rows += ['{}\t{}\tseen_cpm_0.1-1\t{}'.format(method, label, seen), '{}\t{}\tseen_cpm_1+\t1.0'.format(method, label)]
            if gain != '':
                rows += ['{}\t{}\tgain_doubling_detected_1\t{}'.format(method, label, gain),
                         '{}\t{}\tgain_doubling_detected_10\t'.format(method, label)]   # empty: no bar
    (depth / 'depth.tsv').write_text('\n'.join(rows) + '\n')
    built = figures.build(projects)
    assert [title for title, _, _ in built] == ['How sure are the results?', 'Changes called where there are none', 'Sequencing depth: plasma']
    assert '(10 resamples)' in built[0][2] and 'Data: `eq_pool`' in built[0][2]
    assert '2 common tests' in built[1][2] and 'Data: `plasma`' in built[1][2]
    assert 'counted with UNITAS' in built[2][2]   # the first declared route the depth series has
    summary.write(projects, out / 'summary.html')
    page = (out / 'summary.html').read_text()
    assert page.count('<img src="data:image/png;base64,') == 4 and page.index('<h2>Overview</h2>') < page.index('<h2>Figures</h2>')
    assert page.count('<figure class="section">') == 1 and 'alt="Synthetic data per seed"' in page   # the biological project has no detection now
    assert not any(token in page for token in ('http', '<link', '@import'))
    summary.write(projects, out / 'summary.md')
    assert 'data:image' not in (out / 'summary.md').read_text()


def test_summary_html_is_self_contained_and_bad_inputs_fail(tmp_path):
    import summary
    projects = summary_projects(tmp_path)
    output = tmp_path / 'summary.html'
    summary.write(projects, output)
    page = output.read_text()
    assert page.startswith('<!doctype html>') and '<table class="compact">' in page and '<a href="eq3/benchmark/report.md">eq3</a>' in page
    assert not any(token in page for token in ('http', '<link', '@import'))
    assert all(src.startswith('data:image/png;base64,') for src in re.findall(r'src="([^"]*)"', page))   # figures embedded (#534)
    assert '<td class="num">0.77</td><td class="num">0.76</td><td class="num">0.74</td>' in page
    (projects[1] / 'benchmark/metrics.tsv').unlink()
    for args, message in (((projects, tmp_path / 'summary.txt'), 'must be .md or .html'),
                          ((projects, projects[0] / 'summary.md'), 'inside the project'),
                          ((projects[:1] + projects[:1], output), 'projects named alike: syn'),
                          ((projects[1:2], output), 'run `benchmark.py evaluate')):
        with pytest.raises(ValueError, match=message):
            summary.write(*args)


def test_summary_requires_matching_report_and_metrics_for_legacy_and_new_evaluations(tmp_path):
    import evaluation
    import summary
    project = summary_projects(tmp_path, published=False)[0]
    bench = project / 'benchmark'
    output = tmp_path / 'overview.md'
    summary.write([project], output)  # Pre-marker report with matching metrics.
    (bench / 'report.md').write_text('unrelated evaluation')
    with pytest.raises(ValueError, match='incomplete or inconsistent'):
        summary.write([project], output)
    evaluation.publish(bench, ['metric', 'unitas'], [['exact', '1']], ['# Report'])
    summary.write([project], output)
    (bench / 'metrics.tsv').write_text('metric\tunitas\nexact\t0\n')
    with pytest.raises(ValueError, match='incomplete or inconsistent'):
        summary.write([project], output)
    (bench / 'report.md').unlink()
    with pytest.raises(ValueError, match='incomplete or inconsistent'):
        summary.write([project], output)


def test_summary_preserves_project_files_and_resolves_relative_report_link(tmp_path):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    renamed = project.rename(project.with_name('A|B]'))
    report = renamed / 'benchmark/report.md'
    output = tmp_path / 'summary.md'
    output.hardlink_to(report)
    original = report.read_bytes()
    through = tmp_path / 'link'
    through.symlink_to(renamed / 'benchmark', target_is_directory=True)
    summary.write([through / '..'], output)
    assert report.read_bytes() == original
    assert '[A&#124;B&#93;](projects/A%7CB%5D/benchmark/report.md)' in output.read_text()
    assert not os.path.samefile(output, report)


def test_prepare_actual_short_run_and_unknown_merged_counts(tmp_path):
    import benchmark
    ext, dataset, reads = biological_dataset(tmp_path)
    spec = yaml.safe_load(dataset.read_text())
    del spec['samples'][0]['runs'][0]['reads']
    write(dataset, yaml.safe_dump(spec))
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--ext-dir', str(ext)]
    for name, args, expected in [('capped', ['--reads', '100'], str(len(reads) * 2)), ('linked', [], '')]:
        project = tmp_path / name
        subprocess.run(cmd + ['--project', str(project), *args], check=True, capture_output=True, timeout=60)
        row, = benchmark.read_tsv(project / 'benchmark/samples.tsv')
        assert row['reads'] == expected


def test_prepare_fraction_keeps_the_runs_relative_depths(tmp_path):
    """prepare --fraction copies the first fraction of each run's declared reads, so a deeper run stays deeper, where
    --reads would give every run the same number. It needs the declared reads, and excludes --reads and synthetic sets."""
    import benchmark
    ext, dataset, reads = biological_dataset(tmp_path)
    spec = yaml.safe_load(dataset.read_text())
    runs = [run for sample in spec['samples'] for run in sample['runs']]
    runs[0]['reads'], runs[1]['reads'] = 20, 10   # declared: the first run twice as deep as the second
    write(dataset, yaml.safe_dump(spec))
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--ext-dir', str(ext)]
    project = tmp_path / 'fraction'
    done = subprocess.run(cmd + ['--project', str(project), '--fraction', '0.3', '--lanes'], capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr
    assert "the first 0.3 of each run's reads" in done.stdout
    copied = sorted(int(row['reads']) for row in benchmark.read_tsv(project / 'benchmark/samples.tsv'))  # one row per lane
    assert copied == [3, 6], copied   # 0.3 x 10 and 0.3 x 20
    for args, message in ((['--fraction', '0.3', '--reads', '5'], 'give one'), (['--fraction', '0'], 'above 0'), (['--fraction', '1.5'], 'at most 1')):
        failed = subprocess.run(cmd + ['--project', str(tmp_path / 'no'), *args], capture_output=True, text=True, timeout=60)
        assert failed.returncode != 0 and message in failed.stderr, failed.stderr
    runs[0]['reads'] = 100   # declared deeper than the file is: the fraction cannot be met
    write(dataset, yaml.safe_dump(spec))
    failed = subprocess.run(cmd + ['--project', str(tmp_path / 'no'), '--fraction', '0.3'], capture_output=True, text=True, timeout=60)
    assert failed.returncode != 0 and 'fewer than the 30 that --fraction 0.3 of its declared 100 is' in failed.stderr, failed.stderr
    assert not (tmp_path / 'no').exists()
    del runs[0]['reads']
    write(dataset, yaml.safe_dump(spec))
    failed = subprocess.run(cmd + ['--project', str(tmp_path / 'no'), '--fraction', '0.3'], capture_output=True, text=True, timeout=60)
    assert failed.returncode != 0 and 'needs the declared reads of every run' in failed.stderr, failed.stderr


def test_summary_reads_processed_are_those_recorded_by_the_evaluation(tmp_path):
    """Not samples.tsv, and not the reports as they are now: a rerun without a new evaluation keeps the recorded total;
    a sample without a report gives no total; a report without a whole read count stops `evaluate`; an evaluation
    older than the record has no total."""
    import evaluation
    import summary
    project = summary_projects(tmp_path)[1]   # eq3: 500,000 and 1,500,000 reads
    table = project / 'benchmark/samples.tsv'
    table.write_text(table.read_text().replace('500000', '7'))
    assert summary.read_project(project, tmp_path)[1]['reads processed'] == '2,000,000'
    adapter_report(project, 'R1', 1000)                                   # rerun at another depth, not yet evaluated
    assert summary.read_project(project, tmp_path)[1]['reads processed'] == '2,000,000'
    assert evaluation.reads_processed(project) == 1501000
    (project / 'data/tmp/smallrna/filter/cutadapt_stages/R2.adapter.json').unlink()
    assert evaluation.reads_processed(project) is None
    for broken in ('{"read_counts": {}}', '{"read_counts": {"input": 2.5}}', '[]', 'not json'):
        write(project / 'data/tmp/smallrna/filter/cutadapt_stages/R2.adapter.json', broken)
        with pytest.raises(ValueError, match='R2.adapter.json'):
            evaluation.reads_processed(project)
    legacy = summary_project(tmp_path / 'old', 'eq', dict(libprepkit='Kit A', name='eq_pool', kind='pool', pool='equimolar',
                                                          methods=['unitas']), [['metric', 'unitas'], ['detected', '0.9']],
                             samples=[POOL_SAMPLES, ['R1', 'EQ', 'Lab1', '10']], published=False)
    assert summary.read_project(legacy, tmp_path)[1]['reads processed'] == ''
    record = json.loads((project / 'benchmark/evaluation.json').read_text())
    for bad in (-1, 2.5, '10'):
        (project / 'benchmark/evaluation.json').write_text(json.dumps(dict(record, reads_processed=bad)))
        with pytest.raises(ValueError, match='incomplete or inconsistent evaluation'):
            summary.read_project(project, tmp_path)


def test_short_and_incomplete_pool_fastqs(tmp_path):
    import benchmark
    records = '@read\nACGT\n+\nIIII\n'
    source = tmp_path / 'reads.fastq.gz'
    target = tmp_path / 'capped.fastq.gz'
    source.write_bytes(gzip.compress(records.encode() * 3))
    assert benchmark.head_fastq(source, target, 100) == 3
    assert gzip.decompress(target.read_bytes()) == records.encode() * 3
    source.write_bytes(gzip.compress((records + '@short\nACGT\n+\n').encode()))
    with pytest.raises(SystemExit, match='incomplete FASTQ record 2'):
        benchmark.head_fastq(source, target, 100)
    damaged = bytearray(gzip.compress(records.encode() * 3))
    damaged[-8] ^= 0xFF                                     # the CRC in the trailer, after exactly the 3 records asked for
    source.write_bytes(bytes(damaged))
    with pytest.raises(SystemExit, match='damaged gzip file'):
        benchmark.head_fastq(source, target, 3)


def test_summary_refuses_external_target_of_a_project_input(tmp_path):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    report = project / 'benchmark/report.md'
    external = report.rename(tmp_path / 'external.md')
    report.symlink_to(external)
    before = external.read_bytes()
    with pytest.raises(ValueError, match='aliases one of its inputs'):
        summary.write([project], external)
    assert external.read_bytes() == before


def test_interrupted_first_publication_needs_a_successful_retry(tmp_path, monkeypatch):
    import evaluation
    project = summary_projects(tmp_path, published=False)[0]
    bench = project / 'benchmark'
    rows = [('exact', 1)]
    lines = ['| metric | unitas |', '|---|---|', '| exact | 1 |']
    replace = Path.replace

    def interrupt(path, destination):
        if path.name == 'evaluation.json':  # Both data files have reached their destination.
            raise OSError('interrupted')
        return replace(path, destination)

    with monkeypatch.context() as patch:
        patch.setattr(Path, 'replace', interrupt)
        with pytest.raises(OSError, match='interrupted'):
            evaluation.publish(bench, ['metric', 'unitas'], rows, lines)
    with pytest.raises(ValueError, match='inconsistent evaluation'):
        evaluation.read_metrics(bench)
    (bench / 'evaluation.json').unlink()
    with pytest.raises(ValueError, match='inconsistent evaluation'):
        evaluation.read_metrics(bench)
    evaluation.publish(bench, ['metric', 'unitas'], rows, lines)
    assert evaluation.read_metrics(bench)[1] == ['exact', '1']


@pytest.mark.parametrize('problem', ['missing', 'duplicate', 'unexpected'])
def test_summary_requires_sample_table_to_cover_project(tmp_path, problem):
    """A biological project's samples.tsv (its lanes) must list the configured samples."""
    import summary
    project = summary_projects(tmp_path)[5]
    table = project / 'benchmark/samples.tsv'
    header, first, second = table.read_text().splitlines()
    rows = {'missing': [first], 'duplicate': [first, first], 'unexpected': [first, second.replace('G2', 'other')]}
    table.write_text('\n'.join([header] + rows[problem]) + '\n')
    with pytest.raises(ValueError, match='exactly one row'):
        summary.write([project], tmp_path / 'summary.md')


@pytest.mark.parametrize('bad', ['@bad\nACGT\n+\nI\n', 'bad\nA\n+\nI\n', '@bad\nA\n-\nI\n'])
def test_bad_capped_preparation_can_be_retried_at_the_same_path(tmp_path, bad):
    ext, dataset, _ = biological_dataset(tmp_path)
    spec = yaml.safe_load(dataset.read_text())
    for run in spec['samples'][0]['runs']:
        run.pop('lane')
    write(dataset, yaml.safe_dump(spec))
    source = ext / 'benchmark/smallrna/bio/fastq/SRR2.fastq.gz'
    original = source.read_bytes()
    source.write_bytes(gzip.compress(bad.encode()))
    project = tmp_path / 'prepared'
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--project', str(project),
           '--dataset', str(dataset), '--ext-dir', str(ext), '--reads', '100']
    failed = subprocess.run(cmd, capture_output=True, text=True)
    assert failed.returncode and 'malformed FASTQ record' in failed.stderr
    assert not project.exists()
    source.write_bytes(original)
    result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    assert str(project) in result.stdout and (project / 'benchmark/samples.tsv').is_file()


def test_summary_cli_prints_canonical_path_and_preserves_underscore_labels(tmp_path):
    from html import unescape
    project = summary_projects(tmp_path / 'projects')[0]
    renamed = project.rename(project.with_name('_set_'))
    target = tmp_path / 'depth/extra/output'
    target.mkdir(parents=True)
    alias = tmp_path / 'alias'
    alias.symlink_to(target, target_is_directory=True)
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(renamed), '--output', str(alias / 'page.md')]
    result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    page = Path(result.stdout.strip())
    assert page == target / 'page.md'
    label, href = next(line.split('](', 1) for line in page.read_text().splitlines() if line.startswith('| ['))
    assert label == '| [&#95;set&#95;' and unescape(label) == '| [_set_'
    assert (page.parent / href.split(')', 1)[0]).resolve() == renamed / 'benchmark/report.md'


def test_summary_rejects_output_spelled_inside_project_through_external_directory(tmp_path):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    storage = tmp_path / 'external'
    storage.mkdir()
    (project / 'external-data').symlink_to(storage, target_is_directory=True)
    alias = tmp_path / 'project-alias'
    alias.symlink_to(project, target_is_directory=True)
    for entry in (project, alias):
        with pytest.raises(ValueError, match='inside the project'):
            summary.write([project], entry / 'external-data/overview.md')
    assert list(storage.iterdir()) == []


def test_evaluation_locks_are_regular_and_exclusive_descriptor_is_writable(tmp_path, monkeypatch):
    import evaluation
    import fcntl
    import stat
    bench = summary_projects(tmp_path, published=False)[0] / 'benchmark'   # an older evaluation, without a lock
    actual_flock = fcntl.flock
    modes = []

    def check_lock(fd, mode):
        assert stat.S_ISREG(os.fstat(fd).st_mode)
        access = fcntl.fcntl(fd, fcntl.F_GETFL) & os.O_ACCMODE
        assert access == (os.O_WRONLY if mode == fcntl.LOCK_EX else os.O_RDONLY)
        modes.append(mode)
        return actual_flock(fd, mode)

    monkeypatch.setattr(fcntl, 'flock', check_lock)
    assert evaluation.read_metrics(bench) and not modes
    assert not (bench / '.evaluation.lock').exists()
    evaluation.publish(bench, ['metric', 'unitas'], [['exact', '1']], ['# Report'])
    assert evaluation.read_metrics(bench)[1] == ['exact', '1']
    assert modes == [fcntl.LOCK_EX, fcntl.LOCK_SH]


def test_synthetic_summary_explains_metrics(tmp_path):
    import summary
    project = summary_projects(tmp_path)[0]
    output = tmp_path / 'overview.md'
    summary.write([project], output)
    assert 'smaller of observed and true counts' in output.read_text() and 'positive-truth pairs' in output.read_text()


def test_summary_follows_links_inside_link_targets_and_publishes_to_checked_parent(tmp_path, monkeypatch):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    storage = tmp_path / 'outside'
    storage.mkdir()
    (project / 'archive').symlink_to(storage)
    alias = tmp_path / 'report-alias'
    alias.symlink_to((project / 'archive').relative_to(tmp_path))
    with pytest.raises(ValueError, match='inside the project'):
        summary.write([project], alias / 'overview.md')
    assert list(storage.iterdir()) == []

    alias.unlink()
    alias.symlink_to(storage)
    render = summary.markdown

    def render_after_alias_change(sections, view=None, **kwargs):
        alias.unlink()
        alias.symlink_to(project)
        return render(sections, view, **kwargs)

    monkeypatch.setattr(summary, 'markdown', render_after_alias_change)
    published = summary.write([project], alias / 'overview.md')
    assert published == storage / 'overview.md' and published.is_file()
    assert not (project / 'overview.md').exists()


def test_first_legacy_reader_retries_if_evaluation_starts_during_snapshot(tmp_path, monkeypatch):
    import evaluation
    bench = summary_projects(tmp_path, published=False)[0] / 'benchmark'
    original = Path.read_bytes
    reads = 0

    def first_writer_after_metrics(path):
        nonlocal reads
        data = original(path)
        if path == bench / 'metrics.tsv':
            reads += 1
            if reads == 1:
                evaluation.publish(bench, ['metric', 'unitas'], [['exact', '0.25']], ['# New report'])
        return data

    monkeypatch.setattr(Path, 'read_bytes', first_writer_after_metrics)
    assert evaluation.read_metrics(bench) == [['metric', 'unitas'], ['exact', '0.25']]
    assert reads == 2


def test_legacy_biological_report_uses_its_primary_metrics_table(tmp_path):
    import evaluation
    import summary
    projects = summary_projects(tmp_path, published=False)
    bench = projects[4] / 'benchmark'
    secondary = [['metric', 'unitas', 'mirge3'], ['lane_agreement', '0.9', '0.88']]
    report = bench / 'report.md'
    with report.open('a') as fh:
        fh.write('\n## Lane replicates\n\n| metric | unitas | mirge3 |\n|---|---|---|\n| lane_agreement | 0.9 | 0.88 |\n')
    assert evaluation.read_metrics(bench)[1][0] == 'mirna_reads'
    (bench / 'metrics.tsv').write_text('\n'.join('\t'.join(row) for row in secondary) + '\n')
    with pytest.raises(ValueError, match='inconsistent'):
        evaluation.read_metrics(bench)
    page = tmp_path / 'overview.md'
    summary.write([projects[1]], page)
    assert 'unweighted means of per-sample shares' in page.read_text()


def test_summary_treats_double_slash_linux_paths_as_the_same_project(tmp_path):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    report = project / 'benchmark/report.md'
    original = report.read_bytes()
    alias = tmp_path / 'link-to-benchmark'
    alias.symlink_to('//' + str(report.parent).lstrip('/'))
    for destination in (Path('//' + str(report).lstrip('/')), alias / report.name):
        with pytest.raises(ValueError, match='inside the project'):
            summary.write([project], destination)
    assert report.read_bytes() == original


def test_summary_keeps_publication_bound_to_the_open_directory(tmp_path, monkeypatch):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    report = project / 'benchmark/report.md'
    original = report.read_bytes()
    out_dir = tmp_path / 'output'
    out_dir.mkdir()
    moved = tmp_path / 'moved'
    actual_replace = os.replace

    def move_parent_before_replace(src, dst, *, src_dir_fd, dst_dir_fd):
        assert src_dir_fd == dst_dir_fd
        out_dir.rename(moved)
        out_dir.symlink_to(report.parent, target_is_directory=True)
        return actual_replace(src, dst, src_dir_fd=src_dir_fd, dst_dir_fd=dst_dir_fd)

    monkeypatch.setattr(os, 'replace', move_parent_before_replace)
    with pytest.raises(ValueError, match='directory moved'):
        summary.write([project], out_dir / report.name)
    assert report.read_bytes() == original
    assert (moved / report.name).read_text().startswith('# Small-RNA benchmark summary')
    assert sorted(p.name for p in moved.iterdir()) == [report.name]


def test_project_input_link_entries_are_preserved(tmp_path):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    report = project / 'benchmark/report.md'
    archive = tmp_path / 'archive'
    archive.mkdir()
    entry = tmp_path / 'archive.md'
    entry.symlink_to(archive, target_is_directory=True)
    archived = report.rename(archive / 'saved.md')
    original = archived.read_bytes()
    report.symlink_to(entry / archived.name)
    with pytest.raises(ValueError, match='aliases one of its inputs'):
        summary.write([project], entry)
    assert entry.is_symlink() and report.read_bytes() == original


@pytest.mark.parametrize('name', ['de.md', 'imbalance/imbalance.tsv'])
def test_summary_keeps_linked_de_report_and_imbalance_scores(tmp_path, name):
    """#532 review: de.md and imbalance.tsv are project inputs too; a summary to the file one links to is refused."""
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    outside = tmp_path / 'outside'
    outside.mkdir()
    target = outside / 'kept.md'
    target.write_text('kept\n')
    write(project / 'benchmark' / name, '')
    (project / 'benchmark' / name).unlink()
    (project / 'benchmark' / name).symlink_to(target)
    with pytest.raises(ValueError, match='aliases one of its inputs'):
        summary.write([project], target)
    assert target.read_text() == 'kept\n'


def test_short_de_lines_leave_out_shown_rows_and_label_null_comparisons():
    """#532 review: report.md's DE in short repeats no row of the metrics table above it, and puts the null
    comparisons' rates apart from the main set."""
    import de
    rows = [['recovered', '1.0'], ['voom_called', '0.9'], ['voom_fdr', '0.1'], ['edger_called', '0.8'], ['voom_null_p05', '0.05']]
    shown = de.short_lines(rows, ['unitas'], ['recovered', 'voom_called', 'voom_fdr', 'edger_called'])
    assert '| voom_called |' not in '\n'.join(shown) and 'in the metrics table above' in shown[3]
    assert shown[shown.index('The null comparisons (splits within a group, every call false):') + 4] == '| voom_null_p05 | 0.05 |'
    alone = de.short_lines(rows, ['unitas'])
    assert alone.index('The main set:') < alone.index('| voom_called | 0.9 |') < alone.index('The null comparisons (splits within a group, every call false):')
    assert de.short_lines(rows[:1] + rows[3:4], ['unitas'])[1] == '## Differential expression'   # no limma-voom rows: a pointer


def test_write_rechecks_current_input_entries_before_publishing(tmp_path, monkeypatch):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    report = project / 'benchmark/report.md'
    outside = tmp_path / 'outside'
    outside.mkdir()
    destination = outside / report.name
    destination.write_bytes(report.read_bytes())
    original = destination.read_bytes()
    render = summary.markdown

    def render_after_report_relocation(sections, view=None, **kwargs):
        report.unlink()
        report.symlink_to(destination)
        return render(sections, view, **kwargs)

    monkeypatch.setattr(summary, 'markdown', render_after_report_relocation)
    with pytest.raises(ValueError, match='aliases one of its inputs'):
        summary.write([project], destination)
    assert destination.read_bytes() == original
    assert sorted(path.name for path in outside.iterdir()) == [report.name]


@pytest.mark.parametrize('kind', ['fifo', 'link'])
def test_evaluation_lock_requires_regular_file_without_following_links(tmp_path, kind):
    import evaluation
    bench = summary_projects(tmp_path, published=False)[0] / 'benchmark'
    lock = bench / '.evaluation.lock'
    if kind == 'fifo':
        os.mkfifo(lock)
    else:
        target = tmp_path / 'other'
        target.touch()
        lock.symlink_to(target)
    for writer in (False, True):
        with pytest.raises((OSError, ValueError)):
            with evaluation.evaluation_lock(bench, writer=writer):
                pytest.fail('accepted a nonregular lock')


def test_protected_paths_are_checked_after_the_output_directory_is_open(tmp_path, monkeypatch):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    old = tmp_path / 'archive'
    old.mkdir()
    output_dir = tmp_path / 'reports'
    output_dir.mkdir()
    report = project / 'benchmark/report.md'
    stored = report.rename(old / report.name)
    original = stored.read_bytes()
    report.symlink_to(stored)
    open_directory = summary.open_directory

    def open_after_relocation(path):
        output_dir.rmdir()
        old.rename(output_dir)
        old.symlink_to(output_dir, target_is_directory=True)
        return open_directory(path)

    monkeypatch.setattr(summary, 'open_directory', open_after_relocation)
    with pytest.raises(ValueError, match='aliases one of its inputs'):
        summary.write([project], output_dir / report.name)
    assert report.read_bytes() == original


@pytest.mark.parametrize('mounted_root', ['project', 'benchmark'])
def test_summary_refuses_output_below_an_alternate_project_mount(tmp_path, monkeypatch, mounted_root):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    root = project if mounted_root == 'project' else project / 'benchmark'
    alias = tmp_path / 'mount'
    output_dir = alias / 'results/reports'
    output_dir.mkdir(parents=True)
    # A bind mount exposes the same root inode under another name. Model that
    # identity locally without requiring mount privileges in the test runner.
    alias_stat = alias.stat()
    real_stat = Path.stat

    def stat_under_alternate_name(path, **kwargs):
        if path == root:
            return alias_stat
        return real_stat(path, **kwargs)

    monkeypatch.setattr(Path, 'stat', stat_under_alternate_name)
    with pytest.raises(ValueError, match='inside the project'):
        summary.write([project], output_dir / 'new-overview.html')
    assert not list(output_dir.iterdir())


def test_summary_waits_for_first_evaluation_before_checking_for_metrics(tmp_path, monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    from contextlib import contextmanager
    from threading import Event

    import evaluation
    import summary

    project = summary_projects(tmp_path)[0]
    bench = project / 'benchmark'
    for name in ('metrics.tsv', 'report.md'):
        (bench / name).unlink()
    writer_ready, reader_ready = Event(), Event()
    lock = evaluation.evaluation_lock

    @contextmanager
    def coordinate_first_publication(directory, *, writer):
        if not writer:
            reader_ready.set()
        with lock(directory, writer=writer) as acquired:
            if writer:
                writer_ready.set()
                assert reader_ready.wait(5)
            yield acquired

    monkeypatch.setattr(evaluation, 'evaluation_lock', coordinate_first_publication)
    output = tmp_path / 'summary.md'
    with ThreadPoolExecutor(max_workers=2) as workers:
        publication = workers.submit(evaluation.publish, bench, ['metric', 'unitas'], [['exact', '0.75']], ['# Report'])
        assert writer_ready.wait(5)
        summary.write([project], output)
        publication.result(timeout=5)
    assert '| 0.75 |' in output.read_text()


@pytest.mark.parametrize('prefix', ['missing', 'regular', 'link'])
def test_summary_requires_a_traversable_output_parent(tmp_path, prefix):
    import summary
    project = summary_projects(tmp_path / 'projects')[0]
    (tmp_path / 'regular').write_text('ordinary file')
    (tmp_path / 'link').symlink_to('missing/..', target_is_directory=True)
    output = tmp_path / 'overview.md'
    output.write_text('previous summary')
    with pytest.raises((FileNotFoundError, NotADirectoryError)):
        summary.write([project], tmp_path / prefix / '..' / output.name)
    assert output.read_text() == 'previous summary'


@pytest.mark.parametrize('trailing', ['/', '/.'])
def test_summary_cli_requires_a_filename_as_the_final_component(tmp_path, trailing):
    project = summary_projects(tmp_path / 'projects')[0]
    output = tmp_path / 'overview.md'
    output.write_text('previous summary')
    cmd = [sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project),
           '--output', str(output) + trailing]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
    assert result.returncode and 'the extension must be .md or .html' in result.stderr
    assert output.read_text() == 'previous summary'


def test_summary_uses_one_selected_project_when_a_directory_link_is_retargeted(tmp_path, monkeypatch):
    import evaluation
    import summary

    first, second = summary_projects(tmp_path / 'projects')[:2]
    selection = tmp_path / 'selected'
    selection.symlink_to(first, target_is_directory=True)
    read_evaluation = evaluation.read_evaluation

    def retarget_after_metrics(bench):
        result = read_evaluation(bench)
        selection.unlink()
        selection.symlink_to(second, target_is_directory=True)
        return result

    expected = tmp_path / 'expected.md'
    summary.write([first], expected)
    monkeypatch.setattr(evaluation, 'read_evaluation', retarget_after_metrics)
    observed = tmp_path / 'observed.md'
    summary.write([selection], observed)
    assert selection.resolve() == second and observed.read_text() == expected.read_text()


def test_empty_tinyrna_counts_keep_synthetic_truth_rows(tmp_path):
    write(tmp_path / 'benchmark/tinyrna/tinyrna_counts.tsv', 'Feature ID\tClassifier\tFeature Name\tS1\nMIMAT1\tmiRNA\tmir-1\t0\n')
    methods = ['tinyrna']
    common = adapters.common_table(methods, tmp_path / 'quant', {}, 'mmu-')
    truth = {('S1', 'MIMAT1'): 12}
    assert metrics.per_mirna(common, truth, methods) == {('tinyrna', 'S1', 'MIMAT1'): (12, 0)}
    assert metrics.count_metrics(common, truth, methods)['tinyrna'] == {'recovered': 0, 'exact': 0, 'misassigned': 0, 'unplaced': 0}


def check_project(tmp_path, kind, samples, methods):
    """A project with config samples, the benchmark's sample file and a dataset declaration, for benchmark.check_methods."""
    project = tmp_path / 'project'
    spec = {'name': 'd', 'kind': kind, 'methods': methods}
    if kind == 'synthetic':
        write(project / 'benchmark/truth.tsv', 'sample\tmature_id\n' + ''.join('{}\tMIMAT1\n'.format(s) for s in samples))
    else:
        spec['mirbase'] = {'release': '23.1'}
        write(project / 'benchmark/samples.tsv', 'sample\tgroup\n' + ''.join('{}\tA\n'.format(s) for s in samples))
    return project, spec, {'samples': {s: {} for s in samples}}


def stopped_text(project, spec, config):
    """check_methods' stopped routes as `route: reason` text (#448: a failed route check no longer stops the evaluation)."""
    return '; '.join('{}: {}'.format(route, reason) for route, reason in benchmark.check_methods(project, spec, config).items())


@pytest.mark.parametrize('kind', ['pool', 'biological'])
def test_evaluate_stops_when_a_method_ran_on_other_samples_or_another_mirbase_release(tmp_path, kind):
    project, spec, config = check_project(tmp_path, kind, ['S1', 'S2'], ['unitas', 'mirge3', 'tinyrna'])
    quant = project / 'data/tmp/smallrna/quant'
    write(quant / 'unitas/mir_counts.tsv', '\tS2\tS1\nmiR-1-3p\t1\t2\n')  # column order free
    official_outputs(quant)
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,S1,S2\nhsa-miR-1-3p,1,2\n')
    write(quant.parent / 'benchmark/tinyrna/tinyrna_counts.tsv', 'Feature ID\tClassifier\tFeature Name\tS1\tS2\n')
    write_records(quant, ['unitas', 'mirge3', 'tinyrna'])
    benchmark.check_methods(project, spec, config)  # all consistent
    write(quant / 'tinyrna/tinyrna_counts.tsv', '')  # left by the layout before #659: evaluate stops, with the move to make
    with pytest.raises(SystemExit, match=r'before #659: data/tmp/smallrna/quant/tinyrna\. .*`mv data/tmp/smallrna/quant/<route>'):
        benchmark.check_methods(project, spec, config)
    (quant / 'tinyrna/tinyrna_counts.tsv').unlink()
    (quant / 'tinyrna').rmdir()

    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,S1\nhsa-miR-1-3p,1\n')  # a table from a run with fewer samples
    write(quant.parent / 'benchmark/tinyrna/tinyrna_counts.tsv', 'Feature ID\tClassifier\tFeature Name\tS1\tS2\tS3\n')
    write_records(quant, ['tinyrna'])
    write_records(quant, ['unitas'], release='22')
    err = stopped_text(project, spec, config)
    assert 'mirge3: table samples differ from the benchmark\'s; missing S2' in err
    assert 'tinyrna: table samples differ from the benchmark\'s; extra S3' in err
    assert 'unitas: annotated with mirbase 22, but the dataset declares miRBase 23.1' in err

    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,S1,S2\nhsa-miR-1-3p,1,2\n')
    write(quant.parent / 'benchmark/tinyrna/tinyrna_counts.tsv', 'Feature ID\tClassifier\tFeature Name\tS1\tS2\n')
    write_records(quant, ['unitas'], database='mirgenedb', release='3.0')
    write_records(quant, ['tinyrna'], database='NA', release='NA')  # a db.mirflowz.custom reference
    err = stopped_text(project, spec, config)
    assert 'unitas: annotated with mirgenedb 3.0' in err and 'tinyrna: annotated with NA NA' in err and 'mirge3' not in err

    (quant.parent / 'benchmark/mirge3/reference.tsv').unlink()
    assert re.search('mirge3: reference record missing', stopped_text(project, spec, config))


def test_evaluate_of_a_project_prepared_before_the_biocore_rename_names_the_new_methods(tmp_path):
    project, spec, config = check_project(tmp_path, 'pool', ['S1'], ['unitas', 'htseq', 'miraligner'])
    with pytest.raises(SystemExit, match=r'names htseq, miraligner in benchmark/dataset.yaml, since renamed biocore_htseq, '
                                         r'biocore_miraligner \(#434\): rerun those routes under the new names'):
        benchmark.check_methods(project, spec, config)


@pytest.mark.parametrize('record, message', [
    ('field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t22\tx\nmirna_release\t23.1\tx\n', 'one non-empty mirna_release row, found 2'),
    ('field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t\tx\n', 'one non-empty mirna_release row, found 1'),
    ('name\tsetting\nmirna_database\tmirbase\nmirna_release\t23.1\n', 'expected unique field and value columns'),
    ('field\tvalue\tvalue\nmirna_database\tmirbase\tmirbase\nmirna_release\t22\t23.1\n', 'expected unique field and value columns'),
    ('field\tvalue\nmirna_database\tmirbase\nmirna_release\t22\t23.1\n', '3 fields, expected 2'),
])
def test_evaluate_stops_on_a_malformed_reference_record(tmp_path, record, message):
    project, spec, config = check_project(tmp_path, 'pool', ['S1'], ['mirge3'])
    quant = project / 'data/tmp/smallrna/quant'
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,S1\nhsa-miR-1-3p,1\n')
    write(quant.parent / 'benchmark/mirge3/reference.tsv', record)
    assert re.search(message, stopped_text(project, spec, config))


def test_evaluate_compares_configured_samples_and_literal_columns_with_the_scored_samples(tmp_path):
    project, spec, config = check_project(tmp_path, 'pool', ['S1', 'S2'], ['unitas'])
    quant = project / 'data/tmp/smallrna/quant'
    write(quant / 'unitas/mir_counts.tsv', '\tS1\tS2\nmiR-1-3p\t1\t2\n')
    official_outputs(quant)
    write_records(quant, ['unitas'])
    benchmark.check_methods(project, spec, config)
    # requantified with one sample removed from the configuration, the prepared benchmark files kept
    with pytest.raises(SystemExit, match="configured samples differ from the benchmark's; not configured S2"):
        benchmark.check_methods(project, spec, {'samples': {'S1': {}}})
    write(quant / 'unitas/mir_counts.tsv', '\tS1 \tS2\nmiR-1-3p\t1\t2\n')  # a padded column name scores under 'S1 '
    official_outputs(quant)
    assert re.search("unitas: table samples differ from the benchmark's; missing S1; extra S1 ", stopped_text(project, spec, config))


def test_an_official_route_is_stopped_when_its_export_or_object_is_older_than_what_it_reads(tmp_path):
    """#646 review: the records bind the route's table; the export is scored only when the run wrote table, object and
    export in that order, so a run stopped between them is not scored under the new records."""
    project, spec, config = check_project(tmp_path, 'pool', ['S1', 'S2'], ['unitas', 'biocore'])
    quant = project / 'data/tmp/smallrna/quant'
    for route in ('unitas', 'biocore'):
        write(quant / route / 'mir_counts.tsv', '\tS1\tS2\nmiR-1-3p\t1\t2\n')
    official_outputs(quant)
    write_records(quant, ['unitas', 'biocore'])
    assert benchmark.check_methods(project, spec, config) == {}
    os.utime(quant / 'unitas/export/isomir_counts.tsv', ns=(0, 0))  # the object rebuilt, the export not
    table = quant / 'biocore/mir_counts.tsv'  # the table rewritten, the object not
    os.utime(table, ns=(table.stat().st_mtime_ns + 10**9,) * 2)
    stopped = benchmark.check_methods(project, spec, config)
    assert stopped['unitas'].startswith('unitas/export/isomir_counts.tsv is older than unitas/unitas.h5mu, as a run stopped')
    assert stopped['biocore'].startswith('biocore/biocore.h5mu is older than biocore/mir_counts.tsv, as a run stopped')
    # the second review: a newer reference record, newer class inputs
    os.utime(table)
    official_outputs(quant)
    later = (quant / 'unitas/unitas.h5mu').stat().st_mtime_ns + 10**9
    os.utime(quant / 'unitas/reference.tsv', ns=(later, later))
    write(quant / 'biocore/S2/assigned.tsv.gz', '')
    os.utime(quant / 'biocore/S2/assigned.tsv.gz', ns=(later, later))
    stopped = benchmark.check_methods(project, spec, config)
    assert stopped['unitas'].startswith('unitas/unitas.h5mu is older than unitas/reference.tsv, as a run stopped')
    assert stopped['biocore'].startswith('biocore/biocore.h5mu is older than biocore/S2/assigned.tsv.gz, as a run stopped')
    for path in (quant / 'unitas/reference.tsv', quant / 'biocore/S2/assigned.tsv.gz'):
        os.utime(path)
    official_outputs(quant)  # the run completed
    assert benchmark.check_methods(project, spec, config) == {}
    os.utime(quant / 'unitas/export/isomir_counts.tsv', ns=(0, 0))
    os.utime(table, ns=(table.stat().st_mtime_ns + 10**9,) * 2)
    stopped = benchmark.check_methods(project, spec, config)
    assert stopped['unitas'].startswith('unitas/export/isomir_counts.tsv is older than unitas/unitas.h5mu, as a run stopped')
    assert stopped['biocore'].startswith('biocore/biocore.h5mu is older than biocore/mir_counts.tsv, as a run stopped')
    assert all('quant_all unitas_export biocore_export' in reason for reason in stopped.values())
    (quant / 'unitas/unitas.h5mu').unlink()
    assert benchmark.check_methods(project, spec, config)['unitas'].startswith('quant/unitas/unitas.h5mu missing; run')


def test_synthetic_projects_check_samples_only(tmp_path):
    """Synthetic truth comes from the dataset's own reference, so no release is compared; samples still are."""
    project, spec, config = check_project(tmp_path, 'synthetic', ['S01'], ['tesmall', 'mirflowz'])
    quant = project / 'data/tmp/smallrna/quant'
    write(quant.parent / 'benchmark/tesmall/tesmall_counts.tsv', 'ftype\tfid\tS01\n')
    write(quant.parent / 'benchmark/mirflowz/all_mirna_counts.tab', 'ID\tS01\n')
    benchmark.check_methods(project, spec, config)  # no reference.tsv needed
    write(quant.parent / 'benchmark/mirflowz/all_mirna_counts.tab', 'ID\tS01\tS01\n')
    assert re.search("mirflowz: table samples differ from the benchmark's; repeated columns", stopped_text(project, spec, config))
    with pytest.raises(SystemExit, match='add its count table to adapters.TABLES'):
        benchmark.check_methods(project, dict(spec, methods=['newtool']), config)


def test_a_table_rebuilt_after_its_record_was_written_stops_the_evaluation(tmp_path):
    """quant_reference records carry their count table's SHA-256: an older record cannot vouch for a newer table."""
    project, spec, config = check_project(tmp_path, 'pool', ['S1'], ['tesmall', 'smrnaseq'])
    quant = project / 'data/tmp/smallrna/quant'
    write(quant.parent / 'benchmark/tesmall/tesmall_counts.tsv', 'ftype\tfid\tS1\nmiRNA\thsa-miR-1-3p\t5\n')
    write(quant.parent / 'benchmark/smrnaseq/mirna.tsv', 'miRNA\tS1\nhsa-miR-1-3p\t5\n')
    write_records(quant, ['tesmall', 'smrnaseq'])
    benchmark.check_methods(project, spec, config)
    write(quant.parent / 'benchmark/tesmall/tesmall_counts.tsv', 'ftype\tfid\tS1\nmiRNA\thsa-miR-1-3p\t7\n')  # rebuilt, record not yet rewritten
    assert re.search('tesmall: reference record was written for another count table', stopped_text(project, spec, config))
    write(quant.parent / 'benchmark/smrnaseq/reference.tsv', 'field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t23.1\tx\n')
    assert re.search('smrnaseq: .*one non-empty table_sha256 row, found 0', stopped_text(project, spec, config))


def test_every_method_the_shipped_datasets_declare_is_checked_before_scoring():
    """The declarations' default method lists (e.g. smrnaseq in the synthetic and Giraldez pools) must all be known to
    the preflight, or evaluation of a fully quantified project stops."""
    for path in sorted((BENCH / 'datasets').glob('*.yaml')):
        methods = benchmark.load_dataset(path)['methods']  # a scenario (#453) takes its base's
        assert set(methods) <= set(adapters.TABLES), (path.name, set(methods) - set(adapters.TABLES))
        assert set(methods) <= set(adapters.ADAPTERS), path.name


def test_bootstrap_intervals_are_paired_and_cover_the_value():
    """A constant offset between two methods gives a difference interval of exactly that offset (paired draws), equal
    methods one of 0; for the mean of normal units, the 95% interval covers the true mean in about 95% of datasets."""
    import random
    import uncertainty
    rng = random.Random(7)
    units = [rng.gauss(0, 1) for _ in range(40)]
    compute = lambda drawn: {'a': {'mean': statistics.mean(drawn)}, 'b': {'mean': statistics.mean(drawn) + 0.5},
                             'c': {'mean': statistics.mean(drawn)}, 'oracle': {'mean': 0}}
    point = compute(units)
    ci, differences, skipped = uncertainty.intervals(point, compute, lambda r: (uncertainty.resample(r, units),),
                                                     ['oracle', 'a', 'b', 'c'], ['mean'], 200, 3)
    assert skipped == 0 and [row[:2] for row in ci] == [['mean', 'oracle'], ['mean', 'a'], ['mean', 'b'], ['mean', 'c']]
    low, high = ci[1][3:]
    assert low < point['a']['mean'] < high
    by_pair = {(row[1], row[2]): row[3:] for row in differences}
    assert set(by_pair) == {('a', 'b'), ('a', 'c'), ('b', 'c')}                 # the oracle is not a method
    assert by_pair[('a', 'b')] == [-0.5, -0.5, -0.5] and by_pair[('a', 'c')] == [0.0, 0.0, 0.0]
    assert uncertainty.excludes_zero(['mean', 'a', 'b', -0.5, -0.5, -0.5]) and not uncertainty.excludes_zero(['mean', 'a', 'c', 0, 0, 0])
    covered = 0
    for seed in range(100):
        r = random.Random(seed)
        data = [r.gauss(0, 1) for _ in range(30)]
        f = lambda drawn: {'m': {'mean': statistics.mean(drawn)}}
        (_, _, _, low, high), = uncertainty.intervals(f(data), f, lambda g: (uncertainty.resample(g, data),), ['m'], ['mean'], 300, seed)[0]
        covered += low <= 0 <= high
    assert 85 <= covered <= 100


def test_failing_resamples_are_left_out_and_counted():
    import uncertainty
    def compute(drawn):
        if drawn.count(0) > 2:
            raise ValueError('not scorable')
        return {'m': {'x': sum(drawn)}}
    ci, _, skipped = uncertainty.intervals({'m': {'x': 3}}, compute, lambda r: (uncertainty.resample(r, [0, 1, 2]),), ['m'], ['x'], 100, 1)
    assert 0 < skipped < 100 and ci[0][:3] == ['x', 'm', 3]


def test_biological_bootstrap_summary_matches_method_summary():
    """summary_of, which each resample aggregates from per-sample values, gives method_summary's and unplaced's values."""
    common = [('u', 'S1', 'miR-1', 'MIMAT1', 20.0), ('u', 'S1', 'miR-2', 'MIMAT2', 5.0), ('u', 'S2', 'miR-1', 'MIMAT1', 12.0),
              ('u', 'S2', 'miR-2', 'MIMAT2', 15.0), ('m', 'S1', 'miR-1', 'MIMAT1', 30.0), ('m', 'S2', 'miR-3', 'MIMAT3', 11.0)]
    raw = common + [('u', 'S1', 'miR-x', '', 4.0), ('m', 'S2', 'miR-y', '', 2.0)]
    methods, samples = ['u', 'm'], ['S1', 'S2']
    expected = biological.method_summary(common, methods, samples)
    shares = biological.unplaced(raw, methods, samples)
    for m in methods:
        expected[m]['unplaced'] = shares[m]['share']
    stats = biological.sample_stats(common, raw, methods, samples)
    assert biological.summary_of(stats, methods, samples) == expected
    assert 'detected_all_samples' not in biological.summary_of(stats, methods, samples, all_samples=False)['u']
    assert biological.summary_of(stats, methods, ['S1', 'S1'])['u']['detected_all_samples'] == 1   # a resample repeating S1


def test_published_intervals_are_checked_and_shown_in_the_summary(tmp_path):
    import evaluation
    import summary
    project = summary_projects(tmp_path)[1]       # eq3
    bench = project / 'benchmark'
    metrics = [['metric', 'oracle', 'unitas', 'mirge3', 'mirflowz'], ['detected', '0.9', '0.97', '0.95', '0.96']]
    ci = 'metric\trow\tvalue\tlow\thigh\ndetected\tunitas\t0.97\t0.93\t0.99\ndetected\tmirge3\t0.95\t\t\n'
    evaluation.publish(bench, metrics[0], metrics[1:], ['# eq'], None,
                       {'metrics_ci.tsv': ci, 'differences.tsv': 'metric\trow_a\trow_b\tdifference\tlow\thigh\n'},
                       {'resamples': 10, 'seed': 1, 'skipped': 0})
    row = summary.read_project(project, tmp_path)[1]
    assert row['values'][('detected', 'unitas')] == '0.97 (0.93–0.99)' and row['values'][('detected', 'mirge3')] == '0.95'
    (bench / 'metrics_ci.tsv').write_text(ci.replace('0.99', '0.98'))
    with pytest.raises(ValueError, match='incomplete or inconsistent evaluation'):
        summary.read_project(project, tmp_path)
    with pytest.raises(ValueError, match='not an evaluation file'):
        evaluation.publish(bench, metrics[0], metrics[1:], ['# eq'], None, {'other.tsv': ''})
    for name, text in (('metrics_ci.tsv', 'metric\trow\n'), ('differences.tsv', 'metric\trow_a\n'),
                       ('differences.tsv', 'metric\trow_a\trow_b\tdifference\tlow\thigh\nx\ta\tb\t1\t0\n')):
        good = {'metrics_ci.tsv': ci, 'differences.tsv': 'metric\trow_a\trow_b\tdifference\tlow\thigh\n'}
        evaluation.publish(bench, metrics[0], metrics[1:], ['# eq'], None, dict(good, **{name: text}))
        with pytest.raises(ValueError, match='incomplete or inconsistent evaluation'):   # a wrong header, or a short row
            summary.read_project(project, tmp_path)


def test_synthetic_bootstrap_scores_and_options():
    """truth_scores over all truth pairs equals count_metrics; --bootstrap refuses a negative count."""
    import argparse
    common = [('m', 'S01', 'a', 'A', 10), ('m', 'S01', 'b', 'B', 1), ('m', 'S02', 'a', 'A', 10), ('m', 'S02', 'b', 'B', 3)]
    truth = {('S01', 'A'): 10, ('S01', 'B'): 3, ('S02', 'A'): 10, ('S02', 'B'): 3}
    table = metrics.per_mirna(common, truth, ['m'])
    full = metrics.count_metrics(common, truth, ['m'])['m']
    assert metrics.truth_scores(table, truth, ['m'], list(truth))['m'] == {k: full[k] for k in ('recovered', 'exact')}
    assert benchmark.nonnegative('0') == 0
    with pytest.raises(argparse.ArgumentTypeError, match='must be 0 or more'):
        benchmark.nonnegative('-5')


# Differential expression on the ratiometric pools (#414): inputs, scores, the de.smk rule and evaluate --de.

import de  # noqa: E402
import hashlib  # noqa: E402
import re  # noqa: E402
import math  # noqa: E402

DE_RUNS = {'A1': ('A', 'L1'), 'A2': ('A', 'L2'), 'B1': ('B', 'L1'), 'B2': ('B', 'L2')}
ONE, EQUAL, TWENTY_ONE = 'TGGAATGTAAAGAAGTATGTAT', 'ACAGTAGTCTGCACATTGGTTA', 'TAGCTTATCAGACTGATGTTGA'
DE_SEQUENCES = {'miR-1-3p': ONE, 'miR-199a-3p': EQUAL, 'miR-21-5p': TWENTY_ONE}


def de_entries(*designs):
    """Scored exact pool entries S0, S1, ... with designed amounts (a, b)."""
    return [{'pool_id': 'S{}'.format(i), 'sequence': 'SEQ{}'.format(i), 'group': 'exact', 'mature_ids': ['MIMAT{:07d}'.format(i)],
             'amount_a': a, 'amount_b': b} for i, (a, b) in enumerate(designs)]


def test_de_inputs_use_the_workflow_library_sizes_and_whole_counts():
    entries = de_entries((4, 1), (1, 1)) + [{'pool_id': 'SH', 'sequence': 'SEQSH', 'group': 'shifted', 'mature_ids': ['MIMAT9999999'],
                                             'amount_a': 1, 'amount_b': 1}]
    counts = {('m', 'A1', 'S0'): 0.5, ('m', 'A1', 'S1'): 1.5, ('m', 'B1', 'S0'): 2.5, ('m', 'B1', 'S1'): 3}
    reads = {('m', 'A1'): {'all': 1234.5}, ('m', 'B1'): {'all': 100}}  # every miRNA read, outside the pool too
    oracle = {'A1': {'SEQ0': 7, 'SEQ1': 2, 'SEQSH': 1, 'OTHER': 50}, 'B1': {'SEQ0': 1, 'SEQ1': 2, 'SEQSH': 0}}
    sizes = de.library_sizes(reads, oracle, entries, ['oracle', 'm'], ['A1', 'B1'])
    assert sizes == {('oracle', 'A1'): 10, ('oracle', 'B1'): 3, ('m', 'A1'): 1234.5, ('m', 'B1'): 100}  # oracle: exact + shifted reads
    count = de.pool_count(counts, oracle, entries)
    assert de.pool_features(entries[:2]) == [('S0', 2.0), ('S1', 0.0)]  # the scored sequences with their designed log2(A / B)
    texts = de.input_tables(count, ['oracle', 'm'], ['S0', 'S1'], [('A1', 'A', {'lab': 'L1'}), ('B1', 'B', {'lab': 'L2'})], sizes,
                            de.model_text('A', 'B'))
    assert list(texts) == list(de.INPUTS)
    assert texts['counts.tsv'] == 'row\tfeature\tA1\tB1\noracle\tS0\t7\t1\noracle\tS1\t2\t2\nm\tS0\t0\t2\nm\tS1\t2\t3\n'  # half to even
    assert texts['library_sizes.tsv'] == 'row\tA1\tB1\noracle\t10\t3\nm\t1234.5\t100\n'
    assert texts['design.tsv'] == 'sample\tgroup\tlab\nA1\tA\tL1\nB1\tB\tL2\n'
    assert texts['model.tsv'] == 'field\tvalue\nnumerator\tA\ndenominator\tB\nmin_mean\t0\n'  # pool A against pool B, every sequence with reads
    assert de.fractional_share(count, 'oracle', ['S0', 'S1'], ['A1', 'B1']) == 0.0
    assert de.fractional_share(count, 'm', ['S0', 'S1'], ['A1', 'B1']) == 1.0  # both sequences have a count that is rounded


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript with edgeR, limma and optparse (de.smk runs the sartools image)')
def test_de_r_leaves_a_row_untested_when_rle_has_no_factors(tmp_path):
    """RLE needs a feature with reads in every sample (#528 review): a row without one is written as NA for every test,
    and the other rows are still fitted."""
    samples = ['a1', 'a2', 'a3', 'b1', 'b2', 'b3']
    rows = {'sparse': [[0, 30, 40, 35, 20, 25], [30, 0, 35, 40, 25, 20], [25, 40, 0, 30, 35, 20]],   # each feature has a zero
            'dense': [[30, 32, 40, 80, 75, 90], [50, 45, 55, 52, 48, 50], [20, 25, 22, 24, 21, 23]]}
    write(tmp_path / 'counts.tsv', '\t'.join(['row', 'feature'] + samples) + '\n' + ''.join(
        '\t'.join([row, 'f{}'.format(k)] + [str(v) for v in values]) + '\n' for row, table in rows.items() for k, values in enumerate(table)))
    write(tmp_path / 'library_sizes.tsv', '\t'.join(['row'] + samples) + '\n' + ''.join(
        '\t'.join([row] + ['1000'] * len(samples)) + '\n' for row in rows))
    write(tmp_path / 'design.tsv', 'sample\tgroup\n' + ''.join('{}\t{}\n'.format(s, s[0].upper()) for s in samples))
    write(tmp_path / 'model.tsv', de.model_text('B', 'A', (), 10, 'rle'))
    result = subprocess.run([os.environ['DE_RSCRIPT'], str(BENCH / 'de.R')] + ['--{}={}'.format(k, tmp_path / v) for k, v in (
        ('counts', 'counts.tsv'), ('library-sizes', 'library_sizes.tsv'), ('design', 'design.tsv'), ('model', 'model.tsv'),
        ('results', 'results.tsv'), ('record', 'record.tsv'))], capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr
    assert 'sparse: no finite RLE factors' in result.stderr
    table = benchmark.read_tsv(tmp_path / 'results.tsv')
    assert {r['log2fc'] for r in table if r['row'] == 'sparse'} == {'NA'} and len([r for r in table if r['row'] == 'sparse']) == 9
    assert all(r['log2fc'] != 'NA' for r in table if r['row'] == 'dense')
    assert 'RLE factors (calcNormFactors) on the library sizes' in (tmp_path / 'record.tsv').read_text()


def test_de_analysis_names_the_preset_from_the_records(tmp_path):
    """#531 review: which analysis made a project's DE metrics, from de.R's record of its whole set or first null split."""
    bench = tmp_path / 'benchmark'
    assert de.analysis(bench) is None
    write(bench / 'de/null/case-1/record.tsv', 'field\tvalue\nnormalisation\tnone: the library sizes as given\nfilter\tnone\n')
    assert de.analysis(bench) == 'other'   # an earlier analysis
    write(bench / 'de/record.tsv', 'field\tvalue\nnormalisation\tTMMwsp factors (calcNormFactors) on the library sizes\n'
                                   'filter\tfilterByExpr(design = model, min.count = 10) on the library sizes\n')
    assert de.analysis(bench) == 'preset'   # the whole set's record first
    write(bench / 'de/record.tsv', 'field\tvalue\nnormalisation\tTMM factors (calcNormFactors) on the library sizes\n'
                                   'filter\tfilterByExpr(design = model, min.count = 10) on the library sizes\n')
    assert de.analysis(bench) == 'other'   # another normalisation


@pytest.mark.skipif(not os.environ.get('DE_RSCRIPT'), reason='DE_RSCRIPT: an Rscript with edgeR, limma and optparse (de.smk runs the sartools image)')
def test_de_r_filters_on_the_filter_library_sizes(tmp_path):
    """#531 review: with --filter-library-sizes, filterByExpr uses them, not the fit's library sizes: a feature with reads
    in one group only passes on equal sizes and fails when that group's fit sizes are four times larger."""
    samples = ['a1', 'a2', 'a3', 'b1', 'b2', 'b3']
    counts = {'f0': [12, 12, 12, 0, 0, 0], 'f1': [50, 60, 55, 52, 58, 54], 'f2': [80, 70, 75, 72, 78, 74]}
    write(tmp_path / 'counts.tsv', '\t'.join(['row', 'feature'] + samples) + '\n' +
          ''.join('\t'.join(['m', f] + [str(v) for v in values]) + '\n' for f, values in counts.items()))
    write(tmp_path / 'design.tsv', 'sample\tgroup\n' + ''.join('{}\t{}\n'.format(s, s[0].upper()) for s in samples))
    write(tmp_path / 'model.tsv', de.model_text('B', 'A', (), 0, None, 10))
    write(tmp_path / 'fixed.tsv', '\t'.join(['row'] + samples) + '\nm\t' + '\t'.join(['4000'] * 3 + ['1000'] * 3) + '\n')
    write(tmp_path / 'workflow.tsv', '\t'.join(['row'] + samples) + '\nm\t' + '\t'.join(['1000'] * 6) + '\n')

    def tested(*extra):
        result = subprocess.run([os.environ['DE_RSCRIPT'], str(BENCH / 'de.R'), '--counts={}'.format(tmp_path / 'counts.tsv'),
                                 '--library-sizes={}'.format(tmp_path / 'fixed.tsv'), '--design={}'.format(tmp_path / 'design.tsv'),
                                 '--model={}'.format(tmp_path / 'model.tsv'), '--results={}'.format(tmp_path / 'results.tsv'),
                                 '--record={}'.format(tmp_path / 'record.tsv')] + list(extra), capture_output=True, text=True, timeout=300)
        assert result.returncode == 0, result.stderr
        return result.stderr   # de.R logs each row's tested features (voom gives no fit for a feature without reads in a group)
    assert 'm: 2 features tested' in tested()   # filtered on the fixed sizes: f0's 12 reads of 4000 are under the cutoff
    assert 'm: 3 features tested' in tested('--filter-library-sizes={}'.format(tmp_path / 'workflow.tsv'))   # on the workflow's: kept
    assert 'on the filter library sizes' in (tmp_path / 'record.tsv').read_text()


def test_de_model_names_the_contrast_numeric_covariates_and_the_least_mean_count():
    assert de.model_text('case', 'Fertile control', ['nuisance'], 10) == (
        'field\tvalue\nnumerator\tcase\ndenominator\tFertile control\nmin_mean\t10\nnumeric\tnuisance\n')
    script = (BENCH / 'de.R').read_text()
    known = re.search(r"unknown <- setdiff\(settings\$field, c\(([^)]*)\)\)", script)
    assert known and known.group(1) == "'numerator', 'denominator', 'min_mean', 'numeric', 'normalisation', 'filter', 'min_count'"  # the fields model_text writes
    assert de.model_text('A', 'B', (), 0, 'tmmwsp', 10).endswith('normalisation\ttmmwsp\nfilter\tfilterByExpr\nmin_count\t10\n')   # #527's preset
    assert 'filterByExpr(DGEList(counts = values, lib.size = filter_size), design = model, min.count = min_count)' in script
    with pytest.raises(ValueError, match='min_count must be a finite positive number'):
        de.model_text('A', 'B', (), 0, None, float('inf'))
    with pytest.raises(ValueError, match='min_count must be a finite positive number'):
        de.model_text('A', 'B', (), 0, None, 0)
    for arm, method in (('tmm', 'TMM'), ('rle', 'RLE'), ('tmmwsp', 'TMMwsp')):   # the factor arms (#453, #527), as de.R names them
        assert de.model_text('A', 'B', (), 0, arm).endswith('normalisation\t{}\n'.format(arm)) and "{} = '{}'".format(arm, method) in script
    assert de.NORMALISATIONS == {'tmm': 'TMM', 'rle': 'RLE', 'tmmwsp': 'TMMwsp'} and 'calcNormFactors(y, method = method)' in script
    with pytest.raises(ValueError, match='normalisation must be one of tmm, rle, tmmwsp'):
        de.model_text('A', 'B', (), 0, 'quantile')
    assert 'lib.size = size * y$samples$norm.factors' in script  # voom on the TMM-normalised library sizes
    assert "levels = c(denominator, numerator)" in script and 'coefficient <- ncol(model)' in script  # log2(numerator / denominator)
    assert "deparse(formula, width.cutoff = 500L), collapse = ' ')" in script and script.count('deparse(') == 1  # one string in the record


def test_de_inputs_are_rewritten_only_when_changed(tmp_path):
    folder = tmp_path / 'de/input'
    de.write_inputs(folder, {'counts.tsv': 'a\n'})
    os.utime(folder / 'counts.tsv', (1, 1))
    de.write_inputs(folder, {'counts.tsv': 'a\n'})
    assert (folder / 'counts.tsv').stat().st_mtime == 1  # unchanged: de.smk does not run again
    de.write_inputs(folder, {'counts.tsv': 'b\n'})
    assert (folder / 'counts.tsv').read_text() == 'b\n'


def test_de_scores_call_in_the_designed_direction_and_false_calls_on_1to1_only():
    exact = de_entries((1, 1), (1, 1), (3, 2), (4, 1), (1, 8))  # designed log2(A/B): 0, 0, 0.58, 2, -3
    fits = {'S0': (0.2, 0.001, 0.01), 'S1': (-0.1, 0.5, 0.6), 'S2': (0.5, 0.001, 0.02), 'S3': (1.5, 0.001, 0.01), 'S4': (2.0, 0.001, 0.01)}
    results = {('m', test, pool_id): fit for test in de.TESTS for pool_id, fit in fits.items()}
    expected = {'called': 0.5,        # of S3 and S4 (at least 2-fold), S4 is called in the wrong direction
                'false_calls': 0.5,   # S0 of the 1:1 S0 and S1
                'fdr': 0.5,           # of the calls S0, S2, S3 and S4: S0 (1:1) and S4 (wrong direction); S2, 1.5-fold, is true
                'fc_bias': -0.5,      # median of -0.08 (S2), -0.5 (S3) and -5 (S4)
                'offset': 0.05,       # median of S0 and S1
                'false_calls_against': 0.0}  # 2 of the 3 changes go up (ONE_WAY); S0 is called up, not against
    assert de.scores(results, de.pool_features(exact), ['m']) == {'m': {'{}_{}'.format(t, k): v for t in de.TESTS for k, v in expected.items()}}  # no oracle row
    assert sorted(de.metric_keys()) == sorted('{}_{}'.format(t, k) for t in de.TESTS for k in list(expected) + list(de.ORACLE_KEYS))
    assert de.metric_keys(['', '.L1']) == de.metric_keys() + ['{}.L1'.format(k) for k in de.metric_keys()]


def test_de_scores_against_the_oracle_compare_calls_and_fold_changes_on_the_same_runs():
    exact = de_entries((1, 1), (1, 1), (4, 1), (1, 4))  # designed log2(A/B): 0, 0, 2, -2
    oracle = {'S0': (0.1, 0.5, 0.6), 'S1': (0.4, 0.001, 0.01), 'S2': (2.0, 0.001, 0.01), 'S3': (-1.5, 0.1, 0.2)}
    method = {'S0': (0.3, 0.001, 0.01), 'S1': (0.5, 0.001, 0.02), 'S2': (-1.0, 0.001, 0.01), 'S3': (None, None, None)}
    results = {(row, test, pool_id): fit for row, fits in (('oracle', oracle), ('m', method)) for test in de.TESTS for pool_id, fit in fits.items()}
    values = de.scores(results, de.pool_features(exact), ['oracle', 'm'], '.L1')
    assert values['m']['edger_own_false_calls.L1'] == 0.5       # S0 of the 1:1 S0 and S1; the oracle calls S1 too
    assert values['m']['voom_discordant_vs_oracle.L1'] == 0.5   # S0 (up, the oracle none) and S2 (down, the oracle up); S3 untested, none
    assert values['m']['edger_fc_shift_vs_oracle.L1'] == 0.1      # median of the differences 0.2, 0.1 and -3 over the sequences both test
    assert values['m']['edger_glm_fc_error_vs_oracle.L1'] == 0.1  # median of their distances from that shift: 0.1, 0 and 3.1
    assert not {'{}_{}.L1'.format(t, k) for t in de.TESTS for k in de.ORACLE_KEYS} & set(values['oracle'])
    # the synthetic dataset's reference row is the truth: the same metrics under its name
    renamed = {('truth' if row == 'oracle' else row, test, feature): fit for (row, test, feature), fit in results.items()}
    against_truth = de.scores(renamed, de.pool_features(exact), ['truth', 'm'], '.adjusted', 'truth')
    assert against_truth['m']['voom_discordant_vs_truth.adjusted'] == 0.5 and against_truth['m']['edger_fc_shift_vs_truth.adjusted'] == 0.1
    assert de.reference_keys('truth')[1:] == ('discordant_vs_truth', 'fc_shift_vs_truth', 'fc_error_vs_truth')
    assert 'voom_fc_error_vs_truth.adjusted' in de.metric_keys(['', '.adjusted'], 'truth')
    untested = {key: (None, None, None) if key[0] == 'm' else fit for key, fit in results.items()}
    values = de.scores(untested, de.pool_features(exact[2:]), ['oracle', 'm'])['m']  # no 1:1 sequence, nothing tested by both
    assert math.isnan(values['edger_own_false_calls']) and math.isnan(values['edger_fc_error_vs_oracle']) and math.isnan(values['edger_fc_shift_vs_oracle'])
    assert values['edger_discordant_vs_oracle'] == 0.5  # S2: the oracle calls it, the untested method does not


def test_de_fold_change_shift_against_the_oracle_is_not_counted_as_error():
    exact = de_entries((1, 1), (4, 1), (1, 4), (2, 1))
    oracle = {'S0': (0.1, 0.5, 0.6), 'S1': (2.1, 0.001, 0.01), 'S2': (-1.9, 0.001, 0.01), 'S3': (0.8, 0.01, 0.02)}
    method = {pool_id: (lfc - 0.25, p, padj) for pool_id, (lfc, p, padj) in oracle.items()}  # other library sizes: every log2fc 0.25 lower
    results = {(row, test, pool_id): fit for row, fits in (('oracle', oracle), ('m', method)) for test in de.TESTS for pool_id, fit in fits.items()}
    values = de.scores(results, de.pool_features(exact), ['oracle', 'm'])['m']
    assert values['voom_fc_shift_vs_oracle'] == -0.25 and values['voom_fc_error_vs_oracle'] == 0.0


def test_de_scores_of_a_resample_are_nan_not_errors():
    results = {('m', test, 'S0'): (None, None, None) for test in de.TESTS}  # untested: no reads
    values = de.scores(results, de.pool_features(de_entries((3, 2))), ['m'])['m']  # no 1:1 and no 2-fold sequence, no call
    assert len(values) == len(de.TESTS) * (len(de.KEYS) - len(de.ORACLE_KEYS)) and all(math.isnan(v) for v in values.values())


def test_de_results_must_cover_every_row_test_and_sequence(tmp_path):
    lines = ['\t'.join(de.RESULT_HEADER)] + ['m\t{}\t{}\t1.5\t0.01\t{}'.format(t, p, 'NA' if p == 'S1' else '0.02')
                                             for t in de.TESTS for p in ('S0', 'S1')]
    path = write(tmp_path / 'results.tsv', '\n'.join(lines) + '\n')
    read = lambda pool_ids: de.read_results(path.read_text(), ['m'], pool_ids, path)
    table = read(['S0', 'S1'])
    assert table[('m', 'edger', 'S0')] == (1.5, 0.01, 0.02) and table[('m', 'voom', 'S1')] == (1.5, 0.01, None)
    with pytest.raises(ValueError, match='and {} unexpected'.format(len(de.TESTS))):  # S1 in every test
        read(['S0'])
    with pytest.raises(ValueError, match='{} expected lines missing'.format(len(de.TESTS))):  # S2 in every test
        read(['S0', 'S1', 'S2'])
    write(path, '\n'.join(lines + [lines[1]]) + '\n')
    with pytest.raises(ValueError, match='repeated'):
        read(['S0', 'S1'])
    write(path, 'row\ttest\tpool_id\tlogFC\n')
    with pytest.raises(ValueError, match='columns'):
        read(['S0', 'S1'])


def de_declaration(tmp_path, change):
    spec = yaml.safe_load((BENCH / 'datasets/giraldez2018_ratiometric_truseq.yaml').read_text())
    change(spec)
    return write(tmp_path / 'ds.yaml', yaml.safe_dump(spec))


@pytest.mark.parametrize('change, message', [
    (lambda s: s.update(pool='equimolar'), 'is for ratiometric pools'),
    (lambda s: s.update(de={'covariates': ['batch']}), 'de.covariates batch: every run needs a value'),  # no such column of the runs
    (lambda s: s.update(de={'covariates': ['lab', 'lab']}), 'distinct column names'),
    (lambda s: s.update(de={'covariates': ['lab+group']}), 'distinct column names'),  # a term of de.R's formula
    (lambda s: s.update(de={'covariates': ['group']}), 'distinct column names'),
    (lambda s: s.update(de={'contrast': ['B', 'A']}), 'takes only `covariates` and `within`'),  # a pool is A against B, as its design
    (lambda s: s.update(de={'covariates': ['lab'], 'test': 'deseq2'}), 'takes only `covariates`'),
    (lambda s: [run.update(lab='Lab1') for run in s['runs']], 'at least two different ones'),
    (lambda s: s['runs'][0].pop('lab'), 'every run needs a value'),
    (lambda s: s.update(runs=[r for r in s['runs'] if r['group'] == 'A'] + [s['runs'][2]]), 'got 4 A and 1 B'),
    # two runs per pool over three labs, one lab shared: ~ lab + group has as many coefficients as runs
    (lambda s: s.update(runs=[dict(s['runs'][0], lab='L1'), dict(s['runs'][1], lab='L2'), dict(s['runs'][2], lab='L1'),
                              dict(s['runs'][3], lab='L3')]), '4 coefficients for 4 runs, so no residual degrees of freedom'),
])
def test_de_declaration_needs_lab_with_two_levels_and_replicates(tmp_path, change, message):
    with pytest.raises(SystemExit, match=message):
        benchmark.load_dataset(de_declaration(tmp_path, change))


def one_lab(spec):
    spec['de']['covariates'] = []
    for run in spec['runs']:
        run['lab'] = 'Lab1'


@pytest.mark.parametrize('change, message', [
    (lambda s: s['de'].update(within='instrument'), 'de.within instrument: every run needs a value that starts with a letter or digit'),  # HiSeq 4000
    (lambda s: s['de'].update(within='the lab'), "de.within must be a column name"),
    (one_lab, 'de.within lab: every run needs a value that starts with a letter or digit'),
    (lambda s: s['runs'][0].update(lab='Lab 1'), 'with at least two different ones'),
    (lambda s: s['runs'][0].update(lab='..'), 'de.within lab: every run needs a value that starts with a letter or digit'),  # not a folder of its own
    (lambda s: s['runs'][0].update(lab='lab1'), 'values that differ only in case would share a folder: Lab1, Lab5, lab1'),
    (lambda s: s['runs'].pop(0), 'de.within lab Lab1: differential expression needs at least two runs in each group, got 1 A and 2 B'),
    # a level named after a normalisation arm would share its metric suffix (#528 review)
    (lambda s: [run.update(lab='rle') for run in s['runs'] if run['lab'] == 'Lab1'], 'de.within lab: rle also names a normalisation arm'),
])
def test_de_within_needs_safe_level_names_and_replicates_in_each_level(tmp_path, change, message):
    with pytest.raises(SystemExit, match=re.escape(message)):
        benchmark.load_dataset(de_declaration(tmp_path, change))


def test_shipped_ratiometric_declarations_declare_their_de_design():
    truseq = benchmark.load_dataset(BENCH / 'datasets/giraldez2018_ratiometric_truseq.yaml')
    nextflex = benchmark.load_dataset(BENCH / 'datasets/giraldez2018_ratiometric_nextflex.yaml')
    assert truseq['de'] == {'covariates': ['lab'], 'within': 'lab'} and nextflex['de'] == {'covariates': []}
    genome = benchmark.load_dataset(BENCH / 'datasets/synthetic_hsa_genome.yaml')
    assert genome['de'] == {} and benchmark.de_kind(genome) == 'synthetic' and benchmark.de_contrast(truseq) == ('A', 'B')
    for path in BENCH.glob('datasets/*.yaml'):
        spec = benchmark.load_dataset(path)  # a scenario (#453) takes its base's `de`
        assert ('de' in spec) == (spec.get('pool') == 'ratiometric' or spec['kind'] == 'mixture' or
                                  spec['name'] in ('synthetic_hsa_genome', 'synthetic_hsa_genome_null', 'synthetic_hsa_genome_unbalanced',
                                                   'gse317995_nextflex_v4', 'gse196633_truseq', 'gse271895_nextflex_v4_lps')), path.name


def test_shipped_lps_declaration_regroups_its_base_by_drug():
    """GSE271895's LPS scenario (#414): its base's samples and runs, grouped by drug, without the 55,677-read library."""
    base = benchmark.load_dataset(BENCH / 'datasets/gse271895_nextflex_v4.yaml')
    lps = benchmark.load_dataset(BENCH / 'datasets/gse271895_nextflex_v4_lps.yaml')
    kept = {s['sample']: s for s in lps['samples']}
    assert {s['sample'] for s in base['samples']} - set(kept) == {'GSM8387790'}
    for sample in base['samples']:
        if sample['sample'] in kept:
            assert kept[sample['sample']] == dict(sample, group=sample['drug']), sample['sample']
    assert lps['de'] == {'contrast': ['LPS', 'DMSO'], 'covariates': ['sirna'], 'within': 'sirna', 'null': {'splits': 50, 'seed': 1}}


def test_de_sets_take_any_column_of_the_runs_as_a_covariate(tmp_path):
    """A covariate other than `lab` (#447): the instrument, from the declaration's runs, not from samples.tsv."""
    spec = benchmark.load_dataset(de_declaration(tmp_path, lambda s: s.update(de={'covariates': ['instrument']})))
    rows = [{'sample': run['run'], 'group': run['group'], 'lab': run['lab'], 'reads': ''} for run in spec['runs']]
    whole, fixed, tmm, rle, tmmwsp = benchmark.de_sets(spec, benchmark.de_units(spec, rows))
    assert whole.design[0] == ('SRR5234383', 'A', {'instrument': 'HiSeq 4000'}) and whole.design[-1][2] == {'instrument': 'HiSeq 2500'}
    assert (whole.suffix, whole.folder, whole.samples, whole.arm) == ('', '', '4 A and 4 B runs', None) and whole.model == de.model_text('A', 'B')
    # the normalisation arms (#453): the whole design again; tmm says so in its model, fixed gets other library sizes
    assert (fixed.suffix, fixed.folder, fixed.arm, tmm.suffix, tmm.folder, tmm.arm) == ('.fixed', 'arm/fixed', 'fixed', '.tmm', 'arm/tmm', 'tmm')
    assert fixed.design == tmm.design == whole.design and fixed.model == whole.model and tmm.model == de.model_text('A', 'B', (), 0, 'tmm')
    assert [(s.folder, s.model) for s in (rle, tmmwsp)] == [('arm/rle', de.model_text('A', 'B', (), 0, 'rle')),
                                                            ('arm/tmmwsp', de.model_text('A', 'B', (), 0, 'tmmwsp'))]  # #527
    sets = benchmark.de_sets(benchmark.load_dataset(BENCH / 'datasets/giraldez2018_ratiometric_truseq.yaml'), benchmark.de_units(spec, rows))
    assert [(s.suffix, s.folder, s.samples, list(s.design[0][2])) for s in sets] == [
        ('', '', '4 A and 4 B runs', ['lab']), ('.Lab1', 'lab/Lab1', '2 A and 2 B runs', []), ('.Lab5', 'lab/Lab5', '2 A and 2 B runs', []),
        ('.fixed', 'arm/fixed', '4 A and 4 B runs', ['lab']), ('.tmm', 'arm/tmm', '4 A and 4 B runs', ['lab']),
        ('.rle', 'arm/rle', '4 A and 4 B runs', ['lab']), ('.tmmwsp', 'arm/tmmwsp', '4 A and 4 B runs', ['lab'])]


def biological_declaration(tmp_path, de_spec, groups=('case', 'case', 'control', 'control', 'other', 'other')):
    spec = {'name': 'bio', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'TruSeq Small RNA Library Prep Kit',
            'methods': ['unitas'], 'data': 'benchmark/smallrna/bio', 'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
            'samples': [{'sample': 'S{}'.format(i), 'group': group, 'patient': 'P{}'.format(i % 2), 'runs': [{'run': 'R{}'.format(i)}]}
                        for i, group in enumerate(groups)]}
    if de_spec is not None:
        spec['de'] = de_spec
    return write(tmp_path / 'bio.yaml', yaml.safe_dump(spec))


def test_a_biological_declaration_names_its_contrast_and_covariates(tmp_path):
    """`de:` for biological datasets (#447): a contrast of two of the samples' groups, with covariates such as the patient."""
    spec = benchmark.load_dataset(biological_declaration(tmp_path, {'contrast': ['case', 'control'], 'covariates': ['patient']}))
    assert benchmark.de_contrast(spec) == ('case', 'control')
    rows = [{'sample': s['sample'], 'library': s['sample'], 'group': s['group'], 'lane': 'merged'} for s in spec['samples']]
    (whole,) = benchmark.de_sets(spec, benchmark.de_units(spec, rows))
    assert whole.design == [('S0', 'case', {'patient': 'P0'}), ('S1', 'case', {'patient': 'P1'}), ('S2', 'control', {'patient': 'P0'}),
                            ('S3', 'control', {'patient': 'P1'})]  # the third group's samples are not in the set
    assert whole.samples == '2 case and 2 control samples' and whole.model == de.model_text('case', 'control', (), 0, de.PRESET, de.PRESET_MIN_COUNT)  # #527's preset
    for de_spec, message in (({}, 'needs a `contrast`, `null` comparisons (#449) or both'),
                             ({'contrast': ['case', 'absent']}, 'de.contrast must name two different groups of the samples'),
                             ({'contrast': ['case', 'case']}, 'de.contrast must name two different groups'),
                             ({'contrast': ['case', 'control'], 'covariates': ['age']}, 'de.covariates age: every sample needs a value'),
                             ({'contrast': ['case', 'control'], 'test': 'deseq2'}, 'takes only `contrast`, `covariates`, `within` and `null`')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            benchmark.load_dataset(biological_declaration(tmp_path, de_spec))
    with pytest.raises(SystemExit, match='at least two samples in each group, got 1 case and 2 control'):
        benchmark.load_dataset(biological_declaration(tmp_path, {'contrast': ['case', 'control']}, ('case', 'control', 'control')))
    # Group labels that YAML reads as numbers (a dose of 100 against 0): samples.tsv has them as text, and so has the contrast.
    spec = benchmark.load_dataset(biological_declaration(tmp_path, {'contrast': [100, 0]}, (100, 100, 0, 0, 10, 10)))
    assert benchmark.de_contrast(spec) == ('100', '0')
    rows = [{'sample': s['sample'], 'library': s['sample'], 'group': str(s['group']), 'lane': 'merged'} for s in spec['samples']]
    (whole,) = benchmark.de_sets(spec, benchmark.de_units(spec, rows))
    assert [(sample, group) for sample, group, _ in whole.design] == [('S0', '100'), ('S1', '100'), ('S2', '0'), ('S3', '0')]
    assert whole.model == de.model_text('100', '0', (), 0, de.PRESET, de.PRESET_MIN_COUNT) and whole.samples == '2 100 and 2 0 samples'
    with pytest.raises(SystemExit, match=re.escape('benchmark/samples.tsv has 1 100 and 2 0 sample(s) for the DE set of the whole dataset')):
        benchmark.de_sets(spec, benchmark.de_units(spec, rows[1:]))  # a project prepared from another declaration
    for contrast in ([100, None], ['', 0], [[100], 0]):
        with pytest.raises(SystemExit, match='de.contrast must name two different groups'):
            benchmark.load_dataset(biological_declaration(tmp_path, {'contrast': contrast}, (100, 100, 0, 0)))


def de_snakemake(cwd, *args):
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(cwd), XDG_CACHE_HOME=str(cwd / '.cache'))
    return subprocess.run([str(Path(sys.executable).with_name('snakemake')), *args], cwd=cwd, env=env, capture_output=True, text=True, timeout=120)


def test_de_snakefile_runs_r_in_the_sartools_image_for_every_set(tmp_path):
    folders = ('', 'lab/L1/', 'lab/L2/')
    for folder in folders:
        for name in de.INPUTS:
            write(tmp_path / 'benchmark/de' / (folder + 'input') / name, 'x\n')
    result = de_snakemake(tmp_path, '-s', str(BENCH / 'de.smk'), '-n')
    assert result.returncode != 0 and 'benchmark/de/levels.tsv not found' in result.stdout + result.stderr  # evaluate writes it
    write(tmp_path / 'benchmark/de/levels.tsv', de.levels_text([('lab', 'L1'), ('lab', 'L2')]))
    write(tmp_path / 'Snakefile', 'include: {!r}\nimport json\nfrom pathlib import Path\n'
          'Path("rules.json").write_text(json.dumps({{r.name: r.container_img for r in workflow.rules}}))\n'.format(str(BENCH / 'de.smk')))
    result = de_snakemake(tmp_path, '--list-rules')
    assert result.returncode == 0, result.stdout + result.stderr
    sartools = 'docker://' + yaml.safe_load((ROOT / 'docker.config').read_text())['docker']['sartools']
    assert json.loads((tmp_path / 'rules.json').read_text()) == {'all': None, 'benchmark_de': sartools, 'benchmark_de_level': sartools}
    elsewhere = tmp_path / 'elsewhere'
    elsewhere.mkdir()
    result = de_snakemake(elsewhere, '-s', str(BENCH / 'de.smk'), '-d', str(tmp_path), '-n', '-p', '--cores', '1')
    assert result.returncode == 0, result.stdout + result.stderr
    for folder in folders:
        assert ('Rscript {0} --counts benchmark/de/{1}input/counts.tsv --library-sizes benchmark/de/{1}input/library_sizes.tsv '
                '--design benchmark/de/{1}input/design.tsv --model benchmark/de/{1}input/model.tsv --results benchmark/de/{1}results.tsv '
                '--record benchmark/de/{1}record.tsv > benchmark/de/{1}de.log 2>&1'.format(BENCH / 'de.R', folder)) in result.stdout
    nulls = tmp_path / 'nulls'  # null comparisons only (#449): no whole set
    for name in de.INPUTS:
        write(nulls / 'benchmark/de/null/case-1/input' / name, 'x\n')
    write(nulls / 'benchmark/de/levels.tsv', de.levels_text([]))
    result = de_snakemake(nulls, '-s', str(BENCH / 'de.smk'), '-n', '--cores', '1')
    assert result.returncode != 0 and 'has no DE set' in result.stdout + result.stderr
    write(nulls / 'benchmark/de/levels.tsv', de.levels_text([('null', 'case-1')]))
    result = de_snakemake(nulls, '-s', str(BENCH / 'de.smk'), '-n', '-p', '--cores', '1')
    assert result.returncode == 0, result.stdout + result.stderr
    assert '--results benchmark/de/null/case-1/results.tsv' in result.stdout and '--results benchmark/de/results.tsv' not in result.stdout


def test_de_snakefile_passes_the_options_the_r_script_defines():
    import re
    defined = set(re.findall(r"make_option\('(--[a-z-]+)'", (BENCH / 'de.R').read_text()))
    passed = set(re.findall(r"(--[a-z-]+) \{", (BENCH / 'de.smk').read_text()))
    assert passed == {'--counts', '--library-sizes', '--design', '--model', '--results', '--record'}
    assert defined == passed | {'--filter-library-sizes'} and "' --filter-library-sizes '" in (BENCH / 'de.smk').read_text()   # optional (#531 review)


def test_de_r_script_writes_the_tests_de_py_reads():
    import re
    tests = re.search(r"^tests <- c\(([^)]*)\)", (BENCH / 'de.R').read_text(), re.M)
    assert tests and tests.group(1) == ', '.join("'{}'".format(t) for t in de.TESTS) and len(de.TEST_NAMES) == len(de.TESTS)


DE_RUNS_BY_LAB = {'A1': ('A', 'L1'), 'A2': ('A', 'L1'), 'A3': ('A', 'L2'), 'A4': ('A', 'L2'),
                  'B1': ('B', 'L1'), 'B2': ('B', 'L1'), 'B3': ('B', 'L2'), 'B4': ('B', 'L2')}


def de_project(tmp_path, runs=DE_RUNS, declared=None):
    """A prepared and quantified ratiometric pool (RATIO: miR-1-3p 4:1, miR-199a-3p 1:1, miR-21-5p 1:8) with `runs`
    ({run: (pool, lab)}; the i-th run of a pool has i more reads), declaring `de: declared` (default: covariates lab);
    UNITAS and miRge3 outputs and the filtered reads, as quant_all --notemp leaves them."""
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/p'
    write(data / 'composition/ratio.csv', RATIO)
    write(data / 'mirbase/23.1/mature.fa', HSA)
    index = {run: [r for r, (g, _) in runs.items() if g == group].index(run) for run, (group, _) in runs.items()}
    amounts = {run: (8 + index[run], 4 + index[run], 1) if group == 'A' else (2, 4 + index[run], 8 + index[run])
               for run, (group, _) in runs.items()}  # reads of miR-1-3p, miR-199a-3p and miR-21-5p
    reads = {run: [ONE] * a + [EQUAL] * b + [TWENTY_ONE] * c for run, (a, b, c) in amounts.items()}
    for run, seqs in reads.items():
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/{}.fastq.gz'.format(run), 'wt') as fh:
            fh.write(''.join('@r{}\n{}TGGAATTCTC\n+\n{}\n'.format(i, s, 'I' * (len(s) + 10)) for i, s in enumerate(seqs)))
    dataset = write(tmp_path / 'ds.yaml', yaml.safe_dump({
        'name': 'p', 'kind': 'pool', 'pool': 'ratiometric', 'organism': 'homo_sapiens', 'libprepkit': 'TruSeq Small RNA Library Prep Kit',
        'methods': ['unitas', 'mirge3'], 'data': 'benchmark/smallrna/p', 'de': declared or {'covariates': ['lab']},
        'composition': {'file': 'ratio.csv', 'url': 'unused', 'sha256': 'unused'},
        'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
        'runs': [{'run': r, 'group': g, 'lab': lab, 'md5': 'unused', 'url': 'unused'} for r, (g, lab) in runs.items()]}))
    project = tmp_path / 'project'
    dump = unitas_dump(ext, 'homo_sapiens', 'Human', {})
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--project', str(project),
                             '--ext-dir', str(ext)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    quant = project / 'data/tmp/smallrna/quant'
    names = list(runs)
    table = [(mirna, [amounts[run][i] for run in names]) for i, mirna in enumerate(['miR-1-3p', 'miR-199a-3p', 'miR-21-5p'])]
    write(quant / 'unitas/mir_counts.tsv', '\t' + '\t'.join(names) + '\n' + ''.join('{}\t{}\n'.format(m, '\t'.join(map(str, v))) for m, v in table))
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,' + ','.join(names) + '\n' + ''.join('hsa-{},{}\n'.format(m, ','.join(map(str, v))) for m, v in table))
    isomir_outputs(quant, DE_SEQUENCES)
    write_records(quant, ['unitas', 'mirge3'], dump=dump)
    for run, seqs in reads.items():
        write_stages(project, run, seqs, seqs, seqs)
        write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', run, 100 + 10 * index[run])  # the `fixed` arm's sizes (#453)
    return project


def de_outputs(project, fits, change=None, drop_last=False, folder='', formula=None, root=None):
    """de.smk's outputs as de.R writes them for the current inputs of the DE set in benchmark/de/`folder` (`root`/`folder`
    for another DE folder): every row and test gets `fits` ({pool_id: (log2fc, pvalue, padj)}); `change` edits the
    record; `drop_last` leaves the table's last line out (a table de.R recorded, but incomplete). The whole dataset's set
    (folder '') brings its normalisation arms (#453) with the same fits, written first, so that a check fails on the
    whole dataset's set as before."""
    if folder == '' and root is None:
        for arm in de.ARMS:
            if (project / 'benchmark/de/arm' / arm / 'input').is_dir():
                de_outputs(project, fits, folder='arm/' + arm, formula='~lab + group')
    base = (project / 'benchmark/de' if root is None else root) / folder
    texts = {name: (base / 'input' / name).read_text() for name in de.INPUTS + (de.FILTER_SIZES,) if (base / 'input' / name).is_file()}
    rows = list(dict.fromkeys(line.split('\t')[0] for line in texts['counts.tsv'].splitlines()[1:]))
    lines = ['\t'.join(de.RESULT_HEADER)] + ['\t'.join([row, test, pool_id] + ['NA' if v is None else str(v) for v in fit])
                                             for row in rows for test in de.TESTS for pool_id, fit in fits.items()]
    results = '\n'.join(lines[:-1] if drop_last else lines) + '\n'
    write(base / 'results.tsv', results)
    record = {'md5_' + Path(name).stem: de.md5(text) for name, text in texts.items()}
    record.update(md5_script=de.md5(de.SCRIPT.read_bytes()), md5_results=de.md5(results), R='R version 4.5.3', edgeR='4.10.7',
                  limma='3.68.5', formula=formula or ('~group' if folder else '~lab + group'), edger='exact test', edger_glm='GLM test', voom='voom')
    record.update(de_record_settings(texts['model.tsv']))
    if change:
        change(record)
    write(base / 'record.tsv', 'field\tvalue\n' + ''.join('{}\t{}\n'.format(k, v) for k, v in record.items()))


DE_FITS = {'hsa-miR-1-3p': (1.8, 0.001, 0.01), 'hsa-miR-199a-3p': (0.1, 0.4, 0.6), 'hsa-miR-21-5p': (-2.5, 0.001, 0.001)}


def de_record_settings(model):
    """The normalisation and filter fields de.R writes in its record for a model.tsv text."""
    fields = dict(line.split('\t', 1) for line in model.splitlines()[1:])
    normalisation = fields.get('normalisation')
    return {'normalisation': '{} factors (calcNormFactors) on the library sizes'.format(de.NORMALISATIONS[normalisation]) if normalisation
            else 'none: the library sizes as given',
            'filter': 'filterByExpr(design = model, min.count = {}) on the library sizes'.format(fields['min_count']) if 'filter' in fields else 'none'}


def evaluate_cmd(project, *args):
    return subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'evaluate', '--project', str(project), *args],
                          capture_output=True, text=True, timeout=120)


def test_evaluate_de_adds_metrics_intervals_and_report(tmp_path):
    project = de_project(tmp_path)
    bench = project / 'benchmark'
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    assert (bench / 'de/input/design.tsv').read_text() == 'sample\tgroup\tlab\nA1\tA\tL1\nA2\tA\tL2\nB1\tB\tL1\nB2\tB\tL2\n'
    assert (bench / 'de/input/library_sizes.tsv').read_text() == ('row\tA1\tA2\tB1\tB2\noracle\t13\t15\t14\t16\n'
                                                                  'unitas\t13.0\t15.0\t14.0\t16.0\nmirge3\t13.0\t15.0\t14.0\t16.0\n')
    assert 'edger_called' not in (bench / 'metrics.tsv').read_text()  # without --de, nothing is scored
    plain_ci = (bench / 'metrics_ci.tsv').read_text().splitlines()
    assert json.loads((bench / 'evaluation.json').read_text())['bootstrap']['skipped'] > 0  # draws without the 1:1 sequence
    de_outputs(project, DE_FITS)
    result = evaluate_cmd(project, '--de')
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['metric'] == ['oracle', 'unitas', 'mirge3']
    assert table['edger_called'] == table['edger_glm_called'] == table['voom_called'] == ['1.0'] * 3
    assert table['edger_false_calls'] == ['0.0'] * 3 and table['edger_offset'] == ['0.1'] * 3
    assert table['edger_fc_bias'] == ['-0.35'] * 3  # median of 1.8 - 2 and -(-2.5 + 3)
    ci = (bench / 'metrics_ci.tsv').read_text().splitlines()
    assert [line for line in ci if not line.startswith(('edger_', 'voom_'))] == plain_ci  # the existing intervals are unchanged
    assert json.loads((bench / 'evaluation.json').read_text())['bootstrap']['skipped'] == 0  # the DE scores use every draw
    assert any(line.startswith('edger_called\tunitas\t1.0\t') for line in ci)
    report = (bench / 'report.md').read_text() + (bench / 'de.md').read_text()   # the DE sections are in de.md (#527)
    assert '## Differential expression' in report and '| 4× | 1 | 1.00 | 1.00 | 1.00 |' in report and '| 1× | 1 | 0.00 |' in report
    assert 'design `~lab + group`' in report and hashlib.sha256((bench / 'de/results.tsv').read_bytes()).hexdigest() in report
    assert "**edgeR's GLM likelihood-ratio test**" in report and 'GLM test: GLM test, design `~lab + group`' in report
    assert 'share of its sequences with reads that have a fractional count: unitas 0.0, mirge3 0.0.' in report
    summary_md = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(summary_md)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert '| voom_called: designed changes called (limma-voom) |' in summary_md.read_text()   # the preset's test in the summary (#527)


def test_evaluate_de_within_each_lab_scores_each_lab_and_against_the_oracle(tmp_path):
    project = de_project(tmp_path, DE_RUNS_BY_LAB, {'covariates': ['lab'], 'within': 'lab'})
    bench = project / 'benchmark'
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    assert (bench / 'de/levels.tsv').read_text() == 'column\tlevel\nlab\tL1\nlab\tL2\narm\tfixed\narm\ttmm\narm\trle\narm\ttmmwsp\n'
    # #453: the fixed arm gives every row each run's filtered reads (the reports' kept reads); tmm keeps the workflow's sizes
    fixed = [line.split('\t') for line in (bench / 'de/arm/fixed/input/library_sizes.tsv').read_text().splitlines()]
    assert fixed[0] == ['row', 'A1', 'A2', 'A3', 'A4', 'B1', 'B2', 'B3', 'B4'] and fixed[1][1:] == fixed[2][1:] == fixed[3][1:]
    assert fixed[1][1:3] == ['87.0', '97.0']   # 100 and 110 reads in, 13 discarded by the passes
    assert (bench / 'de/arm/tmm/input/library_sizes.tsv').read_text() == (bench / 'de/input/library_sizes.tsv').read_text()
    assert (bench / 'de/arm/tmm/input/model.tsv').read_text() == de.model_text('A', 'B', (), 0, 'tmm')
    assert (bench / 'de/lab/L2/input/design.tsv').read_text() == 'sample\tgroup\nA3\tA\nA4\tA\nB3\tB\nB4\tB\n'  # ~ group
    assert (bench / 'de/lab/L2/input/library_sizes.tsv').read_text().splitlines()[1] == 'oracle\t17\t19\t18\t20'
    assert (bench / 'de/lab/L1/input/counts.tsv').read_text().splitlines()[0] == 'row\tfeature\tA1\tA2\tB1\tB2'
    assert (bench / 'de/lab/L1/input/model.tsv').read_text() == (bench / 'de/input/model.tsv').read_text() == de.model_text('A', 'B')
    assert (bench / 'de/input/design.tsv').read_text().splitlines()[0] == 'sample\tgroup\tlab'  # the whole pool's stays
    plain_ci = (bench / 'metrics_ci.tsv').read_text().splitlines()
    for folder in ('', 'lab/L1'):
        de_outputs(project, DE_FITS, folder=folder)
    result = evaluate_cmd(project, '--de')
    assert result.returncode != 0 and 'no lab/L2/results.tsv or lab/L2/record.tsv in' in result.stderr
    de_outputs(project, DE_FITS, folder='lab/L2')
    result = evaluate_cmd(project, '--de')
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['edger_called.L1'] == table['voom_called.L2'] == table['edger_glm_called'] == ['1.0'] * 3
    assert table['edger_fc_error_vs_oracle.L2'] == table['voom_own_false_calls'] == ['', '0.0', '0.0']  # nothing for the oracle
    ci = (bench / 'metrics_ci.tsv').read_text().splitlines()
    assert [line for line in ci if not line.startswith(('edger_', 'voom_'))] == plain_ci  # the existing intervals are unchanged
    assert any(line.startswith('edger_discordant_vs_oracle.L1\tunitas\t0.0\t') for line in ci)
    report = (bench / 'report.md').read_text() + (bench / 'de.md').read_text()   # the DE sections are in de.md (#527)
    main = report.split('## Differential expression')[0]
    assert '| edger_fc_error_vs_oracle |  | 0.0 | 0.0 |' in main and '.L1 |' not in main  # each lab's metrics have their own table
    assert '### Within each lab' in report and '| L2 | called | 1.0 | 1.0 | 1.0 |' in report and '|  | fc_error_vs_oracle |  | 0.0 | 0.0 |' in report
    assert 'L1: 2 A and 2 B runs, design `~group` (edgeR 4.10.7, limma 3.68.5); `de/lab/L1/results.tsv` SHA-256 `{}`.'.format(
        hashlib.sha256((bench / 'de/lab/L1/results.tsv').read_bytes()).hexdigest()) in report
    assert '.L1' not in (bench / 'report.md').read_text().split('## Uncertainty')[1] and '\tunitas\tmirge3\t' in (bench / 'differences.tsv').read_text()
    arms = report.split('### Normalisation arms')[1]   # the whole design side by side in the three normalisations (#453)
    assert '| workflow | called | 1.0 | 1.0 | 1.0 |' in arms and '| fixed | called |' in arms and '| tmm | called |' in arms and '|  | offset |' in arms
    assert table['voom_offset.fixed'] and '### Within each lab' in report.split('### Normalisation arms')[0]
    assert any(line.startswith('edger_fc_shift_vs_oracle.L1\tunitas\tmirge3\t') for line in (bench / 'differences.tsv').read_text().splitlines())
    summary_md = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(summary_md)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    # the DE row among the headline metrics; the comparison with the oracle's fits stays in the report (#534)
    assert '| voom_called: designed changes called (limma-voom) |' in summary_md.read_text() and 'voom_fc_error_vs_oracle:' not in summary_md.read_text()


@pytest.mark.parametrize('case, message', [
    ('level missing', 'no lab/L1/results.tsv or lab/L1/record.tsv in'),
    ('level stale', 'lab/L2/results.tsv comes from other inputs or another de.R (counts)'),
])
def test_evaluate_de_within_each_lab_stops_before_writing(tmp_path, case, message):
    project = de_project(tmp_path, DE_RUNS_BY_LAB, {'covariates': ['lab'], 'within': 'lab'})
    bench = project / 'benchmark'
    assert evaluate_cmd(project).returncode == 0
    for folder in ('', 'lab/L2') if case == 'level missing' else ('', 'lab/L1', 'lab/L2'):
        de_outputs(project, DE_FITS, (lambda r: r.update(md5_counts='0' * 32)) if folder == 'lab/L2' and case == 'level stale' else None, folder=folder)
    names = ['metrics.tsv', 'report.md', 'evaluation.json', 'per_sequence.tsv', 'de/levels.tsv'] + \
        ['de/{}input/{}'.format(folder, name) for folder in ('', 'lab/L1/', 'lab/L2/') for name in de.INPUTS]
    before = {name: (bench / name).read_text() for name in names}
    result = evaluate_cmd(project, '--de')
    assert result.returncode != 0 and message in result.stderr, result.stderr
    assert {name: (bench / name).read_text() for name in names} == before


def no_de(project):
    path = project / 'benchmark/dataset.yaml'
    spec = yaml.safe_load(path.read_text())
    spec.pop('de')
    path.write_text(yaml.safe_dump(spec))


def equimolar(project):
    no_de(project)
    path = project / 'benchmark/dataset.yaml'
    path.write_text(path.read_text().replace('pool: ratiometric', 'pool: equimolar'))


@pytest.mark.parametrize('case, message', [
    ('equimolar', 'biological datasets, not this equimolar dataset'),
    ('undeclared', "declares no `de:`"),
    ('no results', 'no results.tsv or record.tsv'),
    ('other inputs', 'comes from other inputs or another de.R (counts)'),
    ('other script', 'comes from other inputs or another de.R (script)'),
    ('other results', 'is not the table de.R recorded'),
    ('new counts', 'comes from other inputs or another de.R (counts, library_sizes)'),
    ('incomplete', '1 expected lines missing'),
])
def test_evaluate_de_stops_early(tmp_path, case, message):
    project = de_project(tmp_path)
    bench = project / 'benchmark'
    assert evaluate_cmd(project).returncode == 0
    if case in ('other inputs', 'other script', 'other results', 'new counts', 'incomplete'):
        changes = {'other inputs': lambda r: r.update(md5_counts='0' * 32), 'other script': lambda r: r.update(md5_script='0' * 32)}
        de_outputs(project, DE_FITS, changes.get(case), drop_last=case == 'incomplete')
    if case == 'other results':  # an older table beside the current record, e.g. after a partial restore
        write(bench / 'de/results.tsv', (bench / 'de/results.tsv').read_text().replace('\t1.8\t', '\t2.8\t'))
    if case == 'new counts':  # the method's counts changed after de.smk ran
        write(project / 'data/tmp/smallrna/benchmark/mirge3/miR.Counts.csv',
              'miRNA,A1,A2,B1,B2\nhsa-miR-1-3p,9,9,2,2\nhsa-miR-199a-3p,4,5,4,5\nhsa-miR-21-5p,1,1,8,9\n')
        isomir_outputs(project / 'data/tmp/smallrna/quant', DE_SEQUENCES)  # the same run's isomiR table
    {'equimolar': equimolar, 'undeclared': no_de}.get(case, lambda p: None)(project)
    names = ['metrics.tsv', 'report.md', 'evaluation.json', 'common.tsv', 'per_sequence.tsv', 'filter_stages.tsv'] + \
        ['de/input/' + name for name in de.INPUTS]
    before = {name: (bench / name).read_text() for name in names}
    result = evaluate_cmd(project, '--de')
    assert result.returncode != 0 and message in result.stderr, result.stderr
    assert {name: (bench / name).read_text() for name in names} == before  # nothing published, no supporting table rewritten


def test_a_biological_dataset_goes_through_the_de_step_without_scores(tmp_path):
    """#447: a biological dataset that declares `de:` gets the inputs of de.smk for its contrast, with a covariate, and
    `evaluate --de` reports what each method tests and calls; nothing is scored, since no change is known."""
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/bio'
    write(data / 'mirbase/23.1/mature.fa', BLOOD)
    reads = ['TAGCAGCACGTAAATATTGGCG'] * 6 + ['TAGCTTATCAGACTGATGTTGA'] * 3
    names = ['GSM{}'.format(i) for i in range(1, 10)]
    groups = dict(zip(names, ['case'] * 4 + ['control'] * 4 + ['other']))
    labs = dict(zip(names, ['L1', 'L1', 'L2', 'L2'] * 2 + ['L1']))
    for i, name in enumerate(names):
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/SRR{}.fastq.gz'.format(i), 'wt') as fh:
            fh.write(''.join('@SRR{}.{} NB1:1:FC:1:11101:1:{}/1\n{}TGGAATTCTC\n+\n{}\n'.format(i, j, j, s, 'I' * (len(s) + 10))
                             for j, s in enumerate(reads)))
    dataset = write(tmp_path / 'bio.yaml', yaml.safe_dump({
        'name': 'bio', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
        'methods': ['unitas', 'mirge3'], 'data': 'benchmark/smallrna/bio', 'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
        'de': {'contrast': ['case', 'control'], 'covariates': ['lab'], 'within': 'lab'},
        'samples': [{'sample': name, 'group': groups[name], 'lab': labs[name],
                     'runs': [{'run': 'SRR{}'.format(i), 'lane': 1, 'md5': 'unused', 'url': 'unused'}]} for i, name in enumerate(names)]}))
    cmd = [sys.executable, str(BENCH / 'benchmark.py')]

    def prepared(folder, *options):
        project = tmp_path / folder
        result = subprocess.run(cmd + ['prepare', '--dataset', str(dataset), '--project', str(project), '--ext-dir', str(ext), *options],
                                capture_output=True, text=True, timeout=60)
        assert result.returncode == 0, result.stderr
        samples = list(yaml.safe_load((project / 'config.yaml').read_text())['samples'])
        quant = project / 'data/tmp/smallrna/quant'
        rows = [('miR-16-5p', [700 + 10 * k for k in range(len(samples))]), ('miR-21-5p', [300 - 10 * k for k in range(len(samples))]),
                ('miR-451a', [1] * len(samples))]
        write(quant / 'unitas/mir_counts.tsv', '\t' + '\t'.join(samples) + '\n' + ''.join('{}\t{}\n'.format(n, '\t'.join(map(str, v))) for n, v in rows))
        write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,' + ','.join(samples) + '\n' + ''.join('hsa-{},{}\n'.format(n, ','.join(map(str, v)))
                                                                                         for n, v in rows[:2]))
        isomir_outputs(quant)
        write_records(quant, ['unitas', 'mirge3'], dump=unitas_dump(ext, 'homo_sapiens', 'Human', {}))
        for sample in samples:
            write(project / 'data/tmp/smallrna/filter/cutadapt/{}_R1.fastq'.format(sample),
                  ''.join('@r{}\n{}\n+\n{}\n'.format(j, s, 'I' * len(s)) for j, s in enumerate(reads)))
            write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', sample, 100)
        return project

    project = prepared('merged')
    bench = project / 'benchmark'
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    design = (bench / 'de/input/design.tsv').read_text().splitlines()
    assert design[:3] == ['sample\tgroup\tlab', 'GSM1\tcase\tL1', 'GSM2\tcase\tL1'] and len(design) == 9  # GSM9 is in neither group
    assert (bench / 'de/input/model.tsv').read_text() == de.model_text('case', 'control', (), 0, de.PRESET, de.PRESET_MIN_COUNT)
    assert (bench / 'de/levels.tsv').read_text() == 'column\tlevel\nlab\tL1\nlab\tL2\n'
    assert (bench / 'de/lab/L2/input/design.tsv').read_text() == 'sample\tgroup\nGSM3\tcase\nGSM4\tcase\nGSM7\tcontrol\nGSM8\tcontrol\n'
    counts = (bench / 'de/input/counts.tsv').read_text().splitlines()
    assert counts[0] == 'row\tfeature\t' + '\t'.join(names[:8]) and 'unitas\tMIMAT0000069\t' + '\t'.join(str(700 + 10 * k) for k in range(8)) in counts
    assert 'mirge3\tMIMAT0001631' + '\t0' * 8 in counts  # a miRNA only UNITAS reports: every row lists every feature
    assert (bench / 'de/input/library_sizes.tsv').read_text() == ('row\t' + '\t'.join(names[:8]) + '\nunitas' + '\t1001.0' * 8 + '\n'
                                                                  'mirge3' + '\t1000.0' * 8 + '\n')
    assert '## Differential expression' not in (bench / 'report.md').read_text()
    metrics_before = (bench / 'metrics.tsv').read_text()
    result = evaluate_cmd(project, '--de')
    assert result.returncode != 0 and 'no results.tsv or record.tsv' in result.stderr
    fits = {'MIMAT0000069': (0.4, 0.001, 0.01), 'MIMAT0000076': (-0.6, 0.001, 0.02), 'MIMAT0001631': (None, None, None)}
    de_outputs(project, fits)
    de_outputs(project, fits, folder='lab/L1')
    de_outputs(project, dict(fits, MIMAT0000076=(-0.6, 0.2, 0.3)), folder='lab/L2')  # in L2, miR-21-5p is not called
    result = evaluate_cmd(project, '--de')
    assert result.returncode == 0, result.stderr
    report = (bench / 'report.md').read_text() + (bench / 'de.md').read_text()   # the DE sections are in de.md (#527)
    assert 'case against control over the 3' not in (bench / 'report.md').read_text() and 'is in `de.md` (#527)' in (bench / 'report.md').read_text()
    assert (bench / 'de.md').read_text().startswith('# Differential expression: ') and 'case against control over the 3' in (bench / 'de.md').read_text()
    assert '## Differential expression' in report and 'case against control over the 3 miRNAs any method reports' in report
    whole, lab1, lab2 = (bench / 'de.md').read_text().split('## Differential expression')[1].split('\n**')[1:4]  # a table per DE set, each lab's too
    assert whole.startswith('All samples of the contrast** (4 case and 4 control samples)') and lab2.startswith('L2** (2 case and 2 control samples)')
    assert "| edgeR's exact test | tested | 2 | 2 |" in whole and '|  | up | 1 | 1 |' in whole and '|  | down | 1 | 1 |' in whole
    assert '|  | down | 1 | 1 |' in lab1 and '|  | down | 0 | 0 |' in lab2 and '|  | up | 1 | 1 |' in lab2
    for folder in ('', 'lab/L1/', 'lab/L2/'):
        sha = hashlib.sha256((bench / 'de' / folder / 'results.tsv').read_bytes()).hexdigest()
        assert '`de/{}results.tsv` SHA-256 `{}`'.format(folder, sha) in report
    assert (bench / 'metrics.tsv').read_text() == metrics_before  # the calls are reported, not scored
    lanes = prepared('lanes', '--lanes')
    assert evaluate_cmd(lanes).returncode == 0 and not (lanes / 'benchmark/de').exists()  # lanes of one library are no replicates
    result = evaluate_cmd(lanes, '--de')
    assert result.returncode != 0 and 'was prepared with --lanes' in result.stderr


# isomiR level (#454): the routes' per-sequence counts, variants and scores.

import isomirs  # noqa: E402

MMU_192, MMU_194, MMU_204 = 'CTGACCTATGAATTGACAGCC', 'TGTAACAGCAACTCCATGTGGA', 'TTCCCTTTGTCATCCTATGCCT'
MMU_192_T = MMU_192[:4] + 'T' + MMU_192[5:]  # a substitution
MMU_MATURE = {'mmu-miR-192-5p': ('MIMAT0000517', MMU_192), 'mmu-miR-194-5p': ('MIMAT0000224', MMU_194), 'mmu-miR-204-5p': ('MIMAT0000237', MMU_204)}
MIRTOP_COLUMNS = '\t'.join(adapters.MIRTOP_ANNOTATION)


def native_isomir_outputs(quant):
    """Each isomiR route's count table and per-sequence output for samples S01 and S02, consistent as the routes write
    them; returns mirflowz's annotation."""
    # the official routes' exported objects: X is the default layer, so the canonical read and the tailed one, not the
    # substitution; an arm feature (no accession) holds a read without placement, in no default count
    for route, prefix in (('unitas', ''), ('biocore', 'mmu-')):
        export = quant / route / 'export'
        write(quant / route / 'mir_counts.tsv', '\tS01\tS02\n{0}miR-192-5p\t45\t45\n{0}miR-194-5p\t5\t0\n'.format(prefix))  # the route's own table
        write(export / 'mir_features.tsv', 'mirna_id\tkind\tmirbase_accession\tcounted_in\n{0}miR-192-5p\tmature\tMIMAT0000517\tall\n'
              '{0}miR-194-5p\tmature\tMIMAT0000224\tall\n{0}mir-192-3p\tarm\t\tall_forms\n'.format(prefix))
        write(export / 'mir_counts.tsv', 'mirna_id\tS01\tS02\n{0}miR-192-5p\t40\t45\n{0}miR-194-5p\t5\t0\n{0}mir-192-3p\t0\t0\n'.format(prefix))
        write(export / 'isomir_counts_anno.tsv', 'isomir_id\tread\tmirna\thairpin\tplacement\tiso_5p\tiso_3p\tiso_add3p\tiso_snv\n' + ''.join(
            '{0}|{1}\t{0}\t{1}\th\t{2}\n'.format(read, prefix + mirna, variant) for read, mirna, variant in (
                (MMU_192, 'miR-192-5p', 'placed\t0\t0\t0\t0'), (MMU_192 + 'A', 'miR-192-5p', 'placed\t0\t0\t1\t0'),
                (MMU_192_T, 'miR-192-5p', 'placed\t0\t0\t0\t1'), (MMU_194, 'miR-194-5p', 'placed\t0\t0\t0\t0'),
                ('GGGGCCCCAAAATTTTGGGG', 'mir-192-3p', 'no_mature\tNA\tNA\tNA\tNA'))))
        write(export / 'isomir_counts.tsv', 'isomir_id\tS01\tS02\n{0}|{4}miR-192-5p\t35\t45\n{0}A|{4}miR-192-5p\t5\t0\n{1}|{4}miR-192-5p\t5\t0\n'
              '{2}|{4}miR-194-5p\t5\t0\n{3}|{4}mir-192-3p\t2\t0\n'.format(MMU_192, MMU_192_T, MMU_194, 'GGGGCCCCAAAATTTTGGGG', prefix))
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,S01,S02\nmmu-miR-192-5p,45,45\nmmu-miR-194-5p/204-5p,25,25\nmmu-miR-9999-5p,0,0\n')
    write(quant.parent / 'benchmark/mirge3/mapped.csv', 'Sequence,annotFlag,exact miRNA,hairpin miRNA,mature tRNA,primary tRNA,snoRNA,rRNA,ncrna others,'
          'mRNA,isomiR miRNA,S01,S02\n'
          '{0},1,mmu-miR-192-5p,,,,,,,,,40,45\n{0}AA,1,,,,,,,,,mmu-miR-192-5p,5,0\n'
          '{1},1,mmu-miR-204-5p,,,,,,,,,25,25\n'   # a merge group member: counted on the group
          'AAAACCCCGGGGTTTTACGTAC,1,mmu-miR-9999-5p,,,,,,,,,1,0\n'  # one exact read in the project: the route drops the miRNA
          'GCATTGGTGGTTCAGTGGTAGA,1,,,tRNA-Gly,,,,,,,9,9\n'.format(MMU_192, MMU_194))
    write(quant.parent / 'benchmark/mirge3/lib/mouse/annotation.Libs/mouse_merges_miRBase.csv', 'mmu-miR-194-5p/204-5p,mmu-miR-194-5p,mmu-miR-204-5p\n')
    write(quant.parent / 'benchmark/smrnaseq/mirna.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\t45\nmmu-miR-194-5p\t25\t0\n')
    write(quant.parent / 'benchmark/smrnaseq/joined_samples_mirtop.tsv', MIRTOP_COLUMNS + '\tS01\tS02\n'
          'iso-1\t{0}\tmmu-miR-192-5p\tNA\t0\t0\t0\t0\t0\t0\t0\t0\t40\t45\n'
          'iso-2\t{0}AA\tmmu-miR-192-5p\tiso_add3p:2\t0\t0\t2\t0\t0\t0\tAA\t0\t5\t0\n'
          'iso-3\t{1}\tmmu-miR-194-5p\tNA\t0\t0\t0\t0\t0\t0\t0\t0\t25\t0\n'
          'iso-3\t{1}\tmmu-miR-204-5p\tNA\t0\t0\t0\t0\t0\t0\t0\t0\t25\t0\n'.format(MMU_192, MMU_194))  # a UID's second row is not counted
    write(quant.parent / 'benchmark/biocore_miraligner/mirna.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\t44.5\nmmu-miR-194-5p\t12.5\t0\nmmu-miR-204-5p\t12.5\t0\n')
    write(quant.parent / 'benchmark/biocore_miraligner/S01/isomir.tsv', 'isomiR\tcount\nmmu-miR-192-5p_{0}_0;0;0;0\t40\nmmu-miR-192-5p_{0}AA_0;0;0;aa\t5\n'
          'mmu-miR-192-5p_{2}_5TA;0;0;0\t3\nmmu-miR-194-5p_{1}_0;0;0;0\t12.5\nmmu-miR-204-5p_{1}_0;0;0;0\t12.5\n'.format(
              MMU_192, MMU_194, MMU_192.replace('ACC', 'TCC', 1)))  # a substitution: out of the mature table
    write(quant.parent / 'benchmark/biocore_miraligner/S02/isomir.tsv', 'isomiR\tcount\nmmu-miR-192-5p_{}_0;0;0;0\t44.5\n'.format(MMU_192))
    # biocore_htseq: a sequence counts in full for every miRNA it overlaps (miR-194-5p and miR-204-5p share one here)
    write(quant.parent / 'benchmark/biocore_htseq/htseq_counts.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t45\t45\nmmu-miR-194-5p\t25\t0\nmmu-miR-204-5p\t25\t0\n')
    write(quant.parent / 'benchmark/biocore_htseq/S01/isomir.tsv', 'isomiR\tcount\nmmu-miR-192-5p_{0}\t40\nmmu-miR-192-5p_{0}AA\t5\n'
          'mmu-miR-194-5p_{1}\t25\nmmu-miR-204-5p_{1}\t25\n'.format(MMU_192, MMU_194))
    write(quant.parent / 'benchmark/biocore_htseq/S02/isomir.tsv', 'isomiR\tcount\nmmu-miR-192-5p_{}\t45\n'.format(MMU_192))
    # a plain row: the reads of the annotated mature; isomiR rows in genome orientation (miR-204-5p on the minus strand)
    write(quant.parent / 'benchmark/mirflowz/all_mirna_counts.tab', 'ID\tS01\tS02\nmmu-miR-192-5p\t40\t40\nmmu-miR-192-5p|0|2|23M|23|{}AA\t5\t5\n'
          'mmu-miR-204-5p|0|0|22M|22|{}\tNA\t3\n'.format(MMU_192, adapters.reverse_complement(MMU_204)))
    write_records(quant, ['unitas', 'mirge3', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner', 'mirflowz'])
    return write(quant.parent / 'mirflowz.gff3', '19\t.\tmiRNA\t1\t30\t.\t+\t.\tID=MIMAT0000224_1;Alias=MIMAT0000224;Name=mmu-miR-194-2-5p\n'
                 '18\t.\tmiRNA\t1\t33\t.\t+\t.\tID=MIMAT0000517;Alias=MIMAT0000517;Name=mmu-miR-192-5p\n'
                 '2\t.\tmiRNA\t1\t34\t.\t-\t.\tID=MIMAT0000237;Alias=MIMAT0000237;Name=mmu-miR-204-5p\n')


def test_isomir_table_counts_as_each_route_counts_its_mirnas(tmp_path):
    quant = tmp_path / 'quant'
    gff = native_isomir_outputs(quant)
    methods = ['unitas', 'biocore', 'mirge3', 'smrnaseq', 'biocore_htseq', 'biocore_miraligner', 'mirflowz', 'tesmall']
    rows, without = adapters.isomir_table(methods, quant, NAME_TO_ID, 'mmu-', gff, mature=MMU_MATURE)
    assert without == ['tesmall']
    got = {(m, s, n, q): (i, label, c) for m, s, n, i, q, label, c in rows}
    for route, prefix in (('unitas', ''), ('biocore', 'mmu-')):  # the rows of the default layer: the tail, not the substitution
        assert got[(route, 'S01', prefix + 'miR-192-5p', MMU_192 + 'A')] == ('MIMAT0000517', '', 5.0)  # no labels
        assert got[(route, 'S01', prefix + 'miR-192-5p', MMU_192)][2] == 35 and (route, 'S01', prefix + 'miR-192-5p', MMU_192_T) not in got
        assert not any(m == route and n.endswith('mir-192-3p') for m, _, n, _ in got)  # no placement: in all_forms only
    assert got[('mirge3', 'S01', 'mmu-miR-194-5p/204-5p', MMU_194)] == ('MIMAT0000224', 'canonical', 25.0)  # folded on the group
    assert got[('mirge3', 'S01', 'mmu-miR-192-5p', MMU_192 + 'AA')] == ('MIMAT0000517', 'isomiR', 5.0)
    assert not any(m == 'mirge3' and n == 'mmu-miR-9999-5p' for m, _, n, _ in got)  # fewer than 2 exact reads
    assert ('smrnaseq', 'S01', 'mmu-miR-204-5p', MMU_194) not in got and got[('smrnaseq', 'S01', 'mmu-miR-194-5p', MMU_194)][2] == 25
    assert got[('smrnaseq', 'S01', 'mmu-miR-192-5p', MMU_192 + 'AA')][1] == 'isomiR' and got[('smrnaseq', 'S01', 'mmu-miR-192-5p', MMU_192)][1] == 'canonical'
    assert got[('biocore_miraligner', 'S01', 'mmu-miR-192-5p', MMU_192 + 'AA')] == ('MIMAT0000517', 'isomiR', 5.0)
    assert not any(m == 'biocore_miraligner' and q.startswith('CTGTCC') for m, _, _, q in got)  # the substitution
    assert got[('biocore_htseq', 'S01', 'mmu-miR-192-5p', MMU_192 + 'AA')] == ('MIMAT0000517', '', 5.0)  # no labels
    assert got[('biocore_htseq', 'S01', 'mmu-miR-194-5p', MMU_194)] == ('MIMAT0000224', '', 25.0)  # in full for both miRNAs
    assert got[('biocore_htseq', 'S01', 'mmu-miR-204-5p', MMU_194)] == ('MIMAT0000237', '', 25.0)
    assert got[('mirflowz', 'S01', 'mmu-miR-192-5p', MMU_192)] == ('MIMAT0000517', 'canonical', 40.0)  # a plain row: the mature
    assert got[('mirflowz', 'S02', 'mmu-miR-204-5p', MMU_204)] == ('MIMAT0000237', 'isomiR', 3.0)  # minus strand: reverse complemented
    assert ('mirflowz', 'S01', 'mmu-miR-204-5p', MMU_204) not in got
    common = adapters.common_table(methods[:-1], quant, NAME_TO_ID, 'mmu-', gff)
    adapters.check_isomirs(rows, common, methods[:-1])
    with pytest.raises(ValueError, match='need its annotation'):
        adapters.isomir_table(['mirflowz'], quant, NAME_TO_ID, 'mmu-')
    with pytest.raises(ValueError, match='mirflowz miRNA mmu-miR-192-5p is not on a strand'):
        adapters.isomir_table(['mirflowz'], quant, NAME_TO_ID, 'mmu-', write(tmp_path / 'other.gff3', gff.read_text().splitlines()[0] + '\n'))
    write(quant.parent / 'benchmark/biocore_htseq/S02/isomir.tsv', 'isomiR\tcount\nodd_name_{}\t45\n'.format(MMU_192))  # split at the last _
    assert [r[2:5] for r in adapters.biocore_htseq_isomirs(quant, NAME_TO_ID) if r[1] == 'S02'] == [('odd_name', '', MMU_192)]
    write(quant.parent / 'benchmark/biocore_htseq/S02/isomir.tsv', 'isomiR\tcount\nmmu-miR-192-5p{}\t45\n'.format(MMU_192))
    with pytest.raises(ValueError, match=r'S02/isomir.tsv:2: expected `<miRNA>_<sequence>` and a count'):
        adapters.biocore_htseq_isomirs(quant, NAME_TO_ID)
    write(quant.parent / 'benchmark/smrnaseq/mirna.tsv', 'miRNA\tS01\tS02\nmmu-miR-192-5p\t46\t45\nmmu-miR-194-5p\t25\t0\n')
    with pytest.raises(ValueError, match=r'smrnaseq isomiR rows do not add up .* smrnaseq S01 mmu-miR-192-5p: 45 in the isomiR rows, 46'):
        adapters.check_isomirs(rows, adapters.common_table(methods[:-1], quant, NAME_TO_ID, 'mmu-', gff), methods[:-1])
    with open(quant / 'unitas/export/isomir_counts.tsv', 'a') as fh:
        fh.write('ACGT|miR-1-3p\t1\t0\n')
    with pytest.raises(ValueError, match='ACGT|miR-1-3p is not in isomir_counts_anno.tsv'):
        adapters.isomir_table(['unitas'], quant, NAME_TO_ID, 'mmu-')
    with open(quant / 'biocore/export/mir_counts.tsv', 'a') as fh:
        fh.write('mmu-miR-1-3p\t1\t0\n')
    with pytest.raises(ValueError, match='feature mmu-miR-1-3p is not in mir_features.tsv'):
        adapters.biocore(quant, NAME_TO_ID)


LET7 = 'TGAGGTAGTAGGTTGTATAGTT'
LET7_HAIRPIN = 'CCGGA' + LET7 + 'TTCAGG'


@pytest.mark.parametrize('read, hairpin, expected, kind', [
    (LET7, LET7_HAIRPIN, (0, 0, '', 0), 'canonical'),
    (LET7[:-2], None, (0, -2, '', 0), '3p_trim'),
    (LET7 + 'T', LET7_HAIRPIN, (0, 1, '', 0), '3p_templated'),       # the hairpin's next base
    (LET7 + 'A', LET7_HAIRPIN, (0, 0, 'A', 0), '3p_add'),            # not the hairpin's
    (LET7 + 'T', None, (0, 0, 'T', 0), '3p_longer'),                 # without the hairpin, templated or not
    ('A' + LET7, LET7_HAIRPIN, (-1, 0, '', 0), '5p'),
    (LET7[1:], None, (1, 0, '', 0), '5p'),
    (LET7[:8] + 'C' + LET7[9:], None, (0, 0, '', 1), 'substitution'),
    (LET7[:-5], None, None, 'other'),                                # beyond 3 nt
    ('A' + LET7, None, None, 'other'),                               # upstream of the mature, no hairpin
])
def test_isomir_variant_places_the_read_on_its_mature(read, hairpin, expected, kind):
    v = isomirs.variant(read, LET7, hairpin)
    assert (tuple(v) if v else None) == expected and isomirs.kind(v, templated_known=hairpin is not None) == kind


def test_isomir_synthetic_scores_against_the_truth():
    a, b, random_read = LET7, 'TAGCTTATCAGACTGATGTTGA', 'ACGTACGTACGTACGTACGT'
    truth = [{'sample': 'M1', 'class': 'canonical', 'mature_id': 'A', 'sequence': a, 'count': '10', 'errors': '0'},
             {'sample': 'M1', 'class': '3p_trim_1', 'mature_id': 'A', 'sequence': a[:-1], 'count': '4', 'errors': '0'},
             {'sample': 'M1', 'class': '3p_add_A', 'mature_id': 'A', 'sequence': a + 'A', 'count': '2', 'errors': '0'},
             {'sample': 'M1', 'class': 'canonical', 'mature_id': 'A', 'sequence': 'C' + a[1:], 'count': '1', 'errors': '1'},
             {'sample': 'M1', 'class': 'random', 'mature_id': '', 'sequence': random_read, 'count': '3', 'errors': '0'},
             {'sample': 'M1', 'class': 'canonical', 'mature_id': 'B', 'sequence': b, 'count': '5', 'errors': '0'},
             {'sample': 'P1', 'class': 'canonical', 'mature_id': 'A', 'sequence': a, 'count': '99', 'errors': '0'}]
    samples = [{'sample': 'M1', 'kind': 'mixed'}, {'sample': 'P1', 'kind': 'probe'}]
    rows = [('m', 'M1', 'a', 'A', a, 'canonical', 10), ('m', 'M1', 'a', 'A', a[:-1], 'canonical', 3), ('m', 'M1', 'a', 'A', a + 'A', 'isomiR', 2),
            ('m', 'M1', 'b', 'B', random_read, 'isomiR', 1), ('m', 'M1', 'b', 'B', b, 'isomiR', 5), ('m', 'M1', 'a', 'A', 'GGGGGGGGGGGGGGGGGG', 'isomiR', 2),
            ('m', 'P1', 'a', 'A', a, 'canonical', 50), ('u', 'M1', 'a', 'A', a[:-1], '', 4)]
    values, classes = isomirs.synthetic_scores(truth, rows, samples, ['m', 'u'], {})
    assert classes == {'canonical': 15, '3p_trim_1': 4, '3p_add_A': 2, 'substituted': 1}  # mixed samples only
    m = values['m']
    assert [m['isomir_recovered_' + c] for c in ('canonical', '3p_trim_1', '3p_add_A', 'substituted')] == [1.0, 0.75, 1.0, 0.0]
    assert m['isomir_recovered'] == 0.8333  # (3 + 2) of the 6 true isomiR reads
    assert m['isomir_misassigned'] == 0.0435 and m['isomir_not_in_sample'] == 0.087  # 1 and 2 of its 23 reads in M1
    assert m['isomir_as_canonical'] == 0.2308 and m['canonical_as_isomir'] == 0.7143  # 3 of 13 canonical labels, 5 of 7 isomiR labels
    assert values['u']['isomir_recovered'] == 0.6667 and 'isomir_as_canonical' not in values['u']  # no labels, no label metrics
    assert isomirs.synthetic_keys(classes)[-4:] == ['isomir_recovered_canonical', 'isomir_recovered_3p_add_A', 'isomir_recovered_3p_trim_1',
                                                   'isomir_recovered_substituted']


def test_a_read_from_two_truth_classes_keeps_both_counts():
    """#577 review: a sequencing error can make the read a designed A-to-I edit gives; the classes keep their own true
    reads, and what a method reports for the read is shared between them in proportion."""
    a = LET7
    edited = a[:4] + 'G' + a[5:] if a[4] == 'A' else 'G' + a[1:]
    truth = [{'sample': 'M1', 'class': 'edited', 'mature_id': 'A', 'sequence': edited, 'count': '30', 'errors': '0'},
             {'sample': 'M1', 'class': 'canonical', 'mature_id': 'A', 'sequence': edited, 'count': '10', 'errors': '1'},
             {'sample': 'M1', 'class': 'canonical', 'mature_id': 'A', 'sequence': a, 'count': '60', 'errors': '0'}]
    samples = [{'sample': 'M1', 'kind': 'mixed'}]
    rows = [('m', 'M1', 'a', 'A', a, '', 60), ('m', 'M1', 'a', 'A', edited, '', 20)]
    values, classes = isomirs.synthetic_scores(truth, rows, samples, ['m'], {})
    assert classes == {'edited': 30, 'substituted': 10, 'canonical': 60}   # each class its own true reads, in either row order
    assert isomirs.synthetic_scores(truth[::-1], rows, samples, ['m'], {})[1] == classes
    assert values['m']['isomir_recovered_edited'] == pytest.approx(0.5, abs=1e-4)   # 20 of 40 reported: 15 of 30 edited
    assert values['m']['isomir_recovered_substituted'] == pytest.approx(0.5, abs=1e-4)   # and 5 of 10 substituted


def test_isomir_pool_scores_against_the_oracle_and_the_artefact_floor():
    exact = [{'pool_id': 'E1', 'sequence': LET7, 'mature_ids': ['A']}]
    shifted = [{'pool_id': 'H1', 'sequence': 'TAGCTTATCAGACTGATGTTG', 'mature_ids': ['B']}]
    oracle = {'S1': {LET7: 10, 'TAGCTTATCAGACTGATGTTG': 4}, 'S2': {LET7: 6}}
    rows = [('m', 'S1', 'a', 'A', LET7, '', 8), ('m', 'S2', 'a', 'A', LET7, '', 6), ('m', 'S1', 'b', 'B', 'TAGCTTATCAGACTGATGTTG', '', 5),
            ('m', 'S1', 'a', 'A', LET7 + 'A', '', 2), ('m', 'S1', 'c', 'C', 'TTTTTTTTTTTTTTTTTTTT', '', 9), ('m', 'S1', 'a', 'A', '', '', 7)]
    values, kinds = isomirs.pool_scores(rows, exact, shifted, exact + shifted, oracle, ['m'], {'A': LET7, 'B': 'TAGCTTATCAGACTGATGTTGA'})
    assert values['m'] == {'exact_sequence_recovered': 0.875, 'shifted_isomir_recovered': 1.0, 'shifted_isomir_within_2fold': 1.0,
                           'artefact_share': 0.0952}  # 14 of 16; 4 of 4; 6/5; 2 of the 21 reads on pool miRNAs
    assert kinds['m'] == {'3p_longer': 2}


def test_isomir_biological_scores_describe_the_routes():
    rows = [('m', 'S1', 'a', 'A', LET7, '', 30), ('m', 'S1', 'a', 'A', LET7[:-1], '', 10), ('m', 'S2', 'a2', 'A2', LET7, '', 5),
            ('n', 'S1', 'a', 'A', LET7, '', 40), ('n', 'S1', 'a', 'A', LET7 + 'T', '', 10), ('m', 'S1', 'x', '', 'ACGTACGTACGTACGTACGT', '', 7)]
    id_to_seq = {'A': LET7, 'A2': LET7}
    values, kinds, overlap = isomirs.biological_scores(rows, ['m', 'n'], id_to_seq, isomirs.representatives(id_to_seq))
    assert values == {'m': {'isomir_share': 0.2222, 'isomirs_detected': 2}, 'n': {'isomir_share': 0.2, 'isomirs_detected': 2}}
    assert kinds['m'] == {'canonical': 35, '3p_trim': 10} and kinds['n'] == {'canonical': 40, '3p_longer': 10}
    assert overlap == {('m', 'n'): 0.3333}  # the mature sequence of the 3 detected


def test_isomir_tallies_add_up_a_bootstrap_draw():
    """#459: a resample of the units (repeats allowed) adds up their tallies; fixed units count in every draw."""
    tally = isomirs.Tally({'a': {'x': 1}, 'b': {'x': 2}, '': {'x': 10}}, ['x'], fixed=('',))
    assert tally.sum() == {'x': 13} and tally.sum(['a', 'a']) == {'x': 12} and tally.sum(['b', 'not-a-unit']) == {'x': 12}
    exact = [{'pool_id': 'E1', 'sequence': LET7, 'mature_ids': ['A']}]
    shifted = [{'pool_id': 'H1', 'sequence': 'TAGCTTATCAGACTGATGTTG', 'mature_ids': ['B']}]
    oracle = {'S1': {LET7: 10, 'TAGCTTATCAGACTGATGTTG': 4}, 'S2': {LET7: 6}}
    rows = [('m', 'S1', 'a', 'A', LET7, '', 8), ('m', 'S2', 'a', 'A', LET7, '', 6), ('m', 'S1', 'b', 'B', 'TAGCTTATCAGACTGATGTTG', '', 5),
            ('m', 'S1', 'a', 'A', LET7 + 'A', '', 2)]
    tallies, _ = isomirs.pool_tallies(rows, exact, shifted, exact + shifted, oracle, ['m'], {'A': LET7})
    assert isomirs.pool_values(tallies) == isomirs.pool_scores(rows, exact, shifted, exact + shifted, oracle, ['m'], {'A': LET7})[0]
    assert isomirs.pool_values(tallies, exact * 2, shifted, ['S1']) == {'m': {
        'exact_sequence_recovered': 0.8,          # 8 of the oracle's 10, twice
        'shifted_isomir_recovered': 1.0, 'shifted_isomir_within_2fold': 1.0,
        'artefact_share': 0.16}}                  # 2 + 2 of the 10 + 10 + 5 reads on pool miRNAs in S1


# Null comparisons (#449): the samples of one group split in two, so every call is false.

def test_null_splits_halve_each_group_balanced_on_the_design():
    units = [('S{}'.format(i), 'case' if i < 6 else 'ctrl', {'lab': 'L1' if i % 2 else 'L2'}) for i in range(10)]
    units += [('T0', 'tiny', {'lab': 'L1'}), ('T1', 'tiny', {'lab': 'L2'})]
    splits = de.null_splits(units, 50, 1, ['lab'])
    assert splits == de.null_splits(units, 50, 1, ['lab']) and de.null_splits(units, 3, 1, ['lab']) != de.null_splits(units, 3, 2, ['lab'])
    assert set(splits) == {'case', 'ctrl'}  # tiny has fewer than 4 samples
    assert len(splits['case']) == 9 and len(splits['ctrl']) == 2  # every distinct balanced split: 3 x 3, and 2 x 2 halved by mirroring
    lab = {s: f['lab'] for s, _, f in units}
    for x, y in splits['case']:  # two odd strata (3 L1, 3 L2): their odd samples go to the halves in turn
        assert sorted(x + y) == ['S{}'.format(i) for i in range(6)] and sorted(lab[s] for s in x) == ['L1', 'L2', 'L2']
    assert len({tuple(sorted([tuple(x), tuple(y)])) for x, y in splits['ctrl']}) == 2  # never a split and its mirror
    assert len(de.null_splits(units, 3, 1)['case']) == 3  # without columns: plain random halves


def test_null_splits_leave_a_pairing_column_out():
    """#449, GSE196633: a column with a value of its own for every sample of a group (the patient of a tumour/normal
    pair) neither stratifies the group's splits nor enters their design; the others still do."""
    import benchmark
    units = [('{}{}'.format(g, i), g, {'patient': 'P{}'.format(i), 'lab': 'L{}'.format(i % 2)}) for g in ('T', 'N') for i in range(6)]
    splits = de.null_splits(units, 50, 1, ['patient'])
    assert len(splits['T']) == 10 and all(len(x) == len(y) == 3 for x, y in splits['T'])   # every 3 x 3 split, not one
    assert de.null_splits(units, 50, 1, ['patient', 'lab']) == de.null_splits(units, 50, 1, ['lab'])
    group = [u for u in units if u[1] == 'T']
    assert benchmark.null_covariates(group, ['patient', 'lab']) == ['lab']
    gap = [(s, g, dict(f, patient=None if s == 'T5' else f['patient'])) for s, g, f in group]
    assert not de.unique_within(gap, 'patient') and benchmark.null_covariates(gap, ['patient']) == ['patient']   # left to the checks


def test_null_scores_count_every_call_as_false():
    features = ['F1', 'F2', 'F3']

    def results(fits):
        return {('m', test, f): fit for test in de.TESTS for f, fit in fits.items()}

    splits = [(results({'F1': (1.0, 0.001, 0.01), 'F2': (0.1, 0.04, 0.3), 'F3': (None, None, None)}), features),  # 1 of 2 tested called
              (results({'F1': (0.2, 0.5, 0.9), 'F2': (0.1, 0.6, 0.9), 'F3': (0.0, 0.9, 0.9)}), features)]          # nothing called
    values, spread, called = de.null_scores(splits, ['m'])
    assert values['m']['edger_null_called'] == 0.25 and spread['m']['voom'] == (0.0, 0.5)  # the median of 1/2 and 0/3
    assert values['m']['voom_null_any'] == 0.5 and values['m']['edger_glm_null_p05'] == 0.4  # 2 of the 5 tested p-values
    assert called['edger'] == {('m', 'F1'): 1} and sorted(de.null_keys())[:3] == ['edger_glm_null_any', 'edger_glm_null_called', 'edger_glm_null_p05']
    lines = de.null_lines(values, spread, called, ['m'], [('case', 6, 2)], lambda f: 'name-' + f, lambda row, f: 12.0)
    assert '| null_called (range) | 0.25 (0.0–0.5) |' in lines and '| name-F1 | 1/1/1 (12) |' in lines and 'case (6 samples) 2' in lines[3]
    # a split the row tested nothing in (e.g. a fit without normalisation factors) counts in none of the scores (#530 review)
    untested = (results({'F1': (None, None, None), 'F2': (None, None, None), 'F3': (None, None, None)}), features)
    with_untested, _, _ = de.null_scores(splits + [untested], ['m'])
    assert with_untested == values
    alone, _, _ = de.null_scores([untested], ['m'])
    assert all(math.isnan(v) for v in alone['m'].values())


def test_null_comparisons_in_a_declaration(tmp_path):
    groups = ('case',) * 4 + ('control',) * 4 + ('other',)
    spec = benchmark.load_dataset(biological_declaration(tmp_path, {'null': {'splits': 5, 'seed': 1}, 'covariates': ['patient']}, groups))
    assert benchmark.de_contrast(spec) is None  # null comparisons only
    rows = [{'sample': s['sample'], 'library': s['sample'], 'group': str(s['group']), 'lane': 'merged'} for s in spec['samples']]
    sets = benchmark.de_sets(spec, benchmark.de_units(spec, rows))
    assert [s.folder for s in sets] == ['null/case-1', 'null/case-2', 'null/control-1', 'null/control-2']  # other: one sample
    assert sorted(g for _, g, _ in sets[0].design) == ['x', 'x', 'y', 'y'] and sets[0].samples == '2 x and 2 y samples of case'
    assert sets[0].design[0][2] == {'patient': 'P0'} and sets[0].model == de.model_text('x', 'y', (), 0, de.PRESET, de.PRESET_MIN_COUNT)
    for declared, message in (({'null': {'splits': 0, 'seed': 1}}, 'de.null takes `splits`'), ({'null': {'splits': 5}}, 'de.null takes `splits`'),
                              ({'null': {'splits': 5, 'seed': 1}}, 'de.null needs a group with at least 4 samples')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            benchmark.load_dataset(biological_declaration(tmp_path, declared))
    spec = benchmark.load_dataset(biological_declaration(tmp_path, {'null': {'splits': 5, 'seed': 1}, 'within': 'patient'}, groups))
    (first, *_) = benchmark.de_sets(spec, benchmark.de_units(spec, rows))
    assert first.design[0][2] == {} and sorted(g for s, g, _ in first.design if s in ('S0', 'S2')) == ['x', 'y']  # within balances only
    members = [('S0', 'case', {'site': 'A', 'patient': 'P0'}), ('S1', 'case', {'site': 'A', 'patient': 'P0'}),
               ('S2', 'case', {'site': 'A', 'patient': 'P1'})]
    assert benchmark.null_covariates(members, ['site', 'patient']) == ['patient']  # the group's samples share a site
    assert benchmark.null_covariates(members[1:], ['site', 'patient']) == []  # one patient per sample: a pairing, left out


def biological_de_project(tmp_path, declared):
    """A prepared biological project whose `de:` is `declared`: GSM1-GSM9, 4 case, 4 control and 1 other, over labs L1 and
    L2, with UNITAS and miRge3 counts and the filtered reads."""
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/bio'
    write(data / 'mirbase/23.1/mature.fa', BLOOD)
    reads = ['TAGCAGCACGTAAATATTGGCG'] * 6 + ['TAGCTTATCAGACTGATGTTGA'] * 3
    names = ['GSM{}'.format(i) for i in range(1, 10)]
    groups = dict(zip(names, ['case'] * 4 + ['control'] * 4 + ['other']))
    labs = dict(zip(names, ['L1', 'L1', 'L2', 'L2'] * 2 + ['L1']))
    for i, name in enumerate(names):
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/SRR{}.fastq.gz'.format(i), 'wt') as fh:
            fh.write(''.join('@SRR{}.{} NB1:1:FC:1:11101:1:{}/1\n{}TGGAATTCTC\n+\n{}\n'.format(i, j, j, s, 'I' * (len(s) + 10))
                             for j, s in enumerate(reads)))
    dataset = write(tmp_path / 'bio.yaml', yaml.safe_dump({
        'name': 'bio', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
        'methods': ['unitas', 'mirge3'], 'data': 'benchmark/smallrna/bio', 'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
        'de': declared, 'samples': [{'sample': name, 'group': groups[name], 'lab': labs[name],
                                     'runs': [{'run': 'SRR{}'.format(i), 'lane': 1, 'md5': 'unused', 'url': 'unused'}]} for i, name in enumerate(names)]}))
    project = tmp_path / 'project'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--project', str(project),
                             '--ext-dir', str(ext)], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    samples = list(yaml.safe_load((project / 'config.yaml').read_text())['samples'])
    quant = project / 'data/tmp/smallrna/quant'
    rows = [('miR-16-5p', [700 + 10 * k for k in range(len(samples))]), ('miR-21-5p', [300 - 10 * k for k in range(len(samples))]),
            ('miR-451a', [1] * len(samples))]
    write(quant / 'unitas/mir_counts.tsv', '\t' + '\t'.join(samples) + '\n' + ''.join('{}\t{}\n'.format(n, '\t'.join(map(str, v))) for n, v in rows))
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,' + ','.join(samples) + '\n' + ''.join('hsa-{},{}\n'.format(n, ','.join(map(str, v)))
                                                                                     for n, v in rows[:2]))
    isomir_outputs(quant)
    write_records(quant, ['unitas', 'mirge3'], dump=unitas_dump(ext, 'homo_sapiens', 'Human', {}))
    for sample in samples:
        write(project / 'data/tmp/smallrna/filter/cutadapt/{}_R1.fastq'.format(sample),
              ''.join('@r{}\n{}\n+\n{}\n'.format(j, s, 'I' * len(s)) for j, s in enumerate(reads)))
        write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', sample, 100)
    return project


def test_evaluate_reports_null_comparisons(tmp_path):
    project = biological_de_project(tmp_path, {'contrast': ['case', 'control'], 'covariates': ['lab'], 'within': 'lab',
                                               'null': {'splits': 3, 'seed': 1}})
    bench = project / 'benchmark'
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    nulls = ['null/case-1', 'null/case-2', 'null/control-1', 'null/control-2']  # labs halved: 2 distinct splits of each group
    assert (bench / 'de/levels.tsv').read_text() == 'column\tlevel\nlab\tL1\nlab\tL2\n' + ''.join('{}\t{}\n'.format(*f.split('/')) for f in nulls)
    design = (bench / 'de/null/case-1/input/design.tsv').read_text().splitlines()
    assert design[0] == 'sample\tgroup\tlab' and sorted(line.split('\t')[1] for line in design[1:]) == ['x', 'x', 'y', 'y']
    assert {line.split('\t')[2] for line in design[1:] if line.split('\t')[1] == 'x'} == {'L1', 'L2'}  # one of each lab in a half
    assert (bench / 'de/null/case-1/input/model.tsv').read_text() == de.model_text('x', 'y', (), 0, de.PRESET, de.PRESET_MIN_COUNT)
    assert (bench / 'de/input/design.tsv').read_text().splitlines()[:2] == ['sample\tgroup\tlab', 'GSM1\tcase\tL1']  # the contrast's, as before
    fits = {'MIMAT0000069': (0.4, 0.001, 0.01), 'MIMAT0000076': (-0.6, 0.3, 0.6), 'MIMAT0001631': (None, None, None)}
    for folder in ['', 'lab/L1', 'lab/L2'] + nulls[:-1]:
        de_outputs(project, fits, folder=folder)
    before = (bench / 'metrics.tsv').read_text()
    result = evaluate_cmd(project, '--de')
    assert result.returncode != 0 and 'null/control-2/results.tsv' in result.stderr and (bench / 'metrics.tsv').read_text() == before
    de_outputs(project, fits, folder=nulls[-1])
    result = evaluate_cmd(project, '--de')
    assert result.returncode == 0, result.stderr
    gff = write(tmp_path / 'human_MirGeneDB.gff3', MIRGENEDB_GFF)   # the null calls per MirGeneDB stratum (#493)
    result = evaluate_cmd(project, '--de', '--mirgenedb', str(gff))
    assert result.returncode == 0, result.stderr
    strata = {line.split('\t')[0]: line.split('\t')[1:] for line in (project / 'benchmark/metrics.tsv').read_text().splitlines()}
    assert strata['edger_null_called.mirgenedb'] == ['1.0', '1.0'] and strata['edger_null_called.star'] == ['0.0', '0.0']   # miR-16-5p, miR-21-5p
    assert strata['null_tested.mirgenedb'] == ['1.0', '1.0'] and '**Null comparisons by stratum**' in (project / 'benchmark/de.md').read_text() \
        and '**Null comparisons by stratum**' not in (project / 'benchmark/report.md').read_text()  # the downstream layer's (#532 review)
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['edger_null_called'] == ['0.5', '0.5'] and table['voom_null_any'] == ['1.0', '1.0']  # 1 of 2 tested, in every split
    assert table['edger_glm_null_p05'] == ['0.5', '0.5'] and not any(line.split('\t')[0].endswith(('_null_called', '_null_any'))
                                                                    for line in (bench / 'metrics_ci.tsv').read_text().splitlines())
    report = (bench / 'report.md').read_text() + (bench / 'de.md').read_text()   # the DE sections are in de.md (#527)
    assert '## Null comparisons' in report and 'case (4 samples) 2; control (4 samples) 2' in report
    assert '| null_called (range) | 0.5 (0.5–0.5) | 0.5 (0.5–0.5) |' in report and '| hsa-miR-16-5p | 4/4/4 (' in report
    assert '## Differential expression' in report  # the contrast is still described
    summary_md = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(summary_md)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert '| voom_null_p05: null comparisons: share with p ≤ 0.05 (0.05 when calibrated) |' in summary_md.read_text()   # headline (#534)


def test_evaluate_null_comparisons_without_a_contrast(tmp_path):
    project = biological_de_project(tmp_path, {'null': {'splits': 1, 'seed': 7}})
    bench = project / 'benchmark'
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    assert not (bench / 'de/input').exists() and (bench / 'de/levels.tsv').read_text() == 'column\tlevel\nnull\tcase-1\nnull\tcontrol-1\n'
    assert (bench / 'de/null/case-1/input/design.tsv').read_text().splitlines()[0] == 'sample\tgroup'  # no covariates declared
    for folder in ('null/case-1', 'null/control-1'):
        de_outputs(project, {'MIMAT0000069': (0.1, 0.5, 0.9), 'MIMAT0000076': (0.2, 0.04, 0.9), 'MIMAT0001631': (None, None, None)}, folder=folder)
    result = evaluate_cmd(project, '--de')
    assert result.returncode == 0, result.stderr
    report = (bench / 'report.md').read_text() + (bench / 'de.md').read_text()   # the DE sections are in de.md (#527)
    assert '\n## Differential expression\n' not in report and 'No route called any miRNA in any split.' in report
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['voom_null_called'] == ['0.0', '0.0'] and table['edger_null_p05'] == ['0.5', '0.5']


def test_mirflowz_annotation_is_the_one_the_project_run_recorded(tmp_path):
    """#440: the extended annotation is in the mirflowz reference's gff-<ID> folder that quant_reference records; a
    record written before #440 has no mirna_gff_id, and its run read the annotation from the reference's prepared/."""
    project, reference = tmp_path / 'project', tmp_path / 'ext/mirflowz/mirbase-23.1_ensembl-116/mus_musculus'
    record = project / 'data/tmp/smallrna/benchmark/mirflowz/reference.tsv'
    name = 'extended_mirna_annotation_6_nt.gff3'
    with pytest.raises(SystemExit, match='--mirflowz-gff'):
        benchmark.mirflowz_annotation(project)
    write(record, 'field\tvalue\tsource\nmirna_database\tmirbase\tx\nreference\t{}\tconfiguration\nmirna_gff_id\tabc123\tconfiguration\n'.format(reference))
    with pytest.raises(SystemExit, match=re.escape('no mirflowz annotation at {}'.format(reference / 'gff-abc123/annotation' / name))):
        benchmark.mirflowz_annotation(project)
    for folder in ('gff-abc123/annotation', 'gff-other/annotation', 'prepared'):  # other corrections' and the old layout's too
        write(reference / folder / name, '')
    assert benchmark.mirflowz_annotation(project) == reference / 'gff-abc123/annotation' / name
    write(record, 'field\tvalue\tsource\nmirna_database\tmirbase\tx\nreference\t{}\tconfiguration\n'.format(reference))
    assert benchmark.mirflowz_annotation(project) == reference / 'prepared' / name


# Every route on every dataset, and a state for each declared route (#448)

def test_every_declaration_lists_every_route():
    for path in sorted((BENCH / 'datasets').glob('*.yaml')):
        assert sorted(benchmark.load_dataset(path)['methods']) == sorted(adapters.ADAPTERS), path.name


def test_gse317995_is_declared_in_full_and_per_group_takes_the_quick_run(tmp_path):
    spec = benchmark.load_dataset(BENCH / 'datasets/gse317995_nextflex_v4.yaml')
    assert len(spec['samples']) == 30 and collections.Counter(s['group'] for s in spec['samples']) == {
        'Adenomyosis': 10, 'Fertile control': 10, 'Infertile control': 10}
    assert all(sorted(run['lane'] for run in s['runs']) == [1, 2, 3, 4] for s in spec['samples'])
    assert len(fill.targets(spec, tmp_path)) == 1 + 3 + 120  # mature.fa, the other_rna sources (#415), the runs
    quick = benchmark.select_per_group(spec, 2)  # the two lowest-numbered of each group, as declared before #448
    assert [s['sample'] for s in quick['samples']] == ['GSM9484173', 'GSM9484174', 'GSM9484193', 'GSM9484194', 'GSM9484183', 'GSM9484184']
    assert spec['de'] == {'null': {'splits': 50, 'seed': 1}} and 'de' not in quick   # #449: halves need 4 samples per group
    assert benchmark.select_per_group(spec, 4)['de'] == spec['de']
    with pytest.raises(SystemExit, match='--per-group is for biological datasets'):
        benchmark.select_per_group(benchmark.load_dataset(BENCH / 'datasets/giraldez2018_equimolar_truseq.yaml'), 2)


def test_routes_not_evaluated_get_a_state_in_the_report_and_the_summary(tmp_path):
    """A route left out at prepare is `not run`; a route whose checks fail is `stopped` and the others are scored
    without it; benchmark/not_run.tsv gives the reason of a route not run by hand; the summary shows the state."""
    ext, dataset, reads = biological_dataset(tmp_path)
    spec = yaml.safe_load(dataset.read_text())
    write(dataset, yaml.safe_dump(dict(spec, methods=['unitas', 'mirge3', 'tinyrna'])))
    project = tmp_path / 'project'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--project', str(project),
                             '--ext-dir', str(ext), '--methods', 'unitas,mirge3'], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    saved = yaml.safe_load((project / 'benchmark/dataset.yaml').read_text())
    assert saved['methods'] == ['unitas', 'mirge3'] and saved['not_selected'] == ['tinyrna']
    quant = project / 'data/tmp/smallrna/quant'
    write(quant / 'unitas/mir_counts.tsv', '\tGSM1\nmiR-16-5p\t700\nmiR-21-5p\t300\n')   # miRge3 did not finish: no count table
    write_records(quant, ['unitas'], dump=unitas_dump(ext, 'homo_sapiens', 'Human', {}))
    isomir_outputs(quant)
    write(project / 'data/tmp/smallrna/filter/cutadapt/GSM1_R1.fastq', ''.join('@r{}\n{}\n+\n{}\n'.format(i, s, 'I' * len(s)) for i, s in enumerate(reads)))
    write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', 'GSM1', 100)
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    bench = project / 'benchmark'
    routes = (bench / 'routes.tsv').read_text().splitlines()
    assert routes == ['route\tstate\treason', 'unitas\tevaluated\t',
                      'mirge3\tstopped\tcount table missing (benchmark/mirge3/miR.Counts.csv); run the benchmark workflow there (`benchmark_all`)',
                      'tinyrna\tnot run\tnot selected at prepare']
    assert 'benchmark.py: mirge3 stopped, scored without it: count table missing' in result.stderr
    report = (bench / 'report.md').read_text()
    assert '## Routes' in report and '| tinyrna | not run | not selected at prepare |' in report
    assert (bench / 'metrics.tsv').read_text().splitlines()[0] == 'metric\tunitas'   # scored without the stopped route
    write(bench / 'not_run.tsv', 'route\treason\nmirge3\tneeds more memory than the run had\n')
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    assert 'mirge3\tnot run\tneeds more memory than the run had' in (bench / 'routes.tsv').read_text() and 'stopped' not in result.stderr
    summary_md = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(summary_md)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    text = summary_md.read_text()
    corner = next(line for line in text.splitlines() if line.startswith('| [project]') and 'UNITAS' in line)   # the compact table's header
    # routes not run in any project of the section: one line, no columns (#534)
    assert corner.endswith('| UNITAS |') and '| not run |' not in text and '| stopped |' not in text
    assert 'Declared but not run here: miRge3, tiny-count.' in text or 'Declared but not run here: tiny-count, miRge3.' in text
    write(bench / 'routes.tsv', 'route\tstate\treason\nunitas\tstopped\tedited\n')   # not the published file: the summary refuses it
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(summary_md)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'incomplete or inconsistent evaluation' in result.stderr
    write(bench / 'not_run.tsv', 'route\treason\nmirflowz\tnot declared here\n')
    result = evaluate_cmd(project)
    assert result.returncode != 0 and 'not_run.tsv: mirflowz not declared for this project' in result.stderr


def test_a_bare_null_key_in_a_declaration_is_named(tmp_path):
    """#449: YAML reads `null:` as YAML's null, not as the key `null`; the declaration says to quote it."""
    groups = ('case',) * 4 + ('control',) * 4
    quoted = biological_declaration(tmp_path, {'null': {'splits': 2, 'seed': 1}}, groups)
    assert "'null':" in quoted.read_text()  # as PyYAML writes it, and as a declaration must
    assert benchmark.load_dataset(quoted)['de']['null'] == {'splits': 2, 'seed': 1}
    bare = write(tmp_path / 'bare.yaml', quoted.read_text().replace("'null':", 'null:'))
    with pytest.raises(SystemExit, match=re.escape("`de` has a key that YAML reads as null; write the null comparisons' key quoted, `'null':`")):
        benchmark.load_dataset(bare)


# Knockout cells as a negative control for miRNA counts (#452)

def knockout_common(rows):
    """Common-table rows from {(method, sample): {accession: count}}."""
    return [(m, s, i, i, c) for (m, s), counts in rows.items() for i, c in counts.items()]


def test_knockout_metrics_on_hand_made_counts():
    """Reads per million filtered reads, each knockout sample against the controls of its level; per miRNA a ratio
    for those with at least 10 control reads on average, surviving above 25%; survivors per method, only one method's,
    and every method's."""
    a = {'P1': {'X': 100, 'Y': 40, 'Z': 4, 'W': 20, 'V': 10, 'U': 50}, 'P2': {'X': 100, 'Y': 40, 'Z': 5, 'W': 20, 'V': 10, 'U': 50},
         'K1': {'X': 2, 'Y': 40, 'W': 20, 'U': 100}, 'K2': {'X': 1, 'Y': 30, 'U': 50}, 'P3': {'X': 100}, 'D1': {'X': 3}}
    b = {s: dict(c) for s, c in a.items()}
    b['K1'] = {'X': 2, 'W': 20, 'V': 20, 'U': 100}       # Y gone; V kept
    b['K2'] = {'X': 1, 'V': 5, 'U': 50}
    common = knockout_common({**{('a', s): c for s, c in a.items()}, **{('b', s): c for s, c in b.items()}})
    kept = {'P1': 1e6, 'P2': 1e6, 'K1': 2e6, 'K2': 1e6, 'P3': 1e6, 'D1': 1e6}   # K1 sequenced twice as deep
    units = [('P1', 'Parental', '1'), ('P2', 'Parental', '1'), ('K1', 'DROSHA KO', '1'), ('K2', 'DROSHA KO', '1'),
             ('P3', 'Parental', '2'), ('D1', 'DICER KO', '2')]
    result = biological.knockout(common, ['a', 'b'], kept, units, 'Parental')
    level1 = (224 + 225) / 2                                                       # set 1 controls' miRNA RPM
    assert result['a']['share']['DROSHA KO'] == pytest.approx((162 / 2 / level1 + 81 / level1) / 2)
    assert result['a']['share']['DICER KO'] == pytest.approx(3 / 100)              # against the set 2 control only
    assert result['a']['control_rpm'] == pytest.approx((224 + 225 + 100) / 3)
    ratios = result['a']['ratios']['DROSHA KO']
    assert set(ratios) == {'X', 'Y', 'W', 'V', 'U'}                                # Z: 4.5 control reads on average
    assert ratios['X'] == pytest.approx((100.0, 1.5, 0.01))                         # K1's 2 reads are 1 per million
    assert ratios['Y'][2] == pytest.approx((0.5 + 0.75) / 2) and ratios['W'][2] == pytest.approx(0.25)
    assert set(result['a']['ratios']['DICER KO']) == {'X'}                         # Y and the rest: no set 2 control reads
    per, every = biological.survivors(result, ['a', 'b'], 'DROSHA KO')
    assert per['a']['surviving'] == {'Y', 'U'} and per['b']['surviving'] == {'V', 'U'}   # W at exactly 25% does not survive
    assert every == {'U'} and per['a']['only'] == {'Y'} and per['b']['only'] == {'V'} and per['a']['tested'] == 5
    assert per['a']['only_reads'] == pytest.approx(35) and per['b']['only_reads'] == pytest.approx(12.5)


def knockout_declaration(tmp_path, change=None):
    spec = yaml.safe_load((BENCH / 'datasets/gse77989_hct116_knockouts.yaml').read_text())
    if change:
        change(spec)
    write(tmp_path / 'knockout_expected_hsa.tsv', (BENCH / 'datasets/knockout_expected_hsa.tsv').read_text())
    return write(tmp_path / 'ko.yaml', yaml.safe_dump(spec))


def test_the_knockout_declaration_lists_its_runs_and_pairs_each_knockout_with_its_set(tmp_path):
    spec = benchmark.load_dataset(BENCH / 'datasets/gse77989_hct116_knockouts.yaml')
    runs = [run for s in spec['samples'] for run in s['runs']]
    assert len(runs) == 9 and [t[3].name for t in fill.targets(spec, tmp_path)][4:] == ['{}.fastq.gz'.format(r['run']) for r in runs]  # after 3 other_rna
    assert collections.Counter(s['group'] for s in spec['samples']) == {'Parental': 3, 'DROSHA KO': 2, 'XPO5 KO': 2, 'DICER KO': 2}
    assert {s['group'] for s in spec['samples'] if s['set'] == 1} == {'Parental', 'DROSHA KO'}
    table = [{'sample': s['sample'], 'library': s['sample'], 'group': s['group']} for s in spec['samples']]
    units = benchmark.knockout_units(spec, table)
    assert ('GSM2064272', 'DROSHA KO', '1') in units and ('GSM2064274', 'Parental', '2') in units
    for change, message in ((lambda s: s.update(knockout={'control': 'Parental'}), 'must name two different groups'),
                            (lambda s: s['knockout'].update(survival='Parental'), 'must name two different groups'),
                            (lambda s: s['knockout'].update(control='Wild type'), 'must name two different groups'),
                            (lambda s: s['knockout'].update(normalise='miR-320a'), 'takes only `control`, `survival`, `within` and `expected`'),
                            (lambda s: s['knockout'].update(expected='lists/expected.tsv'), 'knockout.expected names a file next to the declaration'),
                            (lambda s: s['knockout'].update(expected='absent.tsv'), 'absent.tsv not found'),
                            (lambda s: s['samples'][0].pop('set'), "knockout.within is 'set', but not every sample has it"),
                            (lambda s: s['samples'][7].update(set=3), 'no Parental sample with the same set as GSM2064277')):
        with pytest.raises(SystemExit) as error:
            benchmark.load_dataset(knockout_declaration(tmp_path, change))
        assert message in str(error.value), (message, str(error.value))
    assert benchmark.load_dataset(knockout_declaration(tmp_path))['knockout']['expected'] == 'knockout_expected_hsa.tsv'
    pool = yaml.safe_load((BENCH / 'datasets/giraldez2018_equimolar_truseq.yaml').read_text())
    with pytest.raises(SystemExit, match='is for biological datasets'):
        benchmark.load_dataset(write(tmp_path / 'pool.yaml', yaml.safe_dump(dict(pool, knockout={'control': 'A', 'survival': 'B'}))))


def knockout_project(tmp_path, other_rna=None, sequences=None, expected=None, name='project', prepare=()):
    """A prepared knockout project (#452): P1, P2 (Parental) and K1, K2 (DROSHA KO), UNITAS and miRge3 counts; with
    `other_rna`, the declaration's other_rna (#415) and {source: file text} filled in place; `sequences`, the isomiR
    outputs' read sequences; `expected`, the text of a knockout.expected list next to the declaration; `name`, the project
    directory; `prepare`, more prepare options (e.g. --set, #417)."""
    ext = tmp_path / 'ext'
    data = ext / 'benchmark/smallrna/ko'
    write(data / 'mirbase/23.1/mature.fa', BLOOD)
    reads = ['TAGCAGCACGTAAATATTGGCG'] * 6 + ['TAGCTTATCAGACTGATGTTGA'] * 3
    names, groups = ['P1', 'P2', 'K1', 'K2'], ['Parental', 'Parental', 'DROSHA KO', 'DROSHA KO']
    for i in range(len(names)):
        (data / 'fastq').mkdir(parents=True, exist_ok=True)
        with gzip.open(data / 'fastq/SRR{}.fastq.gz'.format(i), 'wt') as fh:
            fh.write(''.join('@SRR{}.{}\n{}TGGAATTCTC\n+\n{}\n'.format(i, j, s, 'I' * (len(s) + 10)) for j, s in enumerate(reads)))
    spec = {'name': 'ko', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'TruSeq Small RNA Library Prep Kit',
            'methods': ['unitas', 'mirge3'], 'data': 'benchmark/smallrna/ko', 'mirbase': {'release': '23.1', 'url': 'unused', 'sha256': 'unused'},
            'knockout': {'control': 'Parental', 'survival': 'DROSHA KO'},
            'samples': [{'sample': n, 'group': g, 'runs': [{'run': 'SRR{}'.format(i), 'md5': 'unused', 'url': 'unused'}]}
                        for i, (n, g) in enumerate(zip(names, groups))]}
    if other_rna:
        spec['other_rna'] = {'sources': {key: {'url': 'https://x/{}{}'.format(key, '.gz' if key.startswith('ensembl') else ''), 'sha256': 'unused'}
                                         for key in other_rna}}
        for key, text in other_rna.items():
            path = fill.decoy_path(spec, ext, key, spec['other_rna']['sources'][key]['url'], 'other_rna')
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.name.endswith('.gz'):
                with gzip.open(path, 'wt') as fh:
                    fh.write(text)
            else:
                path.write_text(text)
    if expected:
        write(tmp_path / 'expected.tsv', expected)
        spec['knockout']['expected'] = 'expected.tsv'
    dataset = write(tmp_path / 'ko.yaml', yaml.safe_dump(spec))
    project = tmp_path / name
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(dataset), '--project', str(project),
                             '--ext-dir', str(ext), *prepare], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    quant = project / 'data/tmp/smallrna/quant'
    # miR-16-5p vanishes in the knockout; miR-21-5p keeps half its reads in UNITAS only (e.g. reads of another RNA)
    rows = [('miR-16-5p', [600, 600, 3, 3]), ('miR-21-5p', [40, 40, 20, 20]), ('miR-451a', [1, 1, 1, 1])]
    write(quant / 'unitas/mir_counts.tsv', '\t' + '\t'.join(names) + '\n' + ''.join('{}\t{}\n'.format(n, '\t'.join(map(str, v))) for n, v in rows))
    mirge = [('miR-16-5p', [600, 600, 3, 3]), ('miR-21-5p', [40, 40, 2, 2])]
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,' + ','.join(names) + '\n' + ''.join('hsa-{},{}\n'.format(n, ','.join(map(str, v))) for n, v in mirge))
    write_records(quant, ['unitas', 'mirge3'], dump=unitas_dump(ext, 'homo_sapiens', 'Human', {}))
    isomir_outputs(quant, sequences)
    for sample in names:
        write(project / 'data/tmp/smallrna/filter/cutadapt/{}_R1.fastq'.format(sample),
              ''.join('@r{}\n{}\n+\n{}\n'.format(j, s, 'I' * len(s)) for j, s in enumerate(reads)))
        write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', sample, 100)   # 87 kept each
    return project


def test_evaluate_a_knockout_dataset(tmp_path):
    """#452 end to end: the knockout section, its metrics.tsv rows and knockout.tsv, per million filtered reads."""
    project = knockout_project(tmp_path)
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    bench = project / 'benchmark'
    report = (bench / 'report.md').read_text()
    section = report.split('## Knockouts (#452)')[1].split('\n## ')[0]
    assert '| Parental | 2 | 7367816 | 7356322 |' in section                    # 641 and 640 miRNA reads per 87 kept
    assert '| DROSHA KO | 2 | 0.0374 | 0.0078 |' in section                      # 24/641 and 5/640
    assert '| surviving | 1 | 0 |' in section and '| only | 1 | 0 |' in section and '| only_reads | 20.0 | 0.0 |' in section
    assert '0 survive in every method' in section and '| hsa-miR-21-5p | 1 | **0.50** | 0.05 |' in section
    metrics = {row.split('\t')[0]: row.split('\t')[1:] for row in (bench / 'metrics.tsv').read_text().splitlines()[1:]}
    assert metrics['knockout_mirna_share'] == ['0.0374', '0.0078'] and metrics['knockout_surviving'] == ['1', '0']
    assert '| knockout_mirna_share |' not in report.split('## Knockouts')[0]       # not in the methods table
    tsv = (bench / 'knockout.tsv').read_text().splitlines()
    assert tsv[0] == 'method\tgroup\tmature_id\tmirna\tcontrol_reads\tknockout_reads\tratio\tsurviving'
    assert 'unitas\tDROSHA KO\tMIMAT0000076\thsa-miR-21-5p\t40.0\t20.0\t0.5\t1' in tsv and len(tsv) == 1 + 4   # miR-451a not tested


def test_the_gse_declarations_name_each_run_s_sra_file():
    """Every run of the GSE declarations has its SRA file (`sra`: md5, bytes, from NCBI's locator) for fill --source sra,
    and the runs filled from ENA before have the content MD5 of their reads (#471)."""
    import re
    for name in ('gse317995_nextflex_v4', 'gse77989_hct116_knockouts', 'gse168416_nextflex_v3', 'gse196633_truseq', 'gse271895_nextflex_v4'):
        spec = benchmark.load_dataset(BENCH / 'datasets/{}.yaml'.format(name))
        runs = [run for sample in spec['samples'] for run in sample['runs']]
        assert all(re.fullmatch('[0-9a-f]{32}', run['sra']['md5']) and run['sra']['bytes'] > 0 and run['reads'] > 0 for run in runs), name
        assert len({run['run'] for run in runs}) == len(runs)
    knockouts = benchmark.load_dataset(BENCH / 'datasets/gse77989_hct116_knockouts.yaml')
    assert all('content_md5' in run for sample in knockouts['samples'] for run in sample['runs'])
    tissue = benchmark.load_dataset(BENCH / 'datasets/gse196633_truseq.yaml')
    assert collections.Counter(s['group'] for s in tissue['samples']) == {'tumour': 10, 'normal': 10}
    assert {s['patient'] for s in tissue['samples'] if s['group'] == 'tumour'} == {s['patient'] for s in tissue['samples'] if s['group'] == 'normal'}



# Settings variants (#417)

def test_prepare_set_takes_route_settings_of_the_workflow():
    """`prepare --set`: a setting of a route the project runs in its workflow's defaults, read as YAML, not its default."""
    variant = benchmark.settings_variant(['quant.tinyrna.mismatch=1', 'quant.tinyrna.normalize_by_genomic_hits=false'], ['tinyrna', 'unitas'])
    assert variant == {'quant.tinyrna.mismatch': 1, 'quant.tinyrna.normalize_by_genomic_hits': False}
    assert benchmark.settings_variant(['quant.tesmall.order=structural_RNA,miRNA,hairpin,exon,TE,intron,piRNA_cluster'], ['tesmall'])
    for assignments, message in ((['quant.tinyrna.mismatch'], 'expected quant.ROUTE.SETTING=VALUE'),
                                 (['db.mirbase.release=22'], 'expected quant.ROUTE.SETTING=VALUE'),
                                 (['quant.tesmall.mismatch=1'], 'tesmall is not one of the project\'s routes'),
                                 (['quant.tinyrna.mismatches=1'], 'tinyrna has no setting mismatches in smallrna.config or benchmark.config'),
                                 (['quant.tinyrna.mismatch=0'], 'that is the default'),
                                 (['quant.tinyrna.mismatch=1', 'quant.tinyrna.mismatch=2'], 'set twice')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            benchmark.settings_variant(assignments, ['tinyrna', 'unitas'])
    lines, _ = benchmark.settings_lines({}, {'quant.tinyrna.mismatch': 1})
    assert '**A settings variant** (`prepare --set`): quant.tinyrna.mismatch `1`.' in lines[2]
    spec = {'variant': {'quant.tinyrna.normalize_by_genomic_hits': False}, 'route_settings': {'tinyrna': [
        ('mismatch', '0', 'quant.tinyrna.mismatch'), ('normalize_by_genomic_hits', 'False', 'quant.tinyrna.normalize_by_genomic_hits')]}}
    benchmark.check_variant(spec)                                                   # the record confirms it
    for settings, message in (({'tinyrna': [('normalize_by_genomic_hits', 'True', 'quant.tinyrna.normalize_by_genomic_hits')]},
                               'counted with True, not False'), ({'tinyrna': None}, 'has no settings record'), ({}, 'tinyrna is not scored')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            benchmark.check_variant(dict(spec, route_settings=settings))


def test_a_settings_variant_is_compared_with_the_defaults_in_the_summary(tmp_path):
    """#417 end to end: a project prepared with --set records the variant and sets it in its configuration; the summary
    compares its route with the project of the same dataset run with the defaults, and names the routes it passes."""
    import summary
    default = knockout_project(tmp_path / 'd', name='defaults')
    # any setting a route has in benchmark.config serves here; miRge3's database is its only one
    variant = knockout_project(tmp_path / 'v', name='other-db', prepare=['--set', 'quant.mirge3.db=mirgenedb'])
    assert yaml.safe_load((variant / 'benchmark/dataset.yaml').read_text())['variant'] == {'quant.mirge3.db': 'mirgenedb'}
    assert yaml.safe_load((variant / 'benchmark/config.yaml').read_text())['quant']['mirge3'] == {'db': 'mirgenedb'}
    assert 'mirge3' not in yaml.safe_load((variant / 'config.yaml').read_text())['quant']  # a benchmark route's setting (#598)
    quant = variant / 'data/tmp/smallrna/quant'   # with the setting, miRge3 keeps half of miR-21-5p's reads in the knockout
    write(quant.parent / 'benchmark/mirge3/miR.Counts.csv', 'miRNA,P1,P2,K1,K2\nhsa-miR-16-5p,600,600,3,3\nhsa-miR-21-5p,40,40,20,20\n')
    write_records(quant, ['unitas', 'mirge3'], dump=unitas_dump(tmp_path / 'v/ext', 'homo_sapiens', 'Human', {}))
    isomir_outputs(quant)
    record = lambda db: write(quant.parent / 'benchmark/mirge3/settings.tsv', 'field\tvalue\tsource\nmir_db\t{}\tquant.mirge3.db\ntable_sha256\t{}\tx\n'.format(
        db, adapters.table_sha256('mirge3', quant)))
    record('miRBase')
    result = evaluate_cmd(variant)
    assert result.returncode != 0 and 'settings variant quant.mirge3.db: mirge3 counted with miRBase, not mirgenedb' in result.stderr
    record('MirGeneDB')
    for project in (default, variant):
        result = evaluate_cmd(project)
        assert result.returncode == 0, result.stderr
    assert '**A settings variant** (`prepare --set`): quant.mirge3.db `mirgenedb`.' in (variant / 'benchmark/report.md').read_text()
    for name in ('summary.md', 'summary.html'):
        result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(default), str(variant),
                                 '--output', str(tmp_path / name)], capture_output=True, text=True, timeout=60)
        assert result.returncode == 0, result.stderr
    text = (tmp_path / 'summary.md').read_text()
    assert '### ko: settings against defaults' in text
    assert '| knockout_surviving | miRge3 | quant.mirge3.db mirgenedb (other-db) | 0 | 1 | UNITAS 1 |' in text   # 0 < 1, then 1 = 1
    assert '<h3>ko: settings against defaults</h3>' in (tmp_path / 'summary.html').read_text()
    alone = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(variant), '--output', str(tmp_path / 'alone.md')],
                           capture_output=True, text=True, timeout=60)
    assert alone.returncode == 0 and 'settings variant other-db (ko) has no project of the same dataset' in alone.stderr
    rows = [{'project': p, 'dataset': 'ko', 'variant': {}, 'identity': 'x', 'values': {}} for p in ('a', 'b')]
    with pytest.raises(ValueError, match='projects a, b run ko with the defaults'):
        summary.settings_variants(rows + [{'project': 'c', 'dataset': 'ko', 'variant': {'quant.mirge3.db': 'mirgenedb'}, 'identity': 'x',
                                           'values': {}}], [])


# Sequencing depth (#409)

def test_depth_series_thins_every_method_alike_and_finds_saturation():
    """Binomial thinning to depths every sample reaches, then the full depth; detection rises with depth, and the depth
    reaching 90% of full-depth detection is interpolated on log depth."""
    import depth
    import numpy
    assert depth.parse_depths('2M,500k,100') == [100, 500000, 2000000]
    for bad in ('0', '1.5', 'x', '1M,1M'):
        with pytest.raises(ValueError, match='depths: '):
            depth.parse_depths(bad)
    thinned = depth.thin([('a', 'S1', 'n', 'M1', 1000.0), ('a', 'S2', 'n', 'M1', 2.4)], {'S1': 0.5, 'S2': 1.0}, numpy.random.default_rng(3))
    assert ('a', 'S2', 'n', 'M1', 2) in thinned and 420 < [r for r in thinned if r[1] == 'S1'][0][-1] < 580   # rounded; about half
    samples = ['A1', 'A2', 'B1', 'B2']
    common = [(m, s, 'n{}'.format(i), 'M{}'.format(i), 10.0 * 2 ** i) for m in ('a', 'b') for s in samples for i in range(12)]
    points, skipped = depth.series(common, ['a', 'b'], samples, dict.fromkeys(samples, 1_000_000), {'A': ['A1', 'A2'], 'B': ['B1', 'B2']},
                                   [1000, 10_000, 100_000, 2_000_000], seed=1)
    assert skipped == [2_000_000] and [d for d, _, _ in points] == [1000, 10_000, 100_000, depth.FULL]
    detected = [values['a']['detected_10'] for _, values, _ in points]
    assert detected == sorted(detected) and detected[-1] == 12 and detected[0] < 6
    assert points[-1][1]['a']['replicate_cv'] == 0.0 and points[-1][2][('a', 'b')]['spearman_either'] == 1.0   # identical tables
    # detected at a share of the sample's miRNA reads: 10% of 40,950 is 4,095 reads, which miRNAs 9 to 11 reach
    assert depth.metrics(common, ['a'], samples, {}, cpm=1e5)['a']['detected_cpm'] == 3
    assert points[-1][1]['a']['detected_cpm'] == 12   # 0.1 per million: every miRNA with a read
    seen = [values['a']['full_cpm_seen'] for _, values, _ in points]   # the full depth's 12, seen with 3 reads or more
    assert seen == sorted(seen) and seen[-1] == 1.0 and seen[0] < 0.5
    assert depth.seen_share({'x': 3, 'y': 2}, {'x', 'y', 'z'}) == 1 / 3 and depth.seen_share({}, set()) == ''
    reached = depth.saturation(points, ['a', 'b'], 1_000_000)
    assert 100_000 < reached['a'][0.9] < 1_000_000 and reached['a'][0.9] <= reached['a'][0.95]
    rising = depth.rise(points, ['a', 'b'], 1_000_000)   # the last step, 100k to 1M: (12 - detected at 100k) / 12 per doubling
    assert rising['a'] == round((12 - points[-2][1]['a']['detected_10']) / math.log2(10) / 12, 4) > 0
    fixed = depth.cv_sets(common, ['a'], {'A': ['A1', 'A2'], '': ['B1', 'B2']})
    assert len(fixed[('a', 'A')]) == 12 and ('a', '') not in fixed and depth.rise(points[-1:], ['a'], 1_000_000) == {'a': ''}
    # a depth every sample has is the full depth itself; with unequal depths the full depth is no common measurement
    assert depth.series(common, ['a'], samples, dict.fromkeys(samples, 1000), {}, [1000], seed=1)[1] == [1000]
    unequal = dict(zip(samples, (1_000_000, 1_000_000, 4_000_000, 4_000_000)))
    points, _ = depth.series(common, ['a', 'b'], samples, unequal, {}, [1000, 10_000], seed=1)
    assert points[1][1]['a']['detected_10'] < 0.9 * points[-1][1]['a']['detected_10']
    assert depth.saturation(points, ['a'], 2_500_000, equal=False)['a'][0.9] == depth.BEYOND
    assert depth.saturation_cell(depth.BEYOND, 10_000) == 'beyond 10k'
    rows, pairs = depth.tables(points, ['a', 'b'])
    assert ['a', 'full', 'detected_10', 12] in rows and ['a', 'b', '1k', 'spearman_either', points[0][2][('a', 'b')]['spearman_either']] in pairs


def test_depth_strata_gains_and_a_shared_denominator():
    """The review's forms (#409): the full depth's miRNAs split by abundance, each stratum's share still seen; new miRNAs
    per step of depth; and a per-million denominator the same for every route (the filtered reads) instead of each
    route's miRNA reads."""
    import depth
    samples = ['A1', 'A2']
    common = [(m, s, 'n{}'.format(i), 'M{}'.format(i), 10.0 * 2 ** i) for m in ('a', 'b') for s in samples for i in range(12)]
    by = {('a', 'A1'): {'x': 1, 'y': 10, 'z': 100, 'w': 1000}}   # of 1,111 reads: 900, 9,000, 90,000 and 900,000 per million
    assert depth.stratum_names(0.1) == ['seen_cpm_0.1-1', 'seen_cpm_1-10', 'seen_cpm_10-100', 'seen_cpm_100+']
    assert depth.stratum_names(5) == ['seen_cpm_5-10', 'seen_cpm_10-100', 'seen_cpm_100+']
    assert depth.strata_sets(by, [('a', 'A1')], cpm=1e3)[('a', 'A1')] == {'seen_cpm_1000+': {'y', 'z', 'w'}}
    # per million of 10M filtered reads instead: x at 0.1, y at 1, z at 10, w at 100
    strata = depth.strata_sets(by, [('a', 'A1')], cpm=0.1, totals={('a', 'A1'): 10_000_000})[('a', 'A1')]
    assert strata == {'seen_cpm_0.1-1': {'x'}, 'seen_cpm_1-10': {'y'}, 'seen_cpm_10-100': {'z'}, 'seen_cpm_100+': {'w'}}
    assert depth.cpm_sets(by, [('a', 'A1')], 1.0, {('a', 'A1'): 10_000_000})[('a', 'A1')] == {'y', 'z', 'w'}
    reads_in = dict.fromkeys(samples, 1_000_000)
    tables, usable = depth.thinned(common, samples, reads_in, [1000, 10_000, 100_000], seed=1)
    points = depth.series_points(tables, usable, ['a', 'b'], samples, {})
    # per million of each route's 40,950 miRNA reads every miRNA is above 100; strata without miRNAs give ''
    assert points[-1][1]['a']['seen_cpm_100+'] == 1.0 and points[-1][1]['a']['seen_cpm_0.1-1'] == ''
    # a shared denominator: 100M filtered reads per sample (0.04% miRNA reads), so 10 reads are 0.1 per million and
    # the strata hold 4, 3, 3 and 2 miRNAs; at 1 per million only the 8 with 100 reads or more pass
    library = depth.library_at(dict.fromkeys(samples, 100_000_000), reads_in, usable)
    assert library[1000] == dict.fromkeys(samples, 100_000.0)
    shared = depth.series_points(tables, usable, ['a', 'b'], samples, {}, library=library)
    assert all(shared[-1][1]['a'][n] == 1.0 for n in depth.stratum_names())
    assert shared[0][1]['a']['seen_cpm_100+'] > shared[0][1]['a']['seen_cpm_0.1-1']   # abundant miRNAs are seen first
    sizes = depth.strata_sizes(depth.full_strata(tables, ['a'], samples, library=library)[1], ['a'], samples)
    assert list(sizes['a'].values()) == [4, 3, 3, 2]
    assert depth.series_points(tables, usable, ['a'], samples, {}, cpm=1.0, library=library)[-1][1]['a']['detected_cpm'] == 8
    assert depth.series_points(tables, usable, ['a'], samples, {}, cpm=1.0)[-1][1]['a']['detected_cpm'] == 12
    steps = depth.gains(points, ['a', 'b'], 1_000_000)
    assert [(low, high) for low, high, _ in steps] == [(1000, 10_000), (10_000, 100_000), (100_000, depth.FULL)]
    new = points[-1][1]['a']['detected_10'] - points[-2][1]['a']['detected_10']
    assert steps[-1][2]['a']['detected_10'] == (round(new / math.log2(10), 1), round(new / 0.9, 2))
    rows = depth.gain_rows(steps, ['a'])
    assert ['a', 'full', 'gain_doubling_detected_10', steps[-1][2]['a']['detected_10'][0]] in rows and len(rows) == 3 * 3 * 2


def test_depth_classes_without_features_at_the_cpm(tmp_path):
    """#409: a class with no feature at --cpm at full depth has no full_cpm_seen (''); its saturation and rise per
    doubling are '' instead of an error, and the report and plot still come out."""
    import depth
    sequences = [(1000, {('miRNA', 'miR-1'): 1.0}), (3, {('tRNA', 'T1'): 1.0})]
    per_sample = {s: depth.class_thinning(iter(sequences), 3000, [300, 1500], seed=[1, i]) for i, s in enumerate(['S1', 'S2'])}
    points = depth.class_points(per_sample, [300, 1500], ['S1', 'S2'], cpm=1e5)   # 10% of the reads: tRNA has none there
    assert points[-1][1]['tRNA'][depth.SEEN_KEY] == '' and points[-1][1]['miRNA'][depth.SEEN_KEY] == 1.0
    triples = [(d, v, None) for d, v in points]
    names = ['miRNA', 'tRNA']
    reached = {key: depth.saturation(triples, names, 3000, key=key) for key in depth.CLASS_SATURATION_KEYS}
    rising = {key: depth.rise(triples, names, 3000, key=key) for key in depth.CLASS_SATURATION_KEYS}
    assert reached[depth.SEEN_KEY]['tRNA'] == {0.9: '', 0.95: ''} and rising[depth.SEEN_KEY]['tRNA'] == ''
    assert reached[depth.SEEN_KEY]['miRNA'][0.9] != ''
    lines = depth.class_lines(points, reached, rising, 1, benchmark.md_table, cpm=1e5)
    assert any(line.startswith('| tRNA |') for line in lines)
    pytest.importorskip('matplotlib')
    depth.class_plot(points, 3000, tmp_path / 'classes.png', cpm=1e5)
    assert (tmp_path / 'classes.png').read_bytes()[:4] == b'\x89PNG'


def test_depth_plot(tmp_path):
    """--plot's figure, where matplotlib is installed."""
    pytest.importorskip('matplotlib')
    import depth
    samples = ['A1', 'A2']
    common = [('a', s, 'n{}'.format(i), 'M{}'.format(i), 10.0 * 2 ** i) for s in samples for i in range(8)]
    points, _ = depth.series(common, ['a'], samples, dict.fromkeys(samples, 100_000), {'A': samples}, [1000, 10_000], seed=1)
    depth.plot(points, ['a'], 100_000, tmp_path / 'depth.png', steps=depth.gains(points, ['a'], 100_000))
    assert (tmp_path / 'depth.png').read_bytes()[:4] == b'\x89PNG'
    depth.strata_plot(points, ['a'], 100_000, tmp_path / 'depth_strata.png')
    assert (tmp_path / 'depth_strata.png').read_bytes()[:4] == b'\x89PNG'
    depth.strata_plot(points, ['a'], 100_000, tmp_path / 'one_stratum.png', cpm=100)   # one stratum: one Axes
    assert (tmp_path / 'one_stratum.png').read_bytes()[:4] == b'\x89PNG'
    sequences = [(1000, {('rRNA', 'SSU'): 1.0}), (400, {('miRNA', 'miR-1'): 1.0}), (100, {('unassigned', 'unassigned'): 1.0})]
    per_sample = {s: depth.class_thinning(iter(sequences), 3000, [300], seed=[1, i]) for i, s in enumerate(samples)}
    depth.class_plot(depth.class_points(per_sample, [300], samples), 3000, tmp_path / 'depth_classes.png')
    assert (tmp_path / 'depth_classes.png').read_bytes()[:4] == b'\x89PNG'
    # DE by depth (#414): a row per set, the null comparisons in their own figure; empty values and a mixture's
    # between-fraction set are left out
    scores = {'a': {'edger_calls': 5, 'edger_recall': 0.5, 'edger_precision': 0.9, 'edger_lfc_spearman': float('nan')}}
    rows = depth.de_tables([('all', 'the contrast', [(1000, scores), (depth.FULL, {'a': {'edger_calls': 8}})]),
                            ('lab.L1', 'L1', [(1000, scores)])],
                           [(1000, {'a': {'edger_null_any': 0.1, 'edger_null_p05': 0.04, 'edger_null_called': 0.0}})], ['a'],
                           between=[(1000, {'a': {'edger_called': 0.3}})])
    assert depth.de_plot(rows, ['a'], 100_000, tmp_path / 'depth_de.png', tmp_path / 'depth_de_null.png') == [
        tmp_path / 'depth_de.png', tmp_path / 'depth_de_null.png']
    assert all((tmp_path / n).read_bytes()[:4] == b'\x89PNG' for n in ('depth_de.png', 'depth_de_null.png'))
    assert depth.de_plot(rows[:2], ['a'], 100_000, tmp_path / 'contrast.png', tmp_path / 'none.png') == [tmp_path / 'contrast.png']
    # a depth label with a fraction of a million (1.005M) and an undefined score inside the series (a gap) still plot
    odd = [['a', depth.label(1_005_000), 'all', 'edger_recall', 0.4], ['a', depth.label(2000), 'all', 'edger_recall', float('nan')],
           ['a', depth.label(1000), 'all', 'edger_recall', 0.2], ['a', '1M', 'all', 'edger_lfc_spearman', -0.3]]
    assert depth.label(1_005_000) == '1.005M'
    assert depth.de_plot(odd, ['a'], 2_000_000, tmp_path / 'odd.png') == [tmp_path / 'odd.png']


def test_depth_of_an_evaluated_knockout_project(tmp_path):
    """benchmark.py depth end to end: it needs an evaluation; writes its tables, report and plot to --output and nothing
    into the project; depths above the shallowest sample are left out."""
    project = knockout_project(tmp_path)
    command = [sys.executable, str(BENCH / 'benchmark.py'), 'depth', '--project', str(project), '--depths', '20,50,1k', '--output', str(tmp_path / 'depth')]
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'run `benchmark.py evaluate' in result.stderr
    assert evaluate_cmd(project).returncode == 0
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    out = tmp_path / 'depth'
    assert (out / 'depth.tsv').read_text().startswith('method\tdepth\tmetric\tvalue\n') and not (out / 'depth.png').exists()
    report = (out / 'depth.md').read_text()
    assert 'Left out, above the shallowest sample: 1k.' in report and '| full |' in report and '**sequences**' in report
    assert 'under independent thinning' in report and '| method | at least 10 reads: 90% | at least 10 reads: 95% |' in report
    assert "full depth's 0.1 per million seen: rise per doubling |" in report and '**full_cpm_seen**' in report
    write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', 'P1', 200)   # the filtering changed since
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'the cutadapt reports give 500 reads, the evaluation recorded 400' in result.stderr
    assert 'unitas\tmirge3\t20\tspearman_either' in (out / 'depth_agreement.tsv').read_text()
    assert not (project / 'benchmark/depth').exists() and not (out / 'de').exists()   # no `de:`, no DE by depth (#414)
    result = subprocess.run(command + ['--de'], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and '--de: ko declares no `de:`' in result.stderr


def test_unitas_features_of_the_annotations():
    """#409: the feature a class's detection counts, from UNITAS's annotations of a read sequence."""
    import classes
    vocabulary = {'rRNA', 'lncRNA', 'protein_coding', 'Mt_rRNA', 'snoRNA', 'low_complexity'}
    cases = {
        'rRNA|SSU:CT476836.21467.23325 (517-535)': ('rRNA', 'SSU'),
        'rRNA|LSU:LMBB01000097.459.3801': ('rRNA', 'LSU'),
        'lncRNA|LINC01255-ENSG00000267252.7_(12) (290-306)': ('lncRNA', 'ENSG00000267252'),
        'Mt_rRNA|MT-RNR2-ENSG00000210082.2 (786-804)': ('rRNA', 'ENSG00000210082'),
        'protein_coding|RAB27A (2942-2959)': ('mRNA', 'RAB27A'),
        "5p-tRF from MT-TS1-ENSG00000210151.2 (1-18)": ('tRNA', 'ENSG00000210151'),
        'tRF-1 from MT-TW (34-53)': ('tRNA', 'MT-TW'),
        "3'tR-half from tRNA-Gly-GCC-2-1 (40-70)": ('tRNA', 'tRNA-Gly-GCC-2-1'),
        'piR-cluster:Hsap_0125_2:24815296..24831604(17A->C)': ('piRNA', 'Hsap_0125_2'),
        'miR-320a-3p': ('miRNA', 'miR-320a-3p'),
        'miR-320a-3p(12C->A)': ('miRNA', 'miR-320a-3p'),
        'let-7a-5p(3T->G,9A->C)': ('miRNA', 'let-7a-5p'),
        'low_complexity': ('low complexity', 'low_complexity'),
        'lncRNA|LINC00001-(2) (5-24)': ('lncRNA', 'LINC00001'),   # a further transcript in a dump before 20-11-2026
        # rat's mitochondrial tRNAs, named by accession, and a leader: tRNA fragments, the leader not unmapped (#632)
        'misc-tRF from AY172581.1-ENSRNOG00000029070.3 (6-31)': ('tRNA', 'ENSRNOG00000029070'),
        'tRF-1 from AY172581.15 (1-28)': ('tRNA', 'AY172581.15'), 'tRF-leader from AY172581.13 (27-50)': ('tRNA', 'AY172581.13'),
    }
    mirna = lambda label: label.split('(', 1)[0] in {'miR-320a-3p', 'let-7a-5p'}  # noqa: E731  (the dump's, classes.mirna_labels)
    for annotation, expected in cases.items():
        assert classes.unitas_feature(annotation, vocabulary, mirna) == expected, annotation


def test_unitas_features_of_mirgenedb_names_and_added_references():
    """#648: with the dump's miRNA labels, MirGeneDB names are miRNA, and a miRNA label is taken whole, also when its
    mismatches hold `|`; UNITAS's heads of the added spike-in and contaminant references are the object's classes of
    them (common class `other`), not unmapped."""
    import classes
    names = {'Let-7-P1b-5p', 'Mir-21-5p', 'miR-668-3p'}
    mirna = lambda label: label.split('(', 1)[0] in names  # noqa: E731  (as unitas_mirgff3.is_mirna_label on a dump)
    cases = {
        'Let-7-P1b-5p': ('miRNA', 'Let-7-P1b-5p'), 'Mir-21-5p(12C->A)': ('miRNA', 'Mir-21-5p'),
        'miR-668-3p(22A->T|23C->A)': ('miRNA', 'miR-668-3p'),
        'Spikein|ERCC-00002 (3-25)': ('other', 'ERCC-00002'), 'Contaminant|phiX174 (101-122)': ('other', 'phiX174'),
        'rRNA|SSU:CT476836.21467.23325 (517-535)': ('rRNA', 'SSU'),
    }
    for annotation, expected in cases.items():
        assert classes.unitas_feature(annotation, {'rRNA', 'Spikein', 'Contaminant'}, mirna) == expected, annotation
    assert classes.unitas_feature('miR-9999-5p', {'rRNA'}, mirna) == ('unmapped', 'miR-9999-5p')  # not of the dump


def unitas_quant(base):
    """A quant folder whose UNITAS run recorded the synthetic mouse dump (unitas_fixture), for the depth series."""
    import unitas_fixture
    dump = base / 'ext' / 'UNITAS_refdump_mus_musculus'
    unitas_fixture.write_dump(dump)
    (base / 'unitas').mkdir(parents=True, exist_ok=True)
    (base / 'unitas/reference.tsv').write_text('field\tvalue\tsource\ndump\t{}\tconfiguration\n'.format(dump))
    return base


def test_unitas_sequences_take_mirna_labels_from_the_dump(tmp_path):
    """#648: the run's dump decides which labels are miRNA; the added references' heads are classes, not unmapped."""
    import classes
    from unitas_fixture import LET7
    folder = unitas_quant(tmp_path) / 'unitas/unitas/S1'
    folder.mkdir(parents=True)
    (folder / 'unitas.annotation_summary.txt').write_text('miRNA\t5\nSpikein\t2\nContaminant\t1\n')
    (folder / 'unitas.full_annotation_matrix.txt').write_text(
        'sequence\treads\tannotation(s)\n' + LET7 + '\t4\tlet-7z-5p\t\n' + 'ACGTACGTACGTACGTACGT\t1\tlet-7z-5p(3T->G|9A->C)\t\n'
        'GGGGCCCCAAAATTTTGGGG\t2\tSpikein|ERCC-00002 (3-25)\t\n' + 'CCCCGGGGTTTTAAAACCCC\t1\tContaminant|phiX174 (1-20)\t\n')
    assert list(classes.unitas_sequences(tmp_path, 'S1')) == [
        (4, {('miRNA', 'let-7z-5p'): 1.0}), (1, {('miRNA', 'let-7z-5p'): 1.0}),
        (2, {('other', 'ERCC-00002'): 1.0}), (1, {('other', 'phiX174'): 1.0})]


def test_unitas_sequences_stop_on_a_stale_matrix_or_an_unreadable_dump(tmp_path):
    """#653 review: a matrix older than the run's reference record is from an earlier run, maybe on another dump; a dump
    the route's code cannot read is a ValueError, not a SystemExit (which a worker pool of the depth series would not
    return)."""
    import classes
    folder = unitas_quant(tmp_path) / 'unitas/unitas/S1'
    folder.mkdir(parents=True)
    (folder / 'unitas.annotation_summary.txt').write_text('rRNA\t1\n')
    matrix = folder / 'unitas.full_annotation_matrix.txt'
    matrix.write_text('sequence\treads\tannotation(s)\nACGT\t1\trRNA|SSU:X1.1.9 (3-18)\n')
    record = tmp_path / 'unitas/reference.tsv'
    os.utime(matrix, ns=(record.stat().st_mtime_ns - 10**9,) * 2)
    with pytest.raises(ValueError, match='is older than .*reference.tsv.*rerun UNITAS'):
        list(classes.unitas_sequences(tmp_path, 'S1'))
    dump = tmp_path / 'ext' / 'UNITAS_refdump_mus_musculus'
    (dump / 'miRBase_hairpin_Mouse.fas').unlink()
    with pytest.raises(ValueError, match='expected one miRBase_hairpin_<Species>.fas'):
        classes.mirna_labels(dump, 'mus_musculus')


def test_unitas_sequences_divide_once_per_feature_and_need_a_matrix(tmp_path):
    """#409: six annotations of one feature give it the whole read (1.0, not six sixths summed); a file that is no UNITAS
    matrix is an error, not a sample without reads."""
    import classes
    folder = unitas_quant(tmp_path) / 'unitas/unitas/S1'
    folder.mkdir(parents=True)
    (folder / 'unitas.annotation_summary.txt').write_text('rRNA\t1\n')
    (folder / 'unitas.full_annotation_matrix.txt').write_text(
        'sequence\treads\tannotation(s)\nACGT\t1\t' + '\t'.join('rRNA|SSU:X{}.1.9 (3-18)'.format(i) for i in range(6)) + '\n')
    assert list(classes.unitas_sequences(tmp_path, 'S1')) == [(1, {('rRNA', 'SSU'): 1.0})]
    (folder / 'unitas.full_annotation_matrix.txt').write_text('')
    with pytest.raises(ValueError, match='no UNITAS full annotation matrix header'):
        list(classes.unitas_sequences(tmp_path, 'S1'))


def test_class_thinning_splits_each_sequences_reads_and_nests_the_depths():
    """#409: each read sequence's reads thinned as a whole, then divided over its features as UNITAS divides them;
    each depth a subset of the one above; the class metrics per depth."""
    import depth
    sequences = [(1000, {('rRNA', 'SSU'): 0.5, ('lncRNA', 'G1'): 0.5}), (400, {('miRNA', 'miR-1'): 1.0}),
                 (100, {('unassigned', 'unassigned'): 1.0}), (3, {('tRNA', 'T1'): 1.0})]
    out = depth.class_thinning(iter(sequences), 3000, [300, 1500], seed=[1, 0])
    assert out[depth.FULL] == {('rRNA', 'SSU'): 500.0, ('lncRNA', 'G1'): 500.0, ('miRNA', 'miR-1'): 400.0,
                               ('unassigned', 'unassigned'): 100.0, ('tRNA', 'T1'): 3.0}
    half = out[1500]
    assert half[('rRNA', 'SSU')] == half[('lncRNA', 'G1')] and 200 < half[('rRNA', 'SSU')] < 300   # one sequence, split evenly
    assert all(out[300].get(k, 0) <= half.get(k, 0) <= out[depth.FULL][k] for k in out[depth.FULL])
    assert depth.class_thinning(iter(sequences), 3000, [300, 1500], seed=[1, 0]) == out   # the seed fixes the draw
    per_sample = {'S1': out, 'S2': depth.class_thinning(iter(sequences), 3000, [300, 1500], seed=[1, 1])}
    points = depth.class_points(per_sample, [300, 1500], ['S1', 'S2'])
    assert [d for d, _ in points] == [300, 1500, depth.FULL]
    full = points[-1][1]
    assert full['miRNA'] == {'reads': 400, 'share': round(400 / 1503, 5), 'features_1': 1, 'features_10': 1, 'features_cpm': 1,
                             'full_cpm_seen': 1.0, 'features_all_samples': 1}
    assert points[0][1]['tRNA']['full_cpm_seen'] <= full['tRNA']['full_cpm_seen'] == 1.0   # 3 reads: seen at full depth
    assert full['tRNA']['features_10'] == 0 and full['tRNA']['features_1'] == 1 and full['tRNA']['features_cpm'] == 1
    assert depth.class_points(per_sample, [300, 1500], ['S1', 'S2'], cpm=1e5)[-1][1]['tRNA']['features_cpm'] == 0   # 3 of 1503 < 10%
    assert full['unassigned']['features_10'] == '' and full['unassigned']['reads'] == 100
    assert abs(sum(v['share'] for v in full.values()) - 1) < 1e-4
    assert ['miRNA', 'full', 'features_10', 1] in depth.class_rows(points)
    triples = [(d, v, None) for d, v in points]
    reached = {k: depth.saturation(triples, ['miRNA', 'rRNA'], 3000, key=k) for k in depth.CLASS_SATURATION_KEYS}
    rising = {k: depth.rise(triples, ['miRNA', 'rRNA'], 3000, key=k) for k in depth.CLASS_SATURATION_KEYS}
    text = '\n'.join(depth.class_lines(points, reached, rising, 1, benchmark.md_table))
    assert '## RNA classes by depth (UNITAS)' in text and '| rRNA | 33.27% | 1 |' in text and '**Share of the reads**' in text
    assert "full depth's 0.1 per million seen: 90%" in text and '**Features at 0.1 per million or more**' in text
    assert "**Share of the full depth's features at 0.1 per million seen with at least 3 reads**" in text
    assert text.index('| rRNA |') < text.index('| miRNA |')   # by reads at full depth


def test_depth_classes_of_an_evaluated_project(tmp_path):
    """benchmark.py depth --classes end to end: UNITAS's full annotation matrices thinned per sample into
    depth_classes.tsv and a section of depth.md; it needs the matrices."""
    project = knockout_project(tmp_path)
    assert evaluate_cmd(project).returncode == 0
    samples = [row['sample'] for row in benchmark.read_tsv(project / 'benchmark/samples.tsv')]
    out = tmp_path / 'depth'
    command = [sys.executable, str(BENCH / 'benchmark.py'), 'depth', '--project', str(project), '--depths', '20,50', '--output', str(out),
               '--classes', '--jobs', '2']
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and '--classes: no UNITAS full annotation matrix' in result.stderr
    for s in samples:   # empty matrices: an error before anything is written
        folder = project / 'data/tmp/smallrna/quant/unitas/unitas' / s
        folder.mkdir(parents=True, exist_ok=True)
        (folder / 'unitas.annotation_summary.txt').write_text('miRNA\t60\n')
        (folder / 'unitas.full_annotation_matrix.txt').write_text('')
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'no UNITAS full annotation matrix header' in result.stderr and not out.exists()
    import classes
    import unitas_fixture
    # the dump the run recorded, with the synthetic dump's matures and hairpins: its miRNA labels (#648)
    recorded = classes.unitas_reference(project / 'data/tmp/smallrna/quant')[0]
    unitas_fixture.write_dump(tmp_path / 'fixture-dump')
    (recorded / 'miRBase_mature').write_text((tmp_path / 'fixture-dump/miRBase_mature').read_text())
    (recorded / 'miRBase_hairpin_Human.fas').write_text((tmp_path / 'fixture-dump/miRBase_hairpin_Mouse.fas').read_text())
    for s in samples:
        folder = project / 'data/tmp/smallrna/quant/unitas/unitas' / s
        folder.mkdir(parents=True, exist_ok=True)
        (folder / 'unitas.annotation_summary.txt').write_text('miRNA\t60\nrRNA\t20\n\tSSU\t20\n')
        (folder / 'unitas.full_annotation_matrix.txt').write_text(
            'sequence\treads\tannotation(s)\n' + unitas_fixture.LET7 + '\t60\tlet-7z-5p\t\nGTACGTACGTAAAGCC\t20\trRNA|SSU:X1.1.9 (3-18)\t'
            'rRNA|SSU:X2.1.9 (3-18)\nACGTTTGACCAGTACG\t5\t\n')
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    rows = (out / 'depth_classes.tsv').read_text()
    assert rows.startswith('class\tdepth\tmetric\tvalue\n') and 'rRNA\tfull\tfeatures_10\t1\n' in rows and 'miRNA\tfull\treads\t60\n' in rows
    assert 'unassigned\tfull\treads\t5\n' in rows
    assert '## RNA classes by depth (UNITAS)' in (out / 'depth.md').read_text()


def test_tesmall_rnacentral_is_a_settings_variant():
    """#378: `prepare --set quant.tesmall.structural_rnacentral=true` makes a variant, confirmed by TEsmall's settings
    record."""
    key = 'quant.tesmall.structural_rnacentral'
    assert benchmark.settings_variant([key + '=true'], ['tesmall']) == {key: True}
    route_settings = {'tesmall': [('structural_rnacentral', 'true', key)]}
    benchmark.check_variant({'variant': {key: True}, 'route_settings': route_settings})
    with pytest.raises(SystemExit, match='counted with false, not True'):
        benchmark.check_variant({'variant': {key: True}, 'route_settings': {'tesmall': [('structural_rnacentral', 'false', key)]}})


def test_depth_de_scores_each_route_against_its_own_full_depth_calls():
    """#414: a depth's calls against the same route's full-depth calls, in the same direction."""
    import depth
    features = ['F1', 'F2', 'F3']
    fits = lambda values: {('a', test, f): fit for test in de.TESTS for f, fit in zip(features, values)}
    full = fits([(1.0, 0.001, 0.01), (-1.0, 0.001, 0.02), (0.1, 0.5, 0.6)])         # F1 up, F2 down
    at = fits([(0.8, 0.01, 0.03), (None, None, None), (-0.9, 0.01, 0.04)])           # F1 up, F3 down: one of each
    scores = depth.de_scores(at, full, features, ['a'])['a']
    assert scores['edger_calls'] == 2 and scores['voom_recall'] == 0.5 and scores['edger_glm_precision'] == 0.5
    assert depth.de_scores(full, None, features, ['a']) == {'a': {test + '_calls': 2 for test in de.TESTS}}   # the full depth itself
    assert scores['edger_recall_strict'] == 1.0 and math.isnan(scores['edger_lfc_spearman'])   # F1 (p 0.01) recalled; 2 tested by both
    moved = fits([(0.9, 0.01, 0.03), (-0.2, 0.5, 0.6), (0.3, 0.4, 0.5)])             # fold changes in the full depth's order
    assert depth.de_scores(moved, full, features, ['a'])['a']['voom_lfc_spearman'] == 1.0
    flipped = {**at, ('a', 'edger', 'F1'): (-0.8, 0.01, 0.03)}                       # called, the other way
    assert depth.de_scores(flipped, full, features, ['a'])['a']['edger_recall'] == 0.0
    none = depth.de_scores(fits([(0.0, 0.9, 0.9)] * 3), full, features, ['a'])['a']
    assert none['edger_calls'] == 0 and none['edger_recall'] == 0.0 and math.isnan(none['edger_precision'])
    assert depth.de_folder(1_000_000, '') == '1M/all' and depth.de_folder(500, 'lab/L1') == '500/lab.L1'
    assert depth.de_folder(depth.FULL, 'null/case-1') == 'full/null.case-1'
    assert depth.share_cell(float('nan')) == '-' and depth.share_cell(0.5) == '0.50'


def test_depth_de_of_an_evaluated_biological_project(tmp_path):
    """`depth` with `de:` (#414): every DE set of the evaluation at each depth and the full depth, whose inputs are the
    evaluation's; `depth --de` scores each route against its own full-depth calls and the null comparisons by depth,
    and refuses results of other inputs (another seed) before writing anything."""
    project = biological_de_project(tmp_path, {'contrast': ['case', 'control'], 'covariates': ['lab'], 'within': 'lab',
                                               'null': {'splits': 3, 'seed': 1}})
    assert evaluate_cmd(project).returncode == 0
    out = tmp_path / 'depth'
    command = [sys.executable, str(BENCH / 'benchmark.py'), 'depth', '--project', str(project), '--depths', '20,50', '--output', str(out)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    sets = ['all', 'lab.L1', 'lab.L2', 'null.case-1', 'null.case-2', 'null.control-1', 'null.control-2']
    assert (out / 'de/levels.tsv').read_text() == de.levels_text([(d, s) for d in ('full', '20', '50') for s in sets])
    bench = project / 'benchmark'
    for name in de.INPUTS:   # the full depth's sets are the evaluation's
        assert (out / 'de/full/all/input' / name).read_text() == (bench / 'de/input' / name).read_text()
        assert (out / 'de/full/null.case-1/input' / name).read_text() == (bench / 'de/null/case-1/input' / name).read_text()
    sizes = {depth: {line.split('\t')[0]: [float(v) for v in line.split('\t')[1:]]
                     for line in (out / 'de' / depth / 'all/input/library_sizes.tsv').read_text().splitlines()[1:]} for depth in ('full', '20')}
    assert all(0.1 < low / high < 0.3 for low, high in zip(sizes['20']['unitas'], sizes['full']['unitas']))   # 20 of 100 reads
    assert 'then `benchmark.py depth --de` with the same depths and seed' in (out / 'depth.md').read_text() and not (out / 'depth_de.tsv').exists()
    result = subprocess.run(command + ['--de'], capture_output=True, text=True, timeout=120)   # before de.smk
    assert result.returncode != 0 and 'no full/all/results.tsv or full/all/record.tsv or full/lab.L1/results.tsv ...' in result.stderr
    assert '--config de=de --use-apptainer`, then depth --de' in result.stderr
    full_fits = {'MIMAT0000069': (0.4, 0.001, 0.01), 'MIMAT0000076': (-0.6, 0.01, 0.03), 'MIMAT0001631': (None, None, None)}
    low_fits = {'MIMAT0000069': (0.3, 0.01, 0.04), 'MIMAT0000076': (-0.2, 0.3, 0.6), 'MIMAT0001631': (None, None, None)}
    for depth in ('full', '20', '50'):
        for name in sets:
            de_outputs(project, full_fits if depth == 'full' else low_fits, folder='{}/{}'.format(depth, name), root=out / 'de', formula='~group')
    result = subprocess.run(command + ['--de'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    tsv = (out / 'depth_de.tsv').read_text().splitlines()
    assert tsv[0] == 'method\tdepth\tset\tmetric\tvalue' and 'mirge3\tfull\tlab.L1\tvoom_calls\t2' in tsv
    assert 'unitas\t20\tall\tedger_recall\t0.5' in tsv and 'unitas\t20\tall\tedger_precision\t1.0' in tsv
    assert 'unitas\t50\tnull\tedger_null_called\t0.5' in tsv and 'mirge3\tfull\tnull\tvoom_null_called\t1.0' in tsv
    report = (out / 'depth.md').read_text()
    assert '## Differential expression by depth' in report and "**The contrast (4 case and 4 control samples)**, edgeR's exact test" in report
    assert '| 20 | 0.50 [1.00] / 1.00 (1) | 0.50 [1.00] / 1.00 (1) |' in report and '| full | 2 | 2 |' in report
    assert 'log2 fold changes against the full depth' in report and '| 20 | - / - / - | - / - / - |' in report   # 2 miRNAs: no Spearman
    assert '**lab/L1 (2 case and 2 control samples)**, limma-voom' in report and '| 50 | 0.50 (1.00) | 0.50 (1.00) |' in report
    assert 'edgeR 4.10.7, limma 3.68.5' in report
    plotted = importlib.util.find_spec('matplotlib') is not None
    if plotted:   # --plot draws DE by depth; both figures, as this dataset has null comparisons
        assert subprocess.run(command + ['--de', '--plot'], capture_output=True, text=True, timeout=120).returncode == 0
        assert (out / 'depth_de.png').is_file() and (out / 'depth_de_null.png').is_file()
    before = {name: (out / name).read_text() for name in ('depth.md', 'depth.tsv', 'depth_de.tsv')}
    result = subprocess.run(command + ['--de', '--seed', '2'], capture_output=True, text=True, timeout=120)   # another draw
    assert result.returncode != 0 and 'de/20/all/results.tsv comes from other inputs' in result.stderr
    assert 'run `benchmark.py depth` without --de' in result.stderr
    assert {name: (out / name).read_text() for name in before} == before
    assert subprocess.run(command, capture_output=True, text=True, timeout=120).returncode == 0   # new inputs: old scores go
    assert not any((out / name).exists() for name in ('depth_de.tsv', 'depth_de.png', 'depth_de_null.png'))   # their figures too
    result = subprocess.run(command[:-2] + ['--output', str(bench)], capture_output=True, text=True, timeout=120)
    assert result.returncode != 0 and "its de/ would be the evaluation's benchmark/de" in result.stderr


def test_imbalance_designs_thin_one_group_or_half_of_each():
    """#488: `tied` thins the set's second group, `independent` half of each group in a seeded draw; shifts and null
    offsets."""
    import imbalance
    assert imbalance.parse_ratios('4,1.5') == [1.5, 4.0]
    for bad in ('1', '0.5', 'x', '2,2', 'inf'):
        with pytest.raises(ValueError, match='ratios: '):
            imbalance.parse_ratios(bad)
    assert imbalance.parse_ratios('none') == [] and [name for name, _, _ in imbalance.scenarios([])] == ['none']   # #527
    assert imbalance.parse_arms(imbalance.ARMS) == ['workflow', 'fixed', 'tmmwsp']   # the preset's normalisation (#527)
    assert imbalance.parse_arms('tmmwsp,workflow,rle') == ['workflow', 'rle', 'tmmwsp']   # in ALL_ARMS' order
    for bad, message in (('tmm,tmm', 'twice'), ('quantile', 'quantile not one of'), ('', 'not one of')):
        with pytest.raises(ValueError, match='arms: .*' + message):
            imbalance.parse_arms(bad)
    assert [name for name, _, _ in imbalance.scenarios([1.5, 4])] == ['none', 'independent-1.5', 'tied-1.5', 'independent-4', 'tied-4']
    members = [('A1', 'case'), ('A2', 'case'), ('A3', 'case'), ('B1', 'control'), ('B2', 'control')]
    assert imbalance.denominator(de.model_text('case', 'control', (), 10)) == 'control'
    assert imbalance.fractions('tied', 4, members, 'control', None) == {'A1': 1.0, 'A2': 1.0, 'A3': 1.0, 'B1': 0.25, 'B2': 0.25}
    assert imbalance.fractions(None, 1.0, members, 'control', None) == dict.fromkeys(['A1', 'A2', 'A3', 'B1', 'B2'], 1.0)
    independent = imbalance.fractions('independent', 2, members, 'control', imbalance.generator(1, 'independent-2', ''))
    assert sorted(independent.values()) == [0.5, 0.5, 1.0, 1.0, 1.0] and sum(independent[s] < 1 for s in ('A1', 'A2', 'A3')) == 1
    assert independent == imbalance.fractions('independent', 2, members, 'control', imbalance.generator(1, 'independent-2', ''))
    assert imbalance.folder('tied-1.5', 'fixed', 'null/case-1') == 'tied-1.5_fixed/null.case-1'
    assert imbalance.folder('none', 'workflow', '') == 'none_workflow/all'
    features = ['F1', 'F2', 'F3']
    fits = lambda values: {('a', test, f): fit for test in de.TESTS for f, fit in zip(features, values)}
    reference = fits([(1.0, 0.01, 0.01), (-1.0, 0.01, 0.01), (None, None, None)])
    at = fits([(1.2, 0.01, 0.01), (-0.6, 0.01, 0.01), (0.5, 0.5, 0.5)])
    assert imbalance.shifts(at, reference, features, ['a'])['a']['edger_fc_shift'] == 0.3   # 0.2 and 0.4; F3 untested in the reference
    assert imbalance.null_offsets([(at, features), (reference, features)], ['a'])['a']['voom_offset'] == 0.25   # medians 0.5 and 0.0


def test_imbalance_mixture_notes_follow_the_selected_arms():
    """#530 review: the notes on a mixture's scales describe the arms run; the `fixed` shift table only with `fixed`."""
    import imbalance
    table = lambda head, rows: ['| ' + ' | '.join(head) + ' |'] + ['| ' + ' | '.join(r) + ' |' for r in rows]
    shifts = [('B against A', [0.25])]
    every = ' '.join(imbalance.between_notes(['workflow', 'fixed', 'tmm', 'rle'], shifts, ['m'], table))
    assert 'The `fixed` arm divides by filtered reads' in every and '`tmm`, `rle` are scored on the workflow\'s scale' in every
    assert '| B against A | +0.25 |' in every
    rle = ' '.join(imbalance.between_notes(['workflow', 'rle'], shifts, ['m'], table))
    assert '`fixed`' not in rle and '`rle` is scored on the workflow\'s scale: its factors rescale' in rle and '+0.25' not in rle


def test_imbalance_of_an_evaluated_biological_project(tmp_path):
    """`imbalance` (#488) end to end: every DE set under every design and arm in de/, `none` in the workflow arm equal
    to the evaluation's inputs; `tied` thins the second group's library sizes, `fixed` takes the filtered reads times
    the fraction, `tmm` adds it to the model; `--de` scores against the same arm's unthinned fits and refuses results
    of another draw before writing anything."""
    project = biological_de_project(tmp_path, {'contrast': ['case', 'control'], 'null': {'splits': 2, 'seed': 1}})
    assert evaluate_cmd(project).returncode == 0
    out, bench = tmp_path / 'imbalance', project / 'benchmark'
    command = [sys.executable, str(BENCH / 'benchmark.py'), 'imbalance', '--project', str(project), '--ratios', '2', '--output', str(out)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    sets = ['all', 'null.case-1', 'null.case-2', 'null.control-1', 'null.control-2']
    folders = ['{}_{}/{}'.format(scenario, arm, name) for scenario in ('none', 'independent-2', 'tied-2') for name in sets
               for arm in ('workflow', 'fixed', 'tmmwsp')]
    assert (out / 'de/levels.tsv').read_text() == de.levels_text([folder.split('/') for folder in folders])
    for name in de.INPUTS:   # unthinned, in the preset's arm (#527): the evaluation's
        assert (out / 'de/none_tmmwsp/all/input' / name).read_text() == (bench / 'de/input' / name).read_text()
    sizes = lambda folder: {line.split('\t')[0]: [float(v) for v in line.split('\t')[1:]]
                            for line in (out / 'de' / folder / 'input/library_sizes.tsv').read_text().splitlines()[1:]}
    groups = [line.split('\t')[1] for line in (out / 'de/none_workflow/all/input/design.tsv').read_text().splitlines()[1:]]
    tied = [t / f for t, f in zip(sizes('tied-2_workflow/all')['unitas'], sizes('none_workflow/all')['unitas'])]
    assert all(r == 1 if g == 'case' else 0.4 < r < 0.6 for r, g in zip(tied, groups))
    independent = [t / f for t, f in zip(sizes('independent-2_workflow/all')['unitas'], sizes('none_workflow/all')['unitas'])]
    assert [sum(r < 0.7 for r, g in zip(independent, groups) if g == group) for group in ('case', 'control')] == [2, 2]
    assert sizes('tied-2_fixed/all')['mirge3'] == [87.0 if g == 'case' else 43.5 for g in groups]   # filtered reads (#453) times the fraction
    counts = lambda folder: [line.split('\t') for line in (out / 'de' / folder / 'input/counts.tsv').read_text().splitlines()]
    case = [i for i, column in enumerate(counts('none_workflow/all')[0]) if column in
            [line.split('\t')[0] for line in (out / 'de/none_workflow/all/input/design.tsv').read_text().splitlines()[1:] if '\tcase' in line]]
    assert [[row[i] for i in case] for row in counts('tied-2_workflow/all')] == [[row[i] for i in case] for row in counts('none_workflow/all')]
    assert (out / 'de/tied-2_tmmwsp/all/input/model.tsv').read_text() == de.model_text('case', 'control', (), 0, de.PRESET, de.PRESET_MIN_COUNT)
    assert (out / 'de/tied-2_workflow/all/input/model.tsv').read_text() == de.model_text('case', 'control', (), 0, None, de.PRESET_MIN_COUNT)
    assert 'then `benchmark.py imbalance --de` with the same ratios, arms and seed' in (out / 'imbalance.md').read_text()
    depths = (out / 'imbalance_depths.tsv').read_text().splitlines()   # 87 filtered reads in every sample
    assert depths[0] == 'design\tset\tfirst\tsecond\tratio' and 'none\tall\t87.0\t87.0\t1.0' in depths
    assert 'tied-2\tall\t87.0\t43.5\t2.0' in depths and 'independent-2\tall\t65.2\t65.2\t1.0' in depths
    assert 'tied-2\tnull.case-1\t87.0\t43.5\t2.0' in depths
    assert '| tied-2 | 87 / 44 (2.00) | 2.00 (2.00–2.00) |' in (out / 'imbalance.md').read_text()
    result = subprocess.run(command + ['--de'], capture_output=True, text=True, timeout=120)   # before de.smk
    assert result.returncode != 0 and 'no none_workflow/all/results.tsv or none_workflow/all/record.tsv or none_workflow/null.case-1/results.tsv ...' in result.stderr
    full_fits = {'MIMAT0000069': (0.4, 0.001, 0.01), 'MIMAT0000076': (-0.6, 0.01, 0.03), 'MIMAT0001631': (None, None, None)}
    low_fits = {'MIMAT0000069': (0.3, 0.01, 0.04), 'MIMAT0000076': (-0.2, 0.3, 0.6), 'MIMAT0001631': (None, None, None)}
    for folder in folders:
        de_outputs(project, full_fits if folder.startswith('none_') else low_fits, folder=folder, root=out / 'de', formula='~group')
    result = subprocess.run(command + ['--de'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    tsv = (out / 'imbalance.tsv').read_text().splitlines()
    assert tsv[0] == 'method\tdesign\tarm\tset\tmetric\tvalue' and 'mirge3\tnone\tfixed\tall\tvoom_calls\t2' in tsv
    record = json.loads((out / 'imbalance.json').read_text())   # bound to the evaluation and the scores (#532 review)
    assert record['evaluation.json'] == hashlib.sha256((project / 'benchmark/evaluation.json').read_bytes()).hexdigest()
    assert record['imbalance.tsv'] == hashlib.sha256((out / 'imbalance.tsv').read_bytes()).hexdigest() and record['analysis'] == 'preset'
    assert 'unitas\ttied-2\tworkflow\tall\tedger_recall\t0.5' in tsv and 'unitas\ttied-2\tworkflow\tall\tedger_fc_shift\t0.15' in tsv
    assert 'unitas\ttied-2\ttmmwsp\tnull\tedger_null_called\t0.5' in tsv and 'unitas\tnone\tworkflow\tnull\tvoom_offset\t-0.1' in tsv
    report = (out / 'imbalance.md').read_text()
    assert '## Null comparisons (#449)' in report and '| tied-2 | fixed | 0.50 (1.00) +0.05 | 0.50 (1.00) +0.05 |' in report
    assert '## The contrast (4 case and 4 control samples)' in report and '| tied-2 | workflow | 0.50 / 1.00 (1) +0.15 |' in report
    assert '| none | tmmwsp | 2 | 2 |' in report and 'edgeR 4.10.7, limma 3.68.5' in report and '## Realised depths' in report
    before = {name: (out / name).read_text() for name in ('imbalance.md', 'imbalance.tsv')}
    result = subprocess.run(command + ['--de', '--seed', '2'], capture_output=True, text=True, timeout=120)   # another draw
    assert result.returncode != 0 and 'de/independent-2_workflow/all/results.tsv comes from other inputs' in result.stderr
    assert 'run `benchmark.py imbalance` without --de' in result.stderr and {name: (out / name).read_text() for name in before} == before
    assert subprocess.run(command, capture_output=True, text=True, timeout=120).returncode == 0 and not (out / 'imbalance.tsv').exists()
    result = subprocess.run(command[:-2] + ['--output', str(bench)], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and "its de/ would be the evaluation's benchmark/de" in result.stderr


def test_imbalance_runs_the_null_comparisons_in_every_arm_unthinned(tmp_path):
    """#527: `--ratios none --arms ...` writes only the unthinned design, in the arms named (the factor arms with their
    normalisation in the model), and `--de` scores the null comparisons per arm."""
    project = biological_de_project(tmp_path, {'contrast': ['case', 'control'], 'null': {'splits': 2, 'seed': 1}})
    assert evaluate_cmd(project).returncode == 0
    out, bench = tmp_path / 'imbalance', project / 'benchmark'
    command = [sys.executable, str(BENCH / 'benchmark.py'), 'imbalance', '--project', str(project), '--ratios', 'none',
               '--arms', 'workflow,rle,tmmwsp', '--output', str(out)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    sets = ['all', 'null.case-1', 'null.case-2', 'null.control-1', 'null.control-2']
    folders = ['none_{}/{}'.format(arm, name) for name in sets for arm in ('workflow', 'rle', 'tmmwsp')]
    assert (out / 'de/levels.tsv').read_text() == de.levels_text([folder.split('/') for folder in folders])
    for arm in ('rle', 'tmmwsp'):
        assert (out / 'de/none_{}/all/input/model.tsv'.format(arm)).read_text() == de.model_text('case', 'control', (), 0, arm, de.PRESET_MIN_COUNT)
        assert (out / 'de/none_{}/all/input/library_sizes.tsv'.format(arm)).read_text() == (bench / 'de/input/library_sizes.tsv').read_text()
    report = (out / 'imbalance.md').read_text()
    assert '`rle` (edgeR\'s RLE factors, median of ratios, on the workflow\'s)' in report and 'Ratios: none.' in report
    fits = {'MIMAT0000069': (0.4, 0.001, 0.01), 'MIMAT0000076': (-0.6, 0.01, 0.03), 'MIMAT0001631': (None, None, None)}
    for folder in folders:
        de_outputs(project, fits, folder=folder, root=out / 'de', formula='~group')
    result = subprocess.run(command + ['--de'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    tsv = (out / 'imbalance.tsv').read_text().splitlines()
    assert 'unitas\tnone\trle\tnull\tvoom_null_called\t1.0' in tsv and 'unitas\tnone\ttmmwsp\tnull\tvoom_offset\t-0.1' in tsv
    assert not any('\tfixed\t' in line or '\ttmm\t' in line or 'independent' in line for line in tsv)
    # fits of arms the current preparation does not list are not scored (#530 review)
    result = subprocess.run(command[:-4] + ['--arms', 'workflow,fixed', '--output', str(out), '--de'], capture_output=True, text=True, timeout=120)
    assert result.returncode != 0 and 'none_fixed/all, none_fixed/null.case-1, none_fixed/null.case-2 ... not in' in result.stderr
    result = subprocess.run(command[:-4] + ['--arms', 'workflow,quantile', '--output', str(out)], capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and 'arms: quantile not one of workflow, fixed, tmm, rle, tmmwsp' in result.stderr


def test_de_snakefile_runs_the_sets_of_another_de_folder(tmp_path):
    """--config de=de: the sets `benchmark.py depth` writes in its output (#414), each depth's set one column and level."""
    for folder in ('full/all', '20/null.case-1'):
        for name in de.INPUTS:
            write(tmp_path / 'de' / folder / 'input' / name, 'x\n')
    write(tmp_path / 'de/levels.tsv', de.levels_text([('full', 'all'), ('20', 'null.case-1')]))
    result = de_snakemake(tmp_path, '-s', str(BENCH / 'de.smk'), '-n', '-p', '--cores', '1', '--config', 'de=de')
    assert result.returncode == 0, result.stdout + result.stderr
    assert '--results de/full/all/results.tsv' in result.stdout and '--results de/20/null.case-1/results.tsv' in result.stdout
    for folder in ('full/all', '20/null.case-1'):   # a fit that lost only its record runs again
        write(tmp_path / 'de' / folder / 'results.tsv', 'r\n')
        write(tmp_path / 'de' / folder / 'record.tsv', 'r\n')
    (tmp_path / 'de/20/null.case-1/record.tsv').unlink()
    result = de_snakemake(tmp_path, '-s', str(BENCH / 'de.smk'), '-n', '-p', '--cores', '1', '--config', 'de=de')
    assert '--results de/20/null.case-1/results.tsv' in result.stdout and '--results de/full/all/results.tsv' not in result.stdout
    result = de_snakemake(tmp_path, '-s', str(BENCH / 'de.smk'), '-n', '--cores', '1')
    assert result.returncode != 0 and '`depth` for --config de=de in its output' in result.stdout + result.stderr



# miRNAs inside other RNA classes, on real data (#415)

MIR21 = 'TAGCTTATCAGACTGATGTTGA'
OTHER_RNA = {
    'gtrnadb': '>Homo_sapiens_tRNA-Leu-TAA-1-1 (tRNAscan-SE ID: chr6.trna1) Leu (TAA) 76 bp\n{}\n'.format(
        ('GCCGGATTAGCTCAGTTGGTAGAGC' + MIR21 + 'TTAAGCCTGTGGATCC').replace('T', 'U')),
    'ensembl_ncrna': '>ENST1.1 ncrna transcript_biotype:misc_RNA gene_symbol:RNY1\nGGCTGGTCCGAAGGTAGTGAGTTATCTCAATTGATTGTTCACAGTCAGTTACAGATCG\n'}


def test_other_rna_flags_the_mirnas_inside_other_classes(tmp_path):
    """#415 end to end: miR-21-5p lies inside a tRNA, so it is flagged; its reads, which UNITAS keeps in the knockout,
    lie inside the tRNA too."""
    sequences = {'miR-16-5p': 'TAGCAGCACGTAAATATTGGCG', 'miR-21-5p': MIR21}
    project = knockout_project(tmp_path, OTHER_RNA, sequences)
    result = evaluate_cmd(project, '--bootstrap', '20')
    assert result.returncode == 0, result.stderr
    bench = project / 'benchmark'
    assert (bench / 'other_rna.tsv').read_text() == ('mature_id\tmirna\tclass\tmolecules\tdifferences\n'
                                                     'MIMAT0000076\thsa-miR-21-5p\ttRNA\ttRNA-Leu-TAA-1-1\t0\n')
    metrics = {row.split('\t')[0]: row.split('\t')[1:] for row in (bench / 'metrics.tsv').read_text().splitlines()[1:]}
    # per sample, UNITAS: P 40 of 641 miRNA reads on miR-21-5p, K 20 of 24; detected P {16, 21}, K {21}
    assert metrics['flagged_reads'][0] == str(round(statistics.median([40 / 641, 40 / 641, 20 / 24, 20 / 24]), 4))
    assert metrics['flagged_detected'] == ['1.0', '0.5'] and metrics['detected_unflagged'] == ['0.5', '0.5']  # miRge3: 2 reads in K
    assert metrics['read_in_other_class'] == [str(round(120 / 1330, 4)), str(round(84 / 1290, 4))]   # miR-21-5p's reads of all
    assert metrics['knockout_surviving_flagged'] == ['1', '0']
    report = (bench / 'report.md').read_text()
    assert '## miRNAs inside other RNA classes (#415)' in report and '- tRNA: hsa-miR-21-5p (tRNA-Leu-TAA-1-1).' in report
    assert 'Surviving miRNAs that lie inside molecules of other RNA classes (#415), per method: unitas: hsa-miR-21-5p.' in report
    ci = {row.split('\t')[0] for row in (bench / 'metrics_ci.tsv').read_text().splitlines()[1:]}  # metric, row, value, low, high
    assert 'detected_unflagged' in ci and 'read_in_other_class' not in ci
    tsv = (bench / 'knockout.tsv').read_text().splitlines()
    assert tsv[0].endswith('\tsurviving\tother_class') and 'unitas\tDROSHA KO\tMIMAT0000076\thsa-miR-21-5p\t40.0\t20.0\t0.5\t1\ttRNA:tRNA-Leu-TAA-1-1' in tsv
    out = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(out)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert 'detected_unflagged' in out.read_text() and 'read_in_other_class' in out.read_text()


def test_other_rna_declaration_and_reads_inside_molecules(tmp_path):
    molecules = {'tRNA-gtrnadb': [('tRNA-1', 'AAAA' + MIR21 + 'CCCC', None)], 'mRNA-ensembl': [('GENE', 'GGGG' + MIR21, None)]}
    assert decoys.contained(molecules, {MIR21, MIR21[2:], 'ACGTACGTACGTACGTAC'}) == {MIR21: ['tRNA'], MIR21[2:]: ['tRNA']}  # not mRNA
    assert decoys.embedded(molecules, {'MIMAT0000076': MIR21, 'MIMAT0000069': 'TAGCAGCACGTAAATATTGGCG'}) == {'tRNA': {'MIMAT0000076': ['tRNA-1']}}

    spec = {'name': 'b', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'methods': ['unitas'], 'data': 'd',
            'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 's'},
            'samples': [{'sample': 'S1', 'group': 'g', 'runs': [{'run': 'R1', 'url': 'u', 'md5': 'm'}]}]}
    for other, message in (({'sources': {'ensembl_cdna': {'url': 'u', 'sha256': 's'}}}, 'other_rna takes `sources`'),
                           ({'sources': {'gtrnadb': {'url': 'u'}}}, 'other_rna takes `sources`'), ({'files': {}}, 'other_rna takes `sources`')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            benchmark.load_dataset(write(tmp_path / 'b.yaml', yaml.safe_dump(dict(spec, other_rna=other))))
    spec['other_rna'] = {'sources': {'gtrnadb': {'url': 'https://x/t.fa', 'sha256': 's'}, 'ensembl_ncrna': {'url': 'https://x/n.fa.gz', 'sha256': 't'}}}
    loaded = benchmark.load_dataset(write(tmp_path / 'b.yaml', yaml.safe_dump(spec)))
    targets = {str(t[3]) for t in fill.targets(loaded, '/ext')}
    assert {'/ext/d/other_rna/gtrnadb.fa', '/ext/d/other_rna/ensembl_ncrna.fa.gz'} <= targets


# The miRNAs expected to survive a DROSHA knockout (#478)

import knockout_expected  # noqa: E402

EXPECTED_HEADER = '# a test list\nmature_id\tmirna\treason\tsource\n'


def test_the_expected_list_from_the_study_and_mirtrondb(tmp_path):
    """knockout_expected.py: the study's six by accession, and every human mature exactly inside a mirtronDB precursor
    with the PubMed IDs behind it; one row per mature (miR-877-5p from both); mouse and outside matures left out."""
    rng = random.Random(7)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    precursor = seq(60)
    inside, outside = precursor[5:27], seq(22)
    paper = {a: seq(22) for a, _, _ in knockout_expected.PAPER}
    paper['MIMAT0004949'] = precursor[30:52]                                     # miR-877-5p, a mirtron in both sources
    mature = ''.join('>hsa-miR-{} {} Homo sapiens\n{}\n'.format(i, a, s.replace('T', 'U')) for i, (a, s) in enumerate(paper.items()))
    mature += ('>hsa-miR-9001-5p MIMAT9000001 x\n{}\n>hsa-miR-9002 MIMAT9000002 x\n{}\n>mmu-miR-9003 MIMAT9000003 x\n{}\n'.format(
        inside.replace('T', 'U'), outside, inside))
    columns = 'specie\tid\tname\tpaper\ttype\thairpin arm\thost gene\tchromosome\tstart\tend\tstrand\tsequence\n'
    row = 'H. sapiens \t{} \thsa-mirtron-{} \t{} \tprecursor \t- \tGENE(1) \t1 \t1 \t60 \t+ \t{}\n'
    export = write(tmp_path / 'precursors.tsv', '##mirtronDB tabular format \n' + columns + row.format(1, 1, 26325366, precursor.replace('T', 'U')) +
                   row.format(2, 2, 22955976, 'GG' + inside + 'CC'))
    fa = write(tmp_path / 'mature.fa', mature)
    knockout_expected.main(['--precursors', str(export), '--exported', '2026-11-21', '--mature', str(fa), '--output', str(tmp_path / 'list.tsv')])
    listed = knockout_expected.read_list(tmp_path / 'list.tsv')
    assert set(listed) == set(paper) | {'MIMAT9000001'}
    assert listed['MIMAT9000001'] == ('hsa-miR-9001-5p', 'mirtron', 'mirtronDB v2 PMID 22955976,26325366')
    assert listed['MIMAT0004949'][1:] == ('mirtron', 'Kim et al. 2016 Fig. 3B; mirtronDB v2 PMID 26325366')
    assert listed['MIMAT0000510'][1:] == ("5' capped", 'Kim et al. 2016 Fig. 3B')
    text = (tmp_path / 'list.tsv').read_text()
    assert hashlib.sha256(export.read_bytes()).hexdigest() in text and '2 human precursors, exported 2026-11-21' in text
    for broken, message in ((mature.replace('MIMAT0000510', 'MIMAT0000000'), 'MIMAT0000510 of Kim et al. 2016 not in the mature'),
                            (mature + '>hsa-miR-1254 MIMAT0005905 x\nAAAA\n', "add Kim et al. 2016's miR-1254-5p"),
                            (mature.replace(paper['MIMAT0000510'].replace('T', 'U'), precursor[1:23].replace('T', 'U')), "is 5' capped in Kim")):
        write(fa, broken)
        with pytest.raises(SystemExit, match=re.escape(message)):
            knockout_expected.main(['--precursors', str(export), '--exported', 'd', '--mature', str(fa), '--output', str(tmp_path / 'x.tsv')])
    write(export, columns + row.format(1, 1, 1, precursor).replace('H. sapiens', 'M. musculus'))
    with pytest.raises(SystemExit, match='the human precursors only'):
        knockout_expected.precursors(export)
    for bad in ('mature_id\tmirna\treason\n', EXPECTED_HEADER + 'MIMAT1\tm\t\tx\n', EXPECTED_HEADER + 'MIMAT1\tm\tmirtron\tx\n' * 2):
        with pytest.raises(SystemExit, match='knockout_expected.py: '):
            knockout_expected.read_list(write(tmp_path / 'bad.tsv', bad))


def test_the_knockout_declaration_s_expected_list_is_made_from_its_mirbase_release():
    """GSE77989's list: the study's six and mirtronDB's mirtrons, from the mature.fa the declaration names."""
    spec = benchmark.load_dataset(BENCH / 'datasets/gse77989_hct116_knockouts.yaml')
    path = BENCH / 'datasets' / spec['knockout']['expected']
    listed = knockout_expected.read_list(path)
    assert 'miRBase mature.fa sha256 {};'.format(spec['mirbase']['sha256']) in path.read_text()
    assert {a for a, (_, _, source) in listed.items() if 'Kim et al. 2016' in source} == {a for a, _, _ in knockout_expected.PAPER}
    assert collections.Counter(reason for _, reason, _ in listed.values()) == {'mirtron': 469, "5' capped": 5}
    assert listed['MIMAT0002174'][:2] == ('hsa-miR-484-5p', "5' capped") and listed['MIMAT0027552'][:2] == ('hsa-miR-6826-5p', 'mirtron')


def test_knockout_survivors_split_by_the_expected_list():
    """Of a method's only survivors: expected; not expected but tested by another method (which does not list it);
    not tested elsewhere. Expected miRNAs tested and surviving per method."""
    result = {'a': {'ratios': {'KO': {'E': (10.0, 8.0, 0.8), 'T': (20.0, 10.0, 0.5), 'N': (30.0, 12.0, 0.4), 'M': (50.0, 1.0, 0.02)}}},
              'b': {'ratios': {'KO': {'T': (20.0, 1.0, 0.05), 'M': (50.0, 30.0, 0.6)}}}}
    per, _ = biological.survivors(result, ['a', 'b'], 'KO')
    split = biological.expected_split(result, per, ['a', 'b'], 'KO', {'E', 'M', 'Q'})
    assert split['a']['tested_expected'] == {'E', 'M'} and split['a']['surviving_expected'] == {'E'} and split['a']['only_expected'] == {'E'}
    assert split['a']['only_tested_elsewhere'] == {'T'} and split['a']['only_untested_elsewhere'] == {'N'}
    assert split['a']['only_unexpected_reads'] == pytest.approx(22.0)
    assert split['b']['surviving_expected'] == {'M'} and split['b']['only_expected'] == {'M'} and split['b']['only_unexpected_reads'] == 0.0


def test_evaluate_a_knockout_dataset_with_an_expected_list(tmp_path):
    """prepare copies the list into the project; the survivors are split by it; with other_rna, the flagged miRNAs are
    expected too."""
    listed = EXPECTED_HEADER + "MIMAT0000076\thsa-miR-21-5p\tmirtron\tx\nMIMAT0001631\thsa-miR-451a\t5' capped\tx\nMIMAT9999999\tother\tmirtron\tx\n"
    project = knockout_project(tmp_path, expected=listed)
    assert (project / 'benchmark/expected.tsv').read_text() == listed
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    bench = project / 'benchmark'
    section = (bench / 'report.md').read_text().split('## Knockouts (#452)')[1].split('\n## ')[0]
    assert "Expected to survive (`knockout.expected`, #478): 2 miRNAs (1 5' capped, 1 mirtron); 2 of the 3 listed are in this miRBase release." in section
    for row in ('| expected tested | 1 | 1 |', '| expected surviving | 1 | 0 |', '| only: expected | 1 | 0 |', '| only: tested elsewhere | 0 | 0 |',
                '| only_unexpected_reads | 0.0 | 0.0 |', '| hsa-miR-21-5p | 1 | mirtron | **0.50** | 0.05 |'):
        assert row in section, row
    assert 'Expected miRNAs tested but not surviving, per method (most control reads first): mirge3: hsa-miR-21-5p.' in section
    metrics = {row.split('\t')[0]: row.split('\t')[1:] for row in (bench / 'metrics.tsv').read_text().splitlines()[1:]}
    assert metrics['knockout_surviving_expected'] == ['1', '0'] and metrics['knockout_surviving_unexpected'] == ['0', '0']
    tsv = (bench / 'knockout.tsv').read_text().splitlines()
    assert tsv[0].endswith('\tsurviving\texpected') and 'unitas\tDROSHA KO\tMIMAT0000076\thsa-miR-21-5p\t40.0\t20.0\t0.5\t1\tmirtron' in tsv
    assert 'unitas\tDROSHA KO\tMIMAT0000069\thsa-miR-16-5p\t600.0\t3.0\t0.005\t0\t' in tsv
    out = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(out)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert 'knockout_surviving_expected' in out.read_text() and 'knockout_surviving_unexpected' in out.read_text()
    flagged = knockout_project(tmp_path / 'flagged', OTHER_RNA, {'miR-16-5p': 'TAGCAGCACGTAAATATTGGCG', 'miR-21-5p': MIR21},
                               EXPECTED_HEADER + "MIMAT0001631\thsa-miR-451a\t5' capped\tx\n")
    result = evaluate_cmd(flagged)
    assert result.returncode == 0, result.stderr
    tsv = (flagged / 'benchmark/knockout.tsv').read_text().splitlines()
    assert 'unitas\tDROSHA KO\tMIMAT0000076\thsa-miR-21-5p\t40.0\t20.0\t0.5\t1\ttRNA:tRNA-Leu-TAA-1-1\tinside another RNA class (#415)' in tsv



def test_each_routes_counting_settings_are_reported_with_its_results(tmp_path):
    """#417: the settings a route recorded with its count table (quant/<route>/settings.tsv) are in the report's Routes
    section and settings.tsv, listed in evaluation.json; a record for another table stops that route; a route without a
    record is "not recorded"."""
    project = knockout_project(tmp_path)
    quant = project / 'data/tmp/smallrna/quant'
    write(quant / 'unitas/settings.tsv', 'field\tvalue\tsource\nrefseq\tnone\tfilter.spikein\noptions\tUNITAS defaults\tfixed\n'
          'table_sha256\t{}\tx\n'.format(adapters.table_sha256('unitas', quant)))
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    bench = project / 'benchmark'
    report = (bench / 'report.md').read_text()
    assert '- unitas: refseq `none`; options (fixed) `UNITAS defaults`' in report and '- mirge3: not recorded (quantified before #417)' in report
    lines = (bench / 'settings.tsv').read_text().splitlines()
    assert lines[:3] == ['route\tfield\tvalue\tsource', 'unitas\trefseq\tnone\tfilter.spikein', 'unitas\toptions\tUNITAS defaults\tfixed']
    assert [line.split('\t')[:2] for line in lines[3:]] == [['filter', 'trimming route'], ['filter', 'end cuts'], ['filter', 'minimum length'],
                                                          ['filter', 'spike-in sets']]  # the project's filter (#659), no spike-ins
    assert 'settings.tsv' in json.loads((bench / 'evaluation.json').read_text())
    out = tmp_path / 'summary.md'
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'summary', '--projects', str(project), '--output', str(out)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr  # read_evaluation accepts the new file
    write(quant.parent / 'benchmark/mirge3/settings.tsv', 'field\tvalue\tsource\nmir_db\tmiRBase\tquant.mirge3.db\ntable_sha256\t{}\tx\n'.format('0' * 64))
    result = evaluate_cmd(project)
    assert result.returncode == 0, result.stderr
    states = (bench / 'routes.tsv').read_text()
    assert 'mirge3\tstopped\tsettings record was written for another count table; run the benchmark workflow there (`benchmark_all`)' in states


def test_the_summary_groups_the_seeds_of_one_synthetic_declaration(tmp_path):
    """#455: projects of one synthetic declaration that differ only by the seed of the draw (or by the routes selected)
    get a table over the seeds: mean and range per key metric and route, and whether the routes rank the same in each."""
    import summary
    root = tmp_path / 'projects'
    base = {'libprepkit': 'Kit A', 'name': 'synthetic_set', 'kind': 'synthetic', 'methods': ['unitas', 'tesmall']}
    values = {1: ('0.9', '0.8', '0.5', '0.6'), 2: ('0.95', '0.85', '0.7', '0.6'), 3: ('0.92', '0.7', '0.6', '0.65')}
    projects = [summary_project(root, 'seed{}'.format(n), dict(base, synthetic={'mode': 'reduced', 'seed': n}),
                                [['metric', 'unitas', 'tesmall'], ['recovered', a, b], ['exact', c, d]], truth=[('S01', 60)])
                for n, (a, b, c, d) in values.items()]
    projects.append(summary_project(root, 'other', dict(base, synthetic={'mode': 'reduced', 'seed': 4, 'mirnas': 10}),  # another set
                                    [['metric', 'unitas', 'tesmall'], ['recovered', '0.1', '0.2'], ['exact', '0.1', '0.2']], truth=[('S01', 60)]))
    out = tmp_path / 'summary.md'
    summary.write(projects, out)
    text = out.read_text()
    table = text.split('### synthetic_set over seeds 1, 2, 3')[1]
    assert '| recovered | 0.9233 (0.9–0.95) | 0.7833 (0.7–0.85) | 1 of 1 pairs |' in table  # unitas above tesmall in each
    assert '| exact | 0.6 (0.5–0.7) | 0.6167 (0.6–0.65) | 0 of 1 pairs |' in table          # tesmall first in seed 1 only
    assert 'over seeds 1, 2, 3, 4' not in text and text.count('over seeds') == 1               # the other declaration stays apart
    summary.write(projects, tmp_path / 'summary.html')
    assert 'synthetic_set over seeds 1, 2, 3' in (tmp_path / 'summary.html').read_text()
    # a genome-wide draw prepared before #500 has no min_length: drawn at 15, the same set as one recorded at 15
    genome = [summary_project(root, 'genome{}'.format(n), dict(base, name='genome_set', synthetic=dict({'mode': 'genome', 'seed': n}, **extra)),
                              [['metric', 'unitas', 'tesmall'], ['recovered', '0.9', '0.8']], truth=[('S01', 60)])
              for n, extra in ((1, {}), (2, {'min_length': 15}), (3, {'min_length': 16}))]
    for project in genome:   # genome mode: mixed and probe samples
        write(project / 'benchmark/samples.tsv', 'sample\tkind\nS01\tmixed\n')
    summary.write(genome, tmp_path / 'genome.md')
    text = (tmp_path / 'genome.md').read_text()
    assert '### genome_set over seeds 1, 2' in text and 'over seeds 1, 2, 3' not in text   # the draw at 16 is another set
    twice = summary_project(root, 'seed2_again', dict(base, synthetic={'mode': 'reduced', 'seed': 2}),
                            [['metric', 'unitas', 'tesmall'], ['recovered', '0.9', '0.8']], truth=[('S01', 60)])
    with pytest.raises(ValueError, match='with the same seed 2'):
        summary.write(projects + [twice], tmp_path / 'again.md')


# Scenarios of the genome-wide synthetic set (#453)

def test_a_scenario_extends_its_base_declaration(tmp_path):
    base = benchmark.load_dataset(BENCH / 'datasets/synthetic_hsa_genome.yaml')
    null = benchmark.load_dataset(BENCH / 'datasets/synthetic_hsa_genome_null.yaml')
    unbalanced = benchmark.load_dataset(BENCH / 'datasets/synthetic_hsa_genome_unbalanced.yaml')
    for scenario in (null, unbalanced):
        assert {k for k in scenario if scenario[k] != base[k]} == {'name', 'synthetic'} and 'extends' not in scenario
        # the unbalanced set also changes the look-alike load and the edited share between the groups (#550)
        assert {k for k in scenario['synthetic'] if scenario['synthetic'][k] != base['synthetic'][k]} == \
            ({'structure', 'lookalikes', 'edited'} if scenario is unbalanced else {'structure'})
        assert scenario['synthetic']['structure']['nuisance'] == base['synthetic']['structure']['nuisance']  # merged key by key
    assert null['synthetic']['structure']['group']['fraction'] == 0
    assert all(f > 0 for f in unbalanced['synthetic']['structure']['group']['log2']) and unbalanced['synthetic']['structure']['group']['abundant'] == 5
    assert benchmark.merged({'a': {'b': 1, 'c': [1, 2]}, 'd': 1}, {'a': {'c': [3]}}) == {'a': {'b': 1, 'c': [3]}, 'd': 1}  # lists are replaced
    write(tmp_path / 'base.yaml', yaml.safe_dump(dict(base, data='x')))
    for change, message in (({'extends': 'base.yaml'}, 'needs a name of its own'),
                            ({'extends': 'base.yaml', 'name': base['name']}, 'needs a name of its own'),
                            ({'extends': 'absent.yaml', 'name': 'n'}, 'which is not a declaration beside it'),
                            ({'extends': 'chained.yaml', 'name': 'n'}, 'one level only'),
                            ({'extends': '../datasets/base.yaml', 'name': 'n'}, 'by its file name'),
                            ({'extends': 'base.yaml', 'name': 'n', 'mirbase': {'release': '22'}}, 'keeps its dataset and references; it changes mirbase'),
                            ({'extends': 'base.yaml', 'name': 'n', 'data': 'other'}, 'it changes data'),
                            ({'extends': 'base.yaml', 'name': 'n', 'synthetic': {'decoys': {}}}, 'it changes synthetic.decoys')):
        write(tmp_path / 'chained.yaml', yaml.safe_dump({'extends': 'base.yaml', 'name': 'c'}))
        with pytest.raises(SystemExit, match=message):
            benchmark.load_dataset(write(tmp_path / 'scenario.yaml', yaml.safe_dump(change)))


def test_false_calls_against_the_changes_need_them_mostly_one_way():
    """#453: unchanged features called opposite to the known changes, when at least two thirds go one way."""
    features = [('U1', 0.0), ('U2', 0.0), ('U3', 0.0), ('C1', 1.0), ('C2', 2.0), ('C3', 1.0)]
    fit = {'U1': (-0.4, 0.001, 0.01), 'U2': (-0.3, 0.2, 0.3), 'U3': (0.3, 0.001, 0.01), 'C1': (1.0, 0.001, 0.01), 'C2': (2.0, 0.001, 0.01),
           'C3': (1.0, 0.001, 0.01), 'C4': (-1.0, 0.001, 0.01)}
    results = {('m', test, f): v for test in de.TESTS for f, v in fit.items()}
    values = de.scores(results, features, ['m'])['m']
    assert values['voom_false_calls_against'] == 0.3333 and values['voom_false_calls'] == 0.6667  # U1 against, U3 with
    balanced = [('U1', 0.0), ('U2', 0.0), ('U3', 0.0), ('C1', 1.0), ('C2', 2.0), ('C3', 1.0), ('C4', -1.0)]
    assert de.scores(results, balanced, ['m'])['m']['edger_false_calls_against'] == 0.3333  # 3 of 4 up: one way
    balanced[4] = ('C2', -2.0)
    assert math.isnan(de.scores(results, balanced, ['m'])['m']['edger_false_calls_against'])  # 2 up, 2 down: no direction
    assert de.scores(results, balanced, ['m'], way=1)['m']['edger_false_calls_against'] == 0.3333  # a bootstrap draw: the full design's way
    assert de.direction(features) == 1 and de.direction(balanced) == 0


# MirGeneDB strata (#493)

import mirgenedb  # noqa: E402

MIRGENEDB_GFF = ('##gff-version 3\n# microRNAs:    MirGeneDB v3.0\n'
                 'chr1\t.\tpre_miRNA\t1\t60\t.\t+\t.\tID=Hsa-Mir-15-P2a_pre;Alias=MI0000070\n'
                 'chr1\t.\tmiRNA\t1\t22\t.\t+\t.\tID=Hsa-Mir-15-P2a_5p;Alias=MIMAT0000069\n'
                 'chr1\t.\tmiRNA\t40\t60\t.\t+\t.\tID=Hsa-Mir-21_3p*;Alias=MIMAT0000076\n')


def test_mirgenedb_strata_split_detection_reads_and_disputes(tmp_path):
    """#493: arms, star arms and miRBase-only accessions; an identical-sequence group takes its members' first stratum;
    detected and read share per stratum; the disputed miRNAs."""
    listed, info = mirgenedb.read_gff(write(tmp_path / 'm.gff3', MIRGENEDB_GFF))
    assert listed == {'MIMAT0000069': 'mirgenedb', 'MIMAT0000076': 'star'} and info == {'release': 'v3.0', 'species': {'Hsa'}}
    with pytest.raises(ValueError, match='no miRNA row'):
        mirgenedb.read_gff(write(tmp_path / 'empty.gff3', '##gff-version 3\n'))
    # only the Alias attribute counts: an accession in Dbxref alone is not listed
    other, _ = mirgenedb.read_gff(write(tmp_path / 'x.gff3', 'chr1\t.\tmiRNA\t1\t22\t.\t+\t.\tID=Hsa-Mir-1_5p;Alias=MIMAT0000001;Dbxref=MIMAT0000002\n'))
    assert other == {'MIMAT0000001': 'mirgenedb'}
    stratum = mirgenedb.strata(listed, [['MIMAT0000001', 'MIMAT0000076']])   # a group whose second member is a star arm
    assert [stratum(a) for a in ('MIMAT0000069', 'MIMAT0000076', 'MIMAT0000001', 'MIMAT0009999')] == ['mirgenedb', 'star', 'star', 'mirbase_only']
    by = {('a', 'S1'): {'MIMAT0000069': 900, 'MIMAT0009999': 100}, ('a', 'S2'): {'MIMAT0000069': 5, 'MIMAT0009999': 15},
          ('b', 'S1'): {'MIMAT0000069': 900}, ('b', 'S2'): {'MIMAT0000069': 5}}
    values = mirgenedb.biological_values(by, ['a', 'b'], ['S1', 'S2'], stratum)
    assert values['a']['detected.mirgenedb'] == 0.5 and values['a']['detected.mirbase_only'] == 1.0 and values['b']['detected.mirbase_only'] == 0
    assert values['a']['reads.mirbase_only'] == round(statistics.median([0.1, 0.75]), 4) and values['b']['reads.mirgenedb'] == 1.0
    assert values['a']['detected_alone.mirbase_only'] == 1.0 and values['a']['detected_alone.mirgenedb'] == 0 and values['b']['detected_alone.mirgenedb'] == 0
    counts, rows = mirgenedb.disputed(by, ['a', 'b'], stratum)
    assert counts == {'mirgenedb': (1, 0), 'star': (0, 0), 'mirbase_only': (1, 1)}   # 115 reads against none
    assert rows == [(116.0, 'MIMAT0009999', {'a': 115}, 'mirbase_only')]
    lines = mirgenedb.biological_lines(values, counts, rows, ['a', 'b'], lambda a: 'name-' + a, 'a source line', benchmark.md_table)
    assert '| name-MIMAT0009999 | mirbase_only | 116 | 115 | 0 |' in lines and 'mirbase_only 1 of 1' in '\n'.join(lines)


def test_evaluate_with_mirgenedb_strata(tmp_path):
    """`evaluate --mirgenedb` (#493) on a biological project: the strata in metrics.tsv and the report; refused for a
    dataset kind without strata."""
    project = knockout_project(tmp_path)
    gff = write(tmp_path / 'human_MirGeneDB.gff3', MIRGENEDB_GFF)
    result = evaluate_cmd(project, '--mirgenedb', str(gff))
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (project / 'benchmark/metrics.tsv').read_text().splitlines()}
    assert table['detected.mirgenedb'] == ['0.5', '0.5'] and table['detected.star'] == ['1.0', '0.5'] and table['detected.mirbase_only'] == ['0.0', '0.0']
    report = (project / 'benchmark/report.md').read_text()
    assert '## MirGeneDB strata (#493)' in report and 'MirGeneDB v3.0 annotation' in report and '2 accessions listed, 1 of them star arms' in report
    assert table['detected_alone.star'] == ['0.5', '0.0']   # miR-21-5p: miRge3 has 2 reads in the knockouts
    mouse = write(tmp_path / 'mouse_MirGeneDB.gff3', MIRGENEDB_GFF.replace('Hsa-', 'Mmu-'))
    result = evaluate_cmd(project, '--mirgenedb', str(mouse))
    assert result.returncode != 0 and 'has MirGeneDB IDs of Mmu, not of homo_sapiens (Hsa-)' in result.stderr
    assert (project / 'benchmark/report.md').read_text() == report   # stopped before writing anything
    assert 'mirgenedb 0 of 1; star 0 of 1; mirbase_only 0 of 0' in report
    pool = de_project(tmp_path / 'pool')
    result = evaluate_cmd(pool, '--mirgenedb', str(gff))
    assert result.returncode != 0 and '--mirgenedb (#493) is for biological and mixture datasets and the genome-wide synthetic set' in result.stderr


def test_other_rna_flag_allows_a_difference_or_two_against_functional_genes():
    """miRBase holds fragments of other classes with an error, a modification read through or a base past the end (a
    tRNA's CCA): flagged with a difference at 18-19 nt and two from 20 nt, but only against named functional genes."""
    trna = 'GGGGGGGGGG' + 'TCCGAGTCACGGCACCA'  # a 3' end with its added CCA
    one = 'A' + trna[-17:]                       # 18 nt: one base before the molecule's start of this window differs
    past = trna[-18:] + 'T'                      # 19 nt: one base past the molecule's end
    two = 'CC' + trna[-20:-2] + 'CA'             # 22 nt, two mismatches at the 5' end... and on the molecule
    molecules = {'tRNA-gtrnadb': [('tRNA-His-GTG-1-1', trna, None)],
                 'other_ncRNA-ensembl': [('RNU6-346P', 'TTTTTTTTTT' + MIR21 + 'TTTT', None), ('RN7SL1', 'AAAAAAAAAA' + MIR21[:-1] + 'G', None)]}
    found = decoys.near_embedded(molecules, {'one': one, 'past': past, 'short': 'A' + trna[-16:], 'pseudo': MIR21[:-1] + 'C',
                                             'exact_pseudo': MIR21, 'functional': MIR21})
    assert found['tRNA']['one'] == [('tRNA-His-GTG-1-1', 1)] and found['tRNA']['past'] == [('tRNA-His-GTG-1-1', 1)]
    assert 'short' not in found['tRNA']  # 17 nt: exact only
    assert found['other_ncRNA']['exact_pseudo'] == [('RN7SL1', 1), ('RNU6-346P', 0)]
    assert found['other_ncRNA']['pseudo'] == [('RN7SL1', 1)]  # with a difference: not against the pseudogene
    assert all(decoys.functional(n) for n in ('RN7SL1', 'SNORD43', 'tRNA-His-GTG-1-1', 'RMRP', '28S'))
    assert not any(decoys.functional(n) for n in ('RNU6-346P', 'U4', 'Y_RNA', 'ENST00000973306.1', 'RNA5SP12', 'ENSMUST00000082908.1'))
    gene = 'AAAAAAAAAA' + 'GCATTGGTGGTTCAGTGGTAGAATTCTCGC' + 'AAAAAAAAAA'
    twenty, nineteen = gene[10:30], gene[10:29]
    two = lambda s: ('T' if s[0] != 'T' else 'G') + ('T' if s[1] != 'T' else 'G') + s[2:]  # two 5' mismatches
    near = decoys.near_embedded({'snoRNA-ensembl': [('SNORD1', gene, None)]}, {'20': two(twenty), '19': two(nineteen),
                                                                                '14': gene[12:26]})
    assert near['snoRNA'] == {'20': [('SNORD1', 2)], '14': [('SNORD1', 0)]}  # two differences: 20 nt, not 19; 14 nt exact
