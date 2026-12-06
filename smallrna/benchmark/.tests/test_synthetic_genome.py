"""Genome-wide synthetic dataset (#412): the generator (synthetic_genome.py), its metrics (genome_metrics.py) and the
benchmark's prepare and evaluate in genome mode, on a small fake miRBase with each hard case in it."""
import collections
import copy
import gzip
import json
import math
from pathlib import Path
import hashlib
import random
import re
import subprocess
import sys

import numpy as np
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
BENCH = ROOT / 'smallrna/benchmark'
sys.path.insert(0, str(BENCH))
import adapters  # noqa: E402
import benchmark  # noqa: E402
import decoys  # noqa: E402
import fill  # noqa: E402
import genome_metrics as gm  # noqa: E402
import synthetic_genome as sg  # noqa: E402

ADAPTER = 'TGGAATTCTCGGGTGCCAAGG'
SPEC = {
    'mode': 'genome', 'seed': 2, 'mirnas': 16, 'min_length': 15,   # min_length: set by prepare (#500)
    'abundance': {'zipf': 1.0, 'tail': {'mirnas': 3, 'reads': [1, 5]}},
    'near_identical': {'ratio': 100, 'partner_absent': 0.0},
    'reads': {'mean': 3000, 'cv': 0.2},
    'groups': {'control': 3, 'case': 3},
    'dispersion': {'asymptotic': 0.01, 'extra': 0.1},
    'structure': {'group': {'fraction': 0.25, 'log2': [-2, 2], 'include': ['near_identical']},
                  'nuisance': {'sd': 0.3, 'group_correlation': 0.3}},
    'coregulate': {'distance': 10000, 'shared': 0.8},
    'isomirs': {'canonical': 0.8, '3p_trim_1': 0.06, '3p_trim_2': 0.02, '3p_templated_1': 0.04, '3p_templated_2': 0.01,
                '3p_add_A': 0.03, '3p_add_U': 0.02, '5p_shift': 0.02},
    'errors': {'rate': 0.001, 'first_base': 0.02},
    'qualities': {'correct': {37: 0.9, 23: 0.08, 12: 0.02}, 'error': {12: 0.6, 2: 0.25, 23: 0.15}},
    'random_reads': {'per_million': 1000, 'length': [18, 20]},
    'probes': {'replicates': 1, 'carrier': {'mirnas': 3, 'reads': 20}, 'probe': {'mirnas': 3, 'reads': 10}},
}


def fake_mirbase(folder, n=40, seed=3):
    """mature.fa, hairpin.fa and genes.gff3 of n human miRNAs (miR-T1 ...), with the hard cases: T1 and T2 share their
    mature sequence; T3 and T4 differ at one position; T5 is T6 without its last base; T7 is at two loci; T8 and T9 lie
    within 10 kb; T10's hairpin has an A after the mature (its added A is templated)."""
    rng = random.Random(seed)
    rand = lambda k: ''.join(rng.choice('ACGT') for _ in range(k))
    matures = {i: rand(22) for i in range(1, n + 1)}
    matures[2] = matures[1]
    matures[4] = matures[3][:10] + ('A' if matures[3][10] != 'A' else 'C') + matures[3][11:]
    matures[6] = rand(23)
    matures[5] = matures[6][:-1]
    mature_fa, hairpin_fa, gff = [], [], ['##gff-version 3']
    for i in range(1, n + 1):
        after = 'A' + rand(19) if i == 10 else ('C' + rand(19))
        hairpin = rand(10) + matures[i] + after + rand(22) + rand(10)
        loci = [(i * 100000, '+')] + ([(i * 100000 + 500000, '-')] if i == 7 else [])
        if i == 9:
            loci = [(8 * 100000 + 3000, '+')]
        mature_fa.append('>hsa-miR-T{0}-5p MIMAT9{0:06d} Homo sapiens miR-T{0}-5p\n{1}'.format(i, matures[i].replace('T', 'U')))
        for k, (start, strand) in enumerate(loci):
            hp = 'MI9{:06d}'.format(i * 10 + k)
            hairpin_fa.append('>hsa-mir-T{}{} {} Homo sapiens mir-T{} stem-loop\n{}'.format(i, '-{}'.format(k + 1) if len(loci) > 1 else '', hp, i,
                                                                                            hairpin.replace('T', 'U')))
            gff.append('chr1\t.\tmiRNA_primary_transcript\t{}\t{}\t.\t{}\t.\tID={};Alias={};Name=hsa-mir-T{}'.format(
                start, start + len(hairpin) - 1, strand, hp, hp, i))
            gff.append('chr1\t.\tmiRNA\t{}\t{}\t.\t{}\t.\tID=MIMAT9{:06d}{};Alias=MIMAT9{:06d};Name=hsa-miR-T{}-5p;Derives_from={}'.format(
                start + 10, start + 10 + len(matures[i]) - 1, strand, i, '_1' if k else '', i, i, hp))
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'mature.fa').write_text('\n'.join(mature_fa) + '\n>mmu-miR-X MIMAT0000001 Mus musculus miR-X\nACGUACGUACGUACGUACGUAC\n')
    (folder / 'hairpin.fa').write_text('\n'.join(hairpin_fa) + '\n')
    (folder / 'genes.gff3').write_text('\n'.join(gff) + '\n')
    return [folder / 'mature.fa', folder / 'hairpin.fa', folder / 'genes.gff3'], matures


@pytest.fixture
def mirbase(tmp_path):
    return fake_mirbase(tmp_path / 'mirbase')


def generate(tmp_path, files, spec=SPEC, sources=None):
    out = tmp_path / 'fastq'
    truth, samples, mirnas = sg.generate(copy.deepcopy(spec), *files, 'hsa-', ADAPTER, 0, lambda s: out / '{}_R1.fastq.gz'.format(s), sources)
    return truth, samples, mirnas, out


def tables(truth, samples, mirnas):
    return ([dict(zip(sg.TRUTH_COLUMNS, r)) for r in truth], [dict(zip(sg.SAMPLE_COLUMNS, map(str, r))) for r in samples],
            [dict(zip(sg.MIRNA_COLUMNS, map(str, r))) for r in mirnas])


def test_universe_collapses_identical_sequences_and_finds_relatives(mirbase):
    files, matures = mirbase
    u = sg.Universe(*files, 'hsa-')
    assert u.alias['MIMAT9000002'] == 'MIMAT9000001' and u.mirnas['MIMAT9000001']['accessions'] == ['MIMAT9000001', 'MIMAT9000002']
    assert u.near['MIMAT9000003'] == {'MIMAT9000004'} and u.mirnas['MIMAT9000007']['loci'] == 2
    assert u.mirnas['MIMAT9000008']['cluster'] == u.mirnas['MIMAT9000009']['cluster'] != u.mirnas['MIMAT9000010']['cluster']
    assert 'MIMAT0000001' not in u.alias                      # another species' mature
    m = u.mirnas['MIMAT9000010']
    assert sg.variant(m, '3p_add_A', 1) is None and sg.variant(m, '3p_templated_1', 1) == matures[10] + 'A'
    assert sg.variant(m, '5p_shift', 1) == matures[10][1:] and sg.variant(m, '5p_shift', -1) == m['upstream'][-1] + matures[10]


def test_isomirs_equal_to_another_mature_are_left_out(mirbase):
    files, matures = mirbase
    u = sg.Universe(*files, 'hsa-')
    reads = sg.Reads(u, ['MIMAT9000006', 'MIMAT9000010'], SPEC, np.random.default_rng(1))
    assert '3p_trim_1' not in reads.reads['MIMAT9000006']    # it would be T5's mature
    assert reads.reads['MIMAT9000006']['canonical'] == matures[6] and '3p_add_A' not in reads.reads['MIMAT9000010']
    assert reads.shares['MIMAT9000006'][sg.READ_CLASSES.index('3p_trim_1')] == 0
    assert math.isclose(float(reads.shares['MIMAT9000006'].sum()), 1)
    # a read another miRNA could give is left out too, also when that miRNA is not in the truth
    assert '3p_trim_2' not in reads.reads['MIMAT9000006']    # T5's 3p_trim_1
    assert '3p_trim_1' not in sg.Reads(u, ['MIMAT9000005'], SPEC, np.random.default_rng(1)).reads['MIMAT9000005']  # T6's 3p_trim_2
    assert all(sg.possible_reads(m, 15) <= reads.forbidden for m in u.mirnas.values())   # nor do errors or random reads give one


def test_an_added_base_that_any_hairpin_has_next_is_templated():
    seq = 'ACGTACGTACGTACGTACGTAC'
    m = {'sequence': seq, 'flanks': [('GGT', 'CTTA'), ('GGC', 'ATTA')], 'upstream': 'GGT', 'downstream': 'CTTA'}
    assert sg.variant(m, '3p_add_A', 1) is None and sg.variant(m, '3p_add_U', 1) == seq + 'T'
    assert sg.variant(m, '3p_templated_1', 1) == seq + 'C' and sg.variant(m, '5p_shift', -1) == 'T' + seq   # the first hairpin
    assert {seq + 'C', seq + 'AT', 'T' + seq, 'C' + seq, seq + 'A', seq[:-2], seq[1:]} <= sg.possible_reads(m, 15)
    # longer tails (#509): untemplated when their first base differs from every hairpin's next base
    assert sg.variant(m, '3p_add_UU', 1) == seq + 'TT' and sg.variant(m, '3p_add_AA', 1) is None and sg.variant(m, '3p_add_AAA', 1) is None
    assert {seq + 'AA', seq + 'TT', seq + 'AAA'} <= sg.possible_reads(m, 15)   # forbidden to decoys and random reads, templated or not
    for unknown in (('GGC', ''), None):      # the mature ends the second hairpin, or is not found in it
        m['flanks'][1] = unknown
        assert sg.variant(m, '3p_add_A', 1) is None and sg.variant(m, '3p_add_U', 1) is None and sg.variant(m, '3p_add_UU', 1) is None


class FamilyUniverse:
    """What choose() reads of a Universe: annotated miRNAs (one locus each) and their near-identical relatives."""

    def __init__(self, relatives, singles):
        self.near = collections.defaultdict(set)
        for a, b in relatives:
            self.near[a].add(b)
            self.near[b].add(a)
        self.mirnas = {r: {'name': r, 'loci': 1} for r in set(self.near) | set(singles)}

    def annotated(self):
        return sorted(self.mirnas)


def test_each_near_identical_pair_is_a_family_of_its_own():
    """Families like miR-548: a chain a-b-c-d, a triangle e-f-g and a pair h-i. Whatever is drawn, a chosen miRNA's only
    chosen relative is its partner, an absent relative belongs to one family, and a pair is never cut."""
    u = FamilyUniverse([('a', 'b'), ('b', 'c'), ('c', 'd'), ('e', 'f'), ('f', 'g'), ('e', 'g'), ('h', 'i')],
                       ['s{}'.format(k) for k in range(20)])
    spec = {'near_identical': {'ratio': 100, 'partner_absent': 0.5}, 'abundance': {'zipf': 1.0}}
    for seed in range(40):
        for n in (12, 3):
            chosen, base, roles, absent = sg.choose(u, dict(spec, mirnas=n), np.random.default_rng(seed))
            assert len(chosen) == len(set(chosen)) <= n and not absent & set(chosen) and set(base) == set(chosen)
            partner = {r: roles.get(r, ('', ''))[0] for r in chosen}
            for r in chosen:
                assert u.near[r] & set(chosen) <= {partner[r]} and (not partner[r] or partner[r] in chosen)
                assert bool(u.near[r]) == (r in roles)        # miRNAs with relatives come only as pairs or alone
            for p in absent:
                assert len({frozenset({r, partner[r]} - {''}) for r in u.near[p] if r in chosen}) == 1


def test_generation_is_deterministic_and_every_read_has_its_truth(tmp_path, mirbase):
    files, _ = mirbase
    first = generate(tmp_path / 'a', files)
    second = generate(tmp_path / 'b', files)
    assert first[:3] == second[:3]
    truth, samples, mirnas, out = first
    expected = collections.defaultdict(collections.Counter)
    for sample, _, _, _, seq, count, *_ in truth:
        expected[sample][seq] += count
    for sample, *_ in samples:
        with gzip.open(out / '{}_R1.fastq.gz'.format(sample), 'rt') as fh:
            lines = fh.read().splitlines()
        inserts = collections.Counter(line[:-len(ADAPTER)] for line in lines[1::4])
        assert all(line.endswith(ADAPTER) for line in lines[1::4]) and inserts == expected[sample]
        assert all(len(q) == len(s) for s, q in zip(lines[1::4], lines[3::4]))
    kinds = collections.Counter(s[1] for s in samples)
    assert kinds == {'mixed': 6, 'probe': 11, 'control': 1}   # a probe per isomiR class (#509: three tail classes more) and errors


def test_near_identical_pairs_and_counts_follow_the_design(mirbase):
    """The count model alone (no reads written): pairs at 100:1, and with almost no dispersion and no nuisance each
    miRNA's log2 case/control ratio is its true fold change plus the composition shift common to all miRNAs."""
    files, _ = mirbase
    spec = copy.deepcopy(SPEC)
    spec['reads'] = {'mean': 2000000, 'cv': 0.0}
    spec['dispersion'] = {'asymptotic': 0.0001, 'extra': 0.0}
    spec['structure']['nuisance'] = {'sd': 0.0, 'group_correlation': 0.0}
    rng = np.random.default_rng(spec['seed'])
    u = sg.Universe(*files, 'hsa-')
    chosen, base, roles, absent = sg.choose(u, spec, rng)
    assert {roles['MIMAT9000003'][1], roles['MIMAT9000004'][1]} == {'high', 'low'} and not absent & set(chosen)
    pair = sorted([base['MIMAT9000003'], base['MIMAT9000004']])
    assert math.isclose(pair[1] / pair[0], 100, rel_tol=1e-9)
    scores, loadings = sg.structure(chosen, base, u, spec, spec['groups'], rng)
    assert [s[0] for s in scores] == ['control'] * 3 + ['case'] * 3 and sum(1 for f, _ in loadings.values() if f) == 4
    table, library, phi, per_base = sg.counts(chosen, base, loadings, scores, spec, rng)
    case, control = [j for j, s in enumerate(scores) if s[0] == 'case'], [j for j, s in enumerate(scores) if s[0] == 'control']
    observed = {r: math.log2(sum(table[(j, r)] for j in case) / sum(table[(j, r)] for j in control))
                for r in chosen if base[r] > 2000}
    shift = float(np.median([v for r, v in observed.items() if not loadings[r][0]]))
    assert len(observed) > 4 and all(abs(v - shift - loadings[r][0]) < 0.1 for r, v in observed.items())
    # #577 review: per_base is what an unchanged miRNA gets per unit of base, so an extra one drawn with it shifts as they do
    assert abs(math.log2(sum(per_base[j] for j in case) / sum(per_base[j] for j in control)) - shift) < 0.05
    unchanged = [r for r in chosen if base[r] > 2000 and not loadings[r][0] and not loadings[r][1]]
    assert len(unchanged) > 2
    for r in unchanged:
        assert all(abs(table[(j, r)] / (base[r] * per_base[j]) - 1) < 0.1 for j in range(len(scores)))


def test_probe_samples_hold_a_carrier_and_one_read_class(tmp_path, mirbase):
    files, _ = mirbase
    truth, samples, mirnas, _ = generate(tmp_path, files)
    classes = collections.defaultdict(set)
    errors = collections.defaultdict(list)
    for sample, cls, _, _, _, _, n_errors, *_ in truth:
        classes[sample].add(cls)
        errors[sample].append(n_errors)
    assert classes['P_control'] == {'carrier'}
    for cls in sg.ISOMIR_CLASSES:
        assert classes['P_{}_1'.format(cls)] == {'carrier', cls}
    assert classes['P_errors_1'] == {'carrier', 'canonical'}
    rows = [t for t in truth if t[0] == 'P_errors_1' and t[1] == 'canonical']
    assert rows and all(t[6] >= 1 for t in rows)
    carriers = {r[0] for r in mirnas if 'carrier' in r[13]}
    truth_ids = {r[0] for r in mirnas if r[4] > 0}
    assert len(carriers) == 3 and not carriers & truth_ids


def test_substituted_bases_get_low_qualities(mirbase):
    files, _ = mirbase
    u = sg.Universe(*files, 'hsa-')
    reads = sg.Reads(u, ['MIMAT9000011'], SPEC, np.random.default_rng(5))
    for _ in range(50):
        q = reads.quality(30, [0, 7])
        assert len(q) == 30 and {q[0], q[7]} <= {chr(33 + v) for v in (12, 2, 23)}
        assert set(q) <= {chr(33 + v) for v in (37, 23, 12, 2)}
    # the first cycle's raised error rate is on the insert's first base, or with UMIs on the UMI
    plain, umi = (sg.Reads(u, ['MIMAT9000011'], SPEC, np.random.default_rng(5), umi=k).error_rates(20) for k in (0, 4))
    assert plain[0] == 0.02 and set(plain[1:]) == {0.001} and set(umi) == {0.001}


def test_the_design_needs_two_groups(mirbase):
    files, _ = mirbase
    u = sg.Universe(*files, 'hsa-')
    for groups in ({'a': 2, 'b': 2, 'c': 2}, {'a': 4}, {'a': 1, 'b': 4}):
        with pytest.raises(ValueError):
            sg.structure(['MIMAT9000011'], {'MIMAT9000011': 1.0}, u, SPEC, groups, np.random.default_rng(1))




def test_metrics_on_perfect_spilling_and_isomir_dropping_methods(tmp_path, mirbase):
    files, _ = mirbase
    truth, samples, mirnas, _ = generate(tmp_path, files)
    T, S, M = tables(truth, samples, mirnas)
    roles = {m['mature_id']: (m['near_role'], m['near_identical'].split(',')) for m in M}
    perfect, canonical, spill = (collections.defaultdict(float) for _ in range(3))
    for r in T:
        if r['mature_id']:
            perfect[(r['sample'], r['mature_id'])] += r['count']
            if r['class'] in ('canonical', 'carrier') and not r['errors']:
                canonical[(r['sample'], r['mature_id'])] += r['count']
    for (s, i), c in perfect.items():
        role, partners = roles.get(i, ('', []))
        moved = 0.2 * c if role == 'high' else 0
        spill[(s, i)] += c - moved
        if moved:
            spill[(s, partners[0])] += moved
    common = [(m, s, '', i, c) for m, table in (('perfect', perfect), ('spill', spill), ('canonical', canonical)) for (s, i), c in table.items()]
    common.append(('perfect', 'M1', 'unknown-name', '', 3.0))
    ev = gm.Evaluation(common, T, S, M, ['perfect', 'spill', 'canonical'])
    p = ev.mixed_metrics('perfect', ev.units, ev.pairs, ev.dev_units)
    assert p['recovered'] == 1 and p['precision'] == 1 and p['exact'] == 1 and p['near_spill'] == 0 and p['misassigned'] == 0
    assert 0 < ev.unplaced_share('perfect') < 0.01
    s = ev.mixed_metrics('spill', ev.units, ev.pairs, ev.dev_units)
    assert 0.1 < s['near_spill'] < 0.3 and s['precision'] < 1
    c = ev.mixed_metrics('canonical', ev.units, ev.pairs, ev.dev_units)
    assert c['recovered'] < 0.9 and c['precision'] == 1
    probes = ev.probes('canonical')
    assert all(v[0] == 0 for k, v in probes.items() if k != 'errors') and probes['errors'][0] == 0
    assert all(v[0] == pytest.approx(1) for v in ev.probes('perfect').values())
    r2_group, r2_nuisance, coexpression = ev.structure('truth')
    assert 0 <= r2_group <= 1 and 0 <= r2_nuisance <= 1
    # a method with the same count in every sample for all but one abundant miRNA has no co-expression to compare
    top = max(ev.units, key=lambda i: ev.t[ev.index[i]].sum())
    flat = [('flat', s, '', i, perfect[(s, i)] if i == top else 100.0) for i in ev.units for s in ev.mixed]
    assert math.isnan(gm.Evaluation(flat, T, S, M, ['flat']).structure('flat')[2])




def test_loader_and_fill_for_genome_mode(tmp_path):
    base = {'name': 'syn_genome', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
            'adapter': ADAPTER, 'methods': ['tinyrna'], 'data': 'benchmark/smallrna/syn_genome', 'synthetic': dict(SPEC),
            'mirbase': {'release': '23.1', 'url': 'https://example.org/mature.fa', 'sha256': 'a' * 64}}
    path = tmp_path / 'ds.yaml'
    path.write_text(yaml.safe_dump(base))
    with pytest.raises(SystemExit):                            # no hairpin and gff
        benchmark.load_dataset(path)
    base['mirbase'].update(hairpin={'url': 'https://example.org/hairpin.fa', 'sha256': 'b' * 64},
                           gff={'url': 'https://example.org/hsa.gff3', 'sha256': 'c' * 64})
    path.write_text(yaml.safe_dump(base))
    spec = benchmark.load_dataset(path)
    assert [p.name for _, _, _, p in fill.targets(spec, tmp_path)] == ['mature.fa', 'hairpin.fa', 'genes.gff3']
    downloads = []

    def fetch(url, algorithm, digest, path, log):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('x')
        downloads.append(url)
    assert fill.fill(spec, tmp_path, log=lambda *_: None, fetch=fetch) == 3 and len(downloads) == 3
    assert fill.fill(spec, tmp_path, log=lambda *_: None, fetch=fetch) == 0      # a second fill skips every file


def genome_project(tmp_path, declared=None, methods=('tinyrna',), with_decoys=False, extra=(), lookalikes=None, edited=None, usage=None):
    """A prepared genome-wide synthetic project whose method tinyrna counts every read on its miRNA; with `declared`, the
    dataset's `de:`; `methods`, the dataset's methods, whose outputs other than tinyrna's the caller writes; with_decoys,
    DECOYS on fake sources filled in place (#412 PR 2); `lookalikes`, the declaration's (#550), with the sources' planted
    look-alike; `edited`, the declaration's `synthetic.edited` (#550), its site table the first A in each fake mature's seed;
    `usage`, the declaration's `synthetic.usage` (#567). (project, the benchmark.py command)."""
    ext = tmp_path / 'ext'
    files, matures = fake_mirbase(ext / 'benchmark/smallrna/syn_genome/mirbase/23.1')
    spec = {'name': 'syn_genome', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
            'adapter': ADAPTER, 'umi': 0, 'methods': list(methods), 'data': 'benchmark/smallrna/syn_genome',
            'synthetic': {k: v for k, v in copy.deepcopy(SPEC).items() if k != 'min_length'},   # prepare sets it (#500)
            'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a' * 64, 'hairpin': {'url': 'u', 'sha256': 'b' * 64},
                        'gff': {'url': 'u', 'sha256': 'c' * 64}}}
    if declared is not None:
        spec['de'] = declared
    if usage:
        spec['synthetic']['usage'] = copy.deepcopy(usage)
    if with_decoys:
        spec['synthetic']['decoys'] = copy.deepcopy(DECOYS)
        if lookalikes:
            spec['synthetic']['lookalikes'] = copy.deepcopy(lookalikes)
        for key, path in fake_decoy_sources(ext / 'benchmark/smallrna/syn_genome/decoys', matures, lookalikes=bool(lookalikes)).items():
            path.rename(fill.decoy_path(spec, ext, key, spec['synthetic']['decoys']['sources'][key].get('url')))
    dataset = tmp_path / 'ds.yaml'
    if edited:
        spec['synthetic']['edited'] = dict(edited)
        site_table(tmp_path / edited['sites'], [('MIMAT9{:06d}'.format(i), 'hsa-miR-T{}-5p'.format(i), seq.index('A', 1) + 1, seq.replace('U', 'T'))
                                               for i, seq in sorted(matures.items()) if 'A' in seq[1:8]])
    dataset.write_text(yaml.safe_dump(spec, sort_keys=False))  # the groups in their order: control, then case
    project = tmp_path / 'project'
    cmd = [sys.executable, str(BENCH / 'benchmark.py')]
    result = subprocess.run(cmd + ['prepare', '--dataset', str(dataset), '--project', str(project), '--ext-dir', str(ext), *extra],
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert '6 mixed samples' in result.stdout and ('12 probe samples' in result.stdout or with_decoys or extra or edited)
    config = yaml.safe_load((project / 'config.yaml').read_text())
    assert config['db'] == {'mirbase': {'release': '23.1'}}  # the standard references, on the declaration's release
    # drawn at the kit's filter minimum, recorded with the draw (#500)
    kit = yaml.safe_load((BENCH.parents[1] / 'libprep.config').read_text())[spec['libprepkit'] + ' SE']
    minimum = kit['filter']['trim']['cutadapt']['minimum_length']
    assert yaml.safe_load((project / 'benchmark/dataset.yaml').read_text())['synthetic']['min_length'] == minimum
    assert min(len(row['sequence']) for row in benchmark.read_tsv(project / 'benchmark/truth.tsv')) >= minimum
    assert len(config['samples']) == 18 or with_decoys or extra or edited  # mixed + probe + control
    bench = project / 'benchmark'
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    counts = collections.defaultdict(float)
    for row in truth:
        if row['mature_id']:
            counts[(row['mature_id'], row['sample'])] += float(row['count'])
    samples = list(config['samples'])
    ids = sorted({i for i, _ in counts})
    table = ['Feature ID\tClassifier\tFeature Name\t' + '\t'.join(samples)]
    table += ['{}\tmiRNA\tname-{}\t'.format(i, i) + '\t'.join('{:g}'.format(counts.get((i, s), 0)) for s in samples) for i in ids]
    quant = project / 'data/tmp/smallrna/benchmark/tinyrna'
    quant.mkdir(parents=True)
    (quant / 'tinyrna_counts.tsv').write_text('\n'.join(table) + '\n')
    # the record quant_reference writes (#407): the miRBase release, bound to this count table
    (quant / 'reference.tsv').write_text('field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t23.1\tx\n'
                                         'table_sha256\t{}\tx\n'.format(adapters.table_sha256('tinyrna', quant.parent)))
    from test_benchmark import write_cutadapt_reports
    for k, sample in enumerate(samples):  # the cutadapt reports: the `fixed` normalisation arm's library sizes (#453)
        write_cutadapt_reports(project / 'data/tmp/smallrna/filter/cutadapt_stages', sample, 1000 + 10 * k)
    return project, cmd


def test_prepare_and_evaluate_in_genome_mode(tmp_path):
    project, cmd = genome_project(tmp_path)
    bench = project / 'benchmark'
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '20'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    report = (bench / 'report.md').read_text()
    assert '| recovered | 1.0 | 1.0 |' in report and '| precision | 1.0 | 1.0 |' in report and '| near_spill | 0.0 | 0.0 |' in report
    assert '## Recovery by stratum' in report and '## Probe samples' in report and '| 3p_add_A |' in report
    assert (bench / 'metrics_ci.tsv').is_file() and (bench / 'per_mirna.tsv').read_text().startswith('mature_name\tmature_id\ttruth\ttinyrna\n')
    out = tmp_path / 'summary.md'
    result = subprocess.run(cmd + ['summary', '--projects', str(project), '--output', str(out)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    row, corner = [line for line in out.read_text().splitlines() if line.startswith('| [project]')][:2]   # the project, its compact table
    assert '| 6 mixed, 12 probe |' in row and '| tiny-count |' in corner

    # MirGeneDB strata (#493): rows of the recovery table; an accession MirGeneDB does not list is miRBase-only
    gff = tmp_path / 'MirGeneDB.gff3'
    gff.write_text('chr1\t.\tmiRNA\t1\t22\t.\t+\t.\tID=Hsa-Mir-X_5p;Alias=MIMAT9999999\n')
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0', '--mirgenedb', str(gff)],
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    report = (bench / 'report.md').read_text()
    assert '| mirbase_only |' in report and 'the truth miRNAs by MirGeneDB stratum (#493)' in report and '1 accessions listed' in report

def test_isomirs_in_genome_mode(tmp_path):
    """#454: nf-core/smrnaseq as a perfect isomiR route, every true read on its miRNA as its own sequence, labelled canonical
    when it is a canonical read without a substitution."""
    project, cmd = genome_project(tmp_path, methods=('tinyrna', 'smrnaseq'))
    bench = project / 'benchmark'
    samples = list(yaml.safe_load((project / 'config.yaml').read_text())['samples'])
    reads = collections.defaultdict(lambda: collections.defaultdict(float))
    for row in benchmark.read_tsv(bench / 'truth.tsv'):
        if row['mature_id']:
            label = 'NA' if row['class'] == 'canonical' and row['errors'] == '0' else 'iso_3p:-1'
            reads[(row['mature_name'], row['sequence'], label)][row['sample']] += float(row['count'])
    mirtop = ['\t'.join(list(adapters.MIRTOP_ANNOTATION) + samples)]
    mirtop += ['\t'.join(['iso-{}'.format(i), seq, name, label] + ['0'] * 8 + ['{:g}'.format(c.get(s, 0)) for s in samples])
               for i, ((name, seq, label), c) in enumerate(sorted(reads.items()))]
    mirnas = collections.defaultdict(lambda: collections.defaultdict(float))
    for (name, _, _), c in reads.items():
        for s, v in c.items():
            mirnas[name][s] += v
    smrnaseq = project / 'data/tmp/smallrna/benchmark/smrnaseq'
    smrnaseq.mkdir(parents=True)
    (smrnaseq / 'joined_samples_mirtop.tsv').write_text('\n'.join(mirtop) + '\n')
    (smrnaseq / 'mirna.tsv').write_text('miRNA\t' + '\t'.join(samples) + '\n' + ''.join(
        name + '\t' + '\t'.join('{:g}'.format(c.get(s, 0)) for s in samples) + '\n' for name, c in sorted(mirnas.items())))
    (smrnaseq / 'reference.tsv').write_text('field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t23.1\tx\n'
                                            'table_sha256\t{}\tx\n'.format(adapters.table_sha256('smrnaseq', smrnaseq.parent)))
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '20'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    report = (bench / 'report.md').read_text()
    metrics = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert metrics['metric'] == ['truth', 'tinyrna', 'smrnaseq'] and metrics['isomir_recovered'] == ['', '', '1.0']
    assert metrics['isomir_misassigned'] == metrics['isomir_as_canonical'] == metrics['canonical_as_isomir'] == ['', '', '0.0']
    assert metrics['isomir_recovered_substituted'] == ['', '', '1.0'] and (bench / 'isomirs.tsv').is_file()
    assert '## isomiRs' in report and 'Without isomiR output (features only): tinyrna.' in report
    ci = {(r[0], r[1]): r[2:] for r in (line.split('\t') for line in (bench / 'metrics_ci.tsv').read_text().splitlines())}
    assert [float(v) for v in ci[('isomir_recovered', 'smrnaseq')]] == [1.0] * 3 and ('isomir_recovered', 'tinyrna') not in ci  # #459


def test_differential_expression_uses_the_pools_tests_in_genome_mode(tmp_path):
    """#447: the mixed samples go through de.smk as the ratiometric pools do, case against control, also with the true
    nuisance scores as a numeric covariate; `evaluate --de` scores the calls against the designed changes and the truth's fits."""
    import de
    path = tmp_path / 'bad.yaml'
    path.write_text(yaml.safe_dump({'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER,
                                    'methods': ['tinyrna'], 'data': 'd', 'synthetic': copy.deepcopy(SPEC), 'de': {'covariates': ['nuisance']},
                                    'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a' * 64, 'hairpin': {'url': 'u', 'sha256': 'b' * 64},
                                                'gff': {'url': 'u', 'sha256': 'c' * 64}}}))
    with pytest.raises(SystemExit, match=re.escape('`de` takes no options for this dataset')):
        benchmark.load_dataset(path)
    project, cmd = genome_project(tmp_path, {})
    units = benchmark.de_units(benchmark.load_dataset(project / 'benchmark/dataset.yaml'), benchmark.read_tsv(project / 'benchmark/samples.tsv'))
    assert benchmark.de_contrast({'kind': 'synthetic', 'synthetic': {'mode': 'genome'}}, units) == ('case', 'control')  # the group scored +0.5
    assert benchmark.de_contrast({'kind': 'synthetic', 'synthetic': {'mode': 'genome'}}, units[::-1]) == ('case', 'control')  # in any order
    bench = project / 'benchmark'
    evaluate = lambda *args: subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '20', *args],
                                            capture_output=True, text=True, timeout=120)
    result = evaluate('--de')
    assert result.returncode != 0 and 'no results.tsv or record.tsv' in result.stderr and not (bench / 'report.md').exists()
    result = evaluate()
    assert result.returncode == 0, result.stderr
    samples = {row['sample']: row for row in benchmark.read_tsv(bench / 'samples.tsv') if row['kind'] == 'mixed'}
    mirnas = {row['mature_id']: row for row in benchmark.read_tsv(bench / 'mirnas.tsv')}
    assert (bench / 'de/levels.tsv').read_text() == 'column\tlevel\nadjusted\tnuisance\narm\tworkflow\narm\tfixed\narm\ttmm\narm\trle\n'  # #453, #527: the arms beside the preset
    assert (bench / 'de/arm/tmm/input/model.tsv').read_text() == de.model_text('case', 'control', (), 0, 'tmm', de.PRESET_MIN_COUNT)
    # the `fixed` arm filters on the workflow's library sizes, so every arm tests the same features (#531 review)
    assert (bench / 'de/arm/fixed/input' / de.FILTER_SIZES).read_text() == (bench / 'de/input/library_sizes.tsv').read_text()
    assert (bench / 'de/arm/fixed/input/library_sizes.tsv').read_text() != (bench / 'de/input/library_sizes.tsv').read_text()
    assert not any((bench / 'de' / f / 'input' / de.FILTER_SIZES).exists() for f in ('', 'arm/tmm', 'arm/workflow', 'adjusted/nuisance'))
    assert (bench / 'de/input/model.tsv').read_text() == de.model_text('case', 'control', (), 0, de.PRESET, de.PRESET_MIN_COUNT)
    assert (bench / 'de/adjusted/nuisance/input/model.tsv').read_text() == de.model_text('case', 'control', ['nuisance'], 0, de.PRESET, de.PRESET_MIN_COUNT)
    design = (bench / 'de/input/design.tsv').read_text().splitlines()
    assert design[0] == 'sample\tgroup' and design[1:] == ['{}\t{}'.format(s, row['group']) for s, row in samples.items()]  # no probe sample
    adjusted = (bench / 'de/adjusted/nuisance/input/design.tsv').read_text().splitlines()
    assert adjusted[0] == 'sample\tgroup\tnuisance' and adjusted[1] == '{}\t{}\t{}'.format(*[(s, r['group'], r['factor_nuisance'])
                                                                                       for s, r in samples.items()][0])
    counts = [line.split('\t') for line in (bench / 'de/input/counts.tsv').read_text().splitlines()]
    assert counts[0] == ['row', 'feature'] + list(samples)
    by_row = {row: {line[1]: line[2:] for line in counts[1:] if line[0] == row} for row in ('truth', 'tinyrna')}
    sizes = [line.split('\t') for line in (bench / 'de/input/library_sizes.tsv').read_text().splitlines()]
    truth_reads, in_mixed = collections.Counter(), set()
    for row in benchmark.read_tsv(bench / 'truth.tsv'):
        if row['mature_id']:
            truth_reads[row['sample']] += float(row['count'])
            if row['sample'] in samples:
                in_mixed.add(row['mature_id'])
    assert by_row['truth'] == by_row['tinyrna'] and set(by_row['truth']) == in_mixed  # every miRNA of the mixed samples, tested or not
    assert [float(v) for v in sizes[1][1:]] == [float(v) for v in sizes[2][1:]] == [truth_reads[s] for s in samples]  # every miRNA read
    assert 'edger_called' not in (bench / 'metrics.tsv').read_text()  # without --de, nothing of de.R's is scored
    plain_ci = (bench / 'metrics_ci.tsv').read_text().splitlines()

    def outputs(folder, formula):
        """de.smk's outputs for a set: every row calls the miRNAs designed to change, at their designed fold change."""
        base = bench / 'de' / folder
        texts = {name: (base / 'input' / name).read_text() for name in de.INPUTS + (de.FILTER_SIZES,) if (base / 'input' / name).is_file()}
        features = list(by_row['truth'])
        fit = lambda i: (float(mirnas[i]['log2fc']), 0.001, 0.01) if mirnas.get(i, {}).get('de') == '1' else (0.05, 0.5, 0.9)
        table = '\n'.join(['\t'.join(de.RESULT_HEADER)] + ['\t'.join([row, test, i] + [str(v) for v in fit(i)])
                                                         for row in ('truth', 'tinyrna') for test in de.TESTS for i in features]) + '\n'
        (base / 'results.tsv').write_text(table)
        record = {'md5_' + Path(name).stem: de.md5(text) for name, text in texts.items()}
        record.update(md5_script=de.md5(de.SCRIPT.read_bytes()), md5_results=de.md5(table), R='R version 4.5.3', edgeR='4.10.7',
                      limma='3.68.5', formula=formula, min_mean='10', edger='exact test', edger_glm='GLM test', voom='voom')
        fields = dict(line.split('\t', 1) for line in texts['model.tsv'].splitlines()[1:])   # as de.R records the model's settings
        record.update(normalisation='{} factors (calcNormFactors) on the library sizes'.format(de.NORMALISATIONS[fields['normalisation']])
                      if 'normalisation' in fields else 'none: the library sizes as given',
                      filter='filterByExpr(design = model, min.count = {}) on the library sizes'.format(fields['min_count']) if 'filter' in fields else 'none')
        (base / 'record.tsv').write_text('field\tvalue\n' + ''.join('{}\t{}\n'.format(k, v) for k, v in record.items()))

    outputs('', '~group')
    result = evaluate('--de')
    assert result.returncode != 0 and 'no adjusted/nuisance/results.tsv or adjusted/nuisance/record.tsv' in result.stderr
    outputs('adjusted/nuisance', '~nuisance + group')
    result = evaluate('--de')
    assert result.returncode != 0 and 'no arm/workflow/results.tsv or arm/workflow/record.tsv' in result.stderr
    for arm in de.PRESET_ARMS:
        outputs('arm/' + arm, '~group')
    result = evaluate('--de')
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['metric'] == ['truth', 'tinyrna']
    for test in de.TESTS:
        assert table[test + '_called'] == table[test + '_called.adjusted'] == ['1.0', '1.0']  # every designed 4-fold change, in its direction
        assert table[test + '_false_calls'] == table[test + '_fdr'] == ['0.0', '0.0'] and table[test + '_offset'] == ['0.05', '0.05']
        assert table[test + '_discordant_vs_truth'] == table[test + '_fc_error_vs_truth.adjusted'] == ['', '0.0']  # nothing for the truth
    assert 'de_sensitivity' not in table and table['recovered'] == ['1.0', '1.0']  # the built-in check retired (#527); the count metrics stay
    ci = (bench / 'metrics_ci.tsv').read_text().splitlines()
    assert [line for line in ci if not line.startswith(('edger_', 'voom_'))] == plain_ci  # the existing intervals are unchanged
    assert any(line.startswith('voom_called.adjusted\ttinyrna\t1.0\t') for line in ci)
    report = (bench / 'report.md').read_text() + (bench / 'de.md').read_text()   # the DE sections are in de.md (#527)
    main = report.split('## Differential expression')[0]
    assert '| edger_called | 1.0 | 1.0 |' in main and '.adjusted |' not in main  # the adjusted set has its own table
    assert 'The case samples against the control samples over' in report and '| 4× |' in report and '| 1× |' in report
    assert '### Adjusted for the nuisance factor' in report and '| adjusted | called | 1.0 | 1.0 |' in report
    assert 'adjusted: 3 case and 3 control samples, design `~nuisance + group`, TMMwsp factors (edgeR 4.10.7, limma 3.68.5); `de/adjusted/nuisance/results.tsv`' in report
    assert 'share of its miRNAs with reads that have a fractional count: tinyrna 0.0.' in report
    uncertainty_section = (bench / 'report.md').read_text().split('## Uncertainty')[1]
    assert '.adjusted' not in uncertainty_section and '.fixed' not in uncertainty_section
    assert '### Normalisation arms' in report and '| tmm | called | 1.0 | 1.0 |' in report and table['edger_offset.fixed'] == ['0.05', '0.05']
    out = tmp_path / 'summary.md'
    result = subprocess.run(cmd + ['summary', '--projects', str(project), '--output', str(out)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert '| voom_called: designed changes called (limma-voom) |' in out.read_text()   # the preset's test in the summary (#527)


# Decoys from other RNA classes (#412 PR 2)

DECOYS = {'sources': {key: {'genome': 'genome.fa', 'sha256': 'unused'} if key in decoys.DERIVED else
                     {'url': 'unused' + ('.gz' if key.startswith('ensembl') else ''), 'sha256': 'unused'} for key in decoys.SOURCES},
          'load': {unit: 0.1 for unit in decoys.UNITS}, 'fragments': 40, 'nuisance': 0.5, 'probe': {'reads': 200}}


def substituted(seq, *positions):
    """seq with a fixed other base at each position."""
    out = list(seq)
    for i in positions:
        out[i] = 'A' if seq[i] != 'A' else 'C'
    return ''.join(out)


def fake_decoy_sources(folder, matures, seed=5, lookalikes=False):
    """{source: path} of small decoy sources: RefSeq rRNAs whose 28S holds miR-T20 and miR-T22, GtRNAdb tRNAs (one
    holding miR-T21), Ensembl ncRNA (Y RNA, snoRNA, snRNA, mitochondrial tRNA and rRNA, a 5S gene, a lncRNA that no
    unit takes) and cDNA (protein-coding and a nonsense-mediated decay transcript), and two piRNA clusters. With
    `lookalikes` (#550), a snoRNA holding miR-T23 with one substitution and miR-T24 with two."""
    rng = random.Random(seed)
    rand = lambda k, alphabet='ACGT': ''.join(rng.choice(alphabet) for _ in range(k))
    folder.mkdir(parents=True, exist_ok=True)
    s18, s58, s28, s5 = rand(300), rand(60), rand(100) + matures[20] + rand(100) + matures[22] + rand(100), rand(120)
    refseq = {'NR_003286.4 18S': s18, 'NR_003287.4 28S': s28, 'NR_003285.3 5.8S': s58, 'NR_023363.1 5S': s5,
              'NR_046235.3 45S': rand(50) + s18 + rand(40) + s58 + rand(40) + s28 + rand(30)}
    trnas = {'Homo_sapiens_tRNA-Gly-GCC-1-1 (tRNAscan-SE ID: chr1.trna1) Gly (GCC) 72 bp chr1:101-172 (+)': rand(33) + 'GCC' + rand(36),
             'Homo_sapiens_tRNA-Ala-AGC-1-1 (tRNAscan-SE ID: chr6.trna2) Ala (AGC) 72 bp chr1:301-372 (-)': rand(33) + 'AGC' + rand(4) + matures[21] + rand(10),
             'Homo_sapiens_tRNA-Undet-NNN-1-1 (tRNAscan-SE ID: chr2.trna3) Undet (NNN) 72 bp chr1:401-472 (+)': rand(72)}
    ncrna = {'ENST1.1 ncrna gene_biotype:misc_RNA transcript_biotype:misc_RNA gene_symbol:RNY1': rand(110),
             'ENST2.1 ncrna gene_biotype:snoRNA transcript_biotype:snoRNA gene_symbol:SNORD3A': rand(200),
             'ENST3.1 ncrna gene_biotype:snRNA transcript_biotype:snRNA gene_symbol:RNU1-1': rand(160),
             'ENST4.1 ncrna gene_biotype:Mt_tRNA transcript_biotype:Mt_tRNA gene_symbol:MT-TA': rand(69),
             'ENST5.1 ncrna gene_biotype:Mt_rRNA transcript_biotype:Mt_rRNA gene_symbol:MT-RNR1': rand(300),
             'ENST6.1 ncrna gene_biotype:rRNA transcript_biotype:rRNA gene_symbol:RNA5S1': rand(120),
             'ENST7.1 ncrna gene_biotype:lncRNA transcript_biotype:lncRNA gene_symbol:LINC1': rand(400),
             'ENST11.1 ncrna gene_biotype:snRNA transcript_biotype:snRNA gene_symbol:RNU6-346P': 'GATTACAGGC' * 12}   # a pseudogene (#509)
    if lookalikes:
        ncrna['ENST12.1 ncrna gene_biotype:snoRNA transcript_biotype:snoRNA gene_symbol:SNORD99'] = \
            'GATTACAGGC' * 3 + substituted(matures[23], 10) + 'GATTACAGGC' * 3 + substituted(matures[24], 5, 15) + 'GATTACAGGC' * 3
    cdna = {'ENST8.1 cdna transcript_biotype:protein_coding gene_symbol:GENEA': rand(500),
            'ENST9.1 cdna transcript_biotype:protein_coding gene_symbol:GENEB': rand(500),
            'ENST10.1 cdna transcript_biotype:nonsense_mediated_decay gene_symbol:GENEC': rand(500)}
    pirna = {'Hsap_0001 1:100..1100': rand(1000, 'ACGTTT'), 'Hsap_0002 2:100..1100': rand(1000, 'ACGTTT')}
    fa = lambda records, rna=False: ''.join('>{}\n{}\n'.format(h, q.replace('T', 'U') if rna else q) for h, q in records.items())
    paths = {key: folder / '{}.fa'.format(key) for key in decoys.SOURCES}
    paths['refseq_rrna'].write_text(fa(refseq))
    paths['gtrnadb'].write_text(fa(trnas, rna=True))
    paths['pirnaclusterdb'].write_text(fa(pirna))
    genome = fake_genome(folder)   # the trailers (tRF-1, #509), cut as fill does
    paths['trna_trailers'].write_text(decoys.trailers(paths['gtrnadb'], genome))
    for key, records in (('ensembl_ncrna', ncrna), ('ensembl_cdna', cdna)):
        paths[key] = folder / '{}.fa.gz'.format(key)
        with gzip.open(paths[key], 'wt') as fh:
            fh.write(fa(records))
    return paths


GLY_TRAILER = 'GACCGAGCAGGCACGCGACGTTTTT'      # after the Gly gene (+, ends at 172): 20 nt and its terminator's T run
ALA_TRAILER = 'CCAGGACGACGCAGCGAGACATTTT'      # after the Ala gene (-, starts at 301), in the gene's direction


def fake_genome(folder):
    """An indexed one-chromosome genome (Ensembl's name `1`) holding the fake GtRNAdb genes' trailers; no T in the filler,
    so the only terminators are the designed ones. The Undet gene's trailer has none."""
    rng = random.Random(3)
    seq = [rng.choice('ACG') for _ in range(600)]
    seq[172:172 + len(GLY_TRAILER)] = GLY_TRAILER
    ala = ALA_TRAILER[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    seq[300 - len(ala):300] = ala
    text = ''.join(seq)
    genome = folder / 'genome.fa'
    genome.write_text('>1 chromosome\n' + '\n'.join(text[i:i + 60] for i in range(0, len(text), 60)) + '\n')
    (folder / 'genome.fa.fai').write_text('1\t{}\t{}\t60\t61\n'.format(len(text), len('>1 chromosome\n')))
    return genome


def test_trailers_are_cut_from_the_genome_after_each_trna_gene(tmp_path, mirbase):
    """#509: tRF-1 decoys, each GtRNAdb gene's 3' trailer from the genome (strand-aware) through its terminator's T run;
    the derived source is filled by its checksum, and its fragments start at the gene's end."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures)
    assert dict(decoys.fasta(sources['trna_trailers'])) == {'tRNA-Gly-GCC-1-1_trailer chr1:101-172(+)': GLY_TRAILER,
                                                            'tRNA-Ala-AGC-1-1_trailer chr1:301-372(-)': ALA_TRAILER}
    d = decoys_of(tmp_path / 'd', mirbase)
    for fragment, origin in d.catalogue['tRNA-trailer'][0]:
        assert origin.endswith(':tRF-1') and (GLY_TRAILER.startswith(fragment) or ALA_TRAILER.startswith(fragment))
    import classes
    assert classes.DECOY_CLASSES['tRNA-trailer'] == ('tRNA',)
    # fill cuts it from the genome by its declared checksum, and refuses another
    text = sources['trna_trailers'].read_text()
    ext = tmp_path / 'ext'
    spec = {'data': 'd', 'synthetic': {'decoys': {'sources': {'gtrnadb': {'url': 'https://x/gtrnadb.fa', 'sha256': 's'},
                                                              'trna_trailers': {'genome': 'g/genome.fa', 'sha256': hashlib.sha256(text.encode()).hexdigest()}}}}}
    (ext / 'd/decoys').mkdir(parents=True)
    (ext / 'g').mkdir()
    for name in ('genome.fa', 'genome.fa.fai'):
        (ext / 'g' / name).write_text((tmp_path / 'decoys' / name).read_text())
    (ext / 'd/decoys/gtrnadb.fa').write_text(sources['gtrnadb'].read_text())
    assert fill.derive(spec, ext, log=lambda *a: None) == 1 and (ext / 'd/decoys/trna_trailers.fa').read_text() == text
    assert (ext / 'd/decoys/trna_trailers.fa').stat().st_mode & 0o777 == 0o666 & ~fill.UMASK   # readable as the store's downloads
    assert fill.derive(spec, ext, log=lambda *a: None) == 0   # in place
    (ext / 'd/decoys/trna_trailers.fa').unlink()
    spec['synthetic']['decoys']['sources']['trna_trailers']['sha256'] = '0' * 64
    with pytest.raises(ValueError, match='not the declared'):
        fill.derive(spec, ext, log=lambda *a: None)
    assert not (ext / 'd/decoys/trna_trailers.fa').exists()


def decoy_spec(**changes):
    spec = copy.deepcopy(SPEC)
    spec['decoys'] = dict(copy.deepcopy(DECOYS), **changes)
    return spec


def fastq_records(folder, sample):
    with gzip.open(folder / '{}_R1.fastq.gz'.format(sample), 'rt') as fh:
        lines = fh.read().splitlines()
    return [tuple(lines[i:i + 4]) for i in range(0, len(lines), 4)]


def test_decoys_leave_the_mirna_reads_as_they_were(tmp_path, mirbase):
    """Decoys draw from a stream of their own after the miRNA reads: every sample without decoys has the same truth and
    FASTQ records, which a sample with decoys starts with; the decoy reads follow, each with its class and source."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures)
    truth0, samples0, _, out0 = generate(tmp_path / 'without', files)
    out1 = tmp_path / 'with/fastq'
    truth1, samples1, mirnas1 = sg.generate(decoy_spec(), *files, 'hsa-', ADAPTER, 0, lambda s: out1 / '{}_R1.fastq.gz'.format(s), sources)
    is_decoy = lambda t: not t[3] and t[1] != 'random'  # no miRNA, not a random read
    for sample, *_ in samples0:
        mirna_rows = [t for t in truth1 if t[0] == sample and not is_decoy(t)]
        assert mirna_rows == [t for t in truth0 if t[0] == sample]
        before, after = fastq_records(out0, sample), fastq_records(out1, sample)
        assert after[:len(before)] == before
        decoy_rows = [t for t in truth1 if t[0] == sample and is_decoy(t)]
        assert len(after) - len(before) == sum(t[5] for t in decoy_rows)
        assert (sample.startswith('M') and decoy_rows) or (not sample.startswith('M') and not decoy_rows)
    decoy_rows = [t for t in truth1 if is_decoy(t)]
    assert {'{}-{}'.format(t[1], t[7]) for t in decoy_rows} == set(decoys.UNITS) and all(t[8] for t in decoy_rows)
    kinds = collections.Counter(s[1] for s in samples1)
    assert kinds['decoy'] == len(decoys.UNITS) and kinds['mixed'] == 6 and kinds['overlap'] >= 1
    for s in samples1:  # every read of a new sample has its truth
        if s[1] in ('decoy', 'overlap') or s[3].startswith('embedded_'):
            inserts = collections.Counter(r[1][:-len(ADAPTER)] for r in fastq_records(out1, s[0]))
            assert inserts == collections.Counter({t[4]: t[5] for t in truth1 if t[0] == s[0]})
    again = sg.generate(decoy_spec(), *files, 'hsa-', ADAPTER, 0, lambda s: tmp_path / 'again' / '{}_R1.fastq.gz'.format(s), sources)
    assert again[0] == truth1  # deterministic


def test_decoy_fragments_follow_their_class(tmp_path, mirbase):
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures)
    universe = sg.Universe(*files, 'hsa-')
    reads = sg.Reads(universe, [], SPEC, np.random.default_rng(1))
    hairpins = sg.hairpin_records(files[1], 'hsa-', universe)
    d = decoys.Decoys(dict(DECOYS, fragments=300, modification=1.0), sources, universe, hairpins, reads, 7)
    names = {u: sorted({name for name, _, _ in d.molecules[u]}) for u in d.units}
    assert names['tRNA-ensembl'] == ['MT-TA'] and names['Y_RNA-ensembl'] == ['RNY1'] and names['mRNA-ensembl'] == ['GENEA', 'GENEB']
    assert names['rRNA-refseq'] == ['18S', '28S', '28S_5p', '3ETS', '5.8S', '5.8S_L', '5ETS', '5S', 'ITS1', 'ITS2']
    assert 'tRNA-Undet-NNN-1-1' not in names['tRNA-gtrnadb']
    assert names['other_ncRNA-ensembl'] == ['RNU1-1'] and names['rRNA-ensembl'] == ['MT-RNR1', 'RNA5S1']
    kmers = {seq[i:i + 18] for _, seq, _ in hairpins for i in range(len(seq) - 17)}
    for unit in d.units:
        for fragment, origin in d.catalogue[unit][0]:
            assert 15 <= len(fragment) <= decoys.MAX_LENGTH and fragment not in reads.forbidden
            if unit != 'precursor-mirbase':
                assert not any(fragment[i:i + 18] in kmers for i in range(len(fragment) - 17)), (unit, origin)
    trna = d.catalogue['tRNA-gtrnadb'][0]
    kinds = {origin.split(':')[1] for _, origin in trna}
    assert {'5p_half', '3p_half', '5p_tRF', '3p_tRF', 'i_tRF'} <= kinds
    assert all(f.endswith('CCA') for f, o in trna if o.split(':')[1] in ('3p_tRF', '3p_half'))
    assert any(o.endswith(':m1G9') for _, o in trna) and any(o.endswith(':m1A58') for _, o in trna)  # modification 1.0
    pirna = d.catalogue['piRNA-pirnaclusterdb'][0]
    assert all(24 <= len(f) <= 32 for f, _ in pirna) and sum(f[0] == 'T' for f, _ in pirna) / len(pirna) > 0.75
    for fragment, origin in d.catalogue['precursor-mirbase'][0]:  # loops and flanks, never a mature
        assert not any(m in fragment or fragment in m for m in universe.mature_sequences)
    assert d.embedded == {'rRNA': {'MIMAT9000020': ['28S'], 'MIMAT9000022': ['28S']}, 'tRNA': {'MIMAT9000021': ['tRNA-Ala-AGC-1-1']}}
    overlaps = d.draw_overlaps(excluded={'MIMAT9000022'})  # fragments of the host molecules, partly the mature
    assert set(overlaps) == {'rRNA', 'tRNA'}
    hosts = {name: seq for u in d.units for name, seq, _ in d.molecules[u]}
    for cls, (catalogue, weights) in overlaps.items():
        assert abs(weights.sum() - 1) < 1e-9
        for fragment, origin, source in catalogue:
            host, _, rep = origin.split(':')
            mature = universe.mirnas[rep]['sequence']
            a, at = hosts[host].find(mature), hosts[host].find(fragment)
            assert rep != 'MIMAT9000022' and at >= 0 and min(at + len(fragment), a + len(mature)) - max(at, a) >= len(mature) // 2
            assert fragment not in reads.forbidden and source == {'rRNA': 'refseq', 'tRNA': 'gtrnadb'}[cls]


def decoys_of(tmp_path, mirbase, **changes):
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures)
    universe = sg.Universe(*files, 'hsa-')
    reads = sg.Reads(universe, [], SPEC, np.random.default_rng(1))
    return decoys.Decoys(dict(DECOYS, **changes), sources, universe, sg.hairpin_records(files[1], 'hsa-', universe), reads, 7)


def test_decoy_loads_follow_the_declaration_the_library_and_the_nuisance(tmp_path, mirbase):
    """#509: decoys per read of the sample's library size (not its miRNA reads after the design), times the nuisance."""
    d = decoys_of(tmp_path, mirbase)
    total_load = sum(DECOYS['load'].values())
    for library, nuisance in ((200000, 0.0), (200000, 1.0), (50000, -1.0)):
        drawn = sum(row[4] for row in d.mixed(library, nuisance))
        assert drawn / (library * total_load) == pytest.approx(2 ** (0.5 * nuisance), rel=0.05)


def test_decoy_parts_hold_for_reads(tmp_path, mirbase):
    """#509: a unit's parts (tRNA fragment types, rRNA molecules, Y RNA pieces) get their declared share of the reads, not
    of the distinct fragments, which deduplication thins where a part has few (Y RNA ends); tRNA modification mismatches
    the declared share of each part's reads; a part declared 0 is not drawn."""
    d = decoys_of(tmp_path, mirbase, fragments=400, modification=0.3, parts={'Y_RNA-ensembl': {'3p_region': 0.6, '5p_end': 0.4, 'internal': 0}})
    def shares(unit, part_of):
        catalogue, weights = d.catalogue[unit]
        out = collections.Counter()
        for (fragment, origin), w in zip(catalogue, weights):
            out[part_of(origin)] += w
        return out
    y = shares('Y_RNA-ensembl', lambda o: o.split(':')[1])
    assert y['3p_region'] == pytest.approx(0.6) and y['5p_end'] == pytest.approx(0.4) and 'internal' not in y
    trna = shares('tRNA-gtrnadb', lambda o: o.split(':', 1)[1])
    for part, share in decoys.TRNA_PARTS.items():
        assert sum(w for k, w in trna.items() if k.startswith(part)) == pytest.approx(share, abs=1e-9)
    catalogue, weights = d.catalogue['tRNA-gtrnadb']
    site, modified = d.site['tRNA-gtrnadb'], np.array([o.endswith((':m1G9', ':m1A58')) for _, o in catalogue])
    for part in decoys.TRNA_PARTS:   # of each part's reads of fragments that cover a site, 0.3 carry the mismatch (#538 review)
        idx = np.array([o.split(':')[1] == part for _, o in catalogue])
        if (idx & site & modified).any() and (idx & site & ~modified).any():
            assert weights[idx & site & modified].sum() / weights[idx & site].sum() == pytest.approx(0.3)
    assert not (modified & ~site).any() and (~site).any()   # fragments without a site exist and are never modified
    assert sum(w for k, w in trna.items() if k.endswith('m1A58')) > 0
    rrna = shares('rRNA-refseq', lambda o: o.split(':')[0])
    assert rrna['5.8S_L'] == pytest.approx(0.14) and rrna['28S_5p'] == pytest.approx(0.02)
    assert sum(rrna[s] for s in decoys.RRNA_SPACERS) == pytest.approx(0.02)
    # the 5.8S long form's 5' end starts 5-7 nt before the 5.8S, the 28S reads one nt before its start, in the 45S
    files, matures = mirbase
    refseq = dict(decoys.fasta(fake_decoy_sources(tmp_path / 'again', matures)['refseq_rrna']))
    pre = next(s for h, s in refseq.items() if '45S' in h)
    at58, at28 = pre.find(next(s for h, s in refseq.items() if '5.8S' in h)), pre.find(next(s for h, s in refseq.items() if h.endswith('28S')))
    for fragment, origin in d.catalogue['rRNA-refseq'][0]:
        if origin.startswith('5.8S_L:'):
            assert at58 - 7 <= pre.find(fragment) <= at58 - 5 and 16 <= len(fragment) <= 19
        if origin.startswith('28S_5p:'):
            assert pre.find(fragment) == at28 - 1
    # no fragment shorter than the overlap lies inside a hairpin; no pseudogene among the other ncRNA
    hairpins = [seq for _, seq, _ in sg.hairpin_records(files[1], 'hsa-', sg.Universe(*files, 'hsa-'))]
    for unit in d.units:
        if unit != 'precursor-mirbase':
            assert not any(len(f) < decoys.OVERLAP and any(f in h for h in hairpins) for f, _ in d.catalogue[unit][0])
    assert {name for name, _, _ in d.molecules['other_ncRNA-ensembl']} == {'RNU1-1'}
    # the biological evaluation's flag reads every gene, pseudogenes too: only the decoy catalogues leave them out (#538 review)
    ncrna = fake_decoy_sources(tmp_path / 'flag', mirbase[1])['ensembl_ncrna']
    assert {name for name, _, _ in decoys.molecules('other_ncRNA-ensembl', ncrna)} == {'RNU1-1', 'RNU6-346P'}
    # the other ncRNA by gene family: here only U1 (RNU1-1) has a functional gene, so it holds every read
    assert d.parts['other_ncRNA-ensembl']['7SL'] == pytest.approx(0.19) and shares('other_ncRNA-ensembl', lambda o: o.split(':')[0]) == {'RNU1-1': pytest.approx(1.0)}


def test_decoy_declaration_is_checked(tmp_path):
    def load(**changes):
        spec = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER, 'methods': ['tinyrna'],
                'data': 'd', 'synthetic': decoy_spec(**changes),
                'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a', 'hairpin': {'url': 'u', 'sha256': 'b'}, 'gff': {'url': 'u', 'sha256': 'c'}}}
        path = tmp_path / 'd.yaml'
        path.write_text(yaml.safe_dump(spec))
        return benchmark.load_dataset(path)
    assert load()['synthetic']['decoys']['probe'] == {'reads': 200}
    for changes, message in (({'load': {'tRNA-elsewhere': 0.1}}, 'decoys.load must give'), ({'load': {'tRNA-gtrnadb': -1}}, 'decoys.load must give'),
                             ({'sources': {}}, 'decoys.sources needs url and sha256 (a derived source: genome and sha256) for'), ({'length': [0, 40]}, 'decoys.length'),   # below the filter's minimum: at prepare (#500)
                             ({'probe': {'reads': 1.5}}, 'decoys.probe.reads'), ({'modification': 2}, 'decoys.modification'),
                             ({'colour': 'red'}, 'synthetic.decoys takes'), ({'parts': {'mRNA-ensembl': {'x': 1}}}, 'decoys.parts must give'),
                             ({'parts': {'Y_RNA-ensembl': {'3p_region': 0, '5p_end': 0, 'internal': 0}}}, 'decoys.parts must give'),
                             ({'parts': {'tRNA-gtrnadb': {'5p_half': -1}}}, 'decoys.parts must give'), ({'parts': None}, 'decoys.parts must be a mapping')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            load(**changes)
    spec = {'data': 'd', 'synthetic': {'decoys': {'sources': {'ensembl_cdna': {'url': 'https://x/cdna.all.fa.gz', 'sha256': 's'},
                                                              'refseq_rrna': {'url': 'https://e/efetch.fcgi?id=1,2&rettype=fasta', 'sha256': 't'}}}}}
    assert fill.decoy_path(spec, '/ext', 'ensembl_cdna', 'https://x/cdna.all.fa.gz') == Path('/ext/d/decoys/ensembl_cdna.fa.gz')
    assert fill.decoy_path(spec, '/ext', 'refseq_rrna', 'https://e/efetch.fcgi?id=1,2&rettype=fasta') == Path('/ext/d/decoys/refseq_rrna.fa')


def test_decoy_scores_on_hand_made_counts(tmp_path, mirbase):
    """A method that counts a decoy probe's reads on two miRNAs gives their share of the decoy reads, the control's
    subtracted; one that leaves out the embedded miRNAs recovers none of them; the truth counts no decoy."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures)
    truth, samples, mirnas, _ = generate(tmp_path, files, decoy_spec(), sources)
    truth, samples, mirnas = tables(truth, samples, mirnas)
    perfect = [('perfect', t['sample'], '', t['mature_id'], t['count']) for t in truth if t['mature_id']]
    carriers = {m['mature_id'] for m in mirnas if 'carrier' in m['probe_classes']}
    x, y = [i for i in ('MIMAT90000{}'.format(k) for k in range(30, 41)) if i not in carriers][:2]  # landing miRNAs
    leaky = [('leaky',) + row[1:] for row in perfect] + [('leaky', 'P_decoy_tRNA-gtrnadb_1', '', x, 30)] + \
        [('leaky', s, '', y, 10) for s in ('P_decoy_tRNA-gtrnadb_1', 'P_control')]
    embedded = {s['sample'] for s in samples if s['probe_class'].startswith('embedded_')}
    lossy = [('lossy',) + row[1:] for row in perfect if not (row[1] in embedded and row[3] in ('MIMAT9000020', 'MIMAT9000021', 'MIMAT9000022'))]
    ev = gm.Evaluation(perfect + leaky + lossy, truth, samples, mirnas, ['perfect', 'leaky', 'lossy'])
    decoy_reads = sum(float(t['count']) for t in truth if t['sample'] == 'P_decoy_tRNA-gtrnadb_1' and not t['mature_id'])
    assert ev.decoys('perfect')['tRNA-gtrnadb'][0] == 0 and ev.decoys('truth')['rRNA-refseq'] == (0.0, ev.decoys('truth')['rRNA-refseq'][1], {}, {})
    share, reads, landed, signed = ev.decoys('leaky')['tRNA-gtrnadb']
    assert reads == decoy_reads and share == pytest.approx(30 / decoy_reads) and landed == {x: 30.0}  # y is the control's too
    # #577 review: a miRNA the control has more of gives a negative residual; the share and a pooled score sum it signed
    below = gm.Evaluation(perfect + [('below',) + row[1:] for row in perfect] + [('below', 'P_decoy_tRNA-gtrnadb_1', '', x, 40)] +
                          [('below', 'P_decoy_tRNA-gtrnadb_1', '', y, 5), ('below', 'P_control', '', y, 30)], truth, samples, mirnas, ['perfect', 'below'])
    share, reads, landed, signed = below.decoys('below')['tRNA-gtrnadb']
    assert landed == {x: 40.0} and signed[y] < 0 and share < 40 / reads and share == pytest.approx(sum(signed.values()) / reads)
    # #577 review: a miRNA only the control has is subtracted too (30 on x in the probe, 20 on y in the control only)
    absent = gm.Evaluation(perfect + [('absent',) + row[1:] for row in perfect] + [('absent', 'P_decoy_tRNA-gtrnadb_1', '', x, 30),
                           ('absent', 'P_control', '', y, 20)], truth, samples, mirnas, ['perfect', 'absent'])
    share, reads, landed, signed = absent.decoys('absent')['tRNA-gtrnadb']
    n_control = sum(1 for s in samples if s['kind'] == 'control')
    assert signed[y] == pytest.approx(-20 / n_control) and share == pytest.approx((30 - 20 / n_control) / reads)
    rrna = [s['sample'] for s in samples if s['kind'] == 'decoy' and s['probe_class'] == 'rRNA-refseq']
    share, reads, _, signed = ev.decoys('leaky')['rRNA-refseq']   # the control's 10 on y, not in its samples, subtracted
    assert signed == {y: pytest.approx(-10 * len(rrna) / n_control)} and share == pytest.approx(-10 * len(rrna) / n_control / reads)
    overlap = {s['probe_class']: s['sample'] for s in samples if s['kind'] == 'overlap' and s['replicate'] == '1'}
    cls = sorted(overlap)[0]
    target = sorted(ev.overlapped[cls])[0]
    fragments = sum(float(t['count']) for t in truth if t['sample'] == overlap[cls] and not t['mature_id'])
    host = gm.Evaluation(perfect + [('host', overlap[cls], '', target, 40), ('host', overlap[cls], '', x, 10)] +
                         [('host',) + row[1:] for row in perfect], truth, samples, mirnas, ['perfect', 'host'])
    on, anywhere, reads, landed = host.overlaps('host')[cls]
    assert reads == fragments and on == pytest.approx(40 / fragments) and anywhere == pytest.approx(50 / fragments)
    assert host.overlaps('perfect')[cls][:2] == (0, 0) and host.decoys('host')['tRNA-gtrnadb'][0] == 0  # not decoy probes
    probes = ev.probes('lossy')
    for cls in ('embedded_rRNA', 'embedded_tRNA'):
        if cls in probes:
            assert probes[cls][0] == 0 and ev.probes('perfect')[cls][0] == 1
    assert any(c.startswith('embedded_') for c in probes)


def test_prepare_and_evaluate_with_decoys(tmp_path):
    project, cmd = genome_project(tmp_path, with_decoys=True)
    bench = project / 'benchmark'
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '20'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    report = (bench / 'report.md').read_text()
    assert '## Decoys counted as miRNAs' in report and '| tRNA-gtrnadb |' in report and '## miRNAs inside other RNA classes' in report
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['decoy_as_mirna'] == ['0.0', '0.0'] and table['decoy_as_mirna_piRNA-pirnaclusterdb'] == ['0.0', '0.0']
    assert any(k.startswith('overlap_on_mirna_') for k in table) and 'on its miRNA / any' in report
    assert table['recovered'] == ['1.0', '1.0'] and table['precision'] == ['1.0', '1.0']  # tinyrna counts the miRNA reads only
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    assert {'source', 'origin'} <= set(truth[0]) and any(row['source'] == 'gtrnadb' for row in truth)
    out = tmp_path / 'summary.md'
    result = subprocess.run(cmd + ['summary', '--projects', str(project), '--output', str(out)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert 'decoy_as_mirna' in out.read_text()


def test_a_synthetic_seed_is_set_at_prepare_and_recorded(tmp_path):
    """#455: `prepare --synthetic-seed` draws another set from the same declaration; the project's dataset.yaml and the
    evaluation record keep the seed."""
    project, cmd = genome_project(tmp_path)
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert json.loads((project / 'benchmark/evaluation.json').read_text())['synthetic_seed'] == SPEC['seed']
    # Spike-in sets without the quantifier the run used (neither a UNITAS settings record nor config.yaml gives it) stop
    # evaluate before it writes any table, though scoring a synthetic set reads no filtered reads (#659, #661 review)
    config = yaml.safe_load((project / 'config.yaml').read_text())
    (project / 'config.yaml').write_text(yaml.safe_dump(dict(config, filter=dict(config.get('filter') or {}, spikein={'ref': 'ERCC92'}))))
    (project / 'data/tmp/smallrna/quant/unitas/settings.tsv').unlink(missing_ok=True)
    written = {path: path.stat().st_mtime_ns for path in (project / 'benchmark').iterdir() if path.is_file()}
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0'], capture_output=True, text=True, timeout=120)
    assert result.returncode != 0 and "neither config.yaml (filter.spikein.quantifier) nor the routes' settings records" in result.stderr
    assert {path: path.stat().st_mtime_ns for path in (project / 'benchmark').iterdir() if path.is_file()} == written
    (project / 'config.yaml').write_text(yaml.safe_dump(config))
    other = tmp_path / 'seed7'
    result = subprocess.run(cmd + ['prepare', '--dataset', str(tmp_path / 'ds.yaml'), '--project', str(other), '--ext-dir', str(tmp_path / 'ext'),
                                   '--synthetic-seed', '7'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert yaml.safe_load((other / 'benchmark/dataset.yaml').read_text())['synthetic']['seed'] == 7
    assert (other / 'benchmark/mirnas.tsv').read_text() != (project / 'benchmark/mirnas.tsv').read_text()  # another draw
    bad = tmp_path / 'bio.yaml'
    bad.write_text(yaml.safe_dump({'name': 'b', 'kind': 'biological', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'methods': ['unitas'],
                                   'data': 'd', 'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a'}, 'samples': [{'sample': 'S', 'runs': [{'run': 'R'}]}]}))
    result = subprocess.run(cmd + ['prepare', '--dataset', str(bad), '--project', str(tmp_path / 'b'), '--ext-dir', str(tmp_path / 'ext'),
                                   '--synthetic-seed', '7'], capture_output=True, text=True, timeout=120)
    assert result.returncode != 0 and '--synthetic-seed is for synthetic datasets' in result.stderr


def test_no_probes_leaves_the_mixed_samples_as_they_are(tmp_path):
    """`prepare --no-probes` prepares the mixed samples alone: their reads and truth are the ones the same seed gives
    with the probe samples, the project records it, its evaluation says so and has no probe metrics, and the summary
    still groups it with the other seeds of its declaration."""
    full, cmd = genome_project(tmp_path / 'full', with_decoys=True)
    bare, _ = genome_project(tmp_path / 'bare', with_decoys=True, extra=('--no-probes',))
    samples = benchmark.read_tsv(bare / 'benchmark/samples.tsv')
    assert [row['kind'] for row in samples] == ['mixed'] * 6
    recorded = yaml.safe_load((bare / 'benchmark/dataset.yaml').read_text())['synthetic']
    assert recorded['no_probes'] is True and recorded['probes'] == SPEC['probes']  # left out, the declared design on record
    mixed = {row['sample'] for row in samples}
    for sample in sorted(mixed):
        a, = (full / 'data/raw').rglob('{}_R1.fastq.gz'.format(sample))
        b, = (bare / 'data/raw').rglob('{}_R1.fastq.gz'.format(sample))
        assert gzip.open(a).read() == gzip.open(b).read(), sample
    rows = lambda project: [row for row in benchmark.read_tsv(project / 'benchmark/truth.tsv') if row['sample'] in mixed]
    assert rows(full) == rows(bare)
    other, _ = genome_project(tmp_path / 'other', with_decoys=True, extra=('--no-probes', '--synthetic-seed', '7'))
    other = other.rename(tmp_path / 'seed7')  # the summary names a project by its directory
    for project in (full, other):
        result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0'], capture_output=True, text=True, timeout=120)
        assert result.returncode == 0, result.stderr
    report = (other / 'benchmark/report.md').read_text()
    assert 'probe samples were left out' in report and '6 mixed samples in two groups, 0 probe samples' in report
    metrics = [line.split('\t')[0] for line in (other / 'benchmark/metrics.tsv').read_text().splitlines()]
    assert 'recovered' in metrics and not any(k.startswith(('probe_', 'decoy_as_mirna', 'overlap_')) for k in metrics)
    out = tmp_path / 'summary.md'
    result = subprocess.run(cmd + ['summary', '--projects', str(full), str(other), '--output', str(out)], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert 'syn_genome over seeds {}, 7'.format(SPEC['seed']) in out.read_text() or 'syn_genome over seeds 7, {}'.format(SPEC['seed']) in out.read_text()
    seeds = out.read_text().split('over seeds', 1)[1]
    assert not any(line.startswith('| decoy_as_mirna ') for line in seeds.splitlines())  # one seed has it: no row over seeds (#534)
    bad = subprocess.run(cmd + ['prepare', '--dataset', str(BENCH / 'datasets/giraldez2018_equimolar_truseq.yaml'), '--project', str(tmp_path / 'p'),
                                '--ext-dir', str(tmp_path / 'e'), '--no-probes'], capture_output=True, text=True, timeout=120)
    assert bad.returncode != 0 and '--no-probes is for the genome-wide synthetic dataset' in bad.stderr


def test_abundant_mirnas_change_first(mirbase):
    """#453's unbalanced scenario: structure.group.abundant makes the most abundant chosen miRNAs change, the rest as
    before; without it the draws are those of the declaration, so the existing synthetic set does not change."""
    files, _ = mirbase
    u = sg.Universe(*files, 'hsa-')
    chosen = sorted(u.mirnas)[:20]
    base = {r: float(100 - k) for k, r in enumerate(chosen)}  # the first two chosen are the most abundant
    spec = copy.deepcopy(SPEC)
    spec['structure']['group'] = {'fraction': 0.25, 'log2': [1, 2]}
    _, plain = sg.structure(chosen, base, u, spec, {'a': 3, 'b': 3}, np.random.default_rng(5))
    spec['structure']['group']['abundant'] = 0
    assert sg.structure(chosen, base, u, spec, {'a': 3, 'b': 3}, np.random.default_rng(5))[1] == plain  # abundant: 0 changes nothing
    spec['structure']['group']['abundant'] = 2
    _, loadings = sg.structure(chosen, base, u, spec, {'a': 3, 'b': 3}, np.random.default_rng(5))
    changed = [r for r, (fold, _) in loadings.items() if fold]
    assert len(changed) == 5 and chosen[0] in changed and chosen[1] in changed and all(loadings[r][0] > 0 for r in changed)
    for bad in (6, -1, 1.5, True):
        spec['structure']['group']['abundant'] = bad
        with pytest.raises(ValueError, match='a whole number from 0 to the miRNAs that change'):
            sg.structure(chosen, base, u, spec, {'a': 3, 'b': 3}, np.random.default_rng(5))
    spec['structure']['group'] = {'fraction': 0.25, 'log2': [1], 'abundant': 5}   # every change forced: still 5 in all
    assert sum(1 for fold, _ in sg.structure(chosen, base, u, spec, {'a': 3, 'b': 3}, np.random.default_rng(5))[1].values() if fold) == 5


MIRNA_INDEX = {c: i for i, c in enumerate(sg.MIRNA_COLUMNS)}


def test_a_scenario_keeps_the_base_sets_nuisance_and_probes(tmp_path, mirbase):
    """#453 review: the group design and the probe samples draw from streams of their own, so a scenario that changes
    only the design (here none changing, and every change up with the most abundant first) keeps the base set's miRNAs,
    abundances, nuisance loadings and probe samples."""
    files, _ = mirbase
    runs = {}
    for name, group in (('base', None), ('null', {'fraction': 0, 'log2': [1]}), ('up', {'fraction': 0.25, 'log2': [1, 2], 'abundant': 2})):
        spec = copy.deepcopy(SPEC)
        if group:
            spec['structure']['group'] = group
        truth, samples, mirnas, _ = generate(tmp_path / name, files, spec)
        by_id = {row[0]: row for row in mirnas}
        loading = MIRNA_INDEX['nuisance_loading']
        runs[name] = ({i: (row[MIRNA_INDEX['base_per_million']], row[loading]) for i, row in by_id.items()},
                      sorted(row for row in truth if row[0].startswith('P_')))
    for name in ('null', 'up'):
        assert runs[name][0] == runs['base'][0], name   # the same miRNAs, abundances and nuisance loadings
        assert runs[name][1] == runs['base'][1], name   # the same probe samples, read for read


def test_the_shortest_read_is_the_filters_minimum(mirbase):
    """#500: no read of the truth, of another miRNA's possible reads or of the decoys is shorter than synthetic.min_length."""
    seq = 'ACGTACGTACGTACGTA'   # 17 nt: its 3' end shortened by two has 15
    m = {'sequence': seq, 'flanks': [('GGT', 'CTTA')], 'upstream': 'GGT', 'downstream': 'CTTA'}
    assert seq[:-2] in sg.possible_reads(m, 15) and seq[:-2] not in sg.possible_reads(m, 16)
    assert min(map(len, sg.possible_reads(m, 16))) == 16
    files, _ = mirbase
    u = sg.Universe(*files, 'hsa-')
    chosen = sorted(u.mirnas)[:12]
    lengths = lambda spec: {len(s) for r in sg.Reads(u, chosen, spec, np.random.default_rng(1)).reads.values() for s in r.values()}
    assert min(lengths(SPEC)) == 20 and min(lengths(dict(SPEC, min_length=21))) == 21   # the 22-nt matures' 2-nt trims go
    for value in (None, 0, '16', True):
        with pytest.raises(ValueError, match='synthetic.min_length'):
            sg.Reads(u, chosen, {k: v for k, v in dict(SPEC, min_length=value).items() if v is not None}, np.random.default_rng(1))
    with pytest.raises(ValueError, match='below the filter'):   # decoys of 16 nt under a minimum of 17
        sg.generate(dict(decoy_spec(length=[16, 40]), min_length=17), *files, 'hsa-', ADAPTER, 0, lambda s: Path('/nonexistent') / s, {})
    with pytest.raises(ValueError, match='random_reads.length starts at 18'):   # random reads of 18-20 nt under 19
        sg.generate(dict(SPEC, min_length=19), *files, 'hsa-', ADAPTER, 0, lambda s: Path('/nonexistent') / s)


def test_prepare_takes_the_minimum_from_the_kit_or_the_declaration(tmp_path, monkeypatch):
    """#500: filter_minimum reads the kit's cutadapt minimum_length as the workflow selects the kit, unless the
    declaration's config sets one; a declaration cannot set synthetic.min_length, and the set runs cutadapt."""
    kits = yaml.safe_load((BENCH.parents[1] / 'libprep.config').read_text())
    for kit in ('Bioo Scientific NEXTflex Small RNA-Seq Kit v3', 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4',
                'TruSeq Small RNA Library Prep Kit', 'NEBNext Multiplex Small RNA Library Prep Kit'):
        expected = kits[kit + ' SE']['filter']['trim']['cutadapt']['minimum_length']
        assert benchmark.filter_minimum({'name': 'x', 'libprepkit': kit}) == expected
    v4 = {'name': 'x', 'libprepkit': 'Bioo Scientific NEXTflex Small RNA-Seq Kit v4'}
    assert benchmark.filter_minimum(dict(v4, config={'filter': {'trim': {'cutadapt': {'minimum_length': 19}}}})) == 19
    assert benchmark.filter_minimum({'name': 'x', 'libprepkit': 'No Such Kit', 'config': {'libprepkit': v4['libprepkit']}}) == \
        kits[v4['libprepkit'] + ' SE']['filter']['trim']['cutadapt']['minimum_length']   # the project's kit, as write_project emits it
    for config, message in (({'filter': {'trim': {'quantifier': 'fastp'}}}, "runs the cutadapt filter route, this one 'fastp'"),
                            ({'filter': {'trim': {'cutadapt': {'minimum_length': '16'}}}}, 'no filter.trim.cutadapt.minimum_length')):
        with pytest.raises(SystemExit, match=message):
            benchmark.filter_minimum(dict(v4, config=config))
    with pytest.raises(SystemExit, match='Unsupported library kit'):
        benchmark.filter_minimum({'name': 'x', 'libprepkit': 'No Such Kit'})
    monkeypatch.setitem(sys.modules, 'configmaker.libprep', None)   # an environment without configmaker
    with pytest.raises(SystemExit, match='reads the kit.s filter minimum with configmaker'):
        benchmark.filter_minimum(v4)
    monkeypatch.undo()
    ext = tmp_path / 'ext'
    fake_mirbase(ext / 'benchmark/smallrna/syn_genome/mirbase/23.1')
    spec = dict(v4, name='syn_genome', kind='synthetic', organism='homo_sapiens', adapter=ADAPTER, umi=0, methods=['tinyrna'],
                data='benchmark/smallrna/syn_genome', synthetic=copy.deepcopy(SPEC),
                mirbase={'release': '23.1', 'url': 'u', 'sha256': 'a' * 64, 'hairpin': {'url': 'u', 'sha256': 'b' * 64},
                         'gff': {'url': 'u', 'sha256': 'c' * 64}})
    (tmp_path / 'ds.yaml').write_text(yaml.safe_dump(spec, sort_keys=False))
    result = subprocess.run([sys.executable, str(BENCH / 'benchmark.py'), 'prepare', '--dataset', str(tmp_path / 'ds.yaml'),
                             '--project', str(tmp_path / 'project'), '--ext-dir', str(ext)], capture_output=True, text=True, timeout=120)
    assert result.returncode != 0 and 'synthetic.min_length is recorded by prepare' in result.stderr
    assert not (tmp_path / 'project').exists()


# Near look-alikes (#550)
LOOKALIKES = {'load': {'tRNA-lookalike': 0.05, 'rRNA-lookalike': 0.05, 'snoRNA-lookalike': 0.05}, 'probe': {'reads': 100}}


def test_the_scan_finds_a_one_substitution_lookalike_and_ignores_two():
    """#550: a window one substitution from a mature is a look-alike, two are not (unless declared); so is the mature
    with its hairpin's next base and up to three other bases, but not the mature alone or its templated extension alone."""
    mature = 'TGAGGTAGTAGGTTGTATAGTT'
    one, two = substituted(mature, 5), substituted(mature, 5, 15)
    mols = [('one', 'AAAA' + one + 'AAAA', None), ('two', 'CCCC' + two + 'CCCC', None), ('host', 'GGG' + mature + 'CGGTTTT', None)]
    found = decoys.scan(mols, {'m': mature}, {'m': ['CTTAGG']})
    assert found == {one: [('m', 'sub1', 'one')], mature + 'CG': [('m', 'tail1', 'host')], mature + 'CGG': [('m', 'tail2', 'host')],
                     mature + 'CGGT': [('m', 'tail3', 'host')]}
    assert decoys.scan(mols, {'m': mature}, {'m': ['CTTAGG']}, substitutions=2)[two] == [('m', 'sub2', 'two')]
    # a hairpin with no known next base: every base after the mature is a tail
    assert decoys.scan(mols[2:], {'m': mature}, {'m': [None]}, tail=1) == {mature + 'C': [('m', 'tail1', 'host')]}
    with pytest.raises(ValueError, match='substitutions must be 1 or 2'):
        decoys.scan(mols, {'m': mature}, {}, substitutions=3)


def lookalike_spec(**changes):
    spec = decoy_spec()
    spec['lookalikes'] = dict(copy.deepcopy(LOOKALIKES), **changes)
    return spec


def test_lookalike_and_edited_probes_are_the_same_whatever_the_mixed_samples(tmp_path, mirbase):
    """#577 review: the look-alike and edited probe samples draw and write from streams of their own, so a scenario that
    changes the mixed samples' look-alike load and edited share keeps them, FASTQ record for record (qualities, UMIs)."""
    files, matures = mirbase
    _, _, mirnas0, _ = generate(tmp_path / 'plain', files)
    sites = a_sites(mirnas0, matures, 2)
    sources = fake_decoy_sources(tmp_path / 'src', matures, lookalikes=True)
    runs = {}
    for name, load, share in (('base', 0.05, 0.1), ('other', 0.4, 0.4)):
        spec = lookalike_spec(load={u: load for u in LOOKALIKES['load']})
        spec['edited'] = {'sites': 'sites.tsv', 'share': share}
        out = tmp_path / name
        _, samples, _ = sg.generate(spec, *files, 'hsa-', ADAPTER, 4, lambda s: out / '{}_R1.fastq.gz'.format(s), sources, {}, sites)
        probes = sorted(s[0] for s in samples if s[0].startswith(('P_edited_', 'P_decoy_')) and ('lookalike' in s[0] or 'edited' in s[0]))
        runs[name] = (probes, {p: fastq_records(out, p) for p in probes}, fastq_records(out, 'M1'))
    assert runs['base'][0] == runs['other'][0] and any('lookalike' in p for p in runs['base'][0]) and 'P_edited_1' in runs['base'][0]
    assert runs['base'][1] == runs['other'][1]
    assert runs['base'][2] != runs['other'][2]   # the mixed samples did change


def test_a_modified_lookalike_resembles_what_its_own_sequence_resembles(tmp_path, mirbase):
    """#577 review: a tRNA look-alike with a modified base resembles the matures its own sequence is within the scan's
    tolerances of, not those of the window it came from (which its origin keeps)."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'src', matures, lookalikes=True)
    tables = {}
    sg.generate(lookalike_spec(modification=0.5), *files, 'hsa-', ADAPTER, 0, lambda s: tmp_path / 'fq' / '{}_R1.fastq.gz'.format(s), sources, tables)
    rows = [dict(zip(decoys.LOOKALIKE_COLUMNS, r)) for r in tables['lookalikes.tsv'][1]]
    universe = sg.Universe(*files, 'hsa-')
    mature_seqs = {rep: m['sequence'] for rep, m in universe.mirnas.items() if m['loci']}
    downstream = {rep: [f[1] if f else None for f in m['flanks']] for rep, m in universe.mirnas.items()}
    modified = [r for r in rows if r['kind'].startswith('modified')]
    assert modified, 'the fixture has no modified tRNA look-alike'
    for r in modified:
        own = decoys.scan([('m', r['read'], None)], mature_seqs, downstream, 1, 2, 3).get(r['read'], [])
        assert r['resembles'] == ','.join(sorted({k for k, _, _ in own}))


def test_lookalikes_leave_every_other_read_as_it_was(tmp_path, mirbase):
    """Look-alikes draw from a stream of their own after every other draw: the truth, samples, miRNAs and FASTQ records
    without them are those with them, less the look-alike reads (after the others in each mixed sample) and their probe
    samples (at the end); every look-alike read resembles a mature, and the planted one-substitution window is found."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures, lookalikes=True)
    out0, out1 = tmp_path / 'without', tmp_path / 'with'
    truth0, samples0, mirnas0 = sg.generate(decoy_spec(), *files, 'hsa-', ADAPTER, 0, lambda s: out0 / '{}_R1.fastq.gz'.format(s), sources)
    extra = {}
    truth1, samples1, mirnas1 = sg.generate(lookalike_spec(), *files, 'hsa-', ADAPTER, 0, lambda s: out1 / '{}_R1.fastq.gz'.format(s), sources, extra)
    look_samples = {s[0] for s in samples1[len(samples0):]}
    added = collections.Counter()
    for t in truth1:
        if t[7] == 'lookalike' and t[0].startswith('M'):
            added[t[0]] += t[5]
    assert [s[:5] + (s[5] - added[s[0]],) + s[6:] for s in samples1[:len(samples0)]] == samples0 and mirnas1 == mirnas0
    assert sorted(look_samples) == ['P_decoy_{}_1'.format(u) for u in sorted(LOOKALIKES['load'])]
    assert all(s[1] == 'decoy' and s[3] in LOOKALIKES['load'] for s in samples1[len(samples0):])
    is_look = lambda t: t[7] == 'lookalike'
    assert [t for t in truth1 if t[0] not in look_samples and not is_look(t)] == truth0
    for sample, *_ in samples0:
        before, after = fastq_records(out0, sample), fastq_records(out1, sample)
        assert after[:len(before)] == before
        assert len(after) - len(before) == sum(t[5] for t in truth1 if t[0] == sample and is_look(t))
    assert any(is_look(t) for t in truth1 if t[0].startswith('M'))
    for sample in look_samples:   # every read of a probe sample has its truth
        inserts = collections.Counter(r[1][:-len(ADAPTER)] for r in fastq_records(out1, sample))
        assert inserts == collections.Counter({t[4]: t[5] for t in truth1 if t[0] == sample})
    columns, rows = extra['lookalikes.tsv']
    assert columns == decoys.LOOKALIKE_COLUMNS
    table = [dict(zip(columns, r)) for r in rows]
    planted = [r for r in table if r['read'] == substituted(matures[23], 10)]
    assert [{k: v for k, v in r.items() if k != 'weight'} for r in planted] == [
        {'unit': 'snoRNA-lookalike', 'read': substituted(matures[23], 10), 'molecules': 'SNORD99', 'kind': 'sub1',
         'resembles': 'MIMAT9000023', 'resembles_name': 'hsa-miR-T23-5p'}]
    assert not any('MIMAT9000024' in r['resembles'] for r in table)   # two substitutions
    assert {r['resembles'] for r in table if r['unit'] == 'rRNA-lookalike'} == {'MIMAT9000020', 'MIMAT9000022'}
    # tails: a one-base A or U tail is a read the miRNA could give, and its hairpin's next base a templated read
    assert {'tail2', 'tail3'} <= {r['kind'] for r in table if r['unit'] == 'rRNA-lookalike'} <= {'tail1', 'tail2', 'tail3'}
    # a modified tRNA window resembles what its own sequence resembles (#577 review): here two substitutions from it, none
    assert {r['resembles'] for r in table if r['unit'] == 'tRNA-lookalike' and not r['kind'].startswith('modified')} == {'MIMAT9000021'}
    assert {r['resembles'] for r in table if r['unit'] == 'tRNA-lookalike' and r['kind'].startswith('modified')} <= {'', 'MIMAT9000021'}
    for unit in LOOKALIKES['load']:
        assert sum(float(r['weight']) for r in table if r['unit'] == unit) == pytest.approx(1, abs=1e-4)
    looks = {r['read']: r['resembles'] for r in table}
    carriers = {m[0] for m in mirnas1 if 'carrier' in m[MIRNA_INDEX['probe_classes']].split(',')}
    for t in truth1:
        if is_look(t):
            assert t[1] + '-lookalike' in LOOKALIKES['load'] and (t[4] in looks or t[6] > 0)   # a window, or one with errors
            if t[0] in look_samples:
                assert t[4] in looks and not set(looks[t[4]].split(',')) & carriers and t[6] == 0
    again = sg.generate(lookalike_spec(), *files, 'hsa-', ADAPTER, 0, lambda s: tmp_path / 'again' / '{}_R1.fastq.gz'.format(s), sources)
    assert again[0] == truth1   # deterministic


def test_lookalike_load_follows_the_library_the_nuisance_and_the_group(tmp_path, mirbase):
    """The DE scenario's look-alike change (#550): the load times 2^(group x the group score), so the second group's
    over the first's is 2^group, beside the nuisance."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures, lookalikes=True)
    universe = sg.Universe(*files, 'hsa-')
    reads = sg.Reads(universe, [], SPEC, np.random.default_rng(1))
    look = decoys.LookAlikes(dict(LOOKALIKES, group=2, nuisance=0.5), sources, universe, sg.hairpin_records(files[1], 'hsa-', universe), reads, 7)
    total = sum(LOOKALIKES['load'].values())
    for library, group, nuisance in ((200000, -0.5, 0.0), (200000, 0.5, 0.0), (100000, 0.5, 1.0)):
        drawn = sum(row[4] for row in look.mixed(library, group, nuisance))
        assert drawn / (library * total) == pytest.approx(2 ** (2 * group + 0.5 * nuisance), rel=0.05)
    with pytest.raises(ValueError, match='no window of Y_RNA-lookalike'):
        decoys.LookAlikes({'load': {'Y_RNA-lookalike': 0.1}}, sources, universe, sg.hairpin_records(files[1], 'hsa-', universe), reads, 7)


def test_no_lookalike_read_is_a_designed_edited_read(tmp_path, mirbase):
    """#577 review: a look-alike window, modified window or error read that equals an edited read would pass as the
    edit; with the edited reads to avoid, none is one, and the miRNA reads' own forbidden set is left as it was."""
    files, matures = mirbase
    sources = fake_decoy_sources(tmp_path / 'decoys', matures, lookalikes=True)
    universe = sg.Universe(*files, 'hsa-')
    hairpins = sg.hairpin_records(files[1], 'hsa-', universe)
    reads = sg.Reads(universe, [], SPEC, np.random.default_rng(1))
    before = set(reads.forbidden)
    plain = decoys.LookAlikes(LOOKALIKES, sources, universe, hairpins, reads, 7)
    windows = [read for read, _, _ in plain.catalogue['tRNA-lookalike'][0]]
    errors = {r for row in plain.mixed(400000, 0.0, 0.0) for r in [row[3]] if row[5]}
    assert errors
    avoid = {windows[0]} | set(sorted(errors)[:3])
    look = decoys.LookAlikes(LOOKALIKES, sources, universe, hairpins, reads, 7, avoid)
    assert not avoid & {read for unit in look.catalogue for read, _, _ in look.catalogue[unit][0]}
    assert not avoid & {row[3] for _ in range(3) for row in look.mixed(400000, 0.0, 0.0)}
    assert reads.forbidden == before   # the miRNA reads' errors are drawn as before
    decoy = decoys.Decoys(decoy_spec()['decoys'], sources, universe, hairpins, reads, 7, avoid)
    assert avoid <= decoy.forbidden and reads.forbidden == before


def test_lookalike_declaration_is_checked(tmp_path):
    def load(lookalikes, decoy_sources=None):
        synthetic = decoy_spec()
        synthetic['lookalikes'] = lookalikes
        if decoy_sources is not None:   # decoys of the units these sources give
            synthetic['decoys']['sources'] = decoy_sources
            synthetic['decoys']['load'] = {u: 0.1 for u, s in decoys.UNITS.items() if s in decoy_sources}
        spec = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER, 'methods': ['tinyrna'],
                'data': 'd', 'synthetic': synthetic,
                'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a', 'hairpin': {'url': 'u', 'sha256': 'b'}, 'gff': {'url': 'u', 'sha256': 'c'}}}
        path = tmp_path / 'd.yaml'
        path.write_text(yaml.safe_dump(spec))
        return benchmark.load_dataset(path)
    assert load(copy.deepcopy(LOOKALIKES))['synthetic']['lookalikes']['load'] == LOOKALIKES['load']
    for lookalikes, message in (({'load': {'tRNA-gtrnadb': 0.1}}, 'lookalikes.load must give'), ({'load': {'tRNA-lookalike': -1}}, 'lookalikes.load must give'),
                                ({'load': {'tRNA-lookalike': 0.1}, 'colour': 1}, 'synthetic.lookalikes takes'),
                                ({'load': {'tRNA-lookalike': 0.1}, 'probe': {'reads': 1.5}}, 'lookalikes.probe takes reads'),
                                ({'load': {'tRNA-lookalike': 0.1}, 'substitutions': 3}, 'substitutions must be 1 or 2'),
                                ({'load': {'tRNA-lookalike': 0.1}, 'tail': -1}, 'substitutions must be 1 or 2'),
                                ({'load': {'tRNA-lookalike': 0.1}, 'group': 'up'}, 'nuisance and group numbers'),
                                ({'load': {'tRNA-lookalike': 0.1}, 'modification': 2}, 'modification must be a share')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            load(lookalikes)
    sources = {k: v for k, v in DECOYS['sources'].items() if k != 'refseq_rrna'}
    with pytest.raises(SystemExit, match='reads the sources ensembl_ncrna, refseq_rrna of synthetic.decoys'):
        load({'load': {'rRNA-lookalike': 0.1, 'snoRNA-lookalike': 0.1}}, sources)


def test_lookalike_calls_score_the_unchanged_entries_alone():
    """#550: of the look-alike entries unchanged by design, the share a test calls; a designed change and a miRNA no
    look-alike resembles are not scored, an untested entry is not called."""
    import de
    features = [('a', 0.0), ('b', 0.0), ('c', 2.0), ('d', 0.0), ('e', 0.0)]
    fit = {'a': (1.5, 0.001, 0.01), 'b': (0.1, 0.5, 0.9), 'c': (2.0, 0.001, 0.01), 'd': (1.0, 0.001, 0.01), 'e': (None, None, None)}
    results = {(row, test, f): fit[f] if row == 'm' else (0.0, 1.0, 1.0) for row in ('truth', 'm') for test in de.TESTS for f in fit}
    out = de.entry_calls(results, features, ['truth', 'm'], {'a', 'b', 'c', 'e'}, 'lookalike', '.adjusted')
    assert out == {'truth': {t + '_lookalike_calls.adjusted': 0.0 for t in de.TESTS},
                   'm': {t + '_lookalike_calls.adjusted': round(1 / 3, 4) for t in de.TESTS}}
    assert math.isnan(de.entry_calls(results, features, ['m'], set(), 'edited')['m']['voom_edited_calls'])   # none scored
    # #579: an entry no route reports (not a truth miRNA, so unchanged) is in the denominator, uncalled, for every route
    out = de.entry_calls(results, features, ['m'], {'a', 'b', 'c', 'e', 'x'}, 'lookalike')
    assert out['m'] == {t + '_lookalike_calls': 0.25 for t in de.TESTS} and de.entry_targets(features, {'a', 'c', 'x'}) == ['a', 'x']
    # a miRNA designed to change that the DE features leave out (too few truth reads) is no target either
    assert de.entry_targets(features, {'a', 'x', 'y'}, designed={'y'}) == ['a', 'x']


def test_prepare_and_evaluate_with_lookalikes(tmp_path):
    """#550: prepare writes the look-alike windows; a route that counts every look-alike read on the mature it resembles
    has decoy_as_mirna_<class>-lookalike 1 and lookalike_as_mirna 1, the other decoys' pooled share unchanged; by
    MirGeneDB stratum all of it lands on miRBase-only entries here; the report shows the section."""
    project, cmd = genome_project(tmp_path, with_decoys=True, lookalikes=LOOKALIKES)
    bench = project / 'benchmark'
    looks = benchmark.read_tsv(bench / 'lookalikes.tsv')
    assert {r['unit'] for r in looks} == set(LOOKALIKES['load']) and any(r['kind'] == 'sub1' and r['resembles'] == 'MIMAT9000023' for r in looks)
    resembles = {r['read']: r['resembles'].split(',')[0] for r in looks}
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    probes = {r['sample'] for r in truth if r['sample'].startswith('P_decoy_') and r['sample'].split('_')[2].endswith('-lookalike')}
    assert probes == {'P_decoy_{}_1'.format(u) for u in LOOKALIKES['load']}
    # tolerant: the look-alike probe reads counted on the mature each resembles
    table_path = project / 'data/tmp/smallrna/benchmark/tinyrna/tinyrna_counts.tsv'
    lines = table_path.read_text().splitlines()
    samples = lines[0].split('\t')[3:]
    counts = {line.split('\t')[0]: [float(v) for v in line.split('\t')[3:]] for line in lines[1:]}
    expected = collections.defaultdict(lambda: [0.0, 0.0])   # per unit: (reads that resemble a mature, all reads)
    for r in truth:
        if r['sample'] in probes and r['source'] == 'lookalike':
            unit = r['sample'].split('_')[2]
            expected[unit][1] += float(r['count'])
            if resembles[r['sequence']]:   # a modified window two substitutions from every mature resembles none (#577 review)
                expected[unit][0] += float(r['count'])
                row = counts.setdefault(resembles[r['sequence']], [0.0] * len(samples))
                row[samples.index(r['sample'])] += float(r['count'])
    table_path.write_text('\n'.join([lines[0]] + ['{}\tmiRNA\tname-{}\t'.format(i, i) + '\t'.join('{:g}'.format(v) for v in row)
                                                  for i, row in sorted(counts.items())]) + '\n')
    (table_path.parent / 'reference.tsv').write_text('field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t23.1\tx\n'
                                                     'table_sha256\t{}\tx\n'.format(adapters.table_sha256('tinyrna', table_path.parents[1])))
    gff = tmp_path / 'MirGeneDB.gff3'
    gff.write_text('chr1\t.\tmiRNA\t1\t22\t.\t+\t.\tID=Hsa-Mir-X_5p;Alias=MIMAT9999999\n')
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0', '--mirgenedb', str(gff)],
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    for u in LOOKALIKES['load']:
        assert float(table['decoy_as_mirna_' + u][0]) == 0 and float(table['decoy_as_mirna_' + u][1]) == pytest.approx(
            expected[u][0] / expected[u][1], abs=1e-4)
    pooled = sum(v[0] for v in expected.values()) / sum(v[1] for v in expected.values())
    assert float(table['lookalike_as_mirna'][1]) == pytest.approx(pooled, abs=1e-4) == float(table['lookalike_as_mirna_mirbase_only'][1])
    assert table['lookalike_as_mirna_mirgenedb'] == ['0.0', '0.0'] and table['decoy_as_mirna'] == ['0.0', '0.0']
    report = (bench / 'report.md').read_text()
    assert '## Near look-alikes counted as miRNAs' in report and '| snoRNA-lookalike |' in report and 'hsa-miR-T23-5p' in report
    assert 'the matures resembled are' in report
    assert '| tRNA-lookalike |' not in report.split('## Near look-alikes')[0]   # not among the other decoys


# Edited isomiRs (#550)
def site_table(path, sites):
    path.write_text('# test sites\nmature_id\tmirna\tmature\tposition\tsource\n' +
                    ''.join('{}\t{}\t{}\t{}\tdoi:test\n'.format(a, n, m, p) for a, n, p, m in sites))
    return path


def a_sites(mirnas, matures, n):
    """n (accession, name, position, mature) of an A in chosen miRNAs (abundant first, so they are probe-eligible)."""
    chosen = sorted((m for m in mirnas if float(m[MIRNA_INDEX['base_per_million']]) > 0 and not m[MIRNA_INDEX['near_identical']]),
                    key=lambda m: -float(m[MIRNA_INDEX['base_per_million']]))
    out = []
    for m in chosen:
        seq = m[MIRNA_INDEX['sequence']]
        if 'A' in seq[1:8]:
            out.append((m[0], m[1], seq.index('A', 1) + 1, seq))
        if len(out) == n:
            return out
    raise AssertionError('too few chosen miRNAs with an A in the seed')


def test_an_edited_read_keeps_its_mirna_and_every_other_read_is_as_it_was(tmp_path, mirbase):
    """#550: edited reads replace canonical reads of the site miRNAs in place: the FASTQ records are the same but for the
    edited base, every truth row of another miRNA or class is the same, and an edited read keeps its miRNA in the
    truth; the probe sample P_edited_1 holds the carrier and the edited reads; the site table goes to edited_sites.tsv."""
    files, matures = mirbase
    truth0, samples0, mirnas0, out0 = generate(tmp_path / 'without', files)
    sites = a_sites(mirnas0, matures, 2)
    spec = copy.deepcopy(SPEC)
    spec['edited'] = {'sites': 'sites.tsv', 'share': 0.3}
    out1, extra = tmp_path / 'with', {}
    truth1, samples1, mirnas1 = sg.generate(spec, *files, 'hsa-', ADAPTER, 0, lambda s: out1 / '{}_R1.fastq.gz'.format(s), None, extra, sites)
    site_ids = {s[0] for s in sites}
    edited_rows = [t for t in truth1 if t[1] == 'edited']
    assert edited_rows and {t[3] for t in edited_rows} == site_ids and all(t[6] == 0 and t[8].startswith('A-to-I:') for t in edited_rows)
    seq = {m[0]: m[MIRNA_INDEX['sequence']] for m in mirnas1}
    for t in edited_rows:   # its miRNA's canonical read with G at the site
        p = int(t[8].split(':')[1])
        assert t[4] == seq[t[3]][:p - 1] + 'G' + seq[t[3]][p:] and seq[t[3]][p - 1] == 'A'
    # in the mixed samples: the same reads per miRNA and class (edited counted with canonical), every other row unchanged
    mixed = {s[0] for s in samples0 if s[1] == 'mixed'}
    key = lambda t: (t[0], t[3], 'canonical' if t[1] == 'edited' else t[1], t[6])
    total = lambda rows: collections.Counter({key(t): 0 for t in rows}) + collections.Counter(
        {k: sum(t[5] for t in rows if key(t) == k) for k in {key(t) for t in rows}})
    assert total([t for t in truth1 if t[0] in mixed]) == total([t for t in truth0 if t[0] in mixed])
    assert [t for t in truth1 if t[3] not in site_ids and t[0] != 'P_edited_1'] == [t for t in truth0 if t[3] not in site_ids]
    share = sum(t[5] for t in edited_rows if t[0] in mixed) / sum(t[5] for t in truth1 if t[0] in mixed and t[3] in site_ids
                                                                    and t[1] in ('canonical', 'edited') and t[6] == 0)
    assert 0.2 < share < 0.4
    for sample in sorted(mixed):   # the same records but for the edited base
        before, after = fastq_records(out0, sample), fastq_records(out1, sample)
        assert len(before) == len(after) and [(r[0], r[2], r[3]) for r in before] == [(r[0], r[2], r[3]) for r in after]
        changed = [(b[1], a[1]) for b, a in zip(before, after) if b[1] != a[1]]
        assert len(changed) == sum(t[5] for t in edited_rows if t[0] == sample)
        assert all(sum(x != y for x, y in zip(b, a)) == 1 for b, a in changed)
    assert samples1[:len(samples0)] == samples0 and samples1[-1][:4] == ('P_edited_1', 'probe', '', 'edited')
    probe = [t for t in truth1 if t[0] == 'P_edited_1']
    assert {t[1] for t in probe} == {'carrier', 'edited'} and {t[3] for t in probe if t[1] == 'edited'} <= site_ids
    inserts = collections.Counter(r[1][:-len(ADAPTER)] for r in fastq_records(out1, 'P_edited_1'))
    assert inserts == collections.Counter({t[4]: t[5] for t in probe})
    members = {m[0] for m in mirnas1 if 'edited' in m[MIRNA_INDEX['probe_classes']].split(',')}
    assert members and members <= site_ids
    columns, rows = extra['edited_sites.tsv']
    assert {(r[0], r[2]) for r in rows} == {(s[0], s[2]) for s in sites}


def test_edited_share_follows_the_group_and_sites_are_checked(tmp_path, mirbase):
    """The edited share times 2^(group x the group score); a site that is not an A of the mature stops, one whose edited
    read is another miRNA's possible read is left out; the site table needs its columns, a position and a source."""
    files, matures = mirbase
    universe = sg.Universe(*files, 'hsa-')
    rep = 'MIMAT9000030'
    seq = universe.mirnas[rep]['sequence']
    position = seq.index('A') + 1
    reads = sg.Reads(universe, [rep], SPEC, np.random.default_rng(1))
    edit = sg.Edited({'share': 0.2, 'group': 2}, [(rep, 'hsa-miR-T30-5p', position, seq)], universe, reads, 3)
    for score, expected in ((-0.5, 0.1), (0.5, 0.4)):
        parts = edit.split(rep, seq, 100000, score)
        assert sum(k for _, k, c, _ in parts if c == 'edited') / 100000 == pytest.approx(expected, rel=0.05)
        assert sum(k for _, k, _, _ in parts) == 100000
    not_a = next(i for i, b in enumerate(seq) if b != 'A') + 1
    with pytest.raises(ValueError, match='not an A of the mature'):
        sg.Edited({}, [(rep, 'x', not_a, seq)], universe, reads, 3)
    # another release: the table's mature differs from the release's, or is missing, so its sites are left out
    assert sg.Edited({}, [(rep, 'x', position, 'C' + seq), ('MIMAT1', 'y', 2, 'AAA')], universe, reads, 3).left_out == \
        [('x', position, 'mature differs in this release'), ('y', 2, 'mature not in this release')]
    # #577 review: a mature shorter than the minimum read length gives edited reads no route sees
    short = sg.Reads(universe, [rep], SPEC, np.random.default_rng(1))
    short.min_length = len(seq) + 1
    assert sg.Edited({}, [(rep, 'x', position, seq)], universe, short, 3).left_out == [('x', position, 'shorter than the minimum read length')]
    # T3 and T4 differ at one position: T4's base there edited to T3's is T3's mature
    m3, m4 = universe.mirnas['MIMAT9000003']['sequence'], universe.mirnas['MIMAT9000004']['sequence']
    if m4[10] == 'A' and m3[10] == 'G':
        assert sg.Edited({}, [('MIMAT9000004', 'T4', 11, m4)], universe, reads, 3).left_out == [('T4', 11, 'another miRNA\'s read')]
    (tmp_path / 'b.tsv').write_text('a\tb\n')
    with pytest.raises(ValueError, match='columns mature_id, mirna, mature, position, source'):
        sg.read_sites(tmp_path / 'b.tsv')
    assert sg.read_sites(site_table(tmp_path / 'a.tsv', [(rep, 'T30', position, seq)])) == [(rep, 'T30', position, seq)]
    (tmp_path / 'c.tsv').write_text('mature_id\tmirna\tmature\tposition\tsource\nMIMAT1\tx\tAAA\t5\t\n')
    with pytest.raises(ValueError, match='a whole-number position, its mature sequence and a source'):
        sg.read_sites(tmp_path / 'c.tsv')


@pytest.mark.parametrize('name', ['truth.tsv', 'common.tsv', 'isomirs.tsv', 'classes.png', '.classes.new.png'])
def test_an_input_list_named_like_a_written_file_stops(tmp_path, name):
    """#577 review: a site table (or knockout list) named like a file the benchmark writes (truth.tsv by prepare;
    common.tsv and isomirs.tsv only when evaluating) would be overwritten, so the declaration is refused."""
    (tmp_path / name).write_text('mature_id\tmirna\tmature\tposition\tsource\n')
    with pytest.raises(SystemExit, match="'{}', a file the benchmark writes".format(name)):
        benchmark.check_edited({'edited': {'sites': name}}, tmp_path / 'ds.yaml')


def test_prepare_and_evaluate_with_edited_reads(tmp_path):
    """#550: prepare keeps the site table by dataset.yaml and draws the edited reads; evaluate scores the probe class
    `edited` (a route that counts every read on its miRNA recovers it all)."""
    project, cmd = genome_project(tmp_path, edited={'sites': 'sites_hsa.tsv', 'share': 0.2})
    bench = project / 'benchmark'
    assert (bench / 'sites_hsa.tsv').read_text() == (tmp_path / 'sites_hsa.tsv').read_text() and (bench / 'edited_sites.tsv').is_file()
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    assert any(r['class'] == 'edited' and r['sample'].startswith('M') for r in truth)
    result = subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '0'], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['probe_edited'] == ['1.0', '1.0'] and '| edited |' in (bench / 'report.md').read_text()
    # every name prepare and evaluate wrote is reserved, so no input list can take one (#577 review)
    assert {p.name for p in bench.iterdir()} - {'sites_hsa.tsv'} <= benchmark.WRITTEN


def test_site_mirnas_the_draw_left_out_join_as_extra_truth_mirnas(tmp_path, mirbase):
    """#550: a site miRNA that is not drawn joins the truth without a designed change, with an abundance of at least
    the probe floor; its reads follow every other read of a mixed sample (the FASTQ records before them are the same),
    and it is an edited probe miRNA. A carrier (as one with a near-identical relative) is left out."""
    files, matures = mirbase
    truth0, samples0, mirnas0, out0 = generate(tmp_path / 'without', files)
    chosen = {m[0] for m in mirnas0 if float(m[MIRNA_INDEX['base_per_million']]) > 0}
    carriers = {m[0] for m in mirnas0 if 'carrier' in m[MIRNA_INDEX['probe_classes']]}
    universe = sg.Universe(*files, 'hsa-')
    free = [r for r in universe.annotated() if r not in chosen | carriers and not universe.near[r] and 'A' in universe.mirnas[r]['sequence'][1:8]][:2]
    near = next(r for r in sorted(carriers) if 'A' in universe.mirnas[r]['sequence'][1:8])   # a carrier: not addable either
    sites = [(r, universe.mirnas[r]['name'], universe.mirnas[r]['sequence'].index('A', 1) + 1, universe.mirnas[r]['sequence']) for r in free + [near]]
    spec = copy.deepcopy(SPEC)
    spec['edited'] = {'sites': 'sites.tsv', 'share': 0.3}
    out1, extra = tmp_path / 'with', {}
    truth1, samples1, mirnas1 = sg.generate(spec, *files, 'hsa-', ADAPTER, 0, lambda s: out1 / '{}_R1.fastq.gz'.format(s), None, extra, sites)
    mixed = [s[0] for s in samples0 if s[1] == 'mixed']
    assert [t for t in truth1 if t[3] not in free and t[0] != 'P_edited_1'] == truth0
    for sample in mixed:
        before, after = fastq_records(out0, sample), fastq_records(out1, sample)
        assert after[:len(before)] == before and len(after) - len(before) == sum(t[5] for t in truth1 if t[0] == sample and t[3] in free)
    assert {t[3] for t in truth1 if t[0] in mixed and t[1] == 'edited'} == set(free)
    rows = {m[0]: m for m in mirnas1}
    for r in free:
        assert rows[r][MIRNA_INDEX['probe_classes']].split(',')[:2] == ['extra', 'edited']
        assert float(rows[r][MIRNA_INDEX['base_per_million']]) >= sg.FLOOR and rows[r][MIRNA_INDEX['log2fc']] == 0.0
    assert 'edited' not in rows[near][MIRNA_INDEX['probe_classes']] and [m for m in mirnas1 if m[0] not in free] == mirnas0
    assert samples1[:len(samples0)] == [s[:5] + (s[5] + sum(t[5] for t in truth1 if t[0] == s[0] and t[3] in free),) + s[6:] for s in samples0]
    states = {(r[0], r[4]) for r in extra['edited_sites.tsv'][1]}
    assert {(r, 'extra, probe') for r in free} <= states and ('', 'left out: not drawn and not addable') in states


# Differential isomiR usage (#567)
USAGE = {'fraction': 0.3, 'log_odds': [1.1, 1.6], 'alpha': 50, 'min_share': 0.03}


def usage_design(files, usage=USAGE, mirnas=80):
    """(universe, chosen, loadings, Reads, Usage) as generate draws them, on a fake miRBase of more miRNAs than SPEC's."""
    spec = dict(copy.deepcopy(SPEC), mirnas=mirnas, usage=usage)
    rng = np.random.default_rng(spec['seed'])
    u = sg.Universe(*files, 'hsa-')
    chosen, base, _, _ = sg.choose(u, spec, rng)
    _, loadings = sg.structure(chosen, base, u, spec, spec['groups'], rng)
    reads = sg.Reads(u, chosen, spec, np.random.default_rng(np.random.SeedSequence(spec['seed'], spawn_key=(4,))))
    return u, chosen, loadings, reads, sg.Usage(usage, chosen, reads, spec['seed'])


def test_usage_changes_one_class_odds_independently_of_the_abundance_design(tmp_path):
    """#567: a share `fraction` of the truth miRNAs, drawn apart from the group design's changes (all four categories
    occur), change one class's odds in the second group by exp(delta): a class other than the largest with a share of at
    least min_share; the other classes keep their ratios; the other miRNAs keep their shares. usage.tsv's rows are the
    draws; the design does not depend on the precision; each miRNA's precision is alpha x exp(alpha_sd_log x z), one z
    per miRNA whatever alpha_sd_log, 0 giving one precision for all; too few miRNAs with an eligible class stop."""
    files, _ = fake_mirbase(tmp_path / 'mirbase', n=120)
    u, chosen, loadings, reads, usage = usage_design(files)
    assert len(usage.changed) == round(USAGE['fraction'] * len(chosen)) == 24
    for r in chosen:
        a, b = usage.a[r], usage.b[r]
        assert a is reads.shares[r] and b.sum() == pytest.approx(1) and set(np.nonzero(b)[0]) == set(np.nonzero(a)[0])
        if r not in usage.changed:
            assert np.array_equal(a, b)
            continue
        k, delta = usage.changed[r]
        assert abs(delta) in USAGE['log_odds'] and a[k] >= USAGE['min_share'] and k != int(np.argmax(a))
        assert (b[k] / (1 - b[k])) / (a[k] / (1 - a[k])) == pytest.approx(math.exp(delta), rel=1e-9)
        others = [b[c] / a[c] for c in np.nonzero(a)[0] if c != k]
        assert others and all(v == pytest.approx(others[0], rel=1e-9) for v in others)
    assert {d > 0 for _, d in usage.changed.values()} == {True, False}
    rows = [dict(zip(sg.USAGE_COLUMNS, row)) for row in usage.table({r: m['name'] for r, m in u.mirnas.items()}, loadings, ['control', 'case'])]
    assert sorted(row['mature_id'] for row in rows) == sorted(chosen)
    categories = collections.Counter(row['category'] for row in rows)
    assert set(categories) == {'neither', 'abundance', 'usage', 'both'} and categories['usage'] + categories['both'] == 24
    for row in rows:
        r = row['mature_id']
        assert row['log2fc'] == loadings[r][0] and row['usage'] == int(r in usage.changed) and row['alpha'] == usage.alpha[r] == 50
        assert row['category'] == {(0, 0): 'neither', (1, 0): 'abundance', (0, 1): 'usage', (1, 1): 'both'}[(int(row['log2fc'] != 0), row['usage'])]
        assert (row['class'], row['log_odds']) == ((sg.READ_CLASSES[usage.changed[r][0]], usage.changed[r][1]) if row['usage'] else ('', 0.0))
        assert (row['group_a'], row['group_b']) == ('control', 'case')
        for c, (sa, sb) in zip(sg.READ_CLASSES, zip(usage.a[r], usage.b[r])):
            assert row['share_a_' + c] == pytest.approx(sa, rel=1e-5) and row['share_b_' + c] == pytest.approx(sb, rel=1e-5)
    # a scenario that changes the precision keeps the design (another stream); fraction 0 changes none
    spread, half = (usage_design(files, dict(USAGE, alpha=500, alpha_sd_log=sd))[4] for sd in (1.0, 0.5))
    assert spread.changed == half.changed == usage.changed
    z = np.array([math.log(spread.alpha[r] / 500) for r in chosen])   # lognormal around the median, the same z at each SD
    assert 0.75 < z.std() < 1.25 and abs(float(np.median(z))) < 0.35 and np.allclose(z / 2, [math.log(half.alpha[r] / 500) for r in chosen])
    rows = {row[0]: dict(zip(sg.USAGE_COLUMNS, row)) for row in spread.table({r: m['name'] for r, m in u.mirnas.items()}, loadings, ['a', 'b'])}
    assert all(rows[r]['alpha'] == pytest.approx(spread.alpha[r], rel=1e-5) for r in chosen)
    assert usage_design(files, dict(USAGE, fraction=0))[4].changed == {}
    with pytest.raises(ValueError, match='fewer than the 24 that fraction 0.3 asks for'):
        usage_design(files, dict(USAGE, min_share=0.5))


def test_per_sample_shares_vary_around_the_group_shares_with_each_mirnas_precision(tmp_path):
    """#567: a mixed sample's class shares are Dirichlet around its group's mean shares: over many draws their mean is
    the group's shares and their variance share (1 - share) / (alpha_i + 1), alpha_i the miRNA's precision; a class the
    miRNA lacks stays empty."""
    files, _ = fake_mirbase(tmp_path / 'mirbase', n=120)
    _, chosen, _, _, usage = usage_design(files, dict(USAGE, alpha=30, alpha_sd_log=0.5))
    picked = sorted(usage.changed)[:4] + [r for r in chosen if r not in usage.changed][:4]
    ratios = []
    for r in picked:
        for second, mean in ((False, usage.a[r]), (True, usage.b[r])):
            draws = np.array([usage.draw(r, second) for _ in range(3000)])
            assert np.allclose(draws.sum(axis=1), 1) and not draws[:, mean == 0].any()
            assert np.allclose(draws.mean(axis=0), mean, atol=0.008)
            for c in np.nonzero(mean >= 0.02)[0]:
                ratios.append(draws[:, c].var() / (mean[c] * (1 - mean[c]) / (usage.alpha[r] + 1)))
    assert len(ratios) > 20 and 0.9 < float(np.mean(ratios)) < 1.1 and 0.75 < min(ratios) and max(ratios) < 1.3


def test_usage_leaves_everything_but_the_mixed_samples_class_splits_as_it_was(tmp_path, mirbase, monkeypatch):
    """#567: with `usage`, the miRNAs, samples, probe samples (FASTQ record for record), the extra site miRNAs' reads per
    class, the random reads, decoys and look-alikes (their records too) and every miRNA's total in each mixed sample are
    the same; only the drawn truth miRNAs' class splits in the mixed samples change, each sample's drawn around its
    group's shares (Usage.draw), and usage.tsv is written. Without `usage` the output is the one before #567 (shown at
    the change by generating with both)."""
    files, matures = mirbase
    _, _, mirnas0, _ = generate(tmp_path / 'plain', files)
    chosen = {m[0] for m in mirnas0 if float(m[MIRNA_INDEX['base_per_million']]) > 0}
    carriers = {m[0] for m in mirnas0 if 'carrier' in m[MIRNA_INDEX['probe_classes']]}
    u = sg.Universe(*files, 'hsa-')
    free = [r for r in u.annotated() if r not in chosen | carriers and not u.near[r] and 'A' in u.mirnas[r]['sequence'][1:8]][:2]
    sites = a_sites(mirnas0, matures, 2) + [(r, u.mirnas[r]['name'], u.mirnas[r]['sequence'].index('A', 1) + 1, u.mirnas[r]['sequence']) for r in free]
    sources = fake_decoy_sources(tmp_path / 'src', matures, lookalikes=True)
    spec0 = lookalike_spec()
    spec0['edited'] = {'sites': 'sites.tsv', 'share': 0.3}
    spec1 = dict(copy.deepcopy(spec0), usage=dict(USAGE, fraction=0.25))
    calls = []
    draw = sg.Usage.draw
    monkeypatch.setattr(sg.Usage, 'draw', lambda self, r, second: calls.append((r, second)) or draw(self, r, second))
    runs = {}
    for name, spec in (('without', spec0), ('with', spec1)):
        out, tables = tmp_path / name, {}
        truth, samples, mirnas = sg.generate(spec, *files, 'hsa-', ADAPTER, 4, lambda s: out / '{}_R1.fastq.gz'.format(s), sources, tables, sites)
        runs[name] = (truth, samples, mirnas, tables, out)
    (truth0, samples0, mirnas0, tables0, out0), (truth1, samples1, mirnas1, tables1, out1) = runs['without'], runs['with']
    assert mirnas1 == mirnas0 and samples1 == samples0 and set(free) <= {m[0] for m in mirnas1}
    assert 'usage.tsv' not in tables0 and {n: t for n, t in tables1.items() if n != 'usage.tsv'} == tables0
    mixed = [s[0] for s in samples0 if s[1] == 'mixed']
    groups = {s[0]: s[2] for s in samples0}
    n = len(chosen)   # a draw per mixed sample (in order) and drawn truth miRNA, around the second group's shares in the case samples
    assert len(calls) == len(mixed) * n and all({r for r, _ in calls[i * n:(i + 1) * n]} == chosen and
                                                {second for _, second in calls[i * n:(i + 1) * n]} == {groups[s] == 'case'} for i, s in enumerate(mixed))
    for sample, *_ in samples0:
        if sample not in mixed:   # every other sample as it was, record for record
            assert [t for t in truth1 if t[0] == sample] == [t for t in truth0 if t[0] == sample] and \
                fastq_records(out1, sample) == fastq_records(out0, sample), sample
    total = lambda truth, key: collections.Counter({k: 0 for k in map(key, truth)}) + collections.Counter(
        {k: sum(t[5] for t in truth if key(t) == k) for k in {key(t) for t in truth}})
    in_mixed = lambda truth: [t for t in truth if t[0] in mixed]
    assert total(in_mixed(truth1), lambda t: (t[0], t[3])) == total(in_mixed(truth0), lambda t: (t[0], t[3]))
    by_class = lambda t: (t[0], t[3], 'canonical' if t[1] == 'edited' else t[1])
    assert total([t for t in in_mixed(truth1) if t[3] in free], by_class) == total([t for t in in_mixed(truth0) if t[3] in free], by_class)
    assert total([t for t in in_mixed(truth1) if t[3] in chosen], by_class) != total([t for t in in_mixed(truth0) if t[3] in chosen], by_class)
    other = lambda truth: [t for t in in_mixed(truth) if not t[3]]   # random reads, decoys and look-alikes
    assert other(truth1) == other(truth0) and any(t[1] == 'random' for t in other(truth0)) and any(t[7] == 'lookalike' for t in other(truth0))
    for sample in mixed:   # the decoys' and look-alikes' records, before the extra miRNAs' reads, are the same
        extras = sum(t[5] for t in truth0 if t[0] == sample and t[3] in free)
        decoy = sum(t[5] for t in other(truth0) if t[0] == sample and t[1] != 'random')
        before, after = fastq_records(out0, sample), fastq_records(out1, sample)
        assert len(before) == len(after) and after[len(after) - extras - decoy:len(after) - extras] == before[len(before) - extras - decoy:len(before) - extras]
    columns, rows = tables1['usage.tsv']
    assert columns == sg.USAGE_COLUMNS and sorted(row[0] for row in rows) == sorted(chosen)   # the drawn truth miRNAs, no extra
    assert collections.Counter(row[3] for row in rows) == {1: 4, 0: len(chosen) - 4}


def test_usage_declaration_is_checked_and_prepare_writes_its_truth(tmp_path):
    """#567: bad `synthetic.usage` values stop the declaration's load (and the generator), an integer beyond the float
    range and a log odds ratio above 20 among them (#676 review); the shipped scenario keeps its base's design; `prepare`
    writes usage.tsv, which only a declaration with `usage` writes (reserved there)."""
    def load(usage, mode='genome'):
        synthetic = dict(copy.deepcopy(SPEC), usage=usage, mode=mode)
        spec = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER, 'methods': ['tinyrna'],
                'data': 'd', 'synthetic': synthetic, 'reference': 'r',
                'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a', 'hairpin': {'url': 'u', 'sha256': 'b'}, 'gff': {'url': 'u', 'sha256': 'c'}}}
        path = tmp_path / 'd.yaml'
        path.write_text(yaml.safe_dump(spec))
        return benchmark.load_dataset(path)
    assert load({'fraction': 0.1, 'log_odds': [1]})['synthetic']['usage'] == {'fraction': 0.1, 'log_odds': [1]}   # defaults at use
    assert sg.usage_settings({'fraction': 0.1, 'log_odds': [1]}) == {'fraction': 0.1, 'log_odds': [1], 'alpha': 300, 'alpha_sd_log': 0, 'min_share': 0.05}
    good = {'fraction': 0.1, 'log_odds': [0.7, 1.1]}
    for usage, message in ((None, 'synthetic.usage takes fraction and log_odds'), ({'log_odds': [1]}, 'synthetic.usage takes'),
                           (dict(good, sigma=1), 'synthetic.usage takes'), (dict(good, fraction=1.5), 'usage.fraction must be a share'),
                           (dict(good, fraction=-0.1), 'usage.fraction'), (dict(good, fraction=True), 'usage.fraction'),
                           (dict(good, log_odds=[]), 'usage.log_odds must list'), (dict(good, log_odds=1.1), 'usage.log_odds'),
                           (dict(good, log_odds=['big']), 'usage.log_odds'), (dict(good, log_odds=[0.7, 0]), 'usage.log_odds'),
                           (dict(good, log_odds=[-1]), 'usage.log_odds'), (dict(good, alpha=0), 'usage.alpha must be a number above 0'),
                           (dict(good, alpha=-5), 'usage.alpha'), (dict(good, alpha=float('inf')), 'usage.alpha'), (dict(good, alpha='high'), 'usage.alpha'),
                           (dict(good, alpha_sd_log=-0.1), 'usage.alpha_sd_log must be a number of at least 0'),
                           (dict(good, alpha_sd_log=float('nan')), 'usage.alpha_sd_log'), (dict(good, alpha_sd_log=None), 'usage.alpha_sd_log'),
                           (dict(good, precision=300), 'synthetic.usage takes'), (dict(good, min_share=1), 'usage.min_share must be a share'),
                           (dict(good, min_share=-0.1), 'usage.min_share'), (dict(good, log_odds=[1000]), 'above 0 and at most 20'),
                           (dict(good, log_odds=[0.7, 20.5]), 'usage.log_odds'), (dict(good, fraction=10 ** 309), 'usage.fraction'),
                           (dict(good, log_odds=[10 ** 309]), 'usage.log_odds'), (dict(good, alpha=10 ** 309), 'usage.alpha must be'),
                           (dict(good, alpha_sd_log=10 ** 309), 'usage.alpha_sd_log'), (dict(good, min_share=10 ** 309), 'usage.min_share')):
        with pytest.raises(SystemExit, match=re.escape(message)):
            load(usage)
        with pytest.raises(ValueError, match=re.escape(message)):
            sg.usage_settings(usage)
    with pytest.raises(SystemExit, match='synthetic.usage is for the genome-wide synthetic dataset'):
        load(good, mode='reduced')
    assert load(dict(good, log_odds=[20]))['synthetic']['usage']['log_odds'] == [20]   # the largest change allowed
    base, scenario = (benchmark.load_dataset(BENCH / 'datasets/{}.yaml'.format(n)) for n in ('synthetic_hsa_genome', 'synthetic_hsa_genome_usage'))
    assert scenario['synthetic']['usage'] == {'fraction': 0.15, 'log_odds': [0.7, 1.1, 1.6], 'alpha': 300, 'alpha_sd_log': 1.0, 'min_share': 0.05}
    assert {k: v for k, v in scenario['synthetic'].items() if k != 'usage'} == base['synthetic'] and 'usage' not in base['synthetic']
    project, _ = genome_project(tmp_path / 'p', usage=dict(USAGE, fraction=0.25))
    bench = project / 'benchmark'
    rows = benchmark.read_tsv(bench / 'usage.tsv')
    assert (bench / 'usage.tsv').read_text().split('\n', 1)[0] == '\t'.join(sg.USAGE_COLUMNS) and len(rows) == SPEC['mirnas']
    assert sum(row['usage'] == '1' for row in rows) == 4 and yaml.safe_load((bench / 'dataset.yaml').read_text())['synthetic']['usage']['fraction'] == 0.25
    assert {p.name for p in bench.iterdir()} <= benchmark.WRITTEN | {sg.USAGE_FILE} and sg.USAGE_FILE not in benchmark.WRITTEN


def test_usage_tsv_is_reserved_only_in_a_declaration_with_usage(tmp_path):
    """#676 review: an edited-site table named usage.tsv is still a valid input of a declaration (or a project prepared
    before #567) without `usage`; with `usage`, whose truth takes that name, it stops."""
    site_table(tmp_path / 'usage.tsv', [('MIMAT9000030', 'hsa-miR-T30-5p', 2, 'CAGT')])
    def load(**synthetic):
        spec = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER, 'methods': ['tinyrna'],
                'data': 'd', 'synthetic': dict(copy.deepcopy(SPEC), edited={'sites': 'usage.tsv', 'share': 0.1}, **synthetic),
                'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a', 'hairpin': {'url': 'u', 'sha256': 'b'}, 'gff': {'url': 'u', 'sha256': 'c'}}}
        (tmp_path / 'd.yaml').write_text(yaml.safe_dump(spec))
        return benchmark.load_dataset(tmp_path / 'd.yaml')
    assert load()['synthetic']['edited']['sites'] == 'usage.tsv'
    with pytest.raises(SystemExit, match=re.escape("synthetic.edited.sites is 'usage.tsv', a file the benchmark writes")):
        load(usage={'fraction': 0.1, 'log_odds': [1]})


def test_usage_precisions_and_changes_that_a_draw_cannot_take_stop(tmp_path):
    """#676 review: a precision above 1e300 (alpha_sd_log 1000), one whose concentrations fall below the smallest normal
    float (the smallest alpha), and a change that leaves a class without a positive share stop before any share is drawn,
    each naming its setting; valid settings compute as before (the shares, and the precisions with alpha_sd_log 0)."""
    files, _ = fake_mirbase(tmp_path / 'mirbase', n=120)
    with pytest.raises(ValueError, match=r'synthetic.usage.alpha 50 and alpha_sd_log 1000 give MIMAT\d+ a precision of exp\('):
        usage_design(files, dict(USAGE, alpha_sd_log=1000))
    with pytest.raises(ValueError, match=r'synthetic.usage.alpha and alpha_sd_log give MIMAT\d+ a precision of 4.94066e-324, .* Dirichlet concentration'):
        usage_design(files, dict(USAGE, alpha=5e-324))
    assert sg.precision(1e-300, 1.0, 720.0, 'r') == pytest.approx(math.exp(math.log(1e-300) + 720))   # exp(720) alone overflows
    shares = np.array([0.5, 0.5, 1e-320])
    with pytest.raises(ValueError, match='synthetic.usage.log_odds: a change of 20 in class 3p_trim_1 leaves a class of r1 without a positive share'):
        sg.odds_changed(shares, 1, 20, 'r1')
    for delta in (-20, -1.1, 0.7, 1.6):   # computed as before the review, bit for bit
        old = shares.copy()
        old[1] *= math.exp(delta)
        assert np.array_equal(sg.odds_changed(shares, 1, delta), old / old.sum())
    usage = usage_design(files, dict(USAGE, alpha=1e-10, alpha_sd_log=0.5))[4]   # small but drawable
    assert all(usage.draw(r, True).sum() == pytest.approx(1) for r in usage.chosen)


def fake_de_outputs(bench, folder, formula, rows, fit):
    """de.smk's outputs for a set, every feature of its counts fitted by fit(row, feature) -> (log2fc, p, padj)."""
    import de
    base = bench / 'de' / folder
    texts = {name: (base / 'input' / name).read_text() for name in de.INPUTS + (de.FILTER_SIZES,) if (base / 'input' / name).is_file()}
    features = sorted({line.split('\t')[1] for line in texts['counts.tsv'].splitlines()[1:]})
    table = '\n'.join(['\t'.join(de.RESULT_HEADER)] + ['\t'.join([row, test, i] + [str(v) for v in fit(row, i)])
                                                     for row in rows for test in de.TESTS for i in features]) + '\n'
    (base / 'results.tsv').write_text(table)
    record = {'md5_' + Path(name).stem: de.md5(text) for name, text in texts.items()}
    record.update(md5_script=de.md5(de.SCRIPT.read_bytes()), md5_results=de.md5(table), R='R version 4.5.3', edgeR='4.10.7',
                  limma='3.68.5', formula=formula, min_mean='10', edger='exact test', edger_glm='GLM test', voom='voom')
    fields = dict(line.split('\t', 1) for line in texts['model.tsv'].splitlines()[1:])
    record.update(normalisation='{} factors (calcNormFactors) on the library sizes'.format(de.NORMALISATIONS[fields['normalisation']])
                  if 'normalisation' in fields else 'none: the library sizes as given',
                  filter='filterByExpr(design = model, min.count = {}) on the library sizes'.format(fields['min_count']) if 'filter' in fields else 'none')
    (base / 'record.tsv').write_text('field\tvalue\n' + ''.join('{}\t{}\n'.format(k, v) for k, v in record.items()))


def test_lookalike_de_targets_are_the_windows_that_reach_the_mixed_samples():
    """#577, #579 reviews: only a window whose reads the mixed samples' truth holds is a reason for a call; a window
    drawn only into a probe sample, or not at all (no load, weight 0, low depth), is not."""
    looks = [{'unit': 'rRNA-lookalike', 'read': 'AAAA', 'resembles': 'MIMAT1,MIMAT2'},
             {'unit': 'rRNA-lookalike', 'read': 'CCCC', 'resembles': 'MIMAT3'},
             {'unit': 'tRNA-lookalike', 'read': 'GGGG', 'resembles': 'MIMAT4'},
             {'unit': 'snoRNA-lookalike', 'read': 'TTTT', 'resembles': ''}]
    samples = [{'sample': 'M1', 'kind': 'mixed'}, {'sample': 'P_decoy_tRNA-lookalike_1', 'kind': 'decoy'}]
    truth = [{'sample': 'M1', 'source': 'lookalike', 'sequence': 'AAAA', 'count': '3'},
             {'sample': 'M1', 'source': 'lookalike', 'sequence': 'TTTT', 'count': '3'},
             {'sample': 'M1', 'source': 'lookalike', 'sequence': 'CCCA', 'count': '1'},   # an error read of CCCC
             {'sample': 'P_decoy_tRNA-lookalike_1', 'source': 'lookalike', 'sequence': 'GGGG', 'count': '9'},
             {'sample': 'M1', 'source': 'mirbase', 'sequence': 'CCCC', 'count': '5'},
             {'sample': 'M1', 'source': 'lookalike', 'sequence': 'GGGG', 'count': '2', 'errors': '1'}]   # an error read equal to an undrawn window
    assert benchmark.lookalike_targets(looks, truth, samples) == {'MIMAT1', 'MIMAT2'}
    assert benchmark.lookalike_targets(looks, [], samples) == set()
    # a truth table prepared before #550 has no source column: no catalogue, no scan; with one, its rows are not look-alikes
    old = [{k: v for k, v in r.items() if k != 'source'} for r in truth]
    assert benchmark.lookalike_targets([], old, samples) == set() and benchmark.lookalike_targets(looks, old, samples) == set()


def test_a_lookalike_unit_without_lookalike_reads_is_on_neither_side_of_the_pooled_score():
    """#579: a unit whose probe samples hold no look-alike read (carrier exclusion removed every window) adds no
    control-subtracted reads to the pooled score either."""
    scored = {'rRNA-lookalike': (0.1, 100.0, {'m1': 10.0}, {'m1': 10.0}),
              'tRNA-lookalike': (float('nan'), 0.0, {'m2': 7.0}, {'m2': 7.0, 'm3': -2.0})}
    assert benchmark.lookalike_pooled(scored, ['rRNA-lookalike', 'tRNA-lookalike']) == {'lookalike_as_mirna': 0.1}
    strata = benchmark.lookalike_pooled(scored, ['tRNA-lookalike'], lambda i: 'high')
    assert all(math.isnan(v) for v in strata.values())
    # nor to the report's ranking of the miRNAs with the most look-alike reads (#581 review)
    looks = [{'unit': 'rRNA-lookalike', 'read': 'AAAA', 'resembles': 'm1'}, {'unit': 'tRNA-lookalike', 'read': 'CCCC', 'resembles': 'm2'}]
    scores = {'truth': {u: (float('nan'), v[1], {}, {}) for u, v in scored.items()}, 'r': scored}
    lines = benchmark.lookalike_lines(list(scored), looks, scores, [], ['r'], {'r': {}}, None, str, '{:.2f}'.format)
    assert [line for line in lines if line.startswith('- r:')] == ['- r: m1 10']


@pytest.mark.parametrize('extra', [(), ('--no-probes',)])
def test_de_scores_calls_on_lookalike_entries_and_edited_site_mirnas(tmp_path, extra):
    """#550: with DE fits, `<test>_lookalike_calls` and `<test>_edited_calls` reach metrics.tsv, the report's table and
    de.md: a route whose tests call every resembled mature and site miRNA has 1 (of those unchanged by design), the
    truth 0. Also for a project of the mixed samples alone (--no-probes, #577 review), whose mixed samples carry
    look-alike reads."""
    import de
    project, cmd = genome_project(tmp_path, {}, with_decoys=True, lookalikes=LOOKALIKES, edited={'sites': 'sites_hsa.tsv', 'share': 0.2},
                                  extra=extra)
    bench = project / 'benchmark'
    looks = benchmark.read_tsv(bench / 'lookalikes.tsv')
    resembles = {r['read']: r['resembles'].split(',')[0] for r in looks}
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    # tolerant: every look-alike read counted on the mature it resembles (errors aside), in every sample
    table_path = project / 'data/tmp/smallrna/benchmark/tinyrna/tinyrna_counts.tsv'
    lines = table_path.read_text().splitlines()
    samples = lines[0].split('\t')[3:]
    counts = {line.split('\t')[0]: [float(v) for v in line.split('\t')[3:]] for line in lines[1:]}
    for r in truth:
        if r['source'] == 'lookalike' and r['sequence'] in resembles:
            row = counts.setdefault(resembles[r['sequence']], [0.0] * len(samples))
            row[samples.index(r['sample'])] += float(r['count'])
    table_path.write_text('\n'.join([lines[0]] + ['{}\tmiRNA\tname-{}\t'.format(i, i) + '\t'.join('{:g}'.format(v) for v in row)
                                                  for i, row in sorted(counts.items())]) + '\n')
    (table_path.parent / 'reference.tsv').write_text('field\tvalue\tsource\nmirna_database\tmirbase\tx\nmirna_release\t23.1\tx\n'
                                                     'table_sha256\t{}\tx\n'.format(adapters.table_sha256('tinyrna', table_path.parents[1])))
    evaluate = lambda *args: subprocess.run(cmd + ['evaluate', '--project', str(project), '--bootstrap', '5', *args],
                                            capture_output=True, text=True, timeout=180)
    result = evaluate()
    assert result.returncode == 0, result.stderr
    mirnas = {row['mature_id']: row for row in benchmark.read_tsv(bench / 'mirnas.tsv')}
    entries = set(resembles.values()) | {r['mature_id'] for r in benchmark.read_tsv(bench / 'edited_sites.tsv') if r['mature_id']}
    fit = lambda row, i: (2.0, 0.001, 0.01) if row == 'tinyrna' and i in entries else \
        (float(mirnas[i]['log2fc']), 0.001, 0.01) if mirnas.get(i, {}).get('de') == '1' else (0.05, 0.5, 0.9)
    fake_de_outputs(bench, '', '~group', ['truth', 'tinyrna'], fit)
    fake_de_outputs(bench, 'adjusted/nuisance', '~nuisance + group', ['truth', 'tinyrna'], fit)
    for arm in de.PRESET_ARMS:
        fake_de_outputs(bench, 'arm/' + arm, '~group', ['truth', 'tinyrna'], fit)
    result = evaluate('--de')
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    for kind in ('lookalike', 'edited'):
        for test in de.TESTS:
            assert table['{}_{}_calls'.format(test, kind)] == ['0.0', '1.0'] and table['{}_{}_calls.adjusted'.format(test, kind)] == ['0.0', '1.0']
    report = (bench / 'report.md').read_text()
    assert '| voom_lookalike_calls | 0.0 | 1.0 |' in report and '| voom_edited_calls | 0.0 | 1.0 |' in report
    assert '`<test>_lookalike_calls` (#550)' in (bench / 'de.md').read_text() and '`<test>_edited_calls` (#550)' in (bench / 'de.md').read_text()
