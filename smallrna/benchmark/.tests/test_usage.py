"""The benchmark's differential isomiR usage step (#567, usage.py): the samples' groups prepare writes for a usage
declaration, the step's inputs evaluate writes, usage.smk's plan, the records that bind its results to the inputs and
code (usage.stale) and the scores (usage.score, evaluate --usage). de.R itself is production's, tested there; the
columns and statuses read from it are checked in test_production_agreement.py."""
import copy
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
BENCH = ROOT / 'smallrna/benchmark'
sys.path.insert(0, str(BENCH))
import benchmark  # noqa: E402
import evaluation  # noqa: E402
import synthetic_genome as sg  # noqa: E402
import usage  # noqa: E402
from test_benchmark import de_snakemake, evaluate_cmd, write  # noqa: E402
from test_synthetic_genome import ADAPTER, SPEC, USAGE, genome_project  # noqa: E402

FIELDS = usage.model_fields(yaml.safe_load(usage.DEFAULTS.read_text()), 'control')


def test_prepare_writes_the_groups_only_for_a_usage_declaration(tmp_path):
    """The mixed samples' group and the probe samples' `probe` as Sample_Group, in the sample table and the config;
    without `usage` the sample table and the config's samples are as before (#567)."""
    project, _ = genome_project(tmp_path / 'usage', usage=USAGE)
    samples = benchmark.read_tsv(project / 'benchmark/samples.tsv')
    expected = {s['sample']: s['group'] if s['kind'] == 'mixed' else usage.PROBE_GROUP for s in samples}
    assert {s['group'] for s in samples if s['kind'] == 'mixed'} == {'control', 'case'} and usage.PROBE_GROUP in expected.values()
    lines = (project / 'pep/sample_table.csv').read_text().splitlines()
    assert lines[0] == 'sample_name,R1,paired_end,Sample_Group'
    assert {line.split(',')[0]: line.split(',')[-1] for line in lines[1:]} == expected
    config = yaml.safe_load((project / 'config.yaml').read_text())
    assert {s: v['Sample_Group'] for s, v in config['samples'].items()} == expected

    plain, _ = genome_project(tmp_path / 'plain')
    config = yaml.safe_load((plain / 'config.yaml').read_text())
    assert not any('Sample_Group' in v for v in config['samples'].values())
    assert (plain / 'pep/sample_table.csv').read_text() == 'sample_name,R1,paired_end\n' + ''.join(
        '{},{},0\n'.format(s, v['R1']) for s, v in config['samples'].items())
    result = evaluate_cmd(plain, '--bootstrap', '0', '--usage')   # nothing to score there
    assert result.returncode != 0 and 'is for a genome-wide synthetic dataset that declares synthetic.usage' in result.stderr


def load(tmp_path, groups, with_usage=True):
    synthetic = dict(copy.deepcopy(SPEC), groups=groups, **({'usage': copy.deepcopy(USAGE)} if with_usage else {}))
    spec = {'name': 'g', 'kind': 'synthetic', 'organism': 'homo_sapiens', 'libprepkit': 'k', 'adapter': ADAPTER, 'methods': ['unitas'],
            'data': 'd', 'synthetic': synthetic, 'reference': 'r',
            'mirbase': {'release': '23.1', 'url': 'u', 'sha256': 'a', 'hairpin': {'url': 'u', 'sha256': 'b'}, 'gff': {'url': 'u', 'sha256': 'c'}}}
    path = tmp_path / 'd.yaml'
    path.write_text(yaml.safe_dump(spec, sort_keys=False))
    return benchmark.load_dataset(path)


def test_a_usage_declarations_groups_are_sample_group_values(tmp_path):
    """Each group becomes a Sample_Group value and the first the model's reference level: no `probe` (the probe samples'),
    nothing de.R would not take as a level; without `usage` nothing changes."""
    assert load(tmp_path, {'control': 3, 'case.2': 3})['synthetic']['groups'] == {'control': 3, 'case.2': 3}
    for groups in ({'probe': 3, 'case': 3}, {'control': 3, 'a case': 3}, {'control': 3, 'case/2': 3}):
        with pytest.raises(SystemExit, match='with synthetic.usage, the groups are the samples\' Sample_Group'):
            load(tmp_path, groups)
    assert load(tmp_path, {'probe': 3, 'case': 3}, with_usage=False)['synthetic']['groups'] == {'probe': 3, 'case': 3}
    # an unquoted number is no text: it stops, named, rather than being converted (#687 review)
    with pytest.raises(SystemExit, match=re.escape("synthetic.groups has 1 (int); quote them")):
        load(tmp_path, {1: 3, 'case': 3})
    assert load(tmp_path, {'1': 3, 'case': 3})['synthetic']['groups'] == {'1': 3, 'case': 3}


TRUTH_ROWS = [dict(zip(('mature_id', 'mature_name', 'category', 'class', 'log_odds'), row), group_a='control', group_b='case') for row in (
    ('MIMAT1', 'miR-a', 'neither', '', '0'), ('MIMAT2', 'miR-b', 'neither', '', '0'), ('MIMAT3', 'miR-c', 'abundance', '', '0'),
    ('MIMAT4', 'miR-d', 'abundance', '', '0'), ('MIMAT5', 'miR-e', 'usage', '3p_add_A', '0.7'), ('MIMAT6', 'miR-f', 'usage', '3p_trim_1', '-1.1'),
    ('MIMAT7', 'miR-g', 'both', '5p_shift', '1.1'), ('MIMAT8', 'miR-h', 'both', '3p_add_U', '0.7'))]


def parents_text(rows, contrast='Sample_Groupcase-Sample_Groupcontrol'):
    """parents.tsv as de.R writes it: (parent, status, P.Value, adj.P.Val, significant) per row."""
    lines = ['\t'.join(usage.PARENT_COLUMNS)]
    for parent, status, p, adj, significant in rows:
        tested = status == usage.TESTED
        lines.append('\t'.join([contrast, parent, status, '2' if tested else '0', p, adj, significant, 'c|' + parent if tested else 'NA', '0.5' if tested else 'NA']))
    return '\n'.join(lines) + '\n'


PARENTS = [('a', 'tested', '0.01', '0.04', 'TRUE'), ('b', 'tested', '0.5', '0.6', 'FALSE'), ('c', 'tested', '0.03', '0.08', 'FALSE'),
           ('d', 'not testable: one component kept', 'NA', 'NA', 'NA'), ('e', 'tested', '0.001', '0.008', 'TRUE'),
           ('f', 'tested', '0.2', '0.3', 'FALSE'), ('h-feature', 'tested', '0.002', '0.01', 'TRUE'), ('x', 'tested', '0.001', '0.008', 'TRUE'),
           ('y', 'not testable: no component kept', 'NA', 'NA', 'NA')]
UNITS = {'a': 'MIMAT1', 'b': 'MIMAT2', 'c': 'MIMAT3', 'd': 'MIMAT4', 'e': 'MIMAT5', 'f': 'MIMAT6', 'h-feature': 'MIMAT8', 'x': 'MIMAT99', 'y': ''}


def test_scores_count_each_truth_mirna_by_its_parent():
    """Hand-made parents.tsv: miR-g has no parent (not tested, not called), x and y are no truth miRNA (outside)."""
    metrics, rows = usage.score(usage.read_parents(parents_text(PARENTS)), TRUTH_ROWS, UNITS.get, 'isomir')
    expected = {'tested': 6, 'not_tested': 1, 'one_component': 1, 'no_component': 0, 'no_fit': 0,
                'null_p05': 0.6667,           # a and c of a, b, c (d not tested)
                'null_p05_abundance': 1.0,    # c
                'calls': 3, 'false_calls': 1, 'fdr': 0.3333,   # a, e, h; a unchanged
                'power': 0.5,                 # e and h of e, f, g, h
                'power_lo0.7': 1.0, 'power_lo1.1': 0.0,        # |log odds|: e, h; f (-1.1), g
                'outside_tested': 1, 'outside_called': 1, 'same_sequence_tested': 0, 'same_sequence_called': 0}
    assert metrics == {'usage.isomir.' + k: v for k, v in expected.items()}
    assert usage.metric_keys(['isomir'], TRUTH_ROWS) == ['usage.isomir.' + k for k in expected]
    by_id = {r[0]: r for r in rows if r[2] != usage.OUTSIDE}
    assert len(rows[0]) == len(usage.SCORE_COLUMNS) - 2 and [r[0] for r in rows[:8]] == ['MIMAT{}'.format(i) for i in range(1, 9)]
    assert by_id['MIMAT7'][5:] == ['', usage.ABSENT, '', '', ''] and by_id['MIMAT8'][5:7] == ['h-feature', 'tested']
    assert [(r[0], r[2], r[5]) for r in rows[8:]] == [('MIMAT99', usage.OUTSIDE, 'x'), ('', usage.OUTSIDE, 'y')]
    # no call anywhere: no FDR, power 0
    quiet = [(p, s, v, a, 'FALSE' if s == 'tested' else 'NA') for p, s, v, a, _ in PARENTS]
    metrics, _ = usage.score(usage.read_parents(parents_text(quiet)), TRUTH_ROWS, UNITS.get, 'canonical')
    assert metrics['usage.canonical.calls'] == 0 and metrics['usage.canonical.fdr'] != metrics['usage.canonical.fdr']   # NaN
    assert metrics['usage.canonical.power'] == 0.0


def test_the_power_keys_keep_each_declared_log_odds_ratio_apart():
    """power_lo<x> names |log odds ratio| in its round-trip form: values that print alike with %g stay apart (#687 review)."""
    assert usage.odds_key('0.7') == 'power_lo0.7' and usage.odds_key(-1) == 'power_lo1.0'
    assert usage.odds_key('1.000001') == 'power_lo1.000001' != usage.odds_key('1.000002') == 'power_lo1.000002'
    rows = [dict(TRUTH_ROWS[4], log_odds='1.000001'), dict(TRUTH_ROWS[5], log_odds='-1.000002')]
    keys = usage.metric_keys(['isomir'], rows)
    assert [k for k in keys if '.power_lo' in k] == ['usage.isomir.power_lo1.000001', 'usage.isomir.power_lo1.000002']
    metrics, _ = usage.score(usage.read_parents(parents_text(PARENTS)), rows, UNITS.get, 'isomir')
    assert (metrics['usage.isomir.power_lo1.000001'], metrics['usage.isomir.power_lo1.000002']) == (1.0, 0.0)   # e called, f not


def test_parents_tables_that_cannot_be_scored_stop():
    good = parents_text(PARENTS[:2])
    assert len(usage.read_parents(good)) == 2
    for text, message in ((good.replace('\tsignificant\t', '\tcalled\t'), 'no column significant'),
                          (good.replace('\ttested\t', '\tmaybe\t', 1), 'unknown status maybe'),
                          (good + parents_text(PARENTS[2:3], contrast='other').split('\n', 1)[1], '2 contrasts'),
                          (good + parents_text(PARENTS[:1]).split('\n', 1)[1], 'parents listed twice: a')):
        with pytest.raises(ValueError, match=re.escape(message)):
            usage.read_parents(text)

def test_a_truth_mirna_with_several_parents_is_scored_by_one():
    """A route that counts the matures of one sequence apart (biocore 2.0) has several parents of one truth miRNA: the
    first by rank is scored, whatever its status; the others are apart."""
    parents = usage.read_parents(parents_text([('a1', 'not testable: one component kept', 'NA', 'NA', 'NA'), ('a2', 'tested', '0.001', '0.01', 'TRUE'),
                                               ('a3', 'tested', '0.5', '0.6', 'FALSE')]))
    metrics, rows = usage.score(parents, TRUTH_ROWS[:1], lambda parent: 'MIMAT1', 'isomir', rank=lambda parent: parent != 'a3')
    assert [r[5:7] for r in rows] == [['a3', 'tested'], ['a1', 'not testable: one component kept'], ['a2', 'tested']]
    assert [r[2] for r in rows] == ['neither', usage.SAME_SEQUENCE, usage.SAME_SEQUENCE]
    assert (metrics['usage.isomir.tested'], metrics['usage.isomir.calls'], metrics['usage.isomir.same_sequence_tested'],
            metrics['usage.isomir.same_sequence_called']) == (1, 0, 1, 1)
    metrics, rows = usage.score(parents, TRUTH_ROWS[:1], lambda parent: 'MIMAT1', 'isomir')   # by name: a1
    assert rows[0][5:7] == ['a1', 'not testable: one component kept'] and metrics['usage.isomir.tested'] == 0


# #697: usage.tsv rows with the shares, and truth.tsv rows, for the isomiR abundance units. miR-c's 3p_add_A rises
# from 0.1 to 0.4 of its reads, its canonical read falls from 0.9 to 0.6.
SHARES = ('canonical', '3p_add_A', '3p_trim_1')
ABUNDANCE_ROWS = [dict({'mature_id': i, 'mature_name': n, 'log2fc': fc, 'category': c, 'group_a': 'control', 'group_b': 'case'},
                       **{'share_{}_{}'.format(g, k): v for g, values in (('a', a), ('b', b)) for k, v in zip(SHARES, values)})
                  for i, n, fc, c, a, b in (('MIMAT1', 'miR-a', '0.0', 'neither', (0.8, 0.2, 0), (0.8, 0.2, 0)),
                                            ('MIMAT2', 'miR-b', '1.0', 'abundance', (0.5, 0.5, 0), (0.5, 0.5, 0)),
                                            ('MIMAT3', 'miR-c', '0.0', 'usage', (0.9, 0.1, 0), (0.6, 0.4, 0)))]
READS = [dict(zip(('sample', 'class', 'mature_id', 'sequence', 'count', 'errors'), r)) for r in (
    ('M1', 'canonical', 'MIMAT1', 'AAAA', '9', '0'), ('M1', 'canonical', 'MIMAT1', 'AAAT', '1', '1'), ('M2', 'canonical', 'MIMAT1', 'AAAA', '7', '0'),
    ('M1', '3p_add_A', 'MIMAT1', 'AAAAA', '2', '0'), ('M1', 'canonical', 'MIMAT2', 'CCCC', '5', '0'), ('M1', '3p_add_A', 'MIMAT2', 'CCCCA', '5', '0'),
    ('M1', 'canonical', 'MIMAT3', 'GGGG', '9', '0'), ('M2', '3p_add_A', 'MIMAT3', 'GGGGA', '4', '0'), ('M2', 'edited', 'MIMAT3', 'GGGC', '1', '0'),
    ('P1', '3p_trim_1', 'MIMAT1', 'AAA', '5', '0'), ('M1', 'random', '', 'TTTTT', '3', '0'))]


def test_abundance_units_take_each_class_s_designed_read_and_expected_change():
    """A unit per truth miRNA and class with an error-free read in a mixed sample: log2fc plus the share's change; a
    read with a sequencing error, an edited read and a probe sample's reads make none (#697)."""
    units = usage.abundance_units(ABUNDANCE_ROWS, READS, {'M1', 'M2'})
    assert {k: (u.read, round(u.expected, 4)) for k, u in units.items()} == {
        ('MIMAT1', 'canonical'): ('AAAA', 0.0), ('MIMAT1', '3p_add_A'): ('AAAAA', 0.0), ('MIMAT2', 'canonical'): ('CCCC', 1.0),
        ('MIMAT2', '3p_add_A'): ('CCCCA', 1.0), ('MIMAT3', 'canonical'): ('GGGG', -0.585), ('MIMAT3', '3p_add_A'): ('GGGGA', 2.0)}
    with pytest.raises(ValueError, match='MIMAT1 has two error-free canonical reads'):
        usage.abundance_units(ABUNDANCE_ROWS, READS + [dict(READS[0], sequence='AAAC')], {'M1', 'M2'})
    with pytest.raises(ValueError, match='one read of MIMAT2 is in two classes'):
        usage.abundance_units(ABUNDANCE_ROWS, READS + [dict(READS[4], **{'class': '3p_trim_1', 'sample': 'M2'})], {'M1', 'M2'})
    with pytest.raises(ValueError, match='MIMAT1 has 3p_trim_1 reads, but a share of 0 in a group'):
        usage.abundance_units(ABUNDANCE_ROWS, READS, {'M1', 'M2', 'P1'})


def test_abundance_scores_count_each_unit_by_its_designed_read():
    """A route's components by read and parent: a unit's designed read on the parent that counts its miRNA is scored;
    a read with an error is `other`, a truth miRNA's second parent `same_sequence`, a parent of no truth miRNA `outside`.
    The metrics as de.py's, against the expected changes and against the truth's fold changes (#697)."""
    units = usage.abundance_units(ABUNDANCE_ROWS, READS, {'M1', 'M2'})
    results = usage.read_results(results_text([
        ('AAAA|a', 'a', '0.1', '0.3', '0.6', 'FALSE'), ('AAAAA|a', 'a', '0.9', '0.001', '0.01', 'TRUE'),   # unchanged: a false call
        ('AAAT|a', 'a', '0.2', '0.5', '0.6', 'FALSE'),                                                       # a sequencing error
        ('CCCC|b', 'b', '1.2', '0.001', '0.01', 'TRUE'), ('CCCCA|b', 'b', '-0.5', '0.01', '0.04', 'TRUE'),   # right; against d
        ('CCCC|b2', 'b2', '1.0', '0.001', '0.01', 'TRUE'),                                                   # miR-b's second parent
        ('GGGGA|c', 'c', '1.8', '0.0001', '0.001', 'TRUE'), ('TTTT|x', 'x', '0', '0.5', '0.6', 'FALSE')]))  # miR-c's canonical untested
    of = {'a': 'MIMAT1', 'b': 'MIMAT2', 'b2': 'MIMAT2', 'c': 'MIMAT3', 'x': 'MIMAT99'}.get
    reference = {('MIMAT1', 'canonical'): 0.0, ('MIMAT2', 'canonical'): 1.0, ('MIMAT3', '3p_add_A'): 2.0}
    metrics, rows, lfc = usage.abundance_score(results, units, ABUNDANCE_ROWS, of, reference=reference)
    expected = {'units': 6, 'tested': 5, 'null_p05': 0.5, 'calls': 4, 'called': 0.6667, 'called_abundance': 0.5, 'called_usage': 1.0,
                'false_calls': 0.5, 'wrong_direction': 1, 'fdr': 0.5, 'fc_bias': -0.2, 'offset': 0.5, 'fc_error': 0.3,
                'fc_shift_vs_truth': 0.1, 'fc_error_vs_truth': 0.1, 'other_tested': 1, 'other_called': 0, 'outside_tested': 1,
                'outside_called': 0, 'same_sequence_tested': 1, 'same_sequence_called': 1}
    nan = metrics.pop('isomir_abundance.called_both')
    assert nan != nan and metrics == {'isomir_abundance.' + k: v for k, v in expected.items()}
    assert list(usage.ABUNDANCE_KEYS) == ['isomir_abundance.' + k for k in usage.ABUNDANCE_NAMES] and len(rows[0]) == len(usage.ABUNDANCE_SCORE_COLUMNS) - 1
    assert [(r[0], r[3], r[5], r[10]) for r in rows] == [
        ('MIMAT1', '3p_add_A', 'AAAAA|a', usage.TESTED), ('MIMAT1', 'canonical', 'AAAA|a', usage.TESTED),
        ('MIMAT2', '3p_add_A', 'CCCCA|b', usage.TESTED), ('MIMAT2', 'canonical', 'CCCC|b', usage.TESTED),
        ('MIMAT3', '3p_add_A', 'GGGGA|c', usage.TESTED), ('MIMAT3', 'canonical', '', 'not tested'),
        ('MIMAT1', '', 'AAAT|a', 'other'), ('MIMAT99', '', 'TTTT|x', usage.OUTSIDE), ('MIMAT2', '', 'CCCC|b2', usage.SAME_SEQUENCE)]
    assert lfc[('MIMAT2', 'canonical')] == 1.2
    # the parent is chosen from all the representation's parents, as for the usage scores (#698 review): b, the first,
    # has no tested component here, so miR-b's units are not tested and b2's components are apart
    alias = [r for r in results if r['parent'] != 'b']
    metrics, rows, _ = usage.abundance_score(alias, units, ABUNDANCE_ROWS, of, parents=['a', 'b', 'b2', 'c'])
    assert [(r[0], r[3], r[10]) for r in rows if r[0] == 'MIMAT2'] == [('MIMAT2', '3p_add_A', 'not tested'), ('MIMAT2', 'canonical', 'not tested'),
                                                                       ('MIMAT2', '', usage.SAME_SEQUENCE)]
    assert metrics['isomir_abundance.tested'] == 3 and metrics['isomir_abundance.same_sequence_called'] == 1
    metrics, _, _ = usage.abundance_score(alias, units, ABUNDANCE_ROWS, of)   # without the list: b2, the only parent seen
    assert metrics['isomir_abundance.tested'] == 4 and metrics['isomir_abundance.same_sequence_tested'] == 0
    # the truth row: components by class, its parents the truth miRNAs; a class without a unit (edited) is other
    truth = usage.read_results(results_text([('canonical|MIMAT1', 'MIMAT1', '0', '0.9', '0.9', 'FALSE'), ('edited|MIMAT3', 'MIMAT3', '0', '0.9', '0.9', 'FALSE'),
                                             ('3p_add_A|MIMAT3', 'MIMAT3', '2', '0.001', '0.01', 'TRUE')]))
    metrics, _, lfc = usage.abundance_score(truth, units, ABUNDANCE_ROWS, lambda parent: parent, by_class=True)
    assert (metrics['isomir_abundance.tested'], metrics['isomir_abundance.other_tested'], metrics['isomir_abundance.called_usage']) == (2, 1, 1.0)
    assert lfc == {('MIMAT1', 'canonical'): 0.0, ('MIMAT3', '3p_add_A'): 2.0}
    with pytest.raises(ValueError, match="component 'AAAA|b' is not one of its parent 'a'"):
        usage.abundance_score(usage.read_results(results_text([('AAAA|b', 'a', '0', '1', '1', 'FALSE')])), units, ABUNDANCE_ROWS, of)


def test_abundance_results_that_cannot_be_scored_stop():
    with pytest.raises(ValueError, match='results.tsv: no column adj.P.Val, significant'):
        usage.read_results('\t'.join(usage.COMPONENT_COLUMNS) + '\n')
    with pytest.raises(ValueError, match='2 contrasts'):
        usage.read_results(results_text([('A|a', 'a', '0', '1', '1', 'FALSE')]) + results_text([('B|a', 'a', '0', '1', '1', 'FALSE')], 'other').split('\n', 1)[1])
    with pytest.raises(ValueError, match=re.escape('components listed twice: A|a')):
        usage.read_results(results_text([('A|a', 'a', '0', '1', '1', 'FALSE')] * 2))
    assert usage.read_results(results_text([])) == []


def md5sum(path, files):
    write(path, ''.join('{}  {}\n'.format(usage.md5(Path(f)), f) for f in files))


def usage_rows(project):
    return {r: (o, f) for r, o, f in usage.read_fields((project / 'benchmark' / usage.FOLDER / usage.ROWS).read_text(), usage.ROW_COLUMNS)}


def row_outputs(project, row, groups):
    """groups.tsv ({sample: group}) and row.md5 as usage.smk's benchmark_usage_groups writes them for `row`, consistent
    with its current object and mir_features.tsv."""
    obj, features = usage_rows(project)[row]
    folder = project / 'benchmark' / usage.FOLDER / row
    write(folder / usage.GROUPS, 'sample\tSample_Group\n' + ''.join('{}\t{}\n'.format(s, g) for s, g in groups.items()))
    md5sum(folder / usage.ROW_RECORD, [usage.GROUPS_SCRIPT, project / obj, folder / usage.GROUPS] + ([project / features] if features else []))


def fit_outputs(project, row, composition, parents, fields=FIELDS, used=()):
    """What usage.smk writes for a row and composition, consistent with the project's current object, model and code
    (paths relative to the project, as usage.smk runs there); `used`, the samples de.R's record lists as used."""
    folder = Path('benchmark', usage.FOLDER, row, composition)
    obj = project / usage_rows(project)[row][0]
    if row == usage.TRUTH and not obj.is_file():
        write(obj, 'the truth object')
    representation = write(project / folder / usage.REPRESENTATION, 'a representation of ' + row)
    code = [usage.TRUTH_SCRIPT] if row == usage.TRUTH else list(usage.REPRESENTATION_FILES)
    md5sum(project / folder / usage.REPRESENTATION_RECORD, code + [representation])
    if row == usage.TRUTH:
        md5sum(project / 'benchmark' / usage.FOLDER / usage.TRUTH_RECORD,
               [usage.TRUTH_SCRIPT, project / 'benchmark' / usage.FOLDER / usage.CLASSES, obj])
    write(project / folder / 'components.tsv', '\t'.join(usage.COMPONENT_COLUMNS) + '\n')
    write(project / folder / 'parents.tsv', parents)
    write(project / folder / 'volcano.pdf', 'pdf')
    record = {'model': '{}_{}'.format(row, composition), 'arguments': usage.model_args(fields, composition), 'samples': {'used': list(used)},
              'input': {'object': {'md5': usage.md5(obj)}, 'representation': {'md5': usage.md5(representation)}},
              'engine': {k: {'md5': usage.md5(p)} for k, p in zip(usage.ENGINE_KEYS, usage.ENGINE_FILES)}}
    write(project / folder / 'record.json', json.dumps(record))
    md5sum(project / folder / usage.RESULTS_RECORD, [project / folder / n for n in usage.OUTPUTS])


def results_text(rows, contrast='Sample_Groupcase-Sample_Groupcontrol'):
    """de.R --type=isomir's results.tsv: (component, parent, logFC, P.Value, adj.P.Val, significant) per row."""
    return '\n'.join(['\t'.join(usage.RESULT_COLUMNS)] + ['\t'.join([contrast, c, parent, lfc, '5', '1', p, adj, significant])
                                                         for c, parent, lfc, p, adj, significant in rows]) + '\n'


def abundance_outputs(project, row, results, fields=FIELDS, used=()):
    """What usage.smk's benchmark_usage_abundance writes for a row (#697), consistent with the project's current object,
    model and code, on the row's isomir representation (fit_outputs writes it first)."""
    folder = Path('benchmark', usage.FOLDER, row, usage.ABUNDANCE)
    representation = project / 'benchmark' / usage.FOLDER / row / usage.ABUNDANCE_SOURCE / usage.REPRESENTATION
    assert representation.is_file(), 'write the isomir fit first'
    obj = project / usage_rows(project)[row][0]
    write(project / folder / 'results.tsv', results)
    write(project / folder / 'volcano.pdf', 'pdf')
    record = {'model': '{}_{}'.format(row, usage.ABUNDANCE), 'arguments': usage.fit_args(fields, usage.ABUNDANCE), 'samples': {'used': list(used)},
              'input': {'object': {'md5': usage.md5(obj)}, 'representation': {'md5': usage.md5(representation)}},
              'engine': {k: {'md5': usage.md5(p)} for k, p in zip(usage.ENGINE_KEYS, usage.ENGINE_FILES)}}
    write(project / folder / 'record.json', json.dumps(record))
    md5sum(project / folder / usage.RESULTS_RECORD, [project / folder / n for n in usage.ABUNDANCE_OUTPUTS])


def test_the_records_bind_the_results_to_the_inputs_and_the_code(tmp_path):
    """Each stale result names the usage.smk rule that made it and the target its rerun reaches (#687 review)."""
    project = tmp_path
    bench = project / 'benchmark'
    classes = 'sample\tgroup\tmature_id\tclass\tcount\nM1\tcontrol\tMIMAT1\tcanonical\t5\n'
    features = 'data/tmp/smallrna/quant/unitas/export/mir_features.tsv'
    write(bench / usage.FOLDER / usage.ROWS, usage.fields_text([('truth', 'benchmark/usage/truth/truth.h5mu', ''),
                                                               ('unitas', 'data/tmp/smallrna/quant/unitas/unitas.h5mu', features)], usage.ROW_COLUMNS))
    write(bench / usage.FOLDER / usage.CLASSES, classes)
    route = write(project / 'data/tmp/smallrna/quant/unitas/unitas.h5mu', 'the unitas object')
    write(project / features, 'mirna_id\tkind\tmirbase_accession\nmiR-a\tmature\tMIMAT1\n')
    truth = project / 'benchmark/usage/truth/truth.h5mu'
    for row in ('truth', 'unitas'):
        fit_outputs(project, row, 'isomir', parents_text(PARENTS[:2]))
        row_outputs(project, row, {'M1': 'control'})
    stale = lambda row, fields=FIELDS, text=classes: usage.stale(bench, row, 'isomir', route if row == 'unitas' else truth, fields, text)
    texts = lambda row, **kw: [p.text for p in stale(row, **kw)]
    assert stale('unitas') == [] and stale('truth') == []
    fit, unitas = usage.RULES['fit'], ['benchmark/usage/unitas/isomir/results.md5']
    # another model, other truth reads
    other = [(k, '0.1' if k == 'alpha' else v) for k, v in FIELDS]
    assert stale('unitas', other) == [(fit, unitas, '{} has other model arguments than {}'.format(bench / 'usage/unitas/isomir/record.json',
                                                                                                  bench / 'usage/model.tsv'))]
    assert stale('truth', text=classes + 'M2\tcase\tMIMAT1\tcanonical\t1\n') == [(usage.RULES['truth'], [
        'benchmark/usage/truth/isomir/results.md5', 'benchmark/usage/truth/canonical/results.md5', 'benchmark/usage/truth/abundance/results.md5',
        'benchmark/usage/truth/object.md5', 'benchmark/usage/truth/row.md5'],
        '{} differs from the one {} records'.format(usage.CLASSES, bench / usage.FOLDER / usage.TRUTH_RECORD))]
    # a table changed after the fit, an object built again
    parents = bench / 'usage/unitas/isomir/parents.tsv'
    parents.write_text(parents_text(PARENTS[:1]))
    assert stale('unitas') == [(fit, unitas, '{} differs from the one {} records'.format(parents, bench / 'usage/unitas/isomir' / usage.RESULTS_RECORD))]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    route.write_text('the unitas object, built again')
    assert stale('unitas') == [(usage.RULES['representation'], unitas, '{} changed since the fit'.format(route))]
    assert [p.text for p in usage.row_stale(bench, 'unitas', route, usage.md5(project / features))] == [
        '{} differs from the one {} records'.format(route, bench / 'usage/unitas' / usage.ROW_RECORD)]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    row_outputs(project, 'unitas', {'M1': 'control'})
    # the representation code, or another representation than de.R read
    record = bench / 'usage/unitas/isomir' / usage.REPRESENTATION_RECORD
    lines = record.read_text().splitlines()
    record.write_text('\n'.join(['0' * 32 + lines[0][32:]] + lines[1:]) + '\n')
    assert texts('unitas') == ['representation.py (code) differs from the one {} records'.format(record)]
    record.write_text('\n'.join(lines[:-1] + ['0' * 32 + lines[-1][32:]]) + '\n')
    assert texts('unitas') == ['the representation de.R read differs from the one {} records'.format(record)]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    # de.R's engine
    record = json.loads((bench / 'usage/unitas/isomir/record.json').read_text())
    record['engine']['adapter']['md5'] = '0' * 32
    write(bench / 'usage/unitas/isomir/record.json', json.dumps(record))
    md5sum(bench / 'usage/unitas/isomir' / usage.RESULTS_RECORD, [bench / 'usage/unitas/isomir' / n for n in usage.OUTPUTS])
    assert stale('unitas') == [(fit, unitas, "de.R's adapter (de_object.R) changed since the fit")]
    # #697: the abundance fit, bound like the usage fits, on the isomir representation, with its own type and rule
    abundance = lambda row, fields=FIELDS: usage.stale(bench, row, usage.ABUNDANCE, route if row == 'unitas' else truth, fields, classes)
    assert abundance('unitas')[0].text.startswith('missing: ')
    for row in ('truth', 'unitas'):
        abundance_outputs(project, row, results_text([]))
    assert abundance('unitas') == [] and abundance('truth') == []
    target = ['benchmark/usage/unitas/abundance/results.md5']
    assert abundance('unitas', other) == [(usage.RULES['abundance'], target, '{} has other model arguments than {}'.format(
        bench / 'usage/unitas/abundance/record.json', bench / 'usage/model.tsv'))]
    assert usage.fit_args(FIELDS, usage.ABUNDANCE) == dict(FIELDS, type='isomir') and 'composition' not in usage.fit_args(FIELDS, usage.ABUNDANCE)
    (bench / 'usage/unitas/abundance/results.tsv').write_text(results_text([('ACGT|miR-a', 'miR-a', '1', '0.1', '0.2', 'FALSE')]))
    assert abundance('unitas') == [(usage.RULES['abundance'], target, '{} differs from the one {} records'.format(
        bench / 'usage/unitas/abundance/results.tsv', bench / 'usage/unitas/abundance' / usage.RESULTS_RECORD))]
    abundance_outputs(project, 'unitas', results_text([]))
    source = bench / 'usage/unitas/isomir' / usage.REPRESENTATION_RECORD   # the isomir representation's record: the one de.R read
    lines = source.read_text().splitlines()
    source.write_text('\n'.join(lines[:-1] + ['0' * 32 + lines[-1][32:]]) + '\n')
    assert [(p.rule, p.text) for p in abundance('unitas')] == [(usage.RULES['representation'],
                                                                'the representation de.R read differs from the one {} records'.format(source))]
    fit_outputs(project, 'unitas', 'isomir', parents_text(PARENTS[:2]))
    abundance_outputs(project, 'unitas', results_text([]))
    # a missing file is a target itself (#698 review): a job that is no target reruns only for the outputs requested of it
    (bench / 'usage/unitas/isomir' / usage.REPRESENTATION_RECORD).rename(bench / 'kept.md5')
    assert abundance('unitas') == [(None, target + ['benchmark/usage/unitas/isomir/representation.md5'],
                                    'missing: {}'.format(bench / 'usage/unitas/isomir' / usage.REPRESENTATION_RECORD))]
    (bench / 'kept.md5').rename(bench / 'usage/unitas/isomir' / usage.REPRESENTATION_RECORD)
    (bench / 'usage/unitas/isomir/components.tsv').unlink()
    assert stale('unitas') == [(None, unitas + ['benchmark/usage/unitas/isomir/components.tsv'],
                                'missing: {}'.format(bench / 'usage/unitas/isomir/components.tsv'))]
    assert usage.stale(bench, 'unitas', 'canonical', route, FIELDS, classes)[0].text.startswith('missing: ')
    # a row's groups: its object, its groups.tsv, its accession table (the MD5 of the bytes evaluate read)
    row_stale = lambda row, digest=usage.md5(project / features): usage.row_stale(bench, row, route if row == 'unitas' else truth, digest)
    assert row_stale('unitas') == [] and row_stale('truth', None) == []
    groups = usage.RULES['groups'], ['benchmark/usage/unitas/isomir/results.md5', 'benchmark/usage/unitas/canonical/results.md5',
                                     'benchmark/usage/unitas/abundance/results.md5',
                                     'benchmark/usage/unitas/row.md5']   # the fits take row.md5 as an input: forcing the groups reruns them
    assert row_stale('unitas', '0' * 32) == [(*groups, 'the accession table (mir_features.tsv) differs from the one {} records'.format(
        bench / 'usage/unitas' / usage.ROW_RECORD))]
    write(bench / 'usage/unitas' / usage.GROUPS, 'sample\tSample_Group\nM1\tcase\n')
    assert row_stale('unitas') == [(*groups, '{} differs from the one {} records'.format(bench / 'usage/unitas' / usage.GROUPS,
                                                                                         bench / 'usage/unitas' / usage.ROW_RECORD))]
    (bench / 'usage/unitas' / usage.ROW_RECORD).unlink()
    assert row_stale('unitas') == [(None, groups[1], 'missing: {}'.format(bench / 'usage/unitas' / usage.ROW_RECORD))]


def test_a_stale_result_names_the_rule_to_force_and_its_target(tmp_path):
    """The message of a stale usage step: each problem, then the rerun: evaluate without --usage when the step's inputs
    on disk are not the current ones, then usage.smk with the rules that made the stale files forced and their targets
    (#687 review: a rerun alone would not redo jobs whose outputs are newer than their inputs)."""
    project = tmp_path / 'project'
    bench = project / 'benchmark'
    texts = {usage.MODEL: 'model\n', usage.ROWS: 'rows\n'}
    write(bench / usage.FOLDER / usage.MODEL, 'model\n')
    write(bench / usage.FOLDER / usage.ROWS, 'rows\n')
    problems = [('unitas isomir:', usage.Problem(usage.RULES['representation'], ['benchmark/usage/unitas/isomir/results.md5'], 'x changed since the fit')),
                ('unitas:', usage.Problem(usage.RULES['groups'], ['benchmark/usage/unitas/row.md5'], 'the accession table (mir_features.tsv) differs'))]
    message = benchmark.usage_recovery(project, bench, texts, problems)
    assert message == (
        "the usage step's results are not those of this evaluation; nothing was written:\n"
        '  unitas isomir: x changed since the fit\n  unitas: the accession table (mir_features.tsv) differs\n'
        'To bring them up to date, run `snakemake -s {} -d {} benchmark/usage/unitas/isomir/results.md5 benchmark/usage/unitas/row.md5 '
        '--forcerun benchmark_usage_groups benchmark_usage_representation` with the container settings of the project\'s quant_all '
        '(the fits downstream of benchmark_usage_groups, benchmark_usage_representation run again with them), then '
        '`benchmark.py evaluate --project {} --usage` again').format(benchmark.USAGE_SMK, project, project)
    # missing results: Snakemake makes them, nothing to force; inputs on disk not this evaluation's: evaluate first
    message = benchmark.usage_recovery(project, bench, dict(texts, **{usage.MODEL: 'another model\n'}),
                                       [('truth isomir:', usage.Problem(None, ['benchmark/usage/truth/isomir/results.md5'], 'missing: y'))])
    assert message.endswith('run `benchmark.py evaluate --project {0}` without --usage: it writes the step\'s current inputs (model.tsv), then '
                            '`snakemake -s {1} -d {0} benchmark/usage/truth/isomir/results.md5` with the container settings of the project\'s '
                            'quant_all, then `benchmark.py evaluate --project {0} --usage` again'.format(project, benchmark.USAGE_SMK))


def evaluated_project(tmp_path, objects=('unitas', 'biocore'), sample_group=True):
    """A project as `evaluate` leaves it for usage.smk: the step's inputs and the routes' objects (empty files)."""
    project = tmp_path / 'project'
    rows = [('truth', 'benchmark/usage/truth/truth.h5mu', '')] + [
        (r, 'data/tmp/smallrna/quant/{0}/{0}.h5mu'.format(r), 'data/tmp/smallrna/quant/{0}/export/mir_features.tsv'.format(r)) for r in objects]
    write(project / 'benchmark/usage' / usage.MODEL, usage.fields_text(FIELDS))
    write(project / 'benchmark/usage' / usage.ROWS, usage.fields_text(rows, usage.ROW_COLUMNS))
    write(project / 'benchmark/usage' / usage.CLASSES, 'sample\tgroup\tmature_id\tclass\tcount\nM1\tcontrol\tMIMAT1\tcanonical\t5\n')
    for _, path, features in rows[1:]:
        write(project / path, 'object')
        write(project / features, 'mirna_id\tkind\tmirbase_accession\n')
    write(project / 'pep/sample_table.csv', 'sample_name,R1,paired_end{}\nM1,M1.fastq.gz,0{}\n'.format(
        ',Sample_Group' if sample_group else '', ',control' if sample_group else ''))
    return project


def test_usage_smk_plans_each_row_and_composition_with_the_analysis_scripts(tmp_path):
    project = evaluated_project(tmp_path)
    elsewhere = tmp_path / 'elsewhere'
    elsewhere.mkdir()
    result = de_snakemake(elsewhere, '-s', str(BENCH / 'usage.smk'), '-d', str(project), '-n', '-p', '--cores', '1')
    out = result.stdout + result.stderr
    assert result.returncode == 0, out
    counts = dict(re.findall(r'^(\S+)\s+(\d+)$', out.split('Job stats:', 1)[1], re.M))
    assert counts == {'all': '1', 'benchmark_usage': '6', 'benchmark_usage_representation': '4', 'benchmark_usage_truth': '1',
                      'benchmark_usage_groups': '3', 'benchmark_usage_abundance': '3', 'total': '18'}
    scripts = ROOT / 'smallrna/analysis/scripts'
    assert ('python {} --object=data/tmp/smallrna/quant/biocore/biocore.h5mu --composition=canonical '
            '--output=benchmark/usage/biocore/canonical/representation.h5mu > benchmark/usage/biocore/canonical/representation.log 2>&1 '
            '&& md5sum {}'.format(scripts / 'representation.py', ' '.join(map(str, usage.REPRESENTATION_FILES)))) in out
    model = ' '.join("'--{}={}'".format(k, v) if ' ' in v else '--{}={}'.format(k, v) for k, v in FIELDS)
    assert ('Rscript {} --name=unitas_isomir --object=data/tmp/smallrna/quant/unitas/unitas.h5mu '
            '--representation=benchmark/usage/unitas/isomir/representation.h5mu --composition=isomir '
            '--results=benchmark/usage/unitas/isomir/components.tsv --parents=benchmark/usage/unitas/isomir/parents.tsv '
            '--volcano=benchmark/usage/unitas/isomir/volcano.pdf --record=benchmark/usage/unitas/isomir/record.json {} '
            '> benchmark/usage/unitas/isomir/usage.log 2>&1 && md5sum benchmark/usage/unitas/isomir/components.tsv '
            'benchmark/usage/unitas/isomir/parents.tsv benchmark/usage/unitas/isomir/record.json > benchmark/usage/unitas/isomir/results.md5'
            ).format(scripts / 'de.R', model) in out
    assert "'--subset=Sample_Group != \"probe\"'" in model and model.endswith(' --type=usage') and '--ref_level=control' in model
    # #697: the isomiR abundance model on the row's isomir representation, the model's fields with type isomir, no composition
    assert ('Rscript {} --name=unitas_abundance --object=data/tmp/smallrna/quant/unitas/unitas.h5mu '
            '--representation=benchmark/usage/unitas/isomir/representation.h5mu '
            '--results=benchmark/usage/unitas/abundance/results.tsv --volcano=benchmark/usage/unitas/abundance/volcano.pdf '
            '--record=benchmark/usage/unitas/abundance/record.json {} > benchmark/usage/unitas/abundance/abundance.log 2>&1 '
            '&& md5sum benchmark/usage/unitas/abundance/results.tsv benchmark/usage/unitas/abundance/record.json '
            '> benchmark/usage/unitas/abundance/results.md5').format(scripts / 'de.R', model[:-len('usage')] + 'isomir') in out
    # the truth record from the bytes usage_truth.py parsed, not from a second read of truth/classes.tsv (#687 review)
    assert ('python {0} --classes=benchmark/usage/truth/classes.tsv --object=benchmark/usage/truth/truth.h5mu '
            '--isomir=benchmark/usage/truth/isomir/representation.h5mu --canonical=benchmark/usage/truth/canonical/representation.h5mu '
            '--record=benchmark/usage/truth/object.md5 > benchmark/usage/truth/truth.log 2>&1 '
            '&& md5sum {0} benchmark/usage/truth/isomir/representation.h5mu > benchmark/usage/truth/isomir/representation.md5'.format(usage.TRUTH_SCRIPT)) in out
    assert 'classes.tsv benchmark/usage/truth/truth.h5mu' not in out
    # each row's groups, bound to its object and a route's accession table (#687 review)
    assert ('python {0} --object=data/tmp/smallrna/quant/unitas/unitas.h5mu --output=benchmark/usage/unitas/groups.tsv '
            '> benchmark/usage/unitas/groups.log 2>&1 && md5sum {0} data/tmp/smallrna/quant/unitas/unitas.h5mu benchmark/usage/unitas/groups.tsv '
            'data/tmp/smallrna/quant/unitas/export/mir_features.tsv > benchmark/usage/unitas/row.md5'.format(usage.GROUPS_SCRIPT)) in out
    assert ('input: data/tmp/smallrna/quant/unitas/unitas.h5mu, benchmark/usage/unitas/isomir/representation.h5mu, benchmark/usage/model.tsv, '
            'benchmark/usage/unitas/row.md5, ') in out   # a new accession table or groups run the row's fits again
    assert ('python {0} --object=benchmark/usage/truth/truth.h5mu --output=benchmark/usage/truth/groups.tsv > benchmark/usage/truth/groups.log 2>&1 '
            '&& md5sum {0} benchmark/usage/truth/truth.h5mu benchmark/usage/truth/groups.tsv  > benchmark/usage/truth/row.md5'.format(usage.GROUPS_SCRIPT)) in out
    assert 'Rscript {} --name=truth_canonical --object=benchmark/usage/truth/truth.h5mu'.format(scripts / 'de.R') in out
    # the images: the analysis entry's (test_production_agreement.py), from the repository's docker.config
    write(project / 'Snakefile', 'include: {!r}\nimport json\nfrom pathlib import Path\n'
          'Path("rules.json").write_text(json.dumps({{r.name: r.container_img for r in workflow.rules}}))\n'.format(str(BENCH / 'usage.smk')))
    result = de_snakemake(project, '--list-rules')
    assert result.returncode == 0, result.stdout + result.stderr
    images = {k: 'docker://' + v for k, v in yaml.safe_load((ROOT / 'docker.config').read_text())['docker'].items()}
    assert json.loads((project / 'rules.json').read_text()) == {'all': None, 'benchmark_usage_representation': images['scanpy'],
                                                                'benchmark_usage_truth': images['scanpy'], 'benchmark_usage': images['r-analysis'],
                                                                'benchmark_usage_groups': images['scanpy'],
                                                                'benchmark_usage_abundance': images['r-analysis']}
    assert set(usage.RULES.values()) == set(json.loads((project / 'rules.json').read_text())) - {'all'}


def test_usage_smk_stops_before_evaluate_or_without_groups(tmp_path):
    project = evaluated_project(tmp_path, sample_group=False)
    result = de_snakemake(project, '-s', str(BENCH / 'usage.smk'), '-n', '--cores', '1')
    assert result.returncode != 0 and 'pep/sample_table.csv has no column Sample_Group' in result.stdout + result.stderr
    (project / 'benchmark/usage' / usage.MODEL).unlink()
    result = de_snakemake(project, '-s', str(BENCH / 'usage.smk'), '-n', '--cores', '1')
    assert result.returncode != 0 and 'benchmark/usage/model.tsv not found' in result.stdout + result.stderr


def test_evaluate_writes_the_inputs_and_scores_the_fits_only_when_they_are_current(tmp_path):
    """evaluate writes the step's inputs (the truth's row only here: tinyrna is no official route); --usage stops,
    writing nothing, until usage.smk's results are those of these inputs, then adds the usage metrics."""
    project, _ = genome_project(tmp_path, usage=USAGE)
    bench = project / 'benchmark'
    result = evaluate_cmd(project, '--bootstrap', '0')
    assert result.returncode == 0, result.stderr
    assert (bench / 'usage' / usage.MODEL).read_text() == usage.fields_text(FIELDS)
    assert (bench / 'usage' / usage.ROWS).read_text() == 'row\tobject\tfeatures\ntruth\tbenchmark/usage/truth/truth.h5mu\t\n'
    classes = benchmark.read_tsv(bench / 'usage' / usage.CLASSES)
    truth = benchmark.read_tsv(bench / 'truth.tsv')
    mixed = {s['sample']: s['group'] for s in benchmark.read_tsv(bench / 'samples.tsv') if s['kind'] == 'mixed'}
    assert {r['sample'] for r in classes} == set(mixed) and all(r['group'] == mixed[r['sample']] for r in classes)
    assert sum(int(r['count']) for r in classes) == sum(int(r['count']) for r in truth if r['mature_id'] and r['sample'] in mixed)
    assert 'edited' not in {r['class'] for r in classes}
    report = (bench / 'report.md').read_text()
    assert 'Differential isomiR usage (#567): run `snakemake -s' in report and 'usage.' not in (bench / 'metrics.tsv').read_text()
    times = {p: p.stat().st_mtime_ns for p in (bench / 'usage').rglob('*') if p.is_file()}

    before = (bench / 'metrics.tsv').read_text()
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and "the usage step's results are not those of this evaluation; nothing was written" in result.stderr
    assert 'truth isomir: missing: ' in result.stderr and (bench / 'metrics.tsv').read_text() == before
    assert 'benchmark/usage/truth/isomir/results.md5' in result.stderr and '--forcerun' not in result.stderr   # nothing to force: Snakemake makes them

    rows = benchmark.read_tsv(bench / sg.USAGE_FILE)
    called = [(r['mature_id'], 'tested') + (('0.001', '0.01', 'TRUE') if r['category'] in usage.CHANGED else ('0.5', '0.6', 'FALSE')) for r in rows]
    design = benchmark.read_tsv(bench / 'samples.tsv')
    mixed = {s['sample']: s['group'] for s in design if s['kind'] == 'mixed'}
    probe = next(s['sample'] for s in design if s['kind'] == 'probe')
    # the fits' groups against samples.tsv (#687 review): labels swapped on one sample per group, or a probe sample used
    first = {g: next(s for s in mixed if mixed[s] == g) for g in ('control', 'case')}
    swapped = dict(mixed, **{first['control']: 'case', first['case']: 'control'})
    for composition in usage.COMPOSITIONS:
        fit_outputs(project, 'truth', composition, parents_text(called), used=list(mixed))
    # #697: the truth's abundance fit, each unit's logFC its expected change, called when it is at least 2-fold
    units = usage.abundance_units(rows, benchmark.read_tsv(bench / 'truth.tsv'), set(mixed))
    big = [k for k, u in units.items() if abs(u.expected) >= usage.CALLED]
    assert big and any(u.expected == 0 for u in units.values())
    truth_results = results_text([('{}|{}'.format(c, i), i, repr(u.expected)) + (('0.001', '0.01', 'TRUE') if (i, c) in big else ('0.5', '0.6', 'FALSE'))
                                  for (i, c), u in units.items()], contrast='case - control')
    abundance_outputs(project, 'truth', truth_results, used=list(mixed))
    row_outputs(project, 'truth', swapped)
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and "the usage fits did not test the design's groups (benchmark/samples.tsv); nothing was written" in result.stderr
    assert ('truth isomir: samples whose group in the fit is not their group in samples.tsv: {0} (case in the object, control in samples.tsv), '
            '{1} (control in the object, case in samples.tsv)'.format(first['control'], first['case'])) in result.stderr
    row_outputs(project, 'truth', mixed)
    fit_outputs(project, 'truth', 'canonical', parents_text(called), used=list(mixed) + [probe])
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and 'truth isomir' not in result.stderr and (bench / 'metrics.tsv').read_text() == before
    assert 'truth canonical: samples used that are no mixed sample of samples.tsv (the model leaves out Sample_Group probe): ' + probe in result.stderr
    fit_outputs(project, 'truth', 'canonical', parents_text(called), used=list(mixed))
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode == 0, result.stderr
    table = {line.split('\t')[0]: line.split('\t')[1:] for line in (bench / 'metrics.tsv').read_text().splitlines()}
    assert table['metric'] == ['truth', 'tinyrna']
    changed = sum(r['category'] in usage.CHANGED for r in rows)
    assert table['usage.isomir.power'] == ['1.0', ''] and table['usage.canonical.fdr'] == ['0.0', ''] and table['usage.isomir.calls'] == [str(changed), '']
    assert table['usage.isomir.tested'] == [str(len(rows)), ''] and table['usage.isomir.not_tested'] == ['0', '']
    # the scores are published with metrics.tsv and report.md, in evaluation.json (#687 review)
    scores = benchmark.read_tsv(bench / usage.SCORES)
    assert len(scores) == 2 * len(rows) and {s['row'] for s in scores} == {'truth'} and not (bench / 'usage/scores.tsv').exists()
    assert usage.SCORES in evaluation.EXTRA_FILES and json.loads((bench / 'evaluation.json').read_text())[usage.SCORES] == \
        evaluation.hashlib.sha256((bench / usage.SCORES).read_bytes()).hexdigest()
    report = (bench / 'report.md').read_text()
    assert '## Differential isomiR usage (#567)' in report and '### Composition `canonical`' in report and 'parents.tsv SHA-256: truth `canonical`' in report
    assert all(p.stat().st_mtime_ns == t for p, t in times.items())   # the inputs as they were: usage.smk has nothing to run again
    # #697: the abundance scores, the truth's fold changes the expected ones; published as the usage scores are
    assert table['isomir_abundance.units'] == table['isomir_abundance.tested'] == [str(len(units)), '']
    assert table['isomir_abundance.called'] == ['1.0', ''] and table['isomir_abundance.fdr'] == ['0.0', ''] and table['isomir_abundance.calls'] == [str(len(big)), '']
    assert table['isomir_abundance.fc_error'] == ['0.0', ''] and table['isomir_abundance.fc_bias'] == ['0.0', ''] and table['isomir_abundance.null_p05'] == ['0.0', '']
    assert table['isomir_abundance.fc_shift_vs_truth'] == ['', '']   # the truth against itself: empty
    abundance = benchmark.read_tsv(bench / usage.ABUNDANCE_SCORES)
    assert len(abundance) == len(units) and {a['status'] for a in abundance} == {usage.TESTED} and list(abundance[0]) == list(usage.ABUNDANCE_SCORE_COLUMNS)
    assert usage.ABUNDANCE_SCORES in evaluation.EXTRA_FILES and usage.ABUNDANCE_SCORES in json.loads((bench / 'evaluation.json').read_text())
    assert '## isomiR abundance (#697)' in report and 'results.tsv SHA-256: truth `' in report

    # an abundance table changed after its fit: nothing written, its own rule forced
    before = (bench / 'metrics.tsv').read_text()
    results = bench / 'usage/truth/abundance/results.tsv'
    results.write_text(results.read_text().replace('TRUE', 'FALSE'))
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and 'truth abundance: {} differs from the one'.format(results) in result.stderr
    assert '-d {} benchmark/usage/truth/abundance/results.md5 --forcerun benchmark_usage_abundance` with'.format(project) in result.stderr
    assert (bench / 'metrics.tsv').read_text() == before
    abundance_outputs(project, 'truth', truth_results, used=list(mixed))

    # a table changed after its fit: nothing written
    before = (bench / 'metrics.tsv').read_text()
    parents = bench / 'usage/truth/isomir/parents.tsv'
    parents.write_text(parents.read_text().replace('TRUE', 'FALSE'))
    result = evaluate_cmd(project, '--bootstrap', '0', '--usage')
    assert result.returncode != 0 and 'truth isomir: {} differs from the one'.format(parents) in result.stderr
    assert '-d {} benchmark/usage/truth/isomir/results.md5 --forcerun benchmark_usage` with the container settings of the project\'s quant_all, then'.format(
        project) in result.stderr   # the fit alone, forced
    assert (bench / 'metrics.tsv').read_text() == before and (bench / usage.SCORES).is_file()

    # an evaluation without --usage removes the scores of an earlier one with it
    result = evaluate_cmd(project, '--bootstrap', '0')
    assert result.returncode == 0, result.stderr
    assert not (bench / usage.SCORES).exists() and usage.SCORES not in json.loads((bench / 'evaluation.json').read_text())
    assert not (bench / usage.ABUNDANCE_SCORES).exists()


def test_a_routes_parent_counts_the_truth_mirna_of_its_accession(tmp_path):
    """usage_scores reads a route's mir_features.tsv: a mature feature counts the truth miRNA of its miRBase accession,
    collapsed by sequence as the evaluation does, the feature with the truth's accession scored first; an arm feature
    (no accession) is outside. The table is the one usage.smk recorded with the fits (#687 review)."""
    project = tmp_path
    bench = project / 'benchmark'
    features = write(project / 'data/tmp/smallrna/quant/unitas/export/mir_features.tsv', 'mirna_id\tkind\tmirbase_accession\tcounted_in\n'
                     'miR-a\tmature\tMIMAT1\tall\nmiR-a2\tmature\tMIMAT9\tall\nmir-x-3p\tarm\t\tall_forms\nmiR-z\tmature\tMIMAT0\tall\n')
    rows = {'unitas': ('data/tmp/smallrna/quant/unitas/unitas.h5mu', 'data/tmp/smallrna/quant/unitas/export/mir_features.tsv')}
    write(bench / 'usage' / usage.ROWS, usage.fields_text([(r, o, f) for r, (o, f) in rows.items()], usage.ROW_COLUMNS))
    write(project / 'data/tmp/smallrna/quant/unitas/unitas.h5mu', 'object')
    texts = {usage.CLASSES: 'sample\tgroup\tmature_id\tclass\tcount\n'}
    design = [{'sample': s, 'kind': k, 'group': g} for s, k, g in (('M1', 'mixed', 'control'), ('M2', 'mixed', 'control'), ('M3', 'mixed', 'case'),
                                                                     ('M4', 'mixed', 'case'), ('P1', 'probe', ''))]
    groups = {'M1': 'control', 'M2': 'control', 'M3': 'case', 'M4': 'case', 'P1': 'probe'}
    parents = [('miR-a2', 'tested', '0.001', '0.01', 'TRUE'), ('mir-x-3p', 'tested', '0.001', '0.01', 'TRUE')]
    both = parents + [('miR-a', 'tested', '0.4', '0.5', 'FALSE')]   # biocore 2.0: the matures of one sequence apart
    for composition in usage.COMPOSITIONS:
        fit_outputs(project, 'unitas', composition, parents_text(parents if composition == 'isomir' else both), used=['M1', 'M2', 'M3', 'M4'])
    # #697: no units here (no share columns): the components are apart, a route's parent counting as for usage
    abundance_outputs(project, 'unitas', results_text([('ACGT|miR-a2', 'miR-a2', '1', '0.001', '0.01', 'TRUE'),
                                                       ('ACGT|mir-x-3p', 'mir-x-3p', '1', '0.4', '0.5', 'FALSE')]), used=['M1', 'M2', 'M3', 'M4'])
    row_outputs(project, 'unitas', groups)
    id_to_seq = {'MIMAT1': 'ACGT', 'MIMAT9': 'ACGT', 'MIMAT2': 'GGGG'}   # MIMAT9 is MIMAT1's sequence
    scores = lambda edited=None: benchmark.usage_scores(project, bench, texts, FIELDS, rows, TRUTH_ROWS[:2], design, id_to_seq, [], edited)
    values, table, absent, shas, abundance, abundance_shas = scores()
    assert (values['unitas']['isomir_abundance.other_called'], values['unitas']['isomir_abundance.outside_tested']) == (1, 1)
    assert [(a[0], a[6], a[11]) for a in abundance] == [('unitas', 'ACGT|miR-a2', 'other'), ('unitas', 'ACGT|mir-x-3p', usage.OUTSIDE)]
    assert set(abundance_shas) == {'unitas'}
    with pytest.raises(SystemExit, match='synthetic.edited.group changes the edited share between the groups'):
        scores({'share': 0.2, 'group': -2})
    assert values['unitas']['usage.isomir.calls'] == 1 and values['unitas']['usage.isomir.outside_called'] == 1
    assert [r[:3] + r[7:9] for r in table if r[1] == 'isomir'] == [['unitas', 'isomir', 'MIMAT1', 'miR-a2', 'tested'],
                                                                  ['unitas', 'isomir', 'MIMAT2', '', usage.ABSENT],
                                                                  ['unitas', 'isomir', '', 'mir-x-3p', 'tested']]
    assert absent == {('unitas', c): ['miR-b'] for c in usage.COMPOSITIONS} and set(shas) == {('unitas', c) for c in usage.COMPOSITIONS}
    # MIMAT1 is the truth's accession of the sequence: miR-a is scored, miR-a2 is apart
    assert [r[2:4] + r[7:9] for r in table if r[1] == 'canonical'][:1] + [r[2:5] + [r[7]] for r in table if r[4] == usage.SAME_SEQUENCE] == [
        ['MIMAT1', 'miR-a', 'miR-a', 'tested'], ['MIMAT1', 'miR-a', usage.SAME_SEQUENCE, 'miR-a2']]
    assert values['unitas']['usage.canonical.calls'] == 0 and values['unitas']['usage.canonical.same_sequence_called'] == 1

    # the same IDs with other accessions, written after the fits: not the table recorded with them
    text = features.read_text()
    features.write_text(text.replace('MIMAT9', 'MIMAT2'))
    os.utime(features, ns=(features.stat().st_mtime_ns + 10**9,) * 2)
    with pytest.raises(SystemExit) as stop:
        scores()
    message = str(stop.value)
    assert 'unitas: the accession table (mir_features.tsv) differs from the one {} records'.format(bench / 'usage/unitas' / usage.ROW_RECORD) in message
    assert ('-d {} benchmark/usage/unitas/abundance/results.md5 benchmark/usage/unitas/canonical/results.md5 '
            'benchmark/usage/unitas/isomir/results.md5 benchmark/usage/unitas/row.md5 --forcerun benchmark_usage_groups` with the container settings of the project\'s quant_all (the fits downstream of '
            'benchmark_usage_groups run again with it)').format(project) in message
    features.write_text(text)

    # the fits' groups against samples.tsv: labels swapped on one sample per group (groups.tsv as usage.smk writes it from the object)
    row_outputs(project, 'unitas', dict(groups, M1='case', M3='control'))
    with pytest.raises(SystemExit) as stop:
        scores()
    assert "the usage fits did not test the design's groups (benchmark/samples.tsv); nothing was written" in str(stop.value)
    for c in usage.FITS:
        assert ('unitas {}: samples whose group in the fit is not their group in samples.tsv: M1 (case in the object, control in samples.tsv), '
                'M3 (control in the object, case in samples.tsv)'.format(c)) in str(stop.value)
    row_outputs(project, 'unitas', groups)
    assert scores()[1] == table


def test_group_problems():
    """The samples a fit used and their groups in its object against samples.tsv: every mixed sample used with its
    group, no other sample (a probe sample is left out by the model's subset)."""
    design = [{'sample': s, 'kind': k, 'group': g} for s, k, g in (('M1', 'mixed', 'a'), ('M2', 'mixed', 'b'), ('P1', 'probe', ''))]
    groups = {'M1': 'a', 'M2': 'b', 'P1': 'probe'}
    assert usage.group_problems(groups, ['M1', 'M2'], design) == []
    assert usage.group_problems(dict(groups, M1='b', M2='a'), ['M1', 'M2'], design) == [
        'samples whose group in the fit is not their group in samples.tsv: M1 (b in the object, a in samples.tsv), M2 (a in the object, b in samples.tsv)']
    assert usage.group_problems(groups, ['M1', 'P1'], design) == [
        'samples used that are no mixed sample of samples.tsv (the model leaves out Sample_Group probe): P1', 'mixed samples the fit did not use: M2']
    assert usage.group_problems({'M1': 'a'}, ['M1', 'M2'], design) == [
        'samples whose group in the fit is not their group in samples.tsv: M2 (none in the object, b in samples.tsv)']


def test_the_truth_record_is_of_the_classes_bytes_parsed(tmp_path):
    """usage_truth.py hashes truth/classes.tsv's bytes and parses the same bytes, read once (#687 review): the record
    cannot pass a table changed during the job for the one the object was built from."""
    pytest.importorskip('pandas')   # usage_truth.py reads the table with pandas (the scanpy image's); CI has it through peppy
    import usage_truth
    text = 'sample\tgroup\tmature_id\tclass\tcount\nM1\tcontrol\tMIMAT1\tcanonical\t8\nM2\tcase\tMIMAT1\t3p_add_A\t2\n'
    classes = write(tmp_path / 'classes.tsv', text)
    digest, rows = usage_truth.read_classes(str(classes))
    assert digest == usage.md5(text) and rows.to_dict('records') == [
        {'sample': 'M1', 'group': 'control', 'mature_id': 'MIMAT1', 'class': 'canonical', 'count': 8},
        {'sample': 'M2', 'group': 'case', 'mature_id': 'MIMAT1', 'class': '3p_add_A', 'count': 2}]
    write(classes, 'sample\tcount\nM1\t1\n')
    with pytest.raises(ValueError, match='expected the columns sample, group, mature_id, class, count'):
        usage_truth.read_classes(str(classes))


def test_the_truth_object_and_representations(tmp_path):
    """usage_truth.py (scanpy image): de.R's object and both representations from truth/classes.tsv."""
    mudata = pytest.importorskip('mudata')
    classes = write(tmp_path / 'classes.tsv', 'sample\tgroup\tmature_id\tclass\tcount\n'
                    'M1\tcontrol\tMIMAT1\tcanonical\t8\nM1\tcontrol\tMIMAT1\t3p_add_A\t2\nM1\tcontrol\tMIMAT2\tcanonical\t4\n'
                    'M2\tcase\tMIMAT1\tcanonical\t5\nM2\tcase\tMIMAT1\t3p_trim_1\t1\nM2\tcase\tMIMAT2\t5p_shift\t3\n')
    out = {k: tmp_path / '{}.h5mu'.format(k) for k in ('object', 'isomir', 'canonical')}
    record = tmp_path / 'object.md5'
    result = subprocess.run([sys.executable, str(usage.TRUTH_SCRIPT), '--classes', str(classes), '--record', str(record)] +
                            ['--{}={}'.format(k, v) for k, v in out.items()], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert usage.read_md5sum(record) == [(usage.md5(usage.TRUTH_SCRIPT), str(usage.TRUTH_SCRIPT)), (usage.md5(classes), str(classes)),
                                         (usage.md5(out['object']), str(out['object']))]
    obj = mudata.read_h5mu(out['object'])
    assert list(obj.obs_names) == ['M1', 'M2'] and list(obj.obs['Sample_Group']) == ['control', 'case']
    assert list(obj['mirna'].obs['Sample_Group']) == ['control', 'case'] and list(obj['mirna'].var['counted_in']) == ['all', 'all']
    assert obj['mirna'].X.tolist() == [[10, 4], [6, 3]] and obj.uns['mirna_default_layer'] == 'truth'
    isomir, canonical = mudata.read_h5mu(out['isomir']), mudata.read_h5mu(out['canonical'])
    assert isomir.uns['source']['md5'] == usage.md5(out['object']) and isomir.uns['representation'] == 'isomir_usage'
    assert list(isomir['components'].var_names) == ['3p_add_A|MIMAT1', '3p_trim_1|MIMAT1', 'canonical|MIMAT1', '5p_shift|MIMAT2', 'canonical|MIMAT2']
    assert list(canonical['components'].var_names) == ['MIMAT1|canonical', 'MIMAT1|non_canonical', 'MIMAT2|canonical', 'MIMAT2|non_canonical']
    assert canonical['components'].X.tolist() == [[8, 2, 4, 0], [5, 1, 0, 3]] and canonical['parents'].X.tolist() == [[10, 4], [6, 3]]
