"""Differential isomiR usage in the benchmark (#567): the DE analysis's usage models (#565's method, #566;
smallrna/analysis/scripts/de.R with --type=usage) on the genome-wide synthetic set's usage scenario
(datasets/synthetic_hsa_genome_usage.yaml), scored against its truth, usage.tsv.

The truth unit is the miRNA, the parent of a composition: in usage.tsv each drawn truth miRNA is `neither`, `abundance`
(its abundance changes between the groups, its usage not), `usage` (one read class's odds change in the second group,
the other classes' shares by renormalisation) or `both`. A route's parent is called when de.R's parent-level call
(Simes over its tested components, BH over the parents) is significant; the components are not scored.

The step, as differential expression's (de.py, de.smk):

- `benchmark.py evaluate` writes the step's inputs to benchmark/usage/: model.tsv (de.R's model arguments: the analysis
  defaults of smallrna/analysis/de.defaults.yaml, type usage, the condition Sample_Group with the first group as the
  reference level, and the probe samples left out), rows.tsv (each row, its object and its accession table: the
  official routes the evaluation scores, quant/<route>/<route>.h5mu and quant/<route>/export/mir_features.tsv, and
  `truth`, the truth object usage.smk builds) and truth/classes.tsv (the true reads of each mixed sample by miRNA and
  read class).
- usage.smk writes, per row, the samples' groups as the fits read them from the object (usage_groups.py, groups.tsv)
  and, per row and composition (isomir, canonical), the representation (representation.py for a route,
  usage_truth.py for the truth) and de.R's components.tsv, parents.tsv and record.json, each step with an MD5 record
  (md5sum's format) of the code it ran, the files it read and the files it wrote.
- `benchmark.py evaluate --usage` checks those records against the current inputs, objects and code (stale, row_stale)
  and the fits' groups against samples.tsv (group_problems), then scores parents.tsv (score).
"""
import collections
import csv
import hashlib
import io
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
ANALYSIS = ROOT / 'smallrna' / 'analysis'
DEFAULTS = ANALYSIS / 'de.defaults.yaml'
# the analysis entry's files (smallrna/analysis/de.smk: DE_ENGINE_FILES, DE_REPRESENTATION_FILES; test_production_agreement.py
# checks the lists): the engine de.R records, and representation.py with the modules it imports
ENGINE_FILES = (ANALYSIS / 'scripts' / 'de.R', ANALYSIS / 'scripts' / 'de_object.R', ROOT / 'common' / 'scripts' / 'read_h5mu.R')
ENGINE_KEYS = ('de', 'adapter', 'reader')   # their names in de.R's record.json
REPRESENTATION_FILES = (ANALYSIS / 'scripts' / 'representation.py',) + tuple(
    ROOT / 'smallrna' / 'rules' / 'quant' / 'scripts' / name
    for name in ('smallrna_representations.py', 'mirgff3.py', 'smallrna_mudata.py', 'rna_classes.py', 'rna_families.py'))
TRUTH_SCRIPT = HERE / 'usage_truth.py'
GROUPS_SCRIPT = HERE / 'usage_groups.py'

FOLDER = 'usage'                 # benchmark/usage/
MODEL = 'model.tsv'
ROWS = 'rows.tsv'
ROW_COLUMNS = ('row', 'object', 'features')   # rows.tsv's; `features` is empty for the truth
TRUTH = 'truth'                  # the truth's row, and its folder benchmark/usage/truth/
CLASSES = 'truth/classes.tsv'    # the truth object's input
TRUTH_OBJECT = 'truth/truth.h5mu'
TRUTH_RECORD = 'truth/object.md5'
COMPOSITIONS = ('isomir', 'canonical')
GROUP_COLUMN = 'Sample_Group'    # the sample table's group column, which prepare writes for a usage declaration
PROBE_GROUP = 'probe'            # the probe samples' group there; the model leaves them out
SUBSET = '{} != "{}"'.format(GROUP_COLUMN, PROBE_GROUP)
OUTPUTS = ('components.tsv', 'parents.tsv', 'record.json')   # de.R's that are scored or checked, in results.md5's order
REPRESENTATION = 'representation.h5mu'
REPRESENTATION_RECORD = 'representation.md5'
RESULTS_RECORD = 'results.md5'
GROUPS = 'groups.tsv'            # per row: the samples' Sample_Group in the object the fits read
ROW_RECORD = 'row.md5'           # per row: usage_groups.py, the object, groups.tsv and the route's mir_features.tsv
SCORES = 'usage_scores.tsv'      # in benchmark/, published with the evaluation (evaluation.EXTRA_FILES)
# The rules of usage.smk, for the targeted reruns evaluate --usage names
RULES = {'fit': 'benchmark_usage', 'representation': 'benchmark_usage_representation', 'truth': 'benchmark_usage_truth',
         'groups': 'benchmark_usage_groups'}
Problem = collections.namedtuple('Problem', 'rule targets text')   # rule None: the files are missing, Snakemake makes them

# What the benchmark reads from de.R's usage tables (test_production_agreement.py checks them against de.R)
PARENT_COLUMNS = ('contrast', 'parent', 'status', 'components_tested', 'P.Value', 'adj.P.Val', 'significant', 'top_component', 'top_logFC')
COMPONENT_COLUMNS = ('contrast', 'component', 'parent', 'logFC', 'AveExpr', 't', 'P.Value')
TESTED = 'tested'
NOT_TESTABLE = {'not testable: one component kept': 'one_component', 'not testable: no component kept': 'no_component',
                'not tested: fewer than two components to fit': 'no_fit'}   # the last: the model had no testing family
STATUSES = (TESTED,) + tuple(NOT_TESTABLE)
ABSENT = 'not tested: no such parent'   # a truth miRNA the row has no parent for
CATEGORIES = ('neither', 'abundance', 'usage', 'both')   # usage.tsv's
NULL = ('neither', 'abundance')   # usage unchanged
CHANGED = ('usage', 'both')
OUTSIDE = 'outside'               # a parent that is no truth miRNA
SAME_SEQUENCE = 'same_sequence'   # a truth miRNA's other parent: a route that counts the matures of one sequence apart
P = 0.05                          # the null calibration's p-value
SCORE_COLUMNS = ('row', 'composition', 'mature_id', 'mature_name', 'category', 'class', 'log_odds', 'parent', 'status', 'P.Value',
                 'adj.P.Val', 'significant')


def md5(data):
    """The MD5 of bytes, text or a file (a Path)."""
    if isinstance(data, Path):
        digest = hashlib.md5()
        with open(data, 'rb') as fh:
            for block in iter(lambda: fh.read(1 << 20), b''):
                digest.update(block)
        return digest.hexdigest()
    return hashlib.md5(data if isinstance(data, bytes) else data.encode()).hexdigest()


def model_fields(defaults, ref_level):
    """[(key, value)] of de.R's usage model, in key order: the analysis defaults (`defaults`, de.defaults.yaml read),
    type usage, the condition GROUP_COLUMN with `ref_level` (the first group) as the reference, and the probe samples
    left out (SUBSET). Values as the analysis entry passes them (common/models.smk: true/false, else the text); the
    composition is each job's."""
    fields = dict(defaults, type='usage', condition=GROUP_COLUMN, ref_level=ref_level, subset=SUBSET)
    if 'composition' in fields:
        raise ValueError('{}: composition is each usage job\'s own'.format(DEFAULTS))
    text = lambda v: ('true' if v else 'false') if isinstance(v, bool) else str(v)
    return [(key, text(fields[key])) for key in sorted(fields)]


def fields_text(fields, header=('field', 'value')):
    return '\t'.join(header) + '\n' + ''.join('\t'.join(row) + '\n' for row in fields)


def read_fields(text, header=('field', 'value')):
    """[(value, ...)] of a table written by fields_text with the columns `header`."""
    lines = text.splitlines()
    if not lines or tuple(lines[0].split('\t')) != tuple(header):
        raise ValueError('expected the columns {}'.format(', '.join(header)))
    rows = [tuple(line.split('\t')) for line in lines[1:] if line]
    if any(len(row) != len(header) for row in rows):
        raise ValueError('a line has other than {} fields'.format(len(header)))
    return rows


def model_args(fields, composition):
    """{key: value} of de.R's model arguments for one composition: what its record.json gives as `arguments`."""
    return dict(fields, composition=composition)


def classes_text(truth, mixed):
    """truth/classes.tsv: per mixed sample (`mixed`: {sample: group}, in order), miRNA and read class, the true reads
    (truth.tsv's rows with a mature_id); an edited read counts as canonical, as usage.tsv's shares do (#550)."""
    counts = collections.Counter()
    for row in truth:
        if row['mature_id'] and row['sample'] in mixed:
            cls = 'canonical' if row['class'] == 'edited' else row['class']
            counts[(row['sample'], row['mature_id'], cls)] += int(row['count'])
    order = {s: k for k, s in enumerate(mixed)}
    lines = ['sample\tgroup\tmature_id\tclass\tcount']
    lines += ['{}\t{}\t{}\t{}\t{}'.format(s, mixed[s], i, c, n) for (s, i, c), n in sorted(counts.items(), key=lambda kv: (order[kv[0][0]],) + kv[0][1:])]
    return '\n'.join(lines) + '\n'


def read_md5sum(path):
    """[(md5, path)] of a record in md5sum's format."""
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.strip():
            digest, _, name = line.partition(' ')
            rows.append((digest, name.strip().lstrip('*')))
    return rows


def check_record(path, expected):
    """Problems of an MD5 record (md5sum's format) against `expected`, [(what, current MD5)] in the record's order."""
    try:
        rows = read_md5sum(path)
    except OSError as error:
        return ['{}: {}'.format(path, error.strerror)]
    if len(rows) != len(expected):
        return ['{} lists {} files, not {}'.format(path, len(rows), len(expected))]
    return ['{} differs from the one {} records'.format(what, path) for (what, current), (recorded, _) in zip(expected, rows) if recorded != current]


def results_target(row, composition):
    return 'benchmark/{}/{}/{}/{}'.format(FOLDER, row, composition, RESULTS_RECORD)


def stale(bench, row, composition, object_path, fields, classes):
    """Why the usage step's results for `row` and `composition` are not those of the current inputs, objects and code
    ([] when they are), as Problems naming the usage.smk rule to force and the target its rerun reaches: de.R's
    record.json against the model (fields), the object (object_path), the engine and the representation the step wrote;
    the representation's record against its code (and the truth object's against usage_truth.py and the current
    truth/classes.tsv text, `classes`); the results' record against the tables."""
    folder = Path(bench) / FOLDER / row / composition
    made_by = RULES['truth'] if row == TRUTH else RULES['representation']
    target = [results_target(row, composition)]
    # a new truth object: both fits, and the truth row's groups, which usage_groups.py reads from it
    truth_targets = [results_target(TRUTH, c) for c in COMPOSITIONS] + ['benchmark/{}/{}'.format(FOLDER, TRUTH_RECORD),
                                                                       'benchmark/{}/{}/{}'.format(FOLDER, TRUTH, ROW_RECORD)]
    missing = [str(folder / name) for name in OUTPUTS + (RESULTS_RECORD, REPRESENTATION_RECORD) if not (folder / name).is_file()]
    if row == TRUTH and not (Path(bench) / FOLDER / TRUTH_RECORD).is_file():
        missing.append(str(Path(bench) / FOLDER / TRUTH_RECORD))
    if missing:
        return [Problem(None, target + (truth_targets if row == TRUTH else []), 'missing: ' + ', '.join(missing))]
    problems = [Problem(RULES['fit'], target, text) for text in
                check_record(folder / RESULTS_RECORD, [(str(folder / name), md5(folder / name)) for name in OUTPUTS])]
    try:
        record = json.loads((folder / 'record.json').read_text())
    except ValueError as error:
        return problems + [Problem(RULES['fit'], target, '{}: {}'.format(folder / 'record.json', error))]
    if record.get('arguments') != model_args(fields, composition):
        problems.append(Problem(RULES['fit'], target, '{} has other model arguments than {}'.format(folder / 'record.json', Path(bench) / FOLDER / MODEL)))
    engine = record.get('engine') or {}
    problems += [Problem(RULES['fit'], target, 'de.R\'s {} ({}) changed since the fit'.format(key, path.name))
                 for key, path in zip(ENGINE_KEYS, ENGINE_FILES) if (engine.get(key) or {}).get('md5') != md5(path)]
    source = record.get('input') or {}
    if (source.get('object') or {}).get('md5') != md5(Path(object_path)):
        problems.append(Problem(made_by, target, '{} changed since the fit'.format(object_path)))
    representation = (source.get('representation') or {}).get('md5')
    code = REPRESENTATION_FILES if row != TRUTH else (TRUTH_SCRIPT,)
    problems += [Problem(made_by, target, text) for text in
                 check_record(folder / REPRESENTATION_RECORD, [('{} ({})'.format(p.name, 'code'), md5(p)) for p in code] +
                              [('the representation de.R read', representation)])]
    if row == TRUTH:
        problems += [Problem(RULES['truth'], truth_targets, text) for text in
                     check_record(Path(bench) / FOLDER / TRUTH_RECORD, [('usage_truth.py', md5(TRUTH_SCRIPT)), (CLASSES, md5(classes)),
                                                                       ('the truth object de.R read', (source.get('object') or {}).get('md5'))])]
    return problems


def row_stale(bench, row, object_path, features_md5=None):
    """Why a row's groups.tsv is not that of the current object, usage_groups.py and (a route's) mir_features.tsv
    (`features_md5`, the MD5 of the bytes evaluate read), as Problems ([] when it is), with the row's fits as targets:
    usage.smk's fits take row.md5 as an input, so they run again after it."""
    folder = Path(bench) / FOLDER / row
    target = [results_target(row, c) for c in COMPOSITIONS] + ['benchmark/{}/{}/{}'.format(FOLDER, row, ROW_RECORD)]
    missing = [str(folder / name) for name in (GROUPS, ROW_RECORD) if not (folder / name).is_file()]
    if missing:
        return [Problem(None, target, 'missing: ' + ', '.join(missing))]
    expected = [('usage_groups.py (code)', md5(GROUPS_SCRIPT)), (str(object_path), md5(Path(object_path))), (str(folder / GROUPS), md5(folder / GROUPS))]
    if features_md5 is not None:
        expected.append(('the accession table (mir_features.tsv)', features_md5))
    return [Problem(RULES['groups'], target, text) for text in check_record(folder / ROW_RECORD, expected)]


def read_groups(text):
    """{sample: its Sample_Group} of a groups.tsv (usage_groups.py); ValueError unless it has its columns."""
    return dict(read_fields(text, ('sample', GROUP_COLUMN)))


def group_problems(groups, used, samples):
    """Why the samples a fit used (`used`, record.json's samples.used) and their groups in its object (`groups`,
    groups.tsv) are not the design's (`samples`, samples.tsv's rows): every mixed sample used, with its group, and no
    probe sample used ([] when they are)."""
    mixed = {s['sample']: s['group'] for s in samples if s['kind'] == 'mixed'}
    problems = []
    other = [s for s in used if s not in mixed]
    if other:
        problems.append('samples used that are no mixed sample of samples.tsv (the model leaves out Sample_Group {}): {}'.format(PROBE_GROUP, ', '.join(other)))
    wrong = ['{} ({} in the object, {} in samples.tsv)'.format(s, groups.get(s, 'none'), mixed[s]) for s in used if s in mixed and groups.get(s) != mixed[s]]
    if wrong:
        problems.append('samples whose group in the fit is not their group in samples.tsv: ' + ', '.join(wrong))
    unused = [s for s in mixed if s not in used]
    if unused:
        problems.append('mixed samples the fit did not use: ' + ', '.join(unused))
    return problems


def read_parents(text, path='parents.tsv'):
    """de.R's parents.tsv: [{column: value}], every status one of STATUSES and one contrast; ValueError otherwise."""
    reader = csv.DictReader(io.StringIO(text), delimiter='\t')
    missing = [c for c in PARENT_COLUMNS if c not in (reader.fieldnames or ())]
    if missing:
        raise ValueError('{}: no column {}'.format(path, ', '.join(missing)))
    rows = list(reader)
    unknown = sorted({r['status'] for r in rows} - set(STATUSES))
    if unknown:
        raise ValueError('{}: unknown status {}'.format(path, ', '.join(unknown)))
    contrasts = sorted({r['contrast'] for r in rows})
    if len(contrasts) != 1:
        raise ValueError('{}: {} contrasts ({}); the usage scenario has one'.format(path, len(contrasts), ', '.join(contrasts)))
    twice = sorted(p for p, n in collections.Counter(r['parent'] for r in rows).items() if n > 1)
    if twice:
        raise ValueError('{}: parents listed twice: {}'.format(path, ', '.join(twice[:5])))
    return rows


def number(text):
    return None if text in ('', 'NA', 'NaN') else float(text)


def called(row):
    """A parent's call: de.R's `significant` (its adjusted p-value below the model's alpha); NA (not tested) is no call."""
    return row['status'] == TESTED and row['significant'] == 'TRUE'


def share(flags):
    return round(sum(flags) / len(flags), 4) if flags else float('nan')


def odds_key(value):
    """A metric suffix for a |log odds ratio| of usage.tsv, in the float's round-trip form: power_lo0.7, power_lo1.0."""
    return 'power_lo{!r}'.format(abs(float(value)))


def metric_keys(compositions, truth_rows):
    """The usage metrics' names in metrics.tsv, `usage.<composition>.<metric>`."""
    sizes = sorted({abs(float(r['log_odds'])) for r in truth_rows if r['category'] in CHANGED})
    names = ['tested', 'not_tested'] + list(NOT_TESTABLE.values()) + ['null_p05', 'null_p05_abundance', 'calls', 'false_calls', 'fdr', 'power'] + \
        [odds_key(v) for v in sizes] + ['outside_tested', 'outside_called', 'same_sequence_tested', 'same_sequence_called']
    return ['usage.{}.{}'.format(c, n) for c in compositions for n in names]


def score(parents, truth_rows, unit_of, composition, rank=None):
    """(metrics, scores rows) of one row's parents.tsv (read_parents) against usage.tsv's rows. `unit_of(parent)` gives
    the truth miRNA (usage.tsv's mature_id) a parent counts, or '' for none. A truth miRNA without a parent is not tested
    (ABSENT); a parent that is no truth miRNA is OUTSIDE, apart from the truth's metrics. A truth miRNA with several
    parents (biocore 2.0 counts the matures of one sequence apart, sharing their reads; the truth names the sequence by
    its first accession) is scored by the first by `rank(parent)` (by default its name), whatever its status; the others
    are SAME_SEQUENCE, apart as OUTSIDE is."""
    truth = {r['mature_id']: r for r in truth_rows}
    members, outside = collections.defaultdict(list), []
    for p in parents:
        unit = unit_of(p['parent'])
        (members[unit] if unit in truth else outside).append(p)
    rank = rank or (lambda parent: parent)
    by_unit, same = {}, []
    for unit, found in members.items():
        found = sorted(found, key=lambda p: rank(p['parent']))
        by_unit[unit] = found[0]
        same += [(unit, p) for p in found[1:]]
    status = {i: by_unit[i]['status'] if i in by_unit else ABSENT for i in truth}
    tested = [i for i in truth if status[i] == TESTED]
    p_value = {i: number(by_unit[i]['P.Value']) for i in tested}
    call = {i: i in by_unit and called(by_unit[i]) for i in truth}
    null = [i for i in tested if truth[i]['category'] in NULL]
    changed = [i for i in truth if truth[i]['category'] in CHANGED]
    calls = sum(call.values())
    false = sum(1 for i in truth if call[i] and truth[i]['category'] in NULL)
    out = {'tested': len(tested), 'not_tested': sum(1 for i in truth if status[i] == ABSENT),
           'null_p05': share([p_value[i] is not None and p_value[i] < P for i in null]),
           'null_p05_abundance': share([p_value[i] is not None and p_value[i] < P for i in null if truth[i]['category'] == 'abundance']),
           'calls': calls, 'false_calls': false, 'fdr': round(false / calls, 4) if calls else float('nan'),
           'power': share([call[i] for i in changed]),
           'outside_tested': sum(1 for p in outside if p['status'] == TESTED), 'outside_called': sum(1 for p in outside if called(p)),
           'same_sequence_tested': sum(1 for _, p in same if p['status'] == TESTED), 'same_sequence_called': sum(1 for _, p in same if called(p))}
    out.update({key: sum(1 for i in truth if status[i] == text) for text, key in NOT_TESTABLE.items()})
    for size in sorted({abs(float(truth[i]['log_odds'])) for i in changed}):
        out[odds_key(size)] = share([call[i] for i in changed if abs(float(truth[i]['log_odds'])) == size])
    rows = [[i, truth[i]['mature_name'], truth[i]['category'], truth[i]['class'], truth[i]['log_odds']] +
            ([by_unit[i]['parent'], by_unit[i]['status'], by_unit[i]['P.Value'], by_unit[i]['adj.P.Val'], by_unit[i]['significant']]
             if i in by_unit else ['', ABSENT, '', '', '']) for i in sorted(truth, key=lambda i: truth[i]['mature_name'])]
    rows += [[unit_of(p['parent']), '', OUTSIDE, '', '', p['parent'], p['status'], p['P.Value'], p['adj.P.Val'], p['significant']]
             for p in sorted(outside, key=lambda p: p['parent'])]
    rows += [[i, truth[i]['mature_name'], SAME_SEQUENCE, '', '', p['parent'], p['status'], p['P.Value'], p['adj.P.Val'], p['significant']]
             for i, p in sorted(same, key=lambda item: (truth[item[0]]['mature_name'], item[1]['parent']))]
    return {'usage.{}.{}'.format(composition, k): v for k, v in out.items()}, rows


INTRO = (
    'The usage scenario (#567): in {changed} of the {mirnas} truth miRNAs one read class\'s odds change in {group_b} against {group_a} '
    '(usage.tsv: `usage` and `both`; `both` also change in abundance, `abundance` in abundance only, `neither` in neither). '
    'Each row\'s object goes through the DE analysis\'s usage model (#566: representation.py, de.R with `--type=usage`, the defaults '
    'of smallrna/analysis/de.defaults.yaml) on the mixed samples, {group_b} against {group_a}, for both compositions: `isomir`, '
    'each isomiR read a component, and `canonical`, canonical against the rest. The unit is the miRNA, the parent: a parent is '
    'called when its Simes p-value over its tested components, BH-adjusted over the tested parents, is below 0.05; which '
    'component moved is not scored. `truth` is the same test on the true reads of each class (an edited read counts as '
    'canonical), with the miRNA\'s true total as N: what the method allows. Per row and composition, of the truth miRNAs: '
    '`tested`; `not_tested`, without a parent in the row\'s object; `one_component` and `no_component`, not testable; '
    '`no_fit`, testable, but the model kept fewer than two components in all and tested none; '
    '`null_p05`, the share of the tested ones with unchanged usage (`neither` and `abundance`) whose p-value is below '
    '0.05 (5% when the test is calibrated), and `null_p05_abundance` of `abundance` alone (whether an abundance change '
    'leaks into usage); `calls`, `false_calls` (calls with unchanged usage) and `fdr`, their share of the calls; '
    '`power`, the share of the `usage` and `both` miRNAs called (those not tested count as not called), and '
    '`power_lo<x>` per declared |log odds ratio|. A route\'s parents that are no truth miRNA (another miRNA, an arm, '
    'a probe sample\'s carrier, an extra site miRNA of `edited`) are apart: `outside_tested`, `outside_called`; so are '
    'a truth miRNA\'s other parents where a route counts the matures of one sequence apart (biocore 2.0; the one with '
    'the truth\'s accession is scored): `same_sequence_tested`, `same_sequence_called`. Every parent and truth miRNA '
    'is in benchmark/usage_scores.tsv. No intervals.')


def report_lines(point, rows, compositions, keys, truth_rows, absent, shas):
    """The report's section: a table per composition (metrics as rows, `rows` as columns), the truth miRNAs a route has
    no parent for (`absent`: {(row, composition): [names]}) and each row's parents.tsv SHA-256 (`shas`)."""
    groups = truth_rows[0]
    categories = collections.Counter(r['category'] for r in truth_rows)
    lines = ['', '## Differential isomiR usage (#567)', '',
             INTRO.format(changed=categories['usage'] + categories['both'], mirnas=len(truth_rows), group_a=groups['group_a'], group_b=groups['group_b']),
             '', 'Truth miRNAs by category: ' + ', '.join('{} {}'.format(c, categories[c]) for c in CATEGORIES) + '.']
    text = lambda v: '' if v is None or (isinstance(v, float) and v != v) else '{:g}'.format(v) if isinstance(v, float) else str(v)
    for composition in compositions:
        prefix = 'usage.{}.'.format(composition)
        lines += ['', '### Composition `{}`'.format(composition), '', '| metric | ' + ' | '.join(rows) + ' |', '|---' * (len(rows) + 1) + '|']
        lines += ['| {} | '.format(k[len(prefix):]) + ' | '.join(text(point[r].get(k)) for r in rows) + ' |' for k in keys if k.startswith(prefix)]
    missing = ['- {} `{}`: {}'.format(r, c, ', '.join(names[:10]) + (' and {} more'.format(len(names) - 10) if len(names) > 10 else ''))
               for (r, c), names in sorted(absent.items()) if names]
    if missing:
        lines += ['', 'Truth miRNAs without a parent (not tested):', ''] + missing
    lines += ['', 'parents.tsv SHA-256: ' + '; '.join('{} `{}` `{}`'.format(r, c, s) for (r, c), s in sorted(shas.items())) + '.']
    return lines
