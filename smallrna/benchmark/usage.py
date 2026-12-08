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
import math
from pathlib import Path
import statistics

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
# #697: the isomiR abundance model (de.R --type=isomir) on each row's `isomir` representation, beside the usage fits
ABUNDANCE = 'abundance'          # its folder, benchmark/usage/<row>/abundance/
ABUNDANCE_TYPE = 'isomir'        # de.R's type
ABUNDANCE_SOURCE = 'isomir'      # the composition whose representation it reads
ABUNDANCE_OUTPUTS = ('results.tsv', 'record.json')   # de.R's that are scored or checked, in results.md5's order
FITS = COMPOSITIONS + (ABUNDANCE,)
ABUNDANCE_SCORES = 'isomir_abundance_scores.tsv'     # in benchmark/, published with the evaluation (evaluation.EXTRA_FILES)
# The rules of usage.smk, for the targeted reruns evaluate --usage names
RULES = {'fit': 'benchmark_usage', 'representation': 'benchmark_usage_representation', 'truth': 'benchmark_usage_truth',
         'groups': 'benchmark_usage_groups', 'abundance': 'benchmark_usage_abundance'}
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


def fit_args(fields, fit):
    """{key: value} of de.R's model arguments for one fit: a composition's usage model, or ABUNDANCE's isomiR abundance
    model (the usage model's fields with type isomir, no composition), as its record.json gives them."""
    return dict(fields, type=ABUNDANCE_TYPE) if fit == ABUNDANCE else model_args(fields, fit)


def fit_outputs(fit):
    return ABUNDANCE_OUTPUTS if fit == ABUNDANCE else OUTPUTS


def representation_folder(fit):
    """The composition folder whose representation a fit reads (and whose record checks it)."""
    return ABUNDANCE_SOURCE if fit == ABUNDANCE else fit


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


def results_target(row, fit):
    return 'benchmark/{}/{}/{}/{}'.format(FOLDER, row, fit, RESULTS_RECORD)


def stale(bench, row, fit, object_path, fields, classes):
    """Why the usage step's results for `row` and `fit` (a composition's usage model, or ABUNDANCE) are not those of the
    current inputs, objects and code ([] when they are), as Problems naming the usage.smk rule to force and the target
    its rerun reaches: de.R's record.json against the model (fields), the object (object_path), the engine and the
    representation the step wrote; the representation's record against its code (and the truth object's against
    usage_truth.py and the current truth/classes.tsv text, `classes`); the results' record against the tables."""
    folder = Path(bench) / FOLDER / row / fit
    source_folder = Path(bench) / FOLDER / row / representation_folder(fit)
    made_by = RULES['truth'] if row == TRUTH else RULES['representation']
    fit_rule = RULES['abundance'] if fit == ABUNDANCE else RULES['fit']
    target = [results_target(row, fit)]
    # a new truth object: every fit, and the truth row's groups, which usage_groups.py reads from it
    truth_targets = [results_target(TRUTH, c) for c in FITS] + ['benchmark/{}/{}'.format(FOLDER, TRUTH_RECORD),
                                                                'benchmark/{}/{}/{}'.format(FOLDER, TRUTH, ROW_RECORD)]
    missing = [str(folder / name) for name in fit_outputs(fit) + (RESULTS_RECORD,) if not (folder / name).is_file()]
    if not (source_folder / REPRESENTATION_RECORD).is_file():
        missing.append(str(source_folder / REPRESENTATION_RECORD))
    if row == TRUTH and not (Path(bench) / FOLDER / TRUTH_RECORD).is_file():
        missing.append(str(Path(bench) / FOLDER / TRUTH_RECORD))
    if missing:   # the missing files are targets themselves: Snakemake reruns a job that is no target only for the outputs requested of it
        targets = target + (truth_targets if row == TRUTH else []) + ['benchmark/' + Path(p).relative_to(bench).as_posix() for p in missing]
        return [Problem(None, list(dict.fromkeys(targets)), 'missing: ' + ', '.join(missing))]
    problems = [Problem(fit_rule, target, text) for text in
                check_record(folder / RESULTS_RECORD, [(str(folder / name), md5(folder / name)) for name in fit_outputs(fit)])]
    try:
        record = json.loads((folder / 'record.json').read_text())
    except ValueError as error:
        return problems + [Problem(fit_rule, target, '{}: {}'.format(folder / 'record.json', error))]
    if record.get('arguments') != fit_args(fields, fit):
        problems.append(Problem(fit_rule, target, '{} has other model arguments than {}'.format(folder / 'record.json', Path(bench) / FOLDER / MODEL)))
    engine = record.get('engine') or {}
    problems += [Problem(fit_rule, target, 'de.R\'s {} ({}) changed since the fit'.format(key, path.name))
                 for key, path in zip(ENGINE_KEYS, ENGINE_FILES) if (engine.get(key) or {}).get('md5') != md5(path)]
    source = record.get('input') or {}
    if (source.get('object') or {}).get('md5') != md5(Path(object_path)):
        problems.append(Problem(made_by, target, '{} changed since the fit'.format(object_path)))
    representation = (source.get('representation') or {}).get('md5')
    code = REPRESENTATION_FILES if row != TRUTH else (TRUTH_SCRIPT,)
    problems += [Problem(made_by, target, text) for text in
                 check_record(source_folder / REPRESENTATION_RECORD, [('{} ({})'.format(p.name, 'code'), md5(p)) for p in code] +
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
    target = [results_target(row, c) for c in FITS] + ['benchmark/{}/{}/{}'.format(FOLDER, row, ROW_RECORD)]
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


# --- isomiR abundance (#697) ----------------------------------------------------------------------------------------
# de.R --type=isomir's results.tsv: the tested components of each contrast (test_production_agreement.py checks de.R)
RESULT_COLUMNS = ('contrast', 'component', 'parent', 'logFC', 'AveExpr', 't', 'P.Value', 'adj.P.Val', 'significant')
SHARE = 'share_{}_'              # usage.tsv's columns of a class's mean share in group a or b
Unit = collections.namedtuple('Unit', 'mature_id read_class read expected')
ABUNDANCE_NAMES = ('units', 'tested', 'null_p05', 'calls', 'called', 'called_abundance', 'called_usage', 'called_both', 'false_calls',
                   'wrong_direction', 'fdr', 'fc_bias', 'offset', 'fc_error', 'fc_shift_vs_truth', 'fc_error_vs_truth',
                   'other_tested', 'other_called', 'outside_tested', 'outside_called', 'same_sequence_tested', 'same_sequence_called')
ABUNDANCE_KEYS = tuple('isomir_abundance.' + n for n in ABUNDANCE_NAMES)
ABUNDANCE_SCORE_COLUMNS = ('row', 'mature_id', 'mature_name', 'category', 'class', 'expected_log2fc', 'component', 'logFC', 'P.Value',
                           'adj.P.Val', 'significant', 'status')
CALLED = 1.0                     # |expected log2 fold change| from which a unit counts in `called` (2-fold, as de.py's)


def read_results(text, path='results.tsv'):
    """de.R --type=isomir's results.tsv: [{column: value}], one contrast, each component once; ValueError otherwise."""
    reader = csv.DictReader(io.StringIO(text), delimiter='\t')
    missing = [c for c in RESULT_COLUMNS if c not in (reader.fieldnames or ())]
    if missing:
        raise ValueError('{}: no column {}'.format(path, ', '.join(missing)))
    rows = list(reader)
    contrasts = sorted({r['contrast'] for r in rows})
    if len(contrasts) > 1:
        raise ValueError('{}: {} contrasts ({}); the usage scenario has one'.format(path, len(contrasts), ', '.join(contrasts)))
    twice = sorted(c for c, n in collections.Counter(r['component'] for r in rows).items() if n > 1)
    if twice:
        raise ValueError('{}: components listed twice: {}'.format(path, ', '.join(twice[:5])))
    return rows


def abundance_units(truth_rows, truth, mixed):
    """{(mature_id, read class): Unit} that the isomiR abundance scores count (#697): each truth miRNA's read class (a
    usage.tsv share column) with an error-free read in a mixed sample (truth.tsv's rows, `mixed` the mixed samples),
    that read (the class's designed sequence; reads with a sequencing error, and edited reads, are no unit's), and its
    expected log2 fold change between the groups, group_b over group_a as the model's contrast: the miRNA's `log2fc`
    plus log2(share_b / share_a) of the class, the mean shares (usage.tsv). That is the change of the class's expected
    reads, so of a mean, not of the mean log that limma fits; the truth row shows what the method makes of it. An
    edited read counts as canonical in the shares, so a declaration that changes the edited share between the groups
    (synthetic.edited.group) gives a canonical read a change this does not model: the caller stops on it. ValueError
    when a class has two error-free reads, two classes of a miRNA one read, or a class with reads a share of 0."""
    usage = {r['mature_id']: r for r in truth_rows}
    columns = list(truth_rows[0]) if truth_rows else []
    classes = [c[len(SHARE.format('a')):] for c in columns if c.startswith(SHARE.format('a'))]
    reads = {}
    for row in truth:
        if row['sample'] in mixed and row['mature_id'] in usage and row['class'] in classes and int(row['errors']) == 0:
            key = (row['mature_id'], row['class'])
            if reads.setdefault(key, row['sequence']) != row['sequence']:
                raise ValueError('truth.tsv: {} has two error-free {} reads'.format(*key))
    by_read = {}
    for (i, c), read in reads.items():
        if by_read.setdefault((i, read), c) != c:
            raise ValueError('truth.tsv: one read of {} is in two classes, {} and {}'.format(i, by_read[(i, read)], c))
    units = {}
    for (i, c), read in sorted(reads.items()):
        a, b = float(usage[i][SHARE.format('a') + c]), float(usage[i][SHARE.format('b') + c])
        if not (a > 0 and b > 0):
            raise ValueError('usage.tsv: {} has {} reads, but a share of 0 in a group'.format(i, c))
        units[(i, c)] = Unit(i, c, read, float(usage[i]['log2fc']) + math.log2(b / a))
    return units


def median(values):
    values = [v for v in values if v is not None]
    return round(statistics.median(values), 4) if values else float('nan')


def abundance_score(results, units, truth_rows, unit_of, rank=None, by_class=False, reference=None, parents=()):
    """(metrics, scores rows, {unit: logFC}) of one row's isomiR abundance results (read_results) against `units`
    (abundance_units). A component is `<head>|<parent>`: for the truth row (`by_class`) the head is the read class and
    the parent the truth miRNA; for a route the head is the read, the parent counts the truth miRNA `unit_of(parent)`,
    and a component is the unit whose designed read it is. As in usage.score, a truth miRNA with several parents is
    scored by the first by `rank(parent)` of all the representation's parents (`parents`, with those of the results),
    whether or not its components passed the filter; the others' components are SAME_SEQUENCE; a parent
    that is no truth miRNA's is OUTSIDE; any other component (a read with a sequencing error, an edited read, a read of
    another miRNA or class) is `other`. All three are counted apart from the scores.

    Over the units (as de.py's scores of the miRNA model, with d the expected change): `tested`; `null_p05`, the share
    of the tested units with d = 0 whose p-value is below 0.05; `calls`; `called`, the share of the units with |d| at
    least CALLED called in its direction (an untested unit is not called), also per category of the unit's miRNA;
    `false_calls`, the share of the tested units with d = 0 called; `wrong_direction`, calls against a non-zero d;
    `fdr`, the share of calls on d = 0 or against d; `fc_bias`, the median of sign(d) (logFC - d) over the tested units
    with d other than 0, negative when changes are compressed; `offset`, the median logFC of those with d = 0;
    `fc_error`, the median absolute deviation of logFC - d around its median. Against the truth row's fits
    (`reference`, {unit: logFC}), over the units both test: `fc_shift_vs_truth`, the median of the differences, and
    `fc_error_vs_truth`, their median absolute deviation from it."""
    truth = {r['mature_id']: r for r in truth_rows}
    rank = rank or (lambda parent: parent)
    candidates = collections.defaultdict(set)
    for parent in set(parents) | {r['parent'] for r in results}:
        if unit_of(parent) in truth:
            candidates[unit_of(parent)].add(parent)
    chosen = {i: min(found, key=rank) for i, found in candidates.items()}
    by_read = {(u.mature_id, u.read): key for key, u in units.items()}
    found, apart = {}, []
    for r in results:
        parent, component = r['parent'], r['component']
        if not component.endswith('|' + parent):
            raise ValueError('component {!r} is not one of its parent {!r}'.format(component, parent))
        head, i = component[:-len(parent) - 1], unit_of(parent)
        key = (i, head) if by_class else by_read.get((i, head))
        status = OUTSIDE if i not in truth else SAME_SEQUENCE if parent != chosen[i] else TESTED if key in units else 'other'
        if status == TESTED:
            found[key] = r
        else:
            apart.append((status, i, r))
    lfc = {k: number(r['logFC']) for k, r in found.items()}
    p_value = {k: number(r['P.Value']) for k, r in found.items()}
    call = {k: r['significant'] == 'TRUE' for k, r in found.items()}
    d = {k: u.expected for k, u in units.items()}
    category = {k: truth[k[0]]['category'] for k in units}
    null = [k for k in found if d[k] == 0]
    calls = [k for k in found if call[k]]
    wrong = [k for k in calls if d[k] != 0 and not lfc[k] * d[k] > 0]
    right = lambda keys: share([k in found and call[k] and lfc[k] * d[k] > 0 for k in keys])
    big = [k for k in units if abs(d[k]) >= CALLED]
    errors = [lfc[k] - d[k] for k in found]
    centre = statistics.median(errors) if errors else 0.0
    out = {'units': len(units), 'tested': len(found), 'null_p05': share([p_value[k] < P for k in null]), 'calls': len(calls),
           'called': right(big), 'false_calls': share([call[k] for k in null]), 'wrong_direction': len(wrong),
           'fdr': round(sum(1 for k in calls if d[k] == 0 or k in wrong) / len(calls), 4) if calls else float('nan'),
           'fc_bias': median([math.copysign(1, d[k]) * (lfc[k] - d[k]) for k in found if d[k] != 0]),
           'offset': median([lfc[k] for k in null]), 'fc_error': median([abs(x - centre) for x in errors]),
           'fc_shift_vs_truth': float('nan'), 'fc_error_vs_truth': float('nan')}
    out.update({'called_' + c: right([k for k in big if category[k] == c]) for c in ('abundance', 'usage', 'both')})
    if reference is not None:
        differences = [lfc[k] - reference[k] for k in found if k in reference]
        shift = statistics.median(differences) if differences else 0.0
        out.update({'fc_shift_vs_truth': median(differences), 'fc_error_vs_truth': median([abs(x - shift) for x in differences])})
    for status, key in ((OUTSIDE, 'outside'), (SAME_SEQUENCE, 'same_sequence'), ('other', 'other')):
        out[key + '_tested'] = sum(1 for s, _, _ in apart if s == status)
        out[key + '_called'] = sum(1 for s, _, r in apart if s == status and r['significant'] == 'TRUE')
    fields = lambda r: [r['component'], r['logFC'], r['P.Value'], r['adj.P.Val'], r['significant']]
    rows = [[k[0], truth[k[0]]['mature_name'], category[k], k[1], round(d[k], 4)] +
            (fields(found[k]) + [TESTED] if k in found else ['', '', '', '', '', 'not tested']) for k in sorted(units, key=lambda k: (truth[k[0]]['mature_name'], k[1]))]
    rows += [[i, truth[i]['mature_name'] if i in truth else '', '', '', ''] + fields(r) + [status]
             for status, i, r in sorted(apart, key=lambda item: (item[0], item[2]['component']))]
    return {'isomir_abundance.' + k: out[k] for k in ABUNDANCE_NAMES}, rows, lfc


ABUNDANCE_INTRO = (
    'The isomiR abundance model (#697): each row\'s `isomir` representation through the DE analysis\'s isomir type (de.R `--type=isomir`, '
    'limma-voom on the isomiR components with the miRNA model\'s library sizes and normalisation factors, the defaults of '
    'smallrna/analysis/de.defaults.yaml), {group_b} against {group_a}. A unit is a truth miRNA\'s read class with an error-free read; '
    'its expected log2 fold change is the miRNA\'s log2fc plus log2(share_b / share_a) of the class (usage.tsv): 0 for the classes of '
    '`neither` miRNAs, the miRNA\'s change for those of `abundance` miRNAs, and the share\'s change, with the renormalised siblings, '
    'for `usage` and `both`. That is a change of the expected reads; limma fits mean log counts, which differ from it when a class\'s '
    'spread differs between the groups (a falling share has the larger log spread), so `truth`, the same model on the true reads of '
    'each class, shows what the method makes of it, and a route is best read against it (`*_vs_truth`). A route\'s unit is the '
    'component of the class\'s designed read on the parent that counts the miRNA. Of the units: `units`, `tested`; `null_p05`, the share '
    'of the tested units with no change whose p-value is below 0.05; `calls`; `called`, the share of the units changed at least 2-fold '
    'called in their direction (not tested counts as not called), also per category; `false_calls`, the share of the tested units '
    'without a change called; `wrong_direction`; `fdr`, calls without a change or against it over all calls; `fc_bias`, the median of '
    'sign(d) (logFC - d) over the changed units (negative: compressed); `offset`, the median logFC of the unchanged; `fc_error`, the median '
    'absolute deviation of logFC - d around its median; `fc_shift_vs_truth` and `fc_error_vs_truth`, the same of the differences to the '
    'truth\'s logFC over the units both test. Apart: components of reads with a sequencing error, edited reads and reads of another '
    'miRNA or class (`other`), of a parent that is no truth miRNA (`outside`), and of a truth miRNA\'s other parents (`same_sequence`). '
    'Every unit and component is in benchmark/{scores}. No intervals.')


def abundance_report_lines(point, rows, truth_rows, shas):
    """The report's section of the isomiR abundance scores: a table (metrics as rows, `rows` as columns) and each row's
    results.tsv SHA-256 (`shas`: {row: digest})."""
    groups = truth_rows[0]
    text = lambda v: '' if v is None or (isinstance(v, float) and v != v) else '{:g}'.format(v) if isinstance(v, float) else str(v)
    lines = ['', '## isomiR abundance (#697)', '',
             ABUNDANCE_INTRO.format(group_a=groups['group_a'], group_b=groups['group_b'], scores=ABUNDANCE_SCORES), '',
             '| metric | ' + ' | '.join(rows) + ' |', '|---' * (len(rows) + 1) + '|']
    lines += ['| {} | '.format(k[len('isomir_abundance.'):]) + ' | '.join(text(point[r].get(k)) for r in rows) + ' |' for k in ABUNDANCE_KEYS]
    lines += ['', 'results.tsv SHA-256: ' + '; '.join('{} `{}`'.format(r, s) for r, s in sorted(shas.items())) + '.']
    return lines
