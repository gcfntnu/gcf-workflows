"""Summary across evaluated benchmark projects: one section per dataset kind, a row per project, and per project a compact
table of the kind's headline metrics (rows) per method (columns), read from each project's `benchmark/metrics.tsv` and its
configuration (`benchmark/dataset.yaml`, `config.yaml`; lanes from `benchmark/samples.tsv`), with the reads its run
processed as recorded by the evaluation.
Written as Markdown or as one self-contained HTML file, by the output's extension; nothing is written into the
projects.

Datasets have different methods, and a metric may be missing from a project's table: both give empty cells.
"""
from collections import deque
from contextlib import contextmanager
import csv
import decimal
import html
import json
import math
import os
from pathlib import Path
import re
import secrets
import statistics
import sys
import urllib.parse

import de
import findings as findings_file
import evaluation
import figures as summary_figures
import imbalance as imbalance_series
import overview as overview_table

import yaml

# (kind, title, key metrics, what they show); a pool's kind is its `pool`
SECTIONS = [
    ('synthetic', 'Synthetic data',
     ['recovered', 'templated_recovered', 'precision', 'exact', 'misassigned', 'unplaced', 'near_spill', 'voom_called', 'voom_false_calls', 'voom_fdr',
      'isomir_recovered', 'decoy_as_mirna'],
     'Counts are compared per sample and miRBase accession. `recovered` sums the smaller of observed and true counts '
     'for each pair, divided by the total true count. `exact` is the fraction of positive-truth pairs with matching counts. '
     '`misassigned` and `unplaced` count reads on accessions absent from that sample’s truth and on names without a miRBase accession. '
     'The genome-wide dataset (#412) adds `templated_recovered` (#551: `recovered` against the genome-templated reads only, '
     'without non-templated tails and substitutions, the count the genome routes define), `precision` (the smaller counts over the observed ones), `near_spill` (reads above the truth '
     'on near-identical partners); there `misassigned` and `unplaced` are shares of the observed reads. Differential expression '
     'between its two groups (#447, `evaluate --de`) with the preset analysis (#527: limma-voom, edgeR\'s TMMwsp factors, the '
     'miRNAs edgeR\'s filterByExpr keeps): `voom_called` (miRNAs designed at least 2-fold apart, BH-adjusted p at most 0.05 in the '
     'designed direction), `voom_false_calls` (miRNAs designed not to change and called) and `voom_fdr` (the share of calls on '
     'unchanged miRNAs or in the wrong direction). edgeR\'s exact and GLM tests, the tests adjusted for the nuisance factor and '
     'the other normalisations are in each report. `isomir_recovered` (#454): the share of its true isomiR '
     'reads (no substitutions) a method reports as their own sequence on their miRNA; empty for methods without isomiR output. '
     '`decoy_as_mirna` (#412 PR 2): in probe samples of reads of other RNA classes (tRNA, rRNA, Y RNA, snoRNA, other ncRNA, '
     'mRNA, piRNA, precursor), the share a method counts as miRNAs (control subtracted); each report has it per class and '
     'source, the miRNAs they land on, and the recovery of miRBase matures inside other-class molecules.'),
    ('equimolar', overview_table.KIND_NAMES['equimolar'] + ' (equimolar)',
     ['detected', 'cv', 'within_2fold', 'spearman_vs_oracle', 'outside', 'unplaced', 'shifted_within_2fold', 'shifted_isomir_recovered'],
     'Scored `exact` entries share no miRNA accession with any other exact or shifted entry. The metrics are averaged across samples: '
     '`detected` and `cv` across these entries, `within_2fold` and `spearman_vs_oracle` against '
     'the oracle (the filtered reads counted by exact match to the pool sequences), over the entries the oracle counts in '
     'that sample only, so a shallow sample with few such entries can reach 1.0; `within_2fold` is the share with '
     '(method + 1) / (oracle + 1) within 2-fold. `outside` and `unplaced` are '
     'unweighted means of per-sample shares. Each denominator is all miRNA reads the method reported for that sample. '
     'The numerators are reads assigned to accessions with no exact or shifted entry in the analyzed pool and reads on names without a miRBase accession, respectively. '
     '`shifted_within_2fold`: the same for isomiRs of known amount (shifted entries), also with one added read. '
     '`shifted_isomir_recovered` (#454): the share of the oracle\'s reads of the shifted sequences a method reports as that '
     'sequence on its miRNA; empty for methods without isomiR output.'),
    ('ratiometric', overview_table.KIND_NAMES['ratiometric'] + ' (ratiometric)',
     ['median_abs_error', 'spearman_vs_design', 'called', 'false_calls', 'shifted_called', 'voom_called', 'voom_false_calls', 'voom_fdr',
      'voom_fc_shift_vs_oracle', 'voom_fc_error_vs_oracle', 'shifted_isomir_recovered'],
     'Observed log2(A/B) against the design: `median_abs_error`, `spearman_vs_design`, `called` (designed at least 2-fold '
     'apart and observed at least 2-fold in the designed direction), `false_calls` (designed less than 2-fold apart, '
     'observed at least 2-fold); `shifted_called` applies the same direction requirement to shifted sequences. '
     'Differential expression (#414, `evaluate --de`), with the preset\'s limma-voom (#527) on the workflow\'s library sizes, '
     'without normalisation factors (most pool sequences change by design): `voom_called` '
     '(designed at least 2-fold apart, BH-adjusted p at most 0.05 in the designed direction), `voom_false_calls` (designed '
     '1:1 and called) and `voom_fdr` (the share of calls on 1:1 sequences or in the wrong direction); against the oracle\'s '
     'fits on the same runs (#444), `voom_fc_shift_vs_oracle` (the median difference from its log2 fold changes, from the '
     'library sizes) and `voom_fc_error_vs_oracle` (the median absolute deviation from that shift, from the counts). edgeR\'s '
     'exact and GLM tests, the normalisation arms and the tests within each lab are in each report. `shifted_isomir_recovered` as for equimolar pools.'),
    ('biological', 'Biological samples and knockouts', ['mirna_reads', 'unplaced', 'detected', 'detected_all_samples', 'top10_share', 'isomir_share',
                                          'voom_null_called', 'voom_null_p05', 'detected.mirgenedb', 'detected.star', 'detected.mirbase_only',
                                          'knockout_mirna_share', 'knockout_surviving', 'knockout_surviving_expected',
                                          'knockout_surviving_unexpected', 'detected_unflagged', 'read_in_other_class'],
     'No known composition: `mirna_reads` is the rounded median per sample of reads assigned to a miRBase accession. '
     'The other metrics describe the share on names without a miRBase accession, '
     'miRNAs detected (at least 10 reads; median over samples) and in every sample, and the share of the 10 most abundant. '
     'Agreement between methods is in each report. `isomir_share` (#454): the share of a method\'s miRNA reads that are not the '
     'mature sequence; empty for methods without isomiR output. With null comparisons (#449, `evaluate --de`), with the preset '
     'analysis (#527: limma-voom, TMMwsp factors, filterByExpr): `voom_null_called`, the median share of tested miRNAs called '
     'when one group\'s samples, split in two at random, are tested against each other (every call is false), and `voom_null_p05`, '
     'the share of tested p-values of at most 0.05 (0.05 when calibrated). edgeR\'s tests are in each report. With '
     '`evaluate --mirgenedb` (#493): `detected.mirgenedb`, `detected.star` and `detected.mirbase_only`, the miRNAs detected per '
     'MirGeneDB stratum (listed, listed as a star arm, not listed); each report has the read shares and the disputed miRNAs. A dataset with '
     'knockout cells (#452): `knockout_mirna_share`, the miRNA reads per million filtered reads in the knockout that should '
     'remove miRNAs (DROSHA) relative to its control cells, and `knockout_surviving`, the miRNAs that keep more than 25% there; '
     'with the miRNAs expected to survive declared (#478; made without DROSHA, or inside another RNA class), '
     '`knockout_surviving_expected`, those of them that survive, and `knockout_surviving_unexpected`, the surviving miRNAs '
     'not expected. '
     'With the other RNA classes declared (#415): `detected_unflagged`, `detected` without the miRBase entries whose mature lies '
     'inside a tRNA, rRNA, Y RNA, snoRNA or other ncRNA, and `read_in_other_class`, the share of a method\'s miRNA reads (isomiR '
     'output) whose read lies inside such a molecule.'),
    ('mixture', overview_table.KIND_NAMES['mixture'],
     ['mirna_reads', 'detected', 'linearity_error', 'replicate_error', 'within_1_5fold', 'monotonic', 'voom_called', 'voom_wrong_direction',
      'voom_called_shared'],
     'Total RNA of two tissues of each subject mixed at known fractions (#451). No known composition: each mixture is predicted '
     'from the method\'s own counts of the subject\'s two pure samples, with a content ratio fitted per method and subject, so the scores '
     'show linear and consistent counting, not correct assignment. `linearity_error` is the median |log2(observed / predicted)| '
     'over miRNA-sample pairs with at least 10 predicted reads and `within_1_5fold` the share within 1.5-fold; '
     '`replicate_error`, the same error between technical replicates, is its floor. `monotonic`: tissue-specific miRNAs whose '
     'subject series never move against the trend. Differential expression between the mixtures\' fractions, paired by subject '
     '(`evaluate --de`), with the preset\'s limma-voom (#527) on the workflow\'s library sizes, without normalisation factors (most '
     'miRNAs change between fractions): `voom_called` (miRNAs the method expects at least 2-fold apart, called in that direction), '
     '`voom_wrong_direction` (the share of its calls against the expected direction) and `voom_called_shared` (`called` over '
     'the miRNAs every method expects at least 2-fold apart). edgeR\'s tests are in each report.'),
]
# the headline metrics of each kind's compact tables (#534), of its SECTIONS metrics, led by those the overview bins and
# findings cite: (metric, what it shows); the rest are in each project's report
HEADLINE = {
    'synthetic': [('recovered', 'share of true reads on the right miRNA'), ('precision', 'share of counted reads that are right'),
                  ('exact', 'share of counts exactly right'), ('voom_called', 'designed changes called (limma-voom)'),
                  ('decoy_as_mirna', 'share of other-RNA reads counted as miRNA')],
    'equimolar': [('within_2fold', 'share within 2-fold of the exact-match count'), ('spearman_vs_oracle', 'rank correlation with the exact-match count'),
                  ('cv', 'spread over equal amounts (CV)'), ('outside', 'share of its miRNA reads on miRNAs not in the pool')],
    'ratiometric': [('median_abs_error', 'ratio error (median |log2|)'), ('spearman_vs_design', 'rank correlation with the designed ratios'),
                    ('called', 'designed 2-fold changes seen 2-fold in their direction'),
                    ('false_calls', 'designed under 2-fold apart, seen 2-fold'),
                    ('voom_called', 'designed changes called (limma-voom)')],
    'biological': [('detected', 'miRNAs with 10+ reads (median per sample)'), ('mirna_reads', 'miRNA reads (median per sample)'),
                   ('unplaced', 'share of its miRNA reads on names without a miRBase accession'),
                   ('voom_null_p05', 'null comparisons: share with p ≤ 0.05 (0.05 when calibrated)'),
                   ('knockout_surviving_unexpected', 'miRNAs surviving the knockout, not expected (n)')],
    'mixture': [('linearity_error', 'error against the mixing model (median |log2|)'), ('within_1_5fold', 'share within 1.5-fold of the model'),
                ('replicate_error', 'error between replicates (median |log2|), the floor'),
                ('detected', 'miRNAs with 10+ reads (median per sample)'), ('voom_called', 'expected changes called (limma-voom)')],
}
FIXED = ['project', 'dataset', 'kit', 'samples', 'reads processed', 'reads per sample']
NUMERIC = ('samples', 'reads processed', 'reads per sample')
REAL = ('equimolar', 'ratiometric', 'biological', 'mixture')   # real reads: the reads per sample are the project's depth (#519)
MATCHED_DEPTHS = ('1M', '4M', '16M', 'full')   # depth's ladder (#409): the depths a matched-depth row is shown at (#519)


def read_tsv(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def read_project(project, out_dir):
    """A project's row: its description (FIXED, with a link to its report relative to `out_dir`) and its metrics
    {(metric, method): value}, the empty ones left out."""
    bench = project / 'benchmark'
    if not (bench / 'dataset.yaml').is_file():
        raise ValueError('{}: no benchmark/dataset.yaml; not a benchmark project (`benchmark.py prepare`)'.format(project))
    spec = yaml.safe_load((bench / 'dataset.yaml').read_text())
    kind = spec.get('pool') if spec.get('kind') == 'pool' else spec.get('kind')
    if kind not in [s[0] for s in SECTIONS]:
        raise ValueError('{}: dataset kind {!r} (pool {!r}) is not one of synthetic, pool (equimolar, ratiometric), biological, mixture'.format(
            project, spec.get('kind'), spec.get('pool')))
    table, record, intervals, routes = evaluation.read_evaluation(bench)
    columns = table[0][1:]
    values = {(row[0], c): v for row in table[1:] for c, v in zip(columns, row[1:]) if v != ''}
    if kind in ('synthetic', 'biological') and record.get('de_analysis') != 'preset':  # DE metrics of another analysis (#531, #532 reviews)
        values = {k: v for k, v in values.items() if not k[0].startswith(tuple(t + '_' for t in de.TESTS))}
    for ci in intervals:  # bootstrap intervals (#413): the value with its interval
        if (ci['metric'], ci['row']) in values and ci['low'] != '' and ci['high'] != '':
            values[(ci['metric'], ci['row'])] = '{} ({}–{})'.format(values[(ci['metric'], ci['row'])], ci['low'], ci['high'])
    config = yaml.safe_load((project / 'config.yaml').read_text())
    configured_samples = config['samples']
    samples = len(configured_samples)
    if kind == 'synthetic' and (spec.get('synthetic') or {}).get('mode') == 'genome':  # #412: mixed and probe samples
        mixed = sum(1 for row in read_tsv(bench / 'samples.tsv') if row['kind'] == 'mixed')
        samples = '{} mixed, {} probe'.format(mixed, samples - mixed)
    if kind == 'biological':
        rows = read_tsv(bench / 'samples.tsv')
        if len(rows) != samples or {row['sample'] for row in rows} != set(configured_samples):
            raise ValueError(f'{project}: samples.tsv must have exactly one row per configured sample')
        libraries = {row['library'] for row in rows if row['lane'] != 'merged'}
        if libraries:
            samples = '{} lanes of {} samples'.format(samples, len(libraries))
    # declared routes not evaluated (#448): their state fills their cells; none for evaluations before routes.tsv
    status = {row['route']: row['state'] for row in routes if row['state'] != 'evaluated'}
    # one draw of a synthetic set (#455): the declaration without its seed and route selection identifies the set
    synthetic = dict(spec.get('synthetic') or {})
    seed = record.get('synthetic_seed', synthetic.pop('seed', None))
    synthetic.pop('seed', None)
    synthetic.pop('no_probes', None)  # a draw prepared without its probe samples (--no-probes) is the same set: its mixed samples
    if synthetic.get('mode') == 'genome':  # drawn at the filter's minimum (#500); prepared before it was recorded, at 15
        synthetic.setdefault('min_length', 15)
    declaration = json.dumps(dict({k: v for k, v in spec.items() if k not in ('methods', 'not_selected')}, synthetic=synthetic),
                             sort_keys=True, default=str) if spec.get('kind') == 'synthetic' and not spec.get('variant') else None
    # a settings variant (#417) is compared with the project of the same dataset, samples, draw and reads processed (a read
    # cap at prepare changes them) run with the defaults
    base = {k: v for k, v in spec.items() if k not in ('methods', 'not_selected', 'variant')}
    identity = json.dumps([dict(base, synthetic=synthetic) if spec.get('kind') == 'synthetic' else base, seed, samples,
                           record.get('reads_processed')], sort_keys=True, default=str)
    report = os.path.relpath((bench / 'report.md').resolve(), out_dir)
    reads = record.get('reads_processed')
    per_sample = '{:,.0f}'.format(reads / len(configured_samples)) if reads is not None and kind in REAL and configured_samples else ''
    return kind, {'project': project.resolve().name, 'link': urllib.parse.quote(report), 'dataset': spec['name'], 'kit': spec['libprepkit'],
                  'samples': samples, 'reads processed': '' if reads is None else '{:,}'.format(reads), 'reads per sample': per_sample,
                  'depth': read_depth(bench / 'depth' / 'depth.tsv', columns),
                  'columns': columns, 'values': values,
                  'status': status, 'seed': seed, 'declaration': declaration, 'variant': spec.get('variant') or {}, 'identity': identity}


def read_depth(path, methods):
    """{(depth, method): {metric: value}} of a project's depth series (depth.tsv, #409) for `detected_10` and
    `mirna_reads` at MATCHED_DEPTHS, the evaluated routes only; empty without a series."""
    if not path.is_file():
        return {}
    out = {}
    for row in read_tsv(path):
        if row['depth'] in MATCHED_DEPTHS and row['method'] in methods and row['metric'] in ('detected_10', 'mirna_reads'):
            out.setdefault((row['depth'], row['method']), {})[row['metric']] = row['value']
    return out


def reads_text(value):
    """Reads in millions, two significant figures (e.g. 0.27M, 4.1M, 27M)."""
    number = float(value)
    return '{:.2g}M'.format(number / 1e6) if number < 1e8 else '{:,.0f}M'.format(number / 1e6)


def current_depth(row):
    """Whether a project's depth series is of its evaluation now: its full depth's miRNAs detected with 10 reads equal the
    evaluation's `detected` for every route (the same count from the same tables); a series left from an earlier
    evaluation (other reads) differs and is not shown (#537 review)."""
    for (depth, method), v in row['depth'].items():
        if depth == 'full':
            evaluated = number(str(row['values'].get(('detected', method), '')).split(' ')[0])
            if evaluated is None or number(v.get('detected_10')) != evaluated:
                return False
    return True


def matched_depth(sections):
    """(methods, [(project, link, depth, {method: cell})]): the projects with a depth series of their evaluation now
    (current_depth) at MATCHED_DEPTHS, each cell the miRNAs detected with at least 10 reads and the miRNA reads (medians
    per sample) at that depth."""
    rows = [row for section in sections for row in section[3] if row.get('depth') and current_depth(row)]
    methods = list(dict.fromkeys(m for row in rows for _, m in row['depth']))
    table = []
    for row in rows:
        for depth in MATCHED_DEPTHS:
            cells = {m: '{} ({})'.format(v['detected_10'], reads_text(v['mirna_reads'])) for (d, m), v in row['depth'].items()
                     if d == depth and 'detected_10' in v and 'mirna_reads' in v}
            if cells:
                table.append((row['project'], row['link'], 'full ({} per sample)'.format(row['reads per sample']) if depth == 'full'
                              and row['reads per sample'] else depth, cells))
    return methods, table


MATCHED_NOTE = ('Real-data detection depends on depth, and the projects run at different depths (`reads per sample` in each section). '
                'Here each project with a depth series (`benchmark.py depth`, #409) is shown at matched depths, its count tables thinned '
                'to the same reads per sample: miRNAs detected with at least 10 reads (median per sample), with the median miRNA reads per '
                'sample in parentheses; the share of a sample\'s reads that are miRNAs differs between projects, so equal depth is not '
                'equal miRNA reads. Within a project the routes are at the same depth already; this compares projects, and whether a '
                'route\'s gap holds at the depth of another project. A series stops at the depth every sample reaches. Differential '
                'expression and agreement by depth are in each project\'s `depth.md`.')


def matched_markdown(matched):
    methods, table = matched or ([], [])
    if not table:
        return []
    lines = ['', '## At matched depth', '', plain(MATCHED_NOTE), '',
             '| project | depth | ' + ' | '.join(markdown_cell(overview_table.route_name(m)) for m in methods) + ' |',
             '|---' * (len(methods) + 2) + '|']
    return lines + ['| [{}]({}) | {} | '.format(markdown_cell(p), link, markdown_cell(d)) + ' | '.join(markdown_cell(cells.get(m, '')) for m in methods) + ' |'
                    for p, link, d, cells in table]


def matched_html(matched):
    methods, table = matched or ([], [])
    if not table:
        return []
    head = ''.join('<th>{}</th>'.format(html.escape(h)) for h in ['project', 'depth'] + list(map(overview_table.route_name, methods)))
    trs = ['<tr><td><a href="{}">{}</a></td><td>{}</td>{}</tr>'.format(html.escape(link), html.escape(p), html.escape(d), ''.join(
        '<td class="num">{}</td>'.format(html.escape(cells.get(m, ''))) for m in methods)) for p, link, d, cells in table]
    return ['<h2>At matched depth</h2>', '<p>{}</p>'.format(inline_code(MATCHED_NOTE)),
            '<div class="scroll"><table><thead><tr>{}</tr></thead><tbody>'.format(head)] + trs + ['</tbody></table></div>']


def resolve_with_links(path):
    """Resolve a path and retain the traversed link entries, including links in link targets."""
    path = path.absolute()
    current = Path(path.anchor).resolve()
    remaining = deque(path.parts[1:])
    links = []
    while remaining:
        component = remaining.popleft()
        if component == '..':
            current = current.parent
            continue
        current /= component
        if current.is_symlink():
            links.append(current)
            if len(links) > 40:  # Linux pathname resolution limit
                raise ValueError(f'too many symbolic links in {path}')
            target = current.readlink()
            current = Path(target.anchor).resolve() if target.is_absolute() else current.parent
            remaining.extendleft(reversed(target.parts[1:] if target.is_absolute() else target.parts))
    return current, links


def summarize(projects, out_dir):
    """Sections with projects, metrics and method columns in order of appearance."""
    names = [p.resolve().name for p in projects]
    repeated = sorted({n for n in names if names.count(n) > 1})
    if repeated:
        raise ValueError('projects named alike: {}; the summary names a project by its directory'.format(', '.join(repeated)))
    by_kind = {}
    for project in projects:
        kind, row = read_project(project, out_dir)
        by_kind.setdefault(kind, []).append(row)
    sections = []
    for kind, title, keys, note in SECTIONS:
        rows = by_kind.get(kind)
        if not rows:
            continue
        methods = list(dict.fromkeys([c for row in rows for c in row['columns']] + [m for row in rows for m in row['status']]))
        present = {k for row in rows for k, _ in row['values']}  # the strata metrics (#493) get route states only where evaluated
        for row in rows:
            row['values'].update({(k, m): state for k in keys if k in present or k not in OPTIONAL for m, state in row['status'].items()})
        # a route not run in any of the section's projects is one line, not columns of states (#534)
        idle = [m for m in methods if all(m in row['status'] or m not in row['columns'] for row in rows)]
        metrics = [(k, [m for m in methods if m not in idle and any((k, m) in row['values'] for row in rows)]) for k in keys]
        metrics = [(k, ms) for k, ms in metrics if ms]
        states = {m: {row['status'][m] for row in rows if m in row['status']} for m in idle}
        note = note + (' ' + overview_table.idle_text(states, ' here') if idle else '')
        listed = dict(metrics)
        headline = [(k, label, listed[k]) for k, label in HEADLINE[kind] if k in listed]
        sections.append((title, note, metrics, rows, over_seeds(rows, metrics), settings_variants(rows, metrics), headline))
    return sections


OPTIONAL = {'detected.mirgenedb', 'detected.star', 'detected.mirbase_only'}  # metrics of an option (evaluate --mirgenedb, #493)


def number(value):
    """The value of a metric cell without its interval, or None (empty, a route state)."""
    try:
        return float(str(value).split(' ')[0])
    except ValueError:
        return None


def significant(value):
    """A compact table's cell (#534): the value to three significant figures without its interval, halves rounded up
    (640.5 -> 641), in full with thousands separators from 1,000 on (2,970,000, not 2.97e+06); a route state or a value
    that is not finite as it is."""
    x = number(value)
    if x is None or not math.isfinite(x):
        return str(value)
    d = decimal.Decimal(repr(x))
    d = d.quantize(decimal.Decimal(1).scaleb(d.adjusted() - 2), rounding=decimal.ROUND_HALF_UP).normalize() if d else decimal.Decimal(0)
    return format(d, ',f' if abs(d) >= 1000 else 'f')


def compact(row, headline):
    """A project's compact table (#534): (its routes, [(metric, label, [cell per route])]) of the section's headline
    metrics, the rows without a value left out and the routes with a cell in none of the rest."""
    finite = lambda v: number(v) is not None and math.isfinite(number(v))   # nan (e.g. a correlation over one sequence) is no value
    lines = [(k, label, ms) for k, label, ms in headline if any(finite(row['values'].get((k, m))) for m in ms)]
    routes = [m for m in dict.fromkeys(m for _, _, ms in lines for m in ms) if any((k, m) in row['values'] for k, _, _ in lines)]
    return routes, [(k, label, [significant(row['values'].get((k, m), '')) for m in routes]) for k, label, _ in lines]


def over_seeds(rows, metrics):
    """Projects of one synthetic declaration that differ only by the seed of the draw (#455), two seeds or more:
    [(dataset, seeds, [(metric, {method: (mean, low, high)}, order)])], `order` how many pairs of the methods with a
    value in every seed keep their order (higher, lower or equal) in every seed, '' with fewer than two such methods.
    Two projects with the same seed stop it: each seed is one draw."""
    groups = {}
    for row in rows:
        if row['declaration'] is not None and row['seed'] is not None:
            groups.setdefault(row['declaration'], []).append(row)
    out = []
    for members in groups.values():
        seeds = sorted(row['seed'] for row in members)
        repeated = sorted({seed for seed in seeds if seeds.count(seed) > 1})
        if repeated:
            raise ValueError('projects {} draw synthetic set {} with the same seed {}; a seed is one draw, so give each project its own'.format(
                ', '.join(row['project'] for row in members if row['seed'] in repeated), members[0]['dataset'], ', '.join(map(str, repeated))))
        if len(seeds) < 2:
            continue
        lines = []
        for k, ms in metrics:
            values = {m: [number(row['values'].get((k, m))) for row in members] for m in ms}
            complete = {m: v for m, v in values.items() if v and None not in v}
            spread = {m: (statistics.mean(v), min(v), max(v)) for m, v in complete.items()}
            sign = lambda x: (x > 0) - (x < 0)
            pairs = [(a, b) for i, a in enumerate(complete) for b in list(complete)[i + 1:]]
            kept = sum(len({sign(complete[a][i] - complete[b][i]) for i in range(len(members))}) == 1 for a, b in pairs)
            if spread:   # a metric no route has in every seed (e.g. the probe metrics of the one seed with probes) is left out
                lines.append((k, spread, '{} of {} pairs'.format(kept, len(pairs)) if pairs else ''))
        out.append((members[0]['dataset'], seeds, lines))
    return out


def settings_variants(rows, metrics):
    """Projects run with route settings changed (#417, `prepare --set`), each against the project of the same dataset,
    samples, draw and reads processed run with the defaults (metrics scored over the routes' shared features left
    out): [(dataset, default project, [(variant project, setting, route, [(metric, default value, variant value,
    flipped)])])]. `flipped`: [(route, value)] of the default project's other routes whose
    order with the varied route (higher, lower or equal) the setting changes. A variant without such a project is left
    out with a line on stderr; two such projects stop it."""
    defaults = {}
    for row in rows:
        if not row['variant']:
            defaults.setdefault(row['identity'], []).append(row)
    sign = lambda x: (x > 0) - (x < 0)
    out = {}
    for row in rows:
        if not row['variant']:
            continue
        if not defaults.get(row['identity']):  # e.g. a default project prepared from an earlier version of the declaration
            print('summary: settings variant {} ({}) has no project of the same dataset, samples and draw run with the defaults; '
                  'it is left out of the comparison'.format(row['project'], row['dataset']), file=sys.stderr)
            continue
        if len(defaults[row['identity']]) > 1:
            raise ValueError('projects {} run {} with the defaults; the settings variant {} needs one to compare with'.format(
                ', '.join(r['project'] for r in defaults[row['identity']]), row['dataset'], row['project']))
        base = defaults[row['identity']][0]
        setting = ', '.join('{} {}'.format(k, v) for k, v in sorted(row['variant'].items()))
        for route in sorted({key.split('.')[1] for key in row['variant']}):
            lines = []
            for k, ms in metrics:
                if '_shared' in k:  # scored over the features every route shares, so it depends on which routes ran
                    continue
                default, changed = number(base['values'].get((k, route))), number(row['values'].get((k, route)))
                if default is None or changed is None:
                    continue
                others = {m: number(base['values'].get((k, m))) for m in ms if m not in (route, 'oracle', 'truth')}
                lines.append((k, default, changed, [(m, x) for m, x in others.items() if x is not None and sign(default - x) != sign(changed - x)]))
            out.setdefault((base['dataset'], base['project']), []).append((row['project'], setting, route, lines))
    return [(dataset, project, entries) for (dataset, project), entries in out.items()]


VARIANTS_NOTE = ('Projects run with route settings changed (#417, `prepare --set`), each against the project of the same dataset, '
                 'samples and draw run with the defaults: per key metric, the route\'s value with the defaults and with the setting, '
                 'and the routes whose order with it (higher, lower or equal) the setting changes, with their values. A variant '
                 'without such a project is left out, named on stderr.')


def variant_rows(entries):
    """[metric, route, setting, default, variant, order changed against] of settings_variants() entries."""
    name = overview_table.route_name
    return [[k, name(route), '{} ({})'.format(setting, project), '{:.4g}'.format(default), '{:.4g}'.format(changed),
             ', '.join('{} {:.4g}'.format(name(m), x) for m, x in flipped)]
            for project, setting, route, lines in entries for k, default, changed, flipped in lines]


def seed_cell(spread):
    return '' if spread is None else '{:.4g} ({:.4g}–{:.4g})'.format(*spread)


INTRO = ('Headline metrics of each evaluated project, from its `metrics.tsv`: per section its projects, then per project a '
         'table of the metrics (rows) per route (columns), to three significant figures. Each project\'s `report.md` has all '
         'its metrics with their 95% bootstrap intervals and the differences between methods, and '
         '`smallrna/benchmark/README.md` defines them. `reads processed` is the reads the evaluated run filtered, from '
         'its cutadapt reports as recorded by `evaluate` (empty for another filter route, without the reports, or for an '
         'evaluation older than this record); `reads per sample`, its mean over the samples, is a real-data project\'s depth (#519). '
         '`not run` or `stopped` in a metric cell: a route the dataset declares that '
         'was not selected or not run (`benchmark/not_run.tsv`), or whose checks failed; the report\'s Routes section has '
         'the reason (#448). An empty metric cell: the metric is not in the project\'s table, the method lacks it, or the '
         'evaluation predates the route states; a metric no route of the project has is left out. `oracle` is the pool '
         'reads counted by exact match, the reference for the methods; `truth` (genome-wide synthetic data) is the true '
         'counts analysed as a method, the best its design allows.')


SEEDS_NOTE = ('The projects of this synthetic declaration that differ only by the seed of the draw (#455): per key metric '
              'and route, the mean over the seeds and their range in parentheses; `order`, how many pairs of the routes '
              'with a value in every seed keep their order (higher, lower or equal) in every seed. A route\'s cell is empty for a '
              'metric it does not have in every seed: the probe, decoy and overlap metrics of a declaration whose further seeds were '
              'prepared without probe samples (`prepare --no-probes`) are in the one project that has them, not here.')


def markdown_cell(value):
    # Character references stay inside a GFM cell, including inside a link label.
    text = html.escape(str(value)).replace('\r', ' ').replace('\n', ' ')
    for character in ('\\', '|', '[', ']', '*', '`', '~'):
        text = text.replace(character, f'&#{ord(character)};')
    # Intraword underscores are literal in GFM. Escape delimiter runs at word boundaries.
    return re.sub(r'(?<![a-zA-Z0-9])_|_(?![a-zA-Z0-9])', '&#95;', text)


def overview_markdown(view):
    """The overview's lines (overview.build), or [] without one: each cell the value and its bin."""
    if view is None:
        return []
    routes, cols, cells = view[:3]
    if not cols:   # every column uniform: the line alone
        return ['', '## Overview', '', plain(overview_table.NOTE)] + uniform_lines(view, markdown_cell)
    idle = overview_table.idle_routes(view)
    header = ['route'] + ['{}: {} {}'.format(c[0], c[1], overview_table.ARROW[c[2]]).strip() for c in cols]
    binned = sum(1 for c in cols if c[2])
    lines = ['', '## What this shows', ''] + ['- **{}**: {}; good on {} of {} columns.'.format(
        markdown_cell(overview_table.route_name(r)), 'poor on ' + '; '.join(poor).replace('|', '\\|') if poor else 'no poor column', len(good), binned)
        for r, good, poor in overview_table.strengths(view)] + [''] + [t + ' ' for t in overview_table.trade_offs(view)][:1] + \
        ([''] if overview_table.trade_offs(view) else []) + [plain(STRENGTHS_NOTE)]
    lines += ['', '## Overview', '', plain(overview_table.NOTE), '', '| ' + ' | '.join(map(markdown_cell, header)) + ' |', '|---' * len(header) + '|']
    for r in [r for r in routes if r not in idle]:
        texts = []
        for j, c in enumerate(cols):
            text, tag = cells[(r, j)]
            texts.append(text if tag in (None, text) else '{} {}'.format(text, overview_table.GLYPH.get(tag, '({})'.format(tag))))
        lines.append('| ' + ' | '.join(map(markdown_cell, [overview_table.route_name(r)] + texts)) + ' |')
    lines += ['', 'Bins: ✓ good, – intermediate, ✗ poor, ≈ the value\'s interval (or range over the sets) crosses a cut-off; '
              'they are fixed cut-offs, not tests of differences between routes.'] + uniform_lines(view, markdown_cell)
    if idle:
        lines += ['', markdown_cell(overview_table.idle_text(overview_table.idle_states(view)))]
    return lines + ['', 'Cut-offs (good / poor): ' + markdown_cell(overview_table.cutoffs(cols)) + '.']


def analysis_markdown(table):
    """The analysis overview (#527): tests × normalisations, not binned."""
    if not table:
        return []
    header, rows, sources = table[:3]
    mark = lambda row: ['**{}**'.format(markdown_cell(c)) if c else c for c in row[:2]] + [markdown_cell(c) for c in row[2:]] \
        if overview_table.is_preset(row) else list(map(markdown_cell, row))
    return (['', '## Analysis overview', '', plain(overview_table.ANALYSIS_NOTE), '', '| ' + ' | '.join(map(markdown_cell, header)) + ' |',
             '|---' * len(header) + '|'] + ['| ' + ' | '.join(mark(row)) + ' |' for row in rows] +
            ['', 'The preset is in bold. Projects: ' + '; '.join('{}: {}'.format(markdown_cell(h), markdown_cell(s))
                                                                for h, s in zip(header[2:], sources)) + '.'] + analysis_uniform(table, markdown_cell))


def analysis_uniform(table, escape):
    """The analysis overview's columns with one value in every row, as one line, each with its projects (#534)."""
    uniform = table[3] if len(table) > 3 else []
    return ['', escape('The same in every row: ' + '; '.join('{} {} (projects: {})'.format(h, v, s) for h, v, s in uniform) + '.')] if uniform else []


def analysis_html(table):
    if not table:
        return []
    header, rows, sources = table[:3]
    head = ''.join('<th>{}</th>'.format(html.escape(h)) for h in header)
    trs = ['<tr{}>{}</tr>'.format(' class="preset"' if overview_table.is_preset(row) else '', ''.join(
        '<td{}>{}</td>'.format(' class="num"' if i > 1 else '', html.escape(c)) for i, c in enumerate(row))) for row in rows]
    projects = ''.join('<li>{}: {}</li>'.format(html.escape(h), html.escape(s)) for h, s in zip(header[2:], sources))
    return (['<h2>Analysis overview</h2>', '<p>{}</p>'.format(inline_code(overview_table.ANALYSIS_NOTE)),
             '<div class="scroll"><table><thead><tr>{}</tr></thead><tbody>'.format(head)] + trs + ['</tbody></table></div>',
             '<p>The preset is in bold.</p><details><summary>The projects behind each column</summary><ul>{}</ul></details>'.format(projects)] +
            ['<p>{}</p>'.format(line) for line in analysis_uniform(table, html.escape) if line])


def project_link(row):
    return '[{}]({})'.format(markdown_cell(row['project']), row['link'])


def markdown(sections, view=None, analysis=None, matched=None, checked=None):
    lines = ['# Small-RNA benchmark summary', '', plain(INTRO)] + findings_markdown(checked) + overview_markdown(view) + analysis_markdown(analysis)
    name = overview_table.route_name
    for title, note, metrics, rows, seeds, variants, headline in sections:
        lines += ['', '## ' + title, '', plain(note), '', '| ' + ' | '.join(map(markdown_cell, FIXED)) + ' |', '|---' * len(FIXED) + '|']
        lines += ['| ' + ' | '.join([project_link(row)] + [markdown_cell(row[k]) for k in FIXED[1:]]) + ' |' for row in rows]
        for row in rows:   # per project its headline metrics, the project's link in the corner (#534)
            routes, table = compact(row, headline)
            if table:
                lines += ['', '| ' + ' | '.join([project_link(row)] + [markdown_cell(name(m)) for m in routes]) + ' |', '|---' * (len(routes) + 1) + '|']
                lines += ['| ' + ' | '.join([markdown_cell('{}: {}'.format(k, label))] + list(map(markdown_cell, cells))) + ' |' for k, label, cells in table]
        for dataset, used, table in seeds:
            methods = list(dict.fromkeys(m for _, spread, _ in table for m in spread))
            lines += ['', '### {} over seeds {}'.format(markdown_cell(dataset), ', '.join(map(str, used))), '', plain(SEEDS_NOTE), '',
                      '| metric | ' + ' | '.join(markdown_cell(name(m)) for m in methods) + ' | order |', '|---' * (len(methods) + 2) + '|']
            lines += ['| ' + ' | '.join([markdown_cell(k)] + [markdown_cell(seed_cell(spread.get(m))) for m in methods] + [order]) + ' |'
                      for k, spread, order in table]
        for dataset, project, entries in variants:
            lines += ['', '### {}: settings against {}'.format(markdown_cell(dataset), markdown_cell(project)), '', plain(VARIANTS_NOTE), '',
                      '| metric | route | setting (project) | default | setting | order changed against |', '|---' * 6 + '|']
            lines += ['| ' + ' | '.join(map(markdown_cell, cells)) + ' |' for cells in variant_rows(entries)]
    lines += matched_markdown(matched)
    return '\n'.join(lines) + '\n'


STYLE = '''
:root { --bg: #ffffff; --fg: #1f2328; --muted: #59636e; --line: #d1d9e0; --head: #f6f8fa; --link: #0969da; }
@media (prefers-color-scheme: dark) {
  :root { --bg: #0d1117; --fg: #e6edf3; --muted: #9198a1; --line: #3d444d; --head: #151b23; --link: #4493f8; }
}
body { background: var(--bg); color: var(--fg); font: 14px/1.5 system-ui, sans-serif; margin: 0 auto; padding: 16px; max-width: 1600px; }
h1 { font-size: 1.5em; } h2 { font-size: 1.2em; margin-top: 2em; }
p { color: var(--muted); max-width: 70em; }
a { color: var(--link); }
code { font-size: 0.95em; }
.scroll { overflow-x: auto; }
table { border-collapse: collapse; font-variant-numeric: tabular-nums; }
th, td { border: 1px solid var(--line); padding: 3px 8px; white-space: nowrap; }
thead th { background: var(--head); }
td.num { text-align: right; }
table.compact { margin: 0.8em 0; }
table.compact th:first-child { text-align: left; }
table.compact td:first-child { white-space: normal; min-width: 18em; max-width: 28em; }
:root { --good: #cfe2f6; --good-fg: #0b3a6e; --mid: #f1f1f1; --mid-fg: #1f2328; --poor: #c2531c; --poor-fg: #ffffff; --na: #f6f6f6; }
@media (prefers-color-scheme: dark) {
  :root { --good: #1d3b5c; --good-fg: #cfe2f6; --mid: #2a2f35; --mid-fg: #e6edf3; --poor: #d0612a; --poor-fg: #ffffff; --na: #1a1f25; }
}
@media (min-width: 640px) {  /* on a narrow screen a sticky first column would leave no room for the values */
  table th.route, table td:first-child, table thead tr:first-child th:first-child { position: sticky; left: 0; background: var(--bg); z-index: 1; }
}
table thead tr:first-child th:first-child { background: var(--head); z-index: 2; }
thead th.route { background: var(--head); }
.glyph { font-weight: 600; }
section.findings ol > li { margin: 0.6em 0; }
section.findings p.claim { color: var(--fg); font-weight: 600; margin: 0; }
section.findings ul.evidence, section.findings p.see, section.findings p.caveat { color: var(--muted); margin: 0.2em 0; font-size: 0.95em; }
section.findings .flag { color: var(--poor); font-weight: 400; }
tr.preset td { font-weight: 700; }
section.shows { border: 1px solid var(--line); border-radius: 6px; padding: 4px 16px; margin: 1em 0; }
section.shows li { margin: 2px 0; }
details summary { cursor: pointer; color: var(--muted); }
table.overview td.good, .key.good { background: var(--good); color: var(--good-fg); }
table.overview td.intermediate, .key.intermediate { background: var(--mid); color: var(--mid-fg); }
table.overview td.poor, .key.poor { background: var(--poor); color: var(--poor-fg); }
table.overview td.na { background: var(--na); color: var(--muted); }
table.overview td.unclear, .key.unclear { background: var(--bg); color: var(--fg); outline: 1px dashed var(--line); outline-offset: -3px; }
p.trade { color: var(--fg); }
table.overview th.route { text-align: left; }
.key { display: inline-block; padding: 1px 8px; margin-right: 6px; border-radius: 3px; }
figure { margin: 1.5em 0 2.5em; }
figure img { max-width: 100%; height: auto; background: #ffffff; border-radius: 4px; }
figcaption { color: var(--muted); max-width: 70em; margin-top: 0.5em; }
'''


ISSUE = (re.compile(r'\s*\(#\d+(?: PR \d+)?\)'), re.compile(r'\(#\d+(?: PR \d+)?[,;:]\s*'), re.compile(r'#\d+(?: PR \d+)?[:,]\s+'),
         re.compile(r',?\s*#\d+(?: PR \d+)?(?=\))'), re.compile(r'\s*#\d+\b'))


def plain(text):
    """Reader-facing text without issue numbers (#534): `(#412)` and `#412 PR 2` go, `(#527: limma-voom` keeps its words."""
    text = ISSUE[0].sub('', text)
    text = ISSUE[1].sub('(', text)
    text = ISSUE[2].sub('', text)
    text = ISSUE[3].sub('', text)   # `(x, #409)`: `(x)`
    return ISSUE[4].sub('', text)


def inline_code(text):
    """Escaped text with `code` spans as <code>, without issue numbers."""
    text = plain(text)
    parts = html.escape(text).split('`')
    return ''.join('<code>{}</code>'.format(p) if i % 2 else p for i, p in enumerate(parts))


FINDINGS_NOTE = ('What the benchmark shows, written by its readers. Each cited value is shown as the evaluations hold it now, '
                 'with its 95% interval where there is one; a finding whose values have moved since it was written is marked '
                 'stale, one whose project is not in this summary unchecked.')
FLAG = {findings_file.STALE: ' (stale: a cited value has moved)', findings_file.UNCHECKED: ' (unchecked: a cited value is not in this summary)',
        findings_file.CURRENT: ''}


def findings_markdown(checked):
    if not checked:
        return []
    lines = ['', '## Findings', '', FINDINGS_NOTE, '']
    for i, (f, status, results) in enumerate(checked, 1):
        lines.append('{}. **{}**{}'.format(i, f['claim'].strip(), FLAG[status]))
        lines.append('   Evidence: ' + '; '.join(findings_file.evidence_text(*r) for r in results) + '.')
        lines += ['   See: {}.'.format(f['see'].strip().rstrip('.'))] if f.get('see') else []
        lines += ['   Caveat: {}'.format(f['caveat'].strip())] if f.get('caveat') else []
    return lines


def findings_html(checked):
    if not checked:
        return []
    items = []
    for f, status, results in checked:
        evidence = ''.join('<li>{}</li>'.format(html.escape(findings_file.evidence_text(*r))) for r in results)
        items.append('<li class="finding {}"><p class="claim">{}{}</p><ul class="evidence">{}</ul>{}{}</li>'.format(
            status, html.escape(f['claim'].strip()), '<span class="flag">{}</span>'.format(html.escape(FLAG[status])) if FLAG[status] else '',
            evidence, '<p class="see">See: {}.</p>'.format(html.escape(f['see'].strip().rstrip('.'))) if f.get('see') else '',
            '<p class="caveat">Caveat: {}</p>'.format(html.escape(f['caveat'].strip())) if f.get('caveat') else ''))
    return ['<section class="findings"><h2>Findings</h2><p>{}</p><ol>{}</ol></section>'.format(html.escape(FINDINGS_NOTE), ''.join(items))]


def uniform_lines(view, escape):
    """The overview's uniform columns as one line (#534): no route differs on them."""
    uniform = view[4] if len(view) > 4 else []
    if not uniform:
        return []
    parts = ['{}: {} ({}; {})'.format(c[0], c[1], b, ', '.join('{} {}'.format(overview_table.route_name(r), v) for r, v in values.items()))
             for c, b, values in uniform]
    return ['', escape('No route differs on: ' + '; '.join(parts) + '.')]


def overview_html(view):
    """The overview's HTML (overview.build), or [] without one: each cell coloured by its bin."""
    if view is None:
        return []
    routes, cols, cells = view[:3]
    if not cols:
        return ['<h2>Overview</h2>', '<p>{}</p>'.format(inline_code(overview_table.NOTE))] + \
            ['<p>{}</p>'.format(line) for line in uniform_lines(view, html.escape) if line]
    groups = []
    for c in cols:
        if groups and groups[-1][0] == c[0]:
            groups[-1][1] += 1
        else:
            groups.append([c[0], 1])
    idle = overview_table.idle_routes(view)
    top = '<th rowspan="2" class="route">route</th>' + ''.join('<th colspan="{}">{}</th>'.format(n, html.escape(g)) for g, n in groups)
    sub = ''.join('<th title="{}">{} {}</th>'.format(html.escape('good / poor: ' + overview_table.cutoff(c)) if overview_table.cutoff(c) else '',
                                                    html.escape(c[1]), overview_table.ARROW[c[2]]) for c in cols)
    trs = []
    for r in [r for r in routes if r not in idle]:
        tds = []
        for j in range(len(cols)):
            text, tag = cells[(r, j)]
            css = tag if tag in (overview_table.GOOD, overview_table.INTERMEDIATE, overview_table.POOR, overview_table.UNCLEAR) \
                else 'na' if tag or text == 'n/a' else ''
            glyph = overview_table.GLYPH.get(tag)
            tds.append('<td class="num {}">{}{}</td>'.format(css, html.escape(text), ' <span class="glyph">{}</span>'.format(glyph) if glyph else ''))
        trs.append('<tr><th class="route">{}</th>{}</tr>'.format(html.escape(overview_table.route_name(r)), ''.join(tds)))
    legend = ''.join('<span class="key {}">{} {}</span>'.format(k, overview_table.GLYPH[k], k)
                     for k in (overview_table.GOOD, overview_table.INTERMEDIATE, overview_table.POOR, overview_table.UNCLEAR))
    binned = sum(1 for c in cols if c[2])
    name = overview_table.route_name
    shows = ['<li><b>{}</b>: {}; good on {} of {} columns.</li>'.format(html.escape(name(r)), html.escape('poor on ' + '; '.join(poor)) if poor
                                                                         else 'no poor column', len(good), binned)
             for r, good, poor in overview_table.strengths(view)]
    trade = ''.join('<p class="trade">{}</p>'.format(inline_code(t)) for t in overview_table.trade_offs(view))
    return (['<section class="shows"><h2>What this shows</h2><ul>'] + shows + ['</ul>{}<p>{}</p></section>'.format(trade, inline_code(STRENGTHS_NOTE)),
             '<h2>Overview</h2>', '<p>{}</p>'.format(inline_code(overview_table.NOTE)),
             '<div class="scroll"><table class="overview"><thead><tr>{}</tr><tr>{}</tr></thead><tbody>'.format(top, sub)] + trs + [
            '</tbody></table></div>', '<p class="legend">{} Fixed cut-offs, not tests of differences between routes; ≈: the '
            'value\'s interval (or range over the sets) crosses a cut-off; each header\'s tooltip gives its cut-offs.</p>'.format(legend)] +
            ['<p>{}</p>'.format(line) for line in uniform_lines(view, html.escape) if line] +
            (['<p>{}</p>'.format(html.escape(overview_table.idle_text(overview_table.idle_states(view))))] if idle else []) +
            ['<details><summary>Cut-offs (good / poor)</summary><p>{}.</p></details>'.format(html.escape(overview_table.cutoffs(cols)))])


FIGURES_NOTE = 'Figures need matplotlib, which is not installed where this summary was written.'
STRENGTHS_NOTE = ('From the overview\'s bins below, per route: its poor columns, and how many of the binned columns it is good on. '
                  'A bin is a fixed cut-off on a value with its own uncertainty: read the values and, for close calls, the intervals '
                  'in each report.')


DEPTH_FIGURE = 'Sequencing depth'   # depth figures sit with the matched-depth table, not among the route comparisons (#534)


def figures_html(figures, depth=False, heading='Figures'):
    """The figures' HTML (figures.build): each an embedded PNG with its caption; a note when matplotlib was missing (None).
    `depth`: the depth figures alone, else the others."""
    if figures is None:
        return [] if depth else ['<h2>{}</h2>'.format(heading), '<p>{}</p>'.format(FIGURES_NOTE)]
    figures = [f for f in figures if f[0].startswith(DEPTH_FIGURE) == depth]
    if not figures:
        return []
    out = [] if depth else ['<h2>{}</h2>'.format(heading)]
    for title, png, caption in figures:
        out.append('<figure><img src="data:image/png;base64,{}" alt="{}"><figcaption>{}</figcaption></figure>'.format(
            png, html.escape(title), inline_code(caption)))
    return out


KIND_OF = {title: kind for kind, title, _, _ in SECTIONS}


def section_figures_html(figures):
    return ['<figure class="section"><img src="data:image/png;base64,{}" alt="{}"><figcaption>{}</figcaption></figure>'.format(
        png, html.escape(title), inline_code(caption)) for title, png, caption in figures]


def html_page(sections, view=None, figures=(), analysis=None, matched=None, checked=None, section_figures=None):
    body = ['<h1>Small-RNA benchmark summary</h1>', '<p>{}</p>'.format(inline_code(INTRO))] + findings_html(checked) + overview_html(view) + \
        analysis_html(analysis) + \
        figures_html(figures)
    name = overview_table.route_name
    link = lambda row: '<a href="{}">{}</a>'.format(html.escape(row['link']), html.escape(row['project']))
    for title, note, metrics, rows, seeds, variants, headline in sections:
        head = ''.join('<th>{}</th>'.format(k) for k in FIXED)
        trs = ['<tr><td>{}</td>{}</tr>'.format(link(row), ''.join('<td{}>{}</td>'.format(' class="num"' if k in NUMERIC else '', html.escape(str(row[k])))
                                                                  for k in FIXED[1:])) for row in rows]
        body += ['<h2>{}</h2>'.format(html.escape(title)), '<details><summary>What the metrics mean</summary><p>{}</p></details>'.format(inline_code(note)),
                 '<div class="scroll"><table><thead><tr>{}</tr></thead><tbody>'.format(head)] + trs + ['</tbody></table></div>']
        body += section_figures_html((section_figures or {}).get(KIND_OF[title], []))   # the section's figure, before its projects' tables (#534)
        for row in rows:   # per project its headline metrics, the project's link in the corner (#534)
            routes, table = compact(row, headline)
            if table:
                head = '<th>{}</th>'.format(link(row)) + ''.join('<th>{}</th>'.format(html.escape(name(m))) for m in routes)
                trs = ['<tr><td><code>{}</code>: {}</td>{}</tr>'.format(html.escape(k), html.escape(label), ''.join(
                    '<td class="num">{}</td>'.format(html.escape(c)) for c in cells)) for k, label, cells in table]
                body += ['<div class="scroll"><table class="compact"><thead><tr>{}</tr></thead><tbody>'.format(head)] + trs + ['</tbody></table></div>']
        for dataset, used, table in seeds:
            methods = list(dict.fromkeys(m for _, spread, _ in table for m in spread))
            head = ''.join('<th>{}</th>'.format(html.escape(m)) for m in ['metric'] + list(map(name, methods)) + ['order'])
            trs = ['<tr><td>{}</td>{}<td>{}</td></tr>'.format(html.escape(k), ''.join('<td class="num">{}</td>'.format(
                html.escape(seed_cell(spread.get(m)))) for m in methods), html.escape(order)) for k, spread, order in table]
            body += ['<h3>{} over seeds {}</h3>'.format(html.escape(dataset), html.escape(', '.join(map(str, used)))),
                     '<p>{}</p>'.format(inline_code(SEEDS_NOTE)),
                     '<div class="scroll"><table><thead><tr>{}</tr></thead><tbody>'.format(head)] + trs + ['</tbody></table></div>']
        for dataset, project, entries in variants:
            head = ''.join('<th>{}</th>'.format(h) for h in ('metric', 'route', 'setting (project)', 'default', 'setting', 'order changed against'))
            trs = ['<tr>{}</tr>'.format(''.join('<td{}>{}</td>'.format(' class="num"' if i in (3, 4) else '', html.escape(c)) for i, c in enumerate(cells)))
                   for cells in variant_rows(entries)]
            body += ['<h3>{}: settings against {}</h3>'.format(html.escape(dataset), html.escape(project)), '<p>{}</p>'.format(inline_code(VARIANTS_NOTE)),
                     '<div class="scroll"><table><thead><tr>{}</tr></thead><tbody>'.format(head)] + trs + ['</tbody></table></div>']
    body += matched_html(matched) + figures_html(figures, depth=True)
    return ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1">\n<title>Small-RNA benchmark summary</title>\n'
            '<style>{}</style>\n</head>\n<body>\n{}\n</body>\n</html>\n'.format(STYLE, '\n'.join(body)))


def directory_ancestors(directory):
    """Directory identities through the mounted tree, starting from the open output directory."""
    identities = set()
    current = os.dup(directory)
    try:
        while True:
            info = os.fstat(current)
            identity = (info.st_dev, info.st_ino)
            if identity in identities:  # At the filesystem namespace root, .. is the same directory.
                return identities
            identities.add(identity)
            parent = os.open('..', getattr(os, 'O_PATH', os.O_RDONLY) | os.O_DIRECTORY, dir_fd=current)
            os.close(current)
            current = parent
    finally:
        os.close(current)


def validate_destination(projects, entry, directory, directory_links):
    """Check the bound directory entry against the project locations and their link chains."""
    opened = os.fstat(directory)
    check_directory_identity(directory, entry.parent)
    ancestors = directory_ancestors(directory)
    final, file_links = resolve_with_links(entry)
    destinations = {entry, final, *directory_links, *file_links}
    for project in projects:
        bench = project / 'benchmark'
        project_dirs = {project.resolve(), bench.resolve()}
        # A mounted project may have a second absolute path. Check the opened
        # directory and its parents even for a previously unused output name.
        for root in project_dirs:
            try:
                info = root.stat()
            except FileNotFoundError:
                continue  # read_project diagnoses unprepared projects.
            if (info.st_dev, info.st_ino) in ancestors:
                raise ValueError(f'the output {entry} is inside the project {project}')
        sources = [project / 'config.yaml', *(bench / name for name in
                   ('dataset.yaml', 'metrics.tsv', 'report.md', '.evaluation.lock', 'evaluation.json', 'truth.tsv', 'samples.tsv',
                    'pool.tsv', 'per_sequence.tsv', 'agreement.tsv',
                    *evaluation.EXTRA_FILES, *('imbalance/' + name for name in imbalance_series.FILES), 'depth/depth.tsv'))]
        inputs = set()
        for source in sources:
            target, links = resolve_with_links(source)
            inputs.update([target, *links])
        # Compare directory entries, not file inodes. Replacing a separate hard
        # link outside a project preserves the project file.
        same_entry = any(path.name == entry.name and os.path.samestat(path.parent.stat(), opened) for path in inputs)
        if same_entry or destinations & inputs or any(path.is_relative_to(root) for path in destinations for root in project_dirs):
            raise ValueError(f'the output {entry} is inside the project {project} or aliases one of its inputs')


@contextmanager
def open_directory(path):
    """Pin a resolved Linux directory, refusing links substituted during traversal."""
    flags = getattr(os, 'O_PATH', os.O_RDONLY) | os.O_DIRECTORY | os.O_NOFOLLOW
    fd = os.open(path.anchor, flags)
    try:
        for part in path.parts[1:]:
            child = os.open(part, flags, dir_fd=fd)
            os.close(fd)
            fd = child
        yield fd
    finally:
        os.close(fd)


def check_directory_identity(directory, path, *, follow_symlinks=False):
    if not os.path.samestat(os.fstat(directory), path.stat(follow_symlinks=follow_symlinks)):
        raise ValueError(f'the summary directory moved during publication: {path}')


def write(projects, output, findings=None):
    """Write the summary of `projects` to `output` (.md or .html), with the curated `findings` file first when given
    (findings.py)."""
    # Inspect the supplied filename before Path removes trailing slashes or ".".
    name = os.path.basename(output)
    render = {'.md': markdown, '.html': html_page}.get(Path(name).suffix)
    if render is None:
        raise ValueError('--output {}: the extension must be .md or .html'.format(output))
    projects, output = [Path(p).resolve(strict=True) for p in projects], Path(output)
    requested_parent = output.parent
    parent, links = resolve_with_links(requested_parent)
    output = parent / output.name
    with open_directory(parent) as directory:
        # Kernel lookup of the original spelling must reach this directory.
        # Lexically removing ".." can otherwise skip a missing or non-directory entry.
        check_directory_identity(directory, requested_parent, follow_symlinks=True)
        validate_destination(projects, output, directory, links)
        sections = summarize(projects, output.parent)
        # the figures only in HTML: a Markdown summary stays one text file
        draws = {row['project']: (row['declaration'], row['seed']) for section in sections for row in section[3]}   # one point per seed (#534)
        extra = {'figures': summary_figures.build(projects), 'section_figures': summary_figures.sections(projects, draws)} \
            if Path(name).suffix == '.html' else {}
        checked = None
        if findings:
            if Path(findings).resolve() == output.resolve():
                raise ValueError('--output {} is the findings file'.format(output))
            checked = findings_file.check(findings_file.read(findings), sections, current_depth)
        text = render(sections, overview_table.build(projects), analysis=overview_table.analysis(projects), matched=matched_depth(sections),
                      checked=checked, **extra)
        check_directory_identity(directory, output.parent)
        temporary = '.summary-' + secrets.token_hex(16)
        fd = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666, dir_fd=directory)
        try:
            with os.fdopen(fd, 'w', encoding='utf-8') as stream:
                stream.write(text)
            validate_destination(projects, output, directory, links)
            os.replace(temporary, output.name, src_dir_fd=directory, dst_dir_fd=directory)
        except BaseException:
            os.unlink(temporary, dir_fd=directory)
            raise
        check_directory_identity(directory, output.parent)
    return output
