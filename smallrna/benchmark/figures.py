"""Figures of the HTML summary (#338), each a PNG embedded in the page with a plain-language title and caption:

- how sure the per-route results are: a dot per route with its bootstrap interval (#413), for the equal-amount pools
  (within 2-fold of the exact-match count), one synthetic set (reads on the right miRNA) and the mixture (within
  1.5-fold of the mixing proportions);
- changes called where there are none: the null comparisons (#449) of a biological project, per test;
- sequencing depth: per abundance stratum the share of the full data's miRNAs still seen in fewer reads, and the new
  miRNAs per doubling of depth, from `benchmark depth` (#409) in a project's `benchmark/depth/`.

And one figure per section of the page (#534, `sections`), read from the projects' evaluation files: synthetic data (the
key metrics per route, a point per seed), equal-amount pools (per-sequence log2 ratio to the oracle, a panel per kit),
set-ratio pools (observed against designed log2(A/B), a panel per route), the tissue mixture (the error against the
mixing model per abundance stratum, with the replicate error as its floor), biological samples (detection and the
routes' pairwise agreement) and knockouts (the miRNAs surviving, expected or not). A route keeps its colour and place in
every figure and is named in text beside its marks.

Projects are taken by what they declare and hold, as in the overview (overview.py); settings variants are left out.
A figure without a project is left out, and all of them without matplotlib.
"""
import base64
import io
import math
import re

import statistics
import textwrap

import abundance
import overview
import pool

# a fixed colour per route, so a route keeps its colour across figures; other routes are grey
ROUTE_COLOR = {'unitas': '#2a78d6', 'mirge3': '#eb6834', 'tesmall': '#1baf7a', 'tinyrna': '#eda100', 'smrnaseq': '#e87ba4',
               'biocore_htseq': '#008300', 'biocore_miraligner': '#6250d6', 'mirflowz': '#9b2f6e'}
OTHER = '#8a9199'
INK, INK2, GRID = '#1d2125', '#5b6168', '#e3e6ea'
STRATUM_SHADES = ['#164a8a', '#2a78d6', '#7fb0ea', '#b9d3f3']  # more to fewer reads per million; the lowest stratum is orange
LOWEST = '#eb6834'
STYLE = {'font.family': 'DejaVu Sans', 'font.size': 9.5, 'axes.edgecolor': '#9aa1a8', 'axes.labelcolor': INK2, 'xtick.color': INK2,
         'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False}
NULL_TESTS = (('edger', 'edgeR exact test'), ('edger_glm', 'edgeR GLM'), ('voom', 'limma-voom'))


def available():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def encoded(fig):
    """The figure as base64 PNG; the figure is closed."""
    import matplotlib.pyplot as plt
    buffer = io.BytesIO()
    fig.savefig(buffer, format='png', dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return base64.b64encode(buffer.getvalue()).decode('ascii')


def headline(ax, title, subtitle, lines=None):
    """A bold title over a grey subtitle, both left-aligned above the axes; `lines` the subtitle lines to make room for,
    so panels side by side align their titles."""
    lines = max(lines or 0, subtitle.count('\n') + 1)
    ax.annotate(subtitle, (0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.2, color=INK2,
                va='bottom', linespacing=1.25)
    ax.annotate(title, (0, 1), xycoords='axes fraction', xytext=(0, 6 + 12.5 * lines + 5), textcoords='offset points', fontsize=10.5,
                color=INK, weight='bold', va='bottom')


def routes_of(projects):
    return list(dict.fromkeys(c for p in projects for c in p.columns + list(p.status) if c not in ('oracle', 'truth')))


def label(route):
    return overview.route_name(route)


def has_interval(project, metric):
    return any(m == metric for m, _ in project.intervals)


def interval_panels(projects):
    """[(project, metric, title, subtitle)] of the interval figure. The synthetic panel is one draw (intervals of
    different draws are not averaged): the lowest seed of the declaration with the most draws (one dataset name)."""
    panels = []
    pools = sorted((p for p in projects if p.kind == 'pool' and p.pool == 'equimolar' and has_interval(p, 'within_2fold')),
                   key=lambda p: (p.kit, p.path.name))
    for i, p in enumerate(pools):
        kit = overview.kit_label(p.kit)
        panels.append((p, 'within_2fold', '{}, {}'.format(overview.KIND_NAMES['equimolar'], kit),
                       'Share of the pool\'s miRNAs whose count is within\n2-fold of the exact-match count of the same reads\n'
                       '(1 = every miRNA counted right)' if i == 0 else 'The same measure for the {}\nlibrary'.format(kit)))
    synthetic = [p for p in projects if p.kind == 'synthetic' and p.genome and p.designed and p.has('recovered')]
    shown = [p for p in synthetic if has_interval(p, 'recovered')]
    if shown:
        draws = {}
        for q in shown:
            draws.setdefault(q.spec['name'], []).append(q)
        name = min(draws, key=lambda n: (-len(draws[n]), n))
        p = min(draws[name], key=lambda q: (not isinstance(q.seed, int), q.seed if isinstance(q.seed, int) else 0, q.path.name))
        panels.append((p, 'recovered', overview.KIND_NAMES['synthetic'] + (' (seed {})'.format(p.seed) if p.seed is not None else ''),
                       'Share of the true miRNA reads the route\ncounts on the right miRNA (1 = all of them);\n'
                       'one of the {} synthetic set{} the overview averages'.format(len(synthetic), '' if len(synthetic) == 1 else 's')))
    mixtures = sorted((p for p in projects if p.kind == 'mixture' and has_interval(p, 'within_1_5fold')), key=lambda p: p.path.name)
    for i, p in enumerate(mixtures):
        panels.append((p, 'within_1_5fold', overview.KIND_NAMES['mixture'] + (' ({})'.format(i + 1) if len(mixtures) > 1 else ''),
                       'Share of miRNAs whose level in each mixture is\nwithin 1.5-fold of what the known mixing\nproportions predict (1 = all of them)'))
    return panels


def interval_figure(projects, routes):
    panels = interval_panels(projects)
    if not panels:
        return None
    import matplotlib.pyplot as plt
    columns = min(4, len(panels))
    rows = math.ceil(len(panels) / columns)
    fig, axes = plt.subplots(rows, columns, figsize=(3.9 * columns, 4.4 * rows), sharey=True, squeeze=False)
    for ax, (project, metric, title, subtitle) in zip(axes.flat, panels):
        drawn = []
        for i, route in enumerate(routes):
            interval = project.intervals.get((metric, route))
            value = interval[0] if interval else project.value(metric, route)
            if value is None:
                ax.text(0.02, i, project.status.get(route, ''), transform=ax.get_yaxis_transform(), va='center', fontsize=8,
                        color=INK2, style='italic')
                continue
            color = ROUTE_COLOR.get(route, OTHER)
            if interval:
                ax.plot(interval[1:], [i, i], color=color, lw=2.4, solid_capstyle='round')
                drawn.append(interval)
            else:
                ax.annotate('no interval', (value, i), xytext=(8, 0), textcoords='offset points', va='center', fontsize=7.5,
                            color=INK2, style='italic')
            ax.plot(value, i, 'o', color=color, ms=7.5, mec='white', mew=1.5, zorder=3)
        headline(ax, title, subtitle, max(p[3].count('\n') + 1 for p in panels))
        ax.grid(axis='x', color=GRID)
        ax.set_xlabel('better →', color=INK2, loc='right', fontsize=8.5)
        if len(drawn) > 1 and max(lo for _, lo, _ in drawn) <= min(hi for _, _, hi in drawn):
            ax.text(0.5, -0.22, 'all intervals overlap', transform=ax.transAxes, ha='center',
                    fontsize=8.3, color=INK, style='italic')
    for ax in list(axes.flat)[len(panels):]:
        ax.set_visible(False)
    axes[0][0].set_yticks(range(len(routes)), [label(r) for r in routes])
    axes[0][0].set_ylim(len(routes) - 0.5, -0.6)
    fig.tight_layout(h_pad=4)
    resamples = {(p.record.get('bootstrap') or {}).get('resamples') for p, *_ in panels}
    caption = ('Point: the measure; line: its 95% bootstrap interval{}, the range the value would likely take with another draw of '
               'the data. Routes whose lines do not overlap differ clearly. Data: {}. The other synthetic sets and the '
               'set-ratio pools are in the tables below.').format(
        ' ({:,} resamples)'.format(resamples.pop()) if len(resamples) == 1 and None not in resamples else '',
        ', '.join('`{}`{}'.format(p.spec['name'], ' seed {}'.format(p.seed) if p.kind == 'synthetic' and p.seed is not None else '')
                  for p, *_ in panels))
    return ('How sure are the results?', encoded(fig), caption)


def null_figure(projects, routes):
    nulls = [p for p in projects if p.kind == 'biological' and not p.lanes and p.has('edger_null_p05')]
    if not nulls:
        return None
    import matplotlib.pyplot as plt
    tests = [(k, t, name) for k, (t, name) in enumerate(NULL_TESTS) if any(p.has(t + '_null_p05') for p in nulls)]
    routes = [r for r in routes if any(p.value(t + '_null_p05', r) is not None for p in nulls for _, t, _ in tests)]   # no idle rows (#534)
    # one panel per dataset, stacked, so the figure keeps its size at page width (#534); the axis around the data and the line
    values = [v for p in nulls for r in routes for _, t, _ in tests for v in [p.value(t + '_null_p05', r)] if v is not None]
    low, high = min(values + [overview.NULL_LEVEL]), max(values + [overview.NULL_LEVEL])
    pad = max(0.005, (high - low) * 0.15)
    fig, axes = plt.subplots(len(nulls), 1, figsize=(8.5, (0.42 * len(routes) + 1.6) * len(nulls)), sharex=True, squeeze=False)
    for n, (ax, project) in enumerate(zip(axes[:, 0], nulls)):
        for i, route in enumerate(routes):
            shown = False
            for k, test, _ in tests:  # a test keeps its marker and place when another is missing
                v = project.value(test + '_null_p05', route)
                if v is not None:
                    ax.plot(v, i + (k - 1) * 0.22, 'osD'[k], color=ROUTE_COLOR.get(route, OTHER), ms=6.5, mec='white', mew=1)
                    shown = True
            if not shown:
                ax.text(0.02, i, project.status.get(route, ''), transform=ax.get_yaxis_transform(), va='center', fontsize=8,
                        color=INK2, style='italic')
        ax.axvline(overview.NULL_LEVEL, color=INK, lw=1.2)
        ax.text(overview.NULL_LEVEL, -0.75, ' 5%: expected by chance', fontsize=8, color=INK)
        ax.set_xlim(max(0.0, low - pad), high + pad)
        splits = ((project.spec.get('de') or {}).get('null') or {}).get('splits')
        headline(ax, project.spec['name'], 'The samples of each group split into two random halves{}: no real differences,\n'
                 'so about 5% of miRNAs pass p ≤ 0.05 by chance'.format(', {} times'.format(splits) if splits else ''))
        ax.grid(axis='x', color=GRID)
        drawn = [(k, t, name) for k, t, name in tests if project.has(t + '_null_p05')]   # only the tests this panel shows
        handles = [plt.Line2D([], [], marker='osD'[k], ls='', color=INK2, label=name) for k, _, name in drawn]
        ax.legend(handles=handles, fontsize=8, frameon=False, loc='lower right', title='test', title_fontsize=8)
        ax.set_yticks(range(len(routes)), [label(r) for r in routes])
        ax.set_ylim(len(routes) - 0.5, -1.0)
    axes[-1][0].set_xlabel('share of tested miRNAs with p ≤ 0.05: closer to the 5% line is better (calibrated)', fontsize=8.5)
    fig.tight_layout()
    caption = ('Each mark: the share of the tested miRNAs with p at most 0.05, pooled over all splits, for {} of differential '
               'expression. Right of the line: more changes called than chance gives. Data: {}.').format(
        'one test' if len(tests) == 1 else '{} common tests'.format(len(tests)),
        ', '.join('`{}`'.format(p.spec['name']) for p in nulls))
    return ('Changes called where there are none', encoded(fig), caption)


def depth_value(text):
    """Reads of a depth label (500k, 8M), or None for the full data."""
    if text == 'full':
        return None
    return float(text[:-1]) * {'k': 1e3, 'M': 1e6}[text[-1]] if text[-1] in 'kM' else float(text)


def stratum_bounds(name, prefix):
    """(low, high or None) of a stratum metric (seen_cpm_0.1-1, seen_cpm_1e-05-1, seen_cpm_100+) as text."""
    text = name[len(prefix):]
    if text.endswith('+'):
        return text[:-1], None
    low, high = re.split(r'(?<![eE])-', text, maxsplit=1)
    return low, high


def stratum_label(name, prefix):
    low, high = stratum_bounds(name, prefix)
    return '≥{} CPM'.format(low) if high is None else '{}–{} CPM'.format(low, high)


def depth_figure(project):
    """The depth figure of one project from its benchmark/depth/depth.tsv, for the first declared route it has."""
    import matplotlib.pyplot as plt
    import depth as depth_series
    rows = overview.read_tsv(project.path / 'benchmark' / 'depth' / 'depth.tsv')
    methods = list(dict.fromkeys(r['method'] for r in rows))
    route = next((m for m in project.spec.get('methods', []) if m in methods), methods[0] if methods else None)
    if route is None:
        return None
    values = {(r['depth'], r['metric']): overview.number(r['value']) for r in rows if r['method'] == route}
    depths = sorted({d for d, _ in values if d != depth_series.FULL}, key=depth_value)
    order = depths + ([depth_series.FULL] if any(d == depth_series.FULL for d, _ in values) else [])
    if len(order) < 2:
        return None
    x = {d: depth_value(d) / 1e6 for d in depths}
    if depth_series.FULL in order:  # the samples' own depths differ: a labelled position past the last thinned depth
        x[depth_series.FULL] = x[depths[-1]] * 1.8
    prefix = depth_series.STRATUM_PREFIX
    strata = sorted({m for _, m in values if m.startswith(prefix)},
                    key=lambda m: -float(stratum_bounds(m, prefix)[0]))
    gains = [m for m in ('gain_doubling_detected_1', 'gain_doubling_detected_10') if any(k == m for _, k in values)]
    if not strata or not gains:  # a series written before the strata and gains (#409): its depth.md has what it holds
        return None
    fig, axes = plt.subplots(1, 2, figsize=(13, 3.9))
    ax = axes[0]
    shades = STRATUM_SHADES[:max(0, len(strata) - 1)] + [LOWEST]
    for metric, color in zip(strata, shades):
        points = [(x[d], values.get((d, metric))) for d in order if values.get((d, metric)) is not None]
        ax.plot([p[0] for p in points], [p[1] for p in points], marker='o', ms=4, lw=2, color=color,
                label=stratum_label(metric, prefix))
    ax.set_xscale('log')
    ax.set_xticks([x[d] for d in order], ['{:g}'.format(x[d]) if d != depth_series.FULL else 'full' for d in order])
    ax.minorticks_off()
    ax.set_xlabel('million reads sequenced per sample')
    ax.set_ylabel('share still seen ({}+ reads)'.format(depth_series.SEEN))
    ax.set_ylim(0, 1.03)
    ax.grid(color=GRID)
    ax.axhline(0.9, color=INK2, ls=':', lw=1)
    ax.text(1.005, 0.9, '90%', transform=ax.get_yaxis_transform(), fontsize=7.5, color=INK2, va='center')
    if strata:
        ax.legend(frameon=False, fontsize=8.5, loc='lower right', title='abundance at full depth', title_fontsize=8.5)
    headline(ax, 'How deep to sequence to see a miRNA', 'miRNAs found in the full data, grouped by abundance (reads per\n'
             'million, CPM): share still seen in fewer reads')
    ax = axes[1]
    steps = list(zip(order, order[1:]))
    for metric, color, offset, name in (('gain_doubling_detected_1', '#a9c8ee', -0.2, '1+ reads'),
                                        ('gain_doubling_detected_10', '#2a78d6', 0.2, '10+ reads')):
        heights = [values.get((high, metric)) for _, high in steps]
        bars = ax.bar([k + offset for k in range(len(steps))], [math.nan if h is None else h for h in heights], width=0.38,
                      color=color, label=name)
        if steps[-1][1] == depth_series.FULL:  # approximate where the samples differ in depth: drawn lighter, not the boldest bar
            bars[-1].set_alpha(0.35)
            bars[-1].set_hatch('///')
            bars[-1].set_edgecolor('white')
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xticks(range(len(steps)), ['{}→{}'.format(a, b) for a, b in steps], rotation=35, ha='right', fontsize=8)
    ax.set_ylabel('new miRNAs per doubling of depth')
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(axis='y', color=GRID)
    headline(ax, 'What each doubling of depth adds', 'New miRNAs found each time the reads double, counted\nat 1+ and at 10+ reads; '
             'falling bars = saturating')
    fig.tight_layout()
    caption = ('Data: `{}` ({} samples), counted with {}; the other routes are in its depth.md. Fewer reads are simulated by '
               'dropping reads at random from the full data. Full: each sample\'s whole data; where the samples differ in depth, the '
               'last step (light, hatched) is approximate.').format(project.spec['name'], project.samples, label(route))
    return ('Sequencing depth: {}'.format(project.spec['name']), encoded(fig), caption)


# the section figures (#534): one per section of the page, the routes in one order and colour, named beside their marks
SYNTHETIC_METRICS = (('recovered', 'share of the true reads counted\non the right miRNA'), ('precision', 'share of the counted reads\nthat are right'),
                     ('exact', 'share of counts exactly right'))
HEAT = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']   # one blue, light (agree) to dark
MAX_WIDTH = 9.6   # inches: the page shows a figure at its size, not scaled down (#534)


def pale(color):
    """`color` mixed with white, solid (gridlines do not show through)."""
    from matplotlib.colors import to_rgb
    return tuple(0.3 * c + 0.7 for c in to_rgb(color))


def route_axis(ax, routes):
    ax.set_yticks(range(len(routes)), [label(r) for r in routes])
    ax.set_ylim(len(routes) - 0.5, -0.6)


def state(ax, project, route, i):
    """A route without a value: its state (not run, stopped) in place of its marks."""
    ax.text(0.02, i, project.status.get(route, ''), transform=ax.get_yaxis_transform(), va='center', fontsize=8, color=INK2, style='italic')


def around(values, low=None, high=None, pad=0.08):
    """Axis limits around `values`, within `low` and `high`."""
    lo, hi = min(values), max(values)
    margin = (hi - lo) * pad or 0.05
    return max(lo - margin, low) if low is not None else lo - margin, min(hi + margin, high) if high is not None else hi + margin


def wrap(ax, text, fontsize=8.2):
    """`text` wrapped to the width of `ax` (as laid out before tight_layout, which leaves it about as wide), so a
    subtitle does not run into the panel beside it; its own line breaks kept."""
    chars = max(20, int(ax.get_position().width * ax.figure.get_figwidth() * 72 / (fontsize * 0.6)))
    return '\n'.join(textwrap.fill(line, chars, break_long_words=False) for line in text.split('\n'))


def tidy(axes, used, xlabel=None):
    """Hide the panels past `used` (or not in it, a set of positions in axes.flat), and give the lowest shown panel of
    each column its x tick labels and `xlabel`."""
    used = set(range(used)) if isinstance(used, int) else used
    for k, ax in enumerate(axes.flat):
        ax.set_visible(k in used)
    for column in axes.T:
        shown = [ax for ax in column if ax.get_visible()]
        if shown:
            shown[-1].tick_params(labelbottom=True)
            if xlabel:
                shown[-1].set_xlabel(xlabel)


def synthetic_figure(projects, routes, draws):
    """Recovered, precision and exact per route, a point per seed of each synthetic declaration (summary's draws:
    {project directory: (declaration, seed)}; a project not in them is a declaration of its own); one draw shows its
    bootstrap interval instead."""
    groups = {}
    for p in projects:
        if p.kind == 'synthetic':
            groups.setdefault(draws.get(p.path.name, (None,))[0] or p.path.name, []).append(p)
    seed = lambda q: (not isinstance(q.seed, int), q.seed if isinstance(q.seed, int) else 0, q.path.name)
    groups = sorted((sorted(g, key=seed) for g in groups.values()), key=lambda g: (-len(g), g[0].spec['name']))
    metrics = [(m, text) for m, text in SYNTHETIC_METRICS if any(q.value(m, r) is not None for g in groups for q in g for r in routes)]
    groups = [g for g in groups if any(q.value(m, r) is not None for q in g for m, _ in metrics for r in routes)]
    if not groups:
        return None
    import matplotlib.pyplot as plt
    # a route without a value in any of the figure's projects (not run in all of them) has no row (#534)
    shown = [r for r in routes if any(q.value(m, r) is not None for g in groups for q in g for m, _ in metrics)]
    fig, axes = plt.subplots(len(groups), len(metrics), figsize=(min(MAX_WIDTH, 3.2 * len(metrics) + 1.2), (0.36 * len(shown) + 1.9) * len(groups)),
                             sharey=True, squeeze=False)
    for g, group in enumerate(groups):
        seeds = [q.seed for q in group if q.seed is not None]
        about = '{}: {}'.format(group[0].spec['name'], 'seeds ' + ', '.join(map(str, seeds)) if len(group) > 1 else 'one draw')
        subtitles = [wrap(axes[g][c], text + ('\n' + about if c == 0 else '')) for c, (_, text) in enumerate(metrics)]
        for c, (metric, text) in enumerate(metrics):
            ax = axes[g][c]
            drawn = []
            for i, route in enumerate(shown):
                values = [v for v in (q.value(metric, route) for q in group) if v is not None]
                if not values:
                    state(ax, group[0], route, i)
                    continue
                color = ROUTE_COLOR.get(route, OTHER)
                span = (min(values), max(values)) if len(values) > 1 else group[0].intervals.get((metric, route), (None, None, None))[1:]
                if None not in span:
                    ax.plot(span, [i, i], color=color, lw=2, solid_capstyle='round')
                    drawn += list(span)
                ax.plot(values, [i] * len(values), 'o', color=color, ms=6.5, mec='white', mew=1.2, zorder=3)
                drawn += values
            truth = [v for v in (q.value(metric, 'truth') for q in group) if v is not None]
            if truth:
                ax.axvline(statistics.mean(truth), color=INK2, lw=1)
                ax.annotate('truth', (statistics.mean(truth), 0), xycoords=('data', 'axes fraction'), xytext=(3, 3),
                            textcoords='offset points', fontsize=7.5, color=INK2)
                drawn += truth
            if drawn:
                ax.set_xlim(*around(drawn, 0.0, 1.02))
            ax.grid(axis='x', color=GRID)
            headline(ax, metric, subtitles[c], max(s.count('\n') + 1 for s in subtitles))
        axes[g][-1].set_xlabel('better →', color=INK2, loc='right', fontsize=8.5)
    route_axis(axes[0][0], shown)
    fig.tight_layout(h_pad=3)
    caption = ('Each dot is one seed\'s draw of the synthetic set, the line spans the seeds (one draw: its 95% bootstrap '
               'interval), and the grey line is the truth analysed as a route; look for routes far right with dots close together, '
               'whose result does not hang on the draw. Data: {}.').format(', '.join('`{}`'.format(g[0].spec['name']) for g in groups))
    return ('Synthetic data per seed', encoded(fig), caption)


def published(project, name):
    """A figure input of the project's evaluation, or None: the evaluation writes it before evaluation.json, its completion
    record (installed last), so one newer than the record is from an attempt that did not complete (#547 review)."""
    path, record = project.bench / name, project.bench / 'evaluation.json'
    if not path.is_file() or (record.is_file() and path.stat().st_mtime_ns > record.stat().st_mtime_ns):
        return None
    return path


def per_sequence(project):
    """(routes, rows) of a pool project's benchmark/per_sequence.tsv, or None without it, from an evaluation that did not
    complete (published), or incomplete: every sample needs a row for each sequence any sample has (#547 review)."""
    path = published(project, 'per_sequence.tsv')
    if path is None:
        return None
    rows = overview.read_tsv(path)
    by_sample = {}
    for row in rows:
        by_sample.setdefault(row['sample'], set()).add(row['pool_id'])
    if not rows or len({frozenset(ids) for ids in by_sample.values()}) != 1:
        return None
    return [c for c in list(rows[0]) if c not in pool.PER_SEQUENCE], rows


def equimolar_figure(projects, routes):
    """Per pool sequence and route log2((route + 1) / (oracle + 1)), the median over the samples where the oracle counts
    the sequence, of the scored exact sequences (sharing no miRNA with another), a panel per kit."""
    panels = []
    for p in sorted((p for p in projects if p.kind == 'pool' and p.pool == 'equimolar'), key=lambda p: (p.kit, p.path.name)):
        table = per_sequence(p)
        if not table:
            continue
        ratios = {}
        for row in table[1]:
            if row['group'] == 'exact' and not row['shared_with'] and float(row['oracle']) > 0:
                for r in table[0]:
                    if row[r] != 'NA' and r not in p.status:
                        ratios.setdefault(r, {}).setdefault(row['pool_id'], []).append(math.log2((float(row[r]) + 1) / (float(row['oracle']) + 1)))
        ratios = {r: [statistics.median(v) for v in by.values()] for r, by in ratios.items()}
        if ratios:
            panels.append((p, ratios))
    if not panels:
        return None
    import matplotlib.pyplot as plt
    import numpy as np
    shown = [r for r in routes if any(r in ratios for _, ratios in panels)]   # a route run in none of them has no row
    columns = min(3, len(panels))
    rows = math.ceil(len(panels) / columns)
    fig, axes = plt.subplots(rows, columns, figsize=(min(MAX_WIDTH, 3.6 * columns + 1.4), (0.42 * len(shown) + 1.6) * rows),
                             sharex=True, sharey=True, squeeze=False)
    jitter = np.random.default_rng(0)
    values = [v for _, ratios in panels for vs in ratios.values() for v in vs]
    for ax, (p, ratios) in zip(axes.flat, panels):
        ax.axvspan(-1, 1, color='#eef1f4', lw=0)
        ax.axvline(0, color=INK2, lw=1)
        for i, route in enumerate(shown):
            if route not in ratios:
                state(ax, p, route, i)
                continue
            v = np.array(ratios[route])
            ax.scatter(v, i + jitter.uniform(-0.28, 0.28, v.size), s=7, color=ROUTE_COLOR.get(route, OTHER), alpha=0.45, lw=0, zorder=2)
            low, q1, median, q3, high = np.percentile(v, [5, 25, 50, 75, 95])   # the box: the middle half; whiskers: 5-95%
            ax.plot([low, q1], [i, i], [q3, high], [i, i], color=INK, lw=1, zorder=3)
            ax.add_patch(plt.Rectangle((q1, i - 0.3), q3 - q1, 0.6, fill=False, ec=INK, lw=1.1, zorder=3))
            ax.plot([median, median], [i - 0.3, i + 0.3], color=INK, lw=2.2, zorder=3)
    subtitles = [wrap(ax, '{}: {} sequences, each the median over the samples'.format(p.spec['name'], max(len(v) for v in ratios.values())))
                 for ax, (p, ratios) in zip(axes.flat, panels)]
    for ax, (p, _), subtitle in zip(axes.flat, panels, subtitles):
        headline(ax, '{}, {}'.format(overview.KIND_NAMES['equimolar'], overview.kit_label(p.kit)), subtitle,
                 max(s.count('\n') + 1 for s in subtitles))
        ax.grid(axis='x', color=GRID)
    tidy(axes, len(panels), 'log2(route / exact-match count)')
    axes[0][0].set_xlim(*around(values))
    route_axis(axes[0][0], shown)
    fig.tight_layout(h_pad=3)
    caption = ('Each dot is one pool sequence, the route\'s count against the exact-match count of the same reads (log2, one read '
               'added to both, the median over the samples); the box spans the middle half and the whiskers 5–95%. Look for '
               'boxes narrow and centred on 0 inside the shaded 2-fold band; dots far left are sequences the route loses. Data: {}.').format(
        ', '.join('`{}`'.format(p.spec['name']) for p, _ in panels))
    return ('Equal-amount pools per sequence', encoded(fig), caption)


def ratiometric_ratios(project):
    """(designed, observed) of a set-ratio pool: {pool_id: designed log2(A/B)} of its scored exact sequences and
    {row: {pool_id: observed log2(A/B)}} for the oracle and the routes, as the evaluation scores them
    (pool.ratiometric_metrics on the counts of per_sequence.tsv); None without the tables."""
    table = per_sequence(project)
    if not table or not published(project, 'pool.tsv') or not published(project, 'samples.tsv'):
        return None
    entries = pool.read_pool(project.bench / 'pool.tsv')
    sequence = {e['pool_id']: e['sequence'] for e in entries}
    methods, rows = table
    methods = [m for m in methods if m not in project.status]
    counts = {(m, row['sample'], row['pool_id']): float(row[m]) for row in rows for m in methods if row[m] != 'NA'}
    oracle = {}
    for row in rows:
        oracle.setdefault(row['sample'], {})[sequence[row['pool_id']]] = float(row['oracle'])
    groups = [(row['sample'], row['group']) for row in overview.read_tsv(project.bench / 'samples.tsv') if row['sample'] in oracle]
    try:
        _, observed = pool.ratiometric_metrics(counts, oracle, entries, methods, groups)
    except (ValueError, KeyError):   # no 1:1 sequences to centre on, or tables of another layout
        return None
    designed = {e['pool_id']: math.log2(e['amount_a'] / e['amount_b']) for e in pool.scored(entries)}
    return designed, {r: {i: o for i, o in v.items() if i in designed and not math.isnan(o)} for r, v in observed.items()}


def ratiometric_figure(projects, routes):
    """Observed against designed log2(A/B) of the scored exact sequences, a panel per route and set-ratio pool, with the
    identity line and the oracle's median per designed ratio."""
    pools = [(p, ratios) for p in sorted((p for p in projects if p.kind == 'pool' and p.pool == 'ratiometric'), key=lambda p: (p.kit, p.path.name))
             for ratios in [ratiometric_ratios(p)] if ratios]
    panels = [(p, r, designed, observed) for p, (designed, observed) in pools for r in routes if observed.get(r)]
    if not panels:
        return None
    import matplotlib.pyplot as plt
    import numpy as np
    blocks = [(p, [panel for panel in panels if panel[0] is p]) for p, _ in pools]
    blocks = [(p, mine) for p, mine in blocks if mine]
    columns = min(4, max(len(mine) for _, mine in blocks))
    heights = [math.ceil(len(mine) / columns) for _, mine in blocks]
    heading = len(blocks) > 1
    # a subfigure per pool, its kit as the heading above its rows; the constrained layout keeps the panels square and large
    fig = plt.figure(figsize=(min(MAX_WIDTH, 2.45 * columns + 0.6), 2.75 * sum(heights) + (0.35 * len(blocks) if heading else 0)), layout='constrained')
    subfigures = fig.subfigures(len(blocks), 1, height_ratios=heights, squeeze=False)[:, 0] if heading else [fig]
    jitter = np.random.default_rng(0)
    values = [v for _, _, designed, observed in panels for v in list(designed.values()) + list(observed.get('oracle', {}).values())]
    spread = [v for _, r, _, observed in panels for v in observed[r].values()]
    lo, hi = around(values + list(np.percentile(spread, [1, 99])))   # a route's few extreme sequences (a zero count) sit at the edge
    beyond = False
    drawn = []
    for subfigure, (p, mine), rows in zip(subfigures, blocks, heights):
        axes = subfigure.subplots(rows, columns, sharex=True, sharey=True, squeeze=False)
        if heading:
            subfigure.suptitle('{} · {}'.format(overview.kit_label(p.kit), p.spec['name']), x=0.0, ha='left', fontsize=10.5, color=INK, weight='bold')
        tidy(axes, len(mine), 'designed log2(A/B)')
        for ax in axes[:, 0]:
            ax.set_ylabel('observed log2(A/B)')
        drawn += list(zip(axes.flat, mine))
    for ax, (p, route, designed, observed) in drawn:
        ax.plot([lo, hi], [lo, hi], color=INK, lw=1, zorder=1)
        ids = list(observed[route])
        x = np.array([designed[i] for i in ids]) + jitter.uniform(-0.12, 0.12, len(ids))
        y = np.array([observed[route][i] for i in ids])
        inside = (y >= lo) & (y <= hi)
        color = ROUTE_COLOR.get(route, OTHER)
        ax.scatter(x[inside], y[inside], s=10, color=color, alpha=0.55, lw=0, zorder=2)
        if not inside.all():   # hollow, just inside the frame
            edge = (hi - lo) * 0.025
            ax.scatter(x[~inside], np.clip(y[~inside], lo + edge, hi - edge), s=14, facecolors='none', edgecolors=color, lw=1, zorder=2)
            beyond = True
        levels = sorted(set(designed.values()))
        medians = [(d, statistics.median(o for i, o in observed.get('oracle', {}).items() if designed[i] == d)) for d in levels
                   if any(designed[i] == d for i in observed.get('oracle', {}))]
        if medians:
            ax.plot([d for d, _ in medians], [m for _, m in medians], 'D-', color=INK2, ms=4.5, lw=1, mfc='white', mew=1.2, zorder=3)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect('equal', adjustable='box')
        ax.grid(color=GRID)
        ax.set_title(label(route), loc='left', fontsize=10, color=INK, weight='bold')
    handles = [plt.Line2D([], [], color=INK, lw=1, label='observed = designed'),
               plt.Line2D([], [], color=INK2, marker='D', ms=4.5, mfc='white', lw=1, label='oracle (exact-match count): median per designed ratio')]
    fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0, 1), ncol=2, frameon=False, fontsize=8.5)
    caption = ('Each dot is one pool sequence, its observed log2(A/B) (centred on the sequences designed 1:1, as scored) against '
               'its designed ratio; look for dots on the black identity line, and compare with the grey oracle, the same reads '
               'counted by exact match, which shows how far the libraries themselves bend the ratios.{} Data: {}.').format(
        ' Hollow dots at the edge are beyond the axis.' if beyond else '', ', '.join('`{}`'.format(p.spec['name']) for p, _ in pools))
    return ('Set-ratio pools: observed against designed', encoded(fig), caption)


def stratum_name(name):
    low, high = name[len('cpm_'):].split('-') if '-' in name else (name[len('cpm_'):-1], None)
    return '≥{} CPM'.format(low) if high is None else 'below {} CPM'.format(high) if low == '0' else '{}–{} CPM'.format(low, high)


def mixture_figure(projects, routes):
    """`linearity_error` per abundance stratum and route, from the replicate error of the same stratum (its floor, where
    the evaluation has it); a panel per stratum, a row per mixture."""
    mixtures = sorted((p for p in projects if p.kind == 'mixture' and any(p.has('linearity_error.' + s) for s in abundance.NAMES)),
                      key=lambda p: p.path.name)
    if not mixtures:
        return None
    import matplotlib.pyplot as plt
    strata = [s for s in abundance.NAMES if any(p.has('linearity_error.' + s) for p in mixtures)]
    shown = [r for r in routes if any(p.value('linearity_error.' + s, r) is not None for p in mixtures for s in strata)]   # not idle routes
    values = [v for p in mixtures for r in shown for s in strata for k in ('linearity_error.', 'replicate_error.') for v in [p.value(k + s, r)]
              if v is not None]
    fig, axes = plt.subplots(len(mixtures), len(strata), figsize=(min(MAX_WIDTH, 2.3 * len(strata) + 1.4), (0.36 * len(shown) + 1.7) * len(mixtures)),
                             sharex=True, sharey=True, squeeze=False)
    floor = False
    for m, project in enumerate(mixtures):
        for c, stratum in enumerate(strata):
            ax = axes[m][c]
            for i, route in enumerate(shown):
                error, replicate = project.value('linearity_error.' + stratum, route), project.value('replicate_error.' + stratum, route)
                if error is None:
                    if route in project.status:
                        state(ax, project, route, i)
                    continue
                color = ROUTE_COLOR.get(route, OTHER)
                if replicate is not None:
                    ax.plot([replicate, error], [i, i], color=color, lw=2, alpha=0.55, solid_capstyle='round')
                    ax.plot(replicate, i, '|', color=INK, ms=11, mew=1.8, zorder=3)
                    floor = True
                ax.plot(error, i, 'o', color=color, ms=7, mec='white', mew=1.2, zorder=4)
            pairs = next((v for v in (project.value('pairs.' + stratum, r) for r in shown) if v is not None), None)   # the same for every route
            headline(ax, stratum_name(stratum), '{:,.0f} miRNA-sample pair{}'.format(pairs, '' if pairs == 1 else 's') if pairs is not None else ' ')
            ax.grid(axis='x', color=GRID)
            if m == len(mixtures) - 1:
                ax.set_xlabel('median |log2| error')
        if len(mixtures) > 1:
            axes[m][0].set_ylabel(project.spec['name'], fontsize=9, color=INK)
    axes[0][0].set_xlim(0, around(values, 0.0)[1] if values else 1)
    route_axis(axes[0][0], shown)
    if floor:
        handles = [plt.Line2D([], [], color=INK2, marker='o', ls='', ms=7, mec='white', label='error against the mixing model'),
                   plt.Line2D([], [], color=INK, marker='|', ls='', ms=11, mew=1.8, label='error between technical replicates (the floor)')]
        fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0, 1), ncol=2, frameon=False, fontsize=8.5)
    fig.tight_layout(h_pad=3)
    caption = ('Per abundance stratum (reads per million) and route, the dot is the median error of each mixture against what the '
               'route\'s own pure samples predict{}; look for dots far left and close to their floor, and expect every route to do '
               'worse in the low strata, where counting noise dominates. Data: {}.').format(
        ', and the tick the error between technical replicates over the same miRNAs, the floor no route can beat' if floor else '',
        ', '.join('`{}`'.format(p.spec['name']) for p in mixtures))
    return ('Tissue mixture by abundance', encoded(fig), caption)


def agreement(project):
    """{(route a, route b): median |log2 CPM ratio|} of a biological project's benchmark/agreement.tsv, {} without it."""
    path = published(project, 'agreement.tsv')
    if path is None:
        return {}
    rows = overview.read_tsv(path)
    return {(row['method_a'], row['method_b']): v for row in rows for v in [overview.number(row.get('median_abs_log2_ratio'))] if v is not None}


def biological_figure(projects, routes):
    """Per biological project (merged lanes): the miRNAs each route detects, and the routes' pairwise median |log2 CPM
    ratio| over the miRNAs both detect, as a heatmap."""
    shown_projects = [(p, agreement(p)) for p in sorted((p for p in projects if p.kind == 'biological' and not p.lanes), key=lambda p: p.path.name)]
    shown_projects = [(p, pairs) for p, pairs in shown_projects if p.has('detected') or pairs]
    if not shown_projects:
        return None
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list('agreement', HEAT)
    top = max([v for _, pairs in shown_projects for v in pairs.values()] + [0.1])
    shown = [r for r in routes if any(p.value('detected', r) is not None or any(r in k for k in pairs) for p, pairs in shown_projects)]   # not idle routes
    heat = any(pairs for _, pairs in shown_projects)
    most = max([v for p, _ in shown_projects for r in shown for v in [p.value('detected', r)] if v is not None] + [1])
    fig, axes = plt.subplots(len(shown_projects), 2 if heat else 1, squeeze=False, gridspec_kw={'width_ratios': [1, 1.15]} if heat else None,
                             figsize=(MAX_WIDTH if heat else 5.2, max(3.2, 0.42 * len(shown) + 1.9) * len(shown_projects)))
    for n, (project, pairs) in enumerate(shown_projects):
        ax = axes[n][0]
        detected = {r: project.value('detected', r) for r in shown}
        for i, route in enumerate(shown):
            if detected[route] is None:
                state(ax, project, route, i)
                continue
            ax.barh(i, detected[route], height=0.62, color=ROUTE_COLOR.get(route, OTHER))
            ax.annotate('{:,.0f}'.format(detected[route]), (detected[route], i), xytext=(3, 0), textcoords='offset points', va='center',
                        fontsize=8, color=INK2)
        route_axis(ax, shown)
        ax.set_xlim(0, most * 1.15)   # one axis for every project
        ax.grid(axis='x', color=GRID)
        ax.set_axisbelow(True)
        ax.set_xlabel('miRNAs with 10+ reads (median per sample)')
        headline(ax, project.spec['name'], wrap(ax, 'miRNAs each route detects'), 2 if heat else None)
        if not heat:
            continue
        ax = axes[n][1]
        names = [r for r in shown if any(r in k for k in pairs)]
        if len(names) < 2:
            ax.set_visible(False)
            continue
        import numpy as np
        grid = np.full((len(names) - 1, len(names) - 1), np.nan)   # the lower triangle without the diagonal
        for (a, b), v in pairs.items():
            if a in names and b in names and a != b:
                i, j = sorted((names.index(a), names.index(b)), reverse=True)
                grid[i - 1, j] = v
        ax.imshow(grid, cmap=cmap, vmin=0, vmax=top)   # one scale for every project
        for i, j in zip(*np.where(~np.isnan(grid))):
            ax.text(j, i, '{:.2f}'.format(grid[i, j]), ha='center', va='center', fontsize=8.5, color='white' if grid[i, j] > top * 0.5 else INK)
        ax.set_xticks(range(len(names) - 1), [label(r) for r in names[:-1]], rotation=35, ha='right', fontsize=8.5)
        ax.set_yticks(range(len(names) - 1), [label(r) for r in names[1:]], fontsize=8.5)
        ax.tick_params(length=0)
        for side in ax.spines.values():
            side.set_visible(False)
        headline(ax, 'How far apart the routes count', 'Median |log2 ratio| of reads per million over the\nmiRNAs both detect '
                 '(0: the same; darker: further apart)')
    fig.tight_layout(h_pad=3)
    data = ', '.join('`{}`'.format(p.spec['name']) for p, _ in shown_projects)
    if not heat:   # no agreement table: detection only (#547 review)
        return ('Biological samples: detection', encoded(fig), 'The miRNAs each route detects. Detection without known '
                'composition is not accuracy. Data: {}.'.format(data))
    caption = ('Left, the miRNAs each route detects; right, how far apart two routes put the same miRNAs (darker = further apart): '
               'look for a route that detects many miRNAs and sits close to the others, and for one whose row is dark against all of '
               'them. Detection without known composition is not accuracy. Data: {}.').format(data)
    return ('Biological samples: detection and agreement', encoded(fig), caption)


def knockout_figure(projects, routes):
    """Per knockout project, the miRNAs keeping more than 25% in the knockout per route: those not expected to survive (solid) and
    those expected (pale), or all of them without an expected list."""
    knockouts = sorted((p for p in projects if p.kind == 'biological' and p.has('knockout_surviving')), key=lambda p: p.path.name)
    if not knockouts:
        return None
    import matplotlib.pyplot as plt
    shown = [r for r in routes if any(p.value('knockout_surviving', r) is not None for p in knockouts)]   # not idle routes
    split = any(p.has('knockout_surviving_unexpected') for p in knockouts)
    fig, axes = plt.subplots(len(knockouts), 1, figsize=(7.5, (0.36 * len(shown) + 1.7) * len(knockouts)), squeeze=False, sharex=True)
    top = max(v for p in knockouts for r in shown for v in [p.value('knockout_surviving', r)] if v is not None)
    for ax, project in zip(axes[:, 0], knockouts):
        for i, route in enumerate(shown):
            total = project.value('knockout_surviving', route)
            if total is None:
                state(ax, project, route, i)
                continue
            color = ROUTE_COLOR.get(route, OTHER)
            unexpected, expected = project.value('knockout_surviving_unexpected', route), project.value('knockout_surviving_expected', route)
            if unexpected is not None and expected is not None:
                ax.barh(i, unexpected, height=0.62, color=color)
                ax.barh(i, expected, left=unexpected, height=0.62, color=pale(color))
                text = '{:,.0f} not expected, {:,.0f} expected'.format(unexpected, expected)
                end = unexpected + expected
            else:
                ax.barh(i, total, height=0.62, color=color)
                text, end = '{:,.0f}'.format(total), total
            ax.annotate(text, (end, i), xytext=(4, 0), textcoords='offset points', va='center', fontsize=8, color=INK2)
        route_axis(ax, shown)
        ax.set_xlim(0, top * 1.45 if split else top * 1.15)
        ax.grid(axis='x', color=GRID)
        ax.set_axisbelow(True)
        headline(ax, project.spec['name'], wrap(ax, 'miRNAs keeping more than 25% of their reads per million in the knockout of '
                                                    'miRNA processing (DROSHA) against the control cells'))
    axes[-1][0].set_xlabel('miRNAs surviving the knockout')
    if split:
        handles = [plt.Rectangle((0, 0), 1, 1, color=INK2, label='not expected to survive'),
                   plt.Rectangle((0, 0), 1, 1, color=pale(INK2), label='expected (made without DROSHA, or inside another RNA)')]
        fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0, 1), ncol=2, frameon=False, fontsize=8.5)
    fig.tight_layout(h_pad=3)
    caption = ('Each bar counts the miRNAs a route still finds after the knockout that should remove them{}; look for short solid '
               'bars: miRNAs surviving without a reason are likely reads of something else counted as miRNAs. Data: {}.').format(
        ', solid for those not expected to survive and pale for those expected' if split else '', ', '.join('`{}`'.format(p.spec['name']) for p in knockouts))
    return ('Knockouts: miRNAs that survive', encoded(fig), caption)


def sections(paths, draws=None):
    """{section kind: [(title, base64 PNG, caption)]} of the projects at `paths`, one figure per section (two in the
    biological section: detection and agreement, then knockouts), those without data left out; None without
    matplotlib. `draws`: {project directory: (declaration, seed)} of the synthetic projects (summary's)."""
    if not available():
        return None
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    projects = [p for p in (overview.Project(path) for path in paths) if not p.variant]
    routes = routes_of(projects)
    out = {}
    with plt.rc_context(STYLE):
        for kind, made in (('synthetic', lambda: synthetic_figure(projects, routes, draws or {})), ('equimolar', lambda: equimolar_figure(projects, routes)),
                           ('ratiometric', lambda: ratiometric_figure(projects, routes)), ('mixture', lambda: mixture_figure(projects, routes)),
                           ('biological', lambda: biological_figure(projects, routes)), ('biological', lambda: knockout_figure(projects, routes))):
            figure = made()
            if figure:
                out.setdefault(kind, []).append(figure)
    return out


def build(paths):
    """[(title, base64 PNG, caption)] of the projects at `paths`, [] when none applies; None without matplotlib."""
    if not available():
        return None
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    projects = [p for p in (overview.Project(path) for path in paths) if not p.variant]
    routes = routes_of(projects)
    out = []
    with plt.rc_context(STYLE):
        out += [f for f in (interval_figure(projects, routes), null_figure(projects, routes)) if f]
        for p in projects:
            if p.kind in ('biological', 'mixture') and (p.path / 'benchmark' / 'depth' / 'depth.tsv').is_file():
                f = depth_figure(p)
                if f:
                    out.append(f)
    return out
