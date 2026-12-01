"""Curated findings for the summary (#534): what the benchmark shows, written by its readers, checked against the
evaluations each time the summary is written.

A findings file (YAML, `summary --findings FILE`) holds a list under `findings`, each with:
- `claim`: one sentence, the finding;
- `evidence`: the values it rests on, each `project` (a project directory's name), `metric`, `route` and `value` as
  written; with `depth` (one of the summary's matched depths: 1M, 4M, 16M, full) a value of the project's depth series
  (`detected_10` or `mirna_reads`);
- `see` (optional): where on the page to look, a section or figure title;
- `caveat` (optional): what the finding does not show.

Each cited value is looked up in the summary's projects and shown as it is now, with its bootstrap interval where the
evaluation has one. A value that moved beyond the precision it was written with marks the finding stale, naming what
changed; a project not in the summary leaves it unchecked. The file stays with its readers, not in the repository.
"""
import decimal
import math

import yaml

import overview

KEYS = ('claim', 'evidence', 'see', 'caveat')
EVIDENCE_KEYS = ('project', 'metric', 'route', 'value', 'depth')
CURRENT, STALE, UNCHECKED = 'current', 'stale', 'unchecked'


class Written(float):
    """A cited value with the text it was written as, whose last place is its precision: 0.80, not 0.8 (#542 review)."""
    def __new__(cls, value, text):
        out = float.__new__(cls, value)
        out.text = text
        return out

    def __str__(self):
        return self.text

    def __format__(self, spec):
        return self.text if not spec else float.__format__(self, spec)


class Loader(yaml.SafeLoader):
    """YAML's safe loader, keeping each float's written text."""


Loader.add_constructor('tag:yaml.org,2002:float', lambda loader, node: Written(loader.construct_yaml_float(node), node.value))


def number(text):
    """A cell's value without its interval, or None: empty, a route state, or not finite (nan, an undefined metric)."""
    try:
        value = float(str(text).split(' ')[0])
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def read(path):
    """The findings of a file, checked: [{claim, evidence: [{project, metric, route, value, depth}], see, caveat}]."""
    with open(path) as fh:
        spec = yaml.load(fh, Loader=Loader)
    found = spec.get('findings') if isinstance(spec, dict) else None
    if not isinstance(found, list) or not found:
        raise ValueError('{}: needs `findings`, a list of findings'.format(path))
    for i, f in enumerate(found, 1):
        where = '{}: finding {}'.format(path, i)
        if not isinstance(f, dict) or set(f) - set(KEYS) or not isinstance(f.get('claim'), str) or not f['claim'].strip():
            raise ValueError('{} takes {} with a `claim`, got {!r}'.format(where, ', '.join(KEYS), f))
        evidence = f.get('evidence')
        if not isinstance(evidence, list) or not evidence:
            raise ValueError('{}: needs `evidence`, the values it rests on'.format(where))
        for e in evidence:
            if not isinstance(e, dict) or set(e) - set(EVIDENCE_KEYS) or not {'project', 'metric', 'route', 'value'} <= set(e) or \
                    isinstance(e['value'], bool) or not isinstance(e['value'], (int, float)) or not math.isfinite(e['value']):
                raise ValueError('{}: each evidence gives project, metric, route and a finite numeric value (and optionally depth), got {!r}'.format(where, e))
        for key in ('see', 'caveat'):
            if key in f and not isinstance(f[key], str):
                raise ValueError('{}: `{}` must be text'.format(where, key))
    return found


def tolerance(value):
    """Half a unit of the last place a value was written with: 0.153 -> 0.0005, 0.80 -> 0.005, 763 -> 0.5, 1.0e-06 ->
    5e-08; a float without its written text (not read from a file) by its shortest form, 581.0 -> 0.5."""
    if isinstance(value, Written):
        text = value.text
    elif isinstance(value, int):
        text = str(value)
    else:
        text = repr(float(value))
        text = text.rstrip('0').rstrip('.') if '.' in text and 'e' not in text else text
    try:
        exponent = decimal.Decimal(text.replace('_', '')).as_tuple().exponent
    except decimal.InvalidOperation:
        exponent = 0
    return 0.5 * 10.0 ** exponent


def check(found, sections, current=lambda row: True):
    """[(finding, status, [(evidence, text now or None, why)])]: each cited value as the summary's projects hold it
    (`sections` from summary.summarize), and the finding CURRENT, STALE (a value moved) or UNCHECKED (one not found). A
    depth value counts only from a series `current` accepts (summary.current_depth, as the matched-depth table)."""
    rows = {row['project']: row for section in sections for row in section[3]}
    out = []
    for f in found:
        results, moved, missing = [], False, False
        for e in f['evidence']:
            row = rows.get(e['project'])
            if row is None:
                results.append((e, None, 'project not in this summary'))
                missing = True
                continue
            if e.get('depth') and not current(row):
                results.append((e, None, 'depth series from an earlier evaluation'))
                missing = True
                continue
            if e.get('depth'):
                now = (row.get('depth') or {}).get((str(e['depth']), e['route']), {}).get(e['metric'])
            else:
                now = row['values'].get((e['metric'], e['route']))
            value = number(now)
            if value is None:
                results.append((e, None, 'not in the project\'s evaluation'))
                missing = True
            elif abs(value - float(e['value'])) > tolerance(e['value']):
                results.append((e, str(now), 'written as {}'.format(e['value'])))
                moved = True
            else:
                results.append((e, str(now), ''))
        out.append((f, STALE if moved else UNCHECKED if missing else CURRENT, results))
    return out


def evidence_text(e, now, why):
    """One cited value as shown: `route metric (project[, depth]): value now`, the route by its name (overview.ROUTE_NAMES),
    and why it is flagged."""
    where = e['project'] + (', {}'.format(e['depth']) if e.get('depth') else '')
    return '{} {} ({}): {}{}'.format(overview.route_name(e['route']), e['metric'], where, now if now is not None else '—', ' [{}]'.format(why) if why else '')
