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
import yaml

KEYS = ('claim', 'evidence', 'see', 'caveat')
EVIDENCE_KEYS = ('project', 'metric', 'route', 'value', 'depth')
CURRENT, STALE, UNCHECKED = 'current', 'stale', 'unchecked'


def number(text):
    try:
        return float(str(text).split(' ')[0])
    except (TypeError, ValueError):
        return None


def read(path):
    """The findings of a file, checked: [{claim, evidence: [{project, metric, route, value, depth}], see, caveat}]."""
    with open(path) as fh:
        spec = yaml.safe_load(fh)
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
                    isinstance(e['value'], bool) or not isinstance(e['value'], (int, float)):
                raise ValueError('{}: each evidence gives project, metric, route and a numeric value (and optionally depth), got {!r}'.format(where, e))
        for key in ('see', 'caveat'):
            if key in f and not isinstance(f[key], str):
                raise ValueError('{}: `{}` must be text'.format(where, key))
    return found


def tolerance(value):
    """Half a unit of the last decimal a value was written with: 0.153 -> 0.0005, 763 -> 0.5."""
    text = repr(float(value)) if not isinstance(value, int) else str(value)
    decimals = len(text.split('.')[1].rstrip('0')) if '.' in text and not isinstance(value, int) else 0
    return 0.5 * 10 ** -decimals


def check(found, sections):
    """[(finding, status, [(evidence, text now or None, why)])]: each cited value as the summary's projects hold it
    (`sections` from summary.summarize), and the finding CURRENT, STALE (a value moved) or UNCHECKED (one not found)."""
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
    """One cited value as shown: `route metric (project[, depth]): value now`, and why it is flagged."""
    where = e['project'] + (', {}'.format(e['depth']) if e.get('depth') else '')
    return '{} {} ({}): {}{}'.format(e['route'], e['metric'], where, now if now is not None else '—', ' [{}]'.format(why) if why else '')
