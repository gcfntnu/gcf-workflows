"""Abundance strata for the real-data metrics (#519): reads per million at the project's own depth, with the edges of
the depth step's strata (#409). Counting noise sits in the low strata, so a metric over all miRNAs mixes well-measured
miRNAs with noisy ones; per stratum, routes are compared at the same abundance. A stratum is the same for every
route (the mean over the routes, or the pools' oracle), so each route is scored over the same miRNAs."""

EDGES = (1, 10, 100)
NAMES = ('cpm_0-1', 'cpm_1-10', 'cpm_10-100', 'cpm_100+')


def stratum(cpm):
    """The stratum name of an abundance in reads per million."""
    return NAMES[sum(1 for e in EDGES if cpm >= e)]


def keys(metrics, count=None):
    """`<metric>.<stratum>` for each metric and stratum, then `<count>.<stratum>` (the miRNAs or pairs scored)."""
    return ['{}.{}'.format(k, s) for k in tuple(metrics) + ((count,) if count else ()) for s in NAMES]


def is_key(key):
    return key.rsplit('.', 1)[-1] in NAMES


def filled(keys, count, values):
    """The `keys` (abundance keys) of the strata where `<count>.<stratum>` is above 0 in any of `values` ({row: {key:
    value}}): a report leaves empty strata out."""
    names = {n for n in NAMES if any((v.get('{}.{}'.format(count, n)) or 0) > 0 for v in values.values())}
    return [k for k in keys if k.rsplit('.', 1)[-1] in names]
