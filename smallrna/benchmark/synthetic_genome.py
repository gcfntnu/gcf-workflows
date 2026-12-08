"""Genome-wide synthetic human small-RNA reads of known origin (#412), generated from the miRBase files a declaration
fills (`synthetic.mode: genome`); the reduced-reference generator is synthetic.py.

What it draws (all from the declaration's fixed seed):

- **miRNAs.** `mirnas` annotated matures of the organism. Accessions with the same mature sequence count as one miRNA,
  named by their first accession in sorted order, as the evaluation collapses them (biological.collapse). Pairs one
  substitution apart are taken first, kept at a 100:1 ratio either way, or with the partner left out
  (`near_identical`). Each pair is a family of its own: the members' other near-identical relatives are absent and are
  relatives of no other chosen miRNA, so a read on a relative has one source (in large families such as miR-548 most
  pairs are left out). Then matures at several loci, then the rest at random, both without near-identical relatives.
- **Abundances.** Expected reads per million of a mixed sample, by rank: a Zipf curve, then a log-uniform low tail
  (`abundance`); ranks are assigned to the miRNAs at random, a pair's low member taking its partner's abundance / ratio.
- **Counts.** Mixed samples in two groups (`groups`). log2 mu_ij = log2 base_i + u_i1 v_j1 + u_i2 v_j2:
  - factor 1 is the group contrast (v = -1/2, +1/2), with sparse loadings, the true log2 fold changes (`structure.group`);
  - factor 2 is a nuisance (standard normal, correlated with the group), whose loadings miRNAs of one miRBase cluster
    share (`coregulate`).
  The mu are scaled to the sample's reads (lognormal), and counts are negative binomial with dispersion
  asymptotic + extra / expected count (`dispersion`).
- **Reads of a miRNA.** Canonical, 3' trimmed by 1-2 nt, 3' extended by 1-2 hairpin bases, a non-templated 3' tail
  (A, U, AA, UU or AAA: adenylation and uridylation, #509), or the 5' end moved by one (trimmed, or one hairpin base
  added). Each miRNA draws its own shares around `isomirs`. A
  class whose read would equal another mature, or a read of any class that another miRNA's loci could give, or that
  the hairpin cannot give, is left out for that miRNA. A tail whose first base any of the miRNA's hairpins has next
  (or might have: the mature ends its hairpin) is templated, so that class is left out too.
- **Differential usage** (`usage`, #567; Usage): in the mixed samples each drawn truth miRNA splits its reads in each
  sample by shares of the sample's own, Dirichlet around its shares in the sample's group with a precision alpha_i of
  its own (variation between samples beyond multinomial sampling), lognormal over the miRNAs with median `alpha` and
  log SD `alpha_sd_log`. Its shares in the first group are those it drew; in the second they are the same, except for a
  fraction `fraction` of the miRNAs, drawn independently of the group design's changes, in which one class (not the
  dominant one, with a share of at least `min_share`) has its odds multiplied by exp(delta) (delta from `log_odds`,
  with a random sign) and the shares are renormalised. From three streams of their own, so the miRNAs, abundances,
  counts and isomiR reads are the same with or without it, as is every sample but the mixed ones; the truth goes to
  `usage.tsv`.
- **Sequencing errors** (`errors`): substitutions at a per-base rate, raised at the first sequenced base (the insert's
  first base; with UMIs a UMI base, whose errors are not modelled); a substitution that would give another mature or a
  read any miRNA could give is drawn again. Base qualities (`qualities`) are binned NextSeq values, low on substituted
  bases.
- **Random reads** (`random_reads`).
- **Probe samples** (`probes`), each a canonical carrier (miRNAs outside the truth set, without near-identical
  relatives) plus one read class of other miRNAs: each isomiR class, or canonical reads with at least one error. Each
  class has `replicates` samples, and a control has the carrier only. Probe miRNAs are truth miRNAs, so they are also
  present, canonical, in the mixed samples.
- **Near look-alikes** (`lookalikes`, #550; decoys.LookAlikes): windows of the decoy classes' molecules one substitution
  from a miRBase mature, or the mature with a templated extension and a short tail, in the mixed samples (with a load
  that may differ between the groups) and a probe sample per class (`P_decoy_<class>-lookalike_<replicate>`, kind
  `decoy`), on a stream of their own after every other draw; the windows and the matures they resemble go to
  `lookalikes.tsv`.
- **Edited reads** (`edited`, #550; Edited): A-to-I sites from a table of the literature's, a share of each site
  miRNA's canonical reads read with G at the site (class `edited`, its miRNA's), with a share that may differ between
  the groups, and a probe sample of the site miRNAs' edited reads (`P_edited_<replicate>`); from a stream of their own,
  in place of canonical reads, so the other reads are the same.
- **Decoys** (`decoys`, #412 PR 2; decoys.py): reads of other RNA classes in the mixed samples, a probe sample per class
  and source (`P_decoy_<unit>_<replicate>`, kind `decoy`), probe samples of the miRBase matures that lie inside
  other-class molecules (`P_embedded_<class>_<replicate>`) and of fragments of their host molecules overlapping them
  (`P_overlap_<class>_<replicate>`, kind `overlap`), all drawn from a stream of their own after the miRNA reads, so the
  miRNA reads are the same with or without decoys.

Reads are the insert followed by the kit's adapter (with `umi` random nucleotides at both ends of the insert when the
kit has them). The truth has a row per sample, class and read sequence (with its number of substitutions); the design
tables give each sample's group and factor scores, and each miRNA's abundance, loadings, fold change, dispersion,
cluster and strata (with `usage`, also its usage design and class shares per group, Usage.table).
"""
import collections
import gzip
import math
from pathlib import Path
import re

import numpy as np

import decoys

ISOMIR_CLASSES = ('3p_trim_1', '3p_trim_2', '3p_templated_1', '3p_templated_2', '3p_add_A', '3p_add_U', '3p_add_AA', '3p_add_UU',
                  '3p_add_AAA', '5p_shift')
READ_CLASSES = ('canonical',) + ISOMIR_CLASSES
PROBE_CLASSES = ISOMIR_CLASSES + ('errors',)
TRUTH_COLUMNS = ('sample', 'class', 'mature_name', 'mature_id', 'sequence', 'count', 'errors', 'source', 'origin')
SAMPLE_COLUMNS = ('sample', 'kind', 'group', 'probe_class', 'replicate', 'reads', 'factor_group', 'factor_nuisance')
MIRNA_COLUMNS = ('mature_id', 'mature_name', 'accessions', 'sequence', 'base_per_million', 'log2fc', 'de', 'nuisance_loading',
                 'dispersion', 'cluster', 'loci', 'near_identical', 'near_role', 'probe_classes', 'inside')


def read_fasta(path, prefix):
    """{name: (accession, DNA sequence)} of a miRBase FASTA (mature.fa, hairpin.fa) for names starting with prefix."""
    records, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                fields = line[1:].split()
                name = fields[0] if fields[0].startswith(prefix) else None
                if name:
                    records[name] = [fields[1], []]
            elif name:
                records[name][1].append(line.strip().upper().replace('U', 'T'))
    return {n: (a, ''.join(s)) for n, (a, s) in records.items()}


def read_gff(path):
    """(mature loci {accession: [(chrom, start, end, strand, hairpin accession)]}, hairpin loci {accession: (chrom,
    start, end, strand)}) from a miRBase GFF3."""
    matures, hairpins = collections.defaultdict(list), {}
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(fields) != 9:
                continue
            attrs = dict(item.split('=', 1) for item in fields[8].split(';') if '=' in item)
            locus = (fields[0], int(fields[3]), int(fields[4]), fields[6])
            if fields[2] == 'miRNA':
                matures[attrs.get('Alias', attrs['ID'])].append(locus + (attrs.get('Derives_from', ''),))
            elif fields[2] == 'miRNA_primary_transcript':
                hairpins[attrs.get('Alias', attrs['ID'])] = locus
    return dict(matures), hairpins


def one_apart(sequences):
    """Pairs of distinct sequences of equal length that differ at one position."""
    pairs = set()
    by_length = collections.defaultdict(list)
    for s in sequences:
        by_length[len(s)].append(s)
    for length, group in by_length.items():
        masked = collections.defaultdict(list)
        for s in group:
            for i in range(length):
                masked[s[:i] + '.' + s[i + 1:]].append(s)
        for members in masked.values():
            members = sorted(set(members))
            pairs.update((a, b) for i, a in enumerate(members) for b in members[i + 1:])
    return sorted(pairs)


def clusters(hairpin_loci, distance):
    """{hairpin accession: cluster number}: hairpins on one chromosome and strand within `distance` of the previous one."""
    out, number = {}, 0
    by_place = collections.defaultdict(list)
    for accession, (chrom, start, end, strand) in hairpin_loci.items():
        by_place[(chrom, strand)].append((start, end, accession))
    for place in sorted(by_place):
        last_end = None
        for start, end, accession in sorted(by_place[place]):
            if last_end is None or start - last_end > distance:
                number += 1
            out[accession] = number
            last_end = max(end, last_end or end)
    return out


class Universe:
    """The organism's miRNAs as the generator and the evaluation see them: one miRNA per mature sequence (its first
    accession sorted), its loci, hairpins (the flanks of the mature in each; the first gives the templated reads),
    cluster and near-identical partners."""

    def __init__(self, mature_fa, hairpin_fa, gff, prefix, cluster_distance=10000):
        mature = read_fasta(mature_fa, prefix)
        hairpins = read_fasta(hairpin_fa, prefix)
        loci, hairpin_loci = read_gff(gff)
        hairpin_seq = {accession: seq for accession, seq in hairpins.values()}
        by_seq = collections.defaultdict(list)
        for name, (accession, seq) in mature.items():
            by_seq[seq].append((accession, name))
        self.mirnas = {}            # representative accession -> dict
        self.alias = {}             # accession -> representative
        for seq, members in by_seq.items():
            members.sort()
            rep = members[0][0]
            accessions = [a for a, _ in members]
            self.alias.update((a, rep) for a in accessions)
            places = [l for a in accessions for l in loci.get(a, [])]
            parents = list(dict.fromkeys(l[4] for l in places if l[4] in hairpin_seq))
            self.mirnas[rep] = {'name': members[0][1], 'accessions': accessions, 'sequence': seq, 'loci': len(places),
                                'hairpin': parents[0] if parents else '', 'hairpins': parents, 'cluster': 0}
        cluster_of = clusters(hairpin_loci, cluster_distance)
        for rep, m in self.mirnas.items():
            m['cluster'] = cluster_of.get(m['hairpin'], 0)
            m['flanks'] = []  # (upstream, downstream) of the mature in each hairpin, None where it is not found
            for parent in m['hairpins']:
                hairpin = hairpin_seq[parent]
                offset = hairpin.find(m['sequence'])
                m['flanks'].append((hairpin[:offset], hairpin[offset + len(m['sequence']):]) if offset >= 0 else None)
            m['upstream'], m['downstream'] = m['flanks'][0] if m['flanks'] and m['flanks'][0] else (None, None)
        rep_of_seq = {m['sequence']: rep for rep, m in self.mirnas.items()}
        self.near = collections.defaultdict(set)
        for a, b in one_apart(rep_of_seq):
            self.near[rep_of_seq[a]].add(rep_of_seq[b])
            self.near[rep_of_seq[b]].add(rep_of_seq[a])
        self.mature_sequences = set(rep_of_seq)

    def annotated(self):
        return sorted(rep for rep, m in self.mirnas.items() if m['loci'])


def variant(m, read_class, shift_sign):
    """The read of a miRNA (Universe entry) of a class, or None when the hairpin cannot give it."""
    seq, up, down = m['sequence'], m['upstream'], m['downstream']
    if read_class == 'canonical':
        return seq
    if read_class.startswith('3p_trim_'):
        return seq[:-int(read_class[-1])]
    if read_class.startswith('3p_templated_'):
        k = int(read_class[-1])
        return seq + down[:k] if down is not None and len(down) >= k else None
    if read_class.startswith('3p_add_'):
        tail = read_class[len('3p_add_'):].replace('U', 'T')
        # a tail whose first base any hairpin has next is templated: not this class; nor where a hairpin's next base is
        # unknown
        nexts = [f[1][:1] if f else '' for f in m['flanks']]
        return seq + tail if nexts and all(b not in ('', tail[0]) for b in nexts) else None
    if read_class == '5p_shift':
        if shift_sign > 0:
            return seq[1:]
        return up[-1] + seq if up else None
    raise ValueError('unknown read class {!r}'.format(read_class))


def possible_reads(m, min_length):
    """Every read of a miRNA's classes that any of its loci could give: both 5' shifts, every tail (templated or not),
    and each hairpin's templated bases; reads shorter than `min_length` (the filter's minimum) are none."""
    seq = m['sequence']
    out = {seq, seq[:-1], seq[:-2], seq[1:], seq + 'A', seq + 'T', seq + 'AA', seq + 'TT', seq + 'AAA'}
    for up, down in filter(None, m['flanks']):
        out.update(seq + down[:k] for k in (1, 2) if len(down) >= k)
        if up:
            out.add(up[-1] + seq)
    return {s for s in out if len(s) >= min_length}


def abundances(n, spec, rng):
    """Expected reads per million for ranks 1..n: Zipf, then a log-uniform tail."""
    tail = spec.get('tail') or {}
    tail_n = min(int(tail.get('mirnas', 0)), n)
    low, high = tail.get('reads', [1, 50])
    tail_reads = np.sort(np.exp(rng.uniform(math.log(low), math.log(high), tail_n)))[::-1]
    head = np.arange(1, n - tail_n + 1, dtype=float) ** -float(spec['zipf'])
    head_reads = head / head.sum() * (1e6 - tail_reads.sum())
    return np.concatenate([head_reads, tail_reads])


def choose(universe, spec, rng):
    """(truth miRNAs, their abundances {rep: per million}, near roles {rep: (partner, role)}, absent relatives).

    A pair (or a single member with its partner absent) is a family of its own: no member or relative of it is a
    relative of another chosen miRNA, and the relatives other than the partner are absent, so a read on a relative has
    one source. The other miRNAs have no near-identical relatives."""
    n = int(spec['mirnas'])
    near_spec = spec.get('near_identical') or {}
    ratio, alone = float(near_spec.get('ratio', 100)), float(near_spec.get('partner_absent', 0.33))
    annotated = set(universe.annotated())
    pairs = sorted({tuple(sorted((a, b))) for a in annotated for b in universe.near[a] if b in annotated})
    chosen, roles, absent = [], {}, set()
    for a, b in rng.permutation(np.array(pairs, dtype=object)).tolist() if pairs else []:
        if n - len(chosen) < 2:  # a pair is never cut
            break
        if ({a, b} | universe.near[a] | universe.near[b]) & (set(chosen) | absent):
            continue
        high, low = (a, b) if rng.random() < 0.5 else (b, a)
        if rng.random() < alone:
            roles[high] = ('', 'alone')
            members = [high]
        else:
            roles[high], roles[low] = (low, 'high'), (high, 'low')
            members = [high, low]
        chosen += members
        absent |= {p for r in members for p in universe.near[r] if p not in members}
    multi = [r for r in sorted(annotated) if universe.mirnas[r]['loci'] > 1 and not universe.near[r]]
    rest = [r for r in sorted(annotated) if universe.mirnas[r]['loci'] == 1 and not universe.near[r]]
    for r in rng.permutation(np.array(multi, dtype=object)).tolist() + rng.permutation(np.array(rest, dtype=object)).tolist():
        if len(chosen) >= n:
            break
        chosen.append(r)
    family = {r: frozenset({r, roles.get(r, ('', ''))[0]} - {''}) for r in chosen}
    for r in list(chosen) + sorted(absent):
        if len({family[c] for c in ({r} | universe.near[r]) if c in family}) > 1:
            raise RuntimeError('{} is near-identical to miRNAs of two chosen families'.format(universe.mirnas[r]['name']))
    lows = [r for r in chosen if roles.get(r, ('', ''))[1] == 'low']
    units = [r for r in chosen if r not in lows]
    values = abundances(len(units), spec['abundance'], rng)
    base = dict(zip(rng.permutation(np.array(units, dtype=object)).tolist(), values))
    for r in lows:
        base[r] = base[roles[r][0]] / ratio
    return chosen, base, roles, absent


def structure(chosen, base, universe, spec, groups, rng):
    """(sample scores [(group, v_group, v_nuisance)], loadings {rep: (log2 fold change, nuisance loading)})."""
    names = list(groups)
    if len(names) != 2 or min(int(v) for v in groups.values()) < 2:
        raise ValueError('synthetic.groups must name two groups of at least two samples each, got {}'.format(dict(groups)))
    labels = [g for g in names for _ in range(int(groups[g]))]
    v1 = np.array([-0.5 if g == names[0] else 0.5 for g in labels])
    st = spec['structure']
    rho = float(st['nuisance'].get('group_correlation', 0))
    z = (v1 - v1.mean()) / v1.std()
    v2 = rho * z + math.sqrt(1 - rho ** 2) * rng.standard_normal(len(labels))
    v2 = (v2 - v2.mean()) / v2.std()
    group = st['group']
    n_de = int(round(float(group['fraction']) * len(chosen)))
    include = set(group.get('include') or [])
    # The group design draws from a stream of its own (#453): a scenario that changes it keeps the base set's nuisance
    # loadings, which follow on the main stream.
    grng = np.random.default_rng(np.random.SeedSequence(int(spec.get('seed', 1)), spawn_key=(2,)))
    # `abundant` (#453's unbalanced scenario): the most abundant chosen miRNAs change first, so the composition shifts
    abundant = group.get('abundant') or 0
    if isinstance(abundant, bool) or not isinstance(abundant, int) or not 0 <= abundant <= n_de:
        raise ValueError('structure.group.abundant must be a whole number from 0 to the miRNAs that change ({}), got {!r}'.format(n_de, abundant))
    top = sorted(chosen, key=lambda r: (-base[r], r))[:abundant]
    rest = [r for r in chosen if r not in top]
    special = [r for r in rest if ('near_identical' in include and universe.near[r]) or
               ('multi_locus' in include and universe.mirnas[r]['loci'] > 1)]
    others = [r for r in rest if r not in special]
    k = min(len(special), (n_de - len(top)) // 4)
    special = grng.permutation(np.array(special, dtype=object)).tolist()
    others = grng.permutation(np.array(others, dtype=object)).tolist()
    de = top + special[:k] + others[:n_de - len(top) - k]
    de += special[k:k + n_de - len(de)]  # too few others: the rest from the special miRNAs, in their drawn order
    fold = {r: float(grng.choice(group['log2'])) for r in de}
    sd = float(st['nuisance'].get('sd', 0.5))
    shared = float((spec.get('coregulate') or {}).get('shared', 0))
    cluster_effect = {}
    nuisance = {}
    for r in chosen:
        c = universe.mirnas[r]['cluster']
        if c and c not in cluster_effect:
            cluster_effect[c] = rng.standard_normal()
        common = cluster_effect[c] if c else rng.standard_normal()
        nuisance[r] = sd * (math.sqrt(shared) * common + math.sqrt(1 - shared) * rng.standard_normal())
    scores = list(zip(labels, v1.tolist(), v2.tolist()))
    return scores, {r: (fold.get(r, 0.0), nuisance[r]) for r in chosen}


def counts(chosen, base, loadings, scores, spec, rng):
    """{(sample index, rep): count} of the mixed samples, their reads, each miRNA's dispersion, and per sample the
    expected reads per unit of a miRNA's base abundance (library over the composition sum), with which a miRNA without
    a designed change, added after the draw, keeps its place among the unchanged ones (#577 review)."""
    reads_spec = spec['reads']
    mean, cv = float(reads_spec['mean']), float(reads_spec.get('cv', 0))
    sigma = math.sqrt(math.log(1 + cv ** 2))
    library = mean * np.exp(rng.normal(-sigma ** 2 / 2, sigma, len(scores)))
    b = np.array([base[r] for r in chosen])
    u1 = np.array([loadings[r][0] for r in chosen])
    u2 = np.array([loadings[r][1] for r in chosen])
    v1 = np.array([s[1] for s in scores])
    v2 = np.array([s[2] for s in scores])
    log_mu = np.log2(b)[:, None] + np.outer(u1, v1) + np.outer(u2, v2)
    p = 2 ** log_mu
    composition = p.sum(axis=0)
    p /= composition
    expected = p * library[None, :]
    disp = spec['dispersion']
    phi = float(disp['asymptotic']) + float(disp['extra']) / np.maximum(expected.mean(axis=1), 1e-9)
    shape = 1 / phi[:, None]
    lam = rng.gamma(shape, expected / shape)
    drawn = rng.poisson(lam)
    table = {(j, r): int(drawn[i, j]) for i, r in enumerate(chosen) for j in range(len(scores))}
    return table, library, dict(zip(chosen, phi.tolist())), library / composition


class Reads:
    """Read classes, errors and qualities of the generator; the sequences no generated read may become."""

    def __init__(self, universe, chosen, spec, rng, umi=0):
        self.universe, self.rng, self.umi = universe, rng, umi
        self.min_length = min_length(spec)
        self.shares, self.reads = {}, {}
        self.sign = {r: (1 if rng.random() < 0.5 else -1) for r in chosen}
        self.mean = spec['isomirs']
        self.source = collections.defaultdict(set)  # read -> the miRNAs whose loci could give it in some class
        for rep, m in universe.mirnas.items():
            for s in possible_reads(m, self.min_length):
                self.source[s].add(rep)
        self.forbidden = set(universe.mature_sequences) | set(self.source)
        for r in chosen:
            self.add(r, rng)
        self.forbidden |= {s for reads in self.reads.values() for s in reads.values()}
        err = spec['errors']
        self.rate, self.first = float(err['rate']), float(err['first_base'])
        q = spec['qualities']
        self.q_correct = (np.array([int(k) for k in q['correct']]), np.array([float(v) for v in q['correct'].values()]))
        self.q_error = (np.array([int(k) for k in q['error']]), np.array([float(v) for v in q['error'].values()]))
        self.pool = {}

    def add(self, r, rng):
        """A miRNA's reads per class and its class shares, drawn from rng (Edited's extra miRNAs draw them later)."""
        universe = self.universe
        if r not in self.sign:
            self.sign[r] = 1 if rng.random() < 0.5 else -1
        m = universe.mirnas[r]
        reads = {}
        for c in READ_CLASSES:
            s = variant(m, c, self.sign[r])
            if s is None or len(s) < self.min_length:
                continue
            # an isomiR equal to another mature, or to a read another miRNA could give, is left out (the canonical
            # read stays)
            if c != 'canonical' and (s in universe.mature_sequences or self.source[s] - {r}):
                continue
            reads[c] = s
        self.reads[r] = reads
        weights = np.array([float(self.mean.get(c, 0)) if c in reads else 0.0 for c in READ_CLASSES])
        alpha = np.maximum(weights * 50, 1e-9)
        share = rng.dirichlet(alpha) * (weights > 0)
        self.shares[r] = share / share.sum()

    def split(self, r, n, shares=None):
        """{class: reads} of a miRNA's n reads, by its class shares or by `shares` (a mixed sample's own, Usage)."""
        drawn = self.rng.multinomial(n, self.shares[r] if shares is None else shares)
        return {c: int(k) for c, k in zip(READ_CLASSES, drawn) if k}

    def error_rates(self, length):
        """Per-base substitution rates of an insert: the first cycle's raised rate falls on its first base, or with UMIs
        on the UMI."""
        return np.array([self.rate if self.umi else self.first] + [self.rate] * (length - 1))

    def substitute(self, seq, at_least_one=False):
        """(read, positions) with substitutions at the per-base rates, never another mature or miRNA read."""
        rates = self.error_rates(len(seq))
        for _ in range(100):
            hits = np.nonzero(self.rng.random(len(seq)) < rates)[0]
            if at_least_one and not len(hits):
                hits = np.array([int(self.rng.choice(len(seq), p=rates / rates.sum()))])
            read = list(seq)
            for i in hits:
                read[i] = self.rng.choice([b for b in 'ACGT' if b != seq[i]])
            read = ''.join(read)
            if not len(hits) or read not in self.forbidden:
                return read, hits.tolist()
        raise RuntimeError('no substitution of {} in 100 draws avoids the reads of other miRNAs'.format(seq))

    def with_errors(self, seq, n):
        """[(read, count, positions)]: n reads of seq, some with substitutions."""
        p_any = 1 - float(np.prod(1 - self.error_rates(len(seq))))
        k = int(self.rng.binomial(n, p_any))
        out = collections.Counter()
        for _ in range(k):
            read, hits = self.substitute(seq, at_least_one=True)
            out[(read, tuple(hits))] += 1
        rows = [(seq, n - k, ())] if n - k else []
        return rows + [(read, c, hits) for (read, hits), c in out.items()]

    def fork(self, rng):
        """The same error and quality model drawing from another stream (decoys.py), with qualities of its own."""
        other = object.__new__(Reads)
        other.__dict__.update(self.__dict__)
        other.rng, other.pool = rng, {}
        return other

    def quality(self, length, error_positions=()):
        """A quality string: correct bases from a pool of 256 drawn strings per length, substituted bases drawn anew."""
        if length not in self.pool:
            values, probs = self.q_correct
            drawn = self.rng.choice(values, size=(256, length), p=probs)
            self.pool[length] = [''.join(chr(33 + int(v)) for v in row) for row in drawn]
        q = self.pool[length][int(self.rng.integers(256))]
        if error_positions:
            ev, ep = self.q_error
            q = list(q)
            for i, v in zip(error_positions, self.rng.choice(ev, size=len(error_positions), p=ep)):
                q[i] = chr(33 + int(v))
            q = ''.join(q)
        return q


USAGE_DEFAULTS = {'alpha': 300, 'alpha_sd_log': 0, 'min_share': 0.05}
USAGE_FILE = 'usage.tsv'   # the usage truth, a benchmark-written name only for a declaration with `usage` (benchmark.check_list_name)
MAX_LOG_ODDS = 20          # a usage change's log odds ratio at most (about 5e8-fold odds), so exp() keeps every share finite
PRECISION_RANGE = (np.finfo(float).tiny, 1e300)   # a Dirichlet concentration a draw takes: normal floats, total at most 1e300
USAGE_COLUMNS = (('mature_id', 'mature_name', 'log2fc', 'usage', 'category', 'class', 'log_odds', 'alpha', 'group_a', 'group_b') +
                 tuple('share_a_' + c for c in READ_CLASSES) + tuple('share_b_' + c for c in READ_CLASSES))


def usage_settings(declared):
    """`synthetic.usage` (#567) with its defaults (USAGE_DEFAULTS), or ValueError: `fraction`, the share of the truth
    miRNAs whose isomiR usage changes; `log_odds`, the sizes of the changes (natural log odds ratios above 0, each given a
    random sign, at most MAX_LOG_ODDS); `alpha`, the median over the miRNAs of the per-sample Dirichlet shares' precision,
    and `alpha_sd_log`, the standard deviation of its log over the miRNAs (0: one precision for all); `min_share`, the
    smallest share of a class that may change."""
    def number(v):   # an integer beyond the float range is no number here (#676 review), as are booleans, inf and nan
        try:
            return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
        except OverflowError:
            return False
    if not isinstance(declared, dict) or set(declared) - {'fraction', 'log_odds'} - set(USAGE_DEFAULTS) or not {'fraction', 'log_odds'} <= set(declared):
        raise ValueError('synthetic.usage takes fraction and log_odds, and alpha (default {alpha}), alpha_sd_log (default {alpha_sd_log}) '
                         'and min_share (default {min_share}), got {declared!r}'.format(declared=declared, **USAGE_DEFAULTS))
    d = dict(USAGE_DEFAULTS, **declared)
    if not number(d['fraction']) or not 0 <= d['fraction'] <= 1:
        raise ValueError('synthetic.usage.fraction must be a share of the truth miRNAs from 0 to 1, got {!r}'.format(d['fraction']))
    if not isinstance(d['log_odds'], list) or not d['log_odds'] or not all(number(v) and 0 < v <= MAX_LOG_ODDS for v in d['log_odds']):
        raise ValueError('synthetic.usage.log_odds must list log odds ratios above 0 and at most {} (each change takes a random sign), '
                         'got {!r}'.format(MAX_LOG_ODDS, d['log_odds']))
    if not number(d['alpha']) or d['alpha'] <= 0:
        raise ValueError('synthetic.usage.alpha must be a number above 0 (the median precision), got {!r}'.format(d['alpha']))
    if not number(d['alpha_sd_log']) or d['alpha_sd_log'] < 0:
        raise ValueError('synthetic.usage.alpha_sd_log must be a number of at least 0 (the SD of log alpha over the miRNAs), got {!r}'.format(
            d['alpha_sd_log']))
    if not number(d['min_share']) or not 0 <= d['min_share'] < 1:
        raise ValueError('synthetic.usage.min_share must be a share from 0 to below 1, got {!r}'.format(d['min_share']))
    return d


class Usage:
    """Differential isomiR usage (#567), declared under `synthetic.usage` (usage_settings), for the drawn truth miRNAs.

    A miRNA's mean shares in the first group (a) are its class shares (Reads.add). A share `fraction` of the miRNAs
    change their usage, drawn from a stream of their own, independently of the group design's changes (the miRNAs in
    random order, passing over those without an eligible class; too few with one stop): one class k* among those with a
    share of at least `min_share` other than the largest is drawn, and in the second group (b) its odds are multiplied by
    exp(delta), delta one of `log_odds` with a random sign, the shares renormalised. k* is the class changed directly: the
    other classes keep their ratios to one another, but their shares change with the renormalisation, so the change is
    the miRNA's; a positive delta raises k* in the second group, as a positive log2 fold change raises a miRNA. In a mixed
    sample of group g a miRNA's reads split by shares of the sample's own, drawn (draw) from Dirichlet(alpha_i x its
    mean shares in g) over the classes it has, from another stream. Each miRNA's precision alpha_i is `alpha` x
    exp(`alpha_sd_log` x z_i), z_i standard normal from a third stream, drawn for every miRNA whatever the declaration, so
    a scenario that changes the precision keeps the usage design, and one that changes alpha_sd_log keeps each miRNA's
    place in the spread. A precision above PRECISION_RANGE, or one that gives a class of either group a concentration
    below it, stops before any share is drawn."""

    def __init__(self, declared, chosen, reads, seed):
        d = usage_settings(declared)
        self.min_share = float(d['min_share'])
        design = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(10,)))
        self.rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(11,)))
        self.chosen = list(chosen)
        z = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(12,))).standard_normal(len(self.chosen))
        self.alpha = {r: precision(float(d['alpha']), float(d['alpha_sd_log']), float(zi), r) for r, zi in zip(self.chosen, z)}
        self.a = {r: reads.shares[r] for r in chosen}
        n = int(round(float(d['fraction']) * len(chosen)))
        self.changed = {}   # rep -> (index of k* in READ_CLASSES, delta)
        for r in design.permutation(np.array(self.chosen, dtype=object)).tolist() if n else []:
            eligible = self.eligible(self.a[r])
            if eligible:
                k = eligible[int(design.integers(len(eligible)))]
                self.changed[r] = (k, float(design.choice(d['log_odds'])) * (1 if design.random() < 0.5 else -1))
                if len(self.changed) == n:
                    break
        if len(self.changed) < n:
            raise ValueError('synthetic.usage: {} of the {} truth miRNAs have a class other than their largest with a share of at least '
                             '{}, fewer than the {} that fraction {} asks for'.format(len(self.changed), len(chosen), self.min_share, n, d['fraction']))
        self.b = {r: odds_changed(self.a[r], *self.changed[r], r) if r in self.changed else self.a[r] for r in self.chosen}
        for r in self.chosen:   # every class each draw takes a concentration of at least the smallest normal float
            for group, shares in (('first', self.a[r]), ('second', self.b[r])):
                low = float(shares[shares > 0].min()) * self.alpha[r]
                if not low >= PRECISION_RANGE[0]:
                    raise ValueError('synthetic.usage.alpha and alpha_sd_log give {} a precision of {:g}, so a class of share {:g} in the {} '
                                     'group a Dirichlet concentration of {:g}, below {:g}; raise alpha or lower alpha_sd_log'.format(
                                         r, self.alpha[r], float(shares[shares > 0].min()), group, low, PRECISION_RANGE[0]))

    def eligible(self, shares):
        """The classes (indices in READ_CLASSES) whose usage may change: present, at least min_share, not the largest."""
        top = int(np.argmax(shares))
        return [k for k, s in enumerate(shares) if s > 0 and s >= self.min_share and k != top]

    def draw(self, r, second):
        """A mixed sample's class shares of miRNA r: Dirichlet around its mean shares in the second group or the first."""
        mean = (self.b if second else self.a)[r]
        present = np.nonzero(mean > 0)[0]
        out = np.zeros(len(mean))
        out[present] = self.rng.dirichlet(self.alpha[r] * mean[present])
        return out

    def table(self, names, loadings, groups):
        """usage.tsv's rows (USAGE_COLUMNS), one per drawn truth miRNA: its log2 fold change (the group design's), whether
        its usage changes, the category (neither, abundance, usage, both), k* and delta, its precision alpha_i, the two
        groups (a the first, b the second) and the mean shares of every class in each."""
        rows = []
        for r in sorted(self.chosen, key=lambda x: names[x]):
            fold = loadings[r][0]
            k, delta = self.changed.get(r, (None, 0.0))
            category = ('both' if fold else 'usage') if r in self.changed else ('abundance' if fold else 'neither')
            rows.append((r, names[r], fold, int(r in self.changed), category, READ_CLASSES[k] if k is not None else '', delta, rounded(self.alpha[r]),
                         groups[0], groups[1]) + tuple(rounded(s) for s in list(self.a[r]) + list(self.b[r])))
        return rows


def rounded(value):
    """A float to six significant digits, as usage.tsv writes them."""
    return float('{:.6g}'.format(value))


def precision(alpha, sd_log, z, rep):
    """A miRNA's Dirichlet precision, alpha x exp(sd_log x z), checked in log space against PRECISION_RANGE's top before
    it is computed (#676 review): above it stops; one that underflows is caught by the concentrations (Usage)."""
    log_alpha = math.log(alpha) + sd_log * z
    if log_alpha > math.log(PRECISION_RANGE[1]):
        raise ValueError('synthetic.usage.alpha {:g} and alpha_sd_log {:g} give {} a precision of exp({:.1f}), above {:g}; lower alpha or '
                         'alpha_sd_log'.format(alpha, sd_log, rep, log_alpha, PRECISION_RANGE[1]))
    try:   # computed as before #676's review, so the draws of valid settings stay the same
        return alpha * math.exp(sd_log * z)
    except OverflowError:   # a tiny alpha with a large exponent: the same value, from the log
        return math.exp(log_alpha)


def odds_changed(shares, k, delta, rep=''):
    """Class shares with class k's odds multiplied by exp(delta), renormalised: the others keep their ratios to one
    another, their shares change. A class the change would leave without a positive finite share stops (#676 review)."""
    out = np.array(shares, dtype=float)
    out[k] *= math.exp(delta)
    out = out / out.sum()
    present = np.asarray(shares) > 0
    if not np.isfinite(out).all() or not (out[present] > 0).all():
        raise ValueError('synthetic.usage.log_odds: a change of {:g} in class {} leaves a class of {} without a positive share; declare '
                         'smaller log odds ratios'.format(delta, READ_CLASSES[k], rep or 'a miRNA'))
    return out


SITE_COLUMNS = ('mature_id', 'mirna', 'mature', 'position', 'source')


def read_sites(path):
    """[(mature accession, mature name, 1-based position, the mature sequence the position is on)] of an A-to-I site
    table (#550; tab-separated, `#` comments, columns SITE_COLUMNS)."""
    lines = [line.rstrip('\n') for line in open(path) if line.strip() and not line.startswith('#')]
    header = lines[0].split('\t') if lines else []
    if not set(SITE_COLUMNS) <= set(header):
        raise ValueError('{}: columns {} expected, got {}'.format(path, ', '.join(SITE_COLUMNS), ', '.join(header)))
    rows = [dict(zip(header, line.split('\t'))) for line in lines[1:]]
    if not all(r['position'].isdigit() and r['source'] and r['mature'] for r in rows):
        raise ValueError('{}: every site needs a whole-number position, its mature sequence and a source'.format(path))
    return [(r['mature_id'], r['mirna'], int(r['position']), r['mature']) for r in rows]


FLOOR = 20.0   # per million: a probe miRNA is present, canonical, in every mixed sample (miRge3's project rule)


def draw_carriers(universe, taken, n, prng):
    """The probe samples' carrier: n annotated miRNAs outside `taken`, without near-identical relatives, of one accession."""
    pool = [r for r in universe.annotated() if r not in taken and not universe.near[r] and len(universe.mirnas[r]['accessions']) == 1]
    return prng.permutation(np.array(pool, dtype=object)).tolist()[:n]


class Edited:
    """A-to-I edited reads (#550), declared under `synthetic.edited`: the listed sites (`sites`, read_sites; a site must
    be an A of its mature, is left out where the release's mature is missing or differs from the table's, and where the
    edited read, read as G, equals another mature or a read any miRNA could give, or is shorter than the minimum read
    length) of the chosen miRNAs and of the extra ones (add_extras). In the mixed samples a share `share` of a site miRNA's canonical
    reads without errors is edited, its sites sharing it equally; with `group`, the share's log2 change between the
    groups (the second over the first, as the group score is -1/2 or +1/2), at most MAX_EDITED. An edited read keeps its
    miRNA (truth class `edited`). Edited reads replace canonical ones of the same length and place, from a stream of their
    own, so every other read, quality and UMI is the same with or without them."""
    MAX_EDITED = 0.9

    def __init__(self, spec, sites, universe, reads, seed):
        self.rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(6,)))
        self.reads = reads.fork(self.rng)
        # the extra miRNAs' abundances, reads and counts: a stream of their own, so a scenario that changes the edited
        # share keeps them
        self.extra_rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(7,)))
        self.extra_reads = reads.fork(self.extra_rng)
        # the probe sample P_edited writes from a stream of its own, so the mixed samples' edits leave its qualities and
        # UMIs as they are (#577 review)
        self.probe_reads = reads.fork(np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(9,))))
        self.share, self.group = float(spec.get('share', 0.1)), float(spec.get('group', 0.0))
        self.sites, self.left_out = collections.defaultdict(list), []   # rep -> [(position, edited read)]
        for accession, name, position, mature in sites:
            rep = universe.alias.get(accession)
            seq = universe.mirnas[rep]['sequence'] if rep else ''
            if seq != mature:   # another release: its mature is missing or differs, so the position may not hold
                self.left_out.append((name, position, 'mature differs in this release' if rep else 'mature not in this release'))
                continue
            if not 1 <= position <= len(seq) or seq[position - 1] != 'A':
                raise ValueError('edited site {} ({}) position {}: not an A of the mature'.format(name, accession, position))
            read = seq[:position - 1] + 'G' + seq[position:]
            if len(read) < reads.min_length:   # filtered out before any route, so it could never be recovered (#577 review)
                self.left_out.append((name, position, 'shorter than the minimum read length'))
            elif read in reads.forbidden:
                self.left_out.append((name, position, 'another miRNA\'s read'))
            elif (position, read) not in self.sites[rep]:
                self.sites[rep].append((position, read))
        self.sites, self.extras, self.base, self.phi = dict(self.sites), [], {}, {}
        self.universe = universe

    def add_extras(self, chosen, absent, carriers, base, per_base, dispersion):
        """The site miRNAs the draw left out, as extra truth miRNAs without a designed change (#550): those annotated,
        without near-identical relatives, not absent and not a carrier, each with an abundance drawn from the truth
        miRNAs' of at least FLOOR per million (so each can be a probe miRNA) and the dispersion of counts(); the other
        sites are left out. Their reads per class come from Reads.add, all on extra_rng. `per_base`: counts()' expected
        reads per unit of base abundance in each mixed sample, so an extra moves with the unchanged miRNAs when the
        composition does (#577 review)."""
        u = self.universe
        pool = sorted(v for v in base.values() if v >= FLOOR)
        for rep in sorted(self.sites):
            if rep in chosen:
                continue
            m = u.mirnas[rep]
            if m['loci'] and not u.near[rep] and rep not in absent and rep not in carriers and pool:
                self.extras.append(rep)
                self.base[rep] = float(self.extra_rng.choice(pool))
                expected = self.base[rep] * float(np.mean(per_base))
                self.phi[rep] = float(dispersion['asymptotic']) + float(dispersion['extra']) / max(expected, 1e-9)
            else:
                self.left_out += [(m['name'], p, 'not drawn and not addable') for p, _ in self.sites[rep]]
        self.sites = {r: s for r, s in self.sites.items() if r in chosen or r in self.extras}

    def edited_reads(self):
        """The edited reads of the sites in use, which no decoy or look-alike read may be (#577 review)."""
        return {read for sites in self.sites.values() for _, read in sites}

    def count(self, rep, per_base):
        """An extra miRNA's count in a mixed sample whose expected reads per unit of base abundance are `per_base`
        (counts()): negative binomial, as counts()."""
        mu = self.base[rep] * per_base
        shape = 1 / self.phi[rep]
        return int(self.extra_rng.poisson(self.extra_rng.gamma(shape, mu / shape)))

    def split(self, rep, read, count, group_score):
        """[(read, count, class, origin)]: a site miRNA's canonical read without errors and its count, part of it edited."""
        share = min(self.share * 2 ** (self.group * group_score), self.MAX_EDITED)
        edited = int(self.rng.binomial(count, share))
        by_site = self.rng.multinomial(edited, [1 / len(self.sites[rep])] * len(self.sites[rep])) if edited else [0] * len(self.sites[rep])
        out = [(read, count - edited, 'canonical', '')] if count - edited else []
        return out + [(e, int(k), 'edited', 'A-to-I:{}'.format(p)) for (p, e), k in zip(self.sites[rep], by_site) if k]


def write_fastq(path, sample, rows, adapter, umi, reads, more=()):
    """Gzipped FASTQ of one sample: rows [(insert, count, error positions)]; [umi]insert[umi]adapter. `more` [(rows,
    reads)] follow, their UMIs and qualities drawn from their own Reads (the decoys' stream)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with gzip.open(path, 'wt', compresslevel=1) as fh:
        chunk = []
        for part_rows, part_reads in [(rows, reads)] + list(more):
            rng = part_reads.rng
            for insert, count, positions in part_rows:
                for _ in range(count):
                    left = ''.join(rng.choice(list('ACGT'), umi)) if umi else ''
                    right = ''.join(rng.choice(list('ACGT'), umi)) if umi else ''
                    seq = left + insert + right + adapter
                    qual = part_reads.quality(len(seq), [p + umi for p in positions])
                    chunk.append('@{}_{}\n{}\n+\n{}\n'.format(sample, n, seq, qual))
                    n += 1
                    if len(chunk) >= 10000:
                        fh.write(''.join(chunk))
                        chunk = []
        fh.write(''.join(chunk))
    return n


def hairpin_records(hairpin_fa, prefix, universe):
    """[(name, sequence, [(start, end) of each mature in it])] of the organism's miRBase hairpins."""
    spans = collections.defaultdict(list)
    for m in universe.mirnas.values():
        for parent, flank in zip(m['hairpins'], m['flanks']):
            if flank:
                spans[parent].append((len(flank[0]), len(flank[0]) + len(m['sequence'])))
    return [(name, seq, sorted(spans.get(accession, []))) for name, (accession, seq) in sorted(read_fasta(hairpin_fa, prefix).items())]


def min_length(spec):
    """`min_length`, the shortest read the project's filter keeps (#500): prepare records the kit's (or the declaration's)
    filter minimum here, and no read of the truth, of the possible reads of other miRNAs or of the decoys is shorter."""
    value = spec.get('min_length')
    if type(value) is not int or value < 1:
        raise ValueError('synthetic.min_length must be the filter\'s minimum read length (prepare sets it), got {!r}'.format(value))
    return value


def generate(spec, mature_fa, hairpin_fa, gff, prefix, adapter, umi, fastq_path, decoy_sources=None, tables=None, edited_sites=None):
    """Write every sample's FASTQ (fastq_path(sample) -> Path) and return (truth rows, sample rows, miRNA rows).
    `decoy_sources` {source: path} are the filled files of `decoys` (decoys.SOURCES); `tables`, a dict, gets the other
    tables to write {file name: (columns, rows)} (the look-alike windows and edited sites, #550; the usage design,
    #567); `edited_sites` the rows of `edited`'s site table (read_sites)."""
    rng = np.random.default_rng(int(spec.get('seed', 1)))
    universe = Universe(mature_fa, hairpin_fa, gff, prefix, int((spec.get('coregulate') or {}).get('distance', 10000)))
    chosen, base, roles, absent = choose(universe, spec, rng)
    groups = spec['groups']
    scores, loadings = structure(chosen, base, universe, spec, groups, rng)
    table, library, phi, per_base = counts(chosen, base, loadings, scores, spec, rng)
    # the isomiR design and the reads' errors draw from a stream of their own (#453): the counts' draws take a varying
    # number of random numbers, so a scenario would otherwise change every miRNA's isomiRs
    reads = Reads(universe, chosen, spec, np.random.default_rng(np.random.SeedSequence(int(spec.get('seed', 1)), spawn_key=(4,))), umi)
    # #567: differential usage and per-sample shares of the drawn truth miRNAs, from streams of their own (the extra site
    # miRNAs of `edited` keep their shares, as their counts and splits share a stream)
    usage = Usage(spec['usage'], chosen, reads, int(spec.get('seed', 1))) if 'usage' in spec else None
    edit = Edited(spec['edited'], edited_sites or [], universe, reads, int(spec.get('seed', 1))) if spec.get('edited') else None
    if edit:   # the site miRNAs the draw left out join as extra truth miRNAs; the carrier as the probes draw it, with or without them
        declared_probes = spec.get('probes') or {}
        carriers = draw_carriers(universe, set(chosen) | absent, int(declared_probes['carrier']['mirnas']),
                                 np.random.default_rng(np.random.SeedSequence(int(spec.get('seed', 1)), spawn_key=(3,)))) if declared_probes else []
        edit.add_extras(set(chosen), absent, set(carriers), base, per_base, spec['dispersion'])
        for r in edit.extras:
            reads.add(r, edit.extra_rng)
    decoy = None
    if spec.get('decoys'):  # after every miRNA draw, on a stream of its own
        decoy = decoys.Decoys(spec['decoys'], decoy_sources or {}, universe, hairpin_records(hairpin_fa, prefix, universe), reads,
                              int(spec.get('seed', 1)), edit.edited_reads() if edit else ())
    look = None
    if spec.get('lookalikes'):  # #550: on a stream of its own, after every other draw
        if not decoy:
            raise ValueError('synthetic.lookalikes reads the sources of synthetic.decoys, which is not declared')
        look = decoys.LookAlikes(spec['lookalikes'], decoy_sources or {}, universe, hairpin_records(hairpin_fa, prefix, universe), reads,
                                 int(spec.get('seed', 1)), edit.edited_reads() if edit else ())
        if tables is not None:
            tables['lookalikes.tsv'] = (decoys.LOOKALIKE_COLUMNS, look.table)
    names = {r: universe.mirnas[r]['name'] for r in universe.mirnas}
    truth, samples = [], []
    width = len(str(len(scores)))
    random_spec = spec.get('random_reads') or {}
    if random_spec.get('per_million') and random_spec.get('length', [18, 26])[0] < reads.min_length:
        raise ValueError('random_reads.length starts at {}, below the filter\'s minimum read length {}; such reads never reach '
                         'a route'.format(random_spec.get('length', [18, 26])[0], reads.min_length))

    def random_rows(total):
        k = int(round(float(random_spec.get('per_million', 0)) * total / 1e6))
        low, high = random_spec.get('length', [18, 26])
        out = collections.Counter()
        for _ in range(k):
            s = ''.join(rng.choice(list('ACGT'), int(rng.integers(low, high + 1))))
            if s not in reads.forbidden:
                out[s] += 1
        return out

    for j, (label, f1, f2) in enumerate(scores):
        sample = 'M{:0{}d}'.format(j + 1, width)
        rows = []
        for r in chosen:
            # #567: with `usage`, by the sample's own shares around its group's (f1 > 0: the second group)
            for c, n in reads.split(r, table[(j, r)], usage.draw(r, f1 > 0) if usage else None).items():
                for read, k, hits in reads.with_errors(reads.reads[r][c], n):
                    # #550: part of a site miRNA's canonical reads edited, in place (same reads, qualities and UMIs)
                    parts = edit.split(r, read, k, f1) if edit and c == 'canonical' and not hits and r in edit.sites else \
                        [(read, k, c, '')]
                    for part, kk, cc, origin in parts:
                        rows.append((part, kk, hits))
                        truth.append((sample, cc, names[r], r, part, kk, len(hits), 'mirbase', origin))
        for s, k in random_rows(library[j]).items():
            rows.append((s, k, ()))
            truth.append((sample, 'random', '', '', s, k, 0, '', ''))
        more = []
        if decoy:
            decoy_rows = decoy.mixed(library[j], f2)   # per read of the library, not of the miRNA reads (#509)
            truth += [(sample, cls, '', '', read, k, len(hits), source, origin) for cls, source, origin, read, k, hits in decoy_rows]
            more = [([(read, k, hits) for _, _, _, read, k, hits in decoy_rows], decoy.reads)]
        if look:
            look_rows = look.mixed(library[j], f1, f2)
            truth += [(sample, cls, '', '', read, k, len(hits), source, origin) for cls, source, origin, read, k, hits in look_rows]
            more.append(([(read, k, hits) for _, _, _, read, k, hits in look_rows], look.reads))
        if edit and edit.extras:   # #550: the extra site miRNAs' reads, after the others, from their own stream
            extra_rows = []
            for r in edit.extras:
                for c, n in edit.extra_reads.split(r, edit.count(r, per_base[j])).items():
                    for read, k, hits in edit.extra_reads.with_errors(reads.reads[r][c], n):
                        parts = edit.split(r, read, k, f1) if c == 'canonical' and not hits else [(read, k, c, '')]
                        for part, kk, cc, origin in parts:
                            extra_rows.append((part, kk, hits))
                            truth.append((sample, cc, names[r], r, part, kk, len(hits), 'mirbase', origin))
            more.append((extra_rows, edit.extra_reads))
        n = write_fastq(fastq_path(sample), sample, rows, adapter, umi, reads, more)
        samples.append((sample, 'mixed', label, '', '', n, round(f1, 4), round(f2, 4)))

    probes = {} if spec.get('no_probes') else spec.get('probes') or {}  # no_probes: prepare --no-probes, the mixed samples alone
    probe_of = collections.defaultdict(list)
    edited_members = []
    if probes:
        # the probe samples draw from a stream of their own (#453), so they are the same whatever the mixed samples' design
        prng = np.random.default_rng(np.random.SeedSequence(int(spec.get('seed', 1)), spawn_key=(3,)))
        preads = reads.fork(prng)
        carrier = draw_carriers(universe, set(chosen) | absent, int(probes['carrier']['mirnas']), prng)
        carrier_reads = int(probes['carrier']['reads'])
        eligible = [r for r in chosen if not universe.near[r] and base[r] >= FLOOR]
        probe_reads, probe_n = int(probes['probe']['reads']), int(probes['probe']['mirnas'])
        plan = [('control', 1, [])]
        for c in PROBE_CLASSES:
            pool = [r for r in eligible if (c == 'errors' or c in reads.reads[r])]
            members = prng.permutation(np.array(pool, dtype=object)).tolist()[:probe_n]
            for r in members:
                probe_of[r].append(c)
            plan.append((c, int(probes.get('replicates', 1)), members))
        for c, replicates, members in plan:
            for rep in range(1, replicates + 1):
                sample = 'P_control' if c == 'control' else 'P_{}_{}'.format(c, rep)
                rows = []
                for r in carrier:
                    rows.append((universe.mirnas[r]['sequence'], carrier_reads, ()))
                    truth.append((sample, 'carrier', names[r], r, universe.mirnas[r]['sequence'], carrier_reads, 0, 'mirbase', ''))
                for r in members:
                    if c == 'errors':
                        out = collections.Counter()
                        for _ in range(probe_reads):
                            read, hits = preads.substitute(universe.mirnas[r]['sequence'], at_least_one=True)
                            out[(read, tuple(hits))] += 1
                        for (read, hits), k in out.items():
                            rows.append((read, k, hits))
                            truth.append((sample, 'canonical', names[r], r, read, k, len(hits), 'mirbase', ''))
                    else:
                        rows.append((reads.reads[r][c], probe_reads, ()))
                        truth.append((sample, c, names[r], r, reads.reads[r][c], probe_reads, 0, 'mirbase', ''))
                n = write_fastq(fastq_path(sample), sample, rows, adapter, umi, preads)
                samples.append((sample, 'control' if c == 'control' else 'probe', '', '' if c == 'control' else c,
                                rep if c != 'control' else '', n, '', ''))
        for r in carrier:
            probe_of[r].append('carrier')
        edited_members = ([r for r in eligible if r in edit.sites] + edit.extras)[:probe_n] if edit else []
        if decoy:
            replicates = int(probes.get('replicates', 1))
            carrier_rows = [(universe.mirnas[r]['sequence'], carrier_reads, ()) for r in carrier]

            def carrier_truth(sample):
                return [(sample, 'carrier', names[r], r, universe.mirnas[r]['sequence'], carrier_reads, 0, 'mirbase', '') for r in carrier]
            decoy_reads = int((spec['decoys'].get('probe') or {}).get('reads', 0))
            for unit in decoy.units:  # (a): one unit's reads and the carrier
                for rep in range(1, replicates + 1):
                    sample = 'P_decoy_{}_{}'.format(unit, rep)
                    rows = decoy.probe(unit, decoy_reads)
                    truth += carrier_truth(sample) + [(sample, cls, '', '', read, k, 0, source, origin) for cls, source, origin, read, k, _ in rows]
                    n = write_fastq(fastq_path(sample), sample, carrier_rows + [(read, k, ()) for _, _, _, read, k, _ in rows],
                                    adapter, umi, decoy.reads)
                    samples.append((sample, 'decoy', '', unit, rep, n, '', ''))
            for cls in sorted(decoy.embedded):  # (b): canonical reads of the miRBase matures inside this class's molecules
                pool = sorted(r for r in decoy.embedded[cls] if r not in carrier)
                members = decoy.rng.permutation(np.array(pool, dtype=object)).tolist()[:probe_n] if pool else []
                if not members:
                    continue
                for r in members:
                    probe_of[r].append('embedded_' + cls)
                for rep in range(1, replicates + 1):
                    sample = 'P_embedded_{}_{}'.format(cls, rep)
                    rows = [(universe.mirnas[r]['sequence'], probe_reads, ()) for r in members]
                    truth += carrier_truth(sample) + [(sample, 'canonical', names[r], r, universe.mirnas[r]['sequence'], probe_reads, 0, 'mirbase',
                                                       ','.join(decoy.embedded[cls][r][:3])) for r in members]
                    n = write_fastq(fastq_path(sample), sample, carrier_rows + rows, adapter, umi, decoy.reads)
                    samples.append((sample, 'probe', '', 'embedded_' + cls, rep, n, '', ''))
            for cls, (catalogue, weights) in sorted(decoy.draw_overlaps(set(carrier)).items()):
                # fragments of the host molecules overlapping an embedded mature (no read a miRNA could give)
                for rep in range(1, replicates + 1):
                    sample = 'P_overlap_{}_{}'.format(cls, rep)
                    drawn = [(catalogue[i], int(k)) for i, k in enumerate(decoy.rng.multinomial(decoy_reads, weights)) if k]
                    truth += carrier_truth(sample) + [(sample, cls, '', '', fragment, k, 0, source, origin)
                                                      for (fragment, origin, source), k in drawn]
                    n = write_fastq(fastq_path(sample), sample, carrier_rows + [(fragment, k, ()) for (fragment, _, _), k in drawn],
                                    adapter, umi, decoy.reads)
                    samples.append((sample, 'overlap', '', cls, rep, n, '', ''))
            look_reads = int((spec['lookalikes'].get('probe') or {}).get('reads', decoy_reads)) if look else 0
            for unit in look.units if look else ():   # #550: a look-alike unit's reads and the carrier
                for rep in range(1, replicates + 1):
                    sample = 'P_decoy_{}_{}'.format(unit, rep)
                    rows = look.probe(unit, look_reads, set(carrier))
                    truth += carrier_truth(sample) + [(sample, cls, '', '', read, k, 0, source, origin) for cls, source, origin, read, k, _ in rows]
                    n = write_fastq(fastq_path(sample), sample, carrier_rows + [(read, k, ()) for _, _, _, read, k, _ in rows],
                                    adapter, umi, look.probe_reads)
                    samples.append((sample, 'decoy', '', unit, rep, n, '', ''))

    if edited_members:   # #550: the edited reads of the site miRNAs, each site's read probe.reads times, and the carrier
        for r in edited_members:
            probe_of[r].append('edited')
        for rep in range(1, int(probes.get('replicates', 1)) + 1):
            sample = 'P_edited_{}'.format(rep)
            rows = [(universe.mirnas[r]['sequence'], carrier_reads, ()) for r in carrier]
            truth += [(sample, 'carrier', names[r], r, universe.mirnas[r]['sequence'], carrier_reads, 0, 'mirbase', '') for r in carrier]
            for r in edited_members:
                for p, read in edit.sites[r]:
                    rows.append((read, probe_reads, ()))
                    truth.append((sample, 'edited', names[r], r, read, probe_reads, 0, 'mirbase', 'A-to-I:{}'.format(p)))
            n = write_fastq(fastq_path(sample), sample, rows, adapter, umi, edit.probe_reads)
            samples.append((sample, 'probe', '', 'edited', rep, n, '', ''))
    if edit and tables is not None:
        tables['edited_sites.tsv'] = (('mature_id', 'mature_name', 'position', 'edited_read', 'state'),
                                      [(r, names[r], p, read, ('extra, ' if r in edit.extras else '') + ('probe' if r in edited_members else 'mixed'))
                                       for r in sorted(edit.sites) for p, read in edit.sites[r]] +
                                      [('', name, p, '', 'left out: ' + why) for name, p, why in edit.left_out])
    if usage and tables is not None:   # #567: the usage design of the drawn truth miRNAs
        tables[USAGE_FILE] = (USAGE_COLUMNS, usage.table(names, loadings, list(groups)))
    if edit:
        for r in edit.extras:
            probe_of[r].insert(0, 'extra')   # an extra truth miRNA (#550)
        base, phi = dict(base, **edit.base), dict(phi, **edit.phi)
    mirnas = []
    for r in sorted(set(chosen) | set(probe_of), key=lambda x: names[x]):
        m = universe.mirnas[r]
        fold, nuis = loadings.get(r, (0.0, 0.0))
        partner, role = roles.get(r, ('', ''))
        mirnas.append((r, names[r], ','.join(m['accessions']), m['sequence'], round(float(base.get(r, 0.0)), 4),
                       fold, int(fold != 0), round(nuis, 4), round(phi.get(r, 0.0), 6), m['cluster'], m['loci'],
                       ','.join(sorted(universe.near[r])), role, ','.join(probe_of.get(r, [])),
                       ';'.join('{}:{}'.format(cls, ','.join(mols[:3])) for cls, by in sorted((decoy.embedded if decoy else {}).items())
                                for rr, mols in by.items() if rr == r)))
    return truth, samples, mirnas


def write_table(path, columns, rows):
    Path(path).write_text('\t'.join(columns) + '\n' + ''.join('\t'.join(map(str, row)) + '\n' for row in rows))
