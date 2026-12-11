"""The synthetic transcriptome, its truth and simulated reads behind rnaseq/.tests/fixture (README.md there): 70
transcripts in 36 genes, four libraries of single-end reverse-stranded reads. Seeded; run_salmon.sh quantifies the
reads. Usage: make_fixture.py OUTDIR"""
import gzip, json, sys
from pathlib import Path
import numpy as np

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(605)
seq = lambda n: ''.join(rng.choice(list('ACGT'), n))
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]

genes = {}  # gene -> {tx: [exon seqs]}
e1, e2, e3 = seq(300), seq(2500), seq(200)
genes['SYNG0001'] = {'SYNT0001.1': [e1, e3], 'SYNT0002.1': [e1, e2, e3]}          # switch short/long
genes['SYNG0002'] = {'SYNT0003.1': [seq(800)], 'SYNT0004.1': [seq(1200)]}          # zero in all
genes['SYNG0003'] = {'SYNT0005.1': [seq(1500)]}                                   # zero in L4
genes['SYNG0004'] = {'SYNT0006.1': [seq(350)]}                                    # short, high TPM
genes['SYNG0005'] = {'SYNT0007.1': [seq(6000)]}                                   # long, high counts
a, b, c = seq(400), seq(700), seq(500)
genes['SYNG0006'] = {'SYNT0008.1': [a, b], 'SYNT0009.1': [a, c], 'SYNT0010.1': [b, c]}  # SYNT0010 never expressed
n = 11
for g in range(7, 37):
    k = int(rng.integers(1, 4)); shared = seq(int(rng.integers(200, 800)))
    genes['SYNG%04d' % g] = {'SYNT%04d.%d' % (n + i, int(rng.integers(1, 4))): [shared, seq(int(rng.integers(200, 3000)))]
                             for i in range(k)}
    n += k
tx = {t: ''.join(ex) for g in genes.values() for t, ex in g.items()}
t2g = {t: g for g, ts in genes.items() for t in ts}

libs = {'L1': ('S1', 40000), 'L2': ('S1', 80000), 'L3': ('S2', 60000), 'L4': ('S3', 50000)}  # L2 repeats L1's composition
truth = {}
for lib, (sample, depth) in libs.items():
    w = {t: float(rng.gamma(2.0, 10.0)) for t in tx}
    short_frac = 0.9 if sample == 'S1' else 0.1
    w['SYNT0001.1'], w['SYNT0002.1'] = 200 * short_frac, 200 * (1 - short_frac)
    w['SYNT0003.1'] = w['SYNT0004.1'] = 0.0
    w['SYNT0005.1'] = 0.0 if lib == 'L4' else 40.0
    w['SYNT0006.1'], w['SYNT0007.1'], w['SYNT0010.1'] = 300.0, 30.0, 0.0
    if sample == 'S1':  # same biological sample: L2 = L1's composition
        w = truth.get('L1', w) if lib == 'L2' else w
    truth[lib] = w
frag_mean, frag_sd, rlen = 200, 20, 75
for lib, (sample, depth) in libs.items():
    w = truth[lib]; names = list(tx)
    eff = np.array([max(len(tx[t]) - frag_mean + 1, 1) for t in names], float)
    p = np.array([w[t] for t in names]) * eff; p /= p.sum()
    picks = rng.choice(len(names), size=depth, p=p)
    with gzip.open(out / f'{lib}_R1.fastq.gz', 'wt') as fq:
        for i, j in enumerate(picks):
            s = tx[names[j]]; f = int(np.clip(rng.normal(frag_mean, frag_sd), rlen, len(s)))
            start = int(rng.integers(0, len(s) - f + 1)); frag = s[start:start + f]
            read = rc(frag)[:rlen]  # SR: the read is the reverse complement of the fragment's 3' end
            fq.write(f'@{lib}.{i}\n{read}\n+\n{"I" * len(read)}\n')
with open(out / 'transcripts.fa', 'w') as fa:
    for t, s in tx.items():
        fa.write(f'>{t}\n{s}\n')
with open(out / 'genes.gtf', 'w') as gtf:
    pos = 1
    for t, s in tx.items():
        attr = f'gene_id "{t2g[t]}"; transcript_id "{t}";'
        gtf.write(f'chrS\tsyn\texon\t{pos}\t{pos + len(s) - 1}\t.\t+\t.\t{attr}\n'); pos += len(s) + 100
with open(out / 'transcripts.tsv', 'w') as tt:  # gcfdb columns that matter, plus the NA/empty text cases of release 116
    tt.write('transcript_id\tgene_id\ttranscript_name\ttranscript_support_level\tlength\n')
    for t, s in tx.items():
        tt.write(f'{t}\t{t2g[t]}\t{t2g[t]}-{t[-6:]}\t{"NA" if t.endswith("1.1") else ""}\t{len(s)}\n')
with open(out / 'genes.tsv', 'w') as gt:  # gcfdb's gene columns (unversioned gene_id, gene_version, a name empty, GC as
    # Python writes it), listed in reverse order, as a GTF's order is not the object's
    gt.write('gene_id\tgene_version\tgene_name\tgene_biotype\tgc_content\tlength\n')
    for g, ts in reversed(genes.items()):
        exons = ''.join(tx[t] for t in ts)
        gc = 100 * sum(exons.count(c) for c in 'GC') / len(exons)
        gt.write(f'{g}\t{1 + int(g[-1]) % 3}\t{"" if g == "SYNG0002" else g.replace("SYNG", "GENE")}\t'
                 f'{"lncRNA" if g == "SYNG0005" else "protein_coding"}\t{gc!r}\t{max(len(tx[t]) for t in ts)}\n')
json.dump({'truth': truth, 'tx2gene': t2g, 'libs': libs}, open(out / 'truth.json', 'w'), indent=1)
print(len(tx), 'transcripts', len(genes), 'genes')
