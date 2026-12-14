#!/usr/bin env python

import sys
from pathlib import Path
import argparse
import warnings
warnings.filterwarnings("ignore", message="numpy.dtype size changed")

import yaml
import pandas as pd
import numpy as np

import seaborn as sns
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'common' / 'scripts'))
from multiqc_pca import scatter_datasets


# prior count of log_cpm(), as edgeR's cpm(log = TRUE): scaled by each library's size over the mean library size
PRIOR_COUNT = 2


def log_cpm(counts, prior_count=PRIOR_COUNT):
    """log2 counts per million of genes × samples counts, library sizes from every gene (no normalization factors)"""
    lib_size = counts.sum(axis=0)
    prior = prior_count * lib_size / lib_size.mean()
    return np.log2((counts + prior) / (lib_size + 2 * prior) * 1e6)


def var_filter(E, f=0.5, axis=1):
    """Simple signal/variance filter 
    keep top 10% percentile of signal size and top 50% highest variance
    """
    lim = E.sum(axis).describe(percentiles=[.1])['10%']
    E = E.loc[E.sum(axis) > lim, :]
    o = E.var(axis=axis).argsort()[::-1]
    n = max(3, int(np.floor(E.shape[0] * f)))
    if axis == 1:
        E = E.iloc[o[:n], :]
    else:
        E = E.iloc[:, o[:n]]
    return E


def pca(E, max_comp=20):
    x = E.values
    max_comp = min(max_comp, min(x.shape))
    x = x - x.mean(0)
    u, s, vt = np.linalg.svd(x, 0)
    T = u * s
    variance = s**2
    total = variance.sum()
    var_expl = (variance/total).cumsum()
    max_comp = min(max_comp, sum(var_expl < 0.9))
    max_comp = max(max_comp, 2)
    P = vt.T
    T = pd.DataFrame(T[:, :max_comp], index=E.index, columns=["PC_{}".format(i + 1) for i in range(max_comp)])
    P = pd.DataFrame(P[:, :max_comp], index=E.columns, columns=["PC_{}".format(i + 1) for i in range(max_comp)])
    return T, P


def pairs_scores(T, S=None, n_comp=4):
    n_comp = min(T.shape[1], n_comp)
    T = T.iloc[:, :n_comp]
    df = pd.concat([T, S], axis="columns")
    sns.set(style="ticks")
    hue = "Sample_Group" if "Sample_Group" in df.columns else None
    ax = sns.pairplot(df, vars=T.columns, hue=hue)
    return ax

def multiqc_fig(T, S=None, n_comp=4):
    p = pairs_scores(T, S, n_comp=n_comp)
    plt.subplots_adjust(top=0.9)
    p.fig.suptitle("PCA on log2 counts per million of gene counts")
    p.savefig(args.output)
    
def multiqc_yaml(T, S=None, n_comp=2):
    groups = S.get('Sample_Group') if S is not None else None
    axes = ['PC1', 'PC2', 'PC3', 'PC4']
    section = {'id': 'pca', 'section_name': 'PCA', 'plot_type': 'scatter',
               'description': 'Principal Component Analysis of log2 counts per million (prior count {}) of the gene counts.'.format(PRIOR_COUNT)}
    pconfig = {'id': 'pca_scatter', 'title': 'PCA', 'xlab': axes[0], 'ylab': axes[1]}
    pconfig['data_labels'], datasets = scatter_datasets(T, groups, axes)
    section['pconfig'] = pconfig
    section['data'] = datasets
    with open(args.output, 'w') as fh:
        yaml.dump(section, fh, default_flow_style=False, sort_keys=False)

def argparser():
    parser = argparse.ArgumentParser(description="PCA figure for QC report, on log2 counts per million of a gene count table")
    parser.add_argument("exprs", help="gene counts, genes as rows and samples as columns")
    parser.add_argument(
        "--sample-info",
        help="Optional sample sheet. Will subset expr table if needed",
        dest="samples",
    )
    parser.add_argument(
        "--feature-info",
        help="Optional sample sheet. Will subset expr table if needed",
        dest="features",
    )
    parser.add_argument(
        "-o ",
        "--output",
        default="pca_mqc.png",
        help="Output filename. Will default to pca_mqc.png, Optional [*_mqc.yaml]",
    )
    parser.add_argument("--include-comp-test", action="store_true", dest="test_comp")

    args = parser.parse_args()
    return args


if __name__ == "__main__":
    args = argparser()

    E = pd.read_csv(args.exprs, sep="\t", index_col=0)
    E.columns = E.columns.astype(str)
    S = None
    if args.samples is not None:
        metadata = pd.read_csv(args.samples, sep="\t", dtype=str, keep_default_na=False)
        S = metadata.set_index(metadata.columns[0]).replace("", np.nan)
        if not E.columns.isin(S.index).all():
            raise ValueError("missing samples in sample info!")
        S = S.loc[E.columns, :]
    if args.features is not None:
        F = pd.read_csv(args.features, sep="\t", index_col=0)
        if not E.index.isin(F.index).all():
            warnings.warn("missing annotations in feature info!")
        F = F.loc[E.index, :]

    F = var_filter(log_cpm(E))
    T, P = pca(F.T)

    if args.output.endswith('_mqc.png'):
        multiqc_fig(T, S)
    elif args.output.endswith('_mqc.yaml'):
        multiqc_yaml(T, S)
    else:
        raise ValueError('Output file need to end with _mqc.png or _mqc.yaml')
