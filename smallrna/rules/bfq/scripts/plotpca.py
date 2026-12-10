#!/usr/bin env python

import sys
from pathlib import Path
import argparse
import warnings
warnings.filterwarnings('ignore', message='numpy.dtype size changed')

import pandas as pd
import numpy as np
import scanpy as sc
sc.settings.verbosity = 3
sc.settings.set_figure_params(dpi=80, facecolor='white')
sc.settings.autoshow = False
sc.settings.figdir = '.'
sc.plot_suffix = ''


import yaml
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.ioff()
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'common' / 'scripts'))
from multiqc_pca import scatter_datasets


def argparser():
    parser = argparse.ArgumentParser(description='Dimred plot from anndata')
    parser.add_argument('-i', '--input',
                        help='Input filename. Anndata file (.h5ad)')
    parser.add_argument('-o', '--output', default='umap_mqc.png',
                        help='Output filename. Will default to umap_mqc.png, Optional')
    parser.add_argument('--recipe', default='smallrna', choices = ['smallrna', 'rna', 'deicode', 'vsd'],
                        help='Preprocess recipe. smallrna: log2(CPM + 1) of the miRNAs detected in at least min(3, samples) samples.')
    parser.add_argument('--method', default='auto', choices = ['auto', 'umap', 'pca'],
                        help='Dimension reduction method.')    
    args = parser.parse_args()
    return args


def multiqc_png(adata, args):
    if use_umap:
        if args.output.endswith('.png'):
            sc.pl.umap(adata, color=color, save=args.output)
        else:
            tab_pc = pd.DataFrame(adata.obsm['X_umap'], index=adata.obs_names, columns=['UMAP1', 'UMAP2'])  
            tab_pc.index.name = 'Sample_ID'
            tab_pc.to_csv(args.output, sep='\t')
    else:
        if args.output.endswith('.png'):
            sc.pl.pca(adata, color=color, save=args.output)
        else:
            tab_pc = pd.DataFrame(adata.obsm['X_pca'], index=adata.obs_names, columns=['PC1', 'PC2'])  
            tab_pc.index.name = 'Sample_ID'
            tab_pc.to_csv(args.output, sep='\t')
    

def multiqc_section(args, min_samples=None):
    section =  {}
    section['parent_id'] = 'exploratory'
    section['parent_name'] = 'Exploratory analysis'
    section['parent_description'] = 'Exploratory analysis of feature table. A feature table is a count matrix with feature counts for each sample.'
    
    if args.method == 'pca':
        section['id'] = 'pca'
        section['section_name'] = 'PCA'
        section['description'] = 'Principal Component Analysis of tabulated counts.'
        if args.recipe == 'smallrna':
            section['description'] = ('Principal Component Analysis of log2(CPM + 1) of the miRNAs detected in at least {} '
                                      'samples (CPM: counts per million miRNA reads); the axes give the share of variance '
                                      'explained.'.format(min_samples))
    elif args.method == 'umap':
        section['id'] = 'umap'
        section['section_name'] = 'UMAP'
        section['description'] = 'Uniform Manifold Approximation of tabulated counts.'  
    section['plot_type'] = 'scatter'
    return section

def multiqc_note(args, reason):
    """A text section in place of the plot when no two-component PCA can be made."""
    section = multiqc_section(args)
    section['description'] = 'Principal Component Analysis of tabulated counts.'
    section['plot_type'] = 'html'
    section['data'] = '<p>PCA not shown: {}.</p>'.format(reason)
    return section

def multiqc_pconfig(args):
    pconfig = {}
    pconfig['id'] = 'pca_scatter'
    pconfig['title'] = 'PCA'
    pconfig['xlab'] = 'PC1'
    pconfig['ylab'] = 'PC2'
    return pconfig

def multiqc_yaml(adata, args):
    if 'X_umap' in adata.obsm:
        x = adata.obsm['X_umap'].copy()
        axes = ['PC1', 'PC2', 'PC3', 'PC4']
    else:
        x = adata.obsm['X_pca'].copy()
        ratio = adata.uns['pca']['variance_ratio']
        axes = ['PC{} ({:.1f}%)'.format(i + 1, 100 * r) for i, r in enumerate(ratio[:4])]
    scores = pd.DataFrame(x, index=adata.obs_names)
    groups = adata.obs.get('Sample_Group')
    section = multiqc_section(args, adata.uns.get('min_samples'))
    pconfig = multiqc_pconfig(args)
    pconfig.update(xlab=axes[0], ylab=axes[1], xsuffix='', ysuffix='')
    pconfig['data_labels'], datasets = scatter_datasets(scores, groups, axes)
    section['pconfig'] = pconfig
    section['data'] = datasets
    return section

def rpca(adata):
    from deicode.matrix_completion import MatrixCompletion
    from deicode.preprocessing import rclr
    min_samples = max(3, np.floor(n_samples * 0.1))
    sc.pp.filter_genes(adata, min_cells=min_samples) 
    X = rclr(adata.raw.X)
    opt = MatrixCompletion(n_components=n_comps, max_iterations=10).fit(X)
    n_components = opt.s.shape[0]
    X = opt.sample_weights @ opt.s @ opt.feature_weights.T
    X = X - X.mean(axis=0)
    X = X - X.mean(axis=1).reshape(-1, 1)
    adata.obsm['X_deicode'] = sc.tl.pca(X, svd_solver='arpack', n_comps=n_comps)
    return adata

if __name__ == "__main__":
    args = argparser()
    
    from read_mirna import read_mirna
    adata = read_mirna(args.input)

    #adata.obs['Sample_Group'] = adata.obs['Tissue'].copy()
    
    n_samples, n_genes = adata.shape
    if args.method == 'auto':
        if n_samples >= 20:
            args.method = 'umap'
        else:
            args.method = 'pca'

    color = ['Sample_Group'] if 'Sample_Group' in adata.obs.columns else None
    adata.raw = adata
    n_comps = min(20, min(adata.shape)-1)
    
    if args.recipe == 'smallrna':
        # log2(CPM + 1); CPM over all miRNA reads, then the miRNAs detected in at least min(3, samples) samples
        min_samples = min(3, n_samples)
        sc.pp.normalize_total(adata, target_sum=1e6)
        sc.pp.log1p(adata, base=2)
        sc.pp.filter_genes(adata, min_cells=min_samples)
        adata.uns['min_samples'] = min_samples

    elif args.recipe == 'deicode':
        min_samples = max(3, np.floor(n_samples * 0.1))
        sc.pp.filter_genes(adata, min_cells=min_samples) 
        adata = rpca(adata)
        
    elif args.recipe == 'rna':
        min_samples = max(3, np.floor(n_samples * 0.1))
        sc.pp.filter_genes(adata, min_cells=min_samples)
        sc.pp.normalize_total(adata, target_sum=1e6)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, min_mean=0.8, max_mean=20, min_disp=0.2)
        adata = adata[:, adata.var.highly_variable]

    elif args.recipe == 'vsd':
        pass

    # Components from the matrix after filtering; two are needed for the plot.
    n_comps = min(20, min(adata.shape) - 1)
    if n_comps < 2:
        if n_samples < 3:
            reason = 'the project has fewer than three samples'
        elif args.recipe == 'smallrna':
            reason = 'fewer than three miRNAs are detected in at least three samples'
        else:
            reason = 'fewer than three features are left after filtering'
        if not args.output.endswith('_mqc.yaml'):
            raise ValueError('No PCA: {}'.format(reason))
        with open(args.output, 'w') as fh:
            yaml.dump(multiqc_note(args, reason), fh, default_flow_style=False, sort_keys=False)
        sys.exit(0)

    sc.tl.pca(adata, svd_solver='arpack', n_comps=n_comps)

    if args.method == 'umap':
        sc.pp.neighbors(adata, n_neighbors=min(7, np.ceil(n_samples/3.0)), n_pcs=min(15, n_comps))
        sc.tl.leiden(adata, resolution=0.5)
        sc.tl.paga(adata)
        sc.pl.paga(adata, plot=False)
        sc.tl.umap(adata, init_pos='paga')

    if args.method == 'umap':
        if args.output.endswith('_mqc.png'):
            fig = sc.pl.umap(adata, color=color, show=False, return_fig=True)
            fig.savefig(args.output, dpi=300, transparent=True)
        elif args.output.endswith('_mqc.yaml'):
            section = multiqc_yaml(adata, args)
            with open(args.output, 'w') as fh:
                yaml.dump(section, fh, default_flow_style=False, sort_keys=False)
        else:
            tab_pc = pd.DataFrame(adata.obsm['X_umap'], index=adata.obs_names, columns=['UMAP1', 'UMAP2'])  
            tab_pc.index.name = 'Sample_ID'
            tab_pc.to_csv(args.output, sep='\t')
    else:
        if args.output.endswith('_mqc.png'):
            fig = sc.pl.pca(adata, color=color, return_fig=True, show=False)
            fig.savefig(args.output, dpi=300, transparent=True)
        elif args.output.endswith('_mqc.yaml'):
            section = multiqc_yaml(adata, args)
            with open(args.output, 'w') as fh:
                yaml.dump(section, fh, default_flow_style=False, sort_keys=False)
        else:
            tab_pc = pd.DataFrame(adata.obsm['X_pca'], index=adata.obs_names, columns=['PC1', 'PC2'])  
            tab_pc.index.name = 'Sample_ID'
            tab_pc.to_csv(args.output, sep='\t')

