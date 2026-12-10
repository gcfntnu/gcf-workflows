"""Build MultiQC scatter datasets with one point per sample and a legend per group."""
import pandas as pd
from matplotlib import cm, colors


def scatter_datasets(scores, groups, axes):
    group_colors = {}
    if groups is not None:
        levels = sorted(set(groups.dropna().astype(str)))
        palette = cm.tab20.colors if len(levels) > 10 else cm.tab10.colors
        group_colors = {level: colors.to_hex(palette[i % len(palette)]) for i, level in enumerate(levels)}

    labels = []
    datasets = []
    for start in range(0, min(scores.shape[1], 4) - 1, 2):
        labels.append({'name': f'PC{start + 1} vs PC{start + 2}', 'xlab': axes[start], 'ylab': axes[start + 1]})
        points = {}
        for sample, x_score, y_score in scores.iloc[:, start:start + 2].itertuples(name=None):
            point = {'name': str(sample), 'x': float(x_score), 'y': float(y_score)}
            if groups is not None and pd.notna(groups.at[sample]):
                group = str(groups.at[sample])
                point.update(group=group, color=group_colors[group])
            points[str(sample)] = point
        datasets.append(points)
    return labels, datasets
