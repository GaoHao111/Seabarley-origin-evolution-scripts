#!/usr/bin/env python3

from pathlib import Path
from io import StringIO

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats
from Bio import Phylo

# Use the original gene trees before low-support branches are collapsed.
workdir = Path('TopologicalStructure')
tree_file = workdir / 'all_trees_ufboot.tre'
taxa = ['HnothoanatolicumXam', 'HnothoanatolicumXag',
        'Hmarinum', 'Hgussoneanum']

# 1. Extract terminal branch lengths from complete gene trees.
records = []
with tree_file.open() as handle:
    for i, line in enumerate(handle, start=1):
        if not line.strip():
            continue
        try:
            tree = Phylo.read(StringIO(line.strip()), 'newick')
        except ValueError as exc:
            print(f'Tree {i} could not be parsed: {exc}')
            continue
        tips = {tip.name: tip.branch_length for tip in tree.get_terminals()}
        if all(tips.get(taxon) is not None for taxon in taxa):
            records.append({'Gene_Tree': f'Tree_{i}',
                            **{taxon: tips[taxon] for taxon in taxa}})

df = pd.DataFrame(records, columns=['Gene_Tree', *taxa])
if df.empty:
    raise ValueError('No gene trees contain all four target terminal branch lengths.')
print(f'Complete gene trees: {len(df)}')
df.to_csv(workdir / 'branch_lengths_raw.csv', index=False)

# 2. Paired Wilcoxon signed-rank tests using the full dataset.
comparisons = [
    ('HnothoanatolicumXam', 'HnothoanatolicumXag'),
    ('HnothoanatolicumXam', 'Hmarinum'),
    ('HnothoanatolicumXag', 'Hgussoneanum'),
]
results = []
for a, b in comparisons:
    statistic, pvalue = stats.wilcoxon(df[a], df[b])
    results.append({'Taxon1': a, 'Taxon2': b, 'N': len(df),
                    'Statistic': statistic, 'P_value': pvalue})

results = pd.DataFrame(results)
results.to_csv(workdir / 'branch_length_wilcoxon.csv', index=False)
print(results.to_string(index=False))

summary = df[taxa].agg(['mean', 'median', 'std']).T
summary.columns = ['Mean', 'Median', 'Std']
summary.to_csv(workdir / 'branch_length_summary.csv', index_label='Taxon')
print(summary.round(6))

# 3. Restrict plotted observations to branch lengths <= 0.1.
# This cutoff is not applied to the statistical tests above.
plot_data = df.melt(id_vars='Gene_Tree', value_vars=taxa,
                    var_name='Taxon', value_name='Branch_Length')
plot_data = plot_data[plot_data['Branch_Length'] <= 0.1].copy()
if plot_data.empty:
    raise ValueError('No branch lengths remain after the plotting cutoff.')

# 4. Draw the original layered boxplots and jittered points.
sns.set_theme(style='whitegrid', font_scale=1.2)
sns.set_palette('colorblind')
plt.rcParams['font.sans-serif'] = ['Arial', 'Liberation Sans', 'DejaVu Sans']
plt.rcParams['pdf.fonttype'] = 42

palette = {
    'HnothoanatolicumXam': '#a14d61',
    'HnothoanatolicumXag': '#8cb1ca',
    'Hmarinum': '#f5c765',
    'Hgussoneanum': '#989898',
}
fig, ax = plt.subplots(figsize=(6, 8))

# Filled boxes.
sns.boxplot(x='Taxon', y='Branch_Length', data=plot_data,
            hue='Taxon', palette=palette, order=taxa,
            width=0.4, showfliers=False, legend=False,
            linewidth=0, ax=ax)

# Solid jittered points with black outlines.
sns.stripplot(x='Taxon', y='Branch_Length', data=plot_data,
              hue='Taxon', palette=palette, order=taxa,
              size=5, alpha=1.0, jitter=0.12,
              edgecolor='black', linewidth=0.8,
              legend=False, zorder=2, ax=ax)

# Black boxplot outlines above the points.
sns.boxplot(x='Taxon', y='Branch_Length', data=plot_data,
            hue='Taxon', order=taxa, width=0.4,
            showfliers=False, legend=False, fill=False,
            color='black', zorder=10,
            boxprops=dict(color='black', linewidth=1.5),
            whiskerprops=dict(color='black', linewidth=2.5),
            capprops=dict(color='black', linewidth=2.5),
            medianprops=dict(color='black', linewidth=3.2), ax=ax)

ax.set_ylabel('Terminal Branch Length (substitutions/site)',
              fontsize=14, fontweight='bold', labelpad=15)
ax.set_xlabel('')
ax.set_xticks(range(len(taxa)))
ax.set_xticklabels(['Xam\n(Sub)', 'Xag\n(Sub)', 'H. mar\n(Anc)', 'H. guss\n(Anc)'],
                   fontsize=11, fontweight='bold')
sns.despine(offset=10, trim=True)
ax.tick_params(width=2)
ax.set_ylim(-0.001, plot_data['Branch_Length'].max() * 1.15)

fig.tight_layout()
fig.savefig(workdir / 'branch_lengths_solid_style.png', dpi=600, bbox_inches='tight')
fig.savefig(workdir / 'branch_lengths_solid_style.pdf', bbox_inches='tight')
plt.close(fig)
