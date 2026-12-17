"""Plot recovered ppERK cell values under the original 2/3-cluster rules."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from sklearn.cluster import KMeans


OUTPUT = Path('/tmp/local_recovery_20261203')
with (OUTPUT / 'pp_erk_recovered_measurements.csv').open(newline='') as handle:
    rows = list(csv.DictReader(handle))

treated = [row for row in rows if row['condition'] == 'dox']
control = np.asarray([float(row['ppERK_mean']) for row in rows
                      if row['condition'] == 'negative_control'])
X = np.column_stack((np.log([float(row['nanog_mean']) for row in treated]),
                     np.log([float(row['gata6_mean']) for row in treated])))
erk = np.asarray([float(row['ppERK_mean']) for row in treated])
groups = []
for n_clusters in (2, 3):
    kmeans = KMeans(n_clusters=n_clusters, random_state=0, n_init=10)
    labels = kmeans.fit_predict(X)
    order = np.argsort(kmeans.cluster_centers_[:, 0])
    names = {order[0]: 'PrE', order[-1]: 'Epi'}
    if n_clusters == 3:
        names[order[1]] = 'Intermediate'
    groups.append([names[label] for label in labels])

with (OUTPUT / 'pp_erk_classified_measurements.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['source_ppERK_image', 'cell_index_within_dox', 'nanog_mean',
                     'gata6_mean', 'ppERK_mean', 'fate_2_clusters', 'fate_3_clusters_seed0'])
    for i, row in enumerate(treated):
        writer.writerow([row['source_ppERK_image'], row['cell_index_within_condition'],
                         row['nanog_mean'], row['gata6_mean'], row['ppERK_mean'],
                         groups[0][i], groups[1][i]])

edges = np.linspace(min(erk.min(), control.min()), max(erk.max(), control.max()), 31)
fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
colors = {'Epi': '#16803c', 'PrE': '#be148a', 'Intermediate': '#28a8b8'}
for ax, labels, n_clusters in zip(axes, groups, (2, 3)):
    for name in ('Epi', 'PrE') + (('Intermediate',) if n_clusters == 3 else ()):
        values = erk[np.asarray(labels) == name]
        ax.hist(values, bins=edges, density=True, histtype='step', linewidth=2,
                color=colors[name], label=f'{name} (n={len(values)})')
    ax.set_title(f'{n_clusters} clusters on log(NANOG), log(GATA6)')
    ax.set_xlabel('Mean nuclear ppERK fluorescence (original units)')
    ax.legend(frameon=False, fontsize=8)
axes[0].set_ylabel('Probability density')
fig.savefig(OUTPUT / 'pp_erk_two_vs_three_clusters.png', dpi=200)
plt.close(fig)
