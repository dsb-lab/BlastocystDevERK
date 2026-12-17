"""Decompose Figure 8 sampling differences on matched simulation trajectories."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from ovl_30_bins import overlap_30


ROOT = Path('/tmp/local_recovery_20261203')
METHODS = ('endpoint', 'late_final_mean', 'late_final_matched_mean',
           'figure_method')
descriptions = {
    'endpoint': 'Final ERK; final fate',
    'late_final_mean': 'Mean late ERK; final fate',
    'late_final_matched_mean': 'Mean late ERK while same fate; final fate cohort',
    'figure_method': 'Mean late ERK while current fate; all eligible cells',
}
all_summary = []

fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
for ax, slug, ratio in zip(axes, ('0p00', '0p35'), ('0', '0.35')):
    source = ROOT / ('fgfr2_decomposition_' + slug) / 'erk_values.csv'
    with source.open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    combined = np.asarray([float(row['ERK']) for row in rows])
    shared_edges = np.linspace(combined.min(), combined.max(), 31)
    points = []
    for method in METHODS:
        epi = [float(row['ERK']) for row in rows
               if row['method'] == method and row['fate'] == 'Epi']
        pre = [float(row['ERK']) for row in rows
               if row['method'] == method and row['fate'] == 'PrE']
        own = overlap_30(epi, pre)
        shared = overlap_30(epi, pre, shared_edges)
        by_embryo = defaultdict(lambda: {'Epi': [], 'PrE': []})
        for row in rows:
            if row['method'] == method:
                by_embryo[int(row['embryo'])][row['fate']].append(float(row['ERK']))
        rng = np.random.default_rng(20261203 + int(float(ratio) * 100)
                                    + METHODS.index(method))
        boot = []
        for _ in range(1000):
            sampled_epi = []
            sampled_pre = []
            for embryo in rng.integers(1, 21, size=20):
                sampled_epi.extend(by_embryo[embryo]['Epi'])
                sampled_pre.extend(by_embryo[embryo]['PrE'])
            if sampled_epi and sampled_pre:
                boot.append(overlap_30(sampled_epi, sampled_pre, shared_edges))
        low, high = np.percentile(boot, (2.5, 97.5))
        all_summary.append([ratio, method, descriptions[method], len(epi), len(pre),
                            own, shared, float(low), float(high),
                            float(shared_edges[0]), float(shared_edges[-1])])
        points.append(shared)
    x = np.arange(len(METHODS))
    ax.plot(x, points, marker='o', color='#4a4a4a')
    ax.set_xticks(x, ['Endpoint', 'Late mean\nfinal fate',
                      'Late mean\nmatched fate', 'Figure method'], rotation=15)
    ax.set_ylim(0, 1)
    ax.set_title(f'afr/l = {ratio}; 20 matched seeds')
    ax.set_ylabel('ERK overlap; same 30 bins across methods')
fig.savefig(ROOT / 'fgfr2_method_decomposition.png', dpi=200)
plt.close(fig)

with (ROOT / 'fgfr2_method_decomposition.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['afr_over_l', 'method', 'description', 'epi_values', 'pre_values',
                     'ovl_own_range', 'ovl_fixed_shared_range',
                     'shared_ci_low', 'shared_ci_high', 'shared_bin_min', 'shared_bin_max'])
    writer.writerows(all_summary)

for row in all_summary:
    print(row[:9])
