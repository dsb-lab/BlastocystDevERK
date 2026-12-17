"""Summarize matched-seed FGFR2 audit simulations without changing source runs."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from ovl_30_bins import overlap_30 as overlap


ROOT = Path('/tmp/local_recovery_20261203')
RATIOS = [('0', '0p00'), ('0.25', '0p25'), ('0.30', '0p30'),
          ('0.35', '0p35'), ('0.40', '0p40')]


def read_csv(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


summary = []
fig, axes = plt.subplots(2, 5, figsize=(18, 7), layout='constrained')
for col, (ratio, slug) in enumerate(RATIOS):
    directory = ROOT / ('fgfr2_' + slug)
    fates = read_csv(directory / 'fates.csv')
    values = read_csv(directory / 'erk_values.csv')
    assert len(fates) == 20
    assert [int(row['seed']) for row in fates] == list(range(2017, 2037))
    assert all(int(row['total']) == 50 for row in fates)
    epi_fraction = np.asarray([int(row['Epi']) / 50 for row in fates])
    pre_fraction = np.asarray([int(row['PrE']) / 50 for row in fates])
    dp_fraction = np.asarray([int(row['DP']) / 50 for row in fates])
    for row_index, method in enumerate(('figure_method', 'endpoint')):
        population = {}
        by_embryo = defaultdict(lambda: {'Epi': [], 'PrE': []})
        for fate in ('Epi', 'PrE'):
            population[fate] = np.asarray([
                float(row['ERK']) for row in values
                if row['method'] == method and row['fate'] == fate])
        for row in values:
            if row['method'] == method:
                by_embryo[int(row['embryo'])][row['fate']].append(float(row['ERK']))
        epi = population['Epi']
        pre = population['PrE']
        edges = np.linspace(min(epi.min(), pre.min()), max(epi.max(), pre.max()), 31)
        point = overlap(epi, pre, edges)
        rng = np.random.default_rng(20261203 + col * 2 + row_index)
        draws = []
        diff_draws = []
        for _ in range(1000):
            sampled_epi = []
            sampled_pre = []
            for embryo in rng.integers(1, 21, size=20):
                sampled_epi.extend(by_embryo[embryo]['Epi'])
                sampled_pre.extend(by_embryo[embryo]['PrE'])
            if sampled_epi and sampled_pre:
                draws.append(overlap(sampled_epi, sampled_pre, edges))
                diff_draws.append(np.mean(sampled_pre) - np.mean(sampled_epi))
        lo, hi = np.percentile(draws, (2.5, 97.5))
        diff_lo, diff_hi = np.percentile(diff_draws, (2.5, 97.5))
        summary.append([ratio, method, 20, len(epi), len(pre),
                        float(epi_fraction.mean()), float(pre_fraction.mean()),
                        float(dp_fraction.mean()),
                        float(epi_fraction.std(ddof=1)), float(pre_fraction.std(ddof=1)),
                        float(dp_fraction.std(ddof=1)),
                        float(epi.mean()), float(epi.std(ddof=0)),
                        float(pre.mean()), float(pre.std(ddof=0)),
                        float(pre.mean()-epi.mean()), float(diff_lo), float(diff_hi),
                        point, float(lo), float(hi), 30, float(edges[0]), float(edges[-1])])
        ax = axes[row_index, col]
        for fate, color in (('Epi', '#16803c'), ('PrE', '#be148a')):
            ax.hist(population[fate], bins=edges, density=True, histtype='step',
                    linewidth=1.8, color=color, label=f'{fate} (n={len(population[fate])})')
        ax.set_title(f'afr/l = {ratio}; OVL = {point:.3f}')
        ax.set_xlabel('ERK (model units)')
        ax.legend(frameon=False, fontsize=8)
axes[0, 0].set_ylabel('Figure method\nProbability density')
axes[1, 0].set_ylabel('Endpoint\nProbability density')
fig.savefig(ROOT / 'fgfr2_sampling_comparison.png', dpi=200)
plt.close(fig)

with (ROOT / 'fgfr2_matched_seed_summary.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['afr_over_l', 'method', 'simulations', 'epi_values', 'pre_values',
                     'epi_fraction', 'pre_fraction', 'dp_fraction',
                     'epi_fraction_sd_sim', 'pre_fraction_sd_sim', 'dp_fraction_sd_sim',
                     'epi_erk_mean', 'epi_erk_sd_pooled', 'pre_erk_mean',
                     'pre_erk_sd_pooled', 'pre_minus_epi_mean',
                     'difference_ci_low', 'difference_ci_high',
                     'ovl', 'ovl_ci_low', 'ovl_ci_high', 'bins', 'bin_min', 'bin_max'])
    writer.writerows(summary)

for row in summary:
    print(row[0], row[1], 'fates', row[5:8], 'OVL', row[18], 'CI', row[19:21])
