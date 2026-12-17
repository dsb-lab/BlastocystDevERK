"""Read-only independent ERK-KTR overlap verification from Lineage_2hr.csv."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from ovl_30_bins import overlap_30 as overlap


SOURCE = Path('/home/pablo/Desktop/jobs/PhD/projects/BlastocystDev/data_analysis/data/Lineage_2hr.csv')
OUTPUT = Path('/tmp/local_recovery_20261203')
OUTPUT.mkdir(exist_ok=True)


assert overlap([1, 2, 3], [1, 2, 3], np.linspace(0, 4, 31)) == 1.0
assert overlap([0, 0], [10, 10], np.linspace(0, 10, 31)) == 0.0

with SOURCE.open(newline='') as handle:
    rows = list(csv.DictReader(handle))

tracks = defaultdict(list)
embryo_counts = {}
for row in rows:
    key = row['Embryo.Id'], row['MtUniqueID']
    tracks[key].append(row)
    embryo_counts[row['Embryo.Id']] = int(float(row['Cell_number']))

selected = []
for key, track in tracks.items():
    track.sort(key=lambda row: int(float(row['TimeM'])))
    last = track[-1]
    n_cells = embryo_counts[key[0]]
    if not 32 <= n_cells <= 128:
        continue
    if last['TE.ICM'] != 'ICM' or last['Identity'] not in ('EPI', 'PrE', 'DP'):
        continue
    stage = 'early' if n_cells < 64 else 'mid'
    fate = last['Identity']
    valid = []
    for row in track:
        try:
            value = float(row['Value'])
        except ValueError:
            continue
        if np.isfinite(value) and value > 0:
            valid.append((int(float(row['TimeM'])), value))
    if valid:
        selected.append((key[0], key[1], stage, fate, valid))

all_measurements = [value for _, _, _, _, track in selected for _, value in track]
edges = np.linspace(min(all_measurements), max(all_measurements), 31)
assert len(selected) == 322
assert len(all_measurements) == 7339
assert sum(32 <= n < 64 for n in embryo_counts.values()) == 14
assert sum(64 <= n <= 128 for n in embryo_counts.values()) == 10

results = []
distribution = {}
for method in ('raw', 'mean'):
    for n in (1, 3, 5, 10):
        for stage in ('early', 'mid', 'pooled'):
            epi = []
            pre = []
            epi_cells = set()
            pre_cells = set()
            for embryo, cell, cell_stage, fate, track in selected:
                if stage != 'pooled' and stage != cell_stage:
                    continue
                if fate not in ('EPI', 'PrE'):
                    continue
                required = list(range(115 - 5 * (n - 1), 116, 5))
                values = [value for minute, value in track if minute in required]
                times = sorted(minute for minute, _ in track if minute in required)
                if len(values) != n or times != required:
                    continue
                observed = values if method == 'raw' else [float(np.mean(values))]
                if fate == 'EPI':
                    epi.extend(observed)
                    epi_cells.add((embryo, cell))
                else:
                    pre.extend(observed)
                    pre_cells.add((embryo, cell))
            coefficient = overlap(epi, pre, edges)
            results.append((method, n, stage, len(epi_cells), len(pre_cells),
                            len(epi), len(pre), coefficient, edges[0], edges[-1]))
            distribution[method, n, stage, 'EPI'] = epi
            distribution[method, n, stage, 'PrE'] = pre

with (OUTPUT / 'ktr_independent_verification.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['method', 'window_n', 'stage', 'epi_cells', 'pre_cells',
                     'epi_observations', 'pre_observations', 'ovl', 'bin_min', 'bin_max'])
    writer.writerows(results)

source_results = {}
stored_path = SOURCE.parents[1] / 'results/erk_ktr_distributions/last_n_overlap.csv'
with stored_path.open(newline='') as handle:
    for row in csv.DictReader(handle):
        if row['population_a'] == 'EPI' and row['population_b'] == 'PrE':
            source_results[row['method'], int(row['window_n']), row['stage']] = float(row['ovl'])
for method, n, stage, _, _, _, _, coefficient, _, _ in results:
    assert abs(coefficient - source_results[method, n, stage]) < 1e-12

fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True, layout='constrained')
for ax, stage in zip(axes, ('early', 'mid', 'pooled')):
    for method, color, label in (('raw', '#2878B5', 'Five individual values'),
                                 ('mean', '#36865D', 'One mean per cell')):
        for fate, fate_color in (('EPI', '#16803c'), ('PrE', '#be148a')):
            values = distribution[method, 5, stage, fate]
            density, _ = np.histogram(values, bins=edges, density=True)
            centers = (edges[:-1] + edges[1:]) / 2
            style = '-' if method == 'raw' else '--'
            ax.plot(centers, density, linestyle=style, color=fate_color,
                    label=f'{fate}: {label}')
    ax.set_title(stage.title())
    ax.set_xlabel('ERK-KTR C:N ratio')
    ax.legend(fontsize=7, frameon=False)
axes[0].set_ylabel('Probability density')
fig.savefig(OUTPUT / 'ktr_last5_raw_vs_mean.png', dpi=200)
plt.close(fig)

print('Input rows', len(rows), 'embryos', len(embryo_counts),
      'selected tracks', len(selected), 'selected values', len(all_measurements))
for row in results:
    if row[0] == 'raw' and row[1] == 5:
        print(row)
