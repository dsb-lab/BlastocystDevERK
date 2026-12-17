"""Summarize new matched-seed Saiz and additive audit runs."""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from ovl_30_bins import overlap_30


ROOT = Path('/tmp/local_recovery_20261203')
summary = []
for model, folder in [('Saiz explicit ERK', 'saiz_explicit_erk'),
                      ('Additive NANOG repression', 'additive_erk')]:
    with (ROOT / folder / 'fates.csv').open(newline='') as handle:
        fates = list(csv.DictReader(handle))
    with (ROOT / folder / 'erk_values.csv').open(newline='') as handle:
        values = list(csv.DictReader(handle))
    assert len(fates) == 20
    assert [int(row['seed']) for row in fates] == list(range(2017, 2037))
    for method in ('figure_method', 'endpoint'):
        per_embryo = defaultdict(lambda: {'Epi': [], 'PrE': []})
        for row in values:
            if row['method'] == method:
                per_embryo[int(row['embryo'])][row['fate']].append(float(row['ERK']))
        epi = np.asarray([value for embryo in per_embryo.values()
                          for value in embryo['Epi']])
        pre = np.asarray([value for embryo in per_embryo.values()
                          for value in embryo['PrE']])
        edges = np.linspace(min(epi.min(), pre.min()),
                            max(epi.max(), pre.max()), 31)
        point = overlap_30(epi, pre, edges)
        rng = np.random.default_rng(20261203 + len(summary))
        draws = []
        for _ in range(1000):
            sampled_epi = []
            sampled_pre = []
            for embryo in rng.integers(1, 21, size=20):
                sampled_epi.extend(per_embryo[embryo]['Epi'])
                sampled_pre.extend(per_embryo[embryo]['PrE'])
            draws.append(overlap_30(sampled_epi, sampled_pre, edges))
        low, high = np.percentile(draws, (2.5, 97.5))
        summary.append([model, folder, method, 20, len(epi), len(pre),
                        float(epi.mean()), float(pre.mean()), point,
                        float(low), float(high), float(edges[0]), float(edges[-1])])

with (ROOT / 'other_model_matched_seed_summary.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['analysis', 'folder', 'method', 'simulations', 'epi_values',
                     'pre_values', 'epi_erk_mean', 'pre_erk_mean', 'ovl',
                     'ovl_ci_low', 'ovl_ci_high', 'bin_min', 'bin_max'])
    writer.writerows(summary)
for row in summary:
    print(row)
