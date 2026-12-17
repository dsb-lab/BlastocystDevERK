"""Verify historical model overlap coefficients from recovered cell exports."""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from ovl_30_bins import overlap_30 as overlap


ROOT = Path('/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK')
OUTPUT = Path('/tmp/local_recovery_20261203')
OUTPUT.mkdir(exist_ok=True)


def rows(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


assert overlap([1, 2, 3], [1, 2, 3], np.linspace(0, 4, 31)) == 1
assert overlap([0, 0], [10, 10], np.linspace(0, 10, 31)) == 0

sources = [
    ('Bessonnard 2014 original', ROOT / 'models/results/bessonnard_2014_original/erk_values.csv',
     'fate', 'ERK', 'Epi', 'PrE', 'embryo', 'endpoint'),
    ('Tosenberger 2017 original', ROOT / 'models/results/tosenberger_2017_original/embryos_100/cells.csv',
     'fate', 'ERK', 'Epi', 'PrE', 'embryo', 'endpoint'),
    ('FGFR2 stored figure export', ROOT / 'models/results/ERK3_FGFR2/erk_values.csv',
     'fate', 'ERK', 'Epi', 'PrE', 'embryo', 'per-cell average while instantaneous fate matches'),
    ('Ramirez Sierra ITWT active molecules',
     ROOT / 'Article_Modeling_Mouse_ICM/ERK_Analysis/results/published_initialization/main/analysis_20261027_101802/endpoint_cells.csv',
     'fate_current', 'erk_active', 'Epi', 'PrE', 'simulation_id', '48 h endpoint'),
    ('Ramirez Sierra ITWT active fraction',
     ROOT / 'Article_Modeling_Mouse_ICM/ERK_Analysis/results/published_initialization/main/analysis_20261027_101802/endpoint_cells.csv',
     'fate_current', 'erk_active_fraction', 'Epi', 'PrE', 'simulation_id', '48 h endpoint'),
]

out = []
for name, path, fate_column, value_column, epi_label, pre_label, unit_column, sampling in sources:
    data = rows(path)
    epi = np.asarray([float(row[value_column]) for row in data
                      if row[fate_column] == epi_label], dtype=float)
    pre = np.asarray([float(row[value_column]) for row in data
                      if row[fate_column] == pre_label], dtype=float)
    assert len(epi) and len(pre)
    pooled_edges = np.linspace(min(epi.min(), pre.min()), max(epi.max(), pre.max()), 31)
    pooled_ovl = overlap(epi, pre, pooled_edges)
    by_unit = defaultdict(lambda: {'Epi': [], 'PrE': []})
    for row in data:
        if row[fate_column] in (epi_label, pre_label):
            by_unit[row[unit_column]]['Epi' if row[fate_column] == epi_label else 'PrE'].append(
                float(row[value_column]))
    rng = np.random.default_rng(20261203)
    keys = list(by_unit)
    draws = []
    for _ in range(1000):
        sampled_epi = []
        sampled_pre = []
        for index in rng.integers(0, len(keys), size=len(keys)):
            unit = by_unit[keys[index]]
            sampled_epi.extend(unit['Epi'])
            sampled_pre.extend(unit['PrE'])
        if sampled_epi and sampled_pre:
            draws.append(overlap(sampled_epi, sampled_pre, pooled_edges))
    ci_low, ci_high = np.percentile(draws, (2.5, 97.5))
    out.append([name, str(path), sampling, len(keys), len(epi), len(pre),
                float(epi.mean()), float(pre.mean()), float(epi.std()), float(pre.std()),
                float(epi.min()), float(epi.max()), float(pre.min()), float(pre.max()),
                pooled_ovl, float(ci_low), float(ci_high), 'independently recalculated from local cells'])

with (OUTPUT / 'model_export_verification.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['analysis', 'source_file', 'sampling', 'independent_units',
                     'epi_cells', 'pre_cells', 'epi_mean', 'pre_mean',
                     'epi_sd_pooled', 'pre_sd_pooled', 'epi_min', 'epi_max',
                     'pre_min', 'pre_max', 'ovl_30_pooled_bins',
                     'unit_bootstrap_ci_low', 'unit_bootstrap_ci_high', 'verification_status'])
    writer.writerows(out)

for result in out:
    print(result[0], 'cells', result[4:6], 'OVL', result[14],
          'CI', result[15:17])
