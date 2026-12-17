"""Consolidate independently checked point estimates with clear provenance."""

import csv
from pathlib import Path


ROOT = Path('/tmp/local_recovery_20261203')


def load(name):
    with (ROOT / name).open(newline='') as handle:
        return list(csv.DictReader(handle))


columns = ['analysis', 'comparison', 'observable', 'sampling_method', 'stage',
           'parameter_afr_over_l', 'independent_units', 'observations_a',
           'observations_b', 'ovl', 'ci95_low', 'ci95_high',
           'ci_resampling_unit', 'verification_status', 'source']
results = []

pp = load('pp_erk_reproduction.csv')
for row in pp:
    if row['kmeans_seed'] != '0':
        continue
    for pair, field, a, b in (
            ('Epi vs PrE', 'epi_pre_ovl', 'epi_cells', 'pre_cells'),
            ('Epi vs control', 'epi_control_ovl', 'epi_cells', 'control_cells'),
            ('PrE vs control', 'pre_control_ovl', 'pre_cells', 'control_cells')):
        results.append(['in vitro ppERK', pair, 'mean nuclear fluorescence',
                        row['clusters'] + '-cluster log(NANOG)/log(GATA6); KMeans seed 0', 'in vitro',
                        '', 'not established', row[a], row[b], row[field], '', '', '',
                        'independent rerun from original TIFFs; no biological CI',
                        'pp_erk_recovered_measurements.csv'])

ktr = load('ktr_independent_verification.csv')
original_ktr = {}
path = Path('/home/pablo/Desktop/jobs/PhD/projects/BlastocystDev/data_analysis/results/erk_ktr_distributions/last_n_overlap.csv')
with path.open(newline='') as handle:
    for row in csv.DictReader(handle):
        if row['population_a'] == 'EPI' and row['population_b'] == 'PrE':
            original_ktr[row['method'], row['window_n'], row['stage']] = row
for row in ktr:
    key = row['method'], row['window_n'], row['stage']
    old = original_ktr[key]
    results.append(['in vivo ERK-KTR', 'EPI vs PrE', 'cytoplasmic:nuclear ratio',
                    row['method'] + ' last ' + row['window_n'], row['stage'],
                    '', '14 early/10 mid stage-assigned embryos',
                    row['epi_observations'], row['pre_observations'], row['ovl'],
                    old['ci_lower'], old['ci_upper'], 'embryo',
                    'point independently recomputed from original supplied CSV; CI recovered from original analysis',
                    'BlastocystDev/data_analysis/data/Lineage_2hr.csv'])

models = load('model_export_verification.csv')
for row in models:
    results.append([row['analysis'], 'Epi vs PrE', 'ERK as named in source',
                    row['sampling'], 'model endpoint or figure method', '',
                    row['independent_units'], row['epi_cells'], row['pre_cells'],
                    row['ovl_30_pooled_bins'], row['unit_bootstrap_ci_low'],
                    row['unit_bootstrap_ci_high'], 'simulation',
                    row['verification_status'], row['source_file']])

sweep = load('fgfr2_matched_seed_summary.csv')
ratio_slugs = {'0': '0p00', '0.25': '0p25', '0.30': '0p30',
               '0.35': '0p35', '0.40': '0p40'}
for row in sweep:
    results.append(['FGFR2 matched-seed sweep', 'Epi vs PrE', 'ERK model units',
                    row['method'], 'model', row['afr_over_l'],
                    row['simulations'], row['epi_values'], row['pre_values'],
                    row['ovl'], row['ovl_ci_low'], row['ovl_ci_high'], 'simulation',
                    'new simulation; original equations with intended parameter variation',
                    'fgfr2_' + ratio_slugs[row['afr_over_l']] + '/erk_values.csv'])

other = load('other_model_matched_seed_summary.csv')
for row in other:
    results.append([row['analysis'] + ' matched-seed rerun', 'Epi vs PrE',
                    'ERK model units', row['method'], 'model', '',
                    row['simulations'], row['epi_values'], row['pre_values'],
                    row['ovl'], row['ovl_ci_low'], row['ovl_ci_high'], 'simulation',
                    'new simulation with original model equations and fixed seeds',
                    row['folder'] + '/erk_values.csv'])

with (ROOT / 'verified_results_full.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(columns)
    writer.writerows(results)

print('Consolidated verified rows:', len(results))
