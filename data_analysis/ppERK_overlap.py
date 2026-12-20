"""Overlap of the existing per-cell mean nuclear ppERK fluorescence values.

From a notebook session after the original quantification, with this file on
Python's import path:
    from ppERK_overlap import analyse_ppERK
    analyse_ppERK(perk_epi, perk_pre, perk_neg, 'NEW_OUTPUT_DIRECTORY')

From archived December recovery exports (no segmentation or clustering):
    python ppERK_overlap.py --classified pp_erk_classified_measurements.csv \
        --measurements pp_erk_recovered_measurements.csv --output-dir NEW_DIR

The classified CSV supplies Epi and PrE from fate_2_clusters. The measurement
CSV supplies the negative_control rows. Both contain ppERK_mean in the original
notebook measurement units. The new output directory must not already exist.
"""

import argparse
import csv
from pathlib import Path

import numpy as np


def calculate_overlap(perk_epi, perk_pre, perk_neg):
    pp_erk = {
        'Epi': np.asarray(perk_epi, dtype=float),
        'PrE': np.asarray(perk_pre, dtype=float),
        'Negative Control': np.asarray(perk_neg, dtype=float),
    }
    for name, values in pp_erk.items():
        pp_erk[name] = values[np.isfinite(values)]
        if pp_erk[name].size == 0:
            raise ValueError(f'{name} must contain at least one finite value')

    # All three populations share a single pooled 30-bin range.
    pooled_pp_erk = np.concatenate(list(pp_erk.values()))
    low, high = pooled_pp_erk.min(), pooled_pp_erk.max()
    if low == high:
        low, high = low - 0.5, high + 0.5
    bin_edges = np.linspace(low, high, 31)
    probability = {}
    for name, values in pp_erk.items():
        counts, _ = np.histogram(values, bins=bin_edges)
        probability[name] = counts / counts.sum()

    comparisons = [
        ('Epi vs PrE', 'Epi', 'PrE'),
        ('Epi vs Negative Control', 'Epi', 'Negative Control'),
        ('PrE vs Negative Control', 'PrE', 'Negative Control'),
    ]
    overlaps = {}
    for label, left, right in comparisons:
        overlaps[label] = float(np.minimum(probability[left], probability[right]).sum())
    return pp_erk, bin_edges, overlaps


def load_archived_measurements(classified_csv, measurements_csv):
    perk_epi = []
    perk_pre = []
    perk_neg = []
    with open(classified_csv, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['fate_2_clusters'] == 'Epi':
                perk_epi.append(float(row['ppERK_mean']))
            elif row['fate_2_clusters'] == 'PrE':
                perk_pre.append(float(row['ppERK_mean']))
            else:
                raise ValueError('Expected Epi or PrE in fate_2_clusters')
    with open(measurements_csv, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['condition'] == 'negative_control':
                perk_neg.append(float(row['ppERK_mean']))
    return perk_epi, perk_pre, perk_neg


def analyse_ppERK(perk_epi, perk_pre, perk_neg, output_dir, show=True):
    pp_erk, bin_edges, overlaps = calculate_overlap(perk_epi, perk_pre, perk_neg)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)

    print('Experimental ppERK (mean nuclear fluorescence; original notebook units)')
    print(f"{'Population':<20} {'Cells':>7} {'Mean':>10} {'Median':>10} {'SD':>10} {'Min':>10} {'Max':>10}")
    with (output_dir / 'ppERK_statistics.csv').open('x', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['population', 'cells', 'mean', 'median', 'sd', 'min', 'max'])
        for name, values in pp_erk.items():
            mean = values.mean()
            median = np.median(values)
            sd = values.std()
            minimum, maximum = values.min(), values.max()
            print(f'{name:<20} {values.size:>7d} {mean:>10.4f} {median:>10.4f} '
                  f'{sd:>10.4f} {minimum:>10.4f} {maximum:>10.4f}')
            writer.writerow([name, values.size, mean, median, sd, minimum, maximum])

    print('\n30-bin overlap coefficients (common pooled bin edges)')
    print(f"{'Comparison':<27} {'Overlap coefficient':>19}")
    with (output_dir / 'ppERK_overlaps.csv').open('x', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['comparison', 'overlap'])
        for label, value in overlaps.items():
            print(f'{label:<27} {value:>19.4f}')
            writer.writerow([label, value])
    print('95% CI: not estimated; independent biological replicate identities are unavailable.')

    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 5))
    for name, color in [('Epi', 'green'), ('PrE', 'magenta'), ('Negative Control', 'gray')]:
        ax.hist(pp_erk[name], bins=bin_edges, density=True, histtype='stepfilled',
                color=color, alpha=0.24, edgecolor=color, linewidth=1.5, label=name)
    ax.set_xlabel('ppERK (mean nuclear fluorescence)')
    ax.set_ylabel('Probability density')
    ax.set_xlim(bin_edges[0], bin_edges[-1])
    ax.legend()
    summary = '\n'.join(f'{label}: {overlaps[label]:.3f}' for label in overlaps)
    ax.text(0.98, 0.98, summary, transform=ax.transAxes, ha='right', va='top',
            fontsize=10, bbox=dict(facecolor='white', alpha=0.85, edgecolor='none'))
    fig.tight_layout()
    fig.savefig(output_dir / 'ppERK_overlap.svg')
    if show:
        plt.show()
    plt.close(fig)
    return overlaps


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--classified', required=True)
    parser.add_argument('--measurements', required=True)
    parser.add_argument('--output-dir', required=True)
    args = parser.parse_args()
    perk_epi, perk_pre, perk_neg = load_archived_measurements(args.classified, args.measurements)
    analyse_ppERK(perk_epi, perk_pre, perk_neg, args.output_dir, show=False)
