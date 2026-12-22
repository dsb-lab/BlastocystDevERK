"""Generate ERK-KTR distributions using the verified temporal sampling rules."""

# Simon et al. (2020), Developmental Cell, doi:10.1016/j.devcel.2020.09.030.
# Live Visualization of ERK Activity in the Mouse Blastocyst Reveals
# Lineage-Specific Signaling Dynamics.
# Public two-hour ERK-KTR trajectory dataset (Lineage_2hr.csv):
# https://github.com/therealkatlab/Simon2020/blob/351a636f60d5bb428cccb4e3f92814c2defc58c9/R_and_data/Lineage_2hr.csv
# Download the raw CSV into a working directory outside the repository.
# From that directory, run: python /path/to/BlastocystDevERK/data_analysis/erk_ktr_analysis.py

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde


# Input and output paths relative to the working directory.
path_data = Path('/home/pcasani@csat.local/Downloads/Lineage_2hr.csv')
path_figures = Path('.')

# Panel, title, stage, sampling, window length, reference Epi/PrE counts and OVL.
comparisons = [
    ('A', 'Early blastocysts (32-63 cells)',
     'early', 'pooled', 5, 57, 65, 0.6625641025641026),
    ('B', 'Mid blastocysts (64-128 cells)',
     'mid', 'pooled', 5, 37, 45, 0.7375375375375376),
    ('C', 'Early and mid blastocysts (pooled)',
     'all', 'pooled', 5, 94, 110, 0.7256092843326886),
    ('D', 'Final measurement',
     'all', 'final', 1, 95, 110, 0.5976076555023924),
    ('E', 'Mean of final five measurements',
     'all', 'mean', 5, 94, 110, 0.6709864603481626),
]

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Liberation Sans', 'DejaVu Sans'],
    'font.size': 16,
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
})


def select_tracks(path):
    """Reuse the source cell fate and compartment at the end of each track."""
    tracks = defaultdict(list)
    embryo_counts = {}
    with path.open(newline='') as handle:
        rows = list(csv.DictReader(handle))

    for row in rows:
        key = row['Embryo.Id'], row['MtUniqueID']
        tracks[key].append(row)
        embryo_counts[row['Embryo.Id']] = int(float(row['Cell_number']))

    selected = []
    for (embryo, cell), track in tracks.items():
        track.sort(key=lambda row: int(float(row['TimeM'])))
        last = track[-1]
        n_cells = embryo_counts[embryo]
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
            selected.append((embryo, cell, stage, fate, valid))

    all_values = [value for _, _, _, _, track in selected for _, value in track]
    # The verified analysis uses one common range from all selected tracks,
    # including DP, throughout the entire recording.
    edges = np.linspace(min(all_values), max(all_values), 31)
    stage_embryos = {
        'early': sum(32 <= n < 64 for n in embryo_counts.values()),
        'mid': sum(64 <= n <= 128 for n in embryo_counts.values()),
        'all': sum(32 <= n <= 128 for n in embryo_counts.values()),
    }
    print(f'Input: {len(rows)} rows, {len(embryo_counts)} embryo IDs')
    print(f'Selected: {stage_embryos["all"]} stage-assigned embryos, '
          f'{len(selected)} tracks, {len(all_values)} valid measurements')
    print(f'Shared 30-bin range: {edges[0]:.7g} to {edges[-1]:.7g}')
    return selected, edges, stage_embryos


def sample_tracks(tracks, stage, sampling, n):
    """Require every observation in the fixed terminal time window."""
    required = list(range(115 - 5 * (n - 1), 116, 5))
    values = {'EPI': [], 'PrE': []}
    cells = {'EPI': 0, 'PrE': 0}
    embryos = set()

    for embryo, _, cell_stage, fate, track in tracks:
        if stage != 'all' and stage != cell_stage:
            continue
        if fate not in values:
            continue

        observed = [value for minute, value in track if minute in required]
        times = sorted(minute for minute, _ in track if minute in required)
        if len(observed) != n or times != required:
            continue

        cells[fate] += 1
        embryos.add(embryo)
        if sampling == 'mean':
            values[fate].append(float(np.mean(observed)))
        else:
            values[fate].extend(observed)

    return values, cells, len(embryos)


def calculate_overlap(epi, pre, edges):
    """Sum the binwise minimum of separately normalized histogram counts."""
    epi_counts = np.histogram(epi, bins=edges)[0]
    pre_counts = np.histogram(pre, bins=edges)[0]
    if epi_counts.sum() != len(epi) or pre_counts.sum() != len(pre):
        raise ValueError('The shared bin range excludes measurements.')
    return float(np.minimum(epi_counts / epi_counts.sum(),
                            pre_counts / pre_counts.sum()).sum())


def plot_panel(values, edges, ovl, title):
    fig, ax = plt.subplots(figsize=(5, 4.4))
    # Fixed margins keep the plotting area identical in every panel.
    fig.subplots_adjust(left=0.17, right=0.99, bottom=0.14, top=0.90)
    xmax = np.ceil(edges[-1] * 2) / 2
    xx = np.linspace(0, xmax, 1000)

    for fate, label, color in [('EPI', 'Epi', [0, 0.8, 0]),
                               ('PrE', 'PrE', [0.9, 0, 0.9])]:
        ax.hist(values[fate], bins=edges, density=True, color=color, alpha=0.2)
        kde = gaussian_kde(values[fate])
        ax.plot(xx, kde(xx), color=color, lw=4, label=label)

    ax.set(xlabel='ERK activity (C/N ratio)', ylabel='Probability density',
           xlim=(0, xmax))
    ax.set_title(title, fontsize=plt.rcParams['font.size'], fontweight='normal', pad=6)
    ax.legend(loc='upper right', frameon=False, title=f'OVL = {ovl:.3f}')
    return fig, ax


def main():
    tracks, edges, stage_embryos = select_tracks(path_data)
    results = []
    figures = []

    for panel, title, stage, sampling, n, expected_epi, expected_pre, expected_ovl in comparisons:
        values, cells, embryos = sample_tracks(tracks, stage, sampling, n)
        ovl = calculate_overlap(values['EPI'], values['PrE'], edges)
        matches = (
            cells['EPI'] == expected_epi
            and cells['PrE'] == expected_pre
            and np.isclose(ovl, expected_ovl, rtol=0, atol=1e-12)
        )

        result = {
            'panel': panel,
            'population': stage,
            'sampling': sampling,
            'stage_embryos': stage_embryos[stage],
            'contributing_embryos': embryos,
            'epi_cells': cells['EPI'],
            'pre_cells': cells['PrE'],
            'total_cells': sum(cells.values()),
            'epi_measurements': cells['EPI'] * n,
            'pre_measurements': cells['PrE'] * n,
            'total_measurements': sum(cells.values()) * n,
            'epi_plotted_values': len(values['EPI']),
            'pre_plotted_values': len(values['PrE']),
            'total_plotted_values': len(values['EPI']) + len(values['PrE']),
            'ovl': ovl,
            'reference_ovl': expected_ovl,
            'ovl_difference': ovl - expected_ovl,
            'matches_reference': matches,
        }
        results.append(result)
        print(f'{panel}: {embryos}/{stage_embryos[stage]} embryos, '
              f'{cells["EPI"]} Epi + {cells["PrE"]} PrE cells, '
              f'{result["total_measurements"]} measurements, '
              f'{result["total_plotted_values"]} plotted values, '
              f'OVL = {ovl:.6f} (reference {expected_ovl:.6f})')
        if not matches:
            print(f'DISCREPANCY: expected {expected_epi} Epi and {expected_pre} PrE cells, '
                  f'OVL {expected_ovl:.12f}; observed OVL {ovl:.12f}.')

        fig, ax = plot_panel(values, edges, ovl, title)
        figures.append((panel, fig, ax))

    # Use common axis limits for all five panels.
    ymax = max(ax.get_ylim()[1] for _, _, ax in figures)
    for panel, fig, ax in figures:
        ax.set_ylim(0, ymax)
        for ext in ('svg', 'pdf'):
            fig.savefig(path_figures / f'erk_ktr_{panel}.{ext}')
        plt.close(fig)

    pd.DataFrame(results).to_csv(path_figures / 'erk_ktr_summary.csv', index=False)


if __name__ == '__main__':
    main()
