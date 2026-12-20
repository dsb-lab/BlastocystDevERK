"""Fate-conditioned ERK analysis of unmodified ITWT simulation output."""
import argparse
import csv
import importlib.metadata
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from run_simulations import SPECIES, DELTA, fate_counts, stage_directory

FATES = ('Epi', 'PrE', 'UND')
COLORS = {'Epi': '#16803c', 'PrE': '#be148a', 'UND': '#777777'}
MEASURES = ('erk_active', 'erk_active_fraction')
TIMES = np.arange(0, 49, 4, dtype=int)


def classify(data):
    index = {s: i for i, s in enumerate(SPECIES)}
    nt = data[:, index['N']] + data[:, index['NP']]
    g = data[:, index['G']]
    fate = np.full(nt.shape, 'UND', dtype='<U3')
    fate[(nt > 500 - 5 * np.sqrt(500)) & (g < 200 + 5 * np.sqrt(200))] = 'Epi'
    fate[(nt < 200 + 5 * np.sqrt(200)) & (g > 1000 - 5 * np.sqrt(1000))] = 'PrE'
    return fate


def measurements(data):
    i = {s: x for x, s in enumerate(SPECIES)}
    active = data[:, i['EA']].astype(float)
    inactive = data[:, i['EI']].astype(float)
    total = active + inactive
    return {'nanog': data[:, i['N']] + data[:, i['NP']],
            'gata6': data[:, i['G']],
            'fgf4': data[:, i['FC']] + data[:, i['FM']] + 2 * data[:, i['FD']],
            'erk_active': active, 'erk_inactive': inactive, 'erk_total': total,
            'erk_active_fraction': np.divide(active, total,
                 out=np.full_like(total, np.nan), where=total > 0)}


def edges_for(values):
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return np.linspace(0, 1, 31)
    low, high = float(np.min(values)), float(np.max(values))
    if low == high:
        low -= 0.5 if low >= 1 else 0.01
        high += 0.5 if high >= 1 else 0.01
    return np.linspace(low, high, 31)


def overlap(values, fate, sim_ids, rng, boot=500):
    mask = np.isfinite(values) & np.isin(fate, ['Epi', 'PrE'])
    v, f, sid = values[mask], fate[mask], sim_ids[mask]
    n_e, n_p = np.count_nonzero(f == 'Epi'), np.count_nonzero(f == 'PrE')
    if min(n_e, n_p) < 2:
        return (np.nan, np.nan, np.nan, n_e, n_p, np.nan, np.nan)
    edges = edges_for(v)
    sims = np.unique(sim_ids)
    hist = np.zeros((len(sims), 2, 30), dtype=int)
    for ix, sim in enumerate(sims):
        for j, label in enumerate(('Epi', 'PrE')):
            hist[ix, j], _ = np.histogram(v[(sid == sim) & (f == label)], bins=edges)

    def ovl(h):
        e, p = h
        if min(e.sum(), p.sum()) < 2:
            return np.nan
        return float(np.minimum(e / e.sum(), p / p.sum()).sum())

    point = ovl(hist.sum(axis=0))
    draws = rng.integers(0, len(sims), size=(boot, len(sims)))
    bootstrap = np.array([ovl(hist[x].sum(axis=0)) for x in draws])
    bootstrap = bootstrap[np.isfinite(bootstrap)]
    lo, hi = (np.quantile(bootstrap, [0.025, 0.975])
              if len(bootstrap) >= max(50, boot // 2) else (np.nan, np.nan))
    return point, lo, hi, n_e, n_p, edges[0], edges[-1]


def stats(values):
    x = np.asarray(values)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return dict(n=0, mean=np.nan, median=np.nan, std=np.nan,
                    min=np.nan, max=np.nan, p05=np.nan, p95=np.nan)
    return dict(n=len(x), mean=np.mean(x), median=np.median(x), std=np.std(x),
                min=np.min(x), max=np.max(x), p05=np.percentile(x, 5),
                p95=np.percentile(x, 95))


def save_csv(path, fields, rows):
    with path.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def plot_distributions(ax, values, fate, measure, ovl):
    mask = np.isfinite(values) & np.isin(fate, ['Epi', 'PrE'])
    edges = edges_for(values[mask])
    for label in ('Epi', 'PrE'):
        x = values[(fate == label) & np.isfinite(values)]
        if len(x):
            hist, _ = np.histogram(x, bins=edges, density=True)
            centers = (edges[:-1] + edges[1:]) / 2
            ax.hist(x, bins=edges, density=True, alpha=0.28, color=COLORS[label])
            ax.plot(centers, hist, color=COLORS[label], lw=2,
                    label=f'{label} (n={len(x)})')
    ax.set_xlabel('Active ERK molecules' if measure == 'erk_active'
                  else 'Active / total ERK')
    ax.set_ylabel('Density')
    ax.set_title(f'48 h · overlap={ovl:.3f}' if np.isfinite(ovl)
                 else '48 h · overlap undefined')
    ax.legend(frameon=False)


def make_figures(out, data, m, fate, summary, overlap_rows):
    figdir = out / 'figures'
    figdir.mkdir()
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'figure.dpi': 150})
    endpoint = fate[:, -1, :].ravel()
    ov = {(r['grouping'], r['time_hours'], r['measure']): r['overlap']
          for r in overlap_rows}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
    for ax, measure in zip(axes, MEASURES):
        plot_distributions(ax, m[measure][:, -1, :].ravel(), endpoint, measure,
                           ov[('current', 48, measure)])
    fig.savefig(figdir / 'A_endpoint_distributions.png', dpi=240)
    plt.close(fig)

    # Choose cells closest to the median endpoint ERK in each final fate.
    trace_fates = ['Epi', 'PrE']
    if np.any(fate[:, -1, :] == 'UND'):
        trace_fates.append('UND')
    fig, axes = plt.subplots(len(trace_fates), 2,
                             figsize=(11, 3.5 * len(trace_fates)),
                             sharex=True, layout='constrained')
    chosen = {}
    for row, label in enumerate(trace_fates):
        at = np.argwhere(fate[:, -1, :] == label)
        if not len(at):
            continue
        vals = m['erk_active_fraction'][at[:, 0], -1, at[:, 1]]
        pick = at[np.nanargmin(np.abs(vals - np.nanmedian(vals)))]
        s, c = map(int, pick)
        chosen[label] = {'simulation_id': s, 'cell_id': c}
        t = np.arange(data.shape[2]) * DELTA
        axes[row, 0].plot(t, m['erk_active'][s, :, c], color=COLORS[label], lw=0.8)
        axes[row, 0].plot(t, m['erk_inactive'][s, :, c], color='gray', lw=0.8,
                          alpha=0.7)
        axes[row, 0].set_ylabel(f'{label} · ERK molecules')
        twin = axes[row, 0].twinx()
        twin.plot(t, m['erk_active_fraction'][s, :, c],
                  color='black', lw=0.9, alpha=0.65)
        twin.set_ylabel('Active ERK fraction')
        axes[row, 1].plot(t, m['nanog'][s, :, c], color='#2770b5', label='NANOG')
        axes[row, 1].plot(t, m['gata6'][s, :, c], color='#d97721', label='GATA6')
        axes[row, 1].set_ylabel('Protein molecules')
    for ax in axes[-1]:
        ax.set_xlabel('Time (h)')
    axes[0, 0].set_title('Active ERK (fate color), inactive ERK (gray), fraction (black)')
    axes[0, 1].set_title('Fate markers')
    axes[0, 1].legend(frameon=False)
    fig.savefig(figdir / 'B_representative_trajectories.png', dpi=240)
    plt.close(fig)
    (out / 'representative_cells.json').write_text(json.dumps(chosen, indent=2))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
    for ax, measure in zip(axes, MEASURES):
        for label in ('Epi', 'PrE'):
            mask = fate[:, -1, :] == label
            x = np.where(mask[:, None, :], m[measure], np.nan)
            if np.any(mask):
                with np.errstate(invalid='ignore'):
                    per_simulation = np.nanmean(x, axis=2)
                center = np.nanmean(per_simulation, axis=0)
                spread = np.nanstd(per_simulation, axis=0)
                t = np.arange(x.shape[1]) * DELTA
                ax.plot(t, center, color=COLORS[label], label=label)
                ax.fill_between(t, center-spread, center+spread,
                                color=COLORS[label], alpha=0.16)
        ax.set(xlabel='Time (h)',
               ylabel='Active ERK molecules' if measure == 'erk_active'
                      else 'Active ERK fraction',
               title='Mean ± SD across simulations, grouped by 48 h fate')
        ax.legend(frameon=False)
    fig.savefig(figdir / 'C_eventual_fate_trajectories.png', dpi=240)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
    for ax, measure in zip(axes, MEASURES):
        for group, linestyle in [('current', '-'), ('eventual', '--')]:
            rows = [r for r in overlap_rows if r['grouping'] == group
                    and r['measure'] == measure]
            tx = [r['time_hours'] for r in rows]
            ax.plot(tx, [r['overlap'] for r in rows],
                    linestyle=linestyle, marker='o', label=group)
            ax.fill_between(tx, [r['ci95_low'] for r in rows],
                            [r['ci95_high'] for r in rows], alpha=0.12)
            if group == 'current':
                for r in rows:
                    if r['time_hours'] in (12, 24, 36, 48) and np.isfinite(r['overlap']):
                        ax.annotate(f"{r['epi_cells']}/{r['pre_cells']}",
                                    (r['time_hours'], r['overlap']),
                                    xytext=(0, -16), textcoords='offset points',
                                    fontsize=7, ha='center')
        ax.set(xlabel='Time (h)', ylabel='Overlap coefficient', ylim=(0, 1),
               title='Active ERK count' if measure == 'erk_active' else 'Active ERK fraction')
        ax.legend(frameon=False)
    fig.suptitle('Current-fate labels: Epi/PrE cell counts at 12, 24, 36, 48 h', fontsize=10)
    fig.savefig(figdir / 'D_overlap_timecourse.png', dpi=240)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4), layout='constrained')
    t = np.arange(data.shape[2]) * DELTA
    for label in FATES:
        y = np.mean(fate == label, axis=(0, 2))
        ax.plot(t, y, color=COLORS[label], label=label)
    ax.axhline(0.4, color=COLORS['Epi'], ls=':', alpha=0.6,
               label='Epi target (40%)')
    ax.axhline(0.6, color=COLORS['PrE'], ls=':', alpha=0.6,
               label='PrE target (60%)')
    ax.set(xlabel='Time (h)', ylabel='Mean cell fraction', ylim=(0, 1),
           title='Fate progression (current classification)')
    ax.legend(frameon=False)
    fig.savefig(figdir / 'E_fate_progression.png', dpi=240)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['single', 'validation', 'main'], required=True)
    parser.add_argument('--count', type=int, help='Analyze exactly the first COUNT simulation IDs')
    parser.add_argument('--results-root', type=Path, required=True,
                        help='Directory containing published_initialization')
    parser.add_argument('--output-dir', type=Path, required=True,
                        help='New directory for analysis outputs')
    args = parser.parse_args()
    stage_dir = stage_directory(args.results_root, args.stage)
    if args.count is not None and args.count < 1:
        parser.error('--count must be positive')
    files = ([(stage_dir / f'simulation_{i:03d}.npz') for i in range(args.count)]
             if args.count is not None else sorted(stage_dir.glob('simulation_*.npz')))
    if not files:
        parser.error('No completed simulations in stage')
    run_meta = json.loads((stage_dir / 'run_metadata.json').read_text())
    missing = [str(path) for path in files if not path.exists()]
    if missing:
        parser.error(f'Missing requested simulation file: {missing[0]}')
    if args.count is None and len(files) < run_meta['requested_simulations']:
        parser.error(f"Stage requires {run_meta['requested_simulations']} completed simulations")
    file_ids = [int(path.stem.rsplit('_', 1)[1]) for path in files]
    if file_ids != list(range(len(files))):
        raise ValueError('Simulation IDs are incomplete or not consecutive')
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=False)
    stacks, seeds = [], []
    for file in files:
        with np.load(file) as item:
            if list(item['species']) != SPECIES:
                raise ValueError(f'Species order mismatch in {file}')
            if not np.array_equal(item['time_hours'], np.arange(193) * DELTA):
                raise ValueError(f'Time grid mismatch in {file}')
            stacks.append(item['data'])
            seeds.append(int(item['seed']))
    if len(set(seeds)) != len(seeds):
        raise ValueError('Simulation seeds are not unique')
    offset = {'single': 0, 'validation': 1, 'main': 21}[args.stage]
    expected_seeds = [run_meta['seed_base'] + offset + i for i in file_ids]
    if seeds != expected_seeds:
        raise ValueError('Saved seeds do not match the recorded seed schedule')
    data = np.stack(stacks)
    if data.shape[1:] != (11, 193, 100):
        raise ValueError(f'Unexpected trajectory shape: {data.shape}')
    fate = classify(data)
    m = measurements(data)
    if np.any(data < 0) or np.any(m['erk_active_fraction'] > 1):
        raise ValueError('Invalid molecular count or fraction')
    if not np.all(np.isin(fate, FATES)):
        raise ValueError('Invalid fate classification')
    nsim, _, nt, ncells = data.shape
    meta = run_meta.copy()
    meta.update(analyzed_simulations=nsim, selected_simulation_ids=file_ids,
                histogram_bins=30,
                histogram_range='pooled Epi/PrE observed min to max per time and measure',
                bootstrap='500 resamples of independent simulations',
                current_fate_thresholds='ObjectiveFunPortion defaults; strict > and <',
                fgf4_definition='FC + FM + 2*FD', nanog_definition='N + NP')
    meta['analysis_packages'] = {p: importlib.metadata.version(p) for p in
                                 ['numpy', 'scipy', 'matplotlib', 'sbi',
                                  'nflows', 'pyro-ppl', 'pyknos', 'arviz', 'xarray']}
    (out / 'analysis_metadata.json').write_text(json.dumps(meta, indent=2))
    with (out / 'cell_trajectories.csv').open('x', newline='') as handle:
        cols = ['simulation_id', 'random_seed', 'cell_id', 'time_hours',
                'nanog', 'gata6', 'fgf4', 'erk_active', 'erk_inactive',
                'erk_total', 'erk_active_fraction', 'fate_current', 'fate_at_48h']
        writer = csv.writer(handle)
        writer.writerow(cols)
        for s in range(nsim):
            for ti in range(nt):
                for c in range(ncells):
                    writer.writerow([s, seeds[s], c, ti * DELTA] +
                                    [m[k][s, ti, c] for k in cols[4:11]] +
                                    [fate[s, ti, c], fate[s, -1, c]])
    endpoint_fields = cols
    with (out / 'endpoint_cells.csv').open('x', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(endpoint_fields)
        for s in range(nsim):
            for c in range(ncells):
                writer.writerow([s, seeds[s], c, 48] +
                                [m[k][s, -1, c] for k in cols[4:11]] +
                                [fate[s, -1, c], fate[s, -1, c]])
    summary = []
    for label in FATES:
        mask = fate[:, -1, :] == label
        for measure in MEASURES:
            summary.append(dict(fate=label, measure=measure, **stats(m[measure][:, -1, :][mask])))
    save_csv(out / 'endpoint_summary.csv', list(summary[0]), summary)
    variability = []
    for label in FATES:
        mask = fate[:, -1, :] == label
        for measure in MEASURES:
            traces = m[measure]
            within_std = np.nanstd(traces, axis=1)[mask]
            within_mean = np.nanmean(traces, axis=1)[mask]
            cv = np.divide(within_std, within_mean,
                           out=np.full_like(within_std, np.nan),
                           where=within_mean > 0)
            variability.append(dict(fate=label, measure=measure,
                                    mean_within_cell_sd=float(np.nanmean(within_std))
                                    if len(within_std) else np.nan,
                                    median_within_cell_sd=float(np.nanmedian(within_std))
                                    if len(within_std) else np.nan,
                                    mean_within_cell_cv=float(np.nanmean(cv))
                                    if np.any(np.isfinite(cv)) else np.nan))
    save_csv(out / 'trajectory_variability.csv', list(variability[0]), variability)
    simrows = []
    for s, file in enumerate(files):
        counts = {label: int(np.count_nonzero(fate[s, -1] == label)) for label in FATES}
        if sum(counts.values()) != ncells:
            raise ValueError('Fate counts do not sum to cell count')
        simrows.append(dict(simulation_id=s, random_seed=seeds[s], file=str(file.relative_to(args.results_root)),
                            cells=ncells, epi=counts['Epi'], pre=counts['PrE'], und=counts['UND'],
                            epi_fraction=counts['Epi']/ncells, pre_fraction=counts['PrE']/ncells,
                            und_fraction=counts['UND']/ncells))
    save_csv(out / 'simulation_metadata.csv', list(simrows[0]), simrows)
    fate_timecourse = []
    for ti in range(nt):
        for label in FATES:
            counts = np.count_nonzero(fate[:, ti, :] == label, axis=1)
            fate_timecourse.append(dict(time_hours=ti * DELTA, fate=label,
                                        mean_count=float(np.mean(counts)),
                                        sd_count=float(np.std(counts, ddof=1))
                                        if nsim > 1 else np.nan,
                                        mean_fraction=float(np.mean(counts / ncells))))
    save_csv(out / 'fate_timecourse.csv', list(fate_timecourse[0]), fate_timecourse)
    # Summaries use one observation per simulation for inferential variation.
    sim_stats = []
    for s in range(nsim):
        for label in FATES:
            mask = fate[s, -1, :] == label
            for measure in MEASURES:
                x = m[measure][s, -1, :][mask]
                sim_stats.append(dict(simulation_id=s, random_seed=seeds[s],
                                      fate=label, measure=measure, **stats(x)))
    save_csv(out / 'simulation_statistics.csv', list(sim_stats[0]), sim_stats)
    rng = np.random.default_rng(20241027)

    def embryo_summary(values):
        arr = np.asarray(values, dtype=float)
        arr = arr[np.isfinite(arr)]
        if len(arr) == 0:
            return {'n_simulations': 0, 'mean': np.nan, 'sd': np.nan,
                    'ci95_low': np.nan, 'ci95_high': np.nan}
        sampled = arr[rng.integers(0, len(arr), size=(5000, len(arr)))]
        lo, hi = np.percentile(np.mean(sampled, axis=1), [2.5, 97.5])
        return {'n_simulations': len(arr), 'mean': float(np.mean(arr)),
                'sd': float(np.std(arr, ddof=1)) if len(arr) > 1 else np.nan,
                'ci95_low': float(lo), 'ci95_high': float(hi)}

    aggregate = {'fate_fraction': {}, 'erk_by_fate': {}}
    for label in FATES:
        aggregate['fate_fraction'][label] = embryo_summary(
            [r[{'Epi':'epi','PrE':'pre','UND':'und'}[label] + '_fraction'] for r in simrows])
        aggregate['erk_by_fate'][label] = {}
        for measure in MEASURES:
            aggregate['erk_by_fate'][label][measure] = embryo_summary(
                [r['mean'] for r in sim_stats if r['fate'] == label and r['measure'] == measure])
    (out / 'aggregate_summary.json').write_text(json.dumps(aggregate, indent=2))
    overlap_rows = []
    sid = np.broadcast_to(np.arange(nsim)[:, None], (nsim, ncells)).ravel()
    for t in TIMES:
        ti = int(t / DELTA)
        for grouping, labels in [('current', fate[:, ti, :].ravel()),
                                 ('eventual', fate[:, -1, :].ravel())]:
            for measure in MEASURES:
                x = m[measure][:, ti, :].ravel()
                o, lo, hi, ne, np_, bmin, bmax = overlap(x, labels, sid, rng)
                overlap_rows.append(dict(time_hours=t, grouping=grouping, measure=measure,
                                         epi_cells=ne, pre_cells=np_, overlap=o,
                                         ci95_low=lo, ci95_high=hi,
                                         bin_min=bmin, bin_max=bmax, bins=30))
    save_csv(out / 'erk_overlap_timecourse.csv', list(overlap_rows[0]), overlap_rows)
    average_rows = []
    labels = fate[:, -1, :].ravel()
    for start in (0, 24, 36, 44, 48):
        ti = int(start / DELTA)
        for measure in MEASURES:
            x = np.nanmean(m[measure][:, ti:int(48 / DELTA)+1, :], axis=1).ravel()
            o, lo, hi, ne, np_, bmin, bmax = overlap(x, labels, sid, rng)
            average_rows.append(dict(start_hours=start, end_hours=48, measure=measure,
                                     epi_cells=ne, pre_cells=np_, overlap=o,
                                     ci95_low=lo, ci95_high=hi,
                                     bin_min=bmin, bin_max=bmax, bins=30))
    save_csv(out / 'temporal_average_overlap.csv', list(average_rows[0]), average_rows)
    make_figures(out, data, m, fate, summary, overlap_rows)
    print(out)
    print('Final proportions:', {x: np.mean([r[x+'_fraction'] for r in simrows])
                                  for x in ('epi', 'pre', 'und')})
    for row in overlap_rows:
        if row['time_hours'] == 48 and row['grouping'] == 'current':
            print('48 h', row['measure'], 'overlap', row['overlap'],
                  '95% CI', (row['ci95_low'], row['ci95_high']))


if __name__ == '__main__':
    main()
