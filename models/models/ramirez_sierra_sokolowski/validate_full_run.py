"""Confirm the saved 48-hour trajectory reached its stop time without a step cap."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from run_simulations import (ROOT, SPECIES, STEPS, DELTA,
                             original_functions, parameters,
                             independent_initial_conditions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root', type=Path, required=True)
    args = parser.parse_args()
    source = args.results_root / 'published_initialization/single/simulation_000.npz'
    with np.load(source) as saved:
        reference = saved['data']
        seed = int(saved['seed'])
    sys.path[:0] = [str(ROOT / 'Script_Bank/Resources')]
    simulator, _ = original_functions()
    para_set, para_set_true, _ = parameters()
    original_interpolator = simulator.__globals__['interpolator']
    diagnostics = []

    def observed_interpolator(simul, *args, **kwargs):
        cells = np.arange(simul.cells)
        last = simul.epoch_mat[simul.step_cells - 1, cells] / 3600
        diagnostics.append(dict(min_terminal_event_hours=float(np.min(last)),
                                max_terminal_event_hours=float(np.max(last)),
                                max_step_cells=int(np.max(simul.step_cells))))
        return original_interpolator(simul, *args, **kwargs)

    simulator.__globals__['interpolator'] = observed_interpolator
    try:
        with independent_initial_conditions(seed):
            trajectory = simulator(para_set, para_set_true, 0,
                                   parameter_set_rules=[1], species=SPECIES,
                                   steps=STEPS, cells=100, time_mini=0, time_wait=0,
                                   time_maxi=48, time_unit='Hours', time_delta=DELTA,
                                   cell_layers=10, layer_cells=10, faces=6,
                                   seed=seed, sup_comp=False, verbose=False)
    finally:
        simulator.__globals__['interpolator'] = original_interpolator
    current = trajectory.reshape(11, -1, 100)[:, :193, :]
    report = {'seed': seed, 'full_output_reproducible': bool(np.array_equal(reference, current)),
              'phases': diagnostics, 'reached_48_hours': bool(diagnostics[-1]['max_terminal_event_hours'] > 48),
              'step_cap_not_reached': bool(diagnostics[-1]['max_step_cells'] < STEPS)}
    target = args.results_root / 'published_initialization/full_run_validation.json'
    with target.open('x') as handle:
        json.dump(report, handle, indent=2)
    print(report)
    if not all(report[k] for k in ('full_output_reproducible', 'reached_48_hours',
                                   'step_cap_not_reached')):
        raise SystemExit('Full-run validation failed')


if __name__ == '__main__':
    main()
