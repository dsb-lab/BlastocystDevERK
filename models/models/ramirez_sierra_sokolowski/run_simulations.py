"""Run the authors' unmodified ITWT simulation functions and save all 11 species."""
import argparse
import ast
from contextlib import contextmanager
import hashlib
import importlib.metadata
import json
import os
import pickle
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3] / "Article_Modeling_Mouse_ICM"
PINNED_COMMIT = "4100101b79fb05a47e5b89bbbae366b5b1a72b3f"
SOURCE = ROOT / "Script_Bank/Analysis/Shallow_Grid_1_N_Link_Reiterate_0_0_Initiate_FC_MRNA_0_FC_0_Wait_0.py"
POSTERIOR = ROOT / "Data_Bank/Shallow_Grid_1_N_Link/Observe_1/Act_7_Observe_1_Mid_Posterior.pkl"
SPECIES = ['N', 'G', 'N_MRNA', 'G_MRNA', 'NP', 'FC', 'FC_MRNA', 'FM', 'FD', 'EI', 'EA']
KEYS = ['N_N', 'G_G', 'FC_N', 'G_EA', 'G_N', 'N_G', 'FC_G', 'N_EA',
        'MRNA', 'PRO', 'td_FC', 'td_FM', 'tau_C', 'tau_M', 'tau_ef_EA',
        'tau_eb_EA', 'tau_pf_NP', 'tau_pb_NP', 'chi_auto']
PARAMETER_ORDER = ['N_N', 'G_G', 'FC_N', 'G_EA', 'G_N', 'N_G', 'FC_G', 'N_EA',
                   'MRNA', 'FC_MRNA', 'PRO', 'FC', 'td_FC', 'td_FM', 'tau_C',
                   'tau_M', 'tau_ef_EA', 'tau_eb_EA', 'tau_pf_NP', 'tau_pb_NP', 'chi_auto']
GRID = (10, 10)
HOURS = 48
DELTA = 0.25
STEPS = 2_500_000  # Authors' local-computer setting; HPC branch uses 5_000_000.
SEED_BASE = 2473000


def original_functions():
    """Compile only two verbatim function definitions; importing the script runs jobs."""
    from BiochemStem import BiochemStem
    from BiochemSimulUltimate import BiochemSimulSwift
    from Utilities import (instate_state_tor, instate_rate_mat, interpolator,
                           plotful, make_para_fun)
    from Cell_Space import (cell_placement, cell_distance, cell_neighborhood,
                            make_initial_pattern, make_rho_mat)
    import time

    names = locals().copy()
    names['np'] = np
    tree = ast.parse(SOURCE.read_text(), filename=str(SOURCE))
    selected = [node for node in tree.body if isinstance(node, ast.FunctionDef)
                and node.name in {'construct_stem', 'simulator'}]
    assert [x.name for x in selected] == ['construct_stem', 'simulator']
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(SOURCE), 'exec'), names)
    return names['simulator'], names['construct_stem']


def parameters():
    with POSTERIOR.open('rb') as handle:
        posterior = pickle.load(handle)  # Trusted, local authors' repository asset.
    raw = posterior.map().numpy()
    rounded = [int(round(float(x))) if x > 1 else round(float(x), 2) for x in raw]
    values = dict(zip(KEYS, rounded))
    # Figure 3/4 first ITWT condition: FC_MRNA=0, FC=0, wait=0, rule=1.
    values.update(FC_MRNA=0, FC=0)
    from Utilities import make_paras
    para_set, para_set_true = make_paras({k: (values[k], (values[k], values[k]))
                                          for k in PARAMETER_ORDER}, 0)
    return para_set, para_set_true, raw.tolist()


def stage_directory(results_root, stage):
    return results_root / 'published_initialization' / stage


@contextmanager
def independent_initial_conditions(seed):
    """Give each original Poisson/binomial cell draw its own deterministic RNG.

    In the released Cell_Space function, an integer seed is reused for every
    cell; this clones all initial states. The published seed=None path gives
    independent draws. This adapter changes only seed allocation, not draws.
    """
    import Cell_Space
    original_trial = Cell_Space._trial_Fish_Bind
    counter = 0

    def trial(species_lite, lamb, prob, ignored_seed, verbose):
        nonlocal counter
        child_seed = np.random.SeedSequence([int(seed), 971129, counter])
        counter += 1
        return original_trial(species_lite, lamb, prob, child_seed, verbose)

    Cell_Space._trial_Fish_Bind = trial
    try:
        yield
    finally:
        Cell_Space._trial_Fish_Bind = original_trial


def run_one(simulator, para_set, para_set_true, seed, target):
    with independent_initial_conditions(seed):
        trajectory = simulator(para_set, para_set_true, 0, parameter_set_rules=[1],
                               species=SPECIES, steps=STEPS, cells=100,
                               time_mini=0, time_wait=0, time_maxi=HOURS,
                               time_unit='Hours', time_delta=DELTA,
                               cell_layers=10, layer_cells=10, faces=6,
                               seed=seed, sup_comp=False, verbose=False)
    # The authors' interpolator includes three extrapolated samples after 48 h
    # because its stop is time_maxi + 1 hour. Retain only 0..48 h.
    raw = trajectory.reshape(len(SPECIES), -1, 100)
    data = raw[:, :int(HOURS / DELTA) + 1, :]
    if not np.all(np.isfinite(data)) or np.any(data < 0):
        raise ValueError('Invalid molecular counts')
    if data.shape != (11, 193, 100):
        raise ValueError(f'Wrong shape: {data.shape}')
    # The source's 0-hour phase may perform one event before interpolation,
    # so the exported t=0 state need not be exactly EI=1000, EA=0.
    if np.any(data[SPECIES.index('EI'), 0] + data[SPECIES.index('EA'), 0] == 0):
        raise ValueError('Initial sampled ERK total is zero')
    if not (np.ptp(data[SPECIES.index('N'), 0]) > 0
            and np.ptp(data[SPECIES.index('G'), 0]) > 0):
        raise ValueError('Initial cell states are unexpectedly identical')
    with target.open('xb') as handle:
        np.savez_compressed(handle, data=data.astype(np.uint16), species=SPECIES,
                            time_hours=np.arange(193) * DELTA, seed=seed)
    counts = fate_counts(data[:, -1, :])
    return counts


def fate_counts(endpoint):
    n = endpoint[SPECIES.index('N')] + endpoint[SPECIES.index('NP')]
    g = endpoint[SPECIES.index('G')]
    epi = (n > 500 - 5 * np.sqrt(500)) & (g < 200 + 5 * np.sqrt(200))
    pre = (n < 200 + 5 * np.sqrt(200)) & (g > 1000 - 5 * np.sqrt(1000))
    return {'Epi': int(epi.sum()), 'PrE': int(pre.sum()),
            'UND': int((~(epi | pre)).sum())}


def write_json_exclusive(path, payload):
    with path.open('x') as handle:
        json.dump(payload, handle, indent=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['single', 'validation', 'main'], required=True)
    parser.add_argument('--count', type=int, default=None)
    parser.add_argument('--results-root', type=Path, required=True,
                        help='Directory for simulation outputs (outside the source tree)')
    parser.add_argument('--start-id', type=int, default=0,
                        help='First simulation ID assigned to this worker')
    parser.add_argument('--stride', type=int, default=1,
                        help='Spacing of simulation IDs assigned to this worker')
    args = parser.parse_args()
    count = args.count or {'single': 1, 'validation': 20, 'main': 100}[args.stage]
    if count < 1:
        parser.error('count must be positive')
    if args.start_id < 0 or args.start_id >= count or args.stride < 1:
        parser.error('start-id and stride must select a valid nonempty subset')
    if args.stage == 'validation' and not list(stage_directory(args.results_root, 'single').glob('simulation_*.npz')):
        parser.error('Complete the single-simulation stage first')
    if args.stage == 'main' and len(list(stage_directory(args.results_root, 'validation').glob('simulation_*.npz'))) < 20:
        parser.error('Complete the 20-simulation validation stage first')
    upstream_commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    if upstream_commit != PINNED_COMMIT:
        parser.error('Initialize the pinned upstream submodule in a clean checkout before simulating')
    directory = stage_directory(args.results_root, args.stage)
    directory.mkdir(parents=True, exist_ok=True)
    sys.path[:0] = [str(ROOT / 'Script_Bank/Resources')]
    simulator, construct_stem = original_functions()
    para_set, para_set_true, unrounded = parameters()
    from Utilities import make_para_fun
    stem = construct_stem(para_set, para_set_true, make_para_fun(para_set, para_set_true, 0))
    species_indices = {s: list(stem.assembly['species'].values()).index(s) for s in SPECIES}
    meta = {'source_repository': 'https://github.com/MARS-FIAS/Article_Modeling_Mouse_ICM',
            'git_commit': upstream_commit,
            'source_script': str(SOURCE.relative_to(ROOT)),
            'source_script_sha256': hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
            'posterior_file': str(POSTERIOR.relative_to(ROOT)),
            'posterior_sha256': hashlib.sha256(POSTERIOR.read_bytes()).hexdigest(),
            'model': 'ITWT', 'parameter_set': 'Act_7_Observe_1_Mid MAP',
            'posterior_map_unrounded': unrounded,
            'parameter_values_used': {k: float(v) for k, v in zip(PARAMETER_ORDER, para_set)},
            'species_indices_in_stem': species_indices,
            'stage': args.stage, 'requested_simulations': count,
            'grid': list(GRID), 'simulation_hours': HOURS, 'sampling_hours': DELTA,
            'steps_cap': STEPS, 'rule': 1, 'initial_FC_MRNA': 0, 'initial_FC': 0,
            'initial_seeding': 'per-cell SeedSequence([simulation_seed, 971129, draw_index]); original Poisson and binomial draws',
            'time_wait': 0, 'seed_base': SEED_BASE,
            'python': platform.python_version(),
            'packages': {p: importlib.metadata.version(p) for p in
                         ['numpy', 'numba', 'scipy', 'torch', 'sbi', 'matplotlib',
                          'nflows', 'pyro-ppl', 'pyknos', 'arviz', 'xarray']}}
    meta_path = directory / 'run_metadata.json'
    if meta_path.exists():
        saved = json.loads(meta_path.read_text())
        if any(saved[k] != meta[k] for k in ['source_script_sha256', 'posterior_sha256',
                                              'parameter_values_used', 'stage', 'grid',
                                              'steps_cap', 'rule', 'seed_base',
                                              'requested_simulations', 'initial_seeding']):
            raise RuntimeError('Run settings changed; choose a new results directory')
    else:
        write_json_exclusive(meta_path, meta)
    offsets = {'single': 0, 'validation': 1, 'main': 21}
    for i in range(args.start_id, count, args.stride):
        target = directory / f'simulation_{i:03d}.npz'
        if target.exists():
            print(f'Skipping existing {target}', flush=True)
            continue
        seed = SEED_BASE + offsets[args.stage] + i
        print(f'Start {args.stage} simulation {i + 1}/{count}, seed={seed}', flush=True)
        counts = run_one(simulator, para_set, para_set_true, seed, target)
        print(f'Finished {target.name}: {counts}', flush=True)


if __name__ == '__main__':
    main()
