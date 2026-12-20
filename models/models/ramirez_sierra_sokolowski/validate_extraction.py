"""Verify adding ERK to the recorded species leaves original trajectories unchanged."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from run_simulations import (ROOT, SPECIES, original_functions,
                             parameters, independent_initial_conditions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root', type=Path, required=True)
    args = parser.parse_args()
    sys.path[:0] = [str(ROOT / 'Script_Bank/Resources')]
    simulator, _ = original_functions()
    para_set, para_set_true, _ = parameters()
    common = dict(parameter_set_rules=[1], steps=200_000, cells=4,
                  time_mini=0, time_wait=0, time_maxi=1,
                  time_unit='Hours', time_delta=0.25,
                  cell_layers=2, layer_cells=2, faces=6,
                  seed=99173, sup_comp=False, verbose=False)
    with independent_initial_conditions(common['seed']):
        original = simulator(para_set, para_set_true, 0,
                             species=['N', 'G', 'NP'], **common).reshape(3, -1, 4)
    with independent_initial_conditions(common['seed']):
        expanded = simulator(para_set, para_set_true, 0,
                             species=SPECIES, **common).reshape(11, -1, 4)
    with independent_initial_conditions(common['seed']):
        repeated = simulator(para_set, para_set_true, 0,
                             species=SPECIES, **common).reshape(11, -1, 4)
    invariant = all(np.array_equal(original[i], expanded[SPECIES.index(s)])
                    for i, s in enumerate(('N', 'G', 'NP')))
    reproducible = np.array_equal(expanded, repeated)
    report = dict(seed=common['seed'], cells=common['cells'], hours=1,
                  original_species=['N', 'G', 'NP'], expanded_species=SPECIES,
                  output_species_invariant=invariant,
                  explicit_seed_reproducible=reproducible)
    target = args.results_root / 'published_initialization' / 'extraction_validation.json'
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open('x') as handle:
        json.dump(report, handle, indent=2)
    print(report)
    if not invariant or not reproducible:
        raise SystemExit('Extraction or reproducibility validation failed')


if __name__ == '__main__':
    main()
