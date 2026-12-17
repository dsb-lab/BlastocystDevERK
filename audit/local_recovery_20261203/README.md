# Local recovery audit files

This directory contains new audit results for the `BlastocystDevERK` checkout at commit `dd36a53b4f0997e2b911431b0a94b6d4ab3f861d` (3 December 2026). It does not replace any original project analysis. Read `AUDIT_REPORT.md` for the scientific methods, status of each result, discrepancies, limitations and publication tasks.

## Main files

| File | Content |
|---|---|
| `verified_results.csv` | Consolidated overlap estimates, counts, confidence intervals, method and provenance. |
| `manuscript_to_code.csv` | Manuscript figure/result to input, script, parameters, seeds, output and dependencies. |
| `pp_erk_recovered_measurements.csv` | New per-cell NANOG, GATA6 and ppERK nuclear means rerun from original TIFFs; 3,352 rows. |
| `pp_erk_classified_measurements.csv`, `pp_erk_reproduction.csv` | New seeded two- and three-cluster assignments and sensitivity results. |
| `ktr_independent_verification.csv` | Original author-supplied CSV recalculation across temporal windows. The source CSV is not included. |
| `model_export_verification.csv` | Independent overlap and descriptive checks of existing published-model cell exports. |
| `other_model_matched_seed_summary.csv` | New Saiz explicit ERK and additive simulations with figure and endpoint sampling. |
| `fgfr2_matched_seed_summary.csv` | Five-configuration FGFR2 matched-seed sweep, 20 runs per configuration, full statistics and simulation intervals. |
| `fgfr2_method_decomposition.csv` | Four sampling definitions on identical ratio-0 and ratio-0.35 simulations, with both own-range and fixed-edge overlap. |
| `fgfr2_*` directories | New per-simulation fates and per-cell figure-method and endpoint ERK values; ratio named in the directory. |
| `fgfr2_decomposition_*` directories | Per-cell late-method values used for controlled sampling comparisons. |
| `saiz_explicit_erk/`, `additive_erk/` | New 20-seed simulation values and endpoint fates. |
| `*_2017.csv*` | Matched-seed standalone multiplicative and zero-FGFR2 endpoint checks. |
| `*.png` | Distribution and method comparison plots. |
| `scripts/` | The exact audit scripts; see below. |

## Computation and provenance

No package was installed. The microscopy rerun used the existing Python 3.9 Jupyter environment at `/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python` and the cached StarDist `2D_versatile_fluo` weights at `/home/pablo/.keras/models/StarDist2D/2D_versatile_fluo`. The Python summaries used the same environment. Model runs used Julia 1.12.1 and the existing local Julia package environment. All scripts used the original repository code and data through absolute local paths, deliberately without changing those sources. The Python scripts write their new outputs to `/tmp/local_recovery_20261203` and use exclusive-create (`open('x')`) where applicable. To re-execute, use a fresh temporary output directory or change the `ROOT`/`OUTPUT` constants in a copied audit script; do not run them over existing outputs.

The audit commands, in dependency order, were:

```bash
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/reproduce_pp_erk_original.py
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/plot_pp_erk_recovery.py
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/reproduce_ktr_original.py
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/verify_model_exports.py
julia scripts/check_fgfr2_equivalence.jl ERK2_multiplicative /tmp/local_recovery_20261203/multiplicative_2017.csv
julia scripts/check_fgfr2_equivalence.jl ERK3_FGFR2 /tmp/local_recovery_20261203/fgfr2_zero_2017.csv
julia scripts/run_fgfr2_sweep_audit.jl 0.00 20 /tmp/local_recovery_20261203/fgfr2_0p00
julia scripts/run_fgfr2_sweep_audit.jl 0.25 20 /tmp/local_recovery_20261203/fgfr2_0p25
julia scripts/run_fgfr2_sweep_audit.jl 0.30 20 /tmp/local_recovery_20261203/fgfr2_0p30
julia scripts/run_fgfr2_sweep_audit.jl 0.35 20 /tmp/local_recovery_20261203/fgfr2_0p35
julia scripts/run_fgfr2_sweep_audit.jl 0.40 20 /tmp/local_recovery_20261203/fgfr2_0p40
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/summarize_fgfr2_sweep.py
julia scripts/run_fgfr2_sweep_audit.jl 0.00 20 /tmp/local_recovery_20261203/fgfr2_decomposition_0p00 1 decompose
julia scripts/run_fgfr2_sweep_audit.jl 0.35 20 /tmp/local_recovery_20261203/fgfr2_decomposition_0p35 1 decompose
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/summarize_method_decomposition.py
julia scripts/run_other_models_audit.jl ERK1_saiz_extension /tmp/local_recovery_20261203/saiz_explicit_erk 20
julia scripts/run_other_models_audit.jl ERK2_additive /tmp/local_recovery_20261203/additive_erk 20
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/summarize_other_models_audit.py
/home/pablo/.pyenv/versions/3.9.13/envs/jupyter/bin/python scripts/build_verified_results.py
```

The `run_fgfr2_sweep_audit.jl` command argument is a ratio, not the numerical `afr` rate. The script replaces only the ratio constant in an in-memory copy of original constants. The model source and defaults are unchanged. Output directories were first created only in the temporary staging area. A partial exploratory run is excluded from this directory. The author-supplied `Lineage_2hr.csv` and original microscopy TIFFs remain at their original locations.

The parent repository `.gitignore` broadly ignores CSV and PNG files. A local `.gitignore` in this audit directory makes the new audit artifacts visible if they are later reviewed for a commit. No commit was made.
