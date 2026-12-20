# ERK activity in the original ITWT model

This directory analyzes the [Ramirez Sierra and Sokolowski (2024) model](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012473) using the authors' original Python simulator. It does not change reaction definitions, rates, stochastic event selection, or the published MAP estimate. The upstream model is a pinned submodule at the repository root (`Article_Modeling_Mouse_ICM`, commit `4100101b79fb05a47e5b89bbbae366b5b1a72b3f`). Model source and posterior data are read from that relative location.

The historical final cohort is simulation IDs 0–49 (seeds 2473021–2473070). Its original report and outputs are preserved under the local nested `Article_Modeling_Mouse_ICM/ERK_Analysis/` and in the external restoration archive; they are not included in the publication source. The historical analysis directory is `results/published_initialization/main/analysis_20261027_101802/` relative to the archived wrapper.

## Source and biological mapping

- Wild-type simulator: `Script_Bank/Analysis/Shallow_Grid_1_N_Link_Reiterate_0_0_Initiate_FC_MRNA_0_FC_0_Wait_0.py`. The wrapper compiles its original `construct_stem` and `simulator` definitions verbatim. Directly importing that script starts simulations and inference, so only those two definitions are loaded.
- MAP: `Data_Bank/Shallow_Grid_1_N_Link/Observe_1/Act_7_Observe_1_Mid_Posterior.pkl`. The cached posterior MAP is loaded with `sbi` and rounded exactly as the authors' simulation script does. Full parameters and source checksums are saved in `run_metadata.json`.
- Figure 3/4 principal wild-type condition: 10×10 cells; 48 hours; 0.25-hour sampling; active communication (`parameter_set_rules=[1]`); zero-hour wait; initial `FC_MRNA=0`, `FC=0` (first array entry). `FC=100` is another initial-condition case in those scripts. The original local-computer cap is 2,500,000 stochastic steps per cell. These settings are recorded in metadata. The first 0-hour phase and the main 48-hour phase in the original simulator are both retained.
- Active ERK is `EA` (stem species index 61), inactive ERK is `EI` (index 58). The stem starts them at 0 and 1000 molecules, respectively; the exported zero-hour sample can differ by one reaction because the authors' zero-hour phase runs before interpolation. `NP` is phosphorylated NANOG, not ERK. The wrapper retains the original 11 tracked species, whose exact indices are recorded in metadata.
- Fate classification uses **total NANOG** `N + NP` and GATA6 `G`, matching `Fig0_Services.objective_fun_classifier` and `ObjectiveFunPortion` defaults. Epi means `N + NP > 500 − 5√500` and `G < 200 + 5√200`; PrE means `N + NP < 200 + 5√200` and `G > 1000 − 5√1000`; all other cells are UND. The low cutoff is about **270.71** in the released analysis code, while the paper's Methods text says approximately **329**. This discrepancy is left as published; the code criterion is used throughout.
- Exported `fgf4` is the authors' total FGF4 observable, `FC + FM + 2×FD`.

The original interpolator returns 196 points at 15-minute spacing because it adds an extra hour to its upper bound. Its last three points are beyond 48 hours and can be extrapolated. The wrapper retains the original samples from 0 through exactly 48 hours (193 points).

**Reproducible initial conditions:** The released `Cell_Space._make_initial_pattern_Fish_Bind` calls `np.random.default_rng(seed)` separately for every cell. Passing one integer seed to the unadapted simulator therefore makes all cells start with identical NANOG/GATA6 counts, unlike the independent per-cell draws produced by the authors' published `seed=None` runs. This analysis uses a narrow seeding adapter: each original Poisson/binomial cell draw receives a deterministic child `SeedSequence([simulation_seed, 971129, draw_index])`. The Poisson/binomial distributions, their parameters, biochemical network, event generator, and integration algorithm are unchanged. This is the sole necessary implementation adaptation for both explicit reproducibility and the published initial-condition distribution. The number of distinct initial states is checked before saving. Runs with directly reused integer seeds, including an `FC=100` pilot and an incomplete validation batch, remain archived under `results/single/` and `results/baseline/` and are excluded from the final analysis.

## Environment and usage

Use the existing compatible Python environment and the upstream `requirements.txt` plus `requirements-erk.txt` in this directory (the upstream `python==3.8.18` specifies an interpreter). The historical environment and exact versions remain preserved with the original results. No installed packages are included with this wrapper.

From this directory, analyze the already saved 50 trajectories by explicitly supplying the historical results directory and a fresh output destination:

```bash
python analyze_erk.py --stage main --count 50 --results-root HISTORY_RESULTS --output-dir NEW_ANALYSIS_DIR
```

`HISTORY_RESULTS` is the directory containing `published_initialization`, for example `Article_Modeling_Mouse_ICM/ERK_Analysis/results` relative to the parent repository. The extra completed run and pilot/validation outputs are excluded. The analyzer reads the requested archive and writes only to the new output directory.

For an independently approved future simulation, use a new external results directory and the initialized pinned submodule:

```bash
python run_simulations.py --stage single --results-root NEW_RESULTS_DIR
python validate_extraction.py --results-root NEW_RESULTS_DIR
python validate_full_run.py --results-root NEW_RESULTS_DIR
python run_simulations.py --stage validation --results-root NEW_RESULTS_DIR
python run_simulations.py --stage main --count 50 --results-root NEW_RESULTS_DIR
python analyze_erk.py --stage main --count 50 --results-root NEW_RESULTS_DIR --output-dir NEW_ANALYSIS_DIR
```

The validation scripts above themselves run simulations. They were not executed during restoration. The main stage requires 20 completed validation runs. Existing simulation files are skipped and new files are created exclusively. The original seed schedule and scientific calculations are retained.

## Analysis and uncertainty

Each simulation is an independent sampling unit. The pooled 30-bin overlap is the sum of the minimum normalized bin masses for Epi and PrE, with **common bin edges** spanning their pooled observed min–max at each time and measure. A constant data range is expanded minimally. Reported raw ranges remain separate in `endpoint_summary.csv`. If either population has fewer than two finite observations, overlap is undefined. The confidence interval uses 500 bootstrap draws of entire simulations; it does not treat cells as independent embryos. Endpoint summaries retain every cell, including UND. Time-course overlap is reported separately for classification at the current time and grouping by fate at 48 hours. The latter asks about signaling history and must not be interpreted as cell identity at earlier times.

`endpoint_summary.csv` standard deviations describe the pooled cell distribution. `aggregate_summary.json` gives means, between-simulation standard deviations, and 95% bootstrap intervals for each fate fraction and each per-simulation lineage mean. The bootstrap interval is based on 5,000 simulation-level resamples.

The active fraction is `EA/(EA+EI)` and is missing when total ERK is zero. No lineage-specific normalization, per-cell scaling, or smoothing is applied. Single-cell traces are selected as cells closest to their lineage median endpoint active fraction. As a complementary measure, `temporal_average_overlap.csv` gives endpoint-fate overlap for each cell's time-averaged ERK over 0–48, 24–48, 36–48, 44–48, and at 48 hours. The primary overlap measure remains the instantaneous activity.

The explicitly selected analysis output directory contains `cell_trajectories.csv`, `endpoint_cells.csv`, `endpoint_summary.csv`, `trajectory_variability.csv`, `erk_overlap_timecourse.csv`, `temporal_average_overlap.csv`, `fate_timecourse.csv`, `simulation_metadata.csv`, `simulation_statistics.csv`, `aggregate_summary.json`, `analysis_metadata.json`, and five PNG figures. The selected source stage directory contains raw compressed molecular trajectories and run metadata. These are **new predictions** from the authors' model, not ERK results reported in the paper.

The paper's intended final fate target is 40% Epi and 60% PrE with negligible UND. Finite ensembles will vary. The Bessonnard and Tosenberger ERK values in the task use different biochemical definitions; only the degree of lineage separation can be compared qualitatively.
