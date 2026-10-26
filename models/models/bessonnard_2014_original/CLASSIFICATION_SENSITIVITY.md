# Bessonnard endpoint and fate-classification sensitivity

Run `classification_sensitivity.jl` directly in Julia. It repeats the baseline 20 seeds (2017–2036) at `h=0.01` until `t=50`, without altering the biochemical equations or fixed 5×5 simulation. The results are saved separately under `models/results/bessonnard_2014_original/classification_sensitivity/` and do not replace `figure.jl` outputs.

`endpoints.csv` contains every one of the 500 final cells, including ICM, with NANOG, GATA6, FGFR2, ERK, secreted FGF4, perceived FGF4, gamma, and labels from three classifiers. `fates_by_embryo.csv` and `summary.csv` provide per-embryo and aggregate fate/ERK results. `reference_attractors.csv` records the steady states used by the nearest-attractor classifier.

The **baseline** classifier remains the operational rule in `utils/model_utils.jl`: Epi when NANOG ≥ 1.5 and GATA6 ≤ 0.5, PrE when GATA6 ≥ 1.5 and NANOG ≤ 0.5, ICM otherwise. The paper does not give these numerical cutoffs. Two sensitivity classifiers are provided:

1. **Nearest fixed-FGF attractor:** assign the closest of the three stable `(NANOG,GATA6)` states obtained by integrating the published biochemical equations with a declared constant perceived FGF4 of `0.06` and gamma `0`. Euclidean distance is in the published concentration units. The three reference states are approximately ICM `(1.4054,1.0958)`, Epi `(1.8442,0.0032)`, and PrE `(0.1237,1.8870)`. This is an analysis choice; the simulated cells still use their spatially coupled, changing FGF4.
2. **Tenfold ratio:** Epi if NANOG ≥ 10 GATA6 and NANOG ≥ 1, PrE if GATA6 ≥ 10 NANOG and GATA6 ≥ 1, ICM otherwise. This is a transparent comparison rule, not an attribution to Bessonnard et al.

The baseline gives Epi `46.0%`, PrE `38.4%`, ICM `15.6%`; nearest attractor gives `46.2%`, `40.2%`, `13.6%`; tenfold ratio gives `45.6%`, `37.8%`, `16.6%`. Figure 3 of Bessonnard et al. reports `42.0%`, `46.4%`, `11.6%`. Thus reasonable classification changes do not fully account for the lower PrE fraction in these simulations. Across all three rules, the binned Epi/PrE ERK overlap is zero and the sampled ranges are disjoint. The 30-bin overlap estimator describes these finite samples and does not prove zero overlap in the underlying distributions.
