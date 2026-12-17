# Local scientific recovery audit — 3 December 2026

## Scope and status

This audit recovered local inputs and outputs for *Integration of ERK signaling and transcriptional regulation in early embryonic fate decisions*. The current repository is `/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK`, branch `tosenberger-2017`, commit `dd36a53b4f0997e2b911431b0a94b6d4ab3f861d`. The remote branch had the same commit when checked read only. The repository was clean before this audit. No original data, scripts, results, figures, or model constants were changed. No remote write was made. The separately generated files are in `audit/local_recovery_20261203/`.

The requested `/home/pablo/Desktop/jobs/PhD/projects/Article_Modeling_Mouse_ICM` checkout is absent here. A full `Article_Modeling_Mouse_ICM/` directory, including its 50-run ERK analysis, exists inside the `BlastocystDevERK` checkout. Git records that directory as a gitlink but has no `.gitmodules`; this breaks ordinary submodule setup. The relevant historical experimental directory is `/home/pablo/Desktop/jobs/PhD/projects/BlastocystDev/`. The manuscript PDF and figure artwork are at `/home/pablo/Desktop/jobs/papers/ERK_paper/`. The CIPF audit report, its `verified_results.csv`, and its exact public data snapshot were not found locally; CIPF values below are those supplied in the task, so a row-by-row comparison with its inputs remains impossible.

**Result labels.** “Recovered” means an existing local output. “Recomputed” means an independent calculation from the original local input or saved cell-level output. “New simulation” means a run made for this audit. `verified_results.csv` records the status for each overlap. All confidence intervals refer to independent embryos or simulations where those units are known; no cell-level bootstrap is presented as a biological interval.

## Overlap definition

For two distributions $A$ and $B$, use 30 common histogram bins spanning their combined finite values. If $p_{Aj}$ and $p_{Bj}$ are separately normalized counts in bin $j$, the coefficient is

$$\mathrm{OVL}(A,B)=\sum_{j=1}^{30}\min(p_{Aj},p_{Bj}).$$

The executable implementation is `scripts/ovl_30_bins.py`. Identical synthetic arrays yield 1, completely separated arrays yield 0, and identical constant arrays yield 1; an empty population returns no estimate. A common edge range must be specified whenever two or more sampling methods are compared on the *same* bins. Most original point estimates use a common pairwise pooled range; the decomposition CSV also provides fixed edges across its four methods. Bootstrap intervals use 1,000 whole-simulation resamples in the new FGFR2 analyses; the ERK-KTR intervals were recovered from the original embryo bootstrap. These intervals describe sampling variation of the given simulation or embryo units, not uncertainty in the choice of imaging or model method.

## Experimental data and discrepancies

### In vitro nuclear ppERK

**Original input:** five fields in `/home/pablo/Desktop/jobs/PhD/projects/Data/iGATA4/Pablo/20231020_Epi_PrE_hoechst_Nanog-ECad_pERK/`, with `2i_Nanog_1` and `_2` controls and `dox_Nanog_1`, `_2`, `_3` treated fields, channels `ch00` Hoechst, `ch01` NANOG, `ch02` ppERK, `ch03` GATA6. The original source is `data_analysis/quantification.ipynb`; `data_analysis/quantification.original.ipynb` and the older `BlastocystDev/EpiPrE_2D/tiled_segmentation.py` are also present. The original TIFFs are 5.7 GB total and were read, never modified. Original segmentation masks were not found as saved files, so they were recreated in memory from the TIFFs. The cached original StarDist `2D_versatile_fluo` weights were used locally; no package was installed.

**Method:** maximum projection of the first four z planes, 8-bit clipping, tiled StarDist segmentation with 1,024-pixel tiles and about 82-pixel overlap, minimum diameter 30.30 pixels, mean nuclear fluorescence, and KMeans on log NANOG and log GATA6. The two-cluster low-NANOG group is PrE and the high-NANOG group is Epi. New per-cell fluorescence is in `pp_erk_recovered_measurements.csv`; the seeded classification is in `pp_erk_classified_measurements.csv` and `pp_erk_reproduction.csv`. No mask coordinates are exported, so future visual cell-by-cell segmentation review would require another rerun.

**Recomputed:** 2,817 treated and 535 control cells, 3,352 total. The two-cluster solution is 1,154 Epi, 1,663 PrE and 535 controls for seeds 0–9. OVL is Epi–PrE **0.674698**, Epi–control **0.438157**, PrE–control **0.251142**, reproducing the stored notebook values. The manuscript's 1,155/1,662 split differs by one cell in each category, with the same treated total. The cause of the one-cell manuscript count discrepancy is unverified; the local notebook's recorded output agrees with this rerun. No biological experiment identifiers or replicate linkage are established by these five image fields, so no biological confidence interval was calculated.

The supplementary three-cluster KMeans sensitivity gives 1,006–1,014 Epi, 1,190–1,221 PrE and 590–613 intermediate cells across seeds 0–9. Its Epi–PrE OVL is **0.6107–0.6156**. The original historical three-cluster script did not fix the seed, so a unique historical assignment cannot be claimed. See `pp_erk_two_vs_three_clusters.png`.

### In vivo ERK-KTR

**Original input:** `/home/pablo/Desktop/jobs/PhD/projects/BlastocystDev/data_analysis/data/Lineage_2hr.csv`, supplied directly by Claire Simon and Anna-Katerina Hadjantonakis. Original analysis: `BlastocystDev/data_analysis/code/data_visual/erk_ktr_distributions.jl`; stored outputs: `BlastocystDev/data_analysis/results/erk_ktr_distributions/`. This author-supplied CSV is **not copied into the audit** and needs redistribution permission before public release.

The input has 19,660 rows and 25 embryo identifiers. The source selection uses the final fate of each lineage track and the ICM compartment, and bins embryos by `Cell_number`: 14 early (32–63 cells), 10 mid (64–128 cells); one embryo below 32 cells is excluded. It yields 322 tracked cells and 7,339 positive measurements across 0–115 minutes at 5-minute intervals. Stage-specific late-window eligibility varies because a track must have every measurement in the chosen window. The principal analysis pools each eligible cell's five **individual** measurements at 115, 110, 105, 100 and 95 minutes. The shared 30-bin range from all selected measurements is 0.0209931–3.24325 cytoplasmic:nuclear ratio.

**Recomputed from the original supplied CSV:** early **0.662564** (57 EPI and 65 PrE cells; 610 measurements), mid **0.737538** (37 and 45; 410 measurements), pooled **0.725609** (94 and 110; 1,020 measurements). These reproduce manuscript rounding 0.663/0.738/0.726 and every one of the 24 stored temporal OVL entries. The original embryo bootstrap intervals for the final-five point estimates are early **0.4615–0.7666**, mid **0.5175–0.8301**, pooled **0.5724–0.8277**. Averaging the same five values per eligible cell changes the point estimates to **0.597301/0.676877/0.670986**. Thus temporal sampling has a material effect; `ktr_last5_raw_vs_mean.png` shows the distribution comparison. CIPF's public Simon2020 results 0.667/0.666/0.717 use a different input archive. Its exact row inclusion, lineage annotations, missing values, and histogram edges cannot be compared because that snapshot and the CIPF analysis file are unavailable here. The original local numbers are verified; the field-level cause of the CIPF difference remains unresolved.

## Previously published models

`model_export_verification.csv` documents each source export and descriptive statistics. Bessonnard 2014: 20 seeds 2017–2036, 230 Epi and 192 PrE endpoint cells, **OVL 0.000**. Tosenberger 2017: 100 seeds 2017–2116, 1,102 Epi and 1,072 PrE endpoint cells, **OVL 0.000**. The lineage ERK ranges are disjoint in both saved cohorts. Source implementations and figure scripts are under `models/models/bessonnard_2014_original/` and `models/models/tosenberger_2017_original/`, with original cell exports under their matching `models/results/` directories. These are recalculations from saved simulation results, not full reruns of the original simulations.

The local Ramirez Sierra–Sokolowski ITWT cohort is the **50-run** `published_initialization/main/analysis_20261027_101802` result under `Article_Modeling_Mouse_ICM/ERK_Analysis/results/`, seeds 2473021–2473070, 48 h endpoint, 100 initial cells per run. It has 1,758 Epi and 3,126 PrE endpoint observations. The active ERK molecule count OVL is **0.247335** (50-run bootstrap interval 0.2259–0.2635); active fraction OVL is **0.245320** (0.2243–0.2602). These match the local historical estimates ~0.247/~0.245. The original `run_metadata.json` and `analysis_metadata.json` state configuration and source hashes; the figure observable should be named explicitly as active count or active fraction. The CIPF public archive yielded 0.257/0.256, but its cohort, initial state and field values were unavailable for matched comparison. This audit stopped at the requested 50 runs.

## Figure sampling versus endpoint sampling

The original model figure scripts call `models/utils/analysis_utils.jl::var_distribution`. Starting when the simulation first reaches `N_start+5 = 25` cells, it scans each cell through all later sampled times. For a requested lineage it keeps **nonzero** ERK only while that cell's *instantaneous* fate equals that lineage; it then computes one temporal mean per eligible cell. A cell can contribute once to both plotted lineage distributions if it switches fate, and can contribute even if its final fate is DP. The original histogram graphics use the script's plotting-bin defaults and normalize each plotted population separately. The audit's OVL takes those exported per-cell averages and computes 30 common normalized bins over the pooled range. Endpoint sampling instead takes one ERK value at the final simulation time and groups cells by final fate; undifferentiated endpoint cells are excluded.

On identical matched-seed FGFR2 simulation outputs, the four-method decomposition in `fgfr2_method_decomposition.csv` isolates the role of averaging, fate restriction, eligible-cell set, and bin range. With **fixed shared edges across methods**:

| `afr/l` | Final ERK/final fate | Late mean/final fate | Late mean at matching-fate times/final cohort | Original figure method |
|---:|---:|---:|---:|---:|
| 0 | 0.7216 | 0.7082 | 0.6063 | 0.5064 |
| 0.35 | 0.7340 | 0.5461 | 0.5068 | 0.6684 |

Using each method's own pooled range instead gives 0.7259/0.6808/0.6165/**0.4993** at ratio 0, and 0.7304/0.5317/0.5141/**0.6840** at ratio 0.35. The changes are not monotone: different cells enter the figure cohort. At 0.35, the endpoint contributes 372 Epi and 513 PrE cells, while the figure method contributes 550 Epi and 643 PrE per-cell values. These counts cannot be interpreted as the same independent cells. The source figure scripts generated the manuscript-style model ERK distributions with the figure method, but a specific rendered image's exact generating run is unrecorded. The OVL values above use explicit shared-bin histogram rules, which are more reproducible than estimating overlap from artwork.

**Recommended sampling statement for the manuscript:** report the original figure method as a time-conditioned, per-cell mean distribution, retaining its original biological question. Report final-ERK/final-fate overlap separately when comparing fate-resolved *endpoints*. For ERK-KTR, describe the five raw measurements per track and give the temporal window explicitly; repeated measurements are not biological replicates. Do not equate ppERK nuclear intensity, ERK-KTR cytoplasmic:nuclear ratio, model ERK activity and stochastic active molecule fraction as identically calibrated quantities. Use 30 shared bins and embryo/simulation-level resampling for every quantitative comparison. State the model figure sampling method in the captions, and avoid using agreement with an experimental number to choose a model method.

New 20-run matched-seed simulations (2017–2036) also verify the two remaining model rows: Saiz with explicit ERK has **0.000 figure-method and 0.000 endpoint OVL**, while additive NANOG repression has **0.486860 figure-method and 0.644003 endpoint OVL**. These reproduce the CIPF values to three decimals. The source Figure 4 and Figure 6 cohort seeds were not recorded, so these are new verification runs rather than recovered figure-generating runs. Their per-cell values, fates, and simulation-bootstrap intervals are in `saiz_explicit_erk/`, `additive_erk/`, and `other_model_matched_seed_summary.csv`. Together with FGFR2 ratio-zero and ratio-0.35, all four figure-versus-endpoint discrepancies in the task are reproduced without changing model equations.

## FGFR2 configuration and matched-seed exploration

The FGFR2 equation in `models/models/ERK3_FGFR2/utils/model_utils.jl` is $dR_2/dt=a_{fr}G^r/(k^r+G^r)-d_{fgfr2}R_2$. Here `afr/l` is the maximum FGFR2 production coefficient divided by the model scale `l`; `dfgfr2 = 1.0*l`. The manuscript Table 4 gives $a_{R2}=0.6$ and `l=2`, corresponding to `afr/l=0.30`. The current checked-in constants set `afr=0.0*l`; Git history shows the preceding value `0.3*l`. The locally saved `models/results/ERK3_FGFR2/erk_values.csv` contains **1,188 values bitwise identical** to the new 20-seed ratio-0.30 figure-method output, with seeds 2017–2036. This identifies the saved export as ratio 0.30. It strongly supports, but does not prove from rendering provenance alone, that the existing Figure 8 artwork used that configuration. The source default remains untouched.

New simulations use seeds 2017–2036 at every ratio, `h=0.001`, `mh=0.001`, `Fth=Inf`, `comext=0.0`, `comKO=false`, and the original model and fate rules. The summary includes lineage ERK mean, SD, PrE−Epi mean and simulation-bootstrap interval, plus fate fraction mean and between-simulation SD. The table gives pooled fate fractions and both OVL definitions; all ERK values are in model units.

| `afr/l` | Epi % | PrE % | DP % | Figure OVL | Endpoint OVL |
|---:|---:|---:|---:|---:|---:|
| 0 | 40.1 | 44.3 | 15.6 | 0.4993 | 0.7259 |
| 0.25 | 39.4 | 50.2 | 10.4 | 0.7730 | 0.8035 |
| 0.30 | 37.5 | 52.3 | 10.2 | 0.7103 | 0.7727 |
| 0.35 | 37.2 | 51.3 | 11.5 | 0.6840 | 0.7304 |
| 0.40 | 37.7 | 53.2 | 9.1 | 0.5681 | 0.6695 |

This reproduces all five historical figure OVL and fate-fraction rows to their reported precision. `fgfr2_matched_seed_summary.csv` gives full statistics and intervals; `fgfr2_sampling_comparison.png` shows the distributions. Under the original model parameters and initial state, `ERK2_multiplicative` and FGFR2 with zero production have mathematically identical update equations: FGFR2 stays zero and its multiplier is one. An explicit matched seed-2017 run gave bitwise-identical 50-cell final state and fates. This checks equivalence for one run and code structure, rather than asserting all random runs were exhaustively compared.

## Manuscript correspondence and publication readiness

`manuscript_to_code.csv` maps figures 1–10 and the four supplementary model/experimental comparisons to input, script, parameters, run count, seeds, existing output and dependencies. The source manuscript is the local PDF `earlydiffERK_CS.pdf`; an editable manuscript source was not found. The figure mapping follows the PDF and local artwork and should be checked against the final manuscript layout, especially the planned move of the additive model to Supplementary Material. The FGFR2 export/configuration finding requires a caption and source-configuration decision before publication. The 50-run Ramirez Sierra analysis should stay identified as 50 runs. Scripts for FGF4 signaling range, fate stability, initial conditions, and lineage homeostasis were found under `ERK3_homeostasis` and `ERK3_FGFR2`, but their exact rendered figure-to-seed or parameter provenance is incomplete.

The present checkout is **not yet reproducible end to end by an external researcher**. Priority work:

1. Reconcile Figure 8: record its generating seed cohort and `afr/l=0.30` setting, state its ERK sampling in the caption, then decide separately whether the default source constant should be restored. Record Table 4 and code correspondence.
2. Resolve and correct the ppERK manuscript cell counts (1,155/1,662 versus observed 1,154/1,663) against an archived segmentation/annotation if one exists; freeze the chosen two- and three-cluster seeds and export cell coordinates or masks for inspection.
3. Archive the exact input dataset versions and metadata for ppERK and ERK-KTR, subject to microscopy storage and the Simon/Hadjantonakis redistribution permission. Publish only permission-cleared data or a documented access route.
4. Document installation and execution: pin Julia packages and Python environments/model weights, replace or document absolute paths, give commands and versions for figure generation, and specify random seeds and bin edges. The large raw microscopy and stochastic model inputs cannot be reconstructed from the Git checkout alone.
5. Repair the `Article_Modeling_Mouse_ICM` gitlink/submodule metadata or vendor it through an agreed mechanism. The top-level `.gitignore` hides `*.csv`, `*.png`, `*.pdf`, and `*.svg`, including scientific outputs. The audit directory has its own ignore exceptions so its new files are visible to Git without changing the existing ignore policy elsewhere.
6. Create a final figure manifest linking each artwork file to input checksums, code commit, seeds, configuration, sampling method, and date. Verify the planned supplementary comparisons and the FGF4 range/homeostasis panels from that manifest.
7. Add small regression checks for overlap bins, model parameter selection, and key figure outputs. The CIPF audit reported ten Julia examples and 29 assertions passing on its checkout; those were not all rerun in this local audit.

**Open scientific/reproducibility questions:** the one-cell ppERK classification difference; original three-cluster random state; biological replicate mapping for image fields; exact public-versus-author-supplied ERK-KTR row differences; exact public-versus-local stochastic model cohort differences; the final Figure 8 artwork's generating command; and final manuscript figure numbering after the planned supplementary changes. None is silently resolved by selecting the closest overlap number.

## Audit artifacts

See `README.md` for file inventory and executed commands. `verified_results.csv` is the consolidated quantitative table; `manuscript_to_code.csv` is the figure correspondence table. The image-derived per-cell fluorescence and new model simulation data are audit outputs. The author-supplied ERK-KTR input and original 5.7 GB microscopy remain only at their original locations.
