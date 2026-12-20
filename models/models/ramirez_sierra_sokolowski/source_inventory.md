# Source implementation inventory

The repository has `README.md`, `requirements.txt`, `Data_Bank/` (local posterior files), and `Script_Bank/`. Within `Script_Bank`, `Analysis/` generates figures and simulation datasets, `Resources/` contains the simulator and analysis helpers, `Prime/` runs inference stages, and `HPC/` contains batch scripts. The local `Data_Bank/` has only posterior `.pkl` files. The README links large external trajectory archives; none are needed for this new analysis.

| Item | Published implementation |
|---|---|
| Stochastic engine | `Script_Bank/Resources/BiochemSimulUltimate.py`, `BiochemSimulSwift.meth_direct`: event-driven reaction-diffusion simulator with the original Numba event loop. |
| Wild-type simulation | `Script_Bank/Analysis/Shallow_Grid_1_N_Link_Reiterate_0_0_Initiate_FC_MRNA_0_FC_0_Wait_0.py`, `simulator` and `construct_stem`. The analysis wrapper compiles those definitions verbatim without executing the script's inference and export block. |
| Biochemical reactions | `construct_stem` in the same script: promoter binding/unbinding, transcription/translation, degradation, FGF4 export and jump diffusion, FGF4 receptor dimerization, I-ERK to A-ERK conversion, and NANOG phosphorylation. |
| Wild-type MAP parameters | `Data_Bank/Shallow_Grid_1_N_Link/Observe_1/Act_7_Observe_1_Mid_Posterior.pkl`. Figures 3/4 use `retrieve_mapes` in `Script_Bank/Analysis/Fig0_Services.py`; `run_metadata.json` records all resulting values and both source checksums. RTM posteriors reside in `Shallow_Grid_1_Rule_Kern` and are not used. |
| Initial molecular state | `Cell_Space.make_initial_pattern` uses Poisson then binomial sampling for NANOG/GATA6 mRNA and protein; stem starts with `EI=1000`, `EA=0`; baseline added FGF4 starts at zero. Per-cell initial draws require the deterministic seed adapter described in `README.md`. |
| Spatial cell identity | The original 10×10 cell placement/neighborhood functions are in `Resources/Cell_Space.py`. Cell IDs correspond to the last axis of `interpolator` output and range from 0 to 99. FGF4 jump-diffusion uses the original neighborhood matrix. |
| Sampling and storage | `Resources/Utilities.py` `interpolator` maps irregular events to 0.25-hour samples. It returns `(time, species × time × cell)`; `simulator` flattens the second array. Original batch export through `simul_procedure_loa_comp`/`simul_procedure_sup_comp` saves `*_Theta_Set_*.pt` and `*_Trajectory_Set_*.pt`. |
| Fate calls | `Analysis/Fig0_Services.py` `objective_fun_classifier`, using `Resources/ObjectiveFun.py` `ObjectiveFunPortion` defaults. Total NANOG is `N+NP`; GATA6 is `G`; Epi and PrE are strict high/low combinations, other cells UND. |
| Figure scripts | `Analysis/Fig3.py`, `Fig4.py`, and `Fig4_Auxiliary.py` use the same ITWT MAP, 10×10 grid, 48 hours, 0.25-hour samples, and `Fig0_Services` functions. The first initial-condition entry has `FC_MRNA=0`, `FC=0`. |

The stem species indices are: `N=55`, `G=56`, `N_MRNA=44`, `G_MRNA=45`, `NP=62`, `FC=57`, `FC_MRNA=46`, `FM=59`, `FD=60`, `EI=58`, `EA=61`. These are full stem indices; in the 11-species trajectory array they follow the order written in `run_simulations.py`. `NP` is phosphorylated NANOG. Total FGF4 for the authors' Figure 3/4 observable is `FC + FM + 2*FD`.
