cd(@__DIR__)
include("../../types/types.jl")
include("../../utils/agentsim_utils.jl")
include("../../utils/general_utils.jl")
include("../../utils/analysis_utils.jl")
include("../../utils/plot_utils.jl")
include("constants/constants_mechanical.jl")
include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")

### SIMULATION ###
@time results = agentsimICM( bessonnard_model,
                             ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF"
                           , h=0.001  # integration time-step
                           , mh=0.5   # data measuring time-step
                           , Fth=Inf
                           , comext=0.0
                           , comKO=false);
### END SIMULATION ###

cwd = pwd()
foldername = basename(cwd)
basepath = dirname(dirname(cwd))
save_dir = joinpath(basepath, "results", foldername)
mkpath(save_dir)

### PLOTTING ###
PyPlot.close("all")

fig1, ax1 = plot_timeseries(results, all=false)
fig1.savefig(joinpath(save_dir, "timeseries.pdf"))

fig_3d, ax_3d = plot_3D_embryo(results)
fig_3d.savefig(joinpath(save_dir, "3drender.pdf"))

# This standard figure uses the shared simulator's fate thresholds.
fig2, ax2 = plot_fates_cellN(results)
fig2.savefig(joinpath(save_dir, "fate_progression_example.pdf"))

# The batch figure uses the same tenfold ratio rule as Tosenberger.
erk_at_final = bessonnard_erk_distributions(results, Nmax)
println("Epi ERK values at ", Nmax, " cells: ", erk_at_final.Epi)
println("PrE ERK values at ", Nmax, " cells: ", erk_at_final.PrE)
