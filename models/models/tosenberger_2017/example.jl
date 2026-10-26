cd(@__DIR__)
# Run from this model directory, as for ERK3_FGFR2/example.jl.
include("../../types/types.jl")
include("../../utils/agentsim_utils.jl")
include("../../utils/general_utils.jl")
include("../../utils/analysis_utils.jl")
include("../../utils/plot_utils.jl")
include("constants/constants_mechanical.jl")
include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")
include("utils/time_utils.jl")

# The common simulator begins biochemical integration only after reaching
# N_start cells. At that point paper time is zero; its nominal final time
# maps to 60 paper units. The shared integrator supplies both Heun times.
biochemical_start = Ref{Float64}(NaN)
function tosenberger_example_model(v, dv, perceived_fgf, sim_time)
    if isnan(biochemical_start[])
        biochemical_start[] = sim_time
    end
    paper_time = simulation_to_paper_time(sim_time, biochemical_start[])
    return tosenberger_rhs!(v, dv, perceived_fgf; time=paper_time)
end

### SIMULATION ###
@time results = agentsimICM( tosenberger_example_model,
                             ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF"
                           , h=0.001  # integration time-step
                           , mh=0.5   # data measuring time-step
                           , Fth=Inf
                           , comext=0.0
                           , comKO=false
                           , model_with_time=true);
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

# This standard progression figure uses the shared simulator's fate labels.
fig2, ax2 = plot_fates_cellN(results)
fig2.savefig(joinpath(save_dir, "fate_progression_example.pdf"))

# Report the paper's tenfold Nanog/Gata6 classification separately.
erk_at_final = paper_erk_distributions(results, Nmax)
println("Epi ERK values at ", Nmax, " cells: ", erk_at_final.Epi)
println("PrE ERK values at ", Nmax, " cells: ", erk_at_final.PrE)
