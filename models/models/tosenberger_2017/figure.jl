cd(@__DIR__)
# Render GR PDFs without requiring a display from the Julia editor.
ENV["GKSwstype"] = "100"
using Plots
gr()
using KernelDensity
using LaTeXStrings
using Random
using Statistics
import PyPlot
using PyCall

cwd = pwd()
foldername = basename(cwd)
basepath = dirname(dirname(cwd))
save_dir = joinpath(basepath, "results", foldername)
mkpath(save_dir)

plot_font = "DejaVu Sans"
default(fontfamily=plot_font,
        linewidth=3, label=nothing, grid=false,
        xtickfont=font(18),
        ytickfont=font(18),
        guidefont=font(18),
        titlefont=font(18),
        legendfontsize=16)

include("../../types/types.jl")
include("../../utils/agentsim_utils.jl")
include("../../utils/general_utils.jl")
include("../../utils/analysis_utils.jl")
include("constants/constants_mechanical.jl")
include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")
include("utils/time_utils.jl")

### SIMULATION SETTINGS ###
N = 50
use_time_dependent_f = true
compare_constant_f = false
base_seed = 2017
h = 0.001
mh = 0.5
Fth = Inf
comext = 0.0
comKO = false

# The published f(t) is the default. Change the two Booleans above to run
# the constant control or to generate both conditions with matched seeds.
conditions = compare_constant_f ? ("timed", "constant") :
             (use_time_dependent_f ? "timed" : "constant",)
ERK_EPI_by_condition = Dict{String, Vector{Float64}}()
ERK_PrE_by_condition = Dict{String, Vector{Float64}}()

function mean_or_nan(values)
    return isempty(values) ? NaN : mean(values)
end

# Intersection of 30 normalized bins over the ERK fraction [0, 1].
function erk_overlap(epi, pre)
    if isempty(epi) || isempty(pre)
        return NaN
    end
    epi_bins = zeros(30)
    pre_bins = zeros(30)
    for value in epi
        epi_bins[clamp(floor(Int, value * 30) + 1, 1, 30)] += 1
    end
    for value in pre
        pre_bins[clamp(floor(Int, value * 30) + 1, 1, 30)] += 1
    end
    return sum(min.(epi_bins ./ length(epi), pre_bins ./ length(pre)))
end

for condition in conditions
    tots = collect(N_start:Nmax)
    FDPmat = zeros(N, length(tots))
    FEPImat = zeros(N, length(tots))
    FPREmat = zeros(N, length(tots))
    ERK_EPI = Float64[]
    ERK_PrE = Float64[]

    fates_name = condition == "timed" ? "fates.csv" : "fates_constant.csv"
    values_name = condition == "timed" ? "erk_values.csv" : "erk_values_constant.csv"
    fates_path = joinpath(save_dir, fates_name)
    values_path = joinpath(save_dir, values_name)

    open(fates_path, "w") do fates_io
        open(values_path, "w") do values_io
            println(fates_io, "embryo,Epi,PrE,ICM,Epi_mean_ERK,PrE_mean_ERK,ERK_overlap")
            println(values_io, "embryo,fate,ERK")

            for n = 1:N
                println(condition, " ", n)
                Random.seed!(base_seed + n - 1)
                biochemical_start = Ref{Float64}(NaN)
                timed = condition == "timed"
                model_at_time = function (v, dv, perceived_fgf, sim_time)
                    if isnan(biochemical_start[])
                        biochemical_start[] = sim_time
                    end
                    if timed
                        paper_time = simulation_to_paper_time(sim_time, biochemical_start[])
                        return tosenberger_rhs!(v, dv, perceived_fgf; time=paper_time)
                    end
                    return tosenberger_rhs!(v, dv, perceived_fgf)
                end

                @time _results = agentsimICM(model_at_time,
                                              ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF"
                                            , h=h
                                            , mh=mh
                                            , Fth=Fth
                                            , comext=comext
                                            , comKO=comKO
                                            , model_with_time=true)

                for (k, cell_count) in enumerate(tots)
                    idx = findfirst(>=(cell_count), _results.totals)
                    current_cells = _results.totals[idx]
                    epi = 0
                    pre = 0
                    for cell = 1:current_cells
                        fate = paper_fate(_results.vars[1][cell, idx],
                                          _results.vars[2][cell, idx])
                        epi += fate == 1
                        pre += fate == 2
                    end
                    FEPImat[n, k] = epi / current_cells
                    FPREmat[n, k] = pre / current_cells
                    FDPmat[n, k] = (current_cells - epi - pre) / current_cells
                end

                distribution = paper_erk_distributions(_results, Nmax)
                _ERK_EPI = distribution.Epi
                _ERK_PrE = distribution.PrE
                append!(ERK_EPI, _ERK_EPI)
                append!(ERK_PrE, _ERK_PrE)
                epi = length(_ERK_EPI)
                pre = length(_ERK_PrE)
                icm = Nmax - epi - pre
                println(fates_io, join((n, epi, pre, icm,
                                        mean_or_nan(_ERK_EPI), mean_or_nan(_ERK_PrE),
                                        erk_overlap(_ERK_EPI, _ERK_PrE)), ","))
                for erk in _ERK_EPI
                    println(values_io, n, ",Epi,", erk)
                end
                for erk in _ERK_PrE
                    println(values_io, n, ",PrE,", erk)
                end
            end
        end
    end

    ERK_EPI_by_condition[condition] = ERK_EPI
    ERK_PrE_by_condition[condition] = ERK_PrE

    ### ERK DISTRIBUTION ###
    PyPlot.matplotlib[:rc]("mathtext", fontset="dejavusans")
    PyPlot.matplotlib[:rc]("font", size=18)
    fig, ax = PyPlot.subplots(figsize=(5, 4))
    if length(ERK_PrE) > 1 && std(ERK_PrE) > 0
        kde_pre = kde(ERK_PrE)
        ax.plot(kde_pre.x, kde_pre.density, color=[0.8, 0, 0.8, 1.0], lw=5)
    end
    if !isempty(ERK_PrE)
        ax.hist(ERK_PrE, color=[0.9, 0, 0.9, 0.3], bins=30, density=true)
    end
    ax.set_yticks([])
    ax.set_xlabel("ERK")
    ax2 = PyPlot.twinx()
    if length(ERK_EPI) > 1 && std(ERK_EPI) > 0
        kde_epi = kde(ERK_EPI)
        ax2.plot(kde_epi.x, kde_epi.density, color=[0, 0.7, 0, 1.0], lw=5)
    end
    if !isempty(ERK_EPI)
        ax2.hist(ERK_EPI, color=[0, 0.8, 0, 0.3], bins=30, density=true)
    end
    ax2.set_yticks([])
    ax.set_xlim(0, 1)
    figure_name = condition == "timed" ? "erkdists.pdf" : "erkdists_constant.pdf"
    fig.savefig(joinpath(save_dir, figure_name))
    PyPlot.tight_layout()
    PyPlot.close()

    ### FATE PROGRESSION ###
    FDP = mean(FDPmat, dims=1)[:] .* 100
    FEPI = mean(FEPImat, dims=1)[:] .* 100
    FPRE = mean(FPREmat, dims=1)[:] .* 100
    FDPstd = std(FDPmat, dims=1)[:] .* 100
    FEPIstd = std(FEPImat, dims=1)[:] .* 100
    FPREstd = std(FPREmat, dims=1)[:] .* 100
    p = plot(tots, FDP, ribbon=FDPstd,
             color=RGBA(0.5, 0.5, 0.5, 0.3), label="ICM", linewidth=5,
             size=(800, 500), left_margin=12Plots.mm,
             bottom_margin=12Plots.mm, top_margin=12Plots.mm)
    plot!(p, tots, FEPI, ribbon=FEPIstd,
          color=RGBA(0.0, 0.8, 0.0, 0.3), label="Epi", linewidth=5)
    plot!(p, tots, FPRE, ribbon=FPREstd,
          color=RGBA(0.8, 0.0, 0.8), label="PrE", linewidth=5)
    ylabel!(p, "% of ICM")
    xlabel!(p, "cell number")
    ylims!(p, -1, 101)
    progression_name = condition == "timed" ? "fate_progression.pdf" :
                        "fate_progression_constant.pdf"
    savefig(p, joinpath(save_dir, progression_name))

    summary_name = condition == "timed" ? "summary.csv" : "summary_constant.csv"
    summary = (condition, N, mean(FEPImat[:, end]), mean(FPREmat[:, end]),
               mean(FDPmat[:, end]), mean_or_nan(ERK_EPI), mean_or_nan(ERK_PrE),
               erk_overlap(ERK_EPI, ERK_PrE))
    open(joinpath(save_dir, summary_name), "w") do io
        println(io, "condition,embryos,Epi_fraction,PrE_fraction,ICM_fraction,Epi_mean_ERK,PrE_mean_ERK,ERK_overlap")
        println(io, join(summary, ","))
    end
    println(join(summary, ","))
end

if compare_constant_f
    fig_compare, axes = PyPlot.subplots(1, 2, figsize=(10, 4))
    for (axis, condition) in zip(axes, ("timed", "constant"))
        epi = ERK_EPI_by_condition[condition]
        pre = ERK_PrE_by_condition[condition]
        if length(pre) > 1 && std(pre) > 0
            density = kde(pre)
            axis.plot(density.x, density.density, color=[0.8, 0, 0.8, 1.0], lw=5)
        end
        if !isempty(pre)
            axis.hist(pre, color=[0.9, 0, 0.9, 0.3], bins=30, density=true)
        end
        axis.set_yticks([])
        axis.set_xlabel("ERK")
        secondary = axis.twinx()
        if length(epi) > 1 && std(epi) > 0
            density = kde(epi)
            secondary.plot(density.x, density.density, color=[0, 0.7, 0, 1.0], lw=5)
        end
        if !isempty(epi)
            secondary.hist(epi, color=[0, 0.8, 0, 0.3], bins=30, density=true)
        end
        secondary.set_yticks([])
        axis.set_xlim(0, 1)
        axis.set_title(condition == "timed" ? "Published f(t)" : "Constant f(t)=1")
    end
    fig_compare.tight_layout()
    fig_compare.savefig(joinpath(save_dir, "erkdists_comparison.pdf"))
    PyPlot.close(fig_compare)
end
