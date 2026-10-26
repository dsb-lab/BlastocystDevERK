cd(@__DIR__)
using Plots
gr()
Plots.GR.inline("pdf")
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

### SIMULATION SETTINGS ###
N = 20
base_seed = 2017
h = 0.001
mh = 0.5
Fth = Inf
comext = 0.0
comKO = false

tots = collect(N_start:Nmax)
FDPmat = zeros(N, length(tots))
FEPImat = zeros(N, length(tots))
FPREmat = zeros(N, length(tots))
ERK_EPI = Float64[]
ERK_PrE = Float64[]

# Same 30-bin overlap estimate used by tosenberger_2017/figure.jl.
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

fates_path = joinpath(save_dir, "fates.csv")
values_path = joinpath(save_dir, "erk_values.csv")
open(fates_path, "w") do fates_io
    open(values_path, "w") do values_io
        println(fates_io, "embryo,Epi,PrE,ICM,Epi_mean_ERK,PrE_mean_ERK,ERK_overlap")
        println(values_io, "embryo,fate,ERK")

        for n = 1:N
            println(n)
            Random.seed!(base_seed + n - 1)
            @time _results = agentsimICM( bessonnard_model,
                                          ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF"
                                        , h=h
                                        , mh=mh
                                        , Fth=Fth
                                        , comext=comext
                                        , comKO=comKO)

            for (k, cell_count) in enumerate(tots)
                idx = findfirst(>=(cell_count), _results.totals)
                current_cells = _results.totals[idx]
                epi = 0
                pre = 0
                for cell = 1:current_cells
                    fate = bessonnard_fate(_results.vars[1][cell, idx],
                                           _results.vars[2][cell, idx])
                    epi += fate == 1
                    pre += fate == 2
                end
                FEPImat[n, k] = epi / current_cells
                FPREmat[n, k] = pre / current_cells
                FDPmat[n, k] = (current_cells - epi - pre) / current_cells
            end

            distribution = bessonnard_erk_distributions(_results, Nmax)
            _ERK_EPI = distribution.Epi
            _ERK_PrE = distribution.PrE
            append!(ERK_EPI, _ERK_EPI)
            append!(ERK_PrE, _ERK_PrE)
            epi = length(_ERK_EPI)
            pre = length(_ERK_PrE)
            icm = Nmax - epi - pre
            epi_mean = isempty(_ERK_EPI) ? NaN : mean(_ERK_EPI)
            pre_mean = isempty(_ERK_PrE) ? NaN : mean(_ERK_PrE)
            println(fates_io, join((n, epi, pre, icm, epi_mean, pre_mean,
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
fig.savefig(joinpath(save_dir, "erkdists.pdf"))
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
savefig(p, joinpath(save_dir, "fate_progression.pdf"))

summary = ("bessonnard", N, mean(FEPImat[:, end]), mean(FPREmat[:, end]),
           mean(FDPmat[:, end]),
           isempty(ERK_EPI) ? NaN : mean(ERK_EPI),
           isempty(ERK_PrE) ? NaN : mean(ERK_PrE),
           erk_overlap(ERK_EPI, ERK_PrE), length(ERK_EPI), length(ERK_PrE))
open(joinpath(save_dir, "summary.csv"), "w") do io
    println(io, "condition,embryos,Epi_fraction,PrE_fraction,ICM_fraction,Epi_mean_ERK,PrE_mean_ERK,ERK_overlap,Epi_cells,PrE_cells")
    println(io, join(summary, ","))
end
println(join(summary, ","))
