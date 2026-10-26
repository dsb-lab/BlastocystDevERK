cd(@__DIR__)
ENV["GKSwstype"] = "100"
using Plots
gr()
using KernelDensity
using Random
using Statistics
import PyPlot

cwd = pwd()
foldername = basename(cwd)
basepath = dirname(dirname(cwd))
save_dir = joinpath(basepath, "results", foldername, "tosenberger_2017_corrected")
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
include("../tosenberger_2017/constants/constants_mechanical.jl")
include("../tosenberger_2017/constants/constants_biochemical.jl")
include("../tosenberger_2017/utils/model_utils.jl")
include("../tosenberger_2017/utils/time_utils.jl")

### SIMULATION SETTINGS: same as tosenberger_2017/figure.jl ###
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
counts = zeros(Int, 3)
paper_end_times = Float64[]

# Intersection of 30 normalized bins spanning the ERK fraction [0, 1].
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

open(joinpath(save_dir, "fates.csv"), "w") do fates_io
    open(joinpath(save_dir, "erk_values.csv"), "w") do values_io
        println(fates_io, "embryo,seed,Epi,PrE,ICM,Epi_fraction,PrE_fraction,ICM_fraction,simulation_end,paper_end")
        println(values_io, "embryo,seed,cell,fate,ERK,NANOG,GATA6")

        for n = 1:N
            println(n)
            seed = base_seed + n - 1
            Random.seed!(seed)
            biochemical_start = Ref{Float64}(NaN)
            model_at_time = function (v, dv, perceived_fgf, sim_time)
                if isnan(biochemical_start[])
                    biochemical_start[] = sim_time
                end
                paper_time = simulation_to_paper_time(sim_time, biochemical_start[])
                return tosenberger_rhs!(v, dv, perceived_fgf; time=paper_time)
            end

            @time results = agentsimICM(model_at_time,
                                        ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF"
                                      , h=h
                                      , mh=mh
                                      , Fth=Fth
                                      , comext=comext
                                      , comKO=comKO
                                      , model_with_time=true)

            for (k, cell_count) in enumerate(tots)
                idx = findfirst(>=(cell_count), results.totals)
                current_cells = results.totals[idx]
                epi = 0
                pre = 0
                for cell = 1:current_cells
                    fate = paper_fate(results.vars[1][cell, idx],
                                      results.vars[2][cell, idx])
                    epi += fate == 1
                    pre += fate == 2
                end
                FEPImat[n, k] = epi / current_cells
                FPREmat[n, k] = pre / current_cells
                FDPmat[n, k] = (current_cells - epi - pre) / current_cells
            end

            idx = findfirst(>=(Nmax), results.totals)
            current_cells = results.totals[idx]
            epi = 0
            pre = 0
            for cell = 1:current_cells
                nanog = results.vars[1][cell, idx]
                gata6 = results.vars[2][cell, idx]
                erk = results.vars[4][cell, idx]
                fate = paper_fate(nanog, gata6)
                if fate == 1
                    epi += 1
                    push!(ERK_EPI, erk)
                    println(values_io, n, ",", seed, ",", cell, ",Epi,", erk, ",", nanog, ",", gata6)
                elseif fate == 2
                    pre += 1
                    push!(ERK_PrE, erk)
                    println(values_io, n, ",", seed, ",", cell, ",PrE,", erk, ",", nanog, ",", gata6)
                end
            end
            icm = current_cells - epi - pre
            counts .+= (epi, pre, icm)
            paper_end = simulation_to_paper_time(results.times[idx], biochemical_start[])
            push!(paper_end_times, paper_end)
            println(fates_io, join((n, seed, epi, pre, icm,
                                    epi / current_cells, pre / current_cells, icm / current_cells,
                                    results.times[idx], paper_end), ","))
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
    ax.hist(ERK_PrE, color=[0.9, 0.0, 0.9, 0.3], bins=30, density=true)
end
ax.set_yticks([])
ax.set_xlabel("ERK")
ax2 = PyPlot.twinx()
if length(ERK_EPI) > 1 && std(ERK_EPI) > 0
    kde_epi = kde(ERK_EPI)
    ax2.plot(kde_epi.x, kde_epi.density, color=[0.0, 0.7, 0.0, 1.0], lw=5)
end
if !isempty(ERK_EPI)
    ax2.hist(ERK_EPI, color=[0.0, 0.8, 0.0, 0.3], bins=30, density=true)
end
ax2.set_yticks([])
ax.set_xlim(0, 1)
fig.tight_layout()
fig.savefig(joinpath(save_dir, "erkdists.pdf"))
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

open(joinpath(save_dir, "summary.csv"), "w") do io
    println(io, "embryos,Epi_fraction,PrE_fraction,ICM_fraction,Epi_n,Epi_mean_ERK,Epi_sd_ERK,Epi_median_ERK,Epi_min_ERK,Epi_max_ERK,PrE_n,PrE_mean_ERK,PrE_sd_ERK,PrE_median_ERK,PrE_min_ERK,PrE_max_ERK,ERK_overlap,paper_end_mean,paper_end_min,paper_end_max")
    println(io, join((N, (counts ./ sum(counts))..., length(ERK_EPI),
                      mean(ERK_EPI), std(ERK_EPI), median(ERK_EPI), minimum(ERK_EPI), maximum(ERK_EPI),
                      length(ERK_PrE), mean(ERK_PrE), std(ERK_PrE), median(ERK_PrE), minimum(ERK_PrE), maximum(ERK_PrE),
                      erk_overlap(ERK_EPI, ERK_PrE), mean(paper_end_times),
                      minimum(paper_end_times), maximum(paper_end_times)), ","))
end
println("Counts: ", counts, "; ERK overlap: ", erk_overlap(ERK_EPI, ERK_PrE))
