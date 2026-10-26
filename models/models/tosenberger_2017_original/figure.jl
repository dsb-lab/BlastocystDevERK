cd(@__DIR__)
ENV["GKSwstype"] = "100"
using Plots
gr()
using KernelDensity
using Random
using Statistics
import PyPlot

include("constants/constants_biochemical.jl")
include("constants/constants_mechanical.jl")
include("utils/model_utils.jl")
include("utils/simulation_utils.jl")

cwd = pwd()
foldername = basename(cwd)
basepath = dirname(dirname(cwd))

### SIMULATION SETTINGS ###
N = 20
base_seed = 2017
h = 0.001
mh = 0.2

# The 20- and 100-embryo runs have separate outputs; existing results stay intact.
save_dir = joinpath(basepath, "results", foldername, "embryos_$N")
mkpath(save_dir)

plot_font = "DejaVu Sans"
default(fontfamily=plot_font,
        linewidth=3, label=nothing, grid=false,
        xtickfont=font(18),
        ytickfont=font(18),
        guidefont=font(18),
        titlefont=font(18),
        legendfontsize=16)

times = collect(0:mh:final_time)
FDPmat = zeros(N, length(times))
FEPImat = zeros(N, length(times))
FPREmat = zeros(N, length(times))
LOWmat = zeros(N, length(times))
ERK_ICM = Float64[]
ERK_EPI = Float64[]
ERK_PrE = Float64[]
counts = zeros(Int, N, 3)

function value_or_nan(operation, values)
    return isempty(values) ? NaN : operation(values)
end

# Same 30-bin [0,1] estimator used for Bessonnard and hybrid Tosenberger.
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

open(joinpath(save_dir, "cells.csv"), "w") do cells_io
    open(joinpath(save_dir, "fates.csv"), "w") do fates_io
        open(joinpath(save_dir, "division_events.csv"), "w") do divisions_io
            println(cells_io, "embryo,seed,cell,origin,birth_time,NANOG,GATA6,FGFR2,ERK,secreted_FGF4,perceived_FGF4,gamma,fate,display_state")
            println(fates_io, "embryo,seed,Epi,PrE,ICM,Epi_fraction,PrE_fraction,ICM_fraction,In1_Epi,In1_PrE,In1_ICM,In2_Epi,In2_PrE,In2_ICM")
            println(divisions_io, "embryo,seed,time,parent,daughter,origin,wave")

            for n = 1:N
                println(n)
                seed = base_seed + n - 1
                @time results = tosenberger_original_simulation(seed; h=h, mh=mh)
                results.totals[end] == final_cell_count || error("wrong endpoint population")

                for step in eachindex(times)
                    active = results.totals[step]
                    fates = results.fates[1:active, step]
                    FDPmat[n, step] = count(==(0), fates) / active
                    FEPImat[n, step] = count(==(1), fates) / active
                    FPREmat[n, step] = count(==(2), fates) / active
                    LOWmat[n, step] = count(==(3), results.display[1:active, step]) / active
                end

                by_origin = zeros(Int, 2, 3)
                for cell in 1:final_cell_count
                    fate = results.fates[cell, end]
                    cell_origin = results.origin[cell]
                    counts[n, fate + 1] += 1
                    by_origin[cell_origin, fate + 1] += 1
                    erk = results.history[4, cell, end]
                    if fate == 0
                        push!(ERK_ICM, erk)
                    elseif fate == 1
                        push!(ERK_EPI, erk)
                    else
                        push!(ERK_PrE, erk)
                    end
                    println(cells_io, join((n, seed, cell,
                                            cell_origin == 1 ? "In1" : "In2",
                                            results.birth_times[cell],
                                            results.history[1, cell, end],
                                            results.history[2, cell, end],
                                            results.history[5, cell, end],
                                            erk,
                                            results.history[3, cell, end],
                                            results.perceived[cell, end],
                                            results.gamma[cell],
                                            fate == 0 ? "ICM" : fate == 1 ? "Epi" : "PrE",
                                            results.display[cell, end] == 3 ? "low" : "mature"), ","))
                end
                println(fates_io, join((n, seed, counts[n, 2], counts[n, 3], counts[n, 1],
                                        counts[n, 2] / final_cell_count,
                                        counts[n, 3] / final_cell_count,
                                        counts[n, 1] / final_cell_count,
                                        by_origin[1, 2], by_origin[1, 3], by_origin[1, 1],
                                        by_origin[2, 2], by_origin[2, 3], by_origin[2, 1]), ","))
                for event in results.divisions
                    println(divisions_io, join((n, seed, event.time, event.parent,
                                                event.daughter,
                                                event.origin == 1 ? "In1" : "In2",
                                                event.wave), ","))
                end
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
    ax.plot(kde_pre.x, kde_pre.density, color=[0.8, 0.0, 0.8, 1.0], lw=5)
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
PyPlot.close(fig)

### FATE PROGRESSION ###
FDP = mean(FDPmat, dims=1)[:] .* 100
FEPI = mean(FEPImat, dims=1)[:] .* 100
FPRE = mean(FPREmat, dims=1)[:] .* 100
LOW = mean(LOWmat, dims=1)[:] .* 100
FDPstd = std(FDPmat, dims=1)[:] .* 100
FEPIstd = std(FEPImat, dims=1)[:] .* 100
FPREstd = std(FPREmat, dims=1)[:] .* 100
p = plot(times, FDP, ribbon=FDPstd,
         color=RGBA(0.5, 0.5, 0.5, 0.3), label="ICM", linewidth=5,
         size=(800, 500), left_margin=12Plots.mm,
         bottom_margin=12Plots.mm, top_margin=12Plots.mm)
plot!(p, times, FEPI, ribbon=FEPIstd,
      color=RGBA(0.0, 0.8, 0.0, 0.3), label="Epi", linewidth=5)
plot!(p, times, FPRE, ribbon=FPREstd,
      color=RGBA(0.8, 0.0, 0.8), label="PrE", linewidth=5)
plot!(p, times, LOW, color=RGBA(0.7, 0.7, 0.7, 0.8), linestyle=:dash,
      label="low-expression subset", linewidth=2)
ylabel!(p, "% of current cells")
xlabel!(p, "time (a.u.)")
ylims!(p, -1, 101)
savefig(p, joinpath(save_dir, "fate_progression.pdf"))

open(joinpath(save_dir, "fate_progression.csv"), "w") do io
    println(io, "time,ICM_mean,ICM_sd,Epi_mean,Epi_sd,PrE_mean,PrE_sd,low_expression_mean")
    for step in eachindex(times)
        println(io, join((times[step], FDP[step], FDPstd[step], FEPI[step],
                          FEPIstd[step], FPRE[step], FPREstd[step], LOW[step]), ","))
    end
end

open(joinpath(save_dir, "summary.csv"), "w") do io
    println(io, "embryos,Epi_fraction,Epi_fraction_sd,PrE_fraction,PrE_fraction_sd,ICM_fraction,ICM_fraction_sd,Epi_n,Epi_mean_ERK,Epi_sd_ERK,Epi_median_ERK,Epi_min_ERK,Epi_max_ERK,PrE_n,PrE_mean_ERK,PrE_sd_ERK,PrE_median_ERK,PrE_min_ERK,PrE_max_ERK,ICM_n,ICM_mean_ERK,ERK_overlap")
    println(io, join((N, mean(FEPImat[:, end]), std(FEPImat[:, end]),
                      mean(FPREmat[:, end]), std(FPREmat[:, end]),
                      mean(FDPmat[:, end]), std(FDPmat[:, end]),
                      length(ERK_EPI), value_or_nan(mean, ERK_EPI),
                      value_or_nan(std, ERK_EPI), value_or_nan(median, ERK_EPI),
                      value_or_nan(minimum, ERK_EPI), value_or_nan(maximum, ERK_EPI),
                      length(ERK_PrE), value_or_nan(mean, ERK_PrE),
                      value_or_nan(std, ERK_PrE), value_or_nan(median, ERK_PrE),
                      value_or_nan(minimum, ERK_PrE), value_or_nan(maximum, ERK_PrE),
                      length(ERK_ICM), value_or_nan(mean, ERK_ICM),
                      erk_overlap(ERK_EPI, ERK_PrE)), ","))
end
println("Final counts (ICM, Epi, PrE): ", vec(sum(counts, dims=1)))
println("ERK overlap: ", erk_overlap(ERK_EPI, ERK_PrE))
