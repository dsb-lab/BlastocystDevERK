cd(@__DIR__)
using Plots
gr()
Plots.GR.inline("pdf")
using KernelDensity
using Statistics
import PyPlot

include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")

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

### SIMULATION SETTINGS ###
N = 20
base_seed = 2017
h = 0.01
mh = 0.1
tmax = 50.0
times = collect(0:mh:tmax)

FDPmat = zeros(N, length(times))
FEPImat = zeros(N, length(times))
FPREmat = zeros(N, length(times))
ERK_EPI = Float64[]
ERK_PrE = Float64[]

# Intersection of 30 normalized ERK histogram bins over [0, 1], as in
# tosenberger_2017/figure.jl. This estimates overlap of observed samples.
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
        open(joinpath(save_dir, "gamma.csv"), "w") do gamma_io
            println(fates_io, "embryo,seed,Epi,PrE,ICM,Epi_fraction,PrE_fraction,ICM_fraction")
            println(values_io, "embryo,seed,cell,fate,ERK,NANOG,GATA6")
            println(gamma_io, "embryo,seed,cell,gamma")

            for n = 1:N
                println(n)
                seed = base_seed + n - 1
                @time results = bessonnard_simulation(seed; h=h, mh=mh, tmax=tmax)
                final = results.history[:, :, end]

                for cell in 1:number_of_cells
                    println(gamma_io, n, ",", seed, ",", cell, ",", results.gamma[cell])
                    fate = bessonnard_fate(final[1, cell], final[2, cell])
                    if fate == 1
                        push!(ERK_EPI, final[4, cell])
                        println(values_io, n, ",", seed, ",", cell, ",Epi,",
                                final[4, cell], ",", final[1, cell], ",", final[2, cell])
                    elseif fate == 2
                        push!(ERK_PrE, final[4, cell])
                        println(values_io, n, ",", seed, ",", cell, ",PrE,",
                                final[4, cell], ",", final[1, cell], ",", final[2, cell])
                    end
                end

                for step in eachindex(times)
                    epi = 0
                    pre = 0
                    for cell in 1:number_of_cells
                        fate = bessonnard_fate(results.history[1, cell, step],
                                               results.history[2, cell, step])
                        epi += fate == 1
                        pre += fate == 2
                    end
                    FEPImat[n, step] = epi / number_of_cells
                    FPREmat[n, step] = pre / number_of_cells
                    FDPmat[n, step] = (number_of_cells - epi - pre) / number_of_cells
                end

                epi = round(Int, FEPImat[n, end] * number_of_cells)
                pre = round(Int, FPREmat[n, end] * number_of_cells)
                icm = number_of_cells - epi - pre
                println(fates_io, join((n, seed, epi, pre, icm,
                                        FEPImat[n, end], FPREmat[n, end], FDPmat[n, end]), ","))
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
p = plot(times, FDP, ribbon=FDPstd,
         color=RGBA(0.5, 0.5, 0.5, 0.3), label="ICM", linewidth=5,
         size=(800, 500), left_margin=12Plots.mm,
         bottom_margin=12Plots.mm, top_margin=12Plots.mm)
plot!(p, times, FEPI, ribbon=FEPIstd,
      color=RGBA(0.0, 0.8, 0.0, 0.3), label="Epi", linewidth=5)
plot!(p, times, FPRE, ribbon=FPREstd,
      color=RGBA(0.8, 0.0, 0.8), label="PrE", linewidth=5)
ylabel!(p, "% of cells")
xlabel!(p, "time")
ylims!(p, -1, 101)
savefig(p, joinpath(save_dir, "fate_progression.pdf"))

summary = (N, mean(FEPImat[:, end]), mean(FPREmat[:, end]), mean(FDPmat[:, end]),
           length(ERK_EPI), mean(ERK_EPI), std(ERK_EPI), median(ERK_EPI),
           minimum(ERK_EPI), maximum(ERK_EPI),
           length(ERK_PrE), mean(ERK_PrE), std(ERK_PrE), median(ERK_PrE),
           minimum(ERK_PrE), maximum(ERK_PrE), erk_overlap(ERK_EPI, ERK_PrE))
open(joinpath(save_dir, "summary.csv"), "w") do io
    println(io, "embryos,Epi_fraction,PrE_fraction,ICM_fraction,Epi_cells,Epi_mean_ERK,Epi_sd_ERK,Epi_median_ERK,Epi_min_ERK,Epi_max_ERK,PrE_cells,PrE_mean_ERK,PrE_sd_ERK,PrE_median_ERK,PrE_min_ERK,PrE_max_ERK,ERK_overlap")
    println(io, join(summary, ","))
end
println(join(summary, ","))
