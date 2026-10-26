cd(@__DIR__)
using Statistics

include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")

save_dir = joinpath(dirname(dirname(pwd())), "results", basename(pwd()),
                    "classification_sensitivity")
mkpath(save_dir)

### SIMULATION SETTINGS ###
N = 20
base_seed = 2017
h = 0.01
mh = 0.1
tmax = 50.0

# Reference attractors of the published biochemical equations for a single
# cell at fixed perceived FGF4 = 0.06 and gamma = 0. This fixed input is a
# declared comparison condition, not a change to the 25-cell simulation.
function fixed_fgf_attractor(initial; input_fgf=0.06, step=0.02, duration=300.0)
    states = repeat(reshape(collect(Float64, initial), 5, 1), 1, number_of_cells)
    states[3, :] .= input_fgf
    gamma = zeros(number_of_cells)
    neighbors = bessonnard_neighbors()
    k1 = similar(states)
    k2 = similar(states)
    k3 = similar(states)
    k4 = similar(states)
    intermediate = similar(states)
    for _ in 1:round(Int, duration / step)
        bessonnard_rhs!(k1, states, gamma, neighbors)
        @. intermediate = states + step * k1 / 2
        intermediate[3, :] .= input_fgf
        bessonnard_rhs!(k2, intermediate, gamma, neighbors)
        @. intermediate = states + step * k2 / 2
        intermediate[3, :] .= input_fgf
        bessonnard_rhs!(k3, intermediate, gamma, neighbors)
        @. intermediate = states + step * k3
        intermediate[3, :] .= input_fgf
        bessonnard_rhs!(k4, intermediate, gamma, neighbors)
        @. states = states + step * (k1 + 2k2 + 2k3 + k4) / 6
        states[3, :] .= input_fgf
    end
    bessonnard_rhs!(k1, states, gamma, neighbors)
    maximum(abs.((k1[1, 1], k1[2, 1], k1[4, 1], k1[5, 1]))) < 1e-6 ||
        error("fixed-input reference state did not converge")
    return (states[1, 1], states[2, 1])
end

references = (fixed_fgf_attractor([1.4, 1.1, 0.06, 0.2, 2.0]),
              fixed_fgf_attractor([2.0, 0.01, 0.06, 0.05, 0.5]),
              fixed_fgf_attractor([0.01, 2.0, 0.06, 0.6, 3.0]))
println("Reference states (ICM, Epi, PrE): ", references)

function nearest_fate(nanog, gata6)
    distances = [(nanog - ref[1])^2 + (gata6 - ref[2])^2 for ref in references]
    return argmin(distances) - 1
end

function tenfold_fate(nanog, gata6)
    if nanog >= 10gata6 && nanog >= 1
        return 1
    elseif gata6 >= 10nanog && gata6 >= 1
        return 2
    end
    return 0
end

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

fate_names = ("ICM", "Epi", "PrE")
methods = ("baseline", "nearest_fixed_FGF_attractor", "tenfold_ratio")
classifiers = (bessonnard_fate, nearest_fate, tenfold_fate)
counts = zeros(Int, N, 3, length(methods))
erk = [[Float64[] for fate in 1:3] for method in methods]

open(joinpath(save_dir, "endpoints.csv"), "w") do cells_io
    open(joinpath(save_dir, "fates_by_embryo.csv"), "w") do fates_io
        println(cells_io, "embryo,seed,cell,NANOG,GATA6,FGFR2,ERK,secreted_FGF4,perceived_FGF4,gamma,baseline_fate,nearest_attractor_fate,tenfold_fate")
        println(fates_io, "embryo,seed,method,Epi,PrE,ICM,Epi_fraction,PrE_fraction,ICM_fraction")
        for n in 1:N
            println(n)
            seed = base_seed + n - 1
            @time results = bessonnard_simulation(seed; h=h, mh=mh, tmax=tmax)
            final = results.history[:, :, end]
            for cell in 1:number_of_cells
                nanog = final[1, cell]
                gata6 = final[2, cell]
                fs = final[3, cell]
                fgfr2 = final[5, cell]
                fp = (1 + results.gamma[cell]) *
                     (fs + sum(final[3, results.neighbors[j, cell]] for j in 1:4)) / 5
                labels = ntuple(method -> classifiers[method](nanog, gata6), length(methods))
                for method in eachindex(methods)
                    fate = labels[method]
                    counts[n, fate + 1, method] += 1
                    push!(erk[method][fate + 1], final[4, cell])
                end
                println(cells_io, join((n, seed, cell, nanog, gata6, fgfr2,
                                        final[4, cell], fs, fp, results.gamma[cell],
                                        (fate_names[label + 1] for label in labels)...), ","))
            end
            for method in eachindex(methods)
                icm, epi, pre = counts[n, :, method]
                println(fates_io, join((n, seed, methods[method], epi, pre, icm,
                                        epi / number_of_cells, pre / number_of_cells,
                                        icm / number_of_cells), ","))
            end
        end
    end
end

open(joinpath(save_dir, "reference_attractors.csv"), "w") do io
    println(io, "state,fixed_perceived_FGF4,NANOG,GATA6")
    for fate in 1:3
        println(io, join((fate_names[fate], 0.06, references[fate]...), ","))
    end
end

open(joinpath(save_dir, "summary.csv"), "w") do io
    println(io, "method,embryos,Epi_fraction,Epi_fraction_sd,PrE_fraction,PrE_fraction_sd,ICM_fraction,ICM_fraction_sd,Epi_n,Epi_mean_ERK,Epi_sd_ERK,Epi_min_ERK,Epi_max_ERK,PrE_n,PrE_mean_ERK,PrE_sd_ERK,PrE_min_ERK,PrE_max_ERK,ICM_n,ICM_mean_ERK,ERK_overlap")
    for method in eachindex(methods)
        icm, epi, pre = erk[method]
        println(io, join((methods[method], N,
                          mean(counts[:, 2, method]) / number_of_cells,
                          std(counts[:, 2, method]) / number_of_cells,
                          mean(counts[:, 3, method]) / number_of_cells,
                          std(counts[:, 3, method]) / number_of_cells,
                          mean(counts[:, 1, method]) / number_of_cells,
                          std(counts[:, 1, method]) / number_of_cells,
                          length(epi), mean(epi), std(epi), minimum(epi), maximum(epi),
                          length(pre), mean(pre), std(pre), minimum(pre), maximum(pre),
                          length(icm), mean(icm), erk_overlap(epi, pre)), ","))
    end
end
