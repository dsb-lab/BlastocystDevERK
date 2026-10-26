cd(@__DIR__)
using Random
using Statistics
using KernelDensity
import PyPlot

# Analysis only: read the endpoints already produced by classification_sensitivity.jl.
input_path = joinpath(dirname(dirname(pwd())), "results", basename(pwd()),
                      "classification_sensitivity", "endpoints.csv")
save_dir = joinpath(dirname(dirname(pwd())), "results", basename(pwd()),
                    "kmeans_sensitivity")
mkpath(save_dir)

rows = [split(line, ',') for line in readlines(input_path)[2:end]]
length(rows) == 500 || error("Expected 20 embryos × 25 endpoint cells")
embryos = parse.(Int, getindex.(rows, 1))
seeds = parse.(Int, getindex.(rows, 2))
cells = parse.(Int, getindex.(rows, 3))
nanog = parse.(Float64, getindex.(rows, 4))
gata6 = parse.(Float64, getindex.(rows, 5))
erk = parse.(Float64, getindex.(rows, 7))
points = hcat(nanog, gata6)
fate_code = Dict("ICM" => 0, "Epi" => 1, "PrE" => 2)
fate_name = ("ICM", "Epi", "PrE")
baseline = [fate_code[row[11]] for row in rows]
attractor = [fate_code[row[12]] for row in rows]
ratio = [fate_code[row[13]] for row in rows]

### K-MEANS SETTINGS ###
initializations = 100
base_seed = 2017
max_iterations = 500
centroid_tolerance = 1e-10

function squared_distance(point, center)
    return (point[1] - center[1])^2 + (point[2] - center[2])^2
end

# Arthur–Vassilvitskii k-means++ initialization, followed by Lloyd updates.
# This is not the Hartigan–Wong algorithm used for experimental data in the paper.
function initial_centers(points, k, rng)
    n = size(points, 1)
    centers = zeros(k, 2)
    centers[1, :] .= points[rand(rng, 1:n), :]
    distances = fill(Inf, n)
    for cluster in 2:k
        for i in 1:n
            distances[i] = min(distances[i],
                               squared_distance(@view(points[i, :]),
                                                @view(centers[cluster - 1, :])))
        end
        threshold = rand(rng) * sum(distances)
        chosen = findfirst(>=(threshold), cumsum(distances))
        centers[cluster, :] .= points[something(chosen, n), :]
    end
    return centers
end

function lloyd_kmeans(points, k, seed)
    centers = initial_centers(points, k, MersenneTwister(seed))
    labels = zeros(Int, size(points, 1))
    errors = zeros(size(points, 1))
    for iteration in 1:max_iterations
        previous = copy(labels)
        for i in eachindex(labels)
            distances = [squared_distance(@view(points[i, :]),
                                          @view(centers[c, :])) for c in 1:k]
            labels[i] = argmin(distances)
            errors[i] = distances[labels[i]]
        end
        new_centers = zeros(k, 2)
        counts = zeros(Int, k)
        for i in eachindex(labels)
            new_centers[labels[i], :] .+= points[i, :]
            counts[labels[i]] += 1
        end
        # Reassign a poorly represented point if a cluster becomes empty.
        for empty in findall(==(0), counts)
            candidates = [i for i in eachindex(labels) if counts[labels[i]] > 1]
            replacement = candidates[argmax(errors[candidates])]
            old = labels[replacement]
            new_centers[old, :] .-= points[replacement, :]
            counts[old] -= 1
            labels[replacement] = empty
            new_centers[empty, :] .= points[replacement, :]
            counts[empty] = 1
        end
        for cluster in 1:k
            new_centers[cluster, :] ./= counts[cluster]
        end
        shift = maximum(abs.(new_centers .- centers))
        centers .= new_centers
        if labels == previous || shift <= centroid_tolerance
            objective = sum(squared_distance(@view(points[i, :]),
                                             @view(centers[labels[i], :]))
                            for i in eachindex(labels))
            return (centers=copy(centers), labels=copy(labels),
                    objective=objective, iterations=iteration, converged=true)
        end
    end
    objective = sum(squared_distance(@view(points[i, :]),
                                     @view(centers[labels[i], :]))
                    for i in eachindex(labels))
    return (centers=copy(centers), labels=copy(labels),
            objective=objective, iterations=max_iterations, converged=false)
end

function adjusted_rand(first, second, k)
    contingency = zeros(Int, k, k)
    for i in eachindex(first)
        contingency[first[i], second[i]] += 1
    end
    pairs(n) = n * (n - 1) / 2
    observed = sum(pairs, contingency)
    first_pairs = sum(pairs, sum(contingency, dims=2))
    second_pairs = sum(pairs, sum(contingency, dims=1))
    expected = first_pairs * second_pairs / pairs(length(first))
    scale = (first_pairs + second_pairs) / 2 - expected
    return scale == 0 ? 1.0 : (observed - expected) / scale
end

fits = Dict{Int, Any}()
open(joinpath(save_dir, "initialization_stability.csv"), "w") do io
    println(io, "k,initialization_seed,objective,iterations,converged,adjusted_rand_vs_best,same_partition_as_best")
    for k in 3:5
        trials = [lloyd_kmeans(points, k, base_seed + 1000k + trial - 1)
                  for trial in 1:initializations]
        best = trials[argmin(getproperty.(trials, :objective))]
        best.converged || error("Best k=$k clustering did not converge")
        fits[k] = best
        for trial in 1:initializations
            ari = adjusted_rand(trials[trial].labels, best.labels, k)
            println(io, join((k, base_seed + 1000k + trial - 1,
                              trials[trial].objective, trials[trial].iterations,
                              trials[trial].converged, ari, isapprox(ari, 1.0; atol=1e-12)), ","))
        end
        println("k=", k, " best objective=", best.objective,
                " exact best partition=", count(trial ->
                isapprox(adjusted_rand(trial.labels, best.labels, k), 1.0; atol=1e-12), trials),
                "/", initializations)
    end
end

# The three-cluster fate mapping is defined by centroid expression patterns,
# independent of the published proportions.
three = fits[3]
scores = three.centers[:, 1] .- three.centers[:, 2]
epi_cluster = argmax(scores)
pre_cluster = argmin(scores)
icm_cluster = only(setdiff(1:3, (epi_cluster, pre_cluster)))
epi_center = three.centers[epi_cluster, :]
pre_center = three.centers[pre_cluster, :]
icm_center = three.centers[icm_cluster, :]
interpretable = epi_center[1] > 1.5 && epi_center[2] < 0.5 &&
                pre_center[2] > 1.5 && pre_center[1] < 0.5 &&
                icm_center[1] > 0.5 && icm_center[2] > 0.5
interpretable || error("Three centroids do not unambiguously represent Epi, PrE and ICM")
three_map = Dict(icm_cluster => 0, epi_cluster => 1, pre_cluster => 2)
k3_fates = [three_map[cluster] for cluster in three.labels]

# Exploratory 4/5-cluster mappings require each centroid to have a clear
# expression pattern. Distinct coexpressing clusters remain separate in the
# cluster files but can be grouped as ICM for a fate-level sensitivity check.
function centroid_fate(center)
    n, g = center
    if n > 1.5 && g < 0.5
        return 1
    elseif g > 1.5 && n < 0.5
        return 2
    elseif n > 0.5 && g > 0.5
        return 0
    end
    return nothing
end

function exploratory_mapping(centers)
    choices = [centroid_fate(@view centers[c, :]) for c in axes(centers, 1)]
    any(isnothing, choices) && return nothing
    count(==(1), choices) == 1 || return nothing
    count(==(2), choices) == 1 || return nothing
    return Int[choice for choice in choices]
end

four_map = exploratory_mapping(fits[4].centers)
five_map = exploratory_mapping(fits[5].centers)
isnothing(four_map) && error("k=4 centroids do not support a unique fate mapping")
isnothing(five_map) && error("k=5 centroids do not support a unique fate mapping")
k4_fates = [four_map[cluster] for cluster in fits[4].labels]
k5_fates = [five_map[cluster] for cluster in fits[5].labels]

open(joinpath(save_dir, "mapped_initialization_stability.csv"), "w") do io
    println(io, "k,initialization_seed,centroids_interpretable,fate_labels_changed_from_best")
    for (k, best_fates) in ((4, k4_fates), (5, k5_fates))
        for trial in 1:initializations
            trial_fit = lloyd_kmeans(points, k, base_seed + 1000k + trial - 1)
            mapping = exploratory_mapping(trial_fit.centers)
            changes = isnothing(mapping) ? "undefined" :
                      count(i -> mapping[trial_fit.labels[i]] != best_fates[i],
                            eachindex(best_fates))
            println(io, join((k, base_seed + 1000k + trial - 1,
                              !isnothing(mapping), changes), ","))
        end
    end
end

open(joinpath(save_dir, "centroids.csv"), "w") do io
    println(io, "k,cluster,NANOG,GATA6,cell_count,biological_interpretation")
    for k in 3:5
        fit = fits[k]
        for cluster in 1:k
            interpretation = k == 3 ? fate_name[three_map[cluster] + 1] :
                             k == 4 ? fate_name[four_map[cluster] + 1] :
                                      fate_name[five_map[cluster] + 1]
            println(io, join((k, cluster, fit.centers[cluster, 1],
                              fit.centers[cluster, 2], count(==(cluster), fit.labels),
                              interpretation), ","))
        end
    end
end

open(joinpath(save_dir, "cell_assignments.csv"), "w") do io
    println(io, "embryo,seed,cell,NANOG,GATA6,ERK,baseline_fate,nearest_attractor_fate,tenfold_fate,k3_cluster,k3_fate,k4_cluster,k4_fate,k5_cluster,k5_fate")
    for i in eachindex(rows)
        println(io, join((embryos[i], seeds[i], cells[i], nanog[i], gata6[i], erk[i],
                          fate_name[baseline[i] + 1], fate_name[attractor[i] + 1],
                          fate_name[ratio[i] + 1], three.labels[i],
                          fate_name[k3_fates[i] + 1], fits[4].labels[i],
                          fate_name[k4_fates[i] + 1], fits[5].labels[i],
                          fate_name[k5_fates[i] + 1]), ","))
    end
end

methods = ("absolute_thresholds", "nearest_attractor", "tenfold_ratio",
           "kmeans_k3", "kmeans_k4_exploratory", "kmeans_k5_exploratory")
all_labels = (baseline, attractor, ratio, k3_fates, k4_fates, k5_fates)
function erk_overlap(epi, pre)
    bins_epi = zeros(30)
    bins_pre = zeros(30)
    for value in epi
        bins_epi[clamp(floor(Int, 30value) + 1, 1, 30)] += 1
    end
    for value in pre
        bins_pre[clamp(floor(Int, 30value) + 1, 1, 30)] += 1
    end
    return sum(min.(bins_epi ./ length(epi), bins_pre ./ length(pre)))
end

open(joinpath(save_dir, "fates_by_embryo.csv"), "w") do io
    println(io, "method,embryo,seed,Epi,PrE,ICM,Epi_fraction,PrE_fraction,ICM_fraction")
    for (method, labels) in zip(methods, all_labels), embryo in 1:20
        selected = findall(==(embryo), embryos)
        counts = [count(==(fate), labels[selected]) for fate in 0:2]
        println(io, join((method, embryo, seeds[first(selected)], counts[2],
                          counts[3], counts[1], counts[2] / 25,
                          counts[3] / 25, counts[1] / 25), ","))
    end
end

open(joinpath(save_dir, "method_summary.csv"), "w") do io
    println(io, "method,embryos,total_cells,Epi_fraction,Epi_fraction_sd,PrE_fraction,PrE_fraction_sd,ICM_fraction,ICM_fraction_sd,Epi_n,Epi_mean_ERK,Epi_median_ERK,Epi_sd_ERK,Epi_min_ERK,Epi_max_ERK,PrE_n,PrE_mean_ERK,PrE_median_ERK,PrE_sd_ERK,PrE_min_ERK,PrE_max_ERK,ERK_overlap,ERK_ranges_disjoint")
    for (method, labels) in zip(methods, all_labels)
        embryo_fractions = zeros(20, 3)
        for embryo in 1:20, fate in 0:2
            selected = findall(==(embryo), embryos)
            embryo_fractions[embryo, fate + 1] = count(==(fate), labels[selected]) / 25
        end
        epi = erk[findall(==(1), labels)]
        pre = erk[findall(==(2), labels)]
        println(io, join((method, 20, length(labels),
                          mean(embryo_fractions[:, 2]), std(embryo_fractions[:, 2]),
                          mean(embryo_fractions[:, 3]), std(embryo_fractions[:, 3]),
                          mean(embryo_fractions[:, 1]), std(embryo_fractions[:, 1]),
                          length(epi), mean(epi), median(epi), std(epi),
                          minimum(epi), maximum(epi),
                          length(pre), mean(pre), median(pre), std(pre),
                          minimum(pre), maximum(pre), erk_overlap(epi, pre),
                          maximum(epi) < minimum(pre) || maximum(pre) < minimum(epi)), ","))
    end
end

open(joinpath(save_dir, "classification_changes.csv"), "w") do io
    println(io, "embryo,seed,cell,from_method,to_method,from_fate,to_fate")
    for first_method in 1:length(methods)-1, second_method in first_method+1:length(methods)
        first = all_labels[first_method]
        second = all_labels[second_method]
        for i in eachindex(rows)
            first[i] == second[i] && continue
            println(io, join((embryos[i], seeds[i], cells[i], methods[first_method],
                              methods[second_method], fate_name[first[i] + 1],
                              fate_name[second[i] + 1]), ","))
        end
    end
end

open(joinpath(save_dir, "classification_changes_summary.csv"), "w") do io
    println(io, "from_method,to_method,changed_cells,total_cells")
    for first_method in 1:length(methods)-1, second_method in first_method+1:length(methods)
        changed = count(i -> all_labels[first_method][i] != all_labels[second_method][i],
                        eachindex(rows))
        println(io, join((methods[first_method], methods[second_method],
                          changed, length(rows)), ","))
    end
end

### FIGURES ###
PyPlot.matplotlib[:rc]("font", size=18)
cluster_colors = Dict(3 => ([0.5, 0.5, 0.5], [0.0, 0.8, 0.0], [0.8, 0.0, 0.8]),
                      4 => ([0.0, 0.65, 0.0], [0.8, 0.0, 0.8], [0.5, 0.5, 0.5], [0.95, 0.55, 0.0]),
                      5 => ([0.0, 0.65, 0.0], [0.8, 0.0, 0.8], [0.5, 0.5, 0.5], [0.95, 0.55, 0.0], [0.1, 0.5, 0.9]))
for k in 3:5
    fit = fits[k]
    fig, axis = PyPlot.subplots(figsize=(7, 6))
    for cluster in 1:k
        selected = findall(==(cluster), fit.labels)
        color = k == 3 ? cluster_colors[3][three_map[cluster] + 1] : cluster_colors[k][cluster]
        label = k == 3 ? fate_name[three_map[cluster] + 1] : "cluster $cluster"
        axis.scatter(nanog[selected], gata6[selected], s=26, color=color,
                     alpha=0.5, label="$label (n=$(length(selected)))")
        axis.scatter([fit.centers[cluster, 1]], [fit.centers[cluster, 2]],
                     s=160, color=color, edgecolors="black", marker="X")
    end
    axis.set_xlabel("NANOG")
    axis.set_ylabel("GATA6")
    axis.legend(fontsize=11, frameon=false)
    fig.tight_layout()
    fig.savefig(joinpath(save_dir, "expression_k$k.pdf"))
    PyPlot.close(fig)
end

fig, axis = PyPlot.subplots(figsize=(13, 5))
bar_names = ("published", "thresholds", "attractor", "tenfold",
             "k-means 3", "k-means 4*", "k-means 5*")
for fate in 0:2
    heights = [fate == 0 ? 11.6 : fate == 1 ? 42.0 : 46.4]
    append!(heights, [100count(==(fate), labels) / length(labels) for labels in all_labels])
    axis.bar(collect(1:7) .+ 0.25(fate - 1), heights, width=0.24,
             color=cluster_colors[3][fate + 1], label=fate_name[fate + 1])
end
axis.set_xticks(1:7)
axis.set_xticklabels(bar_names, rotation=15)
axis.set_ylabel("fate proportion (%)")
axis.set_ylim(0, 60)
axis.legend(frameon=false)
fig.text(0.5, 0.01, "* exploratory grouping of clusters by centroid expression",
         ha="center", fontsize=11)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(joinpath(save_dir, "classification_comparison.pdf"))
PyPlot.close(fig)

epi = erk[findall(==(1), k3_fates)]
pre = erk[findall(==(2), k3_fates)]
fig, axis = PyPlot.subplots(figsize=(5, 4))
kde_pre = kde(pre)
axis.plot(kde_pre.x, kde_pre.density, color=[0.8, 0.0, 0.8, 1.0], lw=5)
axis.hist(pre, color=[0.9, 0.0, 0.9, 0.3], bins=30, density=true)
axis.set_yticks([])
axis.set_xlabel("ERK")
other_axis = PyPlot.twinx()
kde_epi = kde(epi)
other_axis.plot(kde_epi.x, kde_epi.density, color=[0.0, 0.7, 0.0, 1.0], lw=5)
other_axis.hist(epi, color=[0.0, 0.8, 0.0, 0.3], bins=30, density=true)
other_axis.set_yticks([])
axis.set_xlim(0, 1)
fig.tight_layout()
fig.savefig(joinpath(save_dir, "erkdists_k3.pdf"))
PyPlot.close(fig)
