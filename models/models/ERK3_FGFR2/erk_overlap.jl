# Standalone ERK overlap analysis using the original figure-method statistic.
# Archived CSV: embryo,fate,ERK (20 runs, embryo IDs 1:20, seeds 2017:2036).
# The caller declares the archived configuration; the CSV alone does not encode it.
#   julia erk_overlap.jl archive-figure reference archived_erk_values.csv NEW_DIR
#   julia erk_overlap.jl archive-figure knockout archived_erk_values.csv NEW_DIR
# Future simulations (run only when authorised):
#   julia erk_overlap.jl simulate-figure reference NEW_DIR
#   julia erk_overlap.jl simulate-figure knockout NEW_DIR
# Reference afr/l=0.30; knockout afr/l=0.0 (in-memory constants only).
# Each cell contributes one mean per instantaneous fate from N_start+5=25
# onwards, keeping nonzero ERK values via var_distribution. This is different
# from final ERK grouped by final fate and from pooled last-five measurements.
# Endpoint and pooled-five analysis are outside this driver's scope.
# NEW_DIR must not already exist; historical figures and exports are untouched.

using Random
using Statistics
using Printf

const overlap_runs = 20
const overlap_base_seed = 2017

function normalized_bin_probabilities(values, edges)
    isempty(values) && return nothing
    counts = zeros(Float64, length(edges) - 1)
    for value in values
        bin = clamp(searchsortedlast(edges, value), 1, length(counts))
        counts[bin] += 1
    end
    return counts ./ length(values)
end

function erk_overlap(epi, pre, edges)
    epi_probability = normalized_bin_probabilities(epi, edges)
    pre_probability = normalized_bin_probabilities(pre, edges)
    (epi_probability === nothing || pre_probability === nothing) && return NaN
    return sum(min.(epi_probability, pre_probability))
end

function overlap_summary(ERK_EPI_by_embryo, ERK_PrE_by_embryo)
    N = length(ERK_EPI_by_embryo)
    length(ERK_PrE_by_embryo) == N || error("Population embryo counts differ")
    ERK_EPI_by_embryo = [filter(isfinite, values) for values in ERK_EPI_by_embryo]
    ERK_PrE_by_embryo = [filter(isfinite, values) for values in ERK_PrE_by_embryo]
    ERK_EPI = Float64[]
    ERK_PrE = Float64[]
    for embryo in 1:N
        append!(ERK_EPI, ERK_EPI_by_embryo[embryo])
        append!(ERK_PrE, ERK_PrE_by_embryo[embryo])
    end
    isempty(ERK_EPI) && error("No finite Epi ERK values were generated")
    isempty(ERK_PrE) && error("No finite PrE ERK values were generated")
    low, high = extrema([ERK_EPI; ERK_PrE])
    if low == high
        low -= 0.5
        high += 0.5
    end
    bin_edges = collect(range(low, high, length=31))
    overlap = erk_overlap(ERK_EPI, ERK_PrE, bin_edges)

    # Retain all cells within each resampled embryo, using fixed pooled edges.
    bootstrap_rng = MersenneTwister(2718)
    bootstrap_overlaps = Float64[]
    for _ in 1:2000
        sampled_epi = Float64[]
        sampled_pre = Float64[]
        for embryo in rand(bootstrap_rng, 1:N, N)
            append!(sampled_epi, ERK_EPI_by_embryo[embryo])
            append!(sampled_pre, ERK_PrE_by_embryo[embryo])
        end
        if !isempty(sampled_epi) && !isempty(sampled_pre)
            push!(bootstrap_overlaps, erk_overlap(sampled_epi, sampled_pre, bin_edges))
        end
    end
    isempty(bootstrap_overlaps) && error("Embryo bootstrap produced no valid comparisons")
    ci_low, ci_high = quantile(bootstrap_overlaps, [0.025, 0.975])
    return (; ERK_EPI_by_embryo, ERK_PrE_by_embryo, ERK_EPI, ERK_PrE,
            bin_edges, overlap, ci_low, ci_high)
end

function load_figure_values(path)
    ERK_EPI_by_embryo = [Float64[] for _ in 1:overlap_runs]
    ERK_PrE_by_embryo = [Float64[] for _ in 1:overlap_runs]
    seen = falses(overlap_runs)
    open(path, "r") do io
        strip(readline(io)) == "embryo,fate,ERK" || error("Expected embryo,fate,ERK CSV")
        for line in eachline(io)
            embryo_text, fate, value_text = split(strip(line), ',')
            embryo = parse(Int, embryo_text)
            1 <= embryo <= overlap_runs || error("Expected embryo IDs 1:20")
            seen[embryo] = true
            value = parse(Float64, value_text)
            if fate == "Epi"
                push!(ERK_EPI_by_embryo[embryo], value)
            elseif fate == "PrE"
                push!(ERK_PrE_by_embryo[embryo], value)
            else
                error("Expected Epi or PrE fate")
            end
        end
    end
    all(seen) || error("Archived CSV does not represent all 20 embryos")
    return ERK_EPI_by_embryo, ERK_PrE_by_embryo
end

function simulate_figure_values()
    ERK_EPI_by_embryo = Vector{Vector{Float64}}()
    ERK_PrE_by_embryo = Vector{Vector{Float64}}()
    for n in 1:overlap_runs
        Random.seed!(overlap_base_seed + n - 1)
        results = agentsimICM(ERK_model_3, ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF"
                             , h=0.001
                             , mh=0.001
                             , Fth=Inf
                             , comext=0.0
                             , comKO=false)
        push!(ERK_EPI_by_embryo, filter(isfinite, var_distribution(results, "ERK", 1, N_start+5)))
        push!(ERK_PrE_by_embryo, filter(isfinite, var_distribution(results, "ERK", 2, N_start+5)))
    end
    return ERK_EPI_by_embryo, ERK_PrE_by_embryo
end

function save_overlap(summary, save_dir, configuration, mode, source)
    N = length(summary.ERK_EPI_by_embryo)
    # The caller has reserved a fresh destination directory.
    open(joinpath(save_dir, "configuration.txt"), "w") do io
        println(io, "sampling=figure-method: late instantaneous-fate-conditioned per-cell means after N=25")
        println(io, "configuration=", configuration)
        println(io, "afr_over_l=", configuration == "reference" ? 0.30 : 0.0)
        println(io, "mode=", mode)
        println(io, "source=", source)
        println(io, "expected_seeds=2017:2036; archive configuration and seed schedule are caller-declared")
        println(io, "bootstrap_seed=2718; attempts=2000; bins=30")
    end
    open(joinpath(save_dir, "erk_values.csv"), "w") do io
        println(io, "embryo,fate,ERK")
        for embryo in 1:N
            for value in summary.ERK_EPI_by_embryo[embryo]
                println(io, embryo, ",Epi,", value)
            end
            for value in summary.ERK_PrE_by_embryo[embryo]
                println(io, embryo, ",PrE,", value)
            end
        end
    end
    open(joinpath(save_dir, "erk_overlap_summary.csv"), "w") do io
        println(io, "population,embryos,cells,mean_ERK,median_ERK,sd_ERK,min_ERK,max_ERK,comparison,overlap,ci95_low,ci95_high")
        for (fate, values) in (("Epi", summary.ERK_EPI), ("PrE", summary.ERK_PrE))
            println(io, join((fate, N, length(values), mean(values), median(values),
                              std(values; corrected=false), minimum(values), maximum(values),
                              "Epi vs PrE", summary.overlap, summary.ci_low, summary.ci_high), ","))
        end
    end
    println("ERK3_FGFR2 ", configuration, " figure-method mean ERK (30 common bins; ", N, " embryos)")
    println("Population   Cells       Mean     Median         SD        Min        Max")
    for (fate, values) in (("Epi", summary.ERK_EPI), ("PrE", summary.ERK_PrE))
        @printf("%-12s %6d %10.4f %10.4f %10.4f %10.4f %10.4f\n",
                fate, length(values), mean(values), median(values),
                std(values; corrected=false), minimum(values), maximum(values))
    end
    println("Epi vs PrE overlap: ", round(summary.overlap, digits=4),
            " (embryo bootstrap 95% CI: ", round(summary.ci_low, digits=4),
            "–", round(summary.ci_high, digits=4), ")")

    fig_overlap, ax_overlap = PyPlot.subplots(figsize=(8, 5))
    ax_overlap.hist(summary.ERK_EPI, bins=summary.bin_edges, density=true, color="green",
                    alpha=0.3, label="Epi")
    ax_overlap.hist(summary.ERK_PrE, bins=summary.bin_edges, density=true, color="magenta",
                    alpha=0.3, label="PrE")
    ax_overlap.set_xlabel("ERK (model units; mean per cell after N = 25)")
    ax_overlap.set_ylabel("Probability density")
    ax_overlap.set_xlim(first(summary.bin_edges), last(summary.bin_edges))
    ax_overlap.legend()
    ax_overlap.text(0.98, 0.98,
                    "Epi vs PrE OVL = $(round(summary.overlap, digits=3))\n95% CI = [$(round(summary.ci_low, digits=3)), $(round(summary.ci_high, digits=3))]",
                    transform=ax_overlap.transAxes, ha="right", va="top",
                    fontsize=11, bbox=Dict("facecolor" => "white", "alpha" => 0.85, "edgecolor" => "none"))
    fig_overlap.tight_layout()
    fig_overlap.savefig(joinpath(save_dir, "erk_overlap.pdf"))
    PyPlot.close(fig_overlap)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) < 2 || !(ARGS[2] in ("reference", "knockout"))
        error("Usage: archive-figure reference|knockout CSV NEW_DIR or simulate-figure reference|knockout NEW_DIR")
    end
    mode, configuration = ARGS[1:2]
    if mode == "archive-figure" && length(ARGS) == 4
        source = abspath(ARGS[3])
        save_dir = abspath(ARGS[4])
        ERK_EPI_by_embryo, ERK_PrE_by_embryo = load_figure_values(source)
    elseif mode == "simulate-figure" && length(ARGS) == 3
        source = "simulations using repository model and corrected shared simulator"
        save_dir = abspath(ARGS[3])
        ispath(save_dir) && error("Output directory already exists: $save_dir")
        include("../../types/types.jl")
        include("../../utils/agentsim_utils.jl")
        include("../../utils/general_utils.jl")
        include("../../utils/analysis_utils.jl")
        include("constants/constants_mechanical.jl")
        constants_path = joinpath(@__DIR__, "constants/constants_biochemical.jl")
        constants_source = read(constants_path, String)
        occursin("const afr = 0.3 * l", constants_source) || error("Expected original reference constant")
        if configuration == "knockout"
            constants_source = replace(constants_source, "const afr = 0.3 * l" => "const afr = 0.0 * l")
        end
        include_string(Main, constants_source, constants_path)
        include("utils/model_utils.jl")
        ERK_EPI_by_embryo, ERK_PrE_by_embryo = simulate_figure_values()
    else
        error("Usage: archive-figure reference|knockout CSV NEW_DIR or simulate-figure reference|knockout NEW_DIR")
    end
    summary = overlap_summary(ERK_EPI_by_embryo, ERK_PrE_by_embryo)
    ispath(save_dir) && error("Output directory already exists: $save_dir")
    mkpath(dirname(save_dir))
    mkdir(save_dir)
    import PyPlot
    save_overlap(summary, save_dir, configuration, mode, source)
end
