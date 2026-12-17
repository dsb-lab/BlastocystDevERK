using Random
using Statistics

const root = "/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK/models"
const model_dir = joinpath(root, "models", "ERK3_FGFR2")
const ratio = parse(Float64, ARGS[1])
const runs = parse(Int, ARGS[2])
const output_dir = ARGS[3]
const start_run = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 1
const decompose = length(ARGS) >= 5 && ARGS[5] == "decompose"
mkpath(output_dir)

include(joinpath(root, "types", "types.jl"))
include(joinpath(root, "utils", "agentsim_utils.jl"))
include(joinpath(root, "utils", "general_utils.jl"))
include(joinpath(root, "utils", "analysis_utils.jl"))
include(joinpath(model_dir, "constants", "constants_mechanical.jl"))
source = read(joinpath(model_dir, "constants", "constants_biochemical.jl"), String)
@assert occursin("const afr = 0.0 * l", source)
source = replace(source, "const afr = 0.0 * l" => "const afr = $(ratio) * l")
Base.include_string(Main, source, joinpath(model_dir, "constants", "constants_biochemical.jl"))
include(joinpath(model_dir, "utils", "model_utils.jl"))

fates_path = joinpath(output_dir, "fates.csv")
values_path = joinpath(output_dir, "erk_values.csv")
if start_run == 1
    isfile(fates_path) && error("Existing result would be overwritten: $fates_path")
    isfile(values_path) && error("Existing result would be overwritten: $values_path")
else
    isfile(fates_path) && isfile(values_path) || error("No partial result to resume")
    existing_fates = readlines(fates_path)
    length(existing_fates) == start_run || error("Unexpected partial fate row count")
    parse(Int, split(existing_fates[end], ',')[2]) == start_run - 1 ||
        error("Unexpected last completed run")
end

open(fates_path, start_run == 1 ? "w" : "a") do fates_io
    open(values_path, start_run == 1 ? "w" : "a") do values_io
        if start_run == 1
            println(fates_io, "ratio,embryo,seed,Epi,PrE,DP,total")
            println(values_io, "ratio,embryo,seed,method,fate,ERK")
        end
        for n in start_run:runs
            seed = 2017 + n - 1
            Random.seed!(seed)
            result = agentsimICM(ERK_model_3,
                                 ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF",
                                 h=0.001, mh=0.001, Fth=Inf,
                                 comext=0.0, comKO=false)
            total = result.totals[end]
            fates = result.CFATES[1:total, end]
            epi = count(==(1), fates)
            pre = count(==(2), fates)
            dp = total - epi - pre
            println(fates_io, join((ratio, n, seed, epi, pre, dp, total), ","))
            for fate in (1, 2)
                label = fate == 1 ? "Epi" : "PrE"
                for value in var_distribution(result, "ERK", fate, N_start+5)
                    isfinite(value) && println(values_io,
                        join((ratio, n, seed, "figure_method", label, value), ","))
                end
                for cell in 1:total
                    if fates[cell] == fate
                        value = result.vars[4][cell, end]
                        isfinite(value) && println(values_io,
                            join((ratio, n, seed, "endpoint", label, value), ","))
                    end
                end
            end
            if decompose
                start_index = find_start(result.totals, N_start+5)
                for fate in (1, 2)
                    label = fate == 1 ? "Epi" : "PrE"
                    for cell in 1:total
                        if fates[cell] == fate
                            all_values = Float64[]
                            same_fate_values = Float64[]
                            for t in start_index:size(result.vars[4], 2)
                                value = result.vars[4][cell, t]
                                if value != 0 && isfinite(value)
                                    push!(all_values, value)
                                    if result.CFATES[cell, t] == fate
                                        push!(same_fate_values, value)
                                    end
                                end
                            end
                            if !isempty(all_values)
                                println(values_io, join((ratio, n, seed,
                                    "late_final_mean", label, mean(all_values)), ","))
                            end
                            if !isempty(same_fate_values)
                                println(values_io, join((ratio, n, seed,
                                    "late_final_matched_mean", label,
                                    mean(same_fate_values)), ","))
                            end
                        end
                    end
                end
            end
            flush(fates_io)
            flush(values_io)
            println("ratio=", ratio, " run=", n, " seed=", seed,
                    " Epi=", epi, " PrE=", pre, " DP=", dp)
        end
    end
end
