using Random
using Statistics

const root = "/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK/models"
const model_name = ARGS[1]
const output_dir = ARGS[2]
const runs = parse(Int, ARGS[3])
const model_dir = joinpath(root, "models", model_name)
mkpath(output_dir)

include(joinpath(root, "types", "types.jl"))
include(joinpath(root, "utils", "agentsim_utils.jl"))
include(joinpath(root, "utils", "general_utils.jl"))
include(joinpath(root, "utils", "analysis_utils.jl"))
include(joinpath(model_dir, "constants", "constants_mechanical.jl"))
include(joinpath(model_dir, "constants", "constants_biochemical.jl"))
include(joinpath(model_dir, "utils", "model_utils.jl"))

if model_name == "ERK1_saiz_extension"
    model = ERK_model_1
elseif model_name == "ERK2_additive"
    model = ERK_model_2
else
    error("Unexpected model: $model_name")
end

fates_path = joinpath(output_dir, "fates.csv")
values_path = joinpath(output_dir, "erk_values.csv")
isfile(fates_path) && error("Existing result would be overwritten: $fates_path")
isfile(values_path) && error("Existing result would be overwritten: $values_path")

open(fates_path, "w") do fates_io
    open(values_path, "w") do values_io
        println(fates_io, "model,embryo,seed,Epi,PrE,DP,total")
        println(values_io, "model,embryo,seed,method,fate,ERK")
        for n in 1:runs
            seed = 2017 + n - 1
            Random.seed!(seed)
            result = agentsimICM(model, ["NANOG", "GATA6", "FGF", "ERK"], "FGF",
                                 h=0.001, mh=0.001, Fth=Inf,
                                 comext=0.0, comKO=false)
            total = result.totals[end]
            fates = result.CFATES[1:total, end]
            epi = count(==(1), fates)
            pre = count(==(2), fates)
            dp = total - epi - pre
            println(fates_io, join((model_name, n, seed, epi, pre, dp, total), ","))
            for fate in (1, 2)
                label = fate == 1 ? "Epi" : "PrE"
                for value in var_distribution(result, "ERK", fate, N_start+5)
                    isfinite(value) && println(values_io,
                        join((model_name, n, seed, "figure_method", label, value), ","))
                end
                for cell in 1:total
                    if fates[cell] == fate
                        value = result.vars[4][cell, end]
                        isfinite(value) && println(values_io,
                            join((model_name, n, seed, "endpoint", label, value), ","))
                    end
                end
            end
            flush(fates_io)
            flush(values_io)
            println("model=", model_name, " run=", n, " seed=", seed,
                    " Epi=", epi, " PrE=", pre, " DP=", dp)
        end
    end
end
