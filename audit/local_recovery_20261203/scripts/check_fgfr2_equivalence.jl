using Random
using DelimitedFiles

const root = "/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK/models"
const model_name = ARGS[1]
const output_path = ARGS[2]
const model_dir = joinpath(root, "models", model_name)

include(joinpath(root, "types", "types.jl"))
include(joinpath(root, "utils", "agentsim_utils.jl"))
include(joinpath(root, "utils", "general_utils.jl"))
include(joinpath(root, "utils", "analysis_utils.jl"))
include(joinpath(model_dir, "constants", "constants_mechanical.jl"))
include(joinpath(model_dir, "constants", "constants_biochemical.jl"))
include(joinpath(model_dir, "utils", "model_utils.jl"))

Random.seed!(2017)
result = agentsimICM(ERK_model_3, ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF",
                     h=0.001, mh=0.5, Fth=Inf, comext=0.0, comKO=false)
final_values = hcat([variable[:, end] for variable in result.vars]...)
writedlm(output_path, final_values, ',')
writedlm(output_path * ".fates.csv", result.CFATES[:, end], ',')
writedlm(output_path * ".totals.csv", result.totals, ',')
println("model=", model_name, " final_cells=", result.totals[end],
        " max_FGFR2=", maximum(result.vars[5]))
