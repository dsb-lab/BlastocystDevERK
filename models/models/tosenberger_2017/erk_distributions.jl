cd(@__DIR__)
# Constant-f(t) ERK export using the same settings as example.jl.
include("../../types/types.jl")
include("../../utils/agentsim_utils.jl")
include("constants/constants_mechanical.jl")
include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")

N = 20
output = joinpath("..", "..", "results", "tosenberger_2017",
                  "erk_distributions.csv")
mkpath(dirname(output))

open(output, "w") do io
    println(io, "embryo,fate,ERK")
    for embryo in 1:N
        results = agentsimICM(tosenberger_model,
                              ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"], "FGF";
                              h=0.001, mh=0.5, Fth=Inf, comext=0.0, comKO=false)
        distribution = paper_erk_distributions(results, Nmax)
        for erk in distribution.Epi
            println(io, embryo, ",Epi,", erk)
        end
        for erk in distribution.PrE
            println(io, embryo, ",PrE,", erk)
        end
    end
end
println("Saved ", output)
