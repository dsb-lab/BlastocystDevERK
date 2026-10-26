using Test
using Random

# A short run through the real shared integrator, with smaller cell and time
# settings so both Heun evaluations can be checked directly.
module TimedSimulatorCheck
using Test
using Random

include("../../types/types.jl")
include("../../utils/agentsim_utils.jl")
include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")
include("utils/time_utils.jl")

const b = 1e-6
const F0 = 1e-4
const F0red = 1 / 1.5
const Nmax = 4
const N_start = 2
const Nstartsd = 0.0
const mu = 2.0
const cfr = 1.2
const minit = 1e-6
const rinit = 5.0
const rdiv = 1 / 2^(1 / 3)
const tdiv = 0.5
const sdiv = 0.1
const upperth = 1.75
const lowerth = 0.75

function run_checks()
    names = ["NANOG", "GATA6", "FGF", "ERK", "FGFR2"]
    h = 0.01
    seed = 417
    times = Float64[]
    function timed_model(v, dv, fp, time)
        push!(times, time)
        return tosenberger_rhs!(v, dv, fp;
                                time=simulation_to_paper_time(time, times[1]))
    end

    Random.seed!(seed)
    result = agentsimICM(timed_model, names, "FGF";
                         h=h, mh=0.05, model_with_time=true)
    @test result.totals[end] == Nmax
    @test iseven(length(times))
    @test length(times) > 2
    @test all(isapprox(times[2k], times[2k - 1] + h; atol=1e-12)
              for k in 1:(length(times) ÷ 2))
    @test all(isapprox(times[2k + 1], times[2k]; atol=1e-12)
              for k in 1:(length(times) ÷ 2 - 1))
    @test tosenberger_expression(0.0) == 0.0
    @test tosenberger_expression(paper_duration * t_half) == fmax / 2
    nominal_end = ceil(Int, log2(Nmax)) * tdiv
    @test simulation_to_paper_time(times[1], times[1]) == 0.0
    @test simulation_to_paper_time(nominal_end, times[1]) ≈ paper_duration
    @test simulation_to_paper_time((times[1] + nominal_end) / 2, times[1]) ≈ paper_duration / 2

    # The new opt-in path at f=1 must agree exactly with the old callback.
    Random.seed!(seed)
    old_result = agentsimICM(tosenberger_model, names, "FGF";
                             h=h, mh=0.05)
    Random.seed!(seed)
    constant_model(v, dv, fp, time) = tosenberger_rhs!(v, dv, fp)
    constant_result = agentsimICM(constant_model, names, "FGF";
                                  h=h, mh=0.05, model_with_time=true)
    @test old_result.times == constant_result.times
    @test old_result.totals == constant_result.totals
    @test old_result.CFATES == constant_result.CFATES
    @test all(old_result.vars[i] == constant_result.vars[i] for i in 1:5)
end
end

@testset "Timed simulator callback" begin
    TimedSimulatorCheck.run_checks()
end

