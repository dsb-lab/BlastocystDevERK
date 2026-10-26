using Test

include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")

@testset "Tosenberger 2017 biochemical model" begin
    @test tosenberger_expression(0.0) == 0.0
    @test tosenberger_expression(paper_duration * t_half) == fmax / 2
    @test_throws ArgumentError tosenberger_expression(-1)

    v = [[0.1, 2.0], [0.1, 0.2], [0.066, 0.1], [0.1, 0.5], [1.0, 1.5]]
    dv = [zeros(2) for _ in 1:5]
    fp = [0.066, 0.4]
    tosenberger_rhs!(v, dv, fp)
    @test dv[3][1] ≈ vsf * Kaf^z_hill / (Kaf^z_hill + 0.1^z_hill) - kdf * 0.066
    @test dv[4][1] ≈ va * 1.0 * 0.066 / (Kd + 0.066) *
                     (1 - 0.1) / (Ka + 1 - 0.1) - vin * 0.1 / (Kin + 0.1)
    @test dv[5][2] ≈ vsfr1 * Kifr / (Kifr + 2.0) +
                     vsfr2 * 0.2 / (Kafr + 0.2) - kdfr * 1.5

    timed = [zeros(2) for _ in 1:5]
    tosenberger_rhs!(v, timed, fp; time=paper_duration * t_half, exogenous_fgf=0.2)
    @test all(timed[i] ≈ (fmax / 2) .* dv[i] for i in (1, 2, 4, 5))
    @test timed[3] ≈ dv[3] .+ 0.2

    @test paper_fate(1.0, 0.1) == 1
    @test paper_fate(0.1, 1.0) == 2
    @test paper_fate(0.1, 0.1) == 0
    @test paper_fate(0.0, 0.0) == 0
    @test_throws ArgumentError paper_fate(-1.0, 1.0)

    sample = (totals=[2, 3], varsnames=["NANOG", "GATA6", "ERK"],
              vars=[ [1.0 1.0; 0.1 0.1; 0.0 0.1],
                     [0.1 0.1; 1.0 1.0; 0.0 0.1],
                     [0.2 0.3; 0.8 0.7; 0.0 0.5] ])
    dist = paper_erk_distributions(sample, 3)
    @test dist.Epi == [0.3]
    @test dist.PrE == [0.7]
end
