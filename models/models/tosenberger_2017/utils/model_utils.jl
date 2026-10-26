"""The expression multiplier f(t) from Supplementary Section 4; t is in paper time units."""
function tosenberger_expression(time)
    time >= 0 || throw(ArgumentError("time must be nonnegative"))
    normalized = time / paper_duration
    return fmax * normalized^2 / (t_half^2 + normalized^2)
end

"""
    tosenberger_rhs!(v, dv, perceived_fgf; time=nothing, exogenous_fgf=0.0)

Fig. 1c, Eqs. (1)–(5), in the repository's state order
`[NANOG, GATA6, FGF, ERK, FGFR2]`. `perceived_fgf` is the local Fgf4
average supplied by the caller. Pass paper time units to include f(t).
With `time=nothing`, f(t)=1 for comparisons with the autonomous models.
"""
function tosenberger_rhs!(v, dv, perceived_fgf; time=nothing, exogenous_fgf=0.0)
    length(v) == 5 || throw(ArgumentError("expected five state vectors"))
    length(dv) == 5 || throw(ArgumentError("expected five derivative vectors"))
    expression = isnothing(time) ? 1.0 : tosenberger_expression(time)
    N, G, Fs, ERK, FR = v
    dN, dG, dFs, dERK, dFR = dv

    @. dG = expression * ((vsg1 * ERK^r_hill / (Kag1^r_hill + ERK^r_hill) +
                           vsg2 * G^s_hill / (Kag2^s_hill + G^s_hill)) *
                          Kig^q_hill / (Kig^q_hill + N^q_hill) - kdg * G)
    @. dN = expression * ((vsn1 * Kin1^u_hill / (Kin1^u_hill + ERK^u_hill) +
                           vsn2 * N^v_hill / (Kan^v_hill + N^v_hill)) *
                          Kin2^w_hill / (Kin2^w_hill + G^w_hill) - kdn * N)
    @. dFR = expression * (vsfr1 * Kifr^x_hill / (Kifr^x_hill + N^x_hill) +
                           vsfr2 * G^y_hill / (Kafr^y_hill + G^y_hill) - kdfr * FR)
    @. dERK = expression * (va * FR * perceived_fgf / (Kd + perceived_fgf) *
                            (1 - ERK) / (Ka + 1 - ERK) -
                            vin * ERK / (Kin + ERK))
    @. dFs = vsf * Kaf^z_hill / (Kaf^z_hill + G^z_hill) + exogenous_fgf - kdf * Fs
    return dv
end

# The existing agentsimICM callback accepts only (states, derivatives, Fgf4).
function tosenberger_model(v, dv, perceived_fgf)
    return tosenberger_rhs!(v, dv, perceived_fgf)
end

"""Paper Fig. 2a fate labels: Epi=1, PrE=2, ICM=0."""
function paper_fate(nanog, gata6)
    nanog >= 0 && gata6 >= 0 || throw(ArgumentError("concentrations must be nonnegative"))
    if nanog >= 10 * gata6 && nanog > 0
        return 1
    elseif gata6 >= 10 * nanog && gata6 > 0
        return 2
    end
    return 0
end

"""ERK values at the first measurement with at least `min_cell_count` cells."""
function paper_erk_distributions(results, min_cell_count)
    index = findfirst(>=(min_cell_count), results.totals)
    isnothing(index) && throw(ArgumentError("cell count is absent from results"))
    n_index = findfirst(==("NANOG"), results.varsnames)
    g_index = findfirst(==("GATA6"), results.varsnames)
    e_index = findfirst(==("ERK"), results.varsnames)
    isnothing(n_index) && throw(ArgumentError("NANOG is absent from results"))
    isnothing(g_index) && throw(ArgumentError("GATA6 is absent from results"))
    isnothing(e_index) && throw(ArgumentError("ERK is absent from results"))
    epi = Float64[]
    pre = Float64[]
    for cell in 1:results.totals[index]
        fate = paper_fate(results.vars[n_index][cell, index],
                          results.vars[g_index][cell, index])
        if fate == 1
            push!(epi, results.vars[e_index][cell, index])
        elseif fate == 2
            push!(pre, results.vars[e_index][cell, index])
        end
    end
    return (Epi=epi, PrE=pre)
end
