"""Bessonnard et al. five-variable biochemical equations in repository state order."""
function bessonnard_model(v, dv, perceived_fgf)
    N, G, Fs, ERK, FR = v
    dN, dG, dFs, dERK, dFR = dv

    @. dG = (vsg1 * ERK^r_hill / (Kag1^r_hill + ERK^r_hill) +
             vsg2 * G^s_hill / (Kag2^s_hill + G^s_hill)) *
            Kig^q_hill / (Kig^q_hill + N^q_hill) - kdg * G
    @. dN = (vsn1 * Kin1^u_hill / (Kin1^u_hill + ERK^u_hill) +
             vsn2 * N^v_hill / (Kan^v_hill + N^v_hill)) *
            Kin2^w_hill / (Kin2^w_hill + G^w_hill) - kdn * N
    @. dFR = vsfr1 * Kifr / (Kifr + N) +
             vsfr2 * G / (Kafr + G) - kdfr * FR
    @. dERK = va * FR * perceived_fgf / (Kd + perceived_fgf) *
              (1 - ERK) / (Ka + 1 - ERK) - vin * ERK / (Kin + ERK)
    @. dFs = vsf * N^z_hill / (Kaf^z_hill + N^z_hill) - kdf * Fs
    return dv
end

# Use the same tenfold N/G rule as the existing Tosenberger comparison.
# Fate codes: ICM=0, Epi=1, PrE=2.
function bessonnard_fate(nanog, gata6)
    if nanog >= 10 * gata6 && nanog > 0
        return 1
    elseif gata6 >= 10 * nanog && gata6 > 0
        return 2
    end
    return 0
end

"""ERK at the first recorded point with at least `min_cell_count` cells."""
function bessonnard_erk_distributions(results, min_cell_count)
    index = findfirst(>=(min_cell_count), results.totals)
    isnothing(index) && throw(ArgumentError("cell count is absent from results"))
    epi = Float64[]
    pre = Float64[]
    for cell in 1:results.totals[index]
        fate = bessonnard_fate(results.vars[1][cell, index],
                               results.vars[2][cell, index])
        if fate == 1
            push!(epi, results.vars[4][cell, index])
        elseif fate == 2
            push!(pre, results.vars[4][cell, index])
        end
    end
    return (Epi=epi, PrE=pre)
end
