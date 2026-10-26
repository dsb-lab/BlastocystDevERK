using Random

const grid_width = 5
const number_of_cells = grid_width^2

# Four nearest neighbors on the fixed, periodic 5×5 grid.
function bessonnard_neighbors()
    neighbors = Matrix{Int}(undef, 4, number_of_cells)
    for col in 1:grid_width, row in 1:grid_width
        cell = row + (col - 1) * grid_width
        neighbors[:, cell] = [mod1(row - 1, grid_width) + (col - 1) * grid_width,
                               mod1(row + 1, grid_width) + (col - 1) * grid_width,
                               row + (mod1(col - 1, grid_width) - 1) * grid_width,
                               row + (mod1(col + 1, grid_width) - 1) * grid_width]
    end
    return neighbors
end

"""Supplementary Equations S1–S6, including the fixed FGF4 perception factors."""
function bessonnard_rhs!(dv, states, gamma, neighbors)
    for cell in 1:number_of_cells
        N = states[1, cell]
        G = states[2, cell]
        Fs = states[3, cell]
        ERK = states[4, cell]
        FR = states[5, cell]
        Fp = (1 + gamma[cell]) *
             (Fs + sum(states[3, neighbors[j, cell]] for j in 1:4)) / 5

        dv[2, cell] = (vsg1 * ERK^r_hill / (Kag1^r_hill + ERK^r_hill) +
                       vsg2 * G^s_hill / (Kag2^s_hill + G^s_hill)) *
                      Kig^q_hill / (Kig^q_hill + N^q_hill) - kdg * G
        dv[1, cell] = (vsn1 * Kin1^u_hill / (Kin1^u_hill + ERK^u_hill) +
                       vsn2 * N^v_hill / (Kan^v_hill + N^v_hill)) *
                      Kin2^w_hill / (Kin2^w_hill + G^w_hill) - kdn * N
        dv[5, cell] = vsfr1 * Kifr^x_hill / (Kifr^x_hill + N^x_hill) +
                      vsfr2 * G^y_hill / (Kafr^y_hill + G^y_hill) - kdfr * FR
        dv[4, cell] = va * FR * Fp / (Kd + Fp) *
                      (1 - ERK) / (Ka + 1 - ERK) - vi * ERK / (Ki + ERK)
        dv[3, cell] = vex + vsf * N^z_hill / (Kaf^z_hill + N^z_hill) - kdf * Fs
    end
    return dv
end

# Figure 3 identifies differentiated states by high expression of one
# lineage factor and low expression of the other, without a numeric cutoff.
# These fixed operational thresholds separate the three single-cell states;
# they are not claimed to be thresholds published by Bessonnard et al.
function bessonnard_fate(nanog, gata6)
    if nanog >= 1.5 && gata6 <= 0.5
        return 1  # Epi
    elseif gata6 >= 1.5 && nanog <= 0.5
        return 2  # PrE
    end
    return 0      # ICM-like or still transitioning
end

"""Original fixed-grid population to t=50; `h` and `mh` are in paper units."""
function bessonnard_simulation(seed; h=0.01, mh=0.1, tmax=50.0)
    steps = round(Int, tmax / h)
    measure_every = round(Int, mh / h)
    isapprox(steps * h, tmax; atol=1e-10) || throw(ArgumentError("tmax/h must be an integer"))
    isapprox(measure_every * h, mh; atol=1e-10) || throw(ArgumentError("mh/h must be an integer"))
    steps % measure_every == 0 || throw(ArgumentError("tmax/mh must be an integer"))

    rng = MersenneTwister(seed)
    gamma = 0.2 .* rand(rng, number_of_cells) .- 0.1
    neighbors = bessonnard_neighbors()
    states = repeat(states0, 1, number_of_cells)
    k1 = zeros(5, number_of_cells)
    k2 = zeros(5, number_of_cells)
    k3 = zeros(5, number_of_cells)
    k4 = zeros(5, number_of_cells)
    intermediate = similar(states)
    times = collect(0:mh:tmax)
    history = Array{Float64}(undef, 5, number_of_cells, length(times))
    history[:, :, 1] .= states
    measurement = 1

    # Fourth-order Runge–Kutta integration of all 125 coupled equations.
    for step in 1:steps
        bessonnard_rhs!(k1, states, gamma, neighbors)
        @. intermediate = states + h * k1 / 2
        bessonnard_rhs!(k2, intermediate, gamma, neighbors)
        @. intermediate = states + h * k2 / 2
        bessonnard_rhs!(k3, intermediate, gamma, neighbors)
        @. intermediate = states + h * k3
        bessonnard_rhs!(k4, intermediate, gamma, neighbors)
        @. states = states + h * (k1 + 2k2 + 2k3 + k4) / 6
        if step % measure_every == 0
            measurement += 1
            history[:, :, measurement] .= states
        end
    end
    return (times=times, history=history, gamma=gamma, neighbors=neighbors)
end
