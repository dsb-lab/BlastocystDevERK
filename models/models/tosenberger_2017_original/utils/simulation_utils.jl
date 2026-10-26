using Random

function random_direction(rng)
    z = 2rand(rng) - 1
    angle = 2pi * rand(rng)
    radial = sqrt(1 - z^2)
    return (radial * cos(angle), radial * sin(angle), z)
end

"""Published Eq. (6): self and spatial neighbors, multiplied by fixed cell gamma."""
function perceived_fgf!(fp, states, positions, radii, gamma, n)
    for i in 1:n
        secretion = states[3][i]
        contributors = 1
        for j in 1:n
            if j != i
                dx = positions[1, i] - positions[1, j]
                dy = positions[2, i] - positions[2, j]
                dz = positions[3, i] - positions[3, j]
                distance_squared = dx^2 + dy^2 + dz^2
                if distance_squared < (communication_range * (radii[i] + radii[j]))^2
                    secretion += states[3][j]
                    contributors += 1
                end
            end
        end
        fp[i] = (1 + gamma[i]) * secretion / contributors
    end
    return fp
end

"""Supplementary Section 2 force; same law for every cell pair, regardless of fate."""
function mechanical_forces!(forces, positions, radii, n)
    fill!(forces, 0.0)
    for i in 2:n, j in 1:(i - 1)
        dx = positions[1, i] - positions[1, j]
        dy = positions[2, i] - positions[2, j]
        dz = positions[3, i] - positions[3, j]
        distance = sqrt(dx^2 + dy^2 + dz^2)
        distance > 1e-12 || error("coincident cell centers")
        contact = radii[i] + radii[j]
        if distance < attraction_range * contact
            ratio = contact / distance
            scale = force_strength * (ratio - 1) * (attraction_range * ratio - 1) / distance
            forces[1, i] += scale * dx
            forces[2, i] += scale * dy
            forces[3, i] += scale * dz
            forces[1, j] -= scale * dx
            forces[2, j] -= scale * dy
            forces[3, j] -= scale * dz
        end
    end
    return forces
end

# Drag relaxation m/c is about 1e-10 a.u. for the published constants.
# Exponential Euler handles that stiff velocity equation; adaptive position
# substeps limit travel to 3% of the smallest cell radius per substep.
function advance_mechanics!(positions, velocities, radii, masses, n, duration, forces)
    remaining = duration
    substeps = 0
    while remaining > 1e-14
        mechanical_forces!(forces, positions, radii, n)
        max_speed = 0.0
        min_radius = minimum(@view radii[1:n])
        for i in 1:n
            force_speed = sqrt(forces[1, i]^2 + forces[2, i]^2 + forces[3, i]^2) / damping
            current_speed = sqrt(velocities[1, i]^2 + velocities[2, i]^2 +
                                 velocities[3, i]^2)
            max_speed = max(max_speed, force_speed, current_speed)
        end
        substep = max_speed == 0 ? remaining :
                  min(remaining, 0.03 * min_radius / max_speed)
        substep > 1e-14 || error("mechanical substep became too small")
        for i in 1:n
            decay = exp(-damping * substep / masses[i])
            for k in 1:3
                velocities[k, i] = decay * velocities[k, i] +
                                    (1 - decay) * forces[k, i] / damping
                positions[k, i] += substep * velocities[k, i]
            end
        end
        remaining -= substep
        substeps += 1
        substeps <= 10000 || error("mechanical subcycling failed to converge")
    end
    return nothing
end

"""Original E2.5–E4.0 schedule, with In2 addition and postdivision integration."""
function tosenberger_original_simulation(seed; h=0.001, mh=0.2)
    isapprox(final_time / mh, round(final_time / mh); atol=1e-10) ||
        throw(ArgumentError("final_time/mh must be an integer"))
    rng = MersenneTwister(seed)
    n = initial_in1_cells
    capacity = final_cell_count
    states = [zeros(capacity) for _ in 1:5]
    predicted = [zeros(capacity) for _ in 1:5]
    k1 = [zeros(capacity) for _ in 1:5]
    k2 = [zeros(capacity) for _ in 1:5]
    positions = zeros(3, capacity)
    velocities = zeros(3, capacity)
    predicted_positions = similar(positions)
    predicted_velocities = similar(velocities)
    radii = zeros(capacity)
    masses = zeros(capacity)
    gamma = zeros(capacity)
    origin = zeros(Int, capacity)  # 1: In1; 2: In2
    birth_times = zeros(capacity)
    next_division = fill(Inf, capacity)
    wave = zeros(Int, capacity)
    fp0 = zeros(capacity)
    fp1 = zeros(capacity)
    forces = zeros(3, capacity)
    divisions = NamedTuple{(:time, :parent, :daughter, :origin, :wave), Tuple{Float64, Int, Int, Int, Int}}[]

    # Figure 1 gives a compact three-cell start but no numerical coordinates.
    # Put the three equal spheres in a touching equilateral triangle.
    triangle_radius = 2initial_radius / sqrt(3)
    for i in 1:n
        for variable in 1:5
            states[variable][i] = in1_state[variable]
        end
        angle = 2pi * (i - 1) / n
        positions[1, i] = triangle_radius * cos(angle)
        positions[2, i] = triangle_radius * sin(angle)
        radii[i] = initial_radius
        masses[i] = initial_mass
        gamma[i] = perceived_fgf_variability * (2rand(rng) - 1)
        origin[i] = 1
        wave[i] = 1
        next_division[i] = division_period * (1 - division_asynchrony +
                                               division_asynchrony * rand(rng))
    end

    times = collect(0:mh:final_time)
    history = zeros(5, capacity, length(times))
    position_history = zeros(3, capacity, length(times))
    radius_history = zeros(capacity, length(times))
    perceived_history = zeros(capacity, length(times))
    fate_history = zeros(Int, capacity, length(times))
    display_history = fill(3, capacity, length(times))
    totals = zeros(Int, length(times))
    function record!(index, active)
        perceived_fgf!(fp0, states, positions, radii, gamma, active)
        totals[index] = active
        for cell in 1:active
            for variable in 1:5
                history[variable, cell, index] = states[variable][cell]
            end
            for dimension in 1:3
                position_history[dimension, cell, index] = positions[dimension, cell]
            end
            radius_history[cell, index] = radii[cell]
            perceived_history[cell, index] = fp0[cell]
            fate_history[cell, index] = original_fate(states[1][cell], states[2][cell])
            display_history[cell, index] = original_display_state(states[1][cell], states[2][cell])
        end
    end
    record!(1, n)

    time = 0.0
    measurement = 1
    in2_added = false
    while time < final_time - 1e-12
        event_time = min(minimum(@view next_division[1:n]),
                         in2_added ? Inf : in2_addition_time,
                         measurement < length(times) ? times[measurement + 1] : Inf,
                         final_time)
        step = min(h, event_time - time)
        if step > 1e-12
            perceived_fgf!(fp0, states, positions, radii, gamma, n)
            tosenberger_rhs!(states, k1, fp0; time=time)
            for variable in 1:5, cell in 1:n
                predicted[variable][cell] = states[variable][cell] +
                                            step * k1[variable][cell]
            end
            copyto!(predicted_positions, positions)
            copyto!(predicted_velocities, velocities)
            advance_mechanics!(predicted_positions, predicted_velocities,
                               radii, masses, n, step, forces)
            perceived_fgf!(fp1, predicted, predicted_positions, radii, gamma, n)
            tosenberger_rhs!(predicted, k2, fp1; time=time + step)
            for variable in 1:5, cell in 1:n
                states[variable][cell] += step *
                                          (k1[variable][cell] + k2[variable][cell]) / 2
            end
            copyto!(positions, predicted_positions)
            copyto!(velocities, predicted_velocities)
            time += step
        else
            time = event_time
        end

        # Divisions precede In2 addition when both occur at t=20.
        while true
            parent = findfirst(i -> next_division[i] <= time + 1e-10, 1:n)
            isnothing(parent) && break
            n < capacity || error("division would exceed the published 24-cell population")
            n += 1
            daughter = n
            old_radius = radii[parent]
            direction = random_direction(rng)
            for dimension in 1:3
                center = positions[dimension, parent]
                positions[dimension, parent] = center - old_radius * direction[dimension] / 2
                positions[dimension, daughter] = center + old_radius * direction[dimension] / 2
                velocities[dimension, daughter] = velocities[dimension, parent]
            end
            radii[parent] = old_radius / 2^(1 / 3)
            radii[daughter] = radii[parent]
            masses[parent] /= 2
            masses[daughter] = masses[parent]
            for variable in 1:5
                states[variable][daughter] = states[variable][parent]
            end
            gamma[parent] = perceived_fgf_variability * (2rand(rng) - 1)
            gamma[daughter] = perceived_fgf_variability * (2rand(rng) - 1)
            origin[daughter] = origin[parent]
            birth_times[daughter] = time
            current_wave = wave[parent]
            if current_wave == 1
                wave[parent] = 2
                wave[daughter] = 2
                next_division[parent] = division_period *
                                        (2 - division_asynchrony + division_asynchrony * rand(rng))
                next_division[daughter] = division_period *
                                          (2 - division_asynchrony + division_asynchrony * rand(rng))
            else
                wave[parent] = 3
                wave[daughter] = 3
                next_division[parent] = Inf
                next_division[daughter] = Inf
            end
            push!(divisions, (time=time, parent=parent, daughter=daughter,
                              origin=origin[parent], wave=current_wave))
        end

        if !in2_added && time >= in2_addition_time - 1e-10
            # Each new In2 cell is placed adjacent to one In1 descendant.
            # The publication does not report exact 3D insertion coordinates.
            in1_descendants = n
            for anchor in 1:(12 - in1_descendants)
                n += 1
                direction = random_direction(rng)
                radii[n] = initial_radius / 2^(1 / 3)
                masses[n] = initial_mass / 2
                for dimension in 1:3
                    positions[dimension, n] = positions[dimension, anchor] +
                                               (radii[anchor] + radii[n]) * direction[dimension]
                end
                for variable in 1:5
                    states[variable][n] = in2_state[variable]
                end
                gamma[n] = perceived_fgf_variability * (2rand(rng) - 1)
                origin[n] = 2
                birth_times[n] = time
                wave[n] = 2
                next_division[n] = division_period *
                                   (2 - division_asynchrony + division_asynchrony * rand(rng))
            end
            n == 12 || error("In2 addition did not produce 12 cells")
            in2_added = true
        end

        if measurement < length(times) && time >= times[measurement + 1] - 1e-10
            measurement += 1
            record!(measurement, n)
        end
    end
    n == final_cell_count || error("the final embryo has $n cells, expected 24")
    return (times=times, history=history, positions=position_history,
            radii=radius_history, perceived=perceived_history,
            fates=fate_history, display=display_history, totals=totals,
            origin=origin, birth_times=birth_times, gamma=gamma,
            divisions=divisions)
end

