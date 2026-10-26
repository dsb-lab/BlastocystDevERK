# The common simulator grows to N_start cells before it starts the biochemical
# integration. Align that first derivative with E2.5 (paper time 0), and the
# nominal end of its division schedule with E4.0 (paper time 60).
function simulation_to_paper_time(sim_time, biochemical_start)
    nominal_end = ceil(Int, log2(Nmax)) * tdiv
    nominal_end > biochemical_start ||
        throw(ArgumentError("biochemical start must precede the nominal simulation end"))
    return (sim_time - biochemical_start) * paper_duration /
           (nominal_end - biochemical_start)
end
