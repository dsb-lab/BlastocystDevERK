cd(@__DIR__)
import PyPlot

include("constants/constants_biochemical.jl")
include("constants/constants_mechanical.jl")
include("utils/model_utils.jl")
include("utils/simulation_utils.jl")

cwd = pwd()
foldername = basename(cwd)
basepath = dirname(dirname(cwd))
save_dir = joinpath(basepath, "results", foldername)
mkpath(save_dir)

seed = 2017
h = 0.001
mh = 0.2

### SIMULATION ###
@time results = tosenberger_original_simulation(seed; h=h, mh=mh)
### END SIMULATION ###

final_fates = results.fates[1:final_cell_count, end]
println("ICM, Epi, PrE: ", [count(==(fate), final_fates) for fate in 0:2])
println("Cell counts at t=0, 20, 40, 60: ",
        [results.totals[findfirst(==(time), results.times)] for time in (0, 20, 40, 60)])

### PLOTTING ###
PyPlot.close("all")
PyPlot.matplotlib[:rc]("font", size=15)

# The tracked cell IDs persist when a mother divides; new daughters get new IDs.
fig1, axes1 = PyPlot.subplots(3, 2, figsize=(11, 10))
for (row, fate, title) in zip(1:3, (1, 2, 0), ("Epi", "PrE", "ICM"))
    cell = findfirst(==(fate), final_fates)
    if isnothing(cell)
        axes1[row, 1].set_title("No $title cell")
        continue
    end
    existing = results.times .>= results.birth_times[cell]
    axes1[row, 1].plot(results.times[existing], results.history[1, cell, existing],
                       color=[0.0, 0.8, 0.0], lw=3, label="NANOG")
    axes1[row, 1].plot(results.times[existing], results.history[2, cell, existing],
                       color=[0.8, 0.0, 0.8], lw=3, label="GATA6")
    axes1[row, 1].set_title("$title cell $cell")
    axes1[row, 1].set_ylabel("concentration (a.u.)")
    axes1[row, 2].plot(results.times[existing], results.history[4, cell, existing],
                       color=[0.15, 0.15, 0.15], lw=3, label="ERK")
    axes1[row, 2].plot(results.times[existing], results.history[3, cell, existing],
                       color=[0.9, 0.5, 0.0], lw=2, label="secreted FGF4")
    axes1[row, 2].plot(results.times[existing], results.perceived[cell, existing],
                       color=[0.1, 0.5, 0.9], lw=2, label="perceived FGF4")
    axes1[row, 2].set_ylabel("activity / concentration")
end
axes1[1, 1].legend(frameon=false)
axes1[1, 2].legend(frameon=false)
for axis in axes1[3, :]
    axis.set_xlabel("time (a.u.)")
end
fig1.tight_layout()
fig1.savefig(joinpath(save_dir, "timeseries.pdf"))
PyPlot.close(fig1)

fig2 = PyPlot.figure(figsize=(7, 6))
ax2 = fig2.add_subplot(111, projection="3d")
for (fate, title, color) in ((0, "ICM", [0.5, 0.5, 0.5]),
                             (1, "Epi", [0.0, 0.8, 0.0]),
                             (2, "PrE", [0.8, 0.0, 0.8]))
    cells = findall(==(fate), final_fates)
    if !isempty(cells)
        ax2.scatter(results.positions[1, cells, end],
                    results.positions[2, cells, end],
                    results.positions[3, cells, end],
                    s=2000, c=[color], label=title, depthshade=true)
    end
end
ax2.set_axis_off()
fig2.tight_layout()
fig2.savefig(joinpath(save_dir, "3drender.pdf"))
PyPlot.close(fig2)

fractions = zeros(4, length(results.times))
for step in eachindex(results.times)
    active = results.totals[step]
    for fate in 0:2
        fractions[fate + 1, step] = 100 * count(==(fate), results.fates[1:active, step]) / active
    end
    fractions[4, step] = 100 * count(==(3), results.display[1:active, step]) / active
end
fig3, ax3 = PyPlot.subplots(figsize=(8, 5))
ax3.plot(results.times, fractions[1, :], color=[0.5, 0.5, 0.5], lw=3, label="ICM")
ax3.plot(results.times, fractions[2, :], color=[0.0, 0.8, 0.0], lw=3, label="Epi")
ax3.plot(results.times, fractions[3, :], color=[0.8, 0.0, 0.8], lw=3, label="PrE")
ax3.plot(results.times, fractions[4, :], color=[0.7, 0.7, 0.7], lw=2,
         linestyle="--", label="low-expression subset of ICM")
ax3.set_xlabel("time (a.u.)")
ax3.set_ylabel("% of current cells")
ax3.set_ylim(0, 105)
ax3.legend(frameon=false)
fig3.tight_layout()
fig3.savefig(joinpath(save_dir, "fate_progression_example.pdf"))
PyPlot.close(fig3)

fig4, ax4 = PyPlot.subplots(figsize=(5, 3))
ax4.plot(results.times, tosenberger_expression.(results.times),
         color=[0.2, 0.2, 0.2], lw=3)
ax4.set_xlabel("time (a.u.)")
ax4.set_ylabel("f(t)")
ax4.set_xlim(0, 60)
fig4.tight_layout()
fig4.savefig(joinpath(save_dir, "expression.pdf"))
PyPlot.close(fig4)

println("f(0)=", tosenberger_expression(0.0),
        ", f(60)=", tosenberger_expression(60.0))
