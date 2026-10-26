cd(@__DIR__)
using Statistics
import PyPlot

include("constants/constants_biochemical.jl")
include("utils/model_utils.jl")

cwd = pwd()
foldername = basename(cwd)
basepath = dirname(dirname(cwd))
save_dir = joinpath(basepath, "results", foldername)
mkpath(save_dir)

seed = 2017
h = 0.01
mh = 0.1
tmax = 50.0

### SIMULATION ###
@time results = bessonnard_simulation(seed; h=h, mh=mh, tmax=tmax)
### END SIMULATION ###

final = results.history[:, :, end]
fates = [bessonnard_fate(final[1, cell], final[2, cell])
         for cell in 1:number_of_cells]
println("ICM, Epi, PrE: ", [count(==(fate), fates) for fate in 0:2])

### PLOTTING ###
PyPlot.close("all")
PyPlot.matplotlib[:rc]("font", size=16)

# Published Figure 3 shows NANOG and GATA6 trajectories in individual cells.
fig1, axes1 = PyPlot.subplots(1, 3, figsize=(13, 4))
for (axis, fate, title) in zip(axes1, (0, 1, 2), ("ICM", "Epi", "PrE"))
    cell = findfirst(==(fate), fates)
    if !isnothing(cell)
        axis.plot(results.times, results.history[1, cell, :],
                  color=[0.0, 0.8, 0.0], lw=3, label="NANOG")
        axis.plot(results.times, results.history[2, cell, :],
                  color=[0.8, 0.0, 0.8], lw=3, label="GATA6")
        axis.set_title("$title cell $cell")
    else
        axis.set_title("No $title cell")
    end
    axis.set_xlabel("time")
    axis.set_ylabel("concentration (a.u.)")
end
axes1[1].legend(frameon=false)
fig1.tight_layout()
fig1.savefig(joinpath(save_dir, "timeseries.pdf"))
PyPlot.close(fig1)

# Fixed 5×5 positions, with the periodic grid represented as a square.
colors = PyPlot.matplotlib[:colors][:ListedColormap](
    [[0.7, 0.7, 0.7], [0.0, 0.8, 0.0], [0.8, 0.0, 0.8]])
fig2, ax2 = PyPlot.subplots(figsize=(5, 5))
ax2.imshow(reshape(fates, grid_width, grid_width), cmap=colors,
           vmin=0, vmax=2, interpolation="nearest")
ax2.set_xticks(0:4)
ax2.set_yticks(0:4)
ax2.set_xticklabels(1:5)
ax2.set_yticklabels(1:5)
ax2.set_xlabel("grid column")
ax2.set_ylabel("grid row")
ax2.set_title("Final cell fates")
fig2.tight_layout()
fig2.savefig(joinpath(save_dir, "fate_grid.pdf"))
PyPlot.close(fig2)

fractions = zeros(3, length(results.times))
for step in eachindex(results.times)
    current_fates = [bessonnard_fate(results.history[1, cell, step],
                                     results.history[2, cell, step])
                     for cell in 1:number_of_cells]
    for fate in 0:2
        fractions[fate + 1, step] = 100 * count(==(fate), current_fates) /
                                    number_of_cells
    end
end
fig3, ax3 = PyPlot.subplots(figsize=(8, 5))
ax3.plot(results.times, fractions[1, :], color=[0.5, 0.5, 0.5], lw=3, label="ICM")
ax3.plot(results.times, fractions[2, :], color=[0.0, 0.8, 0.0], lw=3, label="Epi")
ax3.plot(results.times, fractions[3, :], color=[0.8, 0.0, 0.8], lw=3, label="PrE")
ax3.set_xlabel("time")
ax3.set_ylabel("% of cells")
ax3.set_ylim(0, 100)
ax3.legend(frameon=false)
fig3.tight_layout()
fig3.savefig(joinpath(save_dir, "fate_progression_example.pdf"))
PyPlot.close(fig3)
