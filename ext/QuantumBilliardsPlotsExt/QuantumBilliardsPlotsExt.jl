module QuantumBilliardsPlotsExt

using Base.Threads: @threads
using StaticArrays: SVector
using StatsBase: Histogram, fit
using Plots: bar, heatmap, plot, plot!
using QuantumBilliards: amplitude_limits, compute_phi, u_interior, tabulate_hankel,
    weyl_count, weyl_convert, weyl_unfold, spectrum_spacings
import QuantumBilliards: plot_boundary, plot_billiard, plot_unfolded_spacings, plot_weylcomp

include("boundaryVis.jl")
include("BilliardVis.jl")
include("SpacingVis.jl")
include("WeylComp.jl")

end
