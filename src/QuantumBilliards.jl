module QuantumBilliards

using LinearAlgebra
using SpecialFunctions   # for Hankel functions 
using StaticArrays
using Base.Threads
using StatsBase: quantile!
using KrylovKit

# smallest distance before jump term triggered
const TOL = 1e-24 # acceptable for the first few hundred eigenmodes, breaks krylov if too big 
const overpifour = 0.0795774715459


# Mesh files
include("BEM/Mesh/Cardioid.jl")
include("BEM/Mesh/Circle.jl")
include("BEM/Mesh/Rectangle.jl")
include("BEM/Mesh/Square.jl")
include("BEM/Mesh/Stadium.jl")

# BEM functions
include("BEM/Optimisations/Hankel.jl") # has to be first as contains HankelTable type
include("BEM/Optimisations/SingularValues.jl")
include("BEM/Kernel.jl")
include("BEM/Matrix.jl")
include("BEM/Resonances.jl")
include("BEM/Solver.jl")

# Spectral functions
include("Spectral/Weyl.jl")
include("Spectral/WignerDyson.jl")

# Near-boundary quadrature spikes can dominate automatic colour limits.
function amplitude_limits(values, percentile)
    0 < percentile <= 1 || throw(ArgumentError("percentile must be in (0, 1]"))
    amplitudes = filter(isfinite, vec(values))
    isempty(amplitudes) && return (0.0, 1.0)
    upper = quantile!(amplitudes, percentile)
    upper > 0 || (upper = maximum(amplitudes))
    return (0.0, upper > 0 ? upper : 1.0)
end

# Plots supplies the methods through the optional package extension.
function plot_boundary end
function plot_billiard end
function plot_weylcomp end
function plot_unfolded_spacings end

export TOL
export cardioid_info, circle_info, rect_info, square_info, stadium_info
export kernel_bem, build_BEM_matrix, resonant_modes, min_singular, tabulate_hankel, HankelTable
export weyl_convert, weyl_unfold, weyl_count
export plot_boundary, plot_billiard, plot_weylcomp, plot_unfolded_spacings

end
