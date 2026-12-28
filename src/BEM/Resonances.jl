using LinearAlgebra
using SpecialFunctions
using .QuantumBilliards
using Base.Threads

function resonant_modes(k_min::Float64, k_max::Float64, num_k::Int64,
     xs::AbstractVector{SVector{2,Float64}}, ns::AbstractVector{SVector{2,Float64}}, 
     w::AbstractVector{Float64}; thresh=1e-2, solver::Symbol=:auto,
     tab=tabulate_hankel(xs, k_min, k_max))

    solver in (:auto, :dense, :krylov) || throw(ArgumentError("unknown solver: $solver"))
    dense = solver == :dense || (solver == :auto && length(xs) <= 100)
    distances, factors = boundary_geometry(xs, ns, w)
    A = similar(distances, ComplexF64)
    ks = range(k_min, k_max; length=num_k)
    min_sv = Vector{Float64}(undef, num_k)
    v0 = nothing
    for (t, k) in enumerate(ks)
        fill_scan_matrix!(A, k, tab, distances, factors)
        if dense
            # The next iteration overwrites every entry of A.
            min_sv[t] = last(svdvals!(A))
        else
            min_sv[t], v0 = min_singular(A; v0=v0)
        end
    end

    # naive peak picker on downward spikes
    idx = sizehint!(Int[], length(ks)÷10)
    for i in 2:length(min_sv)-1
        if min_sv[i] < min(min_sv[i-1], min_sv[i+1]) && min_sv[i] < thresh
            push!(idx, i)
        end
    end

    return ks[idx]
end
