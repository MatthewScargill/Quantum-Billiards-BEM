# BLAS thread counts are process-wide. Coordinate overlapping scans and
# restore the original setting even if a worker fails.
const scan_blas_lock = ReentrantLock()

function with_scan_blas(f, threads)
    lock(scan_blas_lock) do
        previous = BLAS.get_num_threads()
        try
            threads === nothing || BLAS.set_num_threads(threads)
            return f()
        finally
            threads === nothing || BLAS.set_num_threads(previous)
        end
    end
end

function scan_block!(min_sv, indices, ks, tab, distances, factors, dense)
    # Task-local state stays with this block even if the task changes threads.
    A = similar(distances, ComplexF64)
    v0 = nothing
    for t in indices
        fill_scan_matrix!(A, ks[t], tab, distances, factors)
        if dense
            min_sv[t] = last(svdvals!(A))
        else
            min_sv[t], v0 = min_singular(A; v0=v0)
        end
    end
end

"""
Scan contiguous blocks of wavenumbers using up to `workers` Julia tasks.
Each block uses one matrix and its own Krylov warm start. By default parallel
scans temporarily use one BLAS thread. Pass `blas_threads=nothing` to keep
the process setting, or `workers=1` for one sequential scan.
"""
function resonant_modes(k_min::Float64, k_max::Float64, num_k::Int64,
     xs::AbstractVector{SVector{2,Float64}}, ns::AbstractVector{SVector{2,Float64}}, 
     w::AbstractVector{Float64}; thresh=1e-2, solver::Symbol=:auto,
     workers::Int=Threads.nthreads(),
     blas_threads=min(workers, num_k, Threads.nthreads()) > 1 ? 1 : nothing,
     tab=tabulate_hankel(xs, k_min, k_max))

    solver in (:auto, :dense, :krylov) || throw(ArgumentError("unknown solver: $solver"))
    dense = solver == :dense || (solver == :auto && length(xs) <= 100)
    distances, factors = boundary_geometry(xs, ns, w)
    ks = range(k_min, k_max; length=num_k)
    min_sv = Vector{Float64}(undef, num_k)
    workers > 0 || throw(ArgumentError("workers must be positive"))
    if blas_threads !== nothing && !(blas_threads isa Integer && blas_threads > 0)
        throw(ArgumentError("blas_threads must be positive or nothing"))
    end
    blocks = min(workers, num_k, Threads.nthreads())
    with_scan_blas(blas_threads) do
        if blocks <= 1
            scan_block!(min_sv, eachindex(ks), ks, tab, distances, factors, dense)
        else
            @sync for b in 1:blocks
                indices = (fld((b-1)*num_k, blocks)+1):fld(b*num_k, blocks)
                Threads.@spawn scan_block!(min_sv, indices, ks, tab, distances, factors, dense)
            end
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
