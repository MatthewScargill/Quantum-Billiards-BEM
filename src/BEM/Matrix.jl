# Cache only the k-independent parts of the weighted double-layer kernel.
function boundary_geometry(xs, ns, w)
    N = length(xs)
    @assert length(ns) == length(w) == N
    distances = Matrix{Float64}(undef, N, N)
    factors = similar(distances)
    @threads for j in 1:N
        y, n, weight = xs[j], ns[j], w[j]
        @inbounds for i in 1:N
            d = xs[i] - y
            r = norm(d)
            distances[i,j] = r
            factors[i,j] = r < TOL ? 0.0 : weight * dot(d, n) / r
        end
    end
    return distances, factors
end

function fill_scan_matrix!(A, k, H, distances, factors)
    @threads for j in axes(A, 2)
        @inbounds for i in axes(A, 1)
            r = distances[i,j]
            A[i,j] = if i == j
                -0.5
            elseif r < TOL
                0.0
            else
                (0.25im * k) * hankel_eval(H, k*r) * factors[i,j]
            end
        end
    end
    return A
end

function build_BEM_matrix(k::Float64, xs::AbstractVector{SVector{2,Float64}},
                          ns::AbstractVector{SVector{2,Float64}}, w::AbstractVector{Float64},
                          H::HankelTable, A::Matrix{ComplexF64}; interior::Bool=true)
    N = length(xs)
    @assert length(ns) == length(w) == N && size(A) == (N, N)
    jump = interior ? -0.5 : 0.5
    @threads for j in 1:N
        y, n, weight = xs[j], ns[j], w[j]
        @inbounds for i in 1:N
            A[i,j] = i == j ? jump : kernel_bem(xs[i], y, n, k, H) * weight
        end
    end
    return A
end

function build_BEM_matrix(k::Float64, xs::AbstractVector{SVector{2,Float64}},
                          ns::AbstractVector{SVector{2,Float64}}, w::AbstractVector{Float64},
                          H::HankelTable, interior::Bool=true)
    A = Matrix{ComplexF64}(undef, length(xs), length(xs))
    return build_BEM_matrix(k, xs, ns, w, H, A; interior=interior)
end
