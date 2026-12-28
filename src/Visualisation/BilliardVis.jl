using LinearAlgebra
using Plots

function is_inside(x::AbstractVector{Float64}, xs::AbstractVector{SVector{2,Float64}})::Bool
    n = length(xs)
    inside = false
    px, py = x[1], x[2]

    for i in 1:n
        j = (i == n) ? 1 : i + 1
        x1, y1 = xs[i][1], xs[i][2]
        x2, y2 = xs[j][1], xs[j][2]

        # check if ray crosses the edge
        if ((y1 > py) != (y2 > py))
            xint = x1 + (py - y1) * (x2 - x1) / (y2 - y1 + eps())
            if px < xint
                inside = !inside
            end
        end
    end
    return inside
end


# Near-boundary quadrature spikes can dominate automatic colour limits.
function amplitude_limits(values, percentile)
    0 < percentile <= 1 || throw(ArgumentError("percentile must be in (0, 1]"))
    amplitudes = filter(isfinite, vec(values))
    isempty(amplitudes) && return (0.0, 1.0)
    upper = quantile!(amplitudes, percentile)
    upper > 0 || (upper = maximum(amplitudes))
    return (0.0, upper > 0 ? upper : 1.0)
end

"""
Plot |u| with the colour scale capped at the 99th percentile of finite
interior amplitudes. Use percentile=1.0 for the full range. Only the colour
limits change, so the colour bar retains the original amplitude units.
"""
function plot_billiard(xs::AbstractVector{SVector{2,Float64}}, ns::AbstractVector{SVector{2,Float64}},
    w::Vector{Float64}, k::Float64; tab=tabulate_hankel(xs, k), percentile=0.99)

    # setup
    num_pts = 200
    padding=0.05

    # tight plotting box from boundary with small padding
    X = reduce(hcat, xs)'                 # (N, 2)
    xmin, xmax = minimum(X[:,1]), maximum(X[:,1])
    ymin, ymax = minimum(X[:,2]), maximum(X[:,2])
    
    xlo, xhi = xmin - padding, xmax + padding
    ylo, yhi = ymin - padding, ymax + padding

    xgrid = range(xlo, xhi, length=num_pts)
    ygrid = range(ylo, yhi, length=num_pts)
    u_vals = Array{Float64}(undef, num_pts, num_pts)  # to store |u(x)|


    phi, _ = compute_phi(k, xs, ns, w, tab)

    @threads for i in eachindex(xgrid)
        x_val = xgrid[i]
        for (j, y_val) in enumerate(ygrid)
            x = SVector(x_val, y_val)
            # only compute u(x) if x is inside the boundary; otherwise, assign NaN
            if is_inside(x, xs)
                u_vals[j, i] = abs(u_interior(x, phi, xs, ns, w, k, tab)) # interior using tab here
            else
                u_vals[j, i] = NaN
            end
        end
    end

    # draw heatmap
    heatmap(xgrid, ygrid, u_vals,
        clims = amplitude_limits(u_vals, percentile),
        xlabel = "x",
        ylabel = "y",
        colorbar_title = "|u(x)|",
        aspect_ratio = 1)

end 
 