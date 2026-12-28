# Run separately so the solver test suite needs no graphics dependencies.
using Test, QuantumBilliards, Plots

@testset "Plots extension" begin
    @test Base.get_extension(QuantumBilliards, :QuantumBilliardsPlotsExt) !== nothing
    xs, ns, w, geometry = circle_info(40)
    spectrum = [2.405, 3.832, 5.136, 5.520]
    mktempdir() do dir
        for (i, p) in enumerate((plot_boundary(xs, ns, w; step=4),
                                 plot_billiard(xs, ns, w, first(spectrum)),
                                 plot_weylcomp(spectrum, geometry),
                                 plot_unfolded_spacings(spectrum, geometry),
                                 plot_unfolded_spacings(spectrum, geometry; overlay=true)))
            file = joinpath(dir, "$i.png")
            savefig(p, file)
            @test filesize(file) > 0
        end
    end
end
