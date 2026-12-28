using Test, LinearAlgebra, SpecialFunctions
include("../src/QuantumBilliards.jl")
using .QuantumBilliards
const Q = QuantumBilliards

@testset "Cardioid resonance scan" begin
    xs, ns, w, _ = cardioid_info(100)
    tab = tabulate_hankel(xs, 1.0, 15.0)
    for z in exp.(range(-12.0, 4.0; length=200))
        @test Q.hankel_eval(tab, z) ≈ besselh(1, 1, z) rtol=1e-9
    end
    geometry = Q.boundary_geometry(xs, ns, w)
    A = build_BEM_matrix(6.4, xs, ns, w, tab)
    @test Q.fill_scan_matrix!(similar(A), 6.4, tab, geometry...) ≈ A
    @test all(==(0.5), diag(build_BEM_matrix(6.4, xs, ns, w, tab, false)))
    scan(solver) = resonant_modes(1.0, 15.0, 300, xs, ns, w; solver, tab)
    modes = scan(:auto)
    @test length(modes) == 30
    @test modes == scan(:krylov)
end

@testset "Billiard colour limits" begin
    field = [NaN 1.0; 2.0 100.0]
    @test Q.amplitude_limits(field, 0.5) == (0.0, 2.0)
    @test Q.amplitude_limits(field, 1.0) == (0.0, 100.0)
    @test Q.amplitude_limits(zeros(2, 2), 0.99) == (0.0, 1.0)
    @test isnan(field[1]) && field[end] == 100.0
    @test_throws ArgumentError Q.amplitude_limits(field, 0.0)
end
