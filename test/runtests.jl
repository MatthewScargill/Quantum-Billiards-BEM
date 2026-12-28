using Test, LinearAlgebra, SpecialFunctions
using QuantumBilliards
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

@testset "Spectrum blocks" begin
    xs, ns, w, _ = cardioid_info(40)
    tab = tabulate_hankel(xs, 1.0, 8.0)
    scan(workers, solver) = resonant_modes(1.0, 8.0, 101, xs, ns, w;
        solver, workers, tab, thresh=0.1)
    original = BLAS.get_num_threads()
    reference = scan(1, :dense)
    @test !isempty(reference)
    @test scan(3, :dense) == reference
    @test scan(3, :krylov) == reference
    @test BLAS.get_num_threads() == original
    @test_throws ArgumentError scan(0, :dense)
    @test_throws ErrorException Q.with_scan_blas(1) do
        @test BLAS.get_num_threads() == 1
        error("interrupted scan")
    end
    @test BLAS.get_num_threads() == original
end

@testset "Dirichlet ground states" begin
    @test Base.get_extension(Q, :QuantumBilliardsPlotsExt) === nothing
    xs, ns, w, _ = circle_info(64)
    @test sum(w) ≈ 2π
    @test all(n -> norm(n) ≈ 1, ns)
    @test all(dot(x, n) > 0 for (x, n) in zip(xs, ns))

    function ground_state(mesh, N, centre)
        x, n, weights, _ = mesh(N)
        only(resonant_modes(centre - 0.12, centre + 0.12, 121, x, n, weights; thresh=0.1))
    end
    # First zero of J₀ on the unit disk. The scan spacing is 0.002.
    root = 2.404825557695773
    coarse = ground_state(circle_info, 32, 2.4)
    fine = ground_state(circle_info, 96, 2.4)
    @test abs(fine - root) < abs(coarse - root)
    @test fine ≈ root atol=0.002
    @test ground_state(rect_info, 64, 3.85) ≈ π * sqrt(1.5) atol=0.003
end
