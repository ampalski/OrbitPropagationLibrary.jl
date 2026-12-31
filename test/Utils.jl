@testset "LinearAlgebra bindings" begin
    LA = OrbitPropagationLibrary.LinearAlgebra

    @test OrbitPropagationLibrary.cross === LA.cross
    @test OrbitPropagationLibrary.dot === LA.dot
    @test OrbitPropagationLibrary.norm === LA.norm
    @test OrbitPropagationLibrary.normalize === LA.normalize
    @test !isdefined(OrbitPropagationLibrary, :unit)
end

@testset "Vector utilities and callers" begin
    SA = OrbitPropagationLibrary.SA
    SVector = OrbitPropagationLibrary.SVector
    μ = OrbitPropagationLibrary.μ

    # anglevec uses LinearAlgebra.dot and LinearAlgebra.norm
    @test OrbitPropagationLibrary.anglevec(SA[1.0, 0.0, 0.0], SA[0.0, 1.0, 0.0]) ≈ π / 2
    @test OrbitPropagationLibrary.anglevec([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]) ≈ π / 4

    # _state_to_classical uses LinearAlgebra.cross, dot, and norm
    r_ell = SA[7000.0, 1000.0, 500.0]
    v_ell = SA[-1.0, 7.5, 1.2]
    coe_s = OrbitPropagationLibrary._state_to_classical(r_ell, v_ell)
    coe_v = OrbitPropagationLibrary._state_to_classical(collect(r_ell), collect(v_ell))
    @test coe_s isa SVector{7, Float64}
    @test coe_s ≈ coe_v

    # universalkepler parabolic (cross, norm) and hyperbolic (dot, norm) branches
    r_par = SA[7000.0, 0.0, 0.0]
    v_par = SA[0.0, sqrt(2 * μ / 7000.0), 0.0]
    rp, vp = universalkepler(r_par, v_par, 600.0, μ)
    @test rp isa SVector{3, Float64} && vp isa SVector{3, Float64}
    @test all(isfinite, rp) && all(isfinite, vp)

    r_hyp = SA[7000.0, 1000.0, 500.0]
    v_hyp = SA[-1.0, 12.0, 1.2]
    rh, vh = universalkepler(r_hyp, v_hyp, 600.0, μ)
    @test rh isa SVector{3, Float64} && vh isa SVector{3, Float64}
    @test all(isfinite, rh) && all(isfinite, vh)

    # force_model with drag exercises LinearAlgebra.cross and norm
    jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
    x0 = SA[6800.0, 0.0, 0.0, 0.0, 7.6, 0.5]
    opts = build_numerical_options(
        use_non_spherical = true,
        use_third_body_sun = true,
        use_third_body_moon = true,
        use_solar_radiation_pressure = true,
        use_drag = true,
        degree = 4,
        order = 4,
    )
    dx = OrbitPropagationLibrary.force_model(x0, (jd0, opts), 0.0)
    @test length(dx) == 6 && all(isfinite, dx)
end

@testset "Shadow fraction" begin
    SA = OrbitPropagationLibrary.SA
    AU = OrbitPropagationLibrary.AU
    REarth = OrbitPropagationLibrary.REarth
    RSun = OrbitPropagationLibrary.RSun
    _sf = OrbitPropagationLibrary._shadowfraction

    r_sun = SA[AU, 0.0, 0.0]

    # Sunward side (full sunlight)
    @test _sf(SA[7000.0, 0.0, 0.0], r_sun) == 1.0

    # Night side well outside penumbra (full sunlight)
    @test _sf(SA[-7000.0, 20000.0, 0.0], r_sun) == 1.0

    # Deep umbra, exactly collinear (c == 0)
    @test _sf(SA[-7000.0, 0.0, 0.0], r_sun) == 0.0

    # Regression: grazing umbra state that previously triggered sqrt(DomainError)
    r_grazing = SA[-2385.0707819027957, 551.027207048893, -6511.397175322348]
    r_sun_grazing = SA[1.4544269798837447e8, 3.2059204566684674e7, 1.3899366255223896e7]
    @test _sf(r_grazing, r_sun_grazing) == 0.0

    # Penumbra sweep: smooth, monotonic transition from 0.0 to 1.0 across the boundary
    x_behind = -3000.0
    y_vals = range(6340.0, 6420.0; length = 200)
    νs = [_sf(SA[x_behind, y, 0.0], r_sun) for y in y_vals]
    @test νs[1] == 0.0
    @test νs[end] == 1.0
    @test any(v -> 0.0 < v < 1.0, νs)
    @test all(diff(νs) .>= 0.0)

    # Annular eclipse beyond the umbra apex (~1.38e6 km behind Earth)
    r_ann = SA[-2.0e6, 0.0, 0.0]
    a_ann = asin(RSun / (AU + 2.0e6))
    b_ann = asin(REarth / 2.0e6)
    @test _sf(r_ann, r_sun) ≈ 1.0 - (b_ann / a_ann)^2
end
