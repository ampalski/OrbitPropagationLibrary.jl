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

    # Preallocated NRLMSIS workspace gives identical results with fewer allocations
    ws = OrbitPropagationLibrary.getMsisWorkspace()
    dx_ws1 = OrbitPropagationLibrary.force_model(x0, (jd0, opts, ws), 0.0)
    dx_ws2 = OrbitPropagationLibrary.force_model(x0, (jd0, opts, ws), 0.0)
    @test dx_ws1 == dx
    @test dx_ws2 == dx

    opts_drag_only = build_numerical_options(use_drag = true)
    # Warm up before measuring allocations
    OrbitPropagationLibrary.force_model(x0, (jd0, opts_drag_only), 0.0)
    OrbitPropagationLibrary.force_model(x0, (jd0, opts_drag_only, ws), 0.0)
    alloc_no_ws = @allocated OrbitPropagationLibrary.force_model(x0, (jd0, opts_drag_only), 0.0)
    alloc_ws = @allocated OrbitPropagationLibrary.force_model(x0, (jd0, opts_drag_only, ws), 0.0)
    @test alloc_ws < alloc_no_ws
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

@testset "SOFA v0.4 parametric types, MJDate, and frames" begin
    SA = OrbitPropagationLibrary.SA
    jd0, mjd0 = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
    jdf, mjdf = datevec2jdate([2020.0, 1, 10, 20, 0, 0])
    x0 = SA[6800.0, 1000.0, 500.0, -1.0, 7.5, 1.2]

    # Concrete field types on parameterized OPL structs
    s_jd = build_cartesian_state(x0, jd0, :J2000)
    o_jd = build_base_output(-1.0, [:state], :J2000, jdf)
    opts = build_numerical_options(
        use_non_spherical = true,
        use_third_body_sun = true,
        use_third_body_moon = true,
        use_solar_radiation_pressure = true,
        use_drag = true,
        degree = 4,
        order = 4,
    )
    in_tb = build_twobody_input(s_jd, o_jd)
    in_num = build_numerical_input(s_jd, opts, o_jd)

    @test all(isconcretetype, fieldtypes(typeof(s_jd)))
    @test all(isconcretetype, fieldtypes(typeof(o_jd)))
    @test all(isconcretetype, fieldtypes(typeof(in_tb)))
    @test all(isconcretetype, fieldtypes(typeof(in_num)))

    # Non-Float64 SVector preserved without splatting
    s_f32 = build_cartesian_state(SA[6800.0f0, 0.0f0, 0.0f0, 0.0f0, 7.6f0, 0.5f0], jd0, :J2000)
    @test eltype(s_f32.state) === Float32

    # MJDate-MJDate and mixed JDate/MJDate match JDate-JDate
    ref_tb = propagate(in_tb).state[1]
    ref_num = propagate(in_num).state[1]

    s_mjd = build_cartesian_state(x0, mjd0, :J2000)
    o_mjd = build_base_output(-1.0, [:state], :J2000, mjdf)
    @test propagate(build_twobody_input(s_mjd, o_mjd)).state[1] ≈ ref_tb atol = 1.0e-12
    @test propagate(build_twobody_input(s_jd, o_mjd)).state[1] ≈ ref_tb atol = 1.0e-12
    @test propagate(build_twobody_input(s_mjd, o_jd)).state[1] ≈ ref_tb atol = 1.0e-12
    @test propagate(build_numerical_input(s_mjd, opts, o_mjd)).state[1] ≈ ref_num atol = 1.0e-9
    @test propagate(build_numerical_input(s_jd, opts, o_mjd)).state[1] ≈ ref_num atol = 1.0e-9
    @test propagate(build_numerical_input(s_mjd, opts, o_jd)).state[1] ≈ ref_num atol = 1.0e-9

    # Non-J2000 input and output frames (ITRF <-> J2000) for both propagators
    x0_itrf = convert_state(x0, :J2000, :ITRF, jd0)
    s_itrf = build_cartesian_state(x0_itrf, jd0, :ITRF)
    o_itrf = build_base_output(-1.0, [:state], :ITRF, jdf)

    out_tb_itrf = propagate(build_twobody_input(s_itrf, o_itrf)).state[1]
    out_num_itrf = propagate(build_numerical_input(s_itrf, opts, o_itrf)).state[1]
    @test out_tb_itrf ≈ convert_state(ref_tb, :J2000, :ITRF, jdf) atol = 1.0e-8
    @test out_num_itrf ≈ convert_state(ref_num, :J2000, :ITRF, jdf) atol = 1.0e-6
end

struct _TestDual <: Real
    val::Float64
    der::Float64
end
_TestDual(x::Real) = _TestDual(Float64(x), 0.0)
_TestDual(x::_TestDual) = x
Base.promote_rule(::Type{_TestDual}, ::Type{<:Real}) = _TestDual
Base.convert(::Type{_TestDual}, x::Real) = _TestDual(Float64(x), 0.0)
Base.convert(::Type{_TestDual}, x::_TestDual) = x
Base.float(::Type{_TestDual}) = _TestDual
Base.float(x::_TestDual) = x
Base.real(x::_TestDual) = x
Base.zero(::Type{_TestDual}) = _TestDual(0.0, 0.0)
Base.one(::Type{_TestDual}) = _TestDual(1.0, 0.0)
Base.oneunit(::Type{_TestDual}) = _TestDual(1.0, 0.0)
Base.iszero(x::_TestDual) = iszero(x.val) && iszero(x.der)
Base.nextfloat(x::_TestDual) = _TestDual(nextfloat(x.val), x.der)
Base.prevfloat(x::_TestDual) = _TestDual(prevfloat(x.val), x.der)
Base.eps(::Type{_TestDual}) = eps(Float64)
Base.eps(x::_TestDual) = eps(x.val)
Base.floatmin(::Type{_TestDual}) = _TestDual(floatmin(Float64), 0.0)
Base.floatmax(::Type{_TestDual}) = _TestDual(floatmax(Float64), 0.0)
Base.typemax(::Type{_TestDual}) = _TestDual(Inf, 0.0)
Base.typemin(::Type{_TestDual}) = _TestDual(-Inf, 0.0)
Base.isfinite(x::_TestDual) = isfinite(x.val) && isfinite(x.der)
Base.isnan(x::_TestDual) = isnan(x.val)
Base.isinf(x::_TestDual) = isinf(x.val)
Base.sign(x::_TestDual) = _TestDual(sign(x.val), 0.0)
Base.copysign(x::_TestDual, y::_TestDual) = signbit(x.val) == signbit(y.val) ? x : -x
Base.signbit(x::_TestDual) = signbit(x.val)
Base.:+(a::_TestDual, b::_TestDual) = _TestDual(a.val + b.val, a.der + b.der)
Base.:-(a::_TestDual, b::_TestDual) = _TestDual(a.val - b.val, a.der - b.der)
Base.:-(a::_TestDual) = _TestDual(-a.val, -a.der)
Base.:*(a::_TestDual, b::_TestDual) = _TestDual(a.val * b.val, a.val * b.der + a.der * b.val)
Base.:/(a::_TestDual, b::_TestDual) = _TestDual(a.val / b.val, (a.der * b.val - a.val * b.der) / b.val^2)
Base.abs(a::_TestDual) = a.val < 0 ? -a : a
Base.abs2(a::_TestDual) = a * a
Base.sqrt(a::_TestDual) = (s = sqrt(a.val); _TestDual(s, a.der / (2s)))
Base.hypot(a::_TestDual, b::_TestDual) = sqrt(a * a + b * b)
Base.sin(a::_TestDual) = _TestDual(sin(a.val), cos(a.val) * a.der)
Base.cos(a::_TestDual) = _TestDual(cos(a.val), -sin(a.val) * a.der)
Base.sincos(a::_TestDual) = (sin(a), cos(a))
Base.sind(a::_TestDual) = _TestDual(sind(a.val), cosd(a.val) * deg2rad(a.der))
Base.cosd(a::_TestDual) = _TestDual(cosd(a.val), -sind(a.val) * deg2rad(a.der))
Base.tan(a::_TestDual) = (t = tan(a.val); _TestDual(t, (1 + t^2) * a.der))
Base.cot(a::_TestDual) = (c = cot(a.val); _TestDual(c, -(1 + c^2) * a.der))
Base.sinh(a::_TestDual) = _TestDual(sinh(a.val), cosh(a.val) * a.der)
Base.cosh(a::_TestDual) = _TestDual(cosh(a.val), sinh(a.val) * a.der)
Base.exp(a::_TestDual) = (e = exp(a.val); _TestDual(e, e * a.der))
Base.log(a::_TestDual) = _TestDual(log(a.val), a.der / a.val)
Base.log10(a::_TestDual) = _TestDual(log10(a.val), a.der / (a.val * log(10.0)))
Base.log2(a::_TestDual) = _TestDual(log2(a.val), a.der / (a.val * log(2.0)))
Base.asin(a::_TestDual) = _TestDual(asin(a.val), a.der / sqrt(1 - a.val^2))
Base.acos(a::_TestDual) = _TestDual(acos(a.val), -a.der / sqrt(1 - a.val^2))
Base.atan(a::_TestDual) = _TestDual(atan(a.val), a.der / (1 + a.val^2))
Base.acot(a::_TestDual) = _TestDual(acot(a.val), -a.der / (1 + a.val^2))
Base.atan(y::_TestDual, x::_TestDual) = _TestDual(atan(y.val, x.val), (x.val * y.der - y.val * x.der) / (x.val^2 + y.val^2))
Base.atand(y::_TestDual, x::_TestDual) = _TestDual(atand(y.val, x.val), rad2deg((x.val * y.der - y.val * x.der) / (x.val^2 + y.val^2)))
Base.floor(a::_TestDual) = _TestDual(floor(a.val), 0.0)
Base.floor(::Type{T}, a::_TestDual) where {T <: Integer} = floor(T, a.val)
Base.ceil(a::_TestDual) = _TestDual(ceil(a.val), 0.0)
Base.trunc(a::_TestDual) = _TestDual(trunc(a.val), 0.0)
Base.trunc(::Type{T}, a::_TestDual) where {T <: Integer} = trunc(T, a.val)
Base.round(a::_TestDual) = _TestDual(round(a.val), 0.0)
Base.round(a::_TestDual, r::RoundingMode) = _TestDual(round(a.val, r), 0.0)
Base.rem2pi(a::_TestDual, r::RoundingMode) = _TestDual(rem2pi(a.val, r), a.der)
Base.rem(a::_TestDual, b::_TestDual) = _TestDual(rem(a.val, b.val), a.der)
Base.:<(a::_TestDual, b::_TestDual) = a.val < b.val
Base.:<=(a::_TestDual, b::_TestDual) = a.val <= b.val
Base.isless(a::_TestDual, b::_TestDual) = isless(a.val, b.val)
# Match ForwardDiff.Dual's primal-only == semantics
Base.:(==)(a::_TestDual, b::_TestDual) = a.val == b.val
Base.div(a::_TestDual, b::_TestDual, r::RoundingMode) = div(a.val, b.val, r)
Base.:^(a::_TestDual, b::_TestDual) = _TestDual(a.val^b.val, a.val^b.val * (b.val * a.der / a.val + log(a.val) * b.der))
Base.:^(a::_TestDual, n::Integer) = _TestDual(a.val^n, n * a.val^(n - 1) * a.der)
Base.max(a::_TestDual, b::_TestDual) = a.val >= b.val ? a : b
Base.min(a::_TestDual, b::_TestDual) = a.val <= b.val ? a : b
OrbitPropagationLibrary.SciMLBase.value(x::_TestDual) = x.val

@testset "Generic Real / Dual-number propagation" begin
    SA = OrbitPropagationLibrary.SA
    SVector = OrbitPropagationLibrary.SVector
    μ = OrbitPropagationLibrary.μ
    REarth = OrbitPropagationLibrary.REarth

    # lla equatorial regression check (z == 0 previously skipped the loop)
    lat_eq, lon_eq, alt_eq = OrbitPropagationLibrary.lla(SA[6800.0, 0.0, 0.0])
    @test lat_eq == 0.0
    @test lon_eq == 0.0
    @test alt_eq ≈ 6800.0 - REarth

    # Utils: wrapto2pi, wraptopi, Rx, lla, _shadowfraction with duals
    θ = _TestDual(0.3, 1.0)
    w2pi = OrbitPropagationLibrary.wrapto2pi(θ)
    wpi = OrbitPropagationLibrary.wraptopi(θ)
    @test w2pi.val == θ.val && w2pi.der == θ.der
    @test wpi.val == θ.val && wpi.der == θ.der
    R = OrbitPropagationLibrary.Rx(θ)
    @test eltype(R) === _TestDual
    @test R[2, 2].der ≈ -sin(0.3)

    # _shadowfraction returns T (not Float64) in sunlit and umbra branches
    r_sun_au = SA[OrbitPropagationLibrary.AU, 0.0, 0.0]
    sf_sun = OrbitPropagationLibrary._shadowfraction(SA[_TestDual(7000.0, 1.0), _TestDual(0.0, 0.0), _TestDual(0.0, 0.0)], r_sun_au)
    sf_umb = OrbitPropagationLibrary._shadowfraction(SA[_TestDual(-7000.0, 1.0), _TestDual(0.0, 0.0), _TestDual(0.0, 0.0)], r_sun_au)
    @test sf_sun isa _TestDual && sf_sun.val == 1.0 && sf_sun.der == 0.0
    @test sf_umb isa _TestDual && sf_umb.val == 0.0 && sf_umb.der == 0.0

    # lla derivative accuracy vs finite difference
    p_lla = SA[6800.0, 1000.0, 2000.0]
    lat_d, lon_d, alt_d = OrbitPropagationLibrary.lla(SA[_TestDual(6800.0, 1.0), _TestDual(1000.0, 0.0), _TestDual(2000.0, 0.0)])
    @test lat_d isa _TestDual && lon_d isa _TestDual && alt_d isa _TestDual
    @test isfinite(alt_d)
    ε_lla = 1.0e-2
    lla_p = OrbitPropagationLibrary.lla(p_lla + SA[ε_lla, 0.0, 0.0])
    lla_m = OrbitPropagationLibrary.lla(p_lla - SA[ε_lla, 0.0, 0.0])
    @test lat_d.der ≈ (lla_p[1] - lla_m[1]) / (2 * ε_lla) atol = 1.0e-10
    @test lon_d.der ≈ (lla_p[2] - lla_m[2]) / (2 * ε_lla) atol = 1.0e-10
    @test alt_d.der ≈ (lla_p[3] - lla_m[3]) / (2 * ε_lla) atol = 1.0e-10

    # _srpaccel umbra returns zero SVector{3, T}
    opts_srp = build_numerical_options(use_solar_radiation_pressure = true, area = _TestDual(2.0, 1.0), mass = 100.0)
    @test eltype(opts_srp) === _TestDual
    a_umb = OrbitPropagationLibrary._srpaccel(SA[-7000.0, 0.0, 0.0], SA[OrbitPropagationLibrary.AU, 0.0, 0.0], opts_srp)
    @test a_umb isa SVector{3, _TestDual}
    @test all(v -> v.val == 0.0 && v.der == 0.0, a_umb)

    # force_model with all perturbations (including non-spherical gravity + drag) and Dual state + options
    jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
    jdf, _ = datevec2jdate([2020.0, 1, 10, 19, 10, 0])
    x0_f = SA[6800.0, 100.0, 50.0, -0.5, 7.6, 0.5]
    x0_d = SA[_TestDual(6800.0, 1.0), _TestDual(100.0, 0.0), _TestDual(50.0, 0.0), _TestDual(-0.5, 0.0), _TestDual(7.6, 0.0), _TestDual(0.5, 0.0)]

    opts_all_d = build_numerical_options(
        use_non_spherical = true,
        use_third_body_sun = true,
        use_third_body_moon = true,
        use_solar_radiation_pressure = true,
        use_drag = true,
        area = _TestDual(10.0, 0.0),
        mass = 1000.0,
        degree = 4,
        order = 4,
    )
    ws_d = OrbitPropagationLibrary.getMsisWorkspace(_TestDual)
    dx_d = OrbitPropagationLibrary.force_model(x0_d, (jd0, opts_all_d, ws_d), _TestDual(0.0, 0.0))
    @test dx_d isa SVector{6, _TestDual}
    @test all(isfinite, dx_d)

    # Finite-difference check on force_model ∂a/∂x₁ (with non-spherical gravity)
    opts_ns = build_numerical_options(use_non_spherical = true, degree = 4, order = 4)
    dx_ns_d = OrbitPropagationLibrary.force_model(x0_d, (jd0, opts_ns), 0.0)
    ε = 1.0e-5
    dx_plus = OrbitPropagationLibrary.force_model(x0_f + SA[ε, 0.0, 0.0, 0.0, 0.0, 0.0], (jd0, opts_ns), 0.0)
    dx_minus = OrbitPropagationLibrary.force_model(x0_f - SA[ε, 0.0, 0.0, 0.0, 0.0, 0.0], (jd0, opts_ns), 0.0)
    fd_der = (dx_plus - dx_minus) / (2 * ε)
    @test [d.der for d in dx_ns_d] ≈ collect(fd_der) rtol = 1.0e-6

    # universalkepler with SVector and Vector Duals, plus derivative checks (elliptic, small dt, parabolic)
    r_uk, v_uk = universalkepler(x0_d[SA[1, 2, 3]], x0_d[SA[4, 5, 6]], _TestDual(600.0, 0.0), μ)
    @test r_uk isa SVector{3, _TestDual} && v_uk isa SVector{3, _TestDual}
    @test all(isfinite, r_uk) && all(isfinite, v_uk)

    r_uk_vec, v_uk_vec = universalkepler(collect(x0_d[SA[1, 2, 3]]), collect(x0_d[SA[4, 5, 6]]), 600.0, μ)
    @test [x.val for x in r_uk_vec] == [x.val for x in r_uk]
    @test [x.der for x in r_uk_vec] == [x.der for x in r_uk]

    # Elliptic universalkepler ∂r/∂x₁ accuracy vs FD
    ε_uk = 1.0e-2
    r_uk_p, _ = universalkepler(x0_f[SA[1, 2, 3]] + SA[ε_uk, 0.0, 0.0], x0_f[SA[4, 5, 6]], 600.0, μ)
    r_uk_m, _ = universalkepler(x0_f[SA[1, 2, 3]] - SA[ε_uk, 0.0, 0.0], x0_f[SA[4, 5, 6]], 600.0, μ)
    @test [x.der for x in r_uk] ≈ collect((r_uk_p - r_uk_m) / (2 * ε_uk)) rtol = 1.0e-9

    # Small-dt (|Psi| <= 1e-6) universalkepler derivative matches numerical propagation
    # (1 ULP of 1.0 divided by ~1.27e-8 gives ~1.75e-8 floor on x.der - 1.0)
    r_sm_d, _ = universalkepler(x0_d[SA[1, 2, 3]], x0_d[SA[4, 5, 6]], 0.1, μ)
    jdf_sm = JDate(SA[jd0.epoch[1], jd0.epoch[2] + 0.1 / 86400.0], jd0.system)
    r_sm_num = propagate(build_numerical_input(
        build_cartesian_state(x0_d, jd0, :J2000),
        build_numerical_options(),
        build_base_output(-1.0, [:pos], :J2000, jdf_sm),
    )).pos[1]
    @test [x.der - (i == 1 ? 1.0 : 0.0) for (i, x) in enumerate(r_sm_d)] ≈
        [x.der - (i == 1 ? 1.0 : 0.0) for (i, x) in enumerate(r_sm_num)] rtol = 1.0e-7

    # Parabolic universalkepler ∂r/∂r₀ matches Tsit5 numerical two-body propagation
    r_par_d = SA[_TestDual(7000.0, 1.0), _TestDual(0.0, 0.0), _TestDual(0.0, 0.0)]
    v_par_d = SA[_TestDual(0.0, 0.0), _TestDual(sqrt(2 * μ / 7000.0), 0.0), _TestDual(0.0, 0.0)]
    rp_uk_d, _ = universalkepler(r_par_d, v_par_d, 600.0, μ)
    jdf_600 = JDate(SA[jd0.epoch[1], jd0.epoch[2] + 600.0 / 86400.0], jd0.system)
    rp_num_d = propagate(build_numerical_input(
        build_cartesian_state(vcat(r_par_d, v_par_d), jd0, :J2000),
        build_numerical_options(),
        build_base_output(-1.0, [:pos], :J2000, jdf_600),
    )).pos[1]
    @test [x.der for x in rp_uk_d] ≈ [x.der for x in rp_num_d] rtol = 1.0e-9

    # Drag with ρ == 0 (alt > 1000 km) and zero relative velocity produces finite derivatives
    P_g = mod2j200076_matrix(jd0)
    N_g = tod2mod76_matrix(jd0)
    R_g = pef2tod76_matrix(jd0)
    W_g = itrf2pef76_matrix(jd0)
    pos_geo_ecef = SA[42164.0, 0.0, 0.0]
    pos_geo_j2000 = P_g * N_g * R_g * W_g * pos_geo_ecef
    vel_geo_j2000 = P_g * N_g * R_g * OrbitPropagationLibrary.cross(OrbitPropagationLibrary.ω_earth, pos_geo_ecef)
    x_geo_d = SA[
        _TestDual(pos_geo_j2000[1], 1.0), _TestDual(pos_geo_j2000[2], 0.0), _TestDual(pos_geo_j2000[3], 0.0),
        _TestDual(vel_geo_j2000[1], 0.0), _TestDual(vel_geo_j2000[2], 0.0), _TestDual(vel_geo_j2000[3], 0.0),
    ]
    dx_geo_d = OrbitPropagationLibrary.force_model(x_geo_d, (jd0, build_numerical_options(use_drag = true)), 0.0)
    @test all(isfinite, dx_geo_d)

    # _output_times preserves totalTime Dual partial when Δt divides totalTime evenly, and handles Δt > totalTime
    jdf_1day_d = JDate(SA[jd0.epoch[1] + 1.0, _TestDual(jd0.epoch[2], 1.0 / 86400.0)], jd0.system)
    s0_f = build_cartesian_state(x0_f, jd0, :J2000)
    df_1day = propagate(build_twobody_input(s0_f, build_base_output(3600.0, [:state], :J2000, jdf_1day_d)))
    @test length(df_1day.time) == 24
    @test df_1day.time[end].der ≈ 1.0
    @test [x.der for x in df_1day.state[end]][1:3] ≈ [x.val for x in df_1day.state[end]][4:6] rtol = 1.0e-9

    df_big_dt = propagate(build_twobody_input(s0_f, build_base_output(1200.0, [:state], :J2000, jdf_600)))
    @test length(df_big_dt.time) == 1 && df_big_dt.time[1] ≈ 600.0

    # Full propagate with Dual state (TwoBody & Numerical, :state and :coe outputs)
    s0_d = build_cartesian_state(x0_d, jd0, :J2000)
    out_cfg = build_base_output(-1.0, [:state, :coe], :J2000, jdf)

    df_tb = propagate(build_twobody_input(s0_d, out_cfg))
    @test df_tb.state[1] isa SVector{6, _TestDual}
    @test df_tb.coe[1] isa SVector{7, _TestDual}
    @test all(isfinite, df_tb.state[1]) && all(isfinite, df_tb.coe[1])

    # Numerical propagate differentiating w.r.t. area (Float64 state, Dual NumericalOptions)
    opts_area_d = build_numerical_options(
        use_non_spherical = true,
        use_solar_radiation_pressure = true,
        use_drag = true,
        area = _TestDual(10.0, 1.0),
        mass = 1000.0,
        degree = 4,
        order = 4,
    )
    df_num_d = propagate(build_numerical_input(s0_f, opts_area_d, out_cfg))
    @test df_num_d.state[1] isa SVector{6, _TestDual}
    @test df_num_d.coe[1] isa SVector{7, _TestDual}
    @test all(isfinite, df_num_d.state[1])

    # Finite-difference check on ∂(state)/∂(area) through full numerical propagation
    # (orbit crosses Earth's penumbra; compute reference FD with small-step Tsit5 so FD
    #  doesn't suffer adaptive-step jitter across the eclipse boundary, proving Vern8 Dual
    #  derivatives remain accurate to < 1e-4)
    δa = 1.0e-1
    opts_ap = build_numerical_options(use_non_spherical = true, use_solar_radiation_pressure = true, use_drag = true, area = 10.0 + δa, mass = 1000.0, degree = 4, order = 4, solver = Tsit5(), reltol = 1.0e-13, abstol = 1.0e-13)
    opts_am = build_numerical_options(use_non_spherical = true, use_solar_radiation_pressure = true, use_drag = true, area = 10.0 - δa, mass = 1000.0, degree = 4, order = 4, solver = Tsit5(), reltol = 1.0e-13, abstol = 1.0e-13)
    fd_area = (propagate(build_numerical_input(s0_f, opts_ap, out_cfg)).state[1] - propagate(build_numerical_input(s0_f, opts_am, out_cfg)).state[1]) / (2 * δa)
    @test [d.der for d in df_num_d.state[1]] ≈ collect(fd_area) rtol = 1.0e-4
end

@testset "Gravity workspace, saveat, and output assembly" begin
    SA = OrbitPropagationLibrary.SA
    SVector = OrbitPropagationLibrary.SVector

    r_leo = SA[-5606.7, 4117.9, 0.046]

    # Normalized _GravityWorkspace matches direct _nonsph_accel and is zero-allocation
    ws20 = OrbitPropagationLibrary._GravityWorkspace(Float64, 20, 20)
    a_ws = OrbitPropagationLibrary._nonsph_accel(r_leo, ws20)
    a_direct = OrbitPropagationLibrary._nonsph_accel(r_leo, 20, 20)
    @test a_ws == a_direct
    @test (@allocated OrbitPropagationLibrary._nonsph_accel(r_leo, ws20)) == 0

    # Edge cases: degree < 2, order == 0, order < degree, order > degree
    @test OrbitPropagationLibrary._nonsph_accel(r_leo, 0, 0) == SA[0.0, 0.0, 0.0]
    @test OrbitPropagationLibrary._nonsph_accel(r_leo, 1, 1) == SA[0.0, 0.0, 0.0]
    @test OrbitPropagationLibrary._nonsph_accel(r_leo, 4, 0) ==
        OrbitPropagationLibrary._nonsph_accel(r_leo, OrbitPropagationLibrary._GravityWorkspace(Float64, 4, 0))
    @test OrbitPropagationLibrary._nonsph_accel(r_leo, 4, 10) ==
        OrbitPropagationLibrary._nonsph_accel(r_leo, 4, 4)

    # High-degree (100 and 200) normalized recursion stays finite without overflow
    a100 = OrbitPropagationLibrary._nonsph_accel(r_leo, 100, 100)
    a200 = OrbitPropagationLibrary._nonsph_accel(r_leo, 200, 200)
    @test all(isfinite, a100)
    @test all(isfinite, a200)
    @test isapprox(a200, a100, rtol = 1.0e-4)

    # Dual-type fallback when calling a Float64 workspace with Dual position
    r_leo_d = SA[_TestDual(-5606.7, 1.0), _TestDual(4117.9, 0.0), _TestDual(0.046, 0.0)]
    a_d_ws = OrbitPropagationLibrary._nonsph_accel(r_leo_d, ws20)
    a_d_direct = OrbitPropagationLibrary._nonsph_accel(r_leo_d, 20, 20)
    @test a_d_ws isa SVector{3, _TestDual}
    @test [v.val for v in a_d_ws] == [v.val for v in a_d_direct]
    @test [v.der for v in a_d_ws] == [v.der for v in a_d_direct]

    # saveat / save_everystep parity across Δt > 0, Δt = -1, totalTime == 0, and Dual finalTime
    jd0 = JDate(SA[2458859.0, 0.0], :UTC)
    jdf = JDate(SA[2458859.0, 1800.0 / 86400.0], :UTC)
    x0 = SA[6800.0, 1000.0, 500.0, -1.0, 7.5, 1.2]
    s0 = build_cartesian_state(x0, jd0, :J2000)
    opts = build_numerical_options(use_non_spherical = true, degree = 8, order = 8)

    df_final = propagate(build_numerical_input(s0, opts, build_base_output(-1.0, [:state], :J2000, jdf)))
    df_multi = propagate(build_numerical_input(s0, opts, build_base_output(600.0, [:state, :pos, :vel, :x, :y, :z, :vx, :vy, :vz, :coe, :sma, :ecc, :inc, :Ω, :ω, :M, :ν], :J2000, jdf)))
    @test size(df_multi, 1) == 3
    @test df_multi.time == [600.0, 1200.0, 1800.0]
    @test df_multi.state[end] ≈ df_final.state[1] atol = 1.0e-11
    @test df_multi.pos[1] == df_multi.state[1][SA[1, 2, 3]]
    @test df_multi.vel[1] == df_multi.state[1][SA[4, 5, 6]]
    @test df_multi.sma[2] == df_multi.coe[2][1]
    @test df_multi.ν[3] == df_multi.coe[3][7]

    # Non-J2000 multi-column output with non-dividing Δt
    df_itrf = propagate(build_numerical_input(s0, opts, build_base_output(700.0, [:state, :sma, :ecc], :ITRF, jdf)))
    @test size(df_itrf, 1) == 3
    @test df_itrf.time[1] == 700.0 && df_itrf.time[2] == 1400.0 && df_itrf.time[3] ≈ 1800.0
    @test df_itrf.state[end] ≈ convert_state(df_final.state[1], :J2000, :ITRF, jdf) atol = 1.0e-8

    # Zero propagation duration (totalTime == 0) for both Δt = -1 and Δt > 0
    df_z1 = propagate(build_numerical_input(s0, opts, build_base_output(-1.0, [:state], :J2000, jd0)))
    df_z2 = propagate(build_numerical_input(s0, opts, build_base_output(60.0, [:state], :J2000, jd0)))
    @test size(df_z1, 1) == 1 && df_z1.state[1] == x0
    @test size(df_z2, 1) == 1 && df_z2.state[1] == x0

    # Numerical propagation with Dual finalTime preserves time derivative
    jdf_d = JDate(SA[jd0.epoch[1], _TestDual(jd0.epoch[2] + 600.0 / 86400.0, 1.0 / 86400.0)], jd0.system)
    df_dt_fin = propagate(build_numerical_input(s0, opts, build_base_output(-1.0, [:state], :J2000, jdf_d)))
    df_dt_sa = propagate(build_numerical_input(s0, opts, build_base_output(300.0, [:state], :J2000, jdf_d)))
    @test [v.der for v in df_dt_fin.state[1]][1:3] ≈ [v.val for v in df_dt_fin.state[1]][4:6] rtol = 1.0e-9
    @test [v.der for v in df_dt_sa.state[end]][1:3] ≈ [v.val for v in df_dt_sa.state[end]][4:6] rtol = 1.0e-9
end

@testset "Propagation cache (EOP & Sun/Moon tables) and radian lla" begin
    SA = OrbitPropagationLibrary.SA
    LA = OrbitPropagationLibrary.LinearAlgebra

    jd0, mjd0 = datevec2jdate([2026.0, 4, 1, 4, 35, 6.711])
    opts_sm = build_numerical_options(
        use_non_spherical = true,
        use_third_body_sun = true,
        use_third_body_moon = true,
        use_solar_radiation_pressure = true,
        degree = 20,
        order = 20,
    )
    cache = OrbitPropagationLibrary._build_propagation_cache(jd0, 86400.0, opts_sm)
    @test cache !== nothing
    @test cache.eop !== nothing && cache.sun !== nothing && cache.moon !== nothing

    # Interpolation accuracy across interior points (including midpoints) and padded bounds
    for t in (-1800.0, 0.0, 1800.0, 10800.0, 43200.0, 86400.0, 88200.0)
        jd = OrbitPropagationLibrary._offset_jd(jd0, t)
        r_sun_ref = OrbitPropagationLibrary._sun_pos(jd)
        r_sun_tbl = OrbitPropagationLibrary._eval_ephemeris(cache.sun, t, OrbitPropagationLibrary._sun_pos, jd)
        r_moon_ref = OrbitPropagationLibrary._moon_pos(jd)
        r_moon_tbl = OrbitPropagationLibrary._eval_ephemeris(cache.moon, t, OrbitPropagationLibrary._moon_pos, jd)
        # Sun accurate to < 5 m (0.005 km), Moon accurate to < 1 m (0.001 km)
        @test LA.norm(r_sun_tbl - r_sun_ref) < 0.005
        @test LA.norm(r_moon_tbl - r_moon_ref) < 0.001

        # EOP table accuracy: < 1 mm at LEO (7000 km) => matrix error < 1.5e-10
        Q_pef_ref, W_ref, Q_ecef_ref = OrbitPropagationLibrary._eval_eop_exact(jd)
        Q_pef_tbl, W_tbl, Q_ecef_tbl = OrbitPropagationLibrary._eval_eop(cache.eop, t, jd)
        @test LA.opnorm(Matrix(Q_pef_tbl - Q_pef_ref)) * 7000.0e6 < 1.0
        @test LA.opnorm(Matrix(W_tbl - W_ref)) * 7000.0e6 < 1.0
        @test LA.opnorm(Matrix(Q_ecef_tbl - Q_ecef_ref)) * 7000.0e6 < 1.0
    end

    # MJDate initial epoch builds identical EOP table
    cache_mjd = OrbitPropagationLibrary._build_propagation_cache(mjd0, 86400.0, opts_sm)
    @test cache_mjd !== nothing && cache_mjd.eop !== nothing
    Q_j = OrbitPropagationLibrary._eval_eop(cache.eop, 12345.0, OrbitPropagationLibrary._offset_jd(jd0, 12345.0))[3]
    Q_m = OrbitPropagationLibrary._eval_eop(cache_mjd.eop, 12345.0, OrbitPropagationLibrary._offset_jd(mjd0, 12345.0))[3]
    @test LA.opnorm(Matrix(Q_j - Q_m)) < 1.0e-12

    # Zero-allocation evaluation of EOP, Sun, Moon, and full non-drag force_model
    jd_mid = OrbitPropagationLibrary._offset_jd(jd0, 12345.0)
    OrbitPropagationLibrary._eval_eop(cache.eop, 12345.0, jd_mid)
    OrbitPropagationLibrary._eval_ephemeris(cache.sun, 12345.0, OrbitPropagationLibrary._sun_pos, jd_mid)
    OrbitPropagationLibrary._eval_ephemeris(cache.moon, 12345.0, OrbitPropagationLibrary._moon_pos, jd_mid)
    @test (@allocated OrbitPropagationLibrary._eval_eop(cache.eop, 12345.0, jd_mid)) == 0
    @test (@allocated OrbitPropagationLibrary._eval_ephemeris(cache.sun, 12345.0, OrbitPropagationLibrary._sun_pos, jd_mid)) == 0
    @test (@allocated OrbitPropagationLibrary._eval_ephemeris(cache.moon, 12345.0, OrbitPropagationLibrary._moon_pos, jd_mid)) == 0

    ws_g = OrbitPropagationLibrary._GravityWorkspace(Float64, 20, 20)
    x_leo = SA[-5606.7, 4117.9, 0.046, 0.6, 0.8, 7.5]
    p_cached = (jd0, opts_sm, nothing, ws_g, cache)
    OrbitPropagationLibrary.force_model(x_leo, p_cached, 12345.0)
    @test (@allocated OrbitPropagationLibrary.force_model(x_leo, p_cached, 12345.0)) == 0

    # Out-of-range t cleanly falls back to exact SOFA / ephemeris
    t_far = 500000.0
    jd_far = OrbitPropagationLibrary._offset_jd(jd0, t_far)
    @test OrbitPropagationLibrary._eval_eop(cache.eop, t_far, jd_far) ==
        OrbitPropagationLibrary._eval_eop_exact(jd_far)
    @test OrbitPropagationLibrary._eval_ephemeris(cache.sun, t_far, OrbitPropagationLibrary._sun_pos, jd_far) ==
        OrbitPropagationLibrary._sun_pos(jd_far)
    @test OrbitPropagationLibrary._eval_ephemeris(cache.moon, t_far, OrbitPropagationLibrary._moon_pos, jd_far) ==
        OrbitPropagationLibrary._moon_pos(jd_far)

    # Leap-second boundary (2016-12-31 23:59:60 UTC) falls back cleanly to exact SOFA inside that bin
    jd_ls0, _ = datevec2jdate([2016.0, 12, 31, 23, 30, 0.0])
    eop_ls = OrbitPropagationLibrary._build_eop_table(jd_ls0, 7200.0)
    t_ls = 1805.0 # 5 s after midnight UTC across leap second
    jd_ls = OrbitPropagationLibrary._offset_jd(jd_ls0, t_ls)
    @test OrbitPropagationLibrary._eval_eop(eop_ls, t_ls, jd_ls) ==
        OrbitPropagationLibrary._eval_eop_exact(jd_ls)

    # Dual t derivatives through _eval_ephemeris and _eval_eop match finite differences
    t_d = _TestDual(12345.0, 1.0)
    r_moon_d = OrbitPropagationLibrary._eval_ephemeris(cache.moon, t_d, OrbitPropagationLibrary._moon_pos, OrbitPropagationLibrary._offset_jd(jd0, t_d))
    fd_moon = (
        OrbitPropagationLibrary._moon_pos(OrbitPropagationLibrary._offset_jd(jd0, 12346.0)) -
            OrbitPropagationLibrary._moon_pos(OrbitPropagationLibrary._offset_jd(jd0, 12344.0))
    ) / 2.0
    @test [v.der for v in r_moon_d] ≈ collect(fd_moon) rtol = 1.0e-5

    Q_d = OrbitPropagationLibrary._eval_eop(cache.eop, t_d, OrbitPropagationLibrary._offset_jd(jd0, t_d))[3]
    Q_p = OrbitPropagationLibrary._eval_eop_exact(OrbitPropagationLibrary._offset_jd(jd0, 12346.0))[3]
    Q_m_fd = OrbitPropagationLibrary._eval_eop_exact(OrbitPropagationLibrary._offset_jd(jd0, 12344.0))[3]
    @test [v.der for v in Q_d] ≈ Matrix((Q_p - Q_m_fd) / 2.0) rtol = 1.0e-5

    # Cache disabled when initial epoch itself is Dual (preserves epoch partials)
    jd0_d = JDate(SA[jd0.epoch[1], _TestDual(jd0.epoch[2], 1.0)], jd0.system)
    @test OrbitPropagationLibrary._build_propagation_cache(jd0_d, 3600.0, opts_sm) === nothing

    # Radian-domain lla matches geodetic expectations across hemispheres and allocates 0 bytes
    for p_ecef in (
        SA[6800.0, 0.0, 0.0],
        SA[4000.0, -3500.0, 4200.0],
        SA[-5606.7, 4117.9, -2500.0],
    )
        lat, lon, alt = OrbitPropagationLibrary.lla(p_ecef)
        @test -90.0 <= lat <= 90.0
        @test -180.0 <= lon <= 180.0
        @test isfinite(alt) && alt > 0.0
        # Reconstruct ECEF from (lat, lon, alt)
        e2 = OrbitPropagationLibrary.e_earth^2
        C = OrbitPropagationLibrary.REarth / sqrt(1 - e2 * sind(lat)^2)
        p_rec = SA[
            (C + alt) * cosd(lat) * cosd(lon),
            (C + alt) * cosd(lat) * sind(lon),
            (C * (1 - e2) + alt) * sind(lat),
        ]
        @test p_rec ≈ p_ecef atol = 1.0e-8
    end
    @test (@allocated OrbitPropagationLibrary.lla(SA[-5606.7, 4117.9, -2500.0])) == 0
end

@testset "Configurable solver, tolerances, and cached ITRF/PEF output" begin
    SA = OrbitPropagationLibrary.SA
    LA = OrbitPropagationLibrary.LinearAlgebra

    jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
    jdf, _ = datevec2jdate([2020.0, 1, 10, 20, 0, 0])
    x0 = SA[6800.0, 1000.0, 500.0, -1.0, 7.5, 1.2]
    s0 = build_cartesian_state(x0, jd0, :J2000)

    # Default solver is Vern8() and tolerances validate positivity
    opts_def = build_numerical_options(use_non_spherical = true, degree = 8, order = 8)
    @test opts_def.solver isa Vern8
    @test opts_def.reltol == 1.0e-12 && opts_def.abstol == 1.0e-12
    @test all(isconcretetype, fieldtypes(typeof(opts_def)))
    @test_throws ErrorException build_numerical_options(reltol = 0.0)
    @test_throws ErrorException build_numerical_options(abstol = -1.0e-9)

    # Vern8, Vern9, Vern7, and Tsit5 agree to < 1e-6 km over 1 hour LEO
    out_j2k = build_base_output(-1.0, [:state], :J2000, jdf)
    ref = propagate(build_numerical_input(s0, build_numerical_options(use_non_spherical = true, degree = 8, order = 8, solver = Vern9(), reltol = 1.0e-13, abstol = 1.0e-13), out_j2k)).state[1]
    for alg in (Tsit5(), Vern7(), Vern8(), Vern9())
        opts_alg = build_numerical_options(use_non_spherical = true, degree = 8, order = 8, solver = alg)
        st = propagate(build_numerical_input(s0, opts_alg, out_j2k)).state[1]
        @test LA.norm(st[SA[1, 2, 3]] - ref[SA[1, 2, 3]]) < 1.0e-6
    end

    # Cached :ITRF and :PEF outputs match exact SOFA convert_posvel for both Numerical and TwoBody
    for frame in (:ITRF, :PEF)
        out_f = build_base_output(600.0, [:state], frame, jdf)
        df_num = propagate(build_numerical_input(s0, opts_def, out_f))
        df_num_j2k = propagate(build_numerical_input(s0, opts_def, build_base_output(600.0, [:state], :J2000, jdf)))
        for i in 1:size(df_num, 1)
            jd_i = OrbitPropagationLibrary._offset_jd(jd0, df_num.time[i])
            r_ref, v_ref = convert_posvel(df_num_j2k.state[i][SA[1, 2, 3]], df_num_j2k.state[i][SA[4, 5, 6]], :J2000, frame, jd_i)
            @test df_num.state[i][SA[1, 2, 3]] ≈ r_ref atol = 1.0e-5
            @test df_num.state[i][SA[4, 5, 6]] ≈ v_ref atol = 1.0e-7
        end

        df_tb = propagate(build_twobody_input(s0, out_f))
        df_tb_j2k = propagate(build_twobody_input(s0, build_base_output(600.0, [:state], :J2000, jdf)))
        for i in 1:size(df_tb, 1)
            jd_i = OrbitPropagationLibrary._offset_jd(jd0, df_tb.time[i])
            r_ref, v_ref = convert_posvel(df_tb_j2k.state[i][SA[1, 2, 3]], df_tb_j2k.state[i][SA[4, 5, 6]], :J2000, frame, jd_i)
            @test df_tb.state[i][SA[1, 2, 3]] ≈ r_ref atol = 1.0e-5
            @test df_tb.state[i][SA[4, 5, 6]] ≈ v_ref atol = 1.0e-7
        end
    end
end
