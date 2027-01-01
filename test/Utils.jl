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
    @test out_num_itrf ≈ convert_state(ref_num, :J2000, :ITRF, jdf) atol = 1.0e-7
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
Base.sinh(a::_TestDual) = _TestDual(sinh(a.val), cosh(a.val) * a.der)
Base.cosh(a::_TestDual) = _TestDual(cosh(a.val), sinh(a.val) * a.der)
Base.exp(a::_TestDual) = (e = exp(a.val); _TestDual(e, e * a.der))
Base.log(a::_TestDual) = _TestDual(log(a.val), a.der / a.val)
Base.log10(a::_TestDual) = _TestDual(log10(a.val), a.der / (a.val * log(10.0)))
Base.log2(a::_TestDual) = _TestDual(log2(a.val), a.der / (a.val * log(2.0)))
Base.asin(a::_TestDual) = _TestDual(asin(a.val), a.der / sqrt(1 - a.val^2))
Base.acos(a::_TestDual) = _TestDual(acos(a.val), -a.der / sqrt(1 - a.val^2))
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
Base.:(==)(a::_TestDual, b::_TestDual) = a.val == b.val && a.der == b.der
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

    # Utils: wrapto2pi, wraptopi, Rx, lla with duals
    θ = _TestDual(0.3, 1.0)
    @test OrbitPropagationLibrary.wrapto2pi(θ) == θ
    @test OrbitPropagationLibrary.wraptopi(θ) == θ
    R = OrbitPropagationLibrary.Rx(θ)
    @test eltype(R) === _TestDual
    @test R[2, 2].der ≈ -sin(0.3)

    lat_d, lon_d, alt_d = OrbitPropagationLibrary.lla(SA[_TestDual(6800.0, 1.0), _TestDual(0.0, 0.0), _TestDual(100.0, 0.0)])
    @test lat_d isa _TestDual && lon_d isa _TestDual && alt_d isa _TestDual
    @test isfinite(alt_d)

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

    # universalkepler with duals
    r_uk, v_uk = universalkepler(x0_d[SA[1, 2, 3]], x0_d[SA[4, 5, 6]], _TestDual(600.0, 0.0), μ)
    @test r_uk isa SVector{3, _TestDual} && v_uk isa SVector{3, _TestDual}
    @test all(isfinite, r_uk) && all(isfinite, v_uk)

    # Full propagate with Dual state (TwoBody & Numerical, :state and :coe outputs)
    s0_d = build_cartesian_state(x0_d, jd0, :J2000)
    out_cfg = build_base_output(-1.0, [:state, :coe], :J2000, jdf)

    df_tb = propagate(build_twobody_input(s0_d, out_cfg))
    @test df_tb.state[1] isa SVector{6, _TestDual}
    @test df_tb.coe[1] isa SVector{7, _TestDual}
    @test all(isfinite, df_tb.state[1]) && all(isfinite, df_tb.coe[1])

    # Numerical propagate differentiating w.r.t. area (Float64 state, Dual NumericalOptions)
    s0_f = build_cartesian_state(x0_f, jd0, :J2000)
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

    # Finite-difference check on ∂(state)/∂(area) through full Tsit5 numerical propagation
    δa = 1.0e-1
    opts_ap = build_numerical_options(use_non_spherical = true, use_solar_radiation_pressure = true, use_drag = true, area = 10.0 + δa, mass = 1000.0, degree = 4, order = 4)
    opts_am = build_numerical_options(use_non_spherical = true, use_solar_radiation_pressure = true, use_drag = true, area = 10.0 - δa, mass = 1000.0, degree = 4, order = 4)
    fd_area = (propagate(build_numerical_input(s0_f, opts_ap, out_cfg)).state[1] - propagate(build_numerical_input(s0_f, opts_am, out_cfg)).state[1]) / (2 * δa)
    @test [d.der for d in df_num_d.state[1]] ≈ collect(fd_area) rtol = 1.0e-4
end
