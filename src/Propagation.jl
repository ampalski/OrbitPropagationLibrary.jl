# include specific stuff here
include("UnivKepler.jl")
include("Accelerations.jl")
include("Outputs.jl")

export propagate
"""
    output_df = propagate(input)

Propagate the satellite state specified in `input` and provide an output 
dataframe.

The `input` struct is best created through the helper functions 
`build_twobody_input` or `build_numerical_input`. Currently only Two-Body and
Numerical are supported.

# Inputs
* `input::OplIn`: Input struct specifying input, options, and desired output.

# Examples
    using OrbitPropagationLibrarySOFA
    using OrbitPropagationLibrary
    jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
    jdf, _ = datevec2jdate([2020.0, 1, 11, 19, 0, 0])

    state0 = build_cartesian_state(
        [33333.0, 22222, -44444, 0.40731, 2.191364, 1.401164],
        jd0,
        :J2000,
    )
    output_config = build_base_output(-1.0, [:state], :J2000, jdf)
    input1 = build_twobody_input(state0, output_config)
    out1 = propagate(input1)

    options = build_numerical_options(
        use_non_spherical=true,
        use_third_body_sun=true,
        use_third_body_moon=true,
        use_solar_radiation_pressure=true,
        area=1.0,
        mass=50.0,
        degree=20,
        order=20,
    )
    input2 = build_numerical_input(state0, options, output_config)
    out2 = propagate(input2)
"""
function propagate(input::OplIn)
    return if typeof(input) != TwoBody_OplIn || typeof(input) != Numerical_OplIn
        error("Unsupported input type")
    end
end

function _output_times(dt::Real, totalTime::Real)
    if dt > 0
        RT = promote_type(Float64, typeof(dt), typeof(totalTime))
        n = floor(Int, totalTime / dt)
        T = Vector{RT}(undef, n)
        @inbounds for k in 1:n
            T[k] = k * dt
        end
        if isempty(T)
            push!(T, convert(RT, totalTime))
        elseif T[end] >= totalTime
            T[end] = convert(RT, totalTime)
        else
            push!(T, convert(RT, totalTime))
        end
        return T
    else
        return [totalTime]
    end
end

function propagate(input::TwoBody_OplIn)
    _validate_stm_frames(input.state0, input.output)
    # make sure output time is past input time
    tf = _as_jdate(input.output.finalTime)
    t0 = _as_jdate(input.state0.epoch)
    if tf.system != t0.system
        t0 = convert_jd(t0, tf.system)
    end

    totalTime = 86400.0 * ((tf.epoch[1] - t0.epoch[1]) + (tf.epoch[2] - t0.epoch[2]))
    if totalTime < 0
        error("Output time is before input time")
    end

    # Convert input to whatever Universal expects
    T = _output_times(input.output.Δt, totalTime)
    if :stm in input.output.outputs
        s0 = _seed_stm(input.state0.state)
        return _propagate_twobody(s0[pos_inds], s0[vel_inds], T, t0, input)
    else
        r = input.state0.state[pos_inds]
        v = input.state0.state[vel_inds]
        if input.state0.frame != :J2000
            r, v = convert_posvel(r, v, input.state0.frame, :J2000, t0)
        end
        return _propagate_twobody(r, v, T, t0, input)
    end
end

function _propagate_twobody(r, v, T, t0, input::TwoBody_OplIn)
    RT = promote_type(Float64, eltype(r), eltype(v), eltype(t0), eltype(T))
    r = SVector{3, RT}(r)
    v = SVector{3, RT}(v)
    rf = Vector{SVector{3, RT}}(undef, length(T))
    vf = Vector{SVector{3, RT}}(undef, length(T))
    for i in eachindex(T)
        dt = i == 1 ? T[1] : T[i] - T[i - 1]

        r, v = universalkepler(r, v, dt, μ)
        rf[i] = r
        vf[i] = v
    end

    # Construct output (build EOP table for dense ITRF/PEF output grids)
    eop_tbl = if (input.output.frame == :ITRF || input.output.frame == :PEF) &&
            length(T) > 4 && eltype(input.state0.epoch) === Float64
        _build_eop_table(input.state0.epoch, T[end])
    else
        nothing
    end
    return _constructoutput(rf, vf, T, input, eop_tbl)
end

function propagate(input::Numerical_OplIn)
    _validate_stm_frames(input.state0, input.output)
    # make sure output time is past input time
    tf = _as_jdate(input.output.finalTime)
    t0 = _as_jdate(input.state0.epoch)
    if tf.system != t0.system
        t0 = convert_jd(t0, tf.system)
    end

    totalTime = 86400.0 * ((tf.epoch[1] - t0.epoch[1]) + (tf.epoch[2] - t0.epoch[2]))
    if totalTime < 0
        error("Output time is before input time")
    end

    T = _output_times(input.output.Δt, totalTime)
    if :stm in input.output.outputs
        s0 = _seed_stm(input.state0.state)
        return _propagate_numerical(s0[pos_inds], s0[vel_inds], T, totalTime, input)
    else
        r = input.state0.state[pos_inds]
        v = input.state0.state[vel_inds]
        if input.state0.frame != :J2000
            r, v = convert_posvel(r, v, input.state0.frame, :J2000, t0)
        end
        return _propagate_numerical(r, v, T, totalTime, input)
    end
end

function _propagate_numerical(r, v, T, totalTime, input::Numerical_OplIn)
    ode_t = (zero(totalTime), totalTime)
    RT = promote_type(
        Float64,
        eltype(r),
        eltype(v),
        eltype(input.state0.epoch),
        eltype(input.options),
        typeof(totalTime),
    )
    msis_ws = input.options.drag ? getMsisWorkspace(RT) : nothing
    grav_ws = input.options.non_spherical ?
        _GravityWorkspace(RT, input.options.degree, input.options.order) : nothing
    prop_cache = _build_propagation_cache(
        input.state0.epoch,
        totalTime,
        input.options,
        input.output.frame,
    )
    p = (input.state0.epoch, input.options, msis_ws, grav_ws, prop_cache)
    u0 = SVector{6, RT}(r[1], r[2], r[3], v[1], v[2], v[3])
    prob = ODEProblem(force_model, u0, ode_t, p)
    alg = input.options.solver
    rtol = input.options.reltol
    atol = input.options.abstol
    sol_u = if input.output.Δt > 0
        solve(prob, alg, reltol = rtol, abstol = atol, saveat = T).u
    else
        solve(
            prob,
            alg,
            reltol = rtol,
            abstol = atol,
            save_everystep = false,
            save_start = false,
        ).u
    end
    xn = length(sol_u)
    RT_sol = eltype(eltype(sol_u))
    rf = Vector{SVector{3, RT_sol}}(undef, xn)
    vf = Vector{SVector{3, RT_sol}}(undef, xn)
    @inbounds for ind in eachindex(sol_u)
        x = sol_u[ind]
        rf[ind] = x[pos_inds]
        vf[ind] = x[vel_inds]
    end

    # Construct output
    eop_tbl = prop_cache === nothing ? nothing : prop_cache.eop
    return _constructoutput(rf, vf, T, input, eop_tbl)
end
