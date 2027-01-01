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

function propagate(input::TwoBody_OplIn)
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
    if input.output.Δt > 0
        dt = input.output.Δt
        T = collect(dt:dt:totalTime)
        if T[end] != totalTime
            push!(T, totalTime)
        end
    else
        T = [totalTime]
    end
    r = input.state0.state[pos_inds]
    v = input.state0.state[vel_inds]
    if input.state0.frame != :J2000
        r, v = convert_posvel(r, v, input.state0.frame, :J2000, t0)
    end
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

    # Construct output
    return _constructoutput(rf, vf, T, input)

    # return [rf; vf]
end

function propagate(input::Numerical_OplIn)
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

    if input.output.Δt > 0
        dt = input.output.Δt
        T = collect(dt:dt:totalTime)
        if T[end] != totalTime
            push!(T, totalTime)
        end
    else
        T = [totalTime]
    end
    r = input.state0.state[pos_inds]
    v = input.state0.state[vel_inds]
    if input.state0.frame != :J2000
        r, v = convert_posvel(r, v, input.state0.frame, :J2000, t0)
    end
    # for i in eachindex(T)
    #     dt = i == 1 ? T[1] : T[i] - T[i-1]
    #
    #     r, v = universalkepler(r, v, dt, μ)
    #     push!(rf, r)
    #     push!(vf, v)
    # end
    # should be able to use ODEProblem to directly get the times I want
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
    p = (input.state0.epoch, input.options, msis_ws)
    u0 = SVector{6, RT}(r[1], r[2], r[3], v[1], v[2], v[3])
    prob = ODEProblem(force_model, u0, ode_t, p)
    # sol = solve(prob, Tsit5(), reltol=1e-12, abstol=1e-12, saveat=dt)
    sol = solve(prob, Tsit5(), reltol = 1.0e-12, abstol = 1.0e-12).(T)
    #need to test the saveat version against using the solution as a function
    xn = length(sol)
    RT_sol = eltype(eltype(sol))
    rf = Vector{SVector{3, RT_sol}}(undef, xn)
    vf = Vector{SVector{3, RT_sol}}(undef, xn)
    for (ind, x) in enumerate(sol)
        rf[ind] = x[pos_inds]
        vf[ind] = x[vel_inds]
    end

    # Construct output
    return _constructoutput(rf, vf, T, input)

    # return [rf; vf]
end
