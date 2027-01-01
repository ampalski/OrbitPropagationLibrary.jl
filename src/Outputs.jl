# accept a state vector, it's frame, and the output request and frame
# Covert to the desired elements, stash into a DataFrame

function _constructoutput(
    rf::AbstractVector,
    vf::AbstractVector,
    T::AbstractVector,
    input::OplIn,
)
    output = input.output
    jd0 = input.state0.epoch
    # Initialize data frame
    RT_time = eltype(T)
    RT_state = _strip_stm_type(
        promote_type(eltype(eltype(rf)), eltype(eltype(vf)), eltype(jd0), RT_time),
    )
    df = DataFrame()
    df[!, :time] = RT_time[]
    for col in output.outputs
        df[!, col] = _getoutputtype(col, RT_state)
    end

    # Build each data type
    for i in eachindex(T)
        if output.frame != :J2000
            #make and r and v, jd on the time
            jd = _offset_jd(jd0, T[i])
            r_raw, v_raw = convert_posvel(rf[i], vf[i], :J2000, output.frame, jd)
        else
            r_raw = rf[i]
            v_raw = vf[i]
        end
        r = _strip_stm(r_raw)
        v = _strip_stm(v_raw)
        row = [
            T[i],
            (
                col == :stm ? _extract_stm(r_raw, v_raw) : _convertoutput(r, v, col)
                for col in output.outputs
            )...,
        ]
        push!(df, row)
    end
    return df
end

function _getoutputtype(type::Symbol, ::Type{RT} = Float64) where {RT <: Real}
    if type == :x || type == :y || type == :z
        return RT[]
    elseif type == :vx || type == :vy || type == :vz
        return RT[]
    elseif type == :state
        return Vector{SVector{6, RT}}()
    elseif type == :coe
        return Vector{SVector{7, RT}}()
    elseif type == :pos || type == :vel
        return Vector{SVector{3, RT}}()
    elseif type == :sma || type == :ecc || type == :inc || type == :Ω
        return RT[]
    elseif type == :ω || type == :M || type == :ν
        return RT[]
    elseif type == :stm
        return Vector{SMatrix{6, 6, RT, 36}}()
    end
end

function _convertoutput(rf, vf, type)
    if type == :pos
        return SVector{3}(rf)
    elseif type == :vel
        return SVector{3}(vf)
    elseif type == :state
        return vcat(SVector{3}(rf), SVector{3}(vf))
    elseif type == :x
        return rf[1]
    elseif type == :y
        return rf[2]
    elseif type == :z
        return rf[3]
    elseif type == :vx
        return vf[1]
    elseif type == :vy
        return vf[2]
    elseif type == :vz
        return vf[3]
    elseif type == :coe ||
            type == :sma ||
            type == :ecc ||
            type == :inc ||
            type == :Ω ||
            type == :ω ||
            type == :M ||
            type == :ν
        coes = _state_to_classical(rf, vf)
        if type == :coe
            return coes
        elseif type == :sma
            return coes[1]
        elseif type == :ecc
            return coes[2]
        elseif type == :inc
            return coes[3]
        elseif type == :Ω
            return coes[4]
        elseif type == :ω
            return coes[5]
        elseif type == :M
            return coes[6]
        elseif type == :ν
            return coes[7]
        end
    end
end
