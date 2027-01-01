# accept a state vector, it's frame, and the output request and frame
# Covert to the desired elements, stash into a DataFrame

const _COE_OUTPUTS = (:coe, :sma, :ecc, :inc, :Ω, :ω, :M, :ν)

function _constructoutput(
    rf::AbstractVector,
    vf::AbstractVector,
    T::AbstractVector,
    input::OplIn,
    eop_tbl = nothing,
)
    output = input.output
    jd0 = input.state0.epoch
    n = length(T)
    RT_state = _strip_stm_type(
        promote_type(eltype(eltype(rf)), eltype(eltype(vf)), eltype(jd0), eltype(T)),
    )

    # Convert to requested output frame and strip STM partials once per epoch
    r_out = Vector{SVector{3, RT_state}}(undef, n)
    v_out = Vector{SVector{3, RT_state}}(undef, n)
    if output.frame == :J2000
        @inbounds for i in 1:n
            r_out[i] = SVector{3, RT_state}(_strip_stm(rf[i]))
            v_out[i] = SVector{3, RT_state}(_strip_stm(vf[i]))
        end
    elseif output.frame == :ITRF && eop_tbl !== nothing && n > 4
        @inbounds for i in 1:n
            ti = T[i]
            jd = _offset_jd(jd0, ti)
            Q_pef, W, _ = _eval_eop(eop_tbl, ti, jd)
            r_pef = Q_pef' * rf[i]
            v_pef = Q_pef' * vf[i] - cross(ω_earth, r_pef)
            r_out[i] = SVector{3, RT_state}(_strip_stm(W' * r_pef))
            v_out[i] = SVector{3, RT_state}(_strip_stm(W' * v_pef))
        end
    elseif output.frame == :PEF && eop_tbl !== nothing && n > 4
        @inbounds for i in 1:n
            ti = T[i]
            jd = _offset_jd(jd0, ti)
            Q_pef, _, _ = _eval_eop(eop_tbl, ti, jd)
            r_pef = Q_pef' * rf[i]
            v_pef = Q_pef' * vf[i] - cross(ω_earth, r_pef)
            r_out[i] = SVector{3, RT_state}(_strip_stm(r_pef))
            v_out[i] = SVector{3, RT_state}(_strip_stm(v_pef))
        end
    else
        @inbounds for i in 1:n
            jd = _offset_jd(jd0, T[i])
            r_raw, v_raw = convert_posvel(rf[i], vf[i], :J2000, output.frame, jd)
            r_out[i] = SVector{3, RT_state}(_strip_stm(r_raw))
            v_out[i] = SVector{3, RT_state}(_strip_stm(v_raw))
        end
    end

    # Compute classical orbital elements at most once per epoch
    needs_coe = any(in(_COE_OUTPUTS), output.outputs)
    coes = if needs_coe
        cvec = Vector{SVector{7, RT_state}}(undef, n)
        @inbounds for i in 1:n
            cvec[i] = SVector{7, RT_state}(_state_to_classical(r_out[i], v_out[i]))
        end
        cvec
    else
        nothing
    end

    # Build preallocated typed columns
    cols = Vector{Pair{Symbol, AbstractVector}}(undef, 1 + length(output.outputs))
    cols[1] = :time => collect(T)
    for (k, col) in enumerate(output.outputs)
        cols[k + 1] = col => _build_output_column(col, r_out, v_out, rf, vf, coes, RT_state)
    end
    return DataFrame(cols; copycols = false)
end

function _build_output_column(
    col::Symbol,
    r_out::Vector{SVector{3, RT}},
    v_out::Vector{SVector{3, RT}},
    rf::AbstractVector,
    vf::AbstractVector,
    coes,
    ::Type{RT},
) where {RT <: Real}
    n = length(r_out)
    if col == :pos
        return r_out
    elseif col == :vel
        return v_out
    elseif col == :state
        out = Vector{SVector{6, RT}}(undef, n)
        @inbounds for i in 1:n
            out[i] = vcat(r_out[i], v_out[i])
        end
        return out
    elseif col == :x
        out = Vector{RT}(undef, n)
        @inbounds for i in 1:n
            out[i] = r_out[i][1]
        end
        return out
    elseif col == :y
        out = Vector{RT}(undef, n)
        @inbounds for i in 1:n
            out[i] = r_out[i][2]
        end
        return out
    elseif col == :z
        out = Vector{RT}(undef, n)
        @inbounds for i in 1:n
            out[i] = r_out[i][3]
        end
        return out
    elseif col == :vx
        out = Vector{RT}(undef, n)
        @inbounds for i in 1:n
            out[i] = v_out[i][1]
        end
        return out
    elseif col == :vy
        out = Vector{RT}(undef, n)
        @inbounds for i in 1:n
            out[i] = v_out[i][2]
        end
        return out
    elseif col == :vz
        out = Vector{RT}(undef, n)
        @inbounds for i in 1:n
            out[i] = v_out[i][3]
        end
        return out
    elseif col == :coe
        return coes::Vector{SVector{7, RT}}
    elseif col == :sma
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 1)
    elseif col == :ecc
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 2)
    elseif col == :inc
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 3)
    elseif col == :Ω
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 4)
    elseif col == :ω
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 5)
    elseif col == :M
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 6)
    elseif col == :ν
        return _extract_coe_component(coes::Vector{SVector{7, RT}}, 7)
    elseif col == :stm
        out = Vector{SMatrix{6, 6, RT, 36}}(undef, n)
        @inbounds for i in 1:n
            out[i] = _extract_stm(rf[i], vf[i])
        end
        return out
    else
        error("$(col) is not a valid output selection.")
    end
end

function _extract_coe_component(coes::Vector{SVector{7, RT}}, idx::Int) where {RT <: Real}
    n = length(coes)
    out = Vector{RT}(undef, n)
    @inbounds for i in 1:n
        out[i] = coes[i][idx]
    end
    return out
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
