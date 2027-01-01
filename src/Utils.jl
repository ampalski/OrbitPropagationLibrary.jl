struct _STMTag end

@inline function _seed_stm(state::SVector{6, T}) where {T <: Real}
    PT = promote_type(Float64, T)
    z = zero(PT)
    o = one(PT)
    return SVector{6, ForwardDiff.Dual{_STMTag, PT, 6}}(
        ForwardDiff.Dual{_STMTag}(convert(PT, state[1]), o, z, z, z, z, z),
        ForwardDiff.Dual{_STMTag}(convert(PT, state[2]), z, o, z, z, z, z),
        ForwardDiff.Dual{_STMTag}(convert(PT, state[3]), z, z, o, z, z, z),
        ForwardDiff.Dual{_STMTag}(convert(PT, state[4]), z, z, z, o, z, z),
        ForwardDiff.Dual{_STMTag}(convert(PT, state[5]), z, z, z, z, o, z),
        ForwardDiff.Dual{_STMTag}(convert(PT, state[6]), z, z, z, z, z, o),
    )
end

@inline _strip_stm_type(::Type{ForwardDiff.Dual{_STMTag, T, 6}}) where {T} = T
@inline _strip_stm_type(::Type{T}) where {T <: Real} = T

@inline _strip_stm(x::ForwardDiff.Dual{_STMTag, T, 6}) where {T} = ForwardDiff.value(x)
@inline _strip_stm(x::Real) = x
@inline _strip_stm(v::SVector{N}) where {N} = map(_strip_stm, v)

@inline function _extract_stm(
    r::SVector{3, ForwardDiff.Dual{_STMTag, T, 6}},
    v::SVector{3, ForwardDiff.Dual{_STMTag, T, 6}},
) where {T}
    x = vcat(r, v)
    return SMatrix{6, 6, T, 36}(
        ntuple(Val(36)) do idx
            row = mod1(idx, 6)
            col = cld(idx, 6)
            @inbounds ForwardDiff.partials(x[row])[col]
        end,
    )
end

@inline _as_jdate(jd::JDate) = jd
@inline _as_jdate(jd::MJDate) = mjdate_to_jdate(jd)

@inline function _offset_jd(jd::JDate, dt_sec::Real)
    return JDate(SA[jd.epoch[1], jd.epoch[2] + dt_sec / 86400.0], jd.system)
end

@inline function _offset_jd(jd::MJDate, dt_sec::Real)
    return MJDate(SA[jd.epoch[1], jd.epoch[2] + dt_sec / 86400.0], jd.system)
end

function wrapto2pi(input::Real)
    return rem2pi(input, RoundDown)
end

function wraptopi(input::Real)
    return rem2pi(input, RoundNearest)
end

function anglevec(r1::AbstractVector, r2::AbstractVector)
    return acos(dot(r1, r2) / norm(r1) / norm(r2))
end

#Requires radians
function Rx(angle::Real)
    s, c = sincos(angle)
    z = zero(c)
    o = one(c)

    return @SMatrix [
        o  z  z;
        z  c  s;
        z -s  c
    ]
end

function _shadowfraction(r, r_sun)
    return _shadowfraction(r, r_sun, r_sun - r, norm(r))
end

function _shadowfraction(r, r_sun, r_sc_sun, rn)
    T = promote_type(Float64, eltype(r), eltype(r_sun))
    # Same side of Earth as Sun, no shadow
    if dot(r, r_sun) > 0
        return one(T)
    end

    # Occulting-disc shadow model (Montenbruck & Gill, Section 3.4.2, pp. 81-83)
    ds = norm(r_sc_sun)

    a = asin(RSun / ds)
    b = asin(min(REarth / rn, one(rn)))
    c = acos(clamp(-dot(r, r_sc_sun) / (rn * ds), -one(rn), one(rn)))

    # No occultation (full sunlight)
    if a + b <= c
        return one(T)
    end
    # Total occultation (umbra)
    if c <= b - a
        return zero(T)
    end
    # Annular eclipse (past umbra apex, Earth disc fully inside Sun disc)
    if c <= a - b
        return one(T) - (b / a)^2
    end

    # Partial occultation (penumbra): |b - a| < c < a + b
    x = (c^2 + a^2 - b^2) / (2 * c)
    y = sqrt(max(a^2 - x^2, zero(x)))
    A = a^2 * acos(clamp(x / a, -one(x), one(x))) +
        b^2 * acos(clamp((c - x) / b, -one(x), one(x))) -
        c * y
    return one(T) - A / (π * a^2)
end

function kronecker(a::Real, b::Real)
    if a == b
        return 1.0
    else
        return 0.0
    end
end

function lla(position::AbstractVector)
    T = promote_type(Float64, eltype(position))
    r_delta_sat = hypot(position[1], position[2])
    r2d = 180.0 / pi
    lon = atan(position[2], position[1]) * r2d
    e2 = e_earth^2
    lat_rad = convert(T, atan(position[3], r_delta_sat))
    tol = 1.0e-12 * (pi / 180.0)
    for _ in 1:100
        lat_old = lat_rad
        s = sin(lat_rad)
        C = REarth / sqrt(1 - e2 * s^2)
        lat_rad = atan(position[3] + C * e2 * s, r_delta_sat)
        abs(lat_rad - lat_old) <= tol && break
    end
    s, c = sincos(lat_rad)
    C = REarth / sqrt(1 - e2 * s^2)

    h = r_delta_sat / c - C

    return lat_rad * r2d, lon, h
end
