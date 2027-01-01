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
    # Same side of Earth as Sun, no shadow
    if dot(r, r_sun) > 0
        return 1.0
    end

    # Occulting-disc shadow model (Montenbruck & Gill, Section 3.4.2, pp. 81-83)
    r_sc_sun = r_sun - r
    rn = norm(r)
    ds = norm(r_sc_sun)

    a = asin(RSun / ds)
    b = asin(min(REarth / rn, one(rn)))
    c = acos(clamp(-dot(r, r_sc_sun) / (rn * ds), -one(rn), one(rn)))

    # No occultation (full sunlight)
    if a + b <= c
        return 1.0
    end
    # Total occultation (umbra)
    if c <= b - a
        return 0.0
    end
    # Annular eclipse (past umbra apex, Earth disc fully inside Sun disc)
    if c <= a - b
        return 1.0 - (b / a)^2
    end

    # Partial occultation (penumbra): |b - a| < c < a + b
    x = (c^2 + a^2 - b^2) / (2 * c)
    y = sqrt(max(a^2 - x^2, zero(x)))
    A = a^2 * acos(clamp(x / a, -one(x), one(x))) +
        b^2 * acos(clamp((c - x) / b, -one(x), one(x))) -
        c * y
    return 1.0 - A / (π * a^2)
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
    lon = atand(position[2], position[1])
    lat = convert(T, atand(position[3], r_delta_sat))
    C = REarth / sqrt(1 - e_earth^2 * sind(lat)^2)
    for _ in 1:100
        lat_old = lat
        C = REarth / sqrt(1 - e_earth^2 * sind(lat)^2)
        lat = atand(position[3] + C * e_earth^2 * sind(lat), r_delta_sat)
        abs(lat - lat_old) <= 1.0e-8 && break
    end

    h = r_delta_sat / cosd(lat) - C

    return lat, lon, h
end
