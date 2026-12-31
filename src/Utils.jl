function wrapto2pi(input::Float64)
    return rem2pi(input, RoundDown)
end

function wraptopi(input::Float64)
    return rem2pi(input, RoundNearest)
end

function anglevec(r1::AbstractVector, r2::AbstractVector)
    return acos(dot(r1, r2) / norm(r1) / norm(r2))
end

#Requires radians
function Rx(angle::Real)
    c = cos(angle)
    s = sin(angle)

    return SMatrix{3, 3, Float64}([+1.0 0.0 0.0; 0.0 +c +s; 0.0 -s +c])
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
    r_delta_sat = sqrt(position[1]^2 + position[2]^2)
    lon = atand(position[2], position[1])
    δ = atand(position[3], r_delta_sat)
    C = 0.0
    lat = δ
    lat_old = 2 * lat
    while abs(lat - lat_old) > 1.0e-8
        lat_old = lat
        C = REarth / sqrt(1 - e_earth^2 * sind(lat)^2)
        lat = atand(position[3] + C * e_earth^2 * sind(lat), r_delta_sat)
    end

    h = r_delta_sat / cosd(lat) - C

    return lat, lon, h
end
