# Will need to pass options, if not the whole input, through p
function force_model(x, p, t)
    jd0 = p[1]
    opts = p[2]
    msis_ws = length(p) >= 3 ? p[3] : nothing
    grav_ws = length(p) >= 4 ? p[4] : nothing
    prop_cache = length(p) >= 5 ? p[5] : nothing
    T = promote_type(Float64, eltype(x), eltype(jd0), eltype(opts), typeof(t))
    accel = zero(SVector{3, T})
    jd = _offset_jd(jd0, t)
    pos = x[pos_inds]
    vel = x[vel_inds]
    r = norm(pos)
    r_sun = zero(SVector{3, T})
    r_sc_sun = zero(SVector{3, T})
    need_drag = opts.drag && r <= REarth + 1000.0

    if opts.non_spherical || need_drag
        Q_pef2j2000, W, Q_ecef2j2000 = prop_cache === nothing || prop_cache.eop === nothing ?
            _eval_eop_exact(jd) :
            _eval_eop(prop_cache.eop, t, jd)
        pos_ecef = Q_ecef2j2000' * pos
    end

    if opts.third_body_sun || opts.solar_radiation_pressure
        r_sun = prop_cache === nothing || prop_cache.sun === nothing ?
            _sun_pos(jd) :
            _eval_ephemeris(prop_cache.sun, t, _sun_pos, jd)
        r_sc_sun = r_sun - pos
    end

    if opts.third_body_moon
        r_moon = prop_cache === nothing || prop_cache.moon === nothing ?
            _moon_pos(jd) :
            _eval_ephemeris(prop_cache.moon, t, _moon_pos, jd)
        r_sc_moon = r_moon - pos
        temp1 = norm(r_sc_moon)^3
        temp2 = norm(r_moon)^3
        a_moon = μMOON * (r_sc_moon ./ temp1 - r_moon ./ temp2)
        accel += a_moon
    end
    if opts.third_body_sun
        temp1 = norm(r_sc_sun)^3
        temp2 = norm(r_sun)^3
        a_sun = μSUN * (r_sc_sun ./ temp1 - r_sun ./ temp2)
        accel += a_sun
    end
    if opts.solar_radiation_pressure
        a_srp = _srpaccel(pos, r_sun, r_sc_sun, r, opts)
        accel += a_srp
    end
    if opts.non_spherical
        a_nonsph = grav_ws === nothing ?
            _nonsph_accel(pos_ecef, opts.degree, opts.order) :
            _nonsph_accel(pos_ecef, grav_ws)
        accel += Q_ecef2j2000 * a_nonsph
    end
    if need_drag
        # LLA position
        lat, lon, alt = lla(pos_ecef)

        # Density
        ρ = msis_ws === nothing ?
            getDensity(jd, lat, lon, alt) :
            getDensity(jd, lat, lon, alt, msis_ws)

        if ρ != 0
            # V_Rel
            vel_ecef = W' * (Q_pef2j2000' * vel - cross(ω_earth, pos_ecef))
            v2 = vel_ecef' * vel_ecef
            if v2 > 0
                a_drag = -0.5 *
                    sqrt(v2) *
                    ρ *
                    opts.coefficient_of_drag *
                    opts.area /
                    opts.mass *
                    vel_ecef *
                    1000
                accel += Q_ecef2j2000 * a_drag
            end
        end
    end

    a_twobody = -μ / r^3 * pos
    accel += a_twobody

    return vcat(vel, accel)
end

const _RX_NEG_EPSILON = Rx(-23.43929111 * pi / 180.0)
const _EOP_TABLE_DT = 3600.0
const _SUN_TABLE_DT = 21600.0
const _MOON_TABLE_DT = 3600.0

@inline function _Rz(angle::Real)
    s, c = sincos(angle)
    z = zero(c)
    o = one(c)
    return @SMatrix [
         c  s  z;
        -s  c  z;
         z  z  o
    ]
end

struct _EOPTable
    jd0::JDate{Float64}
    t0::Float64
    inv_dt::Float64
    M_slow::Vector{SMatrix{3, 3, Float64, 9}}
    W::Vector{SMatrix{3, 3, Float64, 9}}
    ut1_offset::Vector{Float64}
end

struct _EphemerisTable
    t0::Float64
    inv_dt::Float64
    nodes::Vector{SVector{3, Float64}}
end

struct _PropagationCache{
    E <: Union{Nothing, _EOPTable},
    S <: Union{Nothing, _EphemerisTable},
    M <: Union{Nothing, _EphemerisTable},
}
    eop::E
    sun::S
    moon::M
end

function _build_eop_table(jd0::JulianDate, total_t::Real, dt::Float64 = _EOP_TABLE_DT)
    jd0_j = _as_jdate(jd0)
    total_f = Float64(SciMLBase.value(total_t))
    n_span = max(1, ceil(Int, total_f / dt))
    t0 = -dt
    n_nodes = n_span + 3
    M_slow = Vector{SMatrix{3, 3, Float64, 9}}(undef, n_nodes)
    W_vec = Vector{SMatrix{3, 3, Float64, 9}}(undef, n_nodes)
    ut1_off = Vector{Float64}(undef, n_nodes)
    @inbounds for i in 1:n_nodes
        t_i = t0 + (i - 1) * dt
        jd_i = _offset_jd(jd0_j, t_i)
        jd_tt = convert_jd(jd_i, :TT)
        jd_ut1 = convert_jd(jd_i, :UT1)
        P = mod2j200076_matrix(jd_tt)
        N = tod2mod76_matrix(jd_tt)
        eqeq = gast(jd_ut1) - gmst(jd_ut1)
        M_slow[i] = P * N * _Rz(-eqeq)
        W_vec[i] = itrf2pef76_matrix(jd_i)
        ut1_off[i] = (jd_ut1.epoch[1] - jd_i.epoch[1]) + (jd_ut1.epoch[2] - jd_i.epoch[2])
    end
    return _EOPTable(jd0_j, t0, 1.0 / dt, M_slow, W_vec, ut1_off)
end

@inline function _eval_eop_exact(jd::JulianDate)
    jd_tt = convert_jd(jd, :TT)
    jd_ut1 = convert_jd(jd, :UT1)
    P = mod2j200076_matrix(jd_tt)
    N = tod2mod76_matrix(jd_tt)
    R = pef2tod76_matrix(jd_ut1)
    W = itrf2pef76_matrix(jd)
    Q_pef2j2000 = P * N * R
    return Q_pef2j2000, W, Q_pef2j2000 * W
end

@inline function _eval_eop(tbl::_EOPTable, t::Real, jd::JulianDate)
    s = (t - tbl.t0) * tbl.inv_dt
    k = floor(Int, SciMLBase.value(s)) + 1
    if k < 1 || k >= length(tbl.M_slow)
        return _eval_eop_exact(jd)
    end
    @inbounds begin
        off0 = tbl.ut1_offset[k]
        off1 = tbl.ut1_offset[k + 1]
        # Fall back to exact SOFA inside any bin spanning a leap-second discontinuity
        if abs(off1 - off0) > 0.5 / 86400.0
            return _eval_eop_exact(jd)
        end
        u = s - (k - 1)
        om_u = one(u) - u
        M_s = om_u * tbl.M_slow[k] + u * tbl.M_slow[k + 1]
        W = om_u * tbl.W[k] + u * tbl.W[k + 1]
        ut1_off = om_u * off0 + u * off1
    end
    jd_ut1 = JDate(SA[tbl.jd0.epoch[1], tbl.jd0.epoch[2] + t / 86400.0 + ut1_off], :UT1)
    R_gmst = _Rz(-gmst(jd_ut1))
    Q_pef2j2000 = M_s * R_gmst
    return Q_pef2j2000, W, Q_pef2j2000 * W
end

function _build_ephemeris_table(fn, jd0::JulianDate, total_t::Real, dt::Float64)
    total_f = Float64(SciMLBase.value(total_t))
    n_span = max(1, ceil(Int, total_f / dt))
    t0 = -2.0 * dt
    n_nodes = n_span + 5
    nodes = Vector{SVector{3, Float64}}(undef, n_nodes)
    @inbounds for i in 1:n_nodes
        t_i = t0 + (i - 1) * dt
        nodes[i] = SVector{3, Float64}(fn(_offset_jd(jd0, t_i)))
    end
    return _EphemerisTable(t0, 1.0 / dt, nodes)
end

function _build_propagation_cache(
    jd0::JulianDate,
    total_t::Real,
    opts::NumericalOptions,
    out_frame::Symbol = :J2000,
)
    # Preserve exact derivatives if initial epoch itself carries Dual partials
    eltype(jd0) === Float64 || return nothing
    need_eop = opts.non_spherical || opts.drag || out_frame == :ITRF || out_frame == :PEF
    need_sun = opts.third_body_sun || opts.solar_radiation_pressure
    need_moon = opts.third_body_moon
    (need_eop || need_sun || need_moon) || return nothing
    eop_tbl = need_eop ? _build_eop_table(jd0, total_t, _EOP_TABLE_DT) : nothing
    sun_tbl = need_sun ? _build_ephemeris_table(_sun_pos, jd0, total_t, _SUN_TABLE_DT) : nothing
    moon_tbl = need_moon ? _build_ephemeris_table(_moon_pos, jd0, total_t, _MOON_TABLE_DT) : nothing
    return _PropagationCache(eop_tbl, sun_tbl, moon_tbl)
end

@inline function _eval_ephemeris(tbl::_EphemerisTable, t::Real, fallback_fn, jd::JulianDate)
    s = (t - tbl.t0) * tbl.inv_dt
    k = floor(Int, SciMLBase.value(s)) + 1
    nodes = tbl.nodes
    if k < 2 || k > length(nodes) - 2
        return fallback_fn(jd)
    end
    u = s - (k - 1)
    um1 = u - 1
    um2 = u - 2
    up1 = u + 1
    w0 = -u * um1 * um2 / 6
    w1 = up1 * um1 * um2 / 2
    w2 = -up1 * u * um2 / 2
    w3 = up1 * u * um1 / 6
    @inbounds return w0 * nodes[k - 1] + w1 * nodes[k] + w2 * nodes[k + 1] + w3 * nodes[k + 2]
end

#from Montenbruck & Gill's "Satellite Orbits"
function _sun_pos(JD)
    JDTDB = convert_jd(JD, :TDB)
    AS2RAD = 2.0 * pi / 360 / 3600
    T = juliancentury(_as_jdate(JDTDB))

    temp = 282.94 * pi / 180
    M = (357.5256 + 35999.049 * T) * (pi / 180)
    sM, cM = sincos(M)
    s2M, c2M = sincos(2 * M)
    λs = (6892 * sM + 72 * s2M) * AS2RAD + temp + M
    rs = 1.0e6 * (149.619 - 2.499 * cM - 0.021 * c2M)
    sλ, cλ = sincos(λs)

    return rs * _RX_NEG_EPSILON * SA[cλ, sλ, zero(λs)]
end

# From vallado, deprecated in favor of the above
# function sun_pos(JD)
#     JDUT1 = convert_jd(JD, :UT1)
#     JDTDB = convert_jd(JD, :TDB)
#     T = ((JDUT1.epoch[1] - 2451545.0) + JDUT1.epoch[2]) / 36525
#     TTDB = ((JDTDB.epoch[1] - 2451545.0) + JDTDB.epoch[2]) / 36525
#
#     ecliptic_longitude = 280.46 + 36000.771 * T
#     MSUN = 357.5277233 + 35999.05034 * TTDB
#     ecliptic_longitude += (1.914666471 * sind(MSUN) +
#                            0.019994643 * sind(2 * MSUN))
#
#     rsun = 1.000140612 - 0.016708617 * cosd(MSUN) -
#            0.000139589 * cosd(2 * MSUN)
#     rsun *= 149597870.7
#     ecliptic_obl = 23.439291 - 0.01461 * TTDB
#
#     r1 = rsun * cosd(ecliptic_longitude)
#     r2 = rsun * cosd(ecliptic_obl) * sind(ecliptic_longitude)
#     r3 = rsun * sind(ecliptic_obl) * sind(ecliptic_longitude)
#
#     return [r1, r2, r3]
# end

# From Vallado, not as accurate to JPL Ephems as the below version
# function moon_pos(JD)
#     JDTDB = convert_jd(JD, :TDB)
#     T = ((JDTDB.epoch[1] - 2451545.0) + JDTDB.epoch[2]) / 36525
#     Rearth = 6378.1363
#     ecliptic_longitude = 218.32 + 481267.8813 * T +
#                          6.29 * sind(134.9 + 477198.85 * T) -
#                          1.27 * sind(259.2 - 413335.38 * T) +
#                          0.66 * sind(235.7 + 890534.23 * T) +
#                          0.21 * sind(269.9 + 954397.7 * T) -
#                          0.19 * sind(357.5 + 35999.05 * T) -
#                          0.11 * sind(186.6 + 966404.05 * T)
#     ecliptic_latitude = 5.13 * sind(93.3 + 483202.03 * T) +
#                         0.28 * sind(228.2 + 960400.87 * T) -
#                         0.28 * sind(318.3 + 6003.18 * T) -
#                         0.17 * sind(217.6 - 407332.2 * T)
#     horizontal_parallax = 0.9508 + 0.0518 * cosd(134.9 + 477198.85 * T) +
#                           0.0095 * cosd(259.2 - 413335.38 * T) +
#                           0.0078 * cosd(235.7 + 890534.23 * T) +
#                           0.0028 * cosd(269.9 + 954397.7 * T)
#     ecliptic_obl = 23.439291 - 0.0130042 * T - 1.64e-7 * T^2 + 5.04e-7 * T^3
#     rmoon = Rearth / sind(horizontal_parallax)
#     r1 = rmoon * cosd(ecliptic_latitude) * cosd(ecliptic_longitude)
#     r2 = rmoon * (cosd(ecliptic_obl) * cosd(ecliptic_latitude) *
#                   sind(ecliptic_longitude) - sind(ecliptic_obl) *
#                                              sind(ecliptic_latitude))
#     r3 = rmoon * (sind(ecliptic_obl) * cosd(ecliptic_latitude) *
#                   sind(ecliptic_longitude) + cosd(ecliptic_obl) *
#                                              sind(ecliptic_latitude))
#     return [r1, r2, r3]
# end

# From Montenbruck & Gill's "Satellite Orbits"
function _moon_pos(JD)
    JDTDB = convert_jd(JD, :TDB)
    T = juliancentury(_as_jdate(JDTDB))
    AS2RAD = 2.0 * pi / 360 / 3600

    # Mean elements of lunar orbit, units in radians
    L0 = pi / 180 * (218.31617 + 481267.88088 * T - 1.3972 * T)
    l = pi / 180 * (134.96292 + 477198.86753 * T)
    lp = pi / 180 * (357.52543 + 35999.04944 * T)
    F = pi / 180 * (93.27283 + 483202.01873 * T)
    D = pi / 180 * (297.85027 + 445267.11135 * T)

    sl, cl = sincos(l)
    s2l, c2l = sincos(2 * l)
    s2D, c2D = sincos(2 * D)
    sl_m_2D, cl_m_2D = sincos(l - 2 * D)
    s2l_m_2D, c2l_m_2D = sincos(2 * l - 2 * D)
    sl_p_lp_m_2D, cl_p_lp_m_2D = sincos(l + lp - 2 * D)
    sl_p_2D, cl_p_2D = sincos(l + 2 * D)
    slp_m_2D, clp_m_2D = sincos(lp - 2 * D)
    s2F = sin(2 * F)
    slp = sin(lp)

    # Moon longitude
    λm = 22640.0 * sl +
        769 * s2l -
        4586 * sl_m_2D +
        2370 * s2D -
        668 * slp -
        412 * s2F -
        212 * s2l_m_2D -
        206 * sl_p_lp_m_2D +
        192 * sl_p_2D -
        165 * slp_m_2D +
        148 * sin(l - lp) -
        125 * sin(D) -
        110 * sin(l + lp) -
        55 * sin(2 * F - 2 * D)
    λm *= AS2RAD
    λm += L0

    # Moon latitude
    temp = (412 * s2F + 541 * slp) * AS2RAD
    βm = 18520 * sin(F + λm - L0 + temp) -
        526 * sin(F - 2 * D) +
        44 * sin(l + F - 2 * D) -
        31 * sin(F - l - 2 * D) -
        25 * sin(F - 2 * l) -
        23 * sin(lp + F - 2 * D) +
        21 * sin(F - l) +
        11 * sin(F - lp - 2 * D)
    βm *= AS2RAD

    # Moon distance (in km) — cos(2D - l) == cos(l - 2D)
    rm = 385000.0 -
        20905 * cl -
        3699 * cl_m_2D -
        2956 * c2D -
        570 * c2l +
        246 * c2l_m_2D -
        205 * clp_m_2D -
        171 * cl_p_2D -
        152 * cl_p_lp_m_2D

    # Position
    sλ, cλ = sincos(λm)
    sβ, cβ = sincos(βm)
    return rm * _RX_NEG_EPSILON * SA[cλ * cβ, sλ * cβ, sβ]
end

function _srpaccel(r, r_sun, opts)
    return _srpaccel(r, r_sun, r_sun - r, norm(r), opts)
end

function _srpaccel(r, r_sun, r_sc_sun, rn, opts)
    T = promote_type(Float64, eltype(r), eltype(r_sun), eltype(opts))
    # Check for umbra & penumbra conditions
    shadow_val = _shadowfraction(r, r_sun, r_sc_sun, rn)
    # If umbra, return zeros
    if shadow_val == 0.0
        return zero(SVector{3, T})
    end
    p_srp = 1367.0 / 3.0e8 # W*s/m3
    a_srp = -p_srp *
        opts.coefficient_of_radiation *
        opts.area /
        opts.mass *
        AU^2 /
        norm(r_sc_sun)^3 *
        r_sc_sun
    a_srp /= 1000 # convert to km
    return shadow_val * a_srp
    # If penumbra, return partial acceleration value
end

function _factorial_term(l, m)
    δk = m == 0 ? 1 : 2
    temp = δk * (2 * l + 1)
    for i in (l - m + 1):(l + m)
        temp /= i
    end
    return sqrt(temp)
end

struct _GravityWorkspace{T <: Real}
    lmax::Int
    mmax::Int
    C::Matrix{Float64}
    S::Matrix{Float64}
    diag_f::Vector{Float64}
    c1::Matrix{Float64}
    c2::Matrix{Float64}
    fp::Matrix{Float64}
    fm::Matrix{Float64}
    fz::Matrix{Float64}
    V::Matrix{T}
    W::Matrix{T}
end

function _GravityWorkspace(::Type{T}, degree::Int, order::Int) where {T <: Real}
    lmax = degree
    mmax = min(order, degree)
    C = zeros(Float64, lmax + 1, mmax + 1)
    S = zeros(Float64, lmax + 1, mmax + 1)
    @inbounds for m in 0:mmax, l in m:lmax
        C[l + 1, m + 1] = NormGravityModel_C[l + 1, m + 1]
        S[l + 1, m + 1] = NormGravityModel_S[l + 1, m + 1]
    end

    diag_f = Vector{Float64}(undef, mmax + 1)
    @inbounds for m in 1:(mmax + 1)
        diag_f[m] = m == 1 ? sqrt(3.0) : sqrt((2m + 1) / (2m))
    end

    c1 = zeros(Float64, lmax + 2, mmax + 2)
    c2 = zeros(Float64, lmax + 2, mmax + 2)
    @inbounds for m in 0:(mmax + 1)
        for l in (m + 1):(lmax + 1)
            c1[l + 1, m + 1] = sqrt((2l + 1) * (2l - 1) / ((l - m) * (l + m)))
            if l >= m + 2
                c2[l + 1, m + 1] = sqrt(
                    (2l + 1) * (l - m - 1) * (l + m - 1) /
                        ((2l - 3) * (l - m) * (l + m)),
                )
            end
        end
    end

    fp = zeros(Float64, lmax + 1, mmax + 1)
    fm = zeros(Float64, lmax + 1, mmax + 1)
    fz = zeros(Float64, lmax + 1, mmax + 1)
    @inbounds for l in 0:lmax
        fp[l + 1, 1] = sqrt((2l + 1) * (l + 1) * (l + 2) / (2.0 * (2l + 3)))
        fz[l + 1, 1] = (l + 1) * sqrt((2l + 1) / (2l + 3))
        for m in 1:min(l, mmax)
            ratio = (2l + 1) / (2l + 3)
            fp[l + 1, m + 1] = 0.5 * sqrt(ratio * (l + m + 1) * (l + m + 2))
            dm = m == 1 ? 2.0 : 1.0
            fm[l + 1, m + 1] = 0.5 * sqrt(dm * ratio * (l - m + 1) * (l - m + 2))
            fz[l + 1, m + 1] = sqrt(ratio * (l - m + 1) * (l + m + 1))
        end
    end

    V = zeros(T, lmax + 2, mmax + 2)
    W = zeros(T, lmax + 2, mmax + 2)
    return _GravityWorkspace{T}(lmax, mmax, C, S, diag_f, c1, c2, fp, fm, fz, V, W)
end

function _nonsph_accel(pos::AbstractVector, degree::Int, order::Int)
    T = promote_type(Float64, eltype(pos))
    degree < 2 && return zero(SVector{3, T})
    ws = _GravityWorkspace(T, degree, order)
    return _nonsph_accel(pos, ws)
end

function _nonsph_accel(pos::AbstractVector, ws::_GravityWorkspace{T}) where {T <: Real}
    PT = promote_type(Float64, eltype(pos))
    ws.lmax < 2 && return zero(SVector{3, PT})
    if PT === T
        return _nonsph_accel_impl(pos, ws, ws.V, ws.W)
    else
        V = zeros(PT, ws.lmax + 2, ws.mmax + 2)
        W = zeros(PT, ws.lmax + 2, ws.mmax + 2)
        return _nonsph_accel_impl(pos, ws, V, W)
    end
end

function _nonsph_accel_impl(
    pos::AbstractVector,
    ws::_GravityWorkspace,
    V::Matrix{PT},
    W::Matrix{PT},
) where {PT <: Real}
    lmax = ws.lmax
    mmax = ws.mmax
    r2 = dot(pos, pos)
    r = sqrt(r2)
    Rr2 = REarth / r2
    xR = pos[1] * Rr2
    yR = pos[2] * Rr2
    zR = pos[3] * Rr2
    RE_Rr2 = REarth * Rr2

    @inbounds begin
        V[1, 1] = REarth / r
        W[1, 1] = zero(PT)

        # Zonals (m = 0)
        V[2, 1] = ws.c1[2, 1] * zR * V[1, 1]
        for l in 2:(lmax + 1)
            V[l + 1, 1] = ws.c1[l + 1, 1] * zR * V[l, 1] -
                ws.c2[l + 1, 1] * RE_Rr2 * V[l - 1, 1]
        end

        # Sectorials and Tesserals (m >= 1)
        for m in 1:(mmax + 1)
            df = ws.diag_f[m]
            vmm = V[m, m]
            wmm = W[m, m]
            V[m + 1, m + 1] = df * (xR * vmm - yR * wmm)
            W[m + 1, m + 1] = df * (xR * wmm + yR * vmm)
            if m + 1 <= lmax + 1
                c1v = ws.c1[m + 2, m + 1]
                V[m + 2, m + 1] = c1v * zR * V[m + 1, m + 1]
                W[m + 2, m + 1] = c1v * zR * W[m + 1, m + 1]
            end
            for l in (m + 2):(lmax + 1)
                c1v = ws.c1[l + 1, m + 1]
                c2v = ws.c2[l + 1, m + 1]
                V[l + 1, m + 1] = c1v * zR * V[l, m + 1] - c2v * RE_Rr2 * V[l - 1, m + 1]
                W[l + 1, m + 1] = c1v * zR * W[l, m + 1] - c2v * RE_Rr2 * W[l - 1, m + 1]
            end
        end

        # Accumulate accelerations (backwards from high degree/order for summation precision)
        ax = zero(PT)
        ay = zero(PT)
        az = zero(PT)

        for m in mmax:-1:1
            for l in lmax:-1:m
                C = ws.C[l + 1, m + 1]
                S = ws.S[l + 1, m + 1]
                fpv = ws.fp[l + 1, m + 1]
                fmv = ws.fm[l + 1, m + 1]
                fzv = ws.fz[l + 1, m + 1]
                v_p = V[l + 2, m + 2]
                w_p = W[l + 2, m + 2]
                v_m = V[l + 2, m]
                w_m = W[l + 2, m]
                v_0 = V[l + 2, m + 1]
                w_0 = W[l + 2, m + 1]
                ax += fpv * (-C * v_p - S * w_p) + fmv * (C * v_m + S * w_m)
                ay += fpv * (-C * w_p + S * v_p) + fmv * (-C * w_m + S * v_m)
                az += fzv * (-C * v_0 - S * w_0)
            end
        end

        # m == 0
        for l in lmax:-1:2
            C = ws.C[l + 1, 1]
            ax -= ws.fp[l + 1, 1] * C * V[l + 2, 2]
            ay -= ws.fp[l + 1, 1] * C * W[l + 2, 2]
            az -= ws.fz[l + 1, 1] * C * V[l + 2, 1]
        end
    end

    return (μ / REarth^2) * SA[ax, ay, az]
end
