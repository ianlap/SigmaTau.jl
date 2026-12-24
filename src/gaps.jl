# Gap-tolerant stability estimation: omits terms touching missing (NaN) samples (SP1065 §10.4).

struct _GapRecord
    x::Vector{Float64}              # phase [s], 0 at missing samples
    bad::Vector{Int}                # prefix count of missing units
    edges::Bool                     # true for FrequencyData (units are frequency intervals)
    raw::Vector{Float64}            # original phase or frequency values for unbridged noise ID
    tau0::Float64                   # sample interval [s]
end

_anynan(v) = mapreduce(isnan, |, v; init=false) # vectorized scan (~5x faster than any on gap-free data)
_allfinite(v) = mapreduce(isfinite, &, v; init=true)
_has_gaps(data::PhaseData) = _anynan(data.x)
_has_gaps(data::FrequencyData) = _anynan(data.y)

function _missing_prefix(v::AbstractVector{<:Real})
    bad = Vector{Int}(undef, length(v) + 1)
    bad[1] = 0
    @inbounds for k in eachindex(v)
        bad[k + 1] = bad[k] + !isfinite(v[k])
    end
    return bad
end

function _gap_record(data::PhaseData)
    raw = _f64(data.x)
    x = Float64[isfinite(v) ? v : 0.0 for v in raw]
    return _GapRecord(x, _missing_prefix(raw), false, raw, data.tau0)
end

function _gap_record(data::FrequencyData)
    raw = _f64(data.y)
    y = Float64[isfinite(v) ? v : 0.0 for v in raw]
    x = _freq_to_phase(FrequencyData(y, data.tau0)).x
    return _GapRecord(x, _missing_prefix(raw), true, raw, data.tau0)
end

function _detrend_poly_gapped(v::Vector{Float64}, deg::Int) # LSQ line (deg=1) or quadratic (deg=2) on finite samples
    out = copy(v)
    n = i1 = i2 = 0
    @inbounds for i in eachindex(v)
        if isfinite(v[i])
            n == 0 && (i1 = i)
            i2 = i
            n += 1
        end
    end
    n <= deg + 1 && return out
    mu = 0.5 * (i1 + i2)
    sc = max(1.0, 0.5 * (i2 - i1))
    if deg == 1
        s0 = Float64(n)
        s1 = s2 = 0.0
        @inbounds for i in i1:i2
            isfinite(out[i]) || continue
            t = (i - mu) / sc
            s1 += t
            s2 += t * t
        end
        det = s0 * s2 - s1 * s1
        det > 0 || return out
        inv_det = 1.0 / det
        for _ in 1:2
            sy0 = sy1 = 0.0
            @inbounds for i in i1:i2
                y = out[i]
                isfinite(y) || continue
                t = (i - mu) / sc
                sy0 += y
                sy1 += t * y
            end
            c0 = (s2 * sy0 - s1 * sy1) * inv_det
            c1 = (s0 * sy1 - s1 * sy0) * inv_det
            (isfinite(c0) && isfinite(c1)) || break
            @inbounds for i in i1:i2
                isfinite(out[i]) || continue
                out[i] -= c0 + c1 * ((i - mu) / sc)
            end
        end
        return out
    end
    s0 = Float64(n)
    s1 = s2 = s3 = s4 = 0.0
    @inbounds for i in i1:i2
        isfinite(out[i]) || continue
        t = (i - mu) / sc
        t2 = t * t
        s1 += t
        s2 += t2
        s3 += t2 * t
        s4 += t2 * t2
    end
    m00 = s2 * s4 - s3 * s3
    m01 = -(s1 * s4 - s2 * s3)
    m02 = s1 * s3 - s2 * s2
    m11 = s0 * s4 - s2 * s2
    m12 = -(s0 * s3 - s1 * s2)
    m22 = s0 * s2 - s1 * s1
    det = s0 * m00 + s1 * m01 + s2 * m02
    abs(det) > 0 || return out
    inv_det = 1.0 / det
    for _ in 1:2
        sy0 = sy1 = sy2 = 0.0
        @inbounds for i in i1:i2
            r = out[i]
            isfinite(r) || continue
            t = (i - mu) / sc
            sy0 += r
            sy1 += t * r
            sy2 += t * t * r
        end
        c0 = (m00 * sy0 + m01 * sy1 + m02 * sy2) * inv_det
        c1 = (m01 * sy0 + m11 * sy1 + m12 * sy2) * inv_det
        c2 = (m02 * sy0 + m12 * sy1 + m22 * sy2) * inv_det
        (isfinite(c0) && isfinite(c1) && isfinite(c2)) || break
        @inbounds for i in i1:i2
            isfinite(out[i]) || continue
            t = (i - mu) / sc
            out[i] -= c0 + (c1 + c2 * t) * t
        end
    end
    return out
end

function _mask_outliers_gapped(v::Vector{Float64}) # 5σ outlier masking preserving time indices
    s = maxabs = 0.0
    n = 0
    @inbounds for x in v
        if isfinite(x)
            s += x
            n += 1
            a = abs(x)
            a > maxabs && (maxabs = a)
        end
    end
    n < 3 && return copy(v)
    mu = s / n
    ss = 0.0
    @inbounds for x in v
        if isfinite(x)
            d = x - mu
            ss += d * d
        end
    end
    sd = sqrt(ss / (n - 1))
    (sd == 0 || sd <= eps() * maxabs) && return copy(v)
    thr = 5.0 * sd
    out = copy(v)
    @inbounds for i in eachindex(v)
        isfinite(v[i]) && abs(v[i] - mu) >= thr && (out[i] = NaN)
    end
    return out
end

function _lag1_acf_gapped(z::Vector{Float64}, lag::Int)
    N = length(z)
    N <= lag && return (NaN, 0)
    s = raw = 0.0
    nfin = 0
    @inbounds for v in z
        if isfinite(v)
            s += v
            raw += v * v
            nfin += 1
        end
    end
    nfin < 2 && return (NaN, 0)
    mu = s / nfin
    num = s1 = s2 = 0.0
    npairs = 0
    @inbounds for i in 1:(N - lag)
        a, b = z[i], z[i + lag]
        if isfinite(a) && isfinite(b)
            da, db = a - mu, b - mu
            num += da * db
            s1 += da * da
            s2 += db * db
            npairs += 1
        end
    end
    npairs < 4 && return (NaN, npairs)
    denom = 0.5 * (s1 + s2)
    (denom == 0.0 || (raw > 0 && denom <= eps(Float64) * raw)) && return (NaN, npairs)
    return (clamp(num / denom, -0.999999, 0.999999), npairs)
end

function _freq_block_avg(yr::Vector{Float64}, m::Int) # complete m-sample frequency block averages
    m == 1 && return yr
    Ny = length(yr)
    L = Ny - m + 1
    L < 1 && return Float64[]
    bad = Vector{Int}(undef, Ny + 1)
    cs = Vector{Float64}(undef, Ny + 1)
    bad[1] = 0
    cs[1] = 0.0
    @inbounds for i in 1:Ny
        ok = isfinite(yr[i])
        bad[i + 1] = bad[i] + !ok
        cs[i + 1] = cs[i] + (ok ? yr[i] : 0.0)
    end
    yb = Vector{Float64}(undef, L)
    inv_m = 1.0 / m
    @inbounds for i in 1:L
        yb[i] = bad[i + m] == bad[i] ? (cs[i + m] - cs[i]) * inv_m : NaN
    end
    return yb
end

function _gap_neff_pairs(v::Vector{Float64}, is_freq::Bool, m::Int)
    N = length(v)
    if !is_freq
        N <= m && return 0
        c = 0
        @inbounds for i in 1:(N - m)
            c += isfinite(v[i]) & isfinite(v[i + m])
        end
        return c ÷ m
    end
    N < 2m && return 0
    bad = _missing_prefix(v)
    c = 0
    @inbounds for i in 1:(N - 2m + 1)
        c += bad[i + 2m] == bad[i]
    end
    return c ÷ m
end

function _gap_lag1_alpha(v_det::Vector{Float64}, is_freq::Bool, m::Int, dmin::Int, dmax::Int)
    z = is_freq ? _freq_block_avg(v_det, m) : v_det
    d = is_freq ? 1 : 0 # frequency is already the 1st phase difference (SP1065 §5.5.6)
    dmin_eff = is_freq ? max(dmin, 1) : dmin
    while true
        r1, npairs = _lag1_acf_gapped(z, m)
        (isnan(r1) || npairs < max(4, 4 * m)) && return NaN
        rho = r1 / (1.0 + r1)
        if d >= dmin_eff && (rho < 0.25 || d >= dmax)
            alpha = 2.0 - 2.0 * (rho + d)
            return isnan(alpha) ? NaN : alpha
        end
        L = length(z) - m
        L < 5 && return NaN
        zn = Vector{Float64}(undef, L)
        @inbounds for i in 1:L
            zn[i] = z[i + m] - z[i]
        end
        z = zn
        d += 1
    end
end

function _gap_rn_at(v_det::Vector{Float64}, is_freq::Bool, m::Int)
    if is_freq
        g = _gap_record(FrequencyData(v_det, 1.0))
        md, nm = _gap_core(:mdev, g, [m])
        ad, na = _gap_core(:adev, g, [m])
        (nm[1] >= 2 && na[1] >= 2) && return (md[1], ad[1], 1.0)
        return (NaN, ad[1], 1.0)
    end
    g = _gap_record(PhaseData(v_det, 1.0))
    ad, na = _gap_core(:adev, g, [m])
    na[1] >= 2 || return (NaN, NaN, 1.0)
    md, nm = _gap_core(:mdev, g, [m])
    nm[1] >= max(4, min(2m, na[1] ÷ 2)) && return (md[1], ad[1], 1.0)
    N = length(v_det)
    N < 3m && return (nm[1] >= 2 ? md[1] : NaN, ad[1], 1.0)
    cnt = Vector{Int}(undef, N + 1) # partial-block MDEV over windows with >= ceil(m/2) valid samples
    cs = Vector{Float64}(undef, N + 1)
    cnt[1] = 0
    cs[1] = 0.0
    @inbounds for i in 1:N
        ok = isfinite(v_det[i])
        cnt[i + 1] = cnt[i] + ok
        cs[i + 1] = cs[i] + (ok ? v_det[i] : 0.0)
    end
    min_c = cld(m, 2)
    s = fsum = 0.0
    n = 0
    @inbounds for i in 1:(N - 3m + 1)
        c1 = cnt[i + m] - cnt[i]
        c2 = cnt[i + 2m] - cnt[i + m]
        c3 = cnt[i + 3m] - cnt[i + 2m]
        (c1 >= min_c && c2 >= min_c && c3 >= min_c) || continue
        d2 = (cs[i + 3m] - cs[i + 2m]) / c3 - 2.0 * (cs[i + 2m] - cs[i + m]) / c2 + (cs[i + m] - cs[i]) / c1
        s += d2 * d2
        n += 1
        fsum += (c1 + c2 + c3) / (3.0 * m)
    end
    n >= max(4, nm[1]) || return (nm[1] >= 2 ? md[1] : NaN, ad[1], 1.0)
    return (sqrt(s / (2.0 * n * Float64(m)^2)), ad[1], fsum / n)
end

function _gap_b1_alpha(v_det::Vector{Float64}, is_freq::Bool, m::Int, b1_length::Symbol, detrended::Bool)
    g = is_freq ? _gap_record(FrequencyData(v_det, 1.0)) : _gap_record(PhaseData(v_det, 1.0))
    ad, na = _gap_core(:adev, g, [m])
    (na[1] >= 2 && isfinite(ad[1]) && ad[1] > 0) || return NaN
    avar = ad[1] * ad[1]
    yb = if !is_freq
        N = length(v_det)
        out = Float64[]
        inv_m = 1.0 / m
        @inbounds for i in 1:(N - m)
            a, b = v_det[i], v_det[i + m]
            isfinite(a) && isfinite(b) && push!(out, (b - a) * inv_m)
        end
        out
    else
        filter(isfinite, _freq_block_avg(v_det, m))
    end
    n_avg = length(yb) ÷ m
    n_avg >= 2 || return NaN
    mus, alphas = (1, 0, -1, -2), (-2, -1, 0, 2)
    r = (length(v_det) - !is_freq) / Float64(m)
    hd, nh = detrended && b1_length === :averaged && r >= 5.0 ? _gap_core(:hdev, g, [m]) : ([NaN], [0])
    if nh[1] >= 2 && hd[1] > 0 # the ratio of _noise_id_b1rn, over the record's span
        B1 = var(yb) / hd[1]^2
        b1s = (_b1_hadamard_theory(r, 1), _b1_hadamard_theory(r, 0),
               _b1_hadamard_theory(r, -1), _b1_hadamard_theory(r, -2))
    else
        B1 = var(yb) / avar
        Nav = b1_length === :averaged ? n_avg : count(isfinite, v_det) - 1
        Nav >= 2 || return NaN
        b1s = (_b1_theory(Nav, 1), _b1_theory(Nav, 0), _b1_theory(Nav, -1), _b1_theory(Nav, -2))
    end
    mu_best, alpha_int = mus[end], alphas[end]
    for i in 1:(length(mus) - 1)
        if B1 > sqrt(b1s[i] * b1s[i + 1])
            mu_best = mus[i]
            alpha_int = alphas[i]
            break
        end
    end
    if mu_best == -2
        md, ad2, f = _gap_rn_at(v_det, is_freq, m)
        if !isnan(md) && ad2 > 0
            alpha_int = (md / ad2)^2 > sqrt((_rn_theory(m, 0) / f) * _rn_theory(m, -1)) ? 1 : 2
        end
    end
    return Float64(alpha_int)
end

function _gap_max_m_neff(v_clean::Vector{Float64}, is_freq::Bool, target::Int, m_cap::Int)
    _gap_neff_pairs(v_clean, is_freq, 1) >= target || return 0
    lo, hi = 1, max(1, m_cap)
    while lo < hi
        mid = (lo + hi + 1) ÷ 2
        if _gap_neff_pairs(v_clean, is_freq, mid) >= target
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

"""
Unbridged per-`m` integer noise slopes `(alphas, ok)` on a gapped phase (`is_freq=false`)
or frequency (`is_freq=true`) record without interpolating across gaps.
"""
function _gap_noise_alphas(raw::Vector{Float64}, is_freq::Bool, m_values::Vector{Int},
                           dmin::Int, dmax::Int, remove_drift::Bool, b1_length::Symbol, b1::Bool)
    deg = is_freq ? 1 : 2
    v_clean, v_det = if remove_drift && !b1 # Hadamard drift-removed: detrend before outlier masking
        vd0 = _detrend_poly_gapped(raw, deg)
        vc = _mask_outliers_gapped(vd0)
        vc, _detrend_poly_gapped(vc, deg)
    else
        vc = _mask_outliers_gapped(raw)
        vc, remove_drift ? _detrend_poly_gapped(vc, deg) : vc
    end
    alphas, ok = Vector{Int}(undef, length(m_values)), falses(length(m_values))
    rn_cache = Dict{Int,Tuple{Float64,Float64,Float64}}()
    m_anc_max = _gap_max_m_neff(v_clean, is_freq, NEFF_RELIABLE, length(v_clean) ÷ NEFF_RELIABLE)
    m_b1_max = _gap_max_m_neff(v_clean, is_freq, B1_MIN_POINTS, length(v_clean) ÷ B1_MIN_POINTS)
    anchor_set = false
    anchor = 0
    last_mr, last_b1 = 0, NaN
    for (k, m) in enumerate(m_values)
        neff_m = _gap_neff_pairs(v_clean, is_freq, m)
        lag1 = neff_m >= NEFF_RELIABLE
        few = !lag1 && b1_length === :averaged && m_anc_max >= 1
        mr = (lag1 || b1_length !== :averaged) ? m : clamp(m_b1_max, 1, m)
        alpha = NaN
        if lag1
            alpha = _gap_lag1_alpha(v_det, is_freq, m, dmin, dmax)
        elseif b1 || !few
            if mr == last_mr
                alpha = last_b1
            else
                alpha = _gap_b1_alpha(v_det, is_freq, mr, b1_length, remove_drift)
                last_mr, last_b1 = mr, alpha
            end
        end
        if few
            if !anchor_set
                a0, o0 = _gap_noise_alphas(raw, is_freq, [m_anc_max], dmin, dmax, remove_drift, b1_length, b1)
                anchor = o0[1] ? a0[1] : 2
                anchor_set = true
            end
            b1 || (alpha = Float64(anchor))
            isnan(alpha) && (alpha = Float64(anchor))
            pm = NaN
            if anchor >= 1 && m >= 16
                mw = neff_m >= B1_MIN_POINTS ? m : min(m, max(1, m_b1_max))
                md, ad, f = get!(() -> _gap_rn_at(v_det, is_freq, mw), rn_cache, mw)
                if !isnan(md) && ad > 0
                    rn_wpm = _rn_theory(mw, 0) / f
                    rn_fpm = _rn_theory(mw, -1)
                    white = (md / ad)^2 <= sqrt(rn_wpm * rn_fpm)
                    is_pm = neff_m >= B1_MIN_POINTS ? ((md / ad)^2 < (rn_wpm + 0.5) / 2) : white
                    is_pm && (pm = white ? 2.0 : 1.0)
                elseif anchor == 2
                    pm = 2.0
                end
            elseif anchor >= 1 && alpha >= 0.5
                pm = alpha
            end
            alpha = isnan(pm) ? min(alpha, 0.0) : pm
        elseif alpha >= 0.5 && mr >= 4
            md, ad, f = get!(() -> _gap_rn_at(v_det, is_freq, mr), rn_cache, mr)
            if !isnan(md) && ad > 0
                rn_wpm = _rn_theory(mr, 0) / f
                rn_fpm = _rn_theory(mr, -1)
                if mr >= 16 && (md / ad)^2 > sqrt(rn_fpm / 2)
                    alpha = 0.0
                elseif lag1 && alpha >= 1.5 && (md / ad)^2 > sqrt(rn_wpm * rn_fpm)
                    alpha = 1.0
                end
            end
        end
        isnan(alpha) && continue
        alphas[k] = few ? Int(alpha) : _lag1_label(alpha, m, dmax >= 3 ? -4 : -2)
        ok[k] = true
    end
    return alphas, ok
end

@inline _point_ok(g::_GapRecord, k::Int) = g.edges || g.bad[k + 1] == g.bad[k]

function _gap_prefix(g::_GapRecord)
    x, N = g.x, length(g.x)
    n = 0
    si = sx = sii = six = 0.0
    @inbounds for i in 1:N
        _point_ok(g, i) || continue
        n += 1
        si += i
        sx += x[i]
        sii += Float64(i)^2
        six += i * x[i]
    end
    denom = n * sii - si^2
    slope = denom > 0 ? (n * six - si * sx) / denom : 0.0
    icpt = n > 0 ? (sx - slope * si) / n : 0.0
    cs = Vector{Float64}(undef, N + 1)
    cs[1] = 0.0
    @inbounds for i in 1:N
        cs[i + 1] = cs[i] + (_point_ok(g, i) ? x[i] - (icpt + slope * i) : 0.0)
    end
    return cs
end

@inline function _pts_ok(bad::Vector{Int}, i::Int, pts::NTuple{K,Int}) where {K}
    @inbounds for o in pts
        bad[i + o + 1] == bad[i + o] || return false
    end
    return true
end

function _gap_sum(term::F, g::_GapRecord, span::Int, pts::NTuple{K,Int}) where {F,K}
    s, n = 0.0, 0
    bad = g.bad
    hi = length(g.x) - span
    if g.edges
        @inbounds for i in 1:hi
            bad[i + span] == bad[i] || continue
            d = term(i)
            s += d * d
            n += 1
        end
    elseif K == 0
        @inbounds for i in 1:hi
            bad[i + span + 1] == bad[i] || continue
            d = term(i)
            s += d * d
            n += 1
        end
    else
        @inbounds for i in 1:hi
            _pts_ok(bad, i, pts) || continue
            d = term(i)
            s += d * d
            n += 1
        end
    end
    return s, n
end

function _gap_core(est::Symbol, g::_GapRecord, m_values::Vector{Int})
    x = g.x
    cs = (est === :mdev || est === :mhdev) ? _gap_prefix(g) : Float64[]
    devs = Vector{Float64}(undef, length(m_values))
    counts = Vector{Int}(undef, length(m_values))
    for (k, m) in enumerate(m_values)
        if m < 1
            devs[k] = NaN
            counts[k] = 0
            continue
        end
        if est === :adev
            s, n = _gap_sum(i -> @inbounds(x[i + 2m] - 2x[i + m] + x[i]), g, 2m, (0, m, 2m))
            v, nmin = s / (2.0 * n * Float64(m)^2 * g.tau0^2), 2
        elseif est === :hdev
            s, n = _gap_sum(i -> @inbounds(x[i + 3m] - 3x[i + 2m] + 3x[i + m] - x[i]), g, 3m, (0, m, 2m, 3m))
            v, nmin = s / (6.0 * n * Float64(m)^2 * g.tau0^2), 2
        elseif est === :mdev
            s, n = _gap_sum(i -> @inbounds(cs[i + 3m] - 3cs[i + 2m] + 3cs[i + m] - cs[i]), g, 3m - 1, ())
            v, nmin = s / (2.0 * n * Float64(m)^4 * g.tau0^2), 2
        elseif est === :mhdev
            s, n = _gap_sum(i -> @inbounds(cs[i + 4m] - 4cs[i + 3m] + 6cs[i + 2m] - 4cs[i + m] + cs[i]),
                            g, 4m - 1, ())
            v, nmin = s / (6.0 * n * Float64(m)^4 * g.tau0^2), 2
        else # :tierms
            s, n = _gap_sum(i -> @inbounds(x[i + m] - x[i]), g, m, (0, m))
            v, nmin = s / n, 1
        end
        ok = n >= nmin
        devs[k] = ok ? sqrt(v) : NaN
        counts[k] = ok ? n : 0
    end
    return devs, counts
end

function _gap_mtie(g::_GapRecord, m_values::Vector{Int})
    N = length(g.x)
    devs = Vector{Float64}(undef, length(m_values))
    counts = Vector{Int}(undef, length(m_values))
    maxq = Vector{Int}(undef, N)
    minq = Vector{Int}(undef, N)
    if !g.edges
        @inbounds for (k, m) in enumerate(m_values)
            best, n = _mtie_window_max(g.x, g.bad, false, 1, N, m, maxq, minq)
            devs[k] = n > 0 ? best : NaN
            counts[k] = n
        end
        return devs, counts
    end
    @inbounds for (k, m) in enumerate(m_values)
        best, n, lo = 0.0, 0, 1
        while lo <= N
            hi = lo
            while hi < N && g.bad[hi + 1] == g.bad[hi]
                hi += 1
            end
            b, c = _mtie_window_max(g.x, g.bad, true, lo, hi, m, maxq, minq)
            best = max(best, b)
            n += c
            lo = hi + 1
        end
        devs[k] = n > 0 ? best : NaN
        counts[k] = n
    end
    return devs, counts
end

function _mtie_window_max(x::Vector{Float64}, bad::Vector{Int}, edges::Bool,
                          lo::Int, hi::Int, m::Int, maxq::Vector{Int}, minq::Vector{Int})
    best, count = 0.0, 0
    hi - lo < m && return best, count
    h1 = h2 = 1
    t1 = t2 = 0
    @inbounds for j in lo:hi
        while h1 <= t1 && maxq[h1] < j - m
            h1 += 1
        end
        while h2 <= t2 && minq[h2] < j - m
            h2 += 1
        end
        if edges || bad[j + 1] == bad[j]
            xj = x[j]
            while h1 <= t1 && x[maxq[t1]] <= xj
                t1 -= 1
            end
            maxq[t1 += 1] = j
            while h2 <= t2 && x[minq[t2]] >= xj
                t2 -= 1
            end
            minq[t2 += 1] = j
        end
        j - lo >= m && h1 <= t1 && (best = max(best, x[maxq[h1]] - x[minq[h2]]))
    end
    if edges
        count = m >= 1 ? (hi - lo - m + 1) : 0
    else
        @inbounds for i in lo:hi-m
            (m + 1) - (bad[i + m + 1] - bad[i]) >= 2 && (count += 1) # >= 2 measured samples in window
        end
    end
    return best, count
end

function _gap_equivalent_n(est::Symbol, m::Int, n::Int)
    est === :adev && return n + 2m
    est === :mdev && return n + 3m - 1
    est === :hdev && return n + 3m
    return n + 4m - 1 # :mhdev
end

@inline _g1_int(k::Int) = k == 0 ? 0.0 : Float64(k)^2 * log(abs(Float64(k)))

@inline function _sx_fpm_unmod(j::Int, m::Int) # cancellation-free F=m, α=1 generalized autocovariance
    k = abs(j)
    k <= 64 && return 2.0 * _g1_int(k) - _g1_int(k - 1) - _g1_int(k + 1) + 2.0 * log(Float64(m))
    t = k / Float64(m)
    inv_k2 = 1.0 / (Float64(k)^2)
    return -(2.0 * log(t) + 3.0) + inv_k2 * (1.0 / 6.0 + inv_k2 / 30.0)
end

@inline function _sz_exact_lag(j::Int, m::Int, F::Int, alpha::Int, d::Int)
    if F == m && alpha == 2 # unmodified WPM: nonzero only at j = 0, m, ..., d*m
        j % m == 0 || return 0.0
        k = j ÷ m
        k > d && return 0.0
        if d == 2
            return k == 0 ? 6.0 : k == 1 ? -4.0 : 1.0
        end
        return k == 0 ? 20.0 : k == 1 ? -15.0 : k == 2 ? 6.0 : -1.0
    elseif F == m && alpha == 1 && m > 16
        if d == 2
            return 6.0 * _sx_fpm_unmod(j, m) - 4.0 * _sx_fpm_unmod(j - m, m) - 4.0 * _sx_fpm_unmod(j + m, m) +
                   _sx_fpm_unmod(j - 2m, m) + _sx_fpm_unmod(j + 2m, m)
        end
        return 20.0 * _sx_fpm_unmod(j, m) - 15.0 * _sx_fpm_unmod(j - m, m) - 15.0 * _sx_fpm_unmod(j + m, m) +
               6.0 * _sx_fpm_unmod(j - 2m, m) + 6.0 * _sx_fpm_unmod(j + 2m, m) -
               _sx_fpm_unmod(j - 3m, m) - _sx_fpm_unmod(j + 3m, m)
    elseif F == m && alpha <= 0 && m > 32
        return _compute_sz(j / Float64(m), Inf, alpha, d)
    end
    return _compute_sz(j / Float64(m), Float64(F), alpha, d)
end

function _valid_term_mask(est::Symbol, g::_GapRecord, m::Int)
    N = length(g.x)
    bad = g.bad
    span = est === :adev ? 2m : est === :hdev ? 3m : est === :mdev ? 3m - 1 : 4m - 1
    hi = N - span
    hi < 1 && return Bool[]
    mask = Vector{Bool}(undef, hi)
    if g.edges
        @inbounds for i in 1:hi
            mask[i] = bad[i + span] == bad[i]
        end
    elseif est === :mdev || est === :mhdev
        @inbounds for i in 1:hi
            mask[i] = bad[i + span + 1] == bad[i]
        end
    elseif est === :adev
        @inbounds for i in 1:hi
            mask[i] = (bad[i + 1] == bad[i]) & (bad[i + m + 1] == bad[i + m]) & (bad[i + 2m + 1] == bad[i + 2m])
        end
    else # :hdev
        @inbounds for i in 1:hi
            mask[i] = (bad[i + 1] == bad[i]) & (bad[i + m + 1] == bad[i + m]) &
                      (bad[i + 2m + 1] == bad[i + 2m]) & (bad[i + 3m + 1] == bad[i + 3m])
        end
    end
    return mask
end

function _mask_autocorr(mask::Vector{Bool}, J::Int)
    M = length(mask)
    if M <= 256
        ac = zeros(Float64, J + 1)
        @inbounds for j in 1:J
            c = 0
            for i in 1:(M - j)
                c += mask[i] & mask[i + j]
            end
            ac[j + 1] = Float64(c)
        end
        return ac
    end
    nfft = nextpow(2, M + J + 1)
    buf = zeros(Float64, nfft)
    @inbounds for i in 1:M
        mask[i] && (buf[i] = 1.0)
    end
    return irfft(abs2.(rfft(buf)), nfft)
end

"""
Exact gap-mask EDF `n² / (n + 2 Σ c_I(j) ρ(j)²)` from the valid-term mask autocorrelation `c_I(j)`.
Uses instantaneous phase noise for FM (`alpha <= 0`) and Greenhall-Riley for PM (`alpha > 0`).
"""
function _gap_edf(est::Symbol, g::_GapRecord, alpha::Int, m::Int)
    d = (est === :adev || est === :mdev) ? 2 : 3
    alpha + 2d <= 1 && return NaN
    F = (est === :mdev || est === :mhdev) ? 1 : m
    mask = _valid_term_mask(est, g, m)
    n = count(mask)
    n < 2 && return NaN
    M = length(mask)
    if alpha <= 0
        mod = (est === :mdev || est === :mhdev) && m > 1
        even = iseven(alpha)
        J = min(M - 1, even ? ((mod ? d + 1 : d) * m - 1) : _INST_FLICKER_LAGS * m)
        ac = _mask_autocorr(mask, J)
        denom = Float64(n)
        inv_m = 1.0 / Float64(m)
        if !mod
            sz0 = _sz_inst_unmod(0.0, alpha, d)
            (isfinite(sz0) && sz0 != 0.0) || return NaN
            inv_sz0_2 = 1.0 / (sz0 * sz0)
            @inbounds for j in 1:J
                cj = ac[j + 1]
                cj > 0.5 || continue
                r = _sz_inst_unmod(j * inv_m, alpha, d)
                denom += 2.0 * cj * (r * r * inv_sz0_2)
            end
        elseif even
            inv_m2 = inv_m * inv_m
            sz0 = _sz_inst_mod_even(0.0, alpha, d, inv_m2)
            (isfinite(sz0) && sz0 != 0.0) || return NaN
            inv_sz0_2 = 1.0 / (sz0 * sz0)
            @inbounds for j in 1:J
                cj = ac[j + 1]
                cj > 0.5 || continue
                r = _sz_inst_mod_even(j * inv_m, alpha, d, inv_m2)
                denom += 2.0 * cj * (r * r * inv_sz0_2)
            end
        elseif m <= _INST_ODD_M
            sz = _sz_inst_mod_odd_vec(alpha, d, m, J)
            sz0 = sz[1]
            (isfinite(sz0) && sz0 != 0.0) || return NaN
            inv_sz0_2 = 1.0 / (sz0 * sz0)
            @inbounds for j in 1:J
                cj = ac[j + 1]
                cj > 0.5 || continue
                r = sz[j + 1]
                denom += 2.0 * cj * (r * r * inv_sz0_2)
            end
        else
            sz0 = _sz_inst_mod_cont_odd(0.0, alpha, d)
            (isfinite(sz0) && sz0 != 0.0) || return NaN
            inv_sz0_2 = 1.0 / (sz0 * sz0)
            @inbounds for j in 1:J
                cj = ac[j + 1]
                cj > 0.5 || continue
                r = _sz_inst_mod_cont_odd(j * inv_m, alpha, d)
                denom += 2.0 * cj * (r * r * inv_sz0_2)
            end
        end
        return Float64(n)^2 / denom
    end
    sz0 = _sz_exact_lag(0, m, F, alpha, d)
    (isfinite(sz0) && sz0 != 0.0) || return NaN
    inv_sz0_2 = 1.0 / (sz0 * sz0)
    denom = Float64(n)
    if F == m && alpha == 2
        for k in 1:d
            lag = k * m
            lag >= M && break
            c = 0
            @inbounds for i in 1:(M - lag)
                c += mask[i] & mask[i + lag]
            end
            r = _sz_exact_lag(lag, m, F, alpha, d)
            denom += 2.0 * c * (r * r * inv_sz0_2)
        end
        return Float64(n)^2 / denom
    end
    J = min(M - 1, (d + 1) * m)
    ac = _mask_autocorr(mask, J)
    @inbounds for j in 1:J
        cj = ac[j + 1]
        cj > 0.5 || continue
        r = _sz_exact_lag(j, m, F, alpha, d)
        denom += 2.0 * cj * (r * r * inv_sz0_2)
    end
    return Float64(n)^2 / denom
end

function _gap_result(est::Symbol, g::_GapRecord, m_values::Vector{Int};
                     ci::Bool=true, remove_drift::Bool=true, overlapping::Bool=true,
                     noise=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                     pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    _check_m(est, m_values)
    overlapping || throw(ArgumentError(
        "$est: overlapping=false needs a gap-free record; fill the gaps first (fillgaps)"))
    pd = PhaseData(g.x, g.tau0)
    taus = m_values .* g.tau0
    if est === :tdev || est === :htdev
        base = _gap_result(est === :tdev ? :mdev : :mhdev, g, m_values;
                           ci=ci, remove_drift=remove_drift, noise=noise,
                           confidence=confidence, pre_noises=pre_noises)
        factor = taus ./ sqrt(est === :tdev ? 3.0 : 10.0 / 3.0)
        ci || return _result(pd, confidence, est, taus, base.dev .* factor, Symbol[], _CIBound[], Float64[], base.neff)
        return _result(pd, confidence, est, taus, base.dev .* factor, base.noise_type,
                       _scale_ci(base.ci, factor), base.edf, base.neff)
    end
    devs, ns = est === :mtie ? _gap_mtie(g, m_values) : _gap_core(est, g, m_values)
    if !ci || est === :mtie || est === :tierms
        return _result(pd, confidence, est, taus, devs, Symbol[], _CIBound[], Float64[], ns)
    end
    noises = if pre_noises !== nothing
        pre_noises
    elseif noise !== :auto
        _stated_noises(noise, est, taus, g.tau0)
    else
        if g.bad[end] == 0
            est === :adev || est === :mdev ? identify_noise(g.x, m_values, dmin=0, dmax=2) :
                                             _hadamard_noise(g.x, m_values, remove_drift)
        elseif est === :adev || est === :mdev
            alphas, ok = _gap_noise_alphas(g.raw, g.edges, m_values, 0, 2, true, :averaged, true)
            _fill_noise_symbols(alphas, ok, m_values)
        else
            alphas, ok = _gap_noise_alphas(g.raw, g.edges, m_values, 0, 3, remove_drift, :averaged, !remove_drift)
            _fill_noise_symbols(alphas, ok, m_values)
        end
    end
    d = (est === :adev || est === :mdev) ? 2 : 3
    f_step = (est === :mdev || est === :mhdev) ? 1 : 0
    edfs = Vector{Float64}(undef, length(m_values))
    if g.bad[end] == 0
        N = length(g.x)
        @inbounds for k in eachindex(m_values)
            m = m_values[k]
            edfs[k] = _calc_edf_core(_alpha_from_noise(noises[k]), d, m, f_step == 1 ? 1 : m, m, N)
        end
    else
        @inbounds for k in eachindex(m_values)
            edfs[k] = _gap_edf(est, g, _alpha_from_noise(noises[k]), m_values[k])
        end
    end
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(pd, confidence, est, taus, devs, noises, _zip_ci(lower, upper), edfs, ns)
end
