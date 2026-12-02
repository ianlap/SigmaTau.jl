# Gap-tolerant stability estimation: omits terms touching missing (NaN) samples (SP1065 §10.4).

mutable struct _GapRecord
    const x::Vector{Float64}        # phase [s], 0 at missing samples
    const bad::Vector{Int}          # prefix count of missing units
    const edges::Bool               # true for FrequencyData (units are frequency intervals)
    const raw::Vector{Float64}      # original phase or frequency values for lazy noise_x
    noise_x::Vector{Float64}        # gap-bridged phase for noise identification
    noise_ready::Bool               # whether noise_x has been built
    const tau0::Float64             # sample interval [s]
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
    return _GapRecord(x, _missing_prefix(raw), false, raw, Float64[], false, data.tau0)
end

function _gap_record(data::FrequencyData)
    raw = _f64(data.y)
    y = Float64[isfinite(v) ? v : 0.0 for v in raw]
    x = _freq_to_phase(FrequencyData(y, data.tau0)).x
    return _GapRecord(x, _missing_prefix(raw), true, raw, Float64[], false, data.tau0)
end

function _gap_noise_x!(g::_GapRecord)
    if !g.noise_ready
        g.noise_x = _gap_noise_record(g.raw, g.edges, g.edges ? g.tau0 : 1.0)
        g.noise_ready = true
    end
    return g.noise_x
end

function _gap_noise_record(v::Vector{Float64}, is_freq::Bool, scale::Float64=1.0)
    i1 = findfirst(isfinite, v)
    i1 === nothing && return Float64[]
    i2 = findlast(isfinite, v)::Int
    w = v[i1:i2]
    prev = 1
    @inbounds for k in 2:length(w)
        isfinite(w[k]) || continue
        for j in prev+1:k-1
            w[j] = w[prev] + (w[k] - w[prev]) * (j - prev) / (k - prev) # linear bridge for noise ID
        end
        prev = k
    end
    is_freq || return w
    x = Vector{Float64}(undef, length(w) + 1)
    x[1], acc = 0.0, 0.0
    @inbounds for k in eachindex(w)
        acc += w[k] * scale
        x[k + 1] = acc
    end
    return x
end

@inline _span_ok(g::_GapRecord, a::Int, b::Int) = g.edges ? g.bad[b] == g.bad[a] : g.bad[b + 1] == g.bad[a]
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
        nx = _gap_noise_x!(g)
        est === :adev || est === :mdev ? identify_noise(nx, m_values, dmin=0, dmax=2) :
                                         _hadamard_noise(nx, m_values, remove_drift)
    end
    d = (est === :adev || est === :mdev) ? 2 : 3
    f_step = (est === :mdev || est === :mhdev) ? 1 : 0
    edfs = Vector{Float64}(undef, length(m_values))
    @inbounds for k in eachindex(m_values)
        m = m_values[k]
        n_eq = _gap_equivalent_n(est, m, ns[k])
        edfs[k] = _calc_edf_core(_alpha_from_noise(noises[k]), d, m, f_step == 1 ? 1 : m, m, n_eq)
    end
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(pd, confidence, est, taus, devs, noises, _zip_ci(lower, upper), edfs, ns)
end
