# Sample statistics, Scott-rule histograms, and FFT autocorrelation (Stable32 Statistics/Histogram/ACF).

const _MAX_BINS = 1000 # upper cap on automatic histogram bins

"""
    sample_statistics(data::PhaseData) -> NamedTuple
    sample_statistics(data::FrequencyData) -> NamedTuple

Basic sample statistics (`NaN`-safe, needs at least 3 measured samples), returning
`(n, gaps, min, max, mean, median, std, std_y, adev, noise)` with `std_y` as the fractional-frequency
standard deviation and `adev` / `noise` evaluated at `tau0`.
"""
sample_statistics(data::PhaseData) = _sample_statistics(_f64(data.x), data.tau0, false)
sample_statistics(data::FrequencyData) = _sample_statistics(_f64(data.y), data.tau0, true)

function _sample_statistics(v::Vector{Float64}, tau0::Float64, is_freq::Bool)
    w = filter(isfinite, v)
    n = length(w)
    n >= 3 || throw(ArgumentError("sample_statistics needs three samples measured, got $n"))
    s, k, d = 0.0, 0, is_freq ? 1 : 2
    @inbounds for i in 1:length(v)-d
        t = is_freq ? v[i + 1] - v[i] : (v[i + 2] - 2v[i + 1] + v[i]) / tau0
        isfinite(t) || continue
        s += t * t
        k += 1
    end
    y = is_freq ? w : filter(isfinite, diff(v) ./ tau0)
    nz = is_freq ? identify_noise(FrequencyData(v, tau0), [1])[1] : identify_noise(v, [1])[1]
    return (n=n, gaps=length(v) - n, min=minimum(w), max=maximum(w),
            mean=mean(w), median=_middle(w), std=std(w),
            std_y=length(y) >= 2 ? std(y) : NaN,
            adev=k > 0 ? sqrt(s / (2k)) : NaN,
            noise=nz)
end

function _scott_bins(v::Vector{Float64})
    w = filter(isfinite, v)
    length(w) >= 2 || return 1
    lo, hi = extrema(w)
    h = 3.49 * std(w) * length(w)^(-1 / 3)
    h > 0 || return 1
    return clamp(ceil(Int, (hi - lo) / h), 1, _MAX_BINS)
end

"""
    sample_histogram(data::PhaseData; bins) -> NamedTuple
    sample_histogram(data::FrequencyData; bins) -> NamedTuple

Equal-width histogram of measured samples (needs at least 2 finite samples), returning
`(edges, counts, n, mean, std)`.

- `bins`: number of bins; defaults to Scott's rule (`3.49 * std * n^(-1/3)`), capped at 1000.
"""
sample_histogram(data::PhaseData; bins::Integer=_scott_bins(_f64(data.x))) =
    _sample_histogram(_f64(data.x), Int(bins))
sample_histogram(data::FrequencyData; bins::Integer=_scott_bins(_f64(data.y))) =
    _sample_histogram(_f64(data.y), Int(bins))

function _sample_histogram(v::Vector{Float64}, bins::Int)
    bins >= 1 || throw(ArgumentError("bins must be at least 1, got $bins"))
    w = filter(isfinite, v)
    n = length(w)
    n >= 2 || throw(ArgumentError("sample_histogram needs two samples measured, got $n"))
    lo, hi = extrema(w)
    counts = zeros(Int, hi > lo ? bins : 1)
    nb = length(counts)
    edges = nb == 1 ? [lo, hi] : collect(range(lo, hi; length=nb + 1))
    width = (hi - lo) / nb
    @inbounds for x in w
        k = clamp(width > 0 ? floor(Int, (x - lo) / width) + 1 : 1, 1, nb)
        k < nb && x >= edges[k + 1] && (k += 1)
        k > 1 && x < edges[k] && (k -= 1)
        counts[k] += 1
    end
    return (edges=edges, counts=counts, n=n, mean=mean(w), std=std(w))
end

_check_acf_m(m::Integer) = m >= 1 || throw(ArgumentError("acf: m must be at least 1, got $m"))

"""
    acf(data::PhaseData; m=1, lags=-1) -> NamedTuple
    acf(data::FrequencyData; m=1, lags=-1) -> NamedTuple

Sample autocorrelation `r_k` at averaging factor `m` on a gap-free record, returning
`(lag, r, m, tau, n, alpha, noise)` with `tau` in s.

- `m=1`: averaging factor (`tau = m * tau0`).
- `lags=-1`: largest lag `K` in `0:(N - 1)`; `-1` defaults to `N ÷ 2`.
"""
function acf(data::PhaseData; m::Integer=1, lags::Integer=-1)
    _check_acf_m(m)
    x = _f64(data.x)
    return _acf(x, x[1:m:end], m, lags, data.tau0)
end

function acf(data::FrequencyData; m::Integer=1, lags::Integer=-1)
    _check_acf_m(m)
    y = _f64(data.y)
    z = Float64[sum(@view y[(j - 1) * m + 1:j * m]) / m for j in 1:length(y) ÷ m]
    return _acf(_freq_to_phase(data).x, z, m, lags, data.tau0)
end

function _acf(x::Vector{Float64}, z::Vector{Float64}, m::Integer, lags::Integer, tau0::Float64)
    _anynan(x) && throw(ArgumentError("acf: the record has NaN gaps; fill them with fillgaps first"))
    N = length(z)
    N >= 3 || throw(ArgumentError("acf: m = $m leaves $N points; it needs 3"))
    K = lags == -1 ? N ÷ 2 : Int(lags)
    0 <= K <= N - 1 || throw(ArgumentError("acf: lags must lie between 0 and $(N - 1), got $lags"))
    zbar = mean(z)
    L = nextpow(2, N + K) # zero-padded to avoid circular wrap-around
    pad = zeros(L)
    @inbounds @simd for t in 1:N
        pad[t] = z[t] - zbar
    end
    c = irfft(abs2.(rfft(pad)), L)  # Lagged products before normalization by c[1].
    c[1] > 0 || throw(ArgumentError("acf: the series is constant"))
    alpha = length(x) ÷ m >= NEFF_RELIABLE ? _noise_id_lag1acf(_preprocess(x), Int(m), 0, 2; detrend=true)[1] : NaN
    return (lag=collect(0:K), r=c[1:K+1] ./ c[1], m=Int(m), tau=m * tau0, n=N,
            alpha=alpha, noise=identify_noise(x, [Int(m)])[1])
end
