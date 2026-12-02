# One-sided Welch PSD estimators (Sy, Sx, L(f)), integrated jitter, and spectrum-to-sigma conversion.

function _window(kind::Symbol, n::Int)
    kind === :rectangular && return ones(Float64, n)
    kind === :hann        && return [0.5 - 0.5 * cospi(2 * k / n) for k in 0:n-1]
    kind === :hamming     && return [0.54 - 0.46 * cospi(2 * k / n) for k in 0:n-1]
    throw(ArgumentError("spectral: unknown taper $kind; expected :hann, :hamming, or :rectangular"))
end

function _welch_psd(z::Vector{Float64}, fs::Float64; nperseg::Int, noverlap::Int, window::Symbol)
    freq, psd, _, _, _ = _welch(z, z, fs; nperseg=nperseg, noverlap=noverlap, window=window)
    return freq, psd
end

function _welch_taper!(out::Vector{ComplexF64}, plan, seg::Vector{Float64},
                       win::Vector{Float64}, wsum::Float64, z::Vector{Float64}, off::Int, nperseg::Int)
    mu = 0.0 # remove taper-weighted mean so DC bin is zero
    @inbounds @simd for i in 1:nperseg
        mu += win[i] * z[off + i]
    end
    mu /= wsum
    @inbounds @simd for i in 1:nperseg
        seg[i] = (z[off + i] - mu) * win[i]
    end
    return _rfft_exec!(out, plan, seg)
end

function _welch_core(a::Vector{Float64}, b::Vector{Float64}, fs::Float64;
                     nperseg::Int, noverlap::Int, window::Symbol)
    same, N = a === b, length(a)
    length(b) == N || throw(ArgumentError("spectral: the two signals differ in length ($N vs $(length(b)))"))
    nperseg >= 2 || throw(ArgumentError("spectral: nperseg must be ≥ 2 (got $nperseg)"))
    nperseg <= N || throw(ArgumentError("spectral: nperseg=$nperseg exceeds signal length $N"))
    0 <= noverlap < nperseg || throw(ArgumentError(
        "spectral: noverlap must be in [0, nperseg) (got $noverlap, nperseg=$nperseg)"))
    fs > 0 || throw(ArgumentError("spectral: fs must be > 0 (got $fs)"))

    win = _window(window, nperseg)
    U, wsum = sum(abs2, win), sum(win)
    step = nperseg - noverlap
    nseg = (N - noverlap) ÷ step
    nseg >= 1 || throw(ArgumentError("spectral: no full segment fits; reduce nperseg or noverlap"))

    nfreq = nperseg ÷ 2 + 1
    Saa = zeros(Float64, nfreq)
    Sbb = same ? Saa : zeros(Float64, nfreq)
    Sab = zeros(ComplexF64, same ? 0 : nfreq)
    seg = Vector{Float64}(undef, nperseg)
    plan = plan_rfft(seg; flags=FFTW.ESTIMATE | FFTW.UNALIGNED)
    A = Vector{ComplexF64}(undef, nfreq)
    B = same ? A : Vector{ComplexF64}(undef, nfreq)

    for s in 0:nseg-1
        _welch_taper!(A, plan, seg, win, wsum, a, s * step, nperseg)
        if same
            @inbounds @simd for k in 1:nfreq
                Saa[k] += abs2(A[k])
            end
        else
            _welch_taper!(B, plan, seg, win, wsum, b, s * step, nperseg)
            @inbounds @simd for k in 1:nfreq
                Saa[k] += abs2(A[k])
                Sbb[k] += abs2(B[k])
                Sab[k] += conj(A[k]) * B[k]
            end
        end
    end

    last_doubled = iseven(nperseg) ? nfreq - 1 : nfreq # one-sided fold: skip DC and even Nyquist
    @inbounds for k in 1:nfreq
        c = (2 <= k <= last_doubled ? 2.0 : 1.0) / (fs * U * nseg)
        Saa[k] *= c
        same && continue
        Sbb[k] *= c
        Sab[k] *= c
    end
    freq = [(k - 1) * fs / nperseg for k in 1:nfreq]
    return freq, Saa, Sbb, Sab, nseg, win, U
end

function _welch(a::Vector{Float64}, b::Vector{Float64}, fs::Float64;
                nperseg::Int, noverlap::Int, window::Symbol)
    freq, Saa, Sbb, Sab, nseg, _, _ = _welch_core(a, b, fs; nperseg=nperseg, noverlap=noverlap, window=window)
    return freq, Saa, Sbb, Sab, nseg
end

function _default_nperseg(N::Int)
    np = 16
    while 2np <= N ÷ 4
        np *= 2
    end
    return min(np, N)
end

function _welch_params(n::Int, nperseg, noverlap)
    np = nperseg === nothing ? _default_nperseg(n) : Int(nperseg)
    return np, noverlap === nothing ? np ÷ 2 : Int(noverlap)
end

"""
    psd_y(data; nperseg=nothing, noverlap=nothing, taper=:hann) -> SpectralResult

One-sided Welch PSD of fractional frequency `S_y(f)` in `1/Hz`
([Welch (1967)](@cite welch-1967-psd)); any `NaN` inside a segment makes the spectrum `NaN`.

- `nperseg=nothing`: segment length in samples (default power of two `<= N ÷ 4`).
- `noverlap=nothing`: overlap between segments in samples (default `nperseg ÷ 2`).
- `taper=:hann`: window taper (`:hann`, `:hamming`, or `:rectangular`).
"""
function psd_y(data::FrequencyData; nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    y = _f64(data.y)
    np, no = _welch_params(length(y), nperseg, noverlap)
    freq, psd = _welch_psd(y, 1 / data.tau0; nperseg=np, noverlap=no, window=taper)
    return SpectralResult(:Sy, freq, psd, :per_Hz, np, no, taper)
end

psd_y(data::PhaseData; kwargs...) = psd_y(FrequencyData(data); kwargs...)

_difference_response(freq::Vector{Float64}, tau0::Float64) =
    [f > 0 ? 4 * sinpi(f * tau0)^2 / tau0^2 : NaN for f in freq] # |1 - e^(-2πifτ₀)|² / τ₀²

function _sx_welch_params(data::AbstractTimingData, nperseg, noverlap)
    n = length(data) + (data isa FrequencyData)
    np = nperseg === nothing ? min(_default_nperseg(n), n - 1) : Int(nperseg)
    return np, noverlap === nothing ? np ÷ 2 : Int(noverlap)
end

"""
    psd_x(data; nperseg=nothing, noverlap=nothing, taper=:hann) -> SpectralResult

One-sided Welch PSD of time fluctuations `S_x(f) = S_y(f) * τ₀² / (4 sin²(πfτ₀))` in `s²/Hz` (`NaN` at `f = 0`).

- `nperseg=nothing`: segment length in samples.
- `noverlap=nothing`: segment overlap in samples (default `nperseg ÷ 2`).
- `taper=:hann`: window taper (`:hann`, `:hamming`, or `:rectangular`).
"""
function psd_x(data::AbstractTimingData; nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    np, no = _sx_welch_params(data, nperseg, noverlap)
    sy = psd_y(data; nperseg=np, noverlap=no, taper=taper)
    return SpectralResult(:Sx, sy.freq, sy.psd ./ _difference_response(sy.freq, data.tau0),
                          :s2_per_Hz, np, no, taper)
end

"""
    ssb_phase_noise(data; f_carrier, nperseg=nothing, noverlap=nothing, taper=:hann) -> SpectralResult

Single-sideband phase noise `ℒ(f) = 10 log10(S_φ(f) / 2)` in `dBc/Hz` at `f_carrier` in Hz (drops `f = 0`).

- `f_carrier`: carrier frequency in Hz (required, `> 0`).
- `nperseg=nothing`: segment length in samples.
- `noverlap=nothing`: segment overlap in samples (default `nperseg ÷ 2`).
- `taper=:hann`: window taper (`:hann`, `:hamming`, or `:rectangular`).
"""
function ssb_phase_noise(data::AbstractTimingData; f_carrier::Real,
                         nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    f_carrier > 0 || throw(ArgumentError("ssb_phase_noise: f_carrier must be > 0 Hz (got $f_carrier)"))
    sx = psd_x(data; nperseg=nperseg, noverlap=noverlap, taper=taper)
    freq = sx.freq[2:end]
    w0_sq = (2π * f_carrier)^2
    L = @views @. 10 * log10(0.5 * (w0_sq * sx.psd[2:end]))
    return SpectralResult(:L, freq, L, :dBc_per_Hz, sx.nperseg, sx.noverlap, taper)
end

"""
    integrated_jitter(s::SpectralResult; f_carrier, band=nothing) -> NamedTuple
    integrated_jitter(f, S; quantity=:L, f_carrier, band=nothing) -> NamedTuple

Integrate phase spectrum over `band = (f1, f2)` in Hz via piecewise log-log power laws
(cf. [Howe and Tasset (2003)](@cite howe-2003-clock-jitter) for delay-domain jitter);
returns `(phase, time, residual_fm)` rms in rad, s, and Hz.

- `f_carrier`: carrier frequency in Hz (required, `> 0`).
- `quantity=:L`: input density for `(f, S)` (`:L`, `:Sphi`, `:Sx`, or `:Sy`).
- `band=nothing`: `(f1, f2)` integration limits in Hz (default full spectrum).
"""
function integrated_jitter(s::SpectralResult; f_carrier::Real, band=nothing)
    tau0 = 1 / (s.nperseg * (s.freq[2] - s.freq[1]))
    return _jitter(s.freq, s.psd, s.spectral_type, f_carrier, band, tau0)
end

integrated_jitter(f::AbstractVector{<:Real}, S::AbstractVector{<:Real};
                  quantity::Symbol=:L, f_carrier::Real, band=nothing) =
    _jitter(Float64.(f), Float64.(S), quantity, f_carrier, band, NaN)

function _jitter(f::Vector{Float64}, S::Vector{Float64}, quantity::Symbol,
                 f_carrier::Real, band, tau0::Float64)
    length(f) == length(S) || throw(DimensionMismatch(
        "integrated_jitter: $(length(f)) frequencies but $(length(S)) values"))
    f_carrier > 0 || throw(ArgumentError("integrated_jitter: f_carrier must be > 0 Hz (got $f_carrier)"))
    w0_sq = (2π * f_carrier)^2
    Sphi = quantity === :L    ? 2 .* exp10.(S ./ 10) :
           quantity === :Sphi ? S :
           quantity === :Sx   ? w0_sq .* S :
           quantity === :Sy   ? w0_sq .* S ./ _powerlaw_to_sy(:Sx, f, ones(length(f)), nothing, tau0) :
           throw(ArgumentError("integrated_jitter: quantity must be :L, :Sphi, :Sx or :Sy, got :$quantity"))
    fk, Sk, lo, hi = _spectrum_points("integrated_jitter", f, Sphi, band)
    phi_sq = fm_sq = 0.0
    @inbounds for k in 1:length(fk)-1
        a, b = max(fk[k], lo), min(fk[k + 1], hi)
        a < b || continue
        slope = log(Sk[k + 1] / Sk[k]) / log(fk[k + 1] / fk[k])
        phi_sq += _powerlaw_segment(Sk[k] * fk[k], slope, a / fk[k], b / fk[k])
        fm_sq  += _powerlaw_segment(Sk[k] * fk[k]^3, slope + 2, a / fk[k], b / fk[k])
    end
    return (phase=sqrt(phi_sq), time=sqrt(phi_sq) / (2π * f_carrier), residual_fm=sqrt(fm_sq))
end

function _spectrum_points(name::String, f::Vector{Float64}, S::Vector{Float64}, band)
    keep = findall(k -> f[k] > 0 && isfinite(S[k]) && S[k] > 0, eachindex(f))
    fk, Sk = f[keep], S[keep]
    length(fk) >= 2 && issorted(fk; lt=<=) ||
        throw(ArgumentError("$name: need at least 2 increasing frequencies with a positive spectrum"))
    lo, hi = band === nothing ? (fk[1], fk[end]) : Float64.(band)
    fk[1] <= lo < hi <= fk[end] || throw(ArgumentError(
        "$name: band ($lo, $hi) Hz must lie inside the spectrum, $(fk[1]) to $(fk[end]) Hz"))
    return fk, Sk, lo, hi
end

_powerlaw_segment(c::Float64, slope::Float64, a::Float64, b::Float64) =
    abs(slope + 1) < 1e-9 ? c * log(b / a) : c * (b^(slope + 1) - a^(slope + 1)) / (slope + 1)

"""
    spectrum_sigma(f, S, tau; quantity=:L, f_carrier=nothing, deviation=:adev, band=nothing) -> NamedTuple

Integrate tabulated spectrum `(f, S)` through the stability transfer function at `tau` in s;
returns `(dev, below, above, band)` where `below`/`above` are fractional extrapolated variance (`Inf` if divergent).

- `quantity=:L`: input spectral density (`:L`, `:Sphi`, `:Sx`, or `:Sy`).
- `f_carrier=nothing`: carrier frequency in Hz (required for `:L` and `:Sphi`).
- `deviation=:adev`: stability measure (`:adev`, `:mdev`, `:hdev`, or `:mhdev`).
- `band=nothing`: `(f1, f2)` integration limits in Hz (default full spectrum).
"""
function spectrum_sigma(f::AbstractVector{<:Real}, S::AbstractVector{<:Real},
                        tau::AbstractVector{<:Real}; quantity::Symbol=:L, f_carrier=nothing,
                        deviation::Symbol=:adev, band=nothing)
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "spectrum_sigma: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    length(f) == length(S) || throw(DimensionMismatch(
        "spectrum_sigma: $(length(f)) frequencies but $(length(S)) values"))
    all(t -> isfinite(t) && t > 0, tau) || throw(ArgumentError("spectrum_sigma: every τ must be positive"))
    fv = Float64.(f)
    fk, Sk, lo, hi = _spectrum_points("spectrum_sigma", fv,
                                      _powerlaw_to_sy(quantity, fv, Float64.(S), f_carrier, NaN), band)
    c, p, q = _powerlaw_response(deviation)
    n = length(fk) - 1
    slopes = [log(Sk[k + 1] / Sk[k]) / log(fk[k + 1] / fk[k]) for k in 1:n]
    k1, kn = clamp(searchsortedlast(fk, lo), 1, n), clamp(searchsortedfirst(fk, hi) - 1, 1, n)
    S_lo, x_lo = _edge_powerlaw(fk, Sk, lo, k1, lo, min(10lo, hi))
    S_hi, x_hi = _edge_powerlaw(fk, Sk, hi, kn, max(hi / 10, lo), hi)
    dev, below, above = zeros(length(tau)), zeros(length(tau)), zeros(length(tau))
    for (i, t) in enumerate(tau)
        w = π * Float64(t)
        v = 0.0
        @inbounds for k in k1:kn
            v += Sk[k] * _lobe_integral(slopes[k], p, q, w * fk[k], w * max(fk[k], lo), w * min(fk[k + 1], hi))
        end
        dev[i] = sqrt(c * v / w)
        below[i] = S_lo * _lobe_integral(x_lo, p, q, w * lo, 0.0, w * lo) / v
        above[i] = S_hi * _lobe_integral(x_hi, p, q, w * hi, w * hi, Inf) / v
    end
    return (dev=dev, below=below, above=above, band=(lo, hi))
end

function _edge_powerlaw(fk::Vector{Float64}, Sk::Vector{Float64}, fe::Float64, k::Int, a::Float64, b::Float64)
    idx = findall(i -> a <= fk[i] <= b, eachindex(fk))
    length(idx) >= 2 || (idx = [k, k + 1])
    lf, lS = log.(fk[idx] ./ fe), log.(Sk[idx])
    fbar, Sbar = sum(lf) / length(idx), sum(lS) / length(idx)
    slope = sum((lf .- fbar) .* (lS .- Sbar)) / sum(abs2, lf .- fbar)
    return exp(Sbar - slope * fbar), slope
end

function _lobe_integral(x::Float64, p::Int, q::Int, u0::Float64, a::Float64, b::Float64)
    g(u) = (u / u0)^x * sin(u)^p / u^q
    total = 0.0
    if a == 0
        x + p - q > -1 || return Inf
        a = min(b, 1e-4) # small-angle sin(u) ≈ u
        total = (a / u0)^x * a^(p - q + 1) / (x + p - q + 1)
    end
    isfinite(b) || x - q < -1 || return Inf
    while a < min(b, π)
        h = min(2a, π, b)
        total += _gl(g, a, h)
        a = h
    end
    cap = _PL_LOBES * π
    k = floor(Int, min(a, cap) / π)
    while a < min(b, cap)
        k += 1
        h = min(k * π, b)
        if h > a
            total += _gl(g, a, h)
            a = h
        end
    end
    a < b || return total
    z1 = min(ceil(a / π) * π, b)
    z2 = isfinite(b) ? max(floor(b / π) * π, z1) : Inf
    sin_mean = p == 4 ? 3 / 8 : p == 6 ? 5 / 16 : 35 / 128
    total += _gl(g, a, z1) + sin_mean * _powerlaw_segment(u0^(1 - q), x - q, z1 / u0, z2 / u0)
    return isfinite(b) ? total + _gl(g, z2, b) : total
end
