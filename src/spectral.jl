# Welch auto- and cross-spectra, phase noise and jitter.

"""
    _window(kind::Symbol, n::Int) → Vector{Float64}

Taper of `n` points: `:hann`, `:hamming` or `:rectangular`. The cosine
tapers are in the periodic form, with `n` and not `n − 1` in the cosine's
denominator, as `scipy.signal.get_window` returns them by default.
"""
function _window(kind::Symbol, n::Int)
    if kind === :rectangular
        return ones(Float64, n)
    elseif kind === :hann
        return [0.5 - 0.5 * cospi(2 * k / n) for k in 0:n-1]
    elseif kind === :hamming
        return [0.54 - 0.46 * cospi(2 * k / n) for k in 0:n-1]
    else
        throw(ArgumentError("spectral: unknown taper $kind; " *
                            "expected :hann, :hamming, or :rectangular"))
    end
end

"""
    _welch_psd(z, fs; nperseg, noverlap, window) → (freq, psd)

One-sided Welch estimate of the power spectral density of the real series
`z` sampled at `fs` Hz, as stated in `psd_y`.

`z` is cut into segments of `nperseg` samples, `nperseg − noverlap` apart.
Each has its mean removed and is multiplied by the taper; its squared
transform is scaled by `1/(fs·Σwᵢ²)` and doubled at every bin but zero
frequency and, for even `nperseg`, the Nyquist frequency. The segments are
averaged.

The mean removed is the one weighted by the taper, `Σwᵢzᵢ/Σwᵢ`, which
leaves the tapered segment no component at zero frequency. With the Hann
and Hamming tapers the plain mean, scipy's `detrend="constant"`, gives
another value there and in the first bin, and the same value in every other
bin. The plain mean of a differenced series is the difference of its end
points over the segment length, and the taper carries it into the first
bin: white PM then reads `4/3 + nperseg/(12π²)` times its density there
under the Hann taper, against 13/12 times with the weighted mean.

Returns `freq = [0, fs/nperseg, …, fs/2]`, `nperseg ÷ 2 + 1` values, and the
density at each. Throws an `ArgumentError` for `nperseg < 2`,
`nperseg > length(z)` or `noverlap` outside `0:nperseg−1`.
"""
function _welch_psd(z::Vector{Float64}, fs::Float64;
                    nperseg::Int, noverlap::Int, window::Symbol)
    freq, psd, _, _, _ = _welch(z, z, fs; nperseg=nperseg, noverlap=noverlap, window=window)
    return freq, psd
end

"""
    _welch(a, b, fs; nperseg, noverlap, window) → (freq, Saa, Sbb, Sab, nseg)

Welch spectra and cross-spectrum of two real series of equal length, with
the segments, taper and scaling of `_welch_psd`: `Sab[k]` averages
`conj(A_k)·B_k` over the `nseg` segments. With `b === a` one transform per
segment is taken, `Sbb` is `Saa` and `Sab` is empty.
"""
function _welch(a::Vector{Float64}, b::Vector{Float64}, fs::Float64;
                nperseg::Int, noverlap::Int, window::Symbol)
    same = a === b
    N = length(a)
    length(b) == N ||
        throw(ArgumentError("spectral: the two signals differ in length ($N vs $(length(b)))"))
    nperseg >= 2 ||
        throw(ArgumentError("spectral: nperseg must be ≥ 2 (got $nperseg)"))
    nperseg <= N ||
        throw(ArgumentError("spectral: nperseg=$nperseg exceeds signal length $N"))
    0 <= noverlap < nperseg ||
        throw(ArgumentError("spectral: noverlap must be in [0, nperseg) " *
                            "(got $noverlap, nperseg=$nperseg)"))
    fs > 0 || throw(ArgumentError("spectral: fs must be > 0 (got $fs)"))

    win   = _window(window, nperseg)
    U     = sum(abs2, win)                  # window power
    step  = nperseg - noverlap
    nseg  = (N - noverlap) ÷ step           # number of full segments
    nseg >= 1 ||
        throw(ArgumentError("spectral: no full segment fits; " *
                            "reduce nperseg or noverlap"))

    nfreq = nperseg ÷ 2 + 1
    Saa   = zeros(Float64, nfreq)
    Sbb   = same ? Saa : zeros(Float64, nfreq)
    Sab   = zeros(ComplexF64, same ? 0 : nfreq)
    seg   = Vector{Float64}(undef, nperseg)

    wsum = sum(win)
    # Subtract the taper-weighted mean so the tapered segment has zero DC.
    function taper!(z, off)
        μ = 0.0
        @inbounds for i in 1:nperseg
            μ += win[i] * z[off + i]
        end
        μ /= wsum
        @inbounds for i in 1:nperseg
            seg[i] = (z[off + i] - μ) * win[i]
        end
        return rfft(seg)
    end

    for s in 0:nseg-1
        A = taper!(a, s * step)
        if same
            @inbounds for k in 1:nfreq
                Saa[k] += abs2(A[k])
            end
        else
            B = taper!(b, s * step)
            @inbounds for k in 1:nfreq
                Saa[k] += abs2(A[k])
                Sbb[k] += abs2(B[k])
                Sab[k] += conj(A[k]) * B[k]
            end
        end
    end

    # Average, scale to a density, and fold to one-sided: double all but DC
    # and (for even nperseg) Nyquist.
    last_doubled = iseven(nperseg) ? nfreq - 1 : nfreq
    @inbounds for k in 1:nfreq
        c = (2 <= k <= last_doubled ? 2.0 : 1.0) / (fs * U * nseg)
        Saa[k] *= c
        same && continue
        Sbb[k] *= c
        Sab[k] *= c
    end

    freq = [(k - 1) * fs / nperseg for k in 1:nfreq]
    return freq, Saa, Sbb, Sab, nseg
end

"""
    _default_nperseg(N::Int) → Int

Default Welch segment length: the largest power of two up to `N ÷ 4`, at
least 16 and at most `N`. From 64 samples on, seven or more half-overlapped
segments are then averaged.
"""
function _default_nperseg(N::Int)
    np = 16
    while 2np <= N ÷ 4
        np *= 2
    end
    return min(np, N)
end

# Public estimators: each wraps the Welch core in a `SpectralResult`. The
# quantities are defined in IEEE Std 1139-2022, Annex A.2.

# Segment length and overlap, with the defaults filled in: `_default_nperseg`
# and half the segment.
function _welch_params(n::Int, nperseg, noverlap)
    np = nperseg === nothing ? _default_nperseg(n) : Int(nperseg)
    no = noverlap === nothing ? np ÷ 2 : Int(noverlap)
    return np, no
end

"""
    psd_y(data; nperseg=nothing, noverlap=nothing, taper=:hann) → SpectralResult

Estimate the one-sided fractional-frequency PSD in 1/Hz by Welch's
method ([Welch (1967)](@cite welch-1967-psd)). Phase input is differenced to
frequency. Missing samples give a spectrum of `NaN` values.

`nperseg` and `noverlap` are counts in samples. The default segment length
is the largest power of two up to a quarter of the record, with a minimum
of 16 capped at the record length. Overlap defaults to half a segment.
Choose `:hann`, `:hamming` or `:rectangular` for `taper`.

See [Welch normalization](@ref) for the scaling, low-bin bias and drift.

# Examples

A sinusoid of unit amplitude has the variance 1/2:

```jldoctest
julia> using SigmaTau

julia> y = FrequencyData([sinpi(k / 4) for k in 0:1023], 1.0);

julia> s = psd_y(y);

julia> (s.nperseg, s.noverlap, length(s.freq))
(256, 128, 129)

julia> sum(s.psd) * (s.freq[2] - s.freq[1]) ≈ 0.5
true

julia> s.freq[argmax(s.psd)]
0.125
```
"""
function psd_y(data::FrequencyData; nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    y  = _f64(data.y)
    np, no = _welch_params(length(y), nperseg, noverlap)
    freq, psd = _welch_psd(y, 1 / data.tau0; nperseg=np, noverlap=no, window=taper)
    return SpectralResult(:Sy, freq, psd, :per_Hz, np, no, taper)
end

psd_y(data::PhaseData; kwargs...) = psd_y(FrequencyData(data); kwargs...)

# Response of the first difference y[k] = (x[k+1] − x[k])/τ₀ at each frequency,
# |1 − e^{−2πifτ₀}|²/τ₀² = 4 sin²(πfτ₀)/τ₀², which is (2πf)² at low f. S_x is
# S_y over it, and has no value at f = 0.
_difference_response(freq::Vector{Float64}, tau0::Float64) =
    [f > 0 ? 4 * sinpi(f * tau0)^2 / tau0^2 : NaN for f in freq]

# Welch parameters of a phase spectrum: the default segment length comes from
# the number of phase samples, and fits the one-fewer frequency samples.
function _sx_welch_params(data::AbstractTimingData, nperseg, noverlap)
    n = length(data) + (data isa FrequencyData)
    np = nperseg === nothing ? min(_default_nperseg(n), n - 1) : Int(nperseg)
    return np, noverlap === nothing ? np ÷ 2 : Int(noverlap)
end

"""
    psd_x(data; nperseg=nothing, noverlap=nothing, taper=:hann) → SpectralResult

One-sided power spectral density of the time fluctuations, ``S_x(f)`` in
s²/Hz ([IEEE Std 1139-2022, Eq. (A.14)](@cite ieee1139-2022-definitions)):
the estimate of ``S_y(f)`` by [`psd_y`](@ref), divided by the response of
the first difference that takes phase to frequency.

```math
\\hat S_x(f_k) = \\frac{τ_0^2}{4 \\sin^2(π f_k τ_0)}\\, \\hat S_y(f_k),
\\qquad k = 1, \\ldots, \\lfloor L/2 \\rfloor .
```

The two densities are related by ``S_y(f) = (2πf)^2 S_x(f)``
([IEEE Std 1139-2022, Eq. (A.16)](@cite ieee1139-2022-definitions)), and
the response of the first difference over ``τ_0`` is ``(2πf)^2`` well below
the Nyquist frequency. The value at ``f = 0`` is `NaN`.

The spectrum is not estimated on the phase itself, because the phase
spectrum of FM noise is steep, ``f^{-2}`` for white FM to ``f^{-4}`` for
random-walk FM, and what a taper leaks from the lowest frequencies then
exceeds the spectrum. In simulation a Welch estimate on the phase, with the
Hann taper, reads 3.5 times high at the second bin on flicker FM and more
than 100 times on random-walk FM, and a frequency offset swamps every low
bin. The spectrum of the frequency is less steep by ``f^2``, and a
frequency offset is only its mean. At each bin the estimate is high or low
by the factor that [`psd_y`](@ref) is, and the note there on the lowest
bins, the tapers and drift applies.

# Arguments

- `data`: a `PhaseData` or `FrequencyData` record. A missing sample makes
  the whole spectrum `NaN`, as in `psd_y`.

# Keywords

Those of [`psd_y`](@ref), with one difference. A segment of `nperseg`
frequency samples spans `nperseg + 1` phase samples, and the default is the
largest power of two up to a quarter of the number of phase samples, at
least 16. `psd_y` counts the frequency samples, one fewer, so for a phase
record of ``2^j ≥ 128`` samples its default segment is half as long.
"""
function psd_x(data::AbstractTimingData; nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    np, no = _sx_welch_params(data, nperseg, noverlap)
    sy = psd_y(data; nperseg=np, noverlap=no, taper=taper)
    return SpectralResult(:Sx, sy.freq, sy.psd ./ _difference_response(sy.freq, data.tau0),
                          :s2_per_Hz, np, no, taper)
end

"""
    ssb_phase_noise(data; f_carrier, nperseg=nothing, noverlap=nothing,
                    taper=:hann) → SpectralResult

Phase noise ``ℒ(f)`` in dBc/Hz of a signal at the carrier frequency
`f_carrier`, in Hz, from its phase or frequency record.

The time spectrum of [`psd_x`](@ref) gives the phase spectrum in rad²/Hz,
``S_φ(f) = (2πν_0)^2 S_x(f)`` with ``ν_0`` the carrier frequency, and the
phase noise is half of it, ``ℒ(f) = S_φ(f)/2``, reported as
``10 \\log_{10} ℒ(f)``
([IEEE Std 1139-2022, Eqs. (A.13) and (A.15)](@cite ieee1139-2022-definitions)).
So defined, ``ℒ(f)`` is the single-sideband noise power relative to the
carrier only for small phase modulation (clause 4 of the standard).

The result runs over the offset frequencies from ``1/(Lτ_0)`` to the
Nyquist frequency ``1/(2τ_0)``; the bin at ``f = 0`` is dropped. The other
keywords are those of [`psd_x`](@ref), and the note of [`psd_y`](@ref) on
the lowest bins, the tapers and drift applies: the first point of the
result is its first bin.
"""
function ssb_phase_noise(data::AbstractTimingData; f_carrier::Real, nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    f_carrier > 0 ||
        throw(ArgumentError("ssb_phase_noise: f_carrier must be > 0 Hz (got $f_carrier)"))
    sx = psd_x(data; nperseg=nperseg, noverlap=noverlap, taper=taper)
    # Drop the bin at f = 0; S_x → S_φ → ℒ(f) in dBc/Hz.
    freq = sx.freq[2:end]
    sphi = (2π * f_carrier)^2 .* sx.psd[2:end]
    script_l = 10 .* log10.(0.5 .* sphi)
    return SpectralResult(:L, freq, script_l, :dBc_per_Hz, sx.nperseg, sx.noverlap, taper)
end

"""
    integrated_jitter(s::SpectralResult; f_carrier, band=nothing) → NamedTuple
    integrated_jitter(f, S; quantity=:L, f_carrier, band=nothing) → NamedTuple

Phase jitter, time jitter and residual FM of a signal at the carrier
frequency `f_carrier`, in Hz: its phase spectrum ``S_φ(f)`` integrated over
the band ``f_1`` to ``f_2`` of offset frequencies. The result has the fields

- `phase`: ``Δφ = \\left(\\int_{f_1}^{f_2} S_φ(f)\\,df\\right)^{1/2}``, in
  radians rms
  ([IEEE Std 1139-2022, Eq. (A.17)](@cite ieee1139-2022-definitions)).
- `time`: ``Δφ/(2πν_0)``, in seconds rms, the same integral of ``S_x(f)``.
- `residual_fm`: ``Δf = \\left(\\int_{f_1}^{f_2} f^2 S_φ(f)\\,df\\right)^{1/2}``,
  in hertz rms.

Between neighboring points the spectrum is taken as a power law,
``S_φ(f) = K f^x``, a straight line on a log-log plot, and each segment is
integrated in closed form
([SP1065 §5.2.19, Eqs. (38) to (43)](@cite riley-2008-sp1065)).

# Arguments

- `s`: a result of [`ssb_phase_noise`](@ref), [`psd_x`](@ref) or
  [`psd_y`](@ref).
- `f`, `S`: spectrum points, such as the ``ℒ(f)`` table of a phase-noise
  analyzer or a data sheet. `f` is in Hz and increases.

# Keywords

- `f_carrier`: the carrier frequency ``ν_0``, in Hz.
- `band=nothing`: the limits `(f₁, f₂)`, in Hz, inside the range of the
  spectrum. The whole spectrum is integrated by default.
- `quantity=:L`: what `S` holds: `:L`, ``ℒ(f)`` in dBc/Hz, with
  ``S_φ = 2ℒ``; `:Sphi`, ``S_φ(f)`` in rad²/Hz; `:Sx`, ``S_x(f)`` in s²/Hz;
  or `:Sy`, ``S_y(f)`` in 1/Hz, converted with ``(2πf)^2``. A
  [`psd_y`](@ref) result is converted with the response of the first
  difference instead (see [`psd_x`](@ref)).

Points at ``f = 0`` and points without a positive spectrum are left out.

This is jitter as the integral of the phase noise over a band.
[Howe and Tasset (2003)](@cite howe-2003-clock-jitter) treat jitter as a
function of the delay ``τ``, the rms of ``x(t+τ) - x(t)``, which
[`tierms`](@ref) estimates from a phase record.

# Examples

A phase noise that falls by 10 dB per decade, ``x = -1``, on a 10 MHz
carrier; the results are in rad, ps and Hz:

```jldoctest
julia> using SigmaTau

julia> j = integrated_jitter([1e3, 1e4, 1e5], [-100.0, -110.0, -120.0];
                             f_carrier=10e6);

julia> r4(v) = round(v; sigdigits=4);

julia> r4(j.phase), r4(j.time * 1e12), r4(j.residual_fm)
(0.0009597, 15.27, 31.62)
```
"""
function integrated_jitter(s::SpectralResult; f_carrier::Real, band=nothing)
    τ₀ = 1 / (s.nperseg * (s.freq[2] - s.freq[1]))
    return _jitter(s.freq, s.psd, s.spectral_type, f_carrier, band, τ₀)
end

integrated_jitter(f::AbstractVector{<:Real}, S::AbstractVector{<:Real};
                  quantity::Symbol=:L, f_carrier::Real, band=nothing) =
    _jitter(Float64.(f), Float64.(S), quantity, f_carrier, band, NaN)

function _jitter(f::Vector{Float64}, S::Vector{Float64}, quantity::Symbol,
                 f_carrier::Real, band, τ₀::Float64)
    length(f) == length(S) || throw(DimensionMismatch(
        "integrated_jitter: $(length(f)) frequencies but $(length(S)) values"))
    f_carrier > 0 || throw(ArgumentError("integrated_jitter: f_carrier must be > 0 Hz (got $f_carrier)"))
    ω₀² = (2π * f_carrier)^2
    Sφ = quantity === :L    ? 2 .* exp10.(S ./ 10) :
         quantity === :Sphi ? S :
         quantity === :Sx   ? ω₀² .* S :
         quantity === :Sy   ? ω₀² .* S ./ _powerlaw_to_sy(:Sx, f, ones(length(f)), nothing, τ₀) :
         throw(ArgumentError("integrated_jitter: quantity must be :L, :Sphi, :Sx or :Sy, got :$quantity"))
    fk, Sk, lo, hi = _spectrum_points("integrated_jitter", f, Sφ, band)
    φ² = 0.0; ν² = 0.0
    for k in 1:length(fk)-1
        a, b = max(fk[k], lo), min(fk[k+1], hi)
        a < b || continue
        x = log(Sk[k+1] / Sk[k]) / log(fk[k+1] / fk[k])
        φ² += _powerlaw_segment(Sk[k] * fk[k], x, a / fk[k], b / fk[k])
        ν² += _powerlaw_segment(Sk[k] * fk[k]^3, x + 2, a / fk[k], b / fk[k])
    end
    return (phase = √φ², time = √φ² / (2π * f_carrier), residual_fm = √ν²)
end

# The points of a spectrum that can be integrated, those at f > 0 with a
# positive value, and the band (f₁, f₂) inside them: all of them by default.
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

# ∫ S₁ (f/f₁)^x df from a·f₁ to b·f₁, with c = S₁·f₁ (SP1065 §5.2.19,
# Eqs. (41) and (43)).
_powerlaw_segment(c::Float64, x::Float64, a::Float64, b::Float64) =
    abs(x + 1) < 1e-9 ? c * log(b / a) : c * (b^(x + 1) - a^(x + 1)) / (x + 1)

"""
    spectrum_sigma(f, S, tau; quantity=:L, f_carrier=nothing, deviation=:adev,
                   band=nothing) → NamedTuple

Compute deviations at `tau` in seconds by integrating a tabulated spectrum.
Use increasing frequencies `f` in Hz. Zero-frequency and nonpositive
spectrum points are skipped. `band`, in Hz, defaults to the table's range.

Use `quantity=:L` for dBc/Hz, `:Sphi` for rad²/Hz, `:Sx` for s²/Hz
or `:Sy` for 1/Hz. Supply `f_carrier` in Hz for `:L` or `:Sphi`.
Select `:adev`, `:mdev`, `:hdev` or `:mhdev` with `deviation`.

The result gives `dev` in the selected `band`. `below` and `above`
estimate additional variance as a fraction of `dev^2` by extending the
slope at each edge. `Inf` means that continuation diverges. See
[A measured spectrum](@ref) for the estimator responses and bandwidth limits.

# Examples

White FM with ``σ_y(1\\,\\mathrm{s}) = 10^{-11}`` on a 10 MHz carrier has
``ℒ(1\\,\\mathrm{Hz}) = -80`` dBc/Hz, falling by 20 dB per decade
([SP1065 §7.2](@cite riley-2008-sp1065)). From a table that starts at
0.01 Hz, the deviation at 100 s is not to be had: the noise below the table
would add 5.9 times the variance found inside it.

```jldoctest
julia> using SigmaTau

julia> r = spectrum_sigma([0.01, 1e5], [-40.0, -180.0], [0.01, 1.0, 100.0];
                          f_carrier=10e6);

julia> print(round.(r.dev; sigdigits=4))
[9.999e-11, 1.0e-11, 3.799e-13]

julia> print(round.(r.below; sigdigits=2))
[1.3e-11, 1.3e-5, 5.9]
```
"""
function spectrum_sigma(f::AbstractVector{<:Real}, S::AbstractVector{<:Real},
                        tau::AbstractVector{<:Real}; quantity::Symbol=:L, f_carrier=nothing,
                        deviation::Symbol=:adev, band=nothing)
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "spectrum_sigma: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    length(f) == length(S) || throw(DimensionMismatch(
        "spectrum_sigma: $(length(f)) frequencies but $(length(S)) values"))
    all(τ -> isfinite(τ) && τ > 0, tau) ||
        throw(ArgumentError("spectrum_sigma: every τ must be positive"))
    fv = Float64.(f)
    fk, Sk, lo, hi = _spectrum_points("spectrum_sigma", fv,
                                      _powerlaw_to_sy(quantity, fv, Float64.(S), f_carrier, NaN), band)
    c, p, q = _powerlaw_response(deviation)
    n = length(fk) - 1
    x = [log(Sk[k+1] / Sk[k]) / log(fk[k+1] / fk[k]) for k in 1:n]
    # The segments that hold the two edges of the band.
    k₁, kₙ = clamp(searchsortedlast(fk, lo), 1, n), clamp(searchsortedfirst(fk, hi) - 1, 1, n)
    S₁, x₁ = _edge_powerlaw(fk, Sk, lo, k₁, lo, min(10lo, hi))
    Sₕ, xₕ = _edge_powerlaw(fk, Sk, hi, kₙ, max(hi / 10, lo), hi)
    dev, below, above = zeros(length(tau)), zeros(length(tau)), zeros(length(tau))
    for (i, τ) in enumerate(tau)
        w = π * Float64(τ)
        v = 0.0
        for k in k₁:kₙ
            v += Sk[k] * _lobe_integral(x[k], p, q, w * fk[k], w * max(fk[k], lo), w * min(fk[k+1], hi))
        end
        dev[i] = sqrt(c * v / w)
        below[i] = S₁ * _lobe_integral(x₁, p, q, w * lo, 0.0, w * lo) / v
        above[i] = Sₕ * _lobe_integral(xₕ, p, q, w * hi, w * hi, Inf) / v
    end
    return (dev = dev, below = below, above = above, band = (lo, hi))
end

# Level and slope of the spectrum at the band edge `fe`: the least-squares
# line on the log-log plot through the points from `a` to `b` hertz, the
# decade of the band at that edge, or through the two ends of segment `k`
# when that decade holds fewer than two. One noisy point of a measured spectrum then does not set
# the slope.
function _edge_powerlaw(fk::Vector{Float64}, Sk::Vector{Float64}, fe::Float64, k::Int,
                        a::Float64, b::Float64)
    idx = findall(i -> a <= fk[i] <= b, eachindex(fk))
    length(idx) >= 2 || (idx = [k, k + 1])
    lf, lS = log.(fk[idx] ./ fe), log.(Sk[idx])
    f̄, S̄ = sum(lf) / length(idx), sum(lS) / length(idx)
    x = sum((lf .- f̄) .* (lS .- S̄)) / sum(abs2, lf .- f̄)
    return exp(S̄ - x * f̄), x
end

# ∫ (u/u₀)^x sin^p(u)/u^q du from a to b, 0 ≤ a < b ≤ ∞: the response
# c·sin^p(u)/u^q of an estimator, u = πfτ, over a stretch of the spectrum
# that follows the power law f^x. `Inf` where it does not converge.
# Below the first zero of the sine the steps double; from there each lobe is
# integrated on its own. Past `_PL_LOBES` lobes the whole lobes take the
# mean of sin^p, which moves them by about 1/_PL_LOBES².
function _lobe_integral(x::Float64, p::Int, q::Int, u₀::Float64, a::Float64, b::Float64)
    g(u) = (u / u₀)^x * sin(u)^p / u^q
    total = 0.0
    if a == 0
        x + p - q > -1 || return Inf
        a = min(b, 1e-4)                        # sin u = u below it
        total = (a / u₀)^x * a^(p - q + 1) / (x + p - q + 1)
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
        h > a && (total += _gl(g, a, h); a = h)
    end
    a < b || return total
    z₁ = min(ceil(a / π) * π, b)                # the whole lobes run from z₁ to z₂
    z₂ = isfinite(b) ? max(floor(b / π) * π, z₁) : Inf
    mean = p == 4 ? 3 / 8 : p == 6 ? 5 / 16 : 35 / 128
    total += _gl(g, a, z₁) + mean * _powerlaw_segment(u₀^(1 - q), x - q, z₁ / u₀, z₂ / u₀)
    return isfinite(b) ? total + _gl(g, z₂, b) : total
end
