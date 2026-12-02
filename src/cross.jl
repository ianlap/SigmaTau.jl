# Two-channel cross-spectrum (Welch) and cross Allan variance (Groslambert covariance).

"""
Two-channel Welch cross-PSD result from [`cross_psd_y`](@ref) or [`cross_psd_x`](@ref).
`psd` is `Re(S_ab)` (common noise); `floor = sqrt(S_aa * S_bb / K_ind)` is the uncorrelated residual
with effective averages from [Welch (1967), p. 71](@cite welch-1967-psd).
"""
struct CrossSpectralResult
    "Spectral quantity (`:Sy` in `1/Hz` or `:Sx` in `s²/Hz`)."
    spectral_type::Symbol
    "Fourier frequencies in Hz."
    freq::Vector{Float64}
    "Real part of the cross-PSD `Re(S_ab)`."
    psd::Vector{Float64}
    "Uncorrelated residual floor `sqrt(S_aa * S_bb / K_ind)`."
    floor::Vector{Float64}
    "Channel `a` auto-PSD."
    psd_a::Vector{Float64}
    "Channel `b` auto-PSD."
    psd_b::Vector{Float64}
    "Number of Welch segments."
    nseg::Int
    "Welch segment length in samples."
    nperseg::Int
    "Segment overlap in samples."
    noverlap::Int
    "Window taper (`:hann`, `:hamming`, or `:rectangular`)."
    taper::Symbol
end

Base.show(io::IO, r::CrossSpectralResult) =
    print(io, "CrossSpectralResult(:", r.spectral_type, ", ", length(r.freq), " bins, ",
          r.nseg, " averages, nperseg=", r.nperseg, ")")

function _cross_pair(a::AbstractTimingData, b::AbstractTimingData; gaps::Bool=false)
    (a isa PhaseData) == (b isa PhaseData) ||
        throw(ArgumentError("cross: pass two PhaseData or two FrequencyData records"))
    gaps || (any(isnan, _samples(a)) || any(isnan, _samples(b))) &&
        throw(ArgumentError("cross: the records have gaps (NaN); fill them first with fillgaps"))
    a.tau0 == b.tau0 || throw(ArgumentError("cross: the channels have different τ₀ ($(a.tau0) vs $(b.tau0))"))
    length(a) == length(b) || throw(ArgumentError(
        "cross: the channels differ in length ($(length(a)) vs $(length(b)))"))
end

function _cross_psd(kind::Symbol, za::Vector{Float64}, zb::Vector{Float64}, tau0::Float64,
                    nperseg, noverlap, taper::Symbol)
    np, no = _welch_params(length(za), nperseg, noverlap)
    freq, Saa, Sbb, Sab, nseg, win, U = _welch_core(za, zb, 1 / tau0; nperseg=np, noverlap=no, window=taper)
    k_ind = _independent_averages(win, U, np - no, nseg)
    floor = sqrt.(Saa .* Sbb ./ k_ind)
    psd = za === zb ? copy(Saa) : real.(Sab)
    return CrossSpectralResult(kind, freq, psd, floor, Saa, Sbb, nseg, np, no, taper)
end

"""
    cross_psd_y(a, b; nperseg=nothing, noverlap=nothing, taper=:hann) -> CrossSpectralResult

One-sided Welch cross-PSD `Re(S_ab(f))` of fractional frequency in `1/Hz`
([Welch (1967), p. 73](@cite welch-1967-psd); cf.
[Baudiquez et al. (2022)](@cite baudiquez-2022-cross-spectrum-multiple) for >2 channels).
Requires two gap-free `PhaseData` or `FrequencyData` records of matching length and `tau0`.

- `nperseg=nothing`: segment length in samples.
- `noverlap=nothing`: segment overlap in samples (default `nperseg ÷ 2`).
- `taper=:hann`: window taper (`:hann`, `:hamming`, or `:rectangular`).
"""
function cross_psd_y(a::AbstractTimingData, b::AbstractTimingData;
                     nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    _cross_pair(a, b)
    return _cross_psd(:Sy, _f64(_as_freq(a).y), _f64(_as_freq(b).y), a.tau0, nperseg, noverlap, taper)
end

"""
    cross_psd_x(a, b; nperseg=nothing, noverlap=nothing, taper=:hann) -> CrossSpectralResult

One-sided Welch cross-PSD `Re(S_x,ab(f))` of time fluctuations in `s²/Hz` (`NaN` at `f = 0`).

- `nperseg=nothing`: segment length in samples.
- `noverlap=nothing`: segment overlap in samples (default `nperseg ÷ 2`).
- `taper=:hann`: window taper (`:hann`, `:hamming`, or `:rectangular`).
"""
function cross_psd_x(a::AbstractTimingData, b::AbstractTimingData;
                     nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    np, no = _sx_welch_params(a, nperseg, noverlap)
    c = cross_psd_y(a, b; nperseg=np, noverlap=no, taper=taper)
    tau0 = Float64(a.tau0)
    tau0_sq = tau0^2
    n = length(c.freq)
    psd = Vector{Float64}(undef, n)
    floor = Vector{Float64}(undef, n)
    psd_a = Vector{Float64}(undef, n)
    psd_b = Vector{Float64}(undef, n)
    @inbounds for k in 1:n
        f = c.freq[k]
        r = f > 0 ? 4 * sinpi(f * tau0)^2 / tau0_sq : NaN # |1 - e^(-2πifτ₀)|² / τ₀²
        psd[k] = c.psd[k] / r
        floor[k] = c.floor[k] / r
        psd_a[k] = c.psd_a[k] / r
        psd_b[k] = c.psd_b[k] / r
    end
    return CrossSpectralResult(:Sx, c.freq, psd, floor, psd_a, psd_b, c.nseg, np, no, taper)
end

function _independent_averages(w::Vector{Float64}, U::Float64, step::Int, nseg::Int) # Welch (1967) effective averages
    L = length(w)
    s = 0.0
    @inbounds for k in 1:nseg-1
        k * step >= L && break
        dot_k = 0.0
        @simd for i in 1:(L - k * step)
            dot_k += w[i] * w[i + k * step]
        end
        rho = dot_k / U
        s += (1 - k / nseg) * rho^2
    end
    return nseg / (1 + 2s)
end

function _independent_averages(taper::Symbol, L::Int, step::Int, nseg::Int)
    w = _window(taper, L)
    return _independent_averages(w, sum(abs2, w), step, nseg)
end

"""
Cross Allan variance result from [`cross_adev`](@ref): signed `covar`, `dev` (`sqrt(covar)` or `NaN`),
and 1σ `uncertainty`.
"""
struct CrossStabilityResult
    "Averaging times `τ` in seconds."
    tau::Vector{Float64}
    "Signed cross Allan variance `σ_ab²`."
    covar::Vector{Float64}
    "Cross Allan deviation `sqrt(covar)` where `covar > 0`, else `NaN`."
    dev::Vector{Float64}
    "1σ uncertainty `sqrt((va * vb + covar²) / ν)`."
    uncertainty::Vector{Float64}
    "Channel `a` Allan deviation."
    dev_a::Vector{Float64}
    "Channel `b` Allan deviation."
    dev_b::Vector{Float64}
    "Overlapping second-difference count at each `τ`."
    neff::Vector{Int}
    "Sample interval `τ₀` in seconds."
    tau0::Float64
    "Phase sample count per channel."
    n::Int
end

Base.show(io::IO, r::CrossStabilityResult) =
    print(io, "CrossStabilityResult(", length(r.tau), " τ, ", r.n, " samples per channel)")

"""
    cross_adev(a, b, m=Octave) -> CrossStabilityResult

Cross Allan variance (Groslambert covariance) `σ_ab²(τ) = mean(Δ²a * Δ²b) / (2τ²)`.
`a`, `b` must be gap-free records of matching kind, length, and `tau0`; `dev` is `NaN` where `covar <= 0`.
"""
function cross_adev(a::AbstractTimingData, b::AbstractTimingData, m_values::Vector{Int})
    _cross_pair(a, b)
    xa, xb = _f64(_as_phase(a).x), _f64(_as_phase(b).x)
    N, tau0 = length(xa), Float64(a.tau0)
    all(m -> 1 <= m && 2m < N, m_values) ||
        throw(ArgumentError("cross_adev: every m must satisfy 1 ≤ m < N/2 (N = $N)"))
    K = length(m_values)
    covar, va, vb, neff = zeros(K), zeros(K), zeros(K), zeros(Int, K)
    for (j, m) in enumerate(m_values)
        saa, sbb, sab, n = _second_diff_sums(xa, xb, m)
        c = 2 * (m * tau0)^2
        covar[j] = sab / (c * n)
        va[j] = saa / (c * n)
        vb[j] = sbb / (c * n)
        neff[j] = n
    end
    taus = m_values .* tau0
    T = (N - 1) * tau0
    dev_a, dev_b = sqrt.(va), sqrt.(vb)
    edf_a = calculate_edf(:adev, dev_a, identify_noise(xa, m_values, dmin=0, dmax=2), m_values, taus, N, T)
    edf_b = calculate_edf(:adev, dev_b, identify_noise(xb, m_values, dmin=0, dmax=2), m_values, taus, N, T)
    nu = sqrt.(edf_a .* edf_b)
    unc = sqrt.((va .* vb .+ covar .^ 2) ./ nu)
    dev = [v > 0 ? sqrt(v) : NaN for v in covar]
    return CrossStabilityResult(taus, covar, dev, unc, dev_a, dev_b, neff, tau0, N)
end

function _second_diff_sums(xa::Vector{Float64}, xb::Vector{Float64}, m::Int)
    n = length(xa) - 2m
    saa = sbb = sab = 0.0
    n_valid = 0
    @inbounds for i in 1:n
        da = xa[i + 2m] - 2xa[i + m] + xa[i]
        db = xb[i + 2m] - 2xb[i + m] + xb[i]
        p = da * db
        isnan(p) && continue
        saa += da * da
        sbb += db * db
        sab += p
        n_valid += 1
    end
    return saa, sbb, sab, n_valid
end

cross_adev(a::AbstractTimingData, b::AbstractTimingData, taus::TauMode) =
    cross_adev(a, b, tau_values(taus, length(_as_phase(a).x), :adev))
cross_adev(a::AbstractTimingData, b::AbstractTimingData) =
    cross_adev(a, b, _default_m_values(length(_as_phase(a).x), :adev))
