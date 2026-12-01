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
    freq, Saa, Sbb, Sab, nseg = _welch(za, zb, 1 / tau0; nperseg=np, noverlap=no, window=taper)
    floor = sqrt.(Saa .* Sbb ./ _independent_averages(taper, np, np - no, nseg))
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
    resp = _difference_response(c.freq, a.tau0)
    return CrossSpectralResult(:Sx, c.freq, c.psd ./ resp, c.floor ./ resp, c.psd_a ./ resp, c.psd_b ./ resp,
                               c.nseg, np, no, taper)
end

function _independent_averages(taper::Symbol, L::Int, step::Int, nseg::Int) # Welch (1967) effective averages
    w = _window(taper, L)
    U = sum(abs2, w)
    s = 0.0
    for k in 1:nseg-1
        k * step >= L && break
        rho = sum(w[i] * w[i + k * step] for i in 1:L-k*step) / U
        s += (1 - k / nseg) * rho^2
    end
    return nseg / (1 + 2s)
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
        n = N - 2m
        prod_ab, saa, sbb = _second_diff_products(xa, xb, m)
        c = 2 * (m * tau0)^2
        covar[j] = sum(prod_ab) / (c * n)
        va[j] = saa / (c * n)
        vb[j] = sbb / (c * n)
        neff[j] = n
    end
    nu = sqrt.(adev(PhaseData(xa, tau0), m_values).edf .* adev(PhaseData(xb, tau0), m_values).edf)
    unc = sqrt.((va .* vb .+ covar .^ 2) ./ nu)
    dev = [v > 0 ? sqrt(v) : NaN for v in covar]
    return CrossStabilityResult(m_values .* tau0, covar, dev, unc, sqrt.(va), sqrt.(vb), neff, tau0, N)
end

function _second_diff_products(xa::Vector{Float64}, xb::Vector{Float64}, m::Int)
    n = length(xa) - 2m
    prod_ab = Vector{Float64}(undef, n)
    saa = sbb = 0.0
    @inbounds for i in 1:n
        da = xa[i + 2m] - 2xa[i + m] + xa[i]
        db = xb[i + 2m] - 2xb[i + m] + xb[i]
        prod_ab[i] = da * db
        saa += da * da
        sbb += db * db
    end
    return prod_ab, saa, sbb
end

cross_adev(a::AbstractTimingData, b::AbstractTimingData, taus::TauMode) =
    cross_adev(a, b, tau_values(taus, length(_as_phase(a).x), :adev))
cross_adev(a::AbstractTimingData, b::AbstractTimingData) =
    cross_adev(a, b, _default_m_values(length(_as_phase(a).x), :adev))
