# Two-channel cross-spectrum (Welch) and cross Allan variance (Groslambert covariance).

"""
Two-channel Welch cross-PSD result from `cross_psd_y` or `cross_psd_x`.
`psd` is `Re(S_ab)` (common noise); `floor = sqrt(S_aa * S_bb / K_ind)` is the uncorrelated residual.
"""
struct CrossSpectralResult
    spectral_type::Symbol  # :Sy [1/Hz] or :Sx [s^2/Hz]
    freq::Vector{Float64}  # Fourier frequencies [Hz]
    psd::Vector{Float64}   # real part of cross-PSD
    floor::Vector{Float64} # uncorrelated residual floor sqrt(Saa*Sbb/K)
    psd_a::Vector{Float64} # channel a auto-PSD
    psd_b::Vector{Float64} # channel b auto-PSD
    nseg::Int              # number of Welch segments
    nperseg::Int           # segment length [samples]
    noverlap::Int          # segment overlap [samples]
    taper::Symbol          # :hann, :hamming, or :rectangular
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
    length(a) == length(b) || throw(ArgumentError("cross: the channels differ in length ($(length(a)) vs $(length(b)))"))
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
One-sided Welch cross-PSD `Re(S_ab(f))` of fractional frequency [1/Hz] -> `CrossSpectralResult`.
Requires two gap-free `PhaseData` or `FrequencyData` records of matching length and `tau0`.
"""
function cross_psd_y(a::AbstractTimingData, b::AbstractTimingData;
                     nperseg=nothing, noverlap=nothing, taper::Symbol=:hann)
    _cross_pair(a, b)
    return _cross_psd(:Sy, _f64(_as_freq(a).y), _f64(_as_freq(b).y), a.tau0, nperseg, noverlap, taper)
end

"""
One-sided Welch cross-PSD `Re(S_x,ab(f))` of time fluctuations [s^2/Hz] -> `CrossSpectralResult` (`NaN` at `f = 0`).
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
Cross Allan variance result from [`cross_adev`](@ref): `covar` (signed `σ_ab²`), `dev` (`sqrt(covar)` or `NaN`), and `uncertainty`.
"""
struct CrossStabilityResult
    tau::Vector{Float64}         # averaging times [s]
    covar::Vector{Float64}       # signed cross Allan variance σ_ab²
    dev::Vector{Float64}         # sqrt(covar) where covar > 0, else NaN
    uncertainty::Vector{Float64} # 1σ uncertainty sqrt((va*vb + covar^2)/nu)
    dev_a::Vector{Float64}       # channel a ADEV
    dev_b::Vector{Float64}       # channel b ADEV
    neff::Vector{Int}            # overlapping second-difference count
    tau0::Float64                # sample interval [s]
    n::Int                       # phase sample count per channel
end

Base.show(io::IO, r::CrossStabilityResult) =
    print(io, "CrossStabilityResult(", length(r.tau), " τ, ", r.n, " samples per channel)")

"""
Cross Allan variance (Groslambert covariance) `σ_ab²(τ) = mean(Δ²a * Δ²b) / (2τ²)` -> `CrossStabilityResult`.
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
