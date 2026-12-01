# Power-law noise model S_y(f) = Σ h_α f^α: fit the h_α to a measured σ(τ) or
# spectrum, and convert a model to σ(τ), S_y(f), S_x(f) or ℒ(f).

const POWERLAW_DEVIATIONS = (:adev, :mdev, :hdev, :mhdev)

"""
    PowerLawFit

Result of [`powerlaw_fit`](@ref): the coefficients ``h_α`` of the power-law
model ``S_y(f) = \\sum_α h_α f^α``, with ``S_y`` in 1/Hz, and the fit they
give. [`powerlaw_sigma`](@ref) and [`powerlaw_psd`](@ref) convert it to a
deviation or to another spectrum.

# Fields

$(TYPEDFIELDS)
"""
struct PowerLawFit
    "Exponents ``α`` of the components, highest first."
    alphas::Vector{Int}
    "Coefficients ``h_α ≥ 0``, one per ``α``."
    h::Vector{Float64}
    "What was fitted: a deviation (`:adev`, `:mdev`, `:hdev`, `:mhdev`) or a spectrum (`:Sy`, `:Sx`, `:Sphi`, `:L`)."
    source::Symbol
    "Sample interval of the record, in seconds; `NaN` for a spectrum given as points."
    tau0::Float64
    "Abscissa: ``τ`` in seconds for a deviation, ``f`` in Hz for a spectrum."
    x::Vector{Float64}
    "Measured values: ``σ(τ)`` for a deviation, ``S_y(f)`` in 1/Hz for a spectrum."
    y::Vector{Float64}
    "The model at each `x`, in the units of `y`."
    fit::Vector{Float64}
end

function Base.show(io::IO, ::MIME"text/plain", f::PowerLawFit)
    print(io, "PowerLawFit to ", f.source, " (", length(f.x), " points)")
    for (α, h) in zip(f.alphas, f.h)
        @printf(io, "\n  h%-3s %-5s %.4g", string(α), _noise_symbol(α), h)
    end
end

# n-point Gauss–Legendre rule on [-1, 1], by Newton iteration on Pₙ.
function _gauss_legendre(n::Int)
    x = zeros(n); w = zeros(n)
    for i in 1:n
        z = cospi((i - 0.25) / (n + 0.5))
        dp = 0.0
        for _ in 1:100
            p1, p2 = 1.0, 0.0
            for j in 1:n
                p1, p2 = ((2j - 1) * z * p1 - (j - 1) * p2) / j, p1
            end
            dp = n * (z * p1 - p2) / (z^2 - 1)
            dz = p1 / dp
            z -= dz
            abs(dz) < 1e-15 && break
        end
        x[i] = z
        w[i] = 2 / ((1 - z^2) * dp^2)
    end
    return x, w
end
const _GL_X, _GL_W = _gauss_legendre(16)

function _gl(f, a::Float64, b::Float64)
    c, r = (a + b) / 2, (b - a) / 2
    s = 0.0
    @inbounds for k in eachindex(_GL_X)
        s += _GL_W[k] * f(c + r * _GL_X[k])
    end
    return s * r
end

# Lobes of sin^p(mθ) integrated one by one; past this many, sin^p(mθ) is
# replaced by its mean, which moves the integral by about 1/_PL_LOBES².
const _PL_LOBES = 2048

# (c, p, q) of an estimator's response c·sin^p(πfτ)/(πfτ)^q to S_y(f); with
# the phase in steps of τ₀ the modified pair has m²sin²(πfτ₀) for two of
# the powers of πfτ.
_powerlaw_response(dev::Symbol) =
    dev === :adev ? (2.0, 4, 2) : dev === :hdev ? (8 / 3, 6, 2) :
    dev === :mdev ? (2.0, 6, 4) : (8 / 3, 8, 4)

# Variance σ²(τ = m·τ₀) that the unit component S_y(f) = (sin(πfτ₀)/(πτ₀))^α
# on [0, 1/(2τ₀)] gives in each estimator. That is the spectrum of a record
# sampled at τ₀ (and of `noise_gen`), which is f^α well below the Nyquist
# frequency. With θ = πfτ₀ and s = sin θ, the transfer functions are
#   AVAR 2 sin⁴(mθ)/(m² s²)    HVAR  (8/3) sin⁶(mθ)/(m² s²)
#   MVAR 2 sin⁶(mθ)/(m⁴ s⁴)    MHVAR (8/3) sin⁸(mθ)/(m⁴ s⁴)
function _powerlaw_var(dev::Symbol, α::Int, m::Int, τ₀::Float64)
    c, p, q = _powerlaw_response(dev)
    k = c / (Float64(m)^q * (π * τ₀)^(α + 1))   # (π τ₀)⁻¹ from df = dθ/(πτ₀)
    env(θ) = (s = sin(θ); s^(α - q))
    full(θ) = sin(m * θ)^p * env(θ)
    lobe = π / m
    nl = min(_PL_LOBES, floor(Int, (π / 2) / lobe))
    total = 0.0
    for j in 0:nl-1
        total += _gl(full, j * lobe, (j + 1) * lobe)
    end
    θc = nl * lobe
    if nl < _PL_LOBES
        θc < π / 2 && (total += _gl(full, θc, π / 2))
    else
        # Mean of sin^p over a period: 3/8, 5/16, 35/128 for p = 4, 6, 8.
        mean_p = p == 4 ? 3 / 8 : p == 6 ? 5 / 16 : 35 / 128
        edges = exp.(range(log(θc), log(π / 2); length=65))
        for j in 1:64
            total += mean_p * _gl(env, edges[j], edges[j+1])
        end
    end
    return k * total
end

function _powerlaw_alphas(alphas, deviation::Symbol)
    all(isinteger, alphas) || throw(ArgumentError("powerlaw: α must be whole numbers, got $(collect(alphas))"))
    αs = reverse!(sort!(unique(Int.(collect(alphas)))))
    isempty(αs) && throw(ArgumentError("powerlaw: `alphas` is empty"))
    αmin = deviation === :adev || deviation === :mdev ? -2 : -4
    for α in αs
        αmin <= α <= 2 || throw(ArgumentError(
            "powerlaw: α = $α is outside $αmin…2, where $deviation converges"))
    end
    return αs
end

_powerlaw_h(h::AbstractDict) = Dict(_noise_alpha(k) => Float64(v) for (k, v) in h)
_powerlaw_h(f::PowerLawFit) = Dict(zip(f.alphas, f.h))
_powerlaw_tau0(h) = NaN
_powerlaw_tau0(f::PowerLawFit) = f.tau0

"""
    powerlaw_fit(data, m_values=Int[]; deviation=:mhdev, alphas=2:-1:-2) → PowerLawFit
    powerlaw_fit(s::SpectralResult; alphas=2:-1:-2, f_carrier=nothing) → PowerLawFit
    powerlaw_fit(f, S; quantity=:Sy, alphas=2:-1:-2, f_carrier=nothing) → PowerLawFit

Fit nonnegative power-law coefficients and return a [`PowerLawFit`](@ref).
For a phase or frequency record, `deviation` selects ADEV, MDEV, HDEV or
MHDEV (default). The fit uses octaves unless `m_values` is supplied. Gaps
reduce the number of usable terms.

For a [`SpectralResult`](@ref) the result supplies the units. For a table,
pass frequencies in Hz and choose `:Sy` (1/Hz), `:Sx` (s²/Hz),
`:Sphi` (rad²/Hz), or `:L` (dBc/Hz) for `quantity`. Supply `f_carrier`
in Hz for phase spectra in rad²/Hz or dBc/Hz.

`alphas` defaults to `2:-1:-2`. Hadamard and spectral fits also support
−3 and −4. See [Fitting a model to a record](@ref) for the weighting and
limits of the fit.

# Examples

```julia
p = noise_gen(PhaseData, 65536, 1.0; h=Dict(2 => 1e-22, 0 => 1e-24, -2 => 1e-30))
f = powerlaw_fit(p)                 # from MHDEV
powerlaw_sigma(f, [1.0, 100.0])     # the ADEV the model gives at 1 s and 100 s
```
"""
function powerlaw_fit(data::AbstractTimingData, m_values::AbstractVector{<:Integer}=Int[];
                      deviation::Symbol=:mhdev, alphas=2:-1:-2)
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_fit: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    αs = _powerlaw_alphas(alphas, deviation)
    τ₀ = data.tau0
    N  = _nphase(data)
    ms = isempty(m_values) ? _default_m_values(N, deviation) : collect(Int, m_values)
    # The estimators skip gaps, phase or frequency alike.
    res = deviation === :adev ? adev(data, ms; ci=false) :
          deviation === :mdev ? mdev(data, ms; ci=false) :
          deviation === :hdev ? hdev(data, ms; ci=false) : mhdev(data, ms; ci=false)
    return _powerlaw_fit_curve(res, deviation, αs, τ₀, ms)
end

"""
    powerlaw_fit(r::StabilityResult; alphas=…) → PowerLawFit

The same fit to an existing ADEV, MDEV, HDEV or MHDEV result `r`, such as one
clock's Allan deviation from [`groslambert`](@ref).
"""
function powerlaw_fit(r::StabilityResult; alphas=2:-1:-2)
    deviation = r.deviation_type
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_fit: a result of $deviation cannot be fitted; use :adev, :mdev, :hdev or :mhdev"))
    isfinite(r.tau0) && r.tau0 > 0 || throw(ArgumentError("powerlaw_fit: the result has no sample interval"))
    αs = _powerlaw_alphas(alphas, deviation)
    ms = round.(Int, r.tau ./ r.tau0)
    return _powerlaw_fit_curve(r, deviation, αs, r.tau0, ms)
end

function _powerlaw_fit_curve(res::StabilityResult, deviation::Symbol, αs::Vector{Int}, τ₀::Real, ms::Vector{Int})
    keep = findall(k -> isfinite(res.dev[k]) && res.dev[k] > 0, eachindex(res.dev))
    length(keep) >= length(αs) || throw(ArgumentError(
        "powerlaw_fit: $(length(keep)) usable τ points for $(length(αs)) components; " *
        "pass fewer `alphas` or a longer record"))
    mk, τ, v = ms[keep], res.tau[keep], res.dev[keep] .^ 2
    K = [_powerlaw_var(deviation, α, m, τ₀) for m in mk, α in αs]
    # The record length each τ's term count stands for: N without gaps, less
    # where gaps cost terms.
    Ns = [_gap_equivalent_n(deviation, mk[k], res.neff[keep[k]]) for k in eachindex(keep)]
    # Inverse χ² variance weights are ν/(2σ⁴). Reweight using the fitted σ²
    # so a low measured variance does not give its point too much weight.
    halfν = _nnls_edf_weights(deviation, K, v, αs, mk, τ, Ns, τ₀) .* v .^ 2
    h, _ = _nnls_weighted(K, v, halfν ./ v .^ 2)
    for _ in 1:3
        model = max.(K * h, 1e-3 .* v)
        h, _ = _nnls_weighted(K, v, halfν ./ model .^ 2)
    end
    return PowerLawFit(αs, h, deviation, τ₀, τ, sqrt.(v), sqrt.(K * h))
end

function powerlaw_fit(s::SpectralResult; alphas=2:-1:-2, f_carrier=nothing)
    τ₀ = 1 / (s.nperseg * (s.freq[2] - s.freq[1]))
    return _powerlaw_fit_psd(s.freq, s.psd, s.spectral_type, alphas, f_carrier, τ₀)
end

powerlaw_fit(f::AbstractVector{<:Real}, S::AbstractVector{<:Real};
             quantity::Symbol=:Sy, alphas=2:-1:-2, f_carrier=nothing) =
    _powerlaw_fit_psd(Float64.(f), Float64.(S), quantity, alphas, f_carrier, NaN)

# S_y from S_x, S_φ or ℒ. A sampled phase record is differenced, not
# differentiated, to frequency: |2 sin(πfτ₀)/τ₀|² instead of (2πf)².
function _powerlaw_to_sy(quantity::Symbol, f::Vector{Float64}, S::Vector{Float64},
                         f_carrier, τ₀::Float64)
    quantity === :Sy && return S
    d2 = isnan(τ₀) ? (2π .* f) .^ 2 : (2 .* sin.(π .* f .* τ₀) ./ τ₀) .^ 2
    quantity === :Sx && return d2 .* S
    quantity === :Sphi || quantity === :L ||
        throw(ArgumentError("powerlaw: quantity must be :Sy, :Sx, :Sphi or :L, got :$quantity"))
    f_carrier === nothing && throw(ArgumentError("powerlaw: S_φ(f) and ℒ(f) need `f_carrier`"))
    Sφ = quantity === :L ? 2 .* exp10.(S ./ 10) : S
    return d2 .* Sφ ./ (2π * f_carrier)^2
end

function _powerlaw_fit_psd(f::Vector{Float64}, S::Vector{Float64}, quantity::Symbol,
                           alphas, f_carrier, τ₀::Float64)
    length(f) == length(S) || throw(DimensionMismatch(
        "powerlaw_fit: $(length(f)) frequencies but $(length(S)) values"))
    αs = _powerlaw_alphas(alphas, :mhdev)
    Sy = _powerlaw_to_sy(quantity, f, S, f_carrier, τ₀)
    keep = findall(k -> f[k] > 0 && isfinite(Sy[k]) && Sy[k] > 0, eachindex(f))
    length(keep) >= length(αs) || throw(ArgumentError(
        "powerlaw_fit: $(length(keep)) usable points for $(length(αs)) components"))
    fk, v = f[keep], Sy[keep]
    g = isnan(τ₀) ? fk : sin.(π .* fk .* τ₀) ./ (π * τ₀)
    K = [g[k]^α for k in eachindex(fk), α in αs]
    # Equal fractional weight, against the measurement and then the model.
    h, _ = _nnls_weighted(K, v, 1.0 ./ v .^ 2)
    model = max.(K * h, 1e-3 .* v)
    h, _ = _nnls_weighted(K, v, 1.0 ./ model .^ 2)
    return PowerLawFit(αs, h, quantity, τ₀, fk, v, K * h)
end

"""
    powerlaw_sigma(h, tau; deviation=:adev, tau0) → Vector{Float64}
    powerlaw_sigma(h, τ::Real; deviation=:adev, tau0) → Float64

Return the deviation of a sampled power-law model. Choose `:adev`,
`:mdev`, `:hdev`, or `:mhdev` with `deviation`. Pass averaging times
in seconds, each a positive whole multiple of `tau0`. A scalar time gives
one deviation.

Use a [`PowerLawFit`](@ref), [`NoiseFit`](@ref), [`ClockModel`](@ref), or a
dictionary of coefficients keyed by exponent or noise label. Supply
`tau0` in seconds when the model has no sample interval.
See [Sampled-record transfer functions](@ref) for the integration.

# Examples

White FM with random-walk FM, at 1 s, 100 s and 10⁴ s:

```jldoctest
julia> using SigmaTau

julia> h = Dict(:WFM => 2e-24, :RWFM => 1e-30);

julia> print(round.(powerlaw_sigma(h, [1.0, 100.0, 1e4]; tau0=1.0); sigdigits=4))
[1.0e-12, 1.032e-13, 2.567e-13]
```
"""
function powerlaw_sigma(h, tau::AbstractVector{<:Real}; deviation::Symbol=:adev,
                        tau0::Real=_powerlaw_tau0(h))
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_sigma: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    τ₀ = Float64(tau0)
    isfinite(τ₀) && τ₀ > 0 || throw(ArgumentError("powerlaw_sigma: pass `tau0`, the sample interval in seconds"))
    hd = _powerlaw_h(h)
    _powerlaw_alphas(keys(hd), deviation)
    return map(tau) do τ
        m = round(Int, τ / τ₀)
        m >= 1 && isapprox(m * τ₀, τ; rtol=1e-9) || throw(ArgumentError(
            "powerlaw_sigma: τ = $τ is not a whole multiple of tau0 = $τ₀"))
        sqrt(sum(hα * _powerlaw_var(deviation, α, m, τ₀) for (α, hα) in hd))
    end
end

powerlaw_sigma(h, tau::Real; kw...) = only(powerlaw_sigma(h, [tau]; kw...))

"""
    powerlaw_psd(h, f; quantity=:Sy, f_carrier=nothing) → Vector{Float64}

The power-law model `h` as a spectrum at the Fourier frequencies `f`, in
Hz. `h` is a [`PowerLawFit`](@ref), a [`NoiseFit`](@ref), a
[`ClockModel`](@ref), or a `Dict` of ``h_α`` keyed by ``α`` or by noise
type. `quantity` selects the spectrum
([IEEE Std 1139-2022, Eqs. (A.13), (A.15) and (A.16)](@cite ieee1139-2022-definitions)):

- `:Sy`: ``S_y(f) = \\sum_α h_α f^α``, in 1/Hz.
- `:Sx`: ``S_x(f) = S_y(f)/(2πf)^2``, in s²/Hz.
- `:Sphi`: ``S_φ(f) = (2πν_0)^2 S_x(f)``, in rad²/Hz, at the carrier
  frequency ``ν_0`` given as `f_carrier`, in Hz.
- `:L`: ``ℒ(f) = \\tfrac{1}{2} S_φ(f)``, in dBc/Hz.

# Examples

White FM with ``σ_y = 10^{-12}`` at 1 s, on a 10 MHz carrier:

```jldoctest
julia> using SigmaTau

julia> L = powerlaw_psd(Dict(:WFM => 2e-24), [1.0, 10.0, 100.0];
                        quantity=:L, f_carrier=10e6);

julia> print(round.(L; digits=2))
[-100.0, -120.0, -140.0]
```
"""
function powerlaw_psd(h, f::AbstractVector{<:Real}; quantity::Symbol=:Sy, f_carrier=nothing)
    hd = _powerlaw_h(h)
    Sy = [sum(hα * Float64(fk)^α for (α, hα) in hd) for fk in f]
    quantity === :Sy && return Sy
    Sx = Sy ./ (2π .* f) .^ 2
    quantity === :Sx && return Sx
    quantity === :Sphi || quantity === :L ||
        throw(ArgumentError("powerlaw_psd: quantity must be :Sy, :Sx, :Sphi or :L, got :$quantity"))
    f_carrier === nothing && throw(ArgumentError("powerlaw_psd: S_φ(f) and ℒ(f) need `f_carrier`"))
    Sφ = (2π * f_carrier)^2 .* Sx
    return quantity === :Sphi ? Sφ : 10 .* log10.(0.5 .* Sφ)
end
