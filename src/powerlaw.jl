# Power-law model S_y(f) = Σ h_α f^α: NNLS fitting to deviations/PSDs and exact sampled-record conversion.

const POWERLAW_DEVIATIONS = (:adev, :mdev, :hdev, :mhdev)
const _PL_LOBES = 2048 # exact per-lobe quadrature cap; asymptotic sin^p mean beyond

"""
Fitted power-law noise model `S_y(f) = Σ h_α f^α` in `1/Hz` with `alphas` (descending) and `h >= 0`.
"""
struct PowerLawFit
    "Power-law exponents `α`, ordered highest first."
    alphas::Vector{Int}
    "Nonnegative PSD coefficients `h_α`."
    h::Vector{Float64}
    "Source estimator or spectrum quantity (`:adev`..`:mhdev` or `:Sy`..`:L`)."
    source::Symbol
    "Sample interval `τ₀` in seconds (`NaN` for tabulated spectra)."
    tau0::Float64
    "Averaging times `τ` in s (deviation fits) or frequencies `f` in Hz (PSD fits)."
    x::Vector{Float64}
    "Measured `σ(τ)` or `S_y(f)` values."
    y::Vector{Float64}
    "Fitted model evaluated at `x`."
    fit::Vector{Float64}
end

function Base.show(io::IO, ::MIME"text/plain", f::PowerLawFit)
    print(io, "PowerLawFit to ", f.source, " (", length(f.x), " points)")
    for (alpha, h) in zip(f.alphas, f.h)
        @printf(io, "\n  h%-3s %-5s %.4g", string(alpha), _noise_symbol(alpha), h)
    end
end

function _gauss_legendre(n::Int)
    x, w = zeros(n), zeros(n)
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
    c, r, s = (a + b) / 2, (b - a) / 2, 0.0
    @inbounds for k in eachindex(_GL_X)
        s += _GL_W[k] * f(c + r * _GL_X[k])
    end
    return s * r
end

_powerlaw_response(dev::Symbol) =
    dev === :adev ? (2.0, 4, 2) : dev === :hdev ? (8 / 3, 6, 2) :
    dev === :mdev ? (2.0, 6, 4) : (8 / 3, 8, 4) # (c, p, q) in c * sin^p(mθ) / (m^q sin^q θ)

function _powerlaw_var(dev::Symbol, alpha::Int, m::Int, tau0::Float64)
    c, p, q = _powerlaw_response(dev)
    scale = c / (Float64(m)^q * (π * tau0)^(alpha + 1))
    env(theta) = sin(theta)^(alpha - q)
    full(theta) = sin(m * theta)^p * env(theta)
    lobe = π / m
    nl = min(_PL_LOBES, floor(Int, (π / 2) / lobe))
    total = 0.0
    for j in 0:nl-1
        total += _gl(full, j * lobe, (j + 1) * lobe)
    end
    theta_c = nl * lobe
    if nl < _PL_LOBES
        theta_c < π / 2 && (total += _gl(full, theta_c, π / 2))
    else
        mean_p = p == 4 ? 3 / 8 : p == 6 ? 5 / 16 : 35 / 128
        edges = exp.(range(log(theta_c), log(π / 2); length=65))
        for j in 1:64
            total += mean_p * _gl(env, edges[j], edges[j + 1])
        end
    end
    return scale * total
end

function _powerlaw_alphas(alphas, deviation::Symbol)
    all(isinteger, alphas) || throw(ArgumentError("powerlaw: α must be whole numbers, got $(collect(alphas))"))
    alpha_vec = reverse!(sort!(unique(Int.(collect(alphas)))))
    isempty(alpha_vec) && throw(ArgumentError("powerlaw: `alphas` is empty"))
    alpha_min = (deviation === :adev || deviation === :mdev) ? -2 : -4
    for alpha in alpha_vec
        alpha_min <= alpha <= 2 || throw(ArgumentError(
            "powerlaw: α = $alpha is outside $alpha_min…2, where $deviation converges"))
    end
    return alpha_vec
end

_powerlaw_h(h::AbstractDict) = Dict(_noise_alpha(k) => Float64(v) for (k, v) in h)
_powerlaw_h(f::PowerLawFit) = Dict(zip(f.alphas, f.h))
_powerlaw_tau0(h) = NaN
_powerlaw_tau0(f::PowerLawFit) = f.tau0

"""
    powerlaw_fit(data, m_values=Int[]; deviation=:mhdev, alphas=2:-1:-2) -> PowerLawFit
    powerlaw_fit(r::StabilityResult; alphas=2:-1:-2) -> PowerLawFit
    powerlaw_fit(s::SpectralResult; alphas=2:-1:-2, f_carrier=nothing) -> PowerLawFit
    powerlaw_fit(f, S; quantity=:Sy, alphas=2:-1:-2, f_carrier=nothing) -> PowerLawFit

Fit `S_y(f) = Σ h_α f^α` (`h_α >= 0`) by iteratively reweighted NNLS.

- `deviation=:mhdev`: deviation used when fitting a record (`:adev`, `:mdev`, `:hdev`, or `:mhdev`).
- `alphas=2:-1:-2`: integer power-law exponents `α` to include.
- `quantity=:Sy`: density of `(f, S)` (`:Sy`, `:Sx`, `:Sphi`, or `:L`).
- `f_carrier=nothing`: carrier frequency in Hz (required for `:Sphi` and `:L`).
"""
function powerlaw_fit(data::AbstractTimingData, m_values::AbstractVector{<:Integer}=Int[];
                      deviation::Symbol=:mhdev, alphas=2:-1:-2)
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_fit: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    alpha_vec = _powerlaw_alphas(alphas, deviation)
    ms = isempty(m_values) ? _default_m_values(_nphase(data), deviation) : collect(Int, m_values)
    res = deviation === :adev ? adev(data, ms; ci=false) :
          deviation === :mdev ? mdev(data, ms; ci=false) :
          deviation === :hdev ? hdev(data, ms; ci=false) : mhdev(data, ms; ci=false)
    return _powerlaw_fit_curve(res, deviation, alpha_vec, data.tau0, ms)
end

function powerlaw_fit(r::StabilityResult; alphas=2:-1:-2)
    deviation = r.deviation_type
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_fit: a result of $deviation cannot be fitted; use :adev, :mdev, :hdev or :mhdev"))
    isfinite(r.tau0) && r.tau0 > 0 || throw(ArgumentError("powerlaw_fit: the result has no sample interval"))
    return _powerlaw_fit_curve(r, deviation, _powerlaw_alphas(alphas, deviation),
                               r.tau0, round.(Int, r.tau ./ r.tau0))
end

function _powerlaw_fit_curve(res::StabilityResult, deviation::Symbol, alpha_vec::Vector{Int},
                             tau0::Real, ms::Vector{Int})
    keep = findall(k -> isfinite(res.dev[k]) && res.dev[k] > 0, eachindex(res.dev))
    length(keep) >= length(alpha_vec) || throw(ArgumentError(
        "powerlaw_fit: $(length(keep)) usable τ points for $(length(alpha_vec)) components; " *
        "pass fewer `alphas` or a longer record"))
    mk, tau, v = ms[keep], res.tau[keep], res.dev[keep] .^ 2
    K = [_powerlaw_var(deviation, alpha, m, tau0) for m in mk, alpha in alpha_vec]
    Ns = [_gap_equivalent_n(deviation, mk[k], res.neff[keep[k]]) for k in eachindex(keep)]
    half_nu = _nnls_edf_weights(deviation, K, v, alpha_vec, mk, tau, Ns, tau0) .* v .^ 2
    h, _ = _nnls_weighted(K, v, half_nu ./ v .^ 2)
    for _ in 1:3 # IRLS: evaluate χ² weights at model variance to avoid low-point bias
        model = max.(K * h, 1e-3 .* v)
        h, _ = _nnls_weighted(K, v, half_nu ./ model .^ 2)
    end
    return PowerLawFit(alpha_vec, h, deviation, tau0, tau, sqrt.(v), sqrt.(K * h))
end

function powerlaw_fit(s::SpectralResult; alphas=2:-1:-2, f_carrier=nothing)
    tau0 = 1 / (s.nperseg * (s.freq[2] - s.freq[1]))
    return _powerlaw_fit_psd(s.freq, s.psd, s.spectral_type, alphas, f_carrier, tau0)
end

powerlaw_fit(f::AbstractVector{<:Real}, S::AbstractVector{<:Real};
             quantity::Symbol=:Sy, alphas=2:-1:-2, f_carrier=nothing) =
    _powerlaw_fit_psd(Float64.(f), Float64.(S), quantity, alphas, f_carrier, NaN)

function _powerlaw_to_sy(quantity::Symbol, f::Vector{Float64}, S::Vector{Float64}, f_carrier, tau0::Float64)
    quantity === :Sy && return S
    d2 = isnan(tau0) ? (2π .* f) .^ 2 : (2 .* sin.(π .* f .* tau0) ./ tau0) .^ 2
    quantity === :Sx && return d2 .* S
    (quantity === :Sphi || quantity === :L) ||
        throw(ArgumentError("powerlaw: quantity must be :Sy, :Sx, :Sphi or :L, got :$quantity"))
    f_carrier === nothing && throw(ArgumentError("powerlaw: S_φ(f) and ℒ(f) need `f_carrier`"))
    Sphi = quantity === :L ? 2 .* exp10.(S ./ 10) : S
    return d2 .* Sphi ./ (2π * f_carrier)^2
end

function _powerlaw_fit_psd(f::Vector{Float64}, S::Vector{Float64}, quantity::Symbol,
                           alphas, f_carrier, tau0::Float64)
    length(f) == length(S) || throw(DimensionMismatch(
        "powerlaw_fit: $(length(f)) frequencies but $(length(S)) values"))
    alpha_vec = _powerlaw_alphas(alphas, :mhdev)
    Sy = _powerlaw_to_sy(quantity, f, S, f_carrier, tau0)
    keep = findall(k -> f[k] > 0 && isfinite(Sy[k]) && Sy[k] > 0, eachindex(f))
    length(keep) >= length(alpha_vec) || throw(ArgumentError(
        "powerlaw_fit: $(length(keep)) usable points for $(length(alpha_vec)) components"))
    fk, v = f[keep], Sy[keep]
    g = isnan(tau0) ? fk : sin.(π .* fk .* tau0) ./ (π * tau0)
    K = [g[k]^alpha for k in eachindex(fk), alpha in alpha_vec]
    h, _ = _nnls_weighted(K, v, 1.0 ./ v .^ 2)
    model = max.(K * h, 1e-3 .* v)
    h, _ = _nnls_weighted(K, v, 1.0 ./ model .^ 2)
    return PowerLawFit(alpha_vec, h, quantity, tau0, fk, v, K * h)
end

"""
    powerlaw_sigma(h, tau; deviation=:adev, tau0=_powerlaw_tau0(h)) -> Vector{Float64}

Exact sampled-record deviation `σ(τ)` of power-law model `h` (`PowerLawFit`, `NoiseFit`,
`ClockModel`, or `Dict`) at `tau` in s (integer multiples of `tau0`).

- `deviation=:adev`: stability measure (`:adev`, `:mdev`, `:hdev`, or `:mhdev`).
- `tau0`: sample interval in s (inferred from `h` when available).
"""
function powerlaw_sigma(h, tau::AbstractVector{<:Real}; deviation::Symbol=:adev, tau0::Real=_powerlaw_tau0(h))
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_sigma: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    t0 = Float64(tau0)
    isfinite(t0) && t0 > 0 || throw(ArgumentError("powerlaw_sigma: pass `tau0`, the sample interval in seconds"))
    hd = _powerlaw_h(h)
    _powerlaw_alphas(keys(hd), deviation)
    return map(tau) do t
        m = round(Int, t / t0)
        m >= 1 && isapprox(m * t0, t; rtol=1e-9) || throw(ArgumentError(
            "powerlaw_sigma: τ = $t is not a whole multiple of tau0 = $t0"))
        sqrt(sum(h_alpha * _powerlaw_var(deviation, alpha, m, t0) for (alpha, h_alpha) in hd))
    end
end

powerlaw_sigma(h, tau::Real; kw...) = only(powerlaw_sigma(h, [tau]; kw...))

"""
    powerlaw_psd(h, f; quantity=:Sy, f_carrier=nothing) -> Vector{Float64}

Evaluate power-law model `h` as a one-sided spectrum at frequencies `f` in Hz.

- `quantity=:Sy`: output spectral density (`:Sy`, `:Sx`, `:Sphi`, or `:L`).
- `f_carrier=nothing`: carrier frequency in Hz (required for `:Sphi` and `:L`).
"""
function powerlaw_psd(h, f::AbstractVector{<:Real}; quantity::Symbol=:Sy, f_carrier=nothing)
    hd = _powerlaw_h(h)
    Sy = [sum(h_alpha * Float64(fk)^alpha for (alpha, h_alpha) in hd) for fk in f]
    quantity === :Sy && return Sy
    Sx = Sy ./ (2π .* f) .^ 2
    quantity === :Sx && return Sx
    (quantity === :Sphi || quantity === :L) ||
        throw(ArgumentError("powerlaw_psd: quantity must be :Sy, :Sx, :Sphi or :L, got :$quantity"))
    f_carrier === nothing && throw(ArgumentError("powerlaw_psd: S_φ(f) and ℒ(f) need `f_carrier`"))
    Sphi = (2π * f_carrier)^2 .* Sx
    return quantity === :Sphi ? Sphi : 10 .* log10.(0.5 .* Sphi)
end
