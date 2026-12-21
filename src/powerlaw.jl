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
const _GL_X, _GL_W = _gauss_legendre(16) # 16-pt Gauss-Legendre nodes/weights on [-1, 1]

function _gl(f::F, a::Float64, b::Float64) where {F}
    c, r, s = (a + b) / 2, (b - a) / 2, 0.0
    @inbounds for k in eachindex(_GL_X)
        s += _GL_W[k] * f(c + r * _GL_X[k])
    end
    return s * r
end

@inline function _pow_int(x::Float64, n::Int)
    if n < 0
        n < -8 && return x^n
        x = 1.0 / x
        n = -n
    elseif n > 8
        return x^n
    end
    n == 0 && return 1.0
    n == 1 && return x
    x2 = x * x
    n == 2 && return x2
    n == 3 && return x2 * x
    x4 = x2 * x2
    n == 4 && return x4
    n == 5 && return x4 * x
    n == 6 && return x4 * x2
    n == 7 && return x4 * x2 * x
    return x4 * x4
end

_powerlaw_response(dev::Symbol) =
    dev === :adev ? (2.0, 4, 2) : dev === :hdev ? (8 / 3, 6, 2) :
    dev === :mdev ? (2.0, 6, 4) : (8 / 3, 8, 4) # (c, p, q) in c * sin^p(mθ) / (m^q sin^q θ)

function _powerlaw_var(dev::Symbol, alpha::Int, m::Int, tau0::Float64)
    c, p, q = _powerlaw_response(dev)
    scale = c / (_pow_int(Float64(m), q) * _pow_int(π * tau0, alpha + 1)) # ∫ c sin^p(mθ)/(m^q sin^q θ) sin^(α-q)(θ) dθ
    env(theta) = _pow_int(sin(theta), alpha - q)
    full(theta) = _pow_int(sin(m * theta), p) * env(theta)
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
        mean_p = p == 4 ? 3 / 8 : p == 6 ? 5 / 16 : 35 / 128 # asymptotic <sin^p(mθ)> = (p-1)!!/p!!
        ratio = exp((log(π / 2) - log(theta_c)) / 64)
        a = theta_c
        for j in 1:64
            b = j == 64 ? π / 2 : a * ratio
            total += mean_p * _gl(env, a, b)
            a = b
        end
    end
    return scale * total
end

function _gl_powerlaw_full!(totals::Vector{Float64}, exps::Vector{Int}, a::Float64, b::Float64, m::Int, p::Int)
    c, r = (a + b) / 2, (b - a) / 2
    na = length(exps)
    @inbounds for k in eachindex(_GL_X)
        theta = c + r * _GL_X[k]
        w_sm = r * _GL_W[k] * _pow_int(sin(m * theta), p)
        s_t = sin(theta)
        for i in 1:na
            totals[i] += w_sm * _pow_int(s_t, exps[i])
        end
    end
end

function _gl_powerlaw_env!(totals::Vector{Float64}, exps::Vector{Int}, a::Float64, b::Float64, mean_p::Float64)
    c, r = (a + b) / 2, (b - a) / 2
    na = length(exps)
    @inbounds for k in eachindex(_GL_X)
        theta = c + r * _GL_X[k]
        w_mp = r * mean_p * _GL_W[k]
        s_t = sin(theta)
        for i in 1:na
            totals[i] += w_mp * _pow_int(s_t, exps[i])
        end
    end
end

function _powerlaw_var_matrix(dev::Symbol, alpha_vec::Vector{Int}, mk::Vector{Int}, tau0::Float64)
    c, p, q = _powerlaw_response(dev)
    na, nm = length(alpha_vec), length(mk)
    exps = [alpha - q for alpha in alpha_vec]
    scales = [c / _pow_int(π * tau0, alpha + 1) for alpha in alpha_vec]
    K = Matrix{Float64}(undef, nm, na)
    totals = Vector{Float64}(undef, na)
    mean_p = p == 4 ? 3 / 8 : p == 6 ? 5 / 16 : 35 / 128
    for row in 1:nm
        m = mk[row]
        fill!(totals, 0.0)
        lobe = π / m
        nl = min(_PL_LOBES, floor(Int, (π / 2) / lobe))
        for j in 0:nl-1
            _gl_powerlaw_full!(totals, exps, j * lobe, (j + 1) * lobe, m, p)
        end
        theta_c = nl * lobe
        if nl < _PL_LOBES
            theta_c < π / 2 && _gl_powerlaw_full!(totals, exps, theta_c, π / 2, m, p)
        else
            ratio = exp((log(π / 2) - log(theta_c)) / 64)
            a = theta_c
            for j in 1:64
                b = j == 64 ? π / 2 : a * ratio
                _gl_powerlaw_env!(totals, exps, a, b, mean_p)
                a = b
            end
        end
        mq = _pow_int(Float64(m), q)
        @inbounds for i in 1:na
            K[row, i] = (scales[i] / mq) * totals[i]
        end
    end
    return K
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
    t0 = Float64(tau0)
    mk, tau, v = ms[keep], res.tau[keep], res.dev[keep] .^ 2
    K = _powerlaw_var_matrix(deviation, alpha_vec, mk, t0)
    Ns = [_gap_equivalent_n(deviation, mk[k], res.neff[keep[k]]) for k in eachindex(keep)]
    half_nu = _nnls_edf_weights(deviation, K, v, alpha_vec, mk, tau, Ns, t0) .* v .^ 2 # ν_k / 2 for χ² inverse-var weights
    h, _ = _nnls_weighted(K, v, half_nu ./ v .^ 2)
    for _ in 1:3 # IRLS: evaluate χ² weights at model variance to avoid low-point bias
        model = max.(K * h, 1e-3 .* v)
        h, _ = _nnls_weighted(K, v, half_nu ./ model .^ 2)
    end
    return PowerLawFit(alpha_vec, h, deviation, t0, tau, sqrt.(v), sqrt.(K * h))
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
    d2 = isnan(tau0) ? (2π .* f) .^ 2 : (2 .* sin.(π .* f .* tau0) ./ tau0) .^ 2 # discrete 1st-diff vs continuous d/dt transfer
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
    K = [_pow_int(g[k], alpha) for k in eachindex(fk), alpha in alpha_vec]
    h, _ = _nnls_weighted(K, v, 1.0 ./ v .^ 2)
    model = max.(K * h, 1e-3 .* v)
    h, _ = _nnls_weighted(K, v, 1.0 ./ model .^ 2)
    return PowerLawFit(alpha_vec, h, quantity, tau0, fk, v, K * h)
end

function _powerlaw_sigma_setup(h, deviation::Symbol, tau0::Real)
    deviation in POWERLAW_DEVIATIONS || throw(ArgumentError(
        "powerlaw_sigma: deviation must be one of $(join(POWERLAW_DEVIATIONS, ", ")), got :$deviation"))
    t0 = Float64(tau0)
    isfinite(t0) && t0 > 0 || throw(ArgumentError("powerlaw_sigma: pass `tau0`, the sample interval in seconds"))
    hd = _powerlaw_h(h)
    _powerlaw_alphas(keys(hd), deviation)
    return hd, t0
end

function _powerlaw_sigma_at(hd::Dict{Int,Float64}, deviation::Symbol, t::Real, t0::Float64)
    m = round(Int, t / t0)
    m >= 1 && isapprox(m * t0, t; rtol=1e-9) || throw(ArgumentError(
        "powerlaw_sigma: τ = $t is not a whole multiple of tau0 = $t0"))
    s = 0.0
    for (alpha, h_alpha) in hd
        s += h_alpha * _powerlaw_var(deviation, alpha, m, t0)
    end
    return sqrt(s)
end

"""
    powerlaw_sigma(h, tau; deviation=:adev, tau0=_powerlaw_tau0(h)) -> Vector{Float64}

Exact sampled-record deviation `σ(τ)` of power-law model `h` (`PowerLawFit`, `NoiseFit`,
`ClockModel`, or `Dict`) at `tau` in s (integer multiples of `tau0`).

- `deviation=:adev`: stability measure (`:adev`, `:mdev`, `:hdev`, or `:mhdev`).
- `tau0`: sample interval in s (inferred from `h` when available).
"""
function powerlaw_sigma(h, tau::AbstractVector{<:Real}; deviation::Symbol=:adev, tau0::Real=_powerlaw_tau0(h))
    hd, t0 = _powerlaw_sigma_setup(h, deviation, tau0)
    return Float64[_powerlaw_sigma_at(hd, deviation, t, t0) for t in tau]
end

function powerlaw_sigma(h, tau::Real; deviation::Symbol=:adev, tau0::Real=_powerlaw_tau0(h))
    hd, t0 = _powerlaw_sigma_setup(h, deviation, tau0)
    return _powerlaw_sigma_at(hd, deviation, tau, t0)
end

"""
    powerlaw_psd(h, f; quantity=:Sy, f_carrier=nothing) -> Vector{Float64}

Evaluate power-law model `h` as a one-sided spectrum at frequencies `f` in Hz.

- `quantity=:Sy`: output spectral density (`:Sy`, `:Sx`, `:Sphi`, or `:L`).
- `f_carrier=nothing`: carrier frequency in Hz (required for `:Sphi` and `:L`).
"""
function powerlaw_psd(h, f::AbstractVector{<:Real}; quantity::Symbol=:Sy, f_carrier=nothing)
    hd = _powerlaw_h(h)
    Sy = [sum(h_alpha * _pow_int(Float64(fk), alpha) for (alpha, h_alpha) in hd) for fk in f]
    quantity === :Sy && return Sy
    Sx = Sy ./ (2π .* f) .^ 2
    quantity === :Sx && return Sx
    (quantity === :Sphi || quantity === :L) ||
        throw(ArgumentError("powerlaw_psd: quantity must be :Sy, :Sx, :Sphi or :L, got :$quantity"))
    f_carrier === nothing && throw(ArgumentError("powerlaw_psd: S_φ(f) and ℒ(f) need `f_carrier`"))
    Sphi = (2π * f_carrier)^2 .* Sx
    return quantity === :Sphi ? Sphi : 10 .* log10.(0.5 .* Sphi)
end
