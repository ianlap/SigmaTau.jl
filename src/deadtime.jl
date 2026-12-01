# Barnes dead-time bias functions B1, B2, B3 (TN 375 / TN 1318) and dead-time ADEV correction.

_dt_e(t::Float64, mu::Float64) = mu == 0 ? log(t) : expm1(mu * log(t)) / mu # (t^μ - 1)/μ, smooth at μ=0
_dt_term(t::Float64, mu::Float64) = t == 0 ? 0.0 : t^2 * _dt_e(t, mu)

function _dt_g(A::Float64, mu::Float64) # (2 + F(A)) / μ; series in 1/A² for A >= 32 avoids cancellation
    if A >= 32
        u = 1 / A^2
        c = (mu + 2) * (mu + 1) * (mu - 1) / 24 * u
        t3 = 1 + (mu - 6) * (mu - 7) / 90 * u
        t2 = 1 + (mu - 4) * (mu - 5) / 56 * u * t3
        s = c * (1 + (mu - 2) * (mu - 3) / 30 * u * t2)
        return -2 * _dt_e(A, mu) - (3 + mu + 2s) * A^mu
    end
    d = abs(A - 1)
    return 2 * _dt_term(A, mu) - _dt_term(A + 1, mu) - _dt_term(d < 8eps() ? 0.0 : d, mu)
end

function _dt_distributed(k::Int, M::Int, r::Float64, mu::Float64)
    s = M * _dt_g(k * M * r, mu)
    if k == 1
        for n in 1:M-1
            s += (3n - 2M) * _dt_g(n * r, mu) + (M - n) * _dt_g((M + n) * r, mu)
        end
    else
        for n in 1:M-1
            s += (M - n) * (_dt_g((k * M + n) * r, mu) + _dt_g((k * M - n) * r, mu) - 2 * _dt_g(n * r, mu))
        end
    end
    return s
end

function _dt_args(f::Symbol, r::Real, mu::Real; zero_ok::Bool=false)
    -2 <= mu <= 2 || throw(ArgumentError("$f: μ must lie in −2 … 2, got $mu"))
    (isfinite(r) && (r > 0 || (zero_ok && r == 0))) || throw(ArgumentError(
        "$f: the ratio r = T/τ must be finite and " * (zero_ok ? "≥ 0" : "positive") * ", got $r"))
    return Float64(r), Float64(mu)
end

function _noise_mu(noise::Symbol)
    alpha = get(_NOISE_ALPHA, noise, -9)
    -2 <= alpha <= 2 || throw(ArgumentError(
        "the dead-time bias functions cover :WPM, :FPM, :WFM, :FFM and :RWFM; got :$noise"))
    return Float64(max(-alpha - 1, -2))
end

"""
    bias_b1(N, r, mu) -> Float64
    bias_b1(N, r, noise::Symbol) -> Float64

Barnes bias function `B1(N, r, μ) = E[σ²(N, T, τ)] / E[σ²(2, T, τ)]` with `r = T/τ > 0`
and `μ ∈ [-2, 2]` (or noise `Symbol`). Accepts integer `N >= 2` or `Inf`.
"""
function bias_b1(N::Real, r::Real, mu::Real)
    r, mu = _dt_args(:bias_b1, r, mu)
    g1 = _dt_g(r, mu)
    N == Inf && return mu < 0 ? 2 / (mu * g1) : Inf
    (isinteger(N) && N >= 2) || throw(ArgumentError("bias_b1: N must be an integer ≥ 2 or Inf, got $N"))
    n_avg = Int(N)
    s = 0.0
    for n in 1:n_avg-1
        s += (n_avg - n) * _dt_g(n * r, mu)
    end
    return 2s / (n_avg * (n_avg - 1) * g1)
end

"""
    bias_b2(r, mu) -> Float64
    bias_b2(r, noise::Symbol) -> Float64

Barnes bias function `B2(r, μ) = E[σ²(2, T, τ)] / E[σ²(2, τ, τ)]` with `r = T/τ >= 0`
and `μ ∈ [-2, 2]` (or noise `Symbol`).
"""
function bias_b2(r::Real, mu::Real)
    r, mu = _dt_args(:bias_b2, r, mu; zero_ok=true)
    return _dt_g(r, mu) / _dt_g(1.0, mu)
end

"""
    bias_b3(N, M, r, mu) -> Float64
    bias_b3(N, M, r, noise::Symbol) -> Float64

Barnes-Allan distributed dead-time bias `B3(N, M, r, μ)` for `N >= 2`, `M >= 1`,
`r = T₀/τ₀ > 0`, and `μ ∈ [-2, 2]` (or noise `Symbol`).
"""
function bias_b3(N::Integer, M::Integer, r::Real, mu::Real)
    N >= 2 || throw(ArgumentError("bias_b3: N must be ≥ 2, got $N"))
    M >= 1 || throw(ArgumentError("bias_b3: M must be ≥ 1, got $M"))
    r, mu = _dt_args(:bias_b3, r, mu)
    num = den = 0.0
    for k in 1:Int(N)-1
        num += (N - k) * _dt_distributed(k, Int(M), r, mu)
        den += (N - k) * _dt_g(k * r, mu)
    end
    return num / (Float64(M)^(mu + 2) * den)
end

bias_b1(N::Real, r::Real, noise::Symbol) = bias_b1(N, r, _noise_mu(noise))
bias_b2(r::Real, noise::Symbol) = bias_b2(r, _noise_mu(noise))
bias_b3(N::Integer, M::Integer, r::Real, noise::Symbol) = bias_b3(N, M, r, _noise_mu(noise))

_dead_time_bias(m::Int, r::Float64, mu::Float64, g1::Float64=_dt_g(1.0, mu)) =
    _dt_distributed(1, m, r, mu) / (Float64(m)^(mu + 2) * g1)

function _dead_time_adev(data::FrequencyData, m_values::Vector{Int}, dead_time::Float64;
                         ci::Bool=true, overlapping::Bool=true, noise::_NoiseChoice=:auto,
                         confidence::Float64=DEFAULT_CONFIDENCE)
    noise === :auto && throw(ArgumentError(
        "adev: dead_time needs the noise type stated with noise=; it cannot be identified on a record with dead time"))
    _has_gaps(data) && throw(ArgumentError("adev: dead_time needs a record without NaN gaps"))
    res = _adev_gapfree(_freq_to_phase(data), m_values;
                        ci=ci, overlapping=overlapping, noise=noise, confidence=confidence)
    return _dead_time_scaled(res, m_values, dead_time, noise)
end

function _dead_time_scaled(res::StabilityResult, m_values::Vector{Int}, dead_time::Float64, noise::_NoiseChoice)
    r = 1 + dead_time / res.tau0
    (isfinite(r) && r > 0) || throw(ArgumentError(
        "adev: dead_time must be finite and above −tau0 = $(-res.tau0), got $dead_time"))
    noises = isempty(res.noise_type) ? _stated_noises(noise, :adev, res.tau, res.tau0) : res.noise_type
    scale = Vector{Float64}(undef, length(m_values))
    prev_n = Symbol("")
    mu = 0.0
    g1 = 0.0
    for (k, (m, n)) in enumerate(zip(m_values, noises))
        if n !== prev_n
            prev_n = n
            mu = _noise_mu(n)
            g1 = _dt_g(1.0, mu)
        end
        scale[k] = 1 / sqrt(_dead_time_bias(m, r, mu, g1))
    end
    return StabilityResult(:adev, res.tau, res.dev .* scale, res.noise_type, _scale_ci(res.ci, scale),
                           res.edf, res.neff, res.tau0, res.n, res.confidence)
end
