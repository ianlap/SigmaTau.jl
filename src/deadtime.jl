# Barnes's bias factors for frequency averages with dead time.

# expm1 preserves the small numerator near μ = 0, where the quotient tends to log(t).
_dt_e(t::Float64, μ::Float64) = μ == 0 ? log(t) : expm1(μ * log(t)) / μ

# t²·e(t). At t = 0 the term is 0 for every μ, 0^(μ+2) = 0 at μ = −2 included
# (TN 375 p. 6, which gives B2(1, −2) = 1 and 2/3 for any other r > 0).
_dt_term(t::Float64, μ::Float64) = t == 0 ? 0.0 : t^2 * _dt_e(t, μ)

# Squared-difference kernel (2 + F(A))/μ; the common 1/μ cancels in each bias ratio.
function _dt_g(A::Float64, μ::Float64)
    if A >= 32
        # Expand in 1/A² where subtracting the direct terms would lose precision.
        u = 1 / A^2
        c = (μ + 2) * (μ + 1) * (μ - 1) / 24 * u
        s = c * (1 + (μ - 2) * (μ - 3) / 30 * u * (1 + (μ - 4) * (μ - 5) / 56 * u * (1 + (μ - 6) * (μ - 7) / 90 * u)))
        return -2 * _dt_e(A, μ) - (3 + μ + 2s) * A^μ
    end
    d = abs(A - 1)  # Treat a lag within rounding of 1 as adjacent at the white-PM jump.
    return 2 * _dt_term(A, μ) - _dt_term(A + 1, μ) - _dt_term(d < 8eps() ? 0.0 : d, μ)
end

# Σ (M − |d|)·g((kM + d)r) over d = −(M−1) … M−1, less 2·Σ (M − n)·g(nr) over
# n = 1 … M−1: M² times the expected squared difference of two averages of M
# measurements that start kM measurement periods apart (TN 1318 Appendix,
# where k = 1 gives the numerator of Eq. (13)).
function _dt_distributed(k::Int, M::Int, r::Float64, μ::Float64)
    s = M * _dt_g(k * M * r, μ)
    for n in 1:M-1
        s += (M - n) * (_dt_g((k * M + n) * r, μ) + _dt_g((k * M - n) * r, μ) - 2 * _dt_g(n * r, μ))
    end
    return s
end

function _dt_args(f::Symbol, r::Real, μ::Real; zero_ok::Bool=false)
    -2 <= μ <= 2 || throw(ArgumentError("$f: μ must lie in −2 … 2, got $μ"))
    (isfinite(r) && (r > 0 || (zero_ok && r == 0))) || throw(ArgumentError(
        "$f: the ratio r = T/τ must be finite and " * (zero_ok ? "≥ 0" : "positive") * ", got $r"))
    return Float64(r), Float64(μ)
end

"""
    _noise_mu(noise::Symbol) → Float64

Exponent ``μ`` of ``σ_y^2(τ) ∝ τ^μ`` for a noise type the Allan variance
converges for: −2 for white and flicker PM, −1, 0 and 1 for white, flicker
and random-walk FM (TN 375, Fig. 1).
"""
function _noise_mu(noise::Symbol)
    α = get(_NOISE_ALPHA, noise, -9)
    -2 <= α <= 2 || throw(ArgumentError(
        "the dead-time bias functions cover :WPM, :FPM, :WFM, :FFM and :RWFM; got :$noise"))
    return Float64(max(-α - 1, -2))
end

"""
    bias_b1(N, r, μ) → Float64

Return the expected `N`-sample frequency variance divided by the
expected two-sample variance of the same averages. `N` is an integer
value of at least 2, or `Inf` for the long-record limit.

Pass the finite period-to-averaging-time ratio `r > 0` and the Allan
variance slope `μ` or a noise label. See [Bias function parameters](@ref)
and [Closed forms of the bias functions](@ref).

# Examples

```jldoctest
julia> using SigmaTau

julia> bias_b1(4, 1, :RWFM)          # N/2 without dead time
2.0

julia> round(bias_b1(8, 2, 0.2); sigdigits=4)
1.629
```
"""
function bias_b1(N::Real, r::Real, μ::Real)
    r, μ = _dt_args(:bias_b1, r, μ)
    g1 = _dt_g(r, μ)
    if N == Inf
        return μ < 0 ? 2 / (μ * g1) : Inf
    end
    (isinteger(N) && N >= 2) || throw(ArgumentError("bias_b1: N must be an integer ≥ 2 or Inf, got $N"))
    n_avg = Int(N)
    s = 0.0
    for n in 1:n_avg-1
        s += (n_avg - n) * _dt_g(n * r, μ)
    end
    return 2s / (n_avg * (n_avg - 1) * g1)
end

"""
    bias_b2(r, μ) → Float64

Return the expected two-sample frequency variance divided by the Allan
variance at the same averaging time. For readings with dead time,
divide by this factor to get the Allan variance. At `r = 1` the factor is 1.

Pass the finite period-to-averaging-time ratio `r ≥ 0` and the Allan
variance slope `μ` or a noise label. See [Bias function parameters](@ref).

# Examples

```jldoctest
julia> using SigmaTau

julia> bias_b2(36, :RWFM)            # 100 s measured once an hour
53.5

julia> round(sqrt(bias_b2(36, :FFM)); digits=3)
1.915
```
"""
function bias_b2(r::Real, μ::Real)
    r, μ = _dt_args(:bias_b2, r, μ; zero_ok=true)
    return _dt_g(r, μ) / _dt_g(1.0, μ)
end

"""
    bias_b3(N, M, r, μ) → Float64

Return the variance ratio for dead time spread across `M` readings
versus the same dead time gathered at the end of the block.

Use integers `N ≥ 2` for the number of block averages and `M ≥ 1` for
the readings per block. Pass the finite period-to-averaging-time ratio
`r > 0` for individual readings and the Allan variance slope `μ` or a
noise label. See [Bias function parameters](@ref) and
[Closed forms of the bias functions](@ref).

# Examples

```jldoctest
julia> using SigmaTau

julia> bias_b3(2, 8, 36, :WPM)
8.0

julia> round(bias_b3(2, 4, 2, :FFM); sigdigits=4)
0.7052
```
"""
function bias_b3(N::Integer, M::Integer, r::Real, μ::Real)
    N >= 2 || throw(ArgumentError("bias_b3: N must be ≥ 2, got $N"))
    M >= 1 || throw(ArgumentError("bias_b3: M must be ≥ 1, got $M"))
    r, μ = _dt_args(:bias_b3, r, μ)
    num = den = 0.0
    for k in 1:Int(N)-1
        num += (N - k) * _dt_distributed(k, Int(M), r, μ)
        den += (N - k) * _dt_g(k * r, μ)
    end
    return num / (Float64(M)^(μ + 2) * den)
end

bias_b1(N::Real, r::Real, noise::Symbol) = bias_b1(N, r, _noise_mu(noise))
bias_b2(r::Real, noise::Symbol) = bias_b2(r, _noise_mu(noise))
bias_b3(N::Integer, M::Integer, r::Real, noise::Symbol) = bias_b3(N, M, r, _noise_mu(noise))

# ── The Allan deviation of averages taken with dead time ──────────────────

# B2(r, μ)·B3(2, m, r, μ): the two-sample variance of m-averages of frequency
# measurements with dead time between them, over the Allan variance at
# τ = m·τ₀ (TN 1318 §5; SP1065 §5.15).
_dead_time_bias(m::Int, r::Float64, μ::Float64) = bias_b2(r, μ) * bias_b3(2, m, r, μ)

# ADEV of a frequency record whose samples average over τ₀ and start every
# τ₀ + dead_time. The record summed to phase with step τ₀ gives the two-sample
# deviation of the m-averages, which `_dead_time_scaled` turns into σ_y(m·τ₀).
# The noise type cannot be identified on such a record, whose σ(τ) slope is
# not that of the noise, so it has to be stated.
function _dead_time_adev(data::FrequencyData, m_values::Vector{Int}, dead_time::Float64;
                         ci::Bool=true, overlapping::Bool=true, noise::_NoiseChoice=:auto,
                         confidence::Float64=DEFAULT_CONFIDENCE)
    noise === :auto && throw(ArgumentError(
        "adev: dead_time needs the noise type stated with noise=; it cannot be identified on a record with dead time"))
    _has_gaps(data) && throw(ArgumentError("adev: dead_time needs a record without NaN gaps"))
    res = adev(_freq_to_phase(data), m_values; ci=ci, overlapping=overlapping, noise=noise, confidence=confidence)
    return _dead_time_scaled(res, m_values, dead_time, noise)
end

# `res`, the ADEV of dead-time readings at `m_values`, over √(B2·B3) for the
# stated noise type at each τ. The interval is scaled with the deviation.
function _dead_time_scaled(res::StabilityResult, m_values::Vector{Int}, dead_time::Float64, noise::_NoiseChoice)
    r = 1 + dead_time / res.tau0
    (isfinite(r) && r > 0) || throw(ArgumentError(
        "adev: dead_time must be finite and above −tau0 = $(-res.tau0), got $dead_time"))
    noises = _stated_noises(noise, :adev, res.tau, res.tau0)
    scale = Float64[1 / sqrt(_dead_time_bias(m, r, _noise_mu(n))) for (m, n) in zip(m_values, noises)]
    return StabilityResult(:adev, res.tau, res.dev .* scale, res.noise_type, _scale_ci(res.ci, scale),
                           res.edf, res.neff, res.tau0, res.n, res.confidence)
end
