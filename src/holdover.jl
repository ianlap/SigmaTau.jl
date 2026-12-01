# Holdover error testing on phase records (LSQ polynomial or Kalman filter) and exact power-law prediction.

"""
Measured holdover error statistics (`rms`, `quantile`, `worst`, `mean`, `n`, optional `claimed`)
at holdover times `tau` in s.
"""
struct HoldoverResult
    "Holdover times `τ` in seconds."
    tau::Vector{Float64}
    "RMS time error in seconds."
    rms::Vector{Float64}
    "`|error|` quantile at `confidence` in seconds."
    quantile::Vector{Float64}
    "Maximum `|error|` across trials in seconds."
    worst::Vector{Float64}
    "Mean signed error in seconds."
    mean::Vector{Float64}
    "Number of trials at each `τ`."
    n::Vector{Int}
    "Kalman-predicted RMS error in seconds (empty for LSQ fits)."
    claimed::Vector{Float64}
    "Fixed training window in seconds (`NaN` if `grow > 0`)."
    train::Float64
    "Training window multiple of `τ` (`0` if fixed)."
    grow::Int
    "`true` for quadratic fit or drift state."
    drift::Bool
    "`true` when trials are anchored at the last training reading."
    anchor::Bool
    "Quantile confidence level."
    confidence::Float64
    "Time error limit in seconds (`NaN` if none)."
    limit::Float64
    "Holdover time in seconds where `quantile` reaches `limit`."
    time_to_limit::Float64
end

_show_train(h) = h.grow > 0 ? "$(h.grow) τ" : _show4g(h.train) * " s"

Base.show(io::IO, h::HoldoverResult) =
    print(io, "HoldoverResult(", length(h.tau), " pts, τ∈[", _show4g(h.tau[1]), ", ",
          _show4g(h.tau[end]), "] s, trained on ", _show_train(h), ")")

function Base.show(io::IO, ::MIME"text/plain", h::HoldoverResult)
    show(io, h)
    isnan(h.limit) || print(io, "\n  ", _show4g(h.limit), " s reached after ", _show4g(h.time_to_limit), " s")
    kalman = !isempty(h.claimed)
    @printf(io, "\n  %10s  %10s  %10s  %10s  %8s", "tau", "rms", "p" * _show4g(100h.confidence), "worst", "n")
    kalman && @printf(io, "  %10s", "claimed")
    for i in eachindex(h.tau)
        @printf(io, "\n  %10.4g  %10.4g  %10.4g  %10.4g  %8d", h.tau[i], h.rms[i], h.quantile[i], h.worst[i], h.n[i])
        kalman && @printf(io, "  %10.4g", h.claimed[i])
    end
end

function _window_moments!(T::Vector{Float64}, v::Vector{Float64}, s::Int, n::Int)
    fill!(T, 0.0)
    for i in 0:n-1, j in eachindex(T)
        T[j] += (-float(i))^(j - 1) * v[s - i]
    end
    return T
end

function _slide_moments!(T::Vector{Float64}, v::Vector{Float64}, s::Int, n::Int)
    for j in length(T)-1:-1:0
        t = 0.0
        for l in 0:j
            t += binomial(j, l) * (-1.0)^(j - l) * T[l + 1]
        end
        T[j + 1] = t - (-float(n))^j * v[s - n]
    end
    T[1] += v[s]
    return T
end

function _sliding_fits(x::Vector{Float64}, n::Int, d::Int)
    N = length(x)
    w = Float64.(isfinite.(x))
    v = ifelse.(isfinite.(x), x, 0.0)
    W, Z = zeros(2d + 1), zeros(d + 1)
    scale = float(n) .^ (0:d)
    A, C = zeros(d + 1, d + 1), fill(NaN, N - n, d + 1)
    for s in n:N-1
        if (s - n) % n == 0 # periodic exact rebuild prevents roundoff drift
            _window_moments!(W, w, s, n)
            _window_moments!(Z, v, s, n)
        else
            _slide_moments!(W, w, s, n)
            _slide_moments!(Z, v, s, n)
        end
        2W[1] >= n && W[1] > d || continue
        for j in 0:d, l in 0:d
            A[j + 1, l + 1] = W[j + l + 1] / (scale[j + 1] * scale[l + 1])
        end
        C[s - n + 1, :] = (_sym_inv(A) * (Z ./ scale)) ./ scale
    end
    return C
end

function _time_to_limit(tau::Vector{Float64}, q::Vector{Float64}, limit::Real)
    i = findfirst(>=(limit), q)
    i === nothing && return Inf
    i == 1 && return 0.0
    q[i - 1] > 0 || return tau[i]
    return tau[i - 1] * (tau[i] / tau[i - 1])^(log(limit / q[i - 1]) / log(q[i] / q[i - 1]))
end

function _holdover_grow(train, grow, d::Int)
    grow === nothing && return 0
    train === nothing || throw(ArgumentError("holdover: give `train` or `grow`, not both"))
    grow > d || throw(ArgumentError(
        "holdover: grow = $grow leaves a fit of $(d + 1) terms too few samples; use $(d + 1) or more"))
    return Int(grow)
end

function _whole_samples(t::Real, tau0::Float64, what::String)
    k = round(Int, t / tau0)
    k >= 1 && isapprox(k * tau0, t; rtol=1e-9) && return k
    throw(ArgumentError("holdover: $what = $t is not a whole multiple of tau0 = $tau0"))
end

function _holdover_steps(tau, tau0::Float64, top::Int, room::Int)
    hs = tau === nothing ? _grid(Octave, top) : [_whole_samples(t, tau0, "tau") for t in tau]
    !isempty(hs) && issorted(hs) && hs[end] <= room || throw(ArgumentError(
        "holdover: tau must rise and stay within the $(room * tau0) s the record has past the training stretch"))
    return hs
end

function _trial_stats!(e::Vector{Float64}, confidence::Real, tau::Float64)
    isempty(e) && throw(ArgumentError("holdover: gaps leave no trial at tau = $tau"))
    mu, rms = sum(e) / length(e), sqrt(sum(abs2, e) / length(e))
    e .= abs.(e)
    return rms, quantile(e, confidence), maximum(e), mu, length(e)
end

_limit(tau, q, limit) = limit === nothing ? (NaN, NaN) : (Float64(limit), _time_to_limit(tau, q, limit))

"""
    holdover(data::PhaseData; train=nothing, grow=nothing, tau=nothing, drift=false,
             anchor=true, limit=nothing, confidence=0.95) -> HoldoverResult

Sliding-window holdover test on `PhaseData` using polynomial fits; `NaN` gaps are skipped where
training or endpoint readings are missing.

- `train=nothing`: fixed training window in s (default `N ÷ 4` samples).
- `grow=nothing`: training window as a multiple of `tau` (mutually exclusive with `train`).
- `tau=nothing`: holdover times in s (default octave grid).
- `drift=false`: fit a quadratic (frequency + drift) instead of a line.
- `anchor=true`: anchor each prediction at the last training reading.
- `limit=nothing`: time error limit in s for computing `time_to_limit`.
- `confidence=0.95`: quantile level in `(0, 1)`.
"""
function holdover(data::PhaseData; train::Union{Real,Nothing}=nothing, grow::Union{Integer,Nothing}=nothing,
                  tau::Union{AbstractVector{<:Real},Nothing}=nothing, drift::Bool=false,
                  anchor::Bool=true, limit::Union{Real,Nothing}=nothing, confidence::Real=0.95)
    0 < confidence < 1 || throw(ArgumentError("holdover: confidence must be between 0 and 1, got $confidence"))
    tau0, d = data.tau0, drift ? 2 : 1
    x = _detrend_core!(Float64.(data.x), drift ? :quadratic : :linear) # invariant to degree-d trend
    N = length(x)
    k = _holdover_grow(train, grow, d)
    n = k > 0 ? 0 : train === nothing ? N ÷ 4 : _whole_samples(train, tau0, "train")
    k > 0 || d + 1 < n < N || throw(ArgumentError(
        "holdover: a training stretch of $n samples does not fit a record of $N with $(d + 1) terms"))
    top = k > 0 ? N ÷ (k + 1) : N - n
    hs = tau !== nothing ? [_whole_samples(t, tau0, "tau") for t in tau] :
         _grid(Octave, k > 0 ? top ÷ 2 : min(n, top ÷ 2))
    !isempty(hs) && issorted(hs) && hs[end] <= top || throw(ArgumentError(
        "holdover: tau must rise and stay within the $(top * tau0) s the record has past the training stretch"))
    C = k > 0 ? zeros(0, 0) : _sliding_fits(x, n, d)
    rms, q, worst, mu = zeros(length(hs)), zeros(length(hs)), zeros(length(hs)), zeros(length(hs))
    cnt, errs = zeros(Int, length(hs)), Float64[]
    for (i, h) in enumerate(hs)
        if k > 0
            n = k * h
            C = _sliding_fits(x, n, d)
        end
        empty!(errs)
        for s in n:N-h
            c = view(C, s - n + 1, :)
            y = x[s + h] - (anchor ? x[s] - c[1] : 0.0) - evalpoly(float(h), c)
            isfinite(y) && push!(errs, y)
        end
        rms[i], q[i], worst[i], mu[i], cnt[i] = _trial_stats!(errs, confidence, h * tau0)
    end
    taus = hs .* tau0
    return HoldoverResult(taus, rms, q, worst, mu, cnt, Float64[], k > 0 ? NaN : n * tau0, k,
                          drift, anchor, Float64(confidence), _limit(taus, q, limit)...)
end

holdover(::FrequencyData; kw...) = _needs_phase("holdover")

"""
    holdover(data::PhaseData, m::ClockModel; train=nothing, tau=nothing,
             limit=nothing, confidence=0.95) -> HoldoverResult

Empirical holdover test using a Kalman predictor (`m::ClockModel`), populating `claimed` with
the filter's predicted RMS error in s.

- `train=nothing`: burn-in window in s before trials begin (default `N ÷ 4` samples).
- `tau=nothing`: holdover times in s (default octave grid).
- `limit=nothing`: time error limit in s for computing `time_to_limit`.
- `confidence=0.95`: quantile level in `(0, 1)`.
"""
function holdover(data::PhaseData, m::ClockModel; train::Union{Real,Nothing}=nothing,
                  tau::Union{AbstractVector{<:Real},Nothing}=nothing,
                  limit::Union{Real,Nothing}=nothing, confidence::Real=0.95)
    0 < confidence < 1 || throw(ArgumentError("holdover: confidence must be between 0 and 1, got $confidence"))
    max(m.R, m.q1, m.q2, m.q3, m.flicker_fm, m.flicker_pm) > 0 || throw(ArgumentError(
        "holdover: the clock model has no noise, so its filter cannot weigh a reading"))
    kf, c = kalman_filter(data, m), _reading_row(m)
    z, tau0 = Float64.(data.x), m.tau0
    N = length(z)
    b = train === nothing ? N ÷ 4 : _whole_samples(train, tau0, "train")
    b < N || throw(ArgumentError("holdover: a training stretch of $b samples does not fit a record of $N"))
    hs = _holdover_steps(tau, tau0, (N - b) ÷ 2, N - b)
    rms, q, worst, mu = zeros(length(hs)), zeros(length(hs)), zeros(length(hs)), zeros(length(hs))
    cnt, claimed, errs = zeros(Int, length(hs)), zeros(length(hs)), Float64[]
    for (i, h) in enumerate(hs)
        phi = state_transition(m, h * tau0)' * c
        empty!(errs)
        var_sum = 0.0
        for k in b:N-h
            isfinite(z[k]) && isfinite(z[k + h]) || continue
            push!(errs, z[k + h] - dot(phi, view(kf.x, k, :)))
            var_sum += dot(phi, view(kf.P, :, :, k), phi)
        end
        rms[i], q[i], worst[i], mu[i], cnt[i] = _trial_stats!(errs, confidence, h * tau0)
        claimed[i] = sqrt(var_sum / cnt[i] + dot(c, process_noise(m, h * tau0), c) + _reading_var(m))
    end
    taus = hs .* tau0
    return HoldoverResult(taus, rms, q, worst, mu, cnt, claimed, b * tau0, 0, m.drift, false,
                          Float64(confidence), _limit(taus, q, limit)...)
end

holdover(::FrequencyData, ::ClockModel; kw...) = _needs_phase("holdover")

function _holdover_weights(n::Int, h::Int, d::Int, anchor::Bool)
    u = collect(1-n:0) ./ n
    A = zeros(d + 1, d + 1)
    for j in 0:d, l in 0:d
        A[j + 1, l + 1] = sum(k -> k^(j + l), u)
    end
    Ainv, w = _sym_inv(A), zeros(n + h)
    for j in (anchor ? 1 : 0):d, l in 0:d
        w[1:n] .-= (h / n)^j * Ainv[j + 1, l + 1] .* u .^ l
    end
    anchor && (w[n] -= 1)
    w[n + h] += 1
    return w
end

function _flicker_form(a::Vector{Float64})
    L = length(a)
    F = rfft(vcat(a, zeros(nextpow(2, 2L) - L)))
    r = irfft(abs2.(F), 2 * (length(F) - 1))
    return r[1] + 2 * sum(r[m + 1] / (1 - 4.0 * m^2) for m in 1:L-1)
end

function _holdover_var(w::Vector{Float64}, alpha::Int, tau0::Float64)
    p = (3 - alpha) ÷ 2
    a = w
    for _ in 1:p
        a = cumsum(a)
    end
    form = iseven(alpha) ? π / 2 * sum(abs2, a) : _flicker_form(a)
    return tau0^2 * 4.0^(p - 1) / (π * tau0)^(alpha + 1) * form
end

"""
Exact power-law holdover prediction: `sigma` in s, Gaussian `quantile` in s, and per-component
variance `budget` of shape `(n_tau, n_alpha)`.
"""
struct HoldoverPrediction
    "Holdover times `τ` in seconds."
    tau::Vector{Float64}
    "Predicted RMS time error in seconds."
    sigma::Vector{Float64}
    "Gaussian `|error|` quantile at `confidence` in seconds."
    quantile::Vector{Float64}
    "Noise exponents `α`, descending."
    alphas::Vector{Int}
    "Per-component variance budget `(n_tau, n_alpha)` in `s²`."
    budget::Matrix{Float64}
    "Fixed training window in seconds (`NaN` if `grow > 0`)."
    train::Float64
    "Training window multiple of `τ` (`0` if fixed)."
    grow::Int
    "`true` for quadratic fit."
    drift::Bool
    "`true` when anchored at the last training reading."
    anchor::Bool
    "Quantile confidence level."
    confidence::Float64
    "Time error limit in seconds (`NaN` if none)."
    limit::Float64
    "Holdover time in seconds where `quantile` reaches `limit`."
    time_to_limit::Float64
end

Base.show(io::IO, h::HoldoverPrediction) =
    print(io, "HoldoverPrediction(", length(h.tau), " pts, τ∈[", _show4g(h.tau[1]), ", ",
          _show4g(h.tau[end]), "] s, trained on ", _show_train(h), ")")

function Base.show(io::IO, ::MIME"text/plain", h::HoldoverPrediction)
    show(io, h)
    isnan(h.limit) || print(io, "\n  ", _show4g(h.limit), " s reached after ", _show4g(h.time_to_limit), " s")
    @printf(io, "\n  %10s  %10s  %10s", "tau", "sigma", "p" * _show4g(100h.confidence))
    for alpha in h.alphas
        @printf(io, "  %10s", _noise_symbol(alpha))
    end
    for i in eachindex(h.tau)
        @printf(io, "\n  %10.4g  %10.4g  %10.4g", h.tau[i], h.sigma[i], h.quantile[i])
        for j in eachindex(h.alphas)
            @printf(io, "  %10.4g", sqrt(h.budget[i, j]))
        end
    end
end

"""
    holdover(model; train=nothing, grow=nothing, tau=nothing, tau0=_powerlaw_tau0(model),
             drift=false, anchor=true, limit=nothing, confidence=0.95) -> HoldoverPrediction

Exact holdover error prediction from a power-law `model` (`PowerLawFit`, `NoiseFit`, `ClockModel`, or `Dict`).

- `train=nothing`, `grow=nothing`: fixed training window in s or multiple of `tau` (pass one).
- `tau=nothing`: holdover times in s (required with `grow`, default octave grid with `train`).
- `tau0`: sample interval in s (inferred from `model` when available).
- `drift=false`: quadratic instead of linear extrapolation.
- `anchor=true`: anchor prediction at the last training reading.
- `limit=nothing`: time error limit in s for computing `time_to_limit`.
- `confidence=0.95`: Gaussian quantile level in `(0, 1)`.
"""
function holdover(model; train::Union{Real,Nothing}=nothing, grow::Union{Integer,Nothing}=nothing,
                  tau::Union{AbstractVector{<:Real},Nothing}=nothing, tau0::Real=_powerlaw_tau0(model),
                  drift::Bool=false, anchor::Bool=true, limit::Union{Real,Nothing}=nothing, confidence::Real=0.95)
    0 < confidence < 1 || throw(ArgumentError("holdover: confidence must be between 0 and 1, got $confidence"))
    t0, d = Float64(tau0), drift ? 2 : 1
    isfinite(t0) && t0 > 0 || throw(ArgumentError("holdover: pass `tau0`, the sample interval in seconds"))
    hd = _powerlaw_h(model)
    alphas = reverse!(sort!(collect(keys(hd))))
    all(a -> -2d <= a <= 2, alphas) || throw(ArgumentError(
        "holdover: α outside $(-2d)…2 has no finite error under a " * (drift ? "parabola" : "line; use drift = true")))
    k = _holdover_grow(train, grow, d)
    k > 0 || train !== nothing || throw(ArgumentError("holdover: pass `train` or `grow`"))
    n = k > 0 ? 0 : _whole_samples(train, t0, "train")
    k > 0 || n > d + 1 || throw(ArgumentError("holdover: a training stretch of $n samples cannot hold $(d + 1) terms"))
    k > 0 && tau === nothing && throw(ArgumentError("holdover: pass `tau` with `grow`"))
    hs = tau === nothing ? _grid(Octave, n) : [_whole_samples(t, t0, "tau") for t in tau]
    !isempty(hs) && issorted(hs) || throw(ArgumentError("holdover: tau must rise"))
    budget = zeros(length(hs), length(alphas))
    for (i, h) in enumerate(hs)
        w = _holdover_weights(k > 0 ? k * h : n, h, d, anchor)
        for (j, alpha) in enumerate(alphas)
            budget[i, j] = hd[alpha] * _holdover_var(w, alpha, t0)
        end
    end
    sigma = sqrt.(vec(sum(budget; dims=2)))
    taus = hs .* t0
    q = quantile(Normal(), (1 + confidence) / 2) .* sigma
    return HoldoverPrediction(taus, sigma, q, alphas, budget, k > 0 ? NaN : n * t0, k, drift, anchor,
                              Float64(confidence), _limit(taus, q, limit)...)
end
