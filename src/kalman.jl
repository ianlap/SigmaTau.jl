# Single-clock Kalman filter, RTS smoother, holdover variance, innovation check, simulation, and MLE Q-tuning.

"""
Output of [`kalman_filter`](@ref) or [`kalman_smooth`](@ref): state trajectory `x`,
covariances `P`, and measurement innovations.
"""
struct KalmanResult
    "Clock state-space model."
    model::ClockModel
    "Sample times in seconds."
    t::Vector{Float64}
    "State estimates `(N, n)`: `[phase, freq, (drift), fm..., pm...]`."
    x::Matrix{Float64}
    "State covariance matrices `(n, n, N)`."
    P::Array{Float64,3}
    "Measurement innovations `ν_k` in seconds (`NaN` at gaps)."
    innovation::Vector{Float64}
    "Innovation variances `S_k` in `s²` (`NaN` at gaps)."
    innovation_var::Vector{Float64}
    "`true` after RTS smoothing."
    smoothed::Bool
    "One-step predicted states `(N, n)` retained for RTS smoothing."
    xpred::Matrix{Float64}
    "One-step predicted covariances `(n, n, N)` retained for RTS smoothing."
    Ppred::Array{Float64,3}
end

Base.show(io::IO, ::MIME"text/plain", r::KalmanResult) =
    print(io, r.smoothed ? "Smoothed " : "", "KalmanResult, ", length(r.t), " samples, ", size(r.x, 2), " states")

function _rdiv_cov(A::AbstractMatrix, B::AbstractMatrix) # diagonally equilibrated A / B
    d = sqrt.(max.(diag(B), floatmin()))
    return ((A ./ d') / (B ./ (d * d'))) ./ d'
end

function _kalman_start(z::Vector{Float64}, tau0::Float64, n::Int)
    idx = findall(isfinite, z)
    k = idx[1:min(length(idx), max(4n, 16))]
    length(k) > n || throw(ArgumentError("kalman_filter: needs more than $n finite samples"))
    t = (k .- k[1]) .* tau0
    A = Matrix{Float64}(undef, length(k), n)
    for j in 1:n
        A[:, j] .= t .^ (j - 1) ./ factorial(j - 1)
    end
    c = A \ z[k]
    s2 = max(sum(abs2, z[k] - A * c) / (length(k) - n), eps(maximum(abs, z[k]))^2)
    C = s2 .* inv(A' * A)
    Phi = [j >= i ? (-(k[1] - 1) * tau0)^(j - i) / factorial(j - i) : 0.0 for i in 1:n, j in 1:n]
    return Phi * c, 10 .* (Phi * C * Phi')
end

_markov_vars(m::ClockModel) = vcat(fill(_fm_var(m), length(_fm_taus(m))), fill(_pm_var(m), length(_pm_taus(m))))

function _model_start(z::Vector{Float64}, m::ClockModel; widen::Float64=1.0, zero_drift::Bool=false)
    np, n = _npoly(m), _nstates(m)
    xp, Pp = _kalman_start(z, m.tau0, np)
    x, P = zeros(n), zeros(n, n)
    if zero_drift && np == 3
        x[1:2], P[1:2, 1:2] = _kalman_start(z, m.tau0, 2)
        P[3, 3] = Pp[3, 3]
    else
        x[1:np] = xp
        P[1:np, 1:np] = widen .* Pp
    end
    for (j, v) in enumerate(_markov_vars(m))
        P[np + j, np + j] = v
    end
    for j in n-length(_pm_taus(m))+1:n
        P[1, 1] += P[j, j]
        P[1, j] = P[j, 1] = -P[j, j]
    end
    return x, P
end

_needs_phase(f::AbstractString) = throw(ArgumentError(
    "$f: takes a phase record; convert the frequency record first with PhaseData(y)"))

"""
    kalman_filter(data::PhaseData, m::ClockModel; x0=nothing, P0=nothing) -> KalmanResult

Joseph-form Kalman filter of `m` on `data` (`NaN` gaps skip the measurement update).

- `x0=nothing`: initial state vector of length `n` (default polynomial fit on leading samples).
- `P0=nothing`: initial `(n, n)` state covariance (default widened fit covariance + Markov variances).
"""
function kalman_filter(data::PhaseData, m::ClockModel;
                       x0::Union{AbstractVector,Nothing}=nothing,
                       P0::Union{AbstractMatrix,Nothing}=nothing)
    isapprox(data.tau0, m.tau0; rtol=1e-9) || throw(ArgumentError(
        "kalman_filter: record τ₀ = $(data.tau0) s but the model's is $(m.tau0) s"))
    _noiseless(m) && throw(ArgumentError(
        "kalman_filter: the clock model has no noise, so the filter cannot weigh a reading"))
    z = Float64.(data.x)
    N, n = length(z), _nstates(m)
    xs, Ps0 = (x0 === nothing || P0 === nothing) ? _model_start(z, m) : (x0, P0)
    xhat = Float64.(x0 === nothing ? xs : x0)
    P = Float64.(P0 === nothing ? Ps0 : P0)
    size(P) == (n, n) && length(xhat) == n || throw(ArgumentError("kalman_filter: x0 and P0 must have $n states"))
    Phi, Q = state_transition(m, m.tau0), process_noise(m, m.tau0)
    h, R = _reading_row(m), _reading_var(m)
    X, Xp = zeros(N, n), zeros(N, n)
    Ps, Pps = zeros(n, n, N), zeros(n, n, N)
    innov, S = fill(NaN, N), fill(NaN, N)
    for k in 1:N
        if k > 1
            xhat = Phi * xhat
            P = Phi * P * Phi' + Q
        end
        Xp[k, :] = xhat
        Pps[:, :, k] = P
        if isfinite(z[k])
            Ph = P * h
            S[k] = h' * Ph + R
            innov[k] = z[k] - h' * xhat
            K = Ph ./ S[k]
            xhat = xhat .+ K .* innov[k]
            IKH = Matrix{Float64}(I, n, n) .- K * h'
            P = IKH * P * IKH' .+ R .* (K * K')
            P = (P + P') ./ 2
        end
        X[k, :] = xhat
        Ps[:, :, k] = P
    end
    return KalmanResult(m, collect((0:N-1) .* m.tau0), X, Ps, innov, S, false, Xp, Pps)
end

kalman_filter(::FrequencyData, ::ClockModel; kw...) = _needs_phase("kalman_filter")

"""
    kalman_smooth(kf::KalmanResult) -> KalmanResult

Rauch-Tung-Striebel fixed-interval smoother over a filtered `KalmanResult`.
"""
function kalman_smooth(kf::KalmanResult)
    kf.smoothed && throw(ArgumentError("kalman_smooth: the result is already smoothed"))
    X, P = copy(kf.x), copy(kf.P)
    Phi = state_transition(kf.model, kf.model.tau0)
    for k in size(X, 1)-1:-1:1
        C = _rdiv_cov(kf.P[:, :, k] * Phi', kf.Ppred[:, :, k + 1])
        X[k, :] = kf.x[k, :] .+ C * (X[k + 1, :] .- kf.xpred[k + 1, :])
        Pk = kf.P[:, :, k] .+ C * (P[:, :, k + 1] .- kf.Ppred[:, :, k + 1]) * C'
        P[:, :, k] = (Pk + Pk') ./ 2
    end
    return KalmanResult(kf.model, kf.t, X, P, kf.innovation, kf.innovation_var, true, kf.xpred, kf.Ppred)
end

"""
    holdover_error(kf::KalmanResult, tau) -> Vector{Float64}

Model-predicted holdover phase std `sqrt((Φ(τ) P Φ(τ)' + Q(τ))[1, 1])` in s at horizons `tau` in s.
"""
function holdover_error(kf::KalmanResult, tau::AbstractVector{<:Real})
    P = kf.P[:, :, end]
    return map(tau) do t
        Phi = state_transition(kf.model, t)
        sqrt((Phi * P * Phi' + process_noise(kf.model, t))[1, 1])
    end
end

"""
    innovation_check(kf::KalmanResult; confidence=0.95) -> NamedTuple

Test normalized innovations `e_k = ν_k / sqrt(S_k)` for unit variance (χ² NIS) and whiteness
(lag-1 ACF band `± z_{1-α/2} / sqrt(n)`, [NIST/SEMATECH e-Handbook, §1.3.3.1](@cite guthrie-2020-nist-ehandbook)).

- `confidence=0.95`: two-sided confidence level for the NIS and ACF bounds.
"""
function innovation_check(kf::KalmanResult; confidence::Real=0.95)
    keep = findall(isfinite, kf.innovation)
    e = kf.innovation[keep] ./ sqrt.(kf.innovation_var[keep])
    n = length(e)
    n > 2 || throw(ArgumentError("innovation_check: needs more than two innovations"))
    chi2 = Chisq(n)
    alpha = (1 - confidence) / 2
    bounds = (quantile(chi2, alpha) / n, quantile(chi2, 1 - alpha) / n)
    nis = sum(abs2, e) / n
    ec = e .- sum(e) / n
    acf_val = sum(ec[1:end-1] .* ec[2:end]) / sum(abs2, ec)
    bound = quantile(Normal(), 1 - alpha) / sqrt(n)
    return (nis=nis, nis_bounds=bounds, acf=acf_val, acf_bound=bound,
            ok=bounds[1] <= nis <= bounds[2] && abs(acf_val) <= bound)
end

function _psd_sqrt(Q::AbstractMatrix)
    F = eigen(Symmetric(Q))
    return F.vectors * Diagonal(sqrt.(max.(F.values, 0.0)))
end

"""
    simulate_clock(m::ClockModel, N; rng=nothing) -> Tuple{PhaseData{Float64}, Matrix{Float64}}

Simulate `N` samples from `m::ClockModel`; returns `(PhaseData, true_states)`.

- `rng=nothing`: optional random number generator.
"""
function simulate_clock(m::ClockModel, N::Int; rng=nothing)
    N >= 1 || throw(ArgumentError("simulate_clock: N must be ≥ 1, got $N"))
    np, n = _npoly(m), _nstates(m)
    Phi, Q = state_transition(m, m.tau0), process_noise(m, m.tau0)
    L = _psd_sqrt(Q)
    draw(k) = rng === nothing ? randn(k) : randn(rng, k)
    X = zeros(N, n)
    n > np && (X[1, np+1:n] = sqrt.(_markov_vars(m)) .* draw(n - np))
    for k in 2:N
        X[k, :] = Phi * X[k - 1, :] .+ L * draw(n)
    end
    z = X * _reading_row(m) .+ sqrt(_reading_var(m)) .* draw(N)
    return PhaseData(z, m.tau0), X
end

"""
    prediction_error(kf::KalmanResult, data::PhaseData, horizons; burnin=0) -> Vector{Float64}

RMS reading prediction error in s of filtered `kf` on `data` at sample `horizons`.

- `burnin=0`: leading samples skipped before accumulating prediction errors.
"""
function prediction_error(kf::KalmanResult, data::PhaseData, horizons::AbstractVector{<:Integer}; burnin::Integer=0)
    z, X, n = data.x, kf.x, size(kf.x, 2)
    return map(horizons) do h
        w = state_transition(kf.model, h * kf.model.tau0)' * _reading_row(kf.model)
        s, n_pairs = 0.0, 0
        for k in burnin+1:length(z)-h
            isfinite(z[k + h]) && isfinite(z[k]) || continue
            s += abs2(z[k + h] - sum(X[k, j] * w[j] for j in 1:n))
            n_pairs += 1
        end
        n_pairs > 0 || throw(ArgumentError("prediction_error: no readings $h samples past the burn-in"))
        sqrt(s / n_pairs)
    end
end

prediction_error(::KalmanResult, ::FrequencyData, ::AbstractVector{<:Integer}; kw...) =
    _needs_phase("prediction_error")

"""
    tune_q(data::PhaseData, m::ClockModel; burnin=length(data.x)÷10, maxiter=300) -> NamedTuple

Retune `(q1, q2)` of `m` on `data` by minimizing Gaussian innovation NLL via Nelder-Mead;
returns `(model, cost, converged, evaluations)`.

- `burnin=length(data.x)÷10`: leading innovations excluded from the likelihood.
- `maxiter=300`: maximum Nelder-Mead iterations.
"""
function tune_q(data::PhaseData, m::ClockModel; burnin::Integer=length(data.x) ÷ 10, maxiter::Integer=300)
    m.q1 > 0 && m.q2 > 0 || throw(ArgumentError("tune_q: needs a model with q1 > 0 and q2 > 0 to start from"))
    length(data.x) > burnin || throw(ArgumentError("tune_q: the burn-in leaves no readings"))
    maxiter >= 1 || throw(ArgumentError("tune_q: maxiter must be at least 1, got $maxiter"))
    build(theta) = _with(m; q1=exp(theta[1]), q2=exp(theta[2]))
    function cost(theta)
        kf = kalman_filter(data, build(theta))
        s, n = 0.0, 0
        for k in burnin+1:length(data.x)
            nu, S = kf.innovation[k], kf.innovation_var[k]
            (isfinite(nu) && S > 0) || continue
            s += log(S) + nu^2 / S
            n += 1
        end
        return n == 0 ? Inf : s
    end
    theta, c, converged, evaluations = _nelder_mead(cost, [log(m.q1), log(m.q2)]; maxiter)
    return (model=build(theta), cost=c, converged=converged, evaluations=evaluations)
end

tune_q(::FrequencyData, ::ClockModel; kw...) = _needs_phase("tune_q")

function _nelder_mead(f, x0::Vector{Float64}; step=1.0, maxiter=300, ftol=1e-3, xtol=1e-3)
    n = length(x0)
    P = [copy(x0) for _ in 1:n+1]
    for i in 1:n
        P[i + 1][i] += step
    end
    F = f.(P)
    evals, converged = n + 1, false
    for _ in 1:maxiter
        o = sortperm(F)
        P, F = P[o], F[o]
        if F[end] - F[1] < ftol && maximum(maximum(abs, P[i] - P[1]) for i in 2:n+1) < xtol
            converged = true
            break
        end
        c = sum(P[1:n]) / n
        xr = c + (c - P[end])
        fr = f(xr)
        evals += 1
        if fr < F[1]
            xe = c + 2 * (c - P[end])
            fe = f(xe)
            evals += 1
            P[end], F[end] = fe < fr ? (xe, fe) : (xr, fr)
        elseif fr < F[n]
            P[end], F[end] = xr, fr
        else
            xc = fr < F[end] ? c + (xr - c) / 2 : c + (P[end] - c) / 2
            fc = f(xc)
            evals += 1
            if fc < min(fr, F[end])
                P[end], F[end] = xc, fc
            else
                for i in 2:n+1
                    P[i] = P[1] + (P[i] - P[1]) / 2
                    F[i] = f(P[i])
                    evals += 1
                end
            end
        end
    end
    i = argmin(F)
    return P[i], F[i], converged, evals
end
