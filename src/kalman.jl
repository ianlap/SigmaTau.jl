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

function _kalman_start(z::Vector{Float64}, tau0::Float64, n::Int)
    cap = max(4n, 16)
    k = Int[]
    sizehint!(k, cap)
    @inbounds for i in eachindex(z)
        if isfinite(z[i])
            push!(k, i)
            length(k) == cap && break
        end
    end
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

_markov_vars(m::ClockModel) = vcat(fill(_fm_var(m), _band_len(m.fm_band)), fill(_pm_var(m), _band_len(m.pm_band)))

function _model_start(z::Vector{Float64}, m::ClockModel; widen::Float64=1.0, zero_drift::Bool=false)
    np, n = _npoly(m), _nstates(m)
    xp, Pp = _kalman_start(z, m.tau0, np)
    x, P = zeros(n), zeros(n, n)
    if zero_drift && np == 3
        x2, P2 = _kalman_start(z, m.tau0, 2)
        x[1:2] = x2
        P[1:2, 1:2] = widen .* P2
        P[3, 3] = widen * Pp[3, 3]
    else
        x[1:np] = xp
        P[1:np, 1:np] = widen .* Pp
    end
    n_fm, n_pm = _band_len(m.fm_band), _band_len(m.pm_band)
    fm_v, pm_v = _fm_var(m), _pm_var(m)
    for j in 1:n_fm
        P[np + j, np + j] = fm_v
    end
    for j in np+n_fm+1:n
        P[j, j] = pm_v
        P[1, 1] += pm_v
        P[1, j] = P[j, 1] = -pm_v # reading z = x_1 + sum(pm) -> Cov(x_1, pm_j) = -pm_v
    end
    return x, P
end

_needs_phase(f::AbstractString) = throw(ArgumentError(
    "$f: takes a phase record; convert the frequency record first with PhaseData(y)"))

function _kalman_predict!(xhat::Vector{Float64}, P::Matrix{Float64}, Phi::Matrix{Float64}, Q::Matrix{Float64},
                         x_buf::Vector{Float64}, Ppred_buf::Matrix{Float64}, tmp::Matrix{Float64})
    n = length(xhat)
    @inbounds for i in 1:n
        s = 0.0
        for j in 1:n
            s += Phi[i, j] * xhat[j]
        end
        x_buf[i] = s
    end
    copyto!(xhat, x_buf)
    fill!(tmp, 0.0)
    @inbounds for j in 1:n, l in 1:n
        plj = P[l, j]
        for i in 1:n
            tmp[i, j] += Phi[i, l] * plj
        end
    end
    copyto!(Ppred_buf, Q) # Φ P Φ' + Q
    @inbounds for l in 1:n, j in 1:n
        pjl = Phi[j, l]
        pjl == 0.0 && continue
        for i in 1:n
            Ppred_buf[i, j] += tmp[i, l] * pjl
        end
    end
    copyto!(P, Ppred_buf)
    return nothing
end

function _kalman_update!(xhat::Vector{Float64}, P::Matrix{Float64}, zk::Float64, h::Vector{Float64}, R::Float64,
                         Ph::Vector{Float64}, K::Vector{Float64}, IKH::Matrix{Float64},
                         Ppred_buf::Matrix{Float64}, tmp::Matrix{Float64})
    n = length(xhat)
    fill!(Ph, 0.0)
    @inbounds for j in 1:n
        hj = h[j]
        hj == 0.0 && continue
        for i in 1:n
            Ph[i] += P[i, j] * hj
        end
    end
    Sk = R
    hx = 0.0
    @inbounds for i in 1:n
        hi = h[i]
        Sk += hi * Ph[i]
        hx += hi * xhat[i]
    end
    nu = zk - hx
    @inbounds for i in 1:n
        ki = Ph[i] / Sk
        K[i] = ki
        xhat[i] += ki * nu
    end
    @inbounds for j in 1:n # Joseph form (I - K h) P (I - K h)' + K R K' preserves symmetry & PSD
        hj = h[j]
        for i in 1:n
            IKH[i, j] = (i == j ? 1.0 : 0.0) - K[i] * hj
        end
    end
    fill!(tmp, 0.0)
    @inbounds for j in 1:n, l in 1:n
        plj = P[l, j]
        for i in 1:n
            tmp[i, j] += IKH[i, l] * plj
        end
    end
    @inbounds for j in 1:n
        rkj = R * K[j]
        for i in 1:n
            Ppred_buf[i, j] = rkj * K[i]
        end
    end
    @inbounds for l in 1:n, j in 1:n
        ikjl = IKH[j, l]
        for i in 1:n
            Ppred_buf[i, j] += tmp[i, l] * ikjl
        end
    end
    @inbounds for j in 1:n, i in 1:j
        v = 0.5 * (Ppred_buf[i, j] + Ppred_buf[j, i])
        P[i, j] = v
        P[j, i] = v
    end
    return nu, Sk
end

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
    xhat = Vector{Float64}(x0 === nothing ? xs : x0)
    P = Matrix{Float64}(P0 === nothing ? Ps0 : P0)
    size(P) == (n, n) && length(xhat) == n || throw(ArgumentError("kalman_filter: x0 and P0 must have $n states"))
    Phi, Q = state_transition(m, m.tau0), process_noise(m, m.tau0)
    h, R = _reading_row(m), _reading_var(m)
    X, Xp = Matrix{Float64}(undef, N, n), Matrix{Float64}(undef, N, n)
    Ps, Pps = Array{Float64,3}(undef, n, n, N), Array{Float64,3}(undef, n, n, N)
    innov, S = fill(NaN, N), fill(NaN, N)
    x_buf = Vector{Float64}(undef, n)
    Ph = Vector{Float64}(undef, n)
    K = Vector{Float64}(undef, n)
    Ppred_buf = Matrix{Float64}(undef, n, n)
    tmp = Matrix{Float64}(undef, n, n)
    IKH = Matrix{Float64}(undef, n, n)
    @inbounds for k in 1:N
        k > 1 && _kalman_predict!(xhat, P, Phi, Q, x_buf, Ppred_buf, tmp)
        for i in 1:n
            Xp[k, i] = xhat[i]
        end
        for j in 1:n, i in 1:n
            Pps[i, j, k] = P[i, j]
        end
        if isfinite(z[k])
            innov[k], S[k] = _kalman_update!(xhat, P, z[k], h, R, Ph, K, IKH, Ppred_buf, tmp)
        end
        for i in 1:n
            X[k, i] = xhat[i]
        end
        for j in 1:n, i in 1:n
            Ps[i, j, k] = P[i, j]
        end
    end
    return KalmanResult(m, collect((0:N-1) .* m.tau0), X, Ps, innov, S, false, Xp, Pps)
end

kalman_filter(::FrequencyData, ::ClockModel; kw...) = _needs_phase("kalman_filter")

function _kalman_states(data::PhaseData, m::ClockModel) # state-only Kalman filter for steering replay
    isapprox(data.tau0, m.tau0; rtol=1e-9) || throw(ArgumentError(
        "kalman_filter: record τ₀ = $(data.tau0) s but the model's is $(m.tau0) s"))
    _noiseless(m) && throw(ArgumentError(
        "kalman_filter: the clock model has no noise, so the filter cannot weigh a reading"))
    z = Float64.(data.x)
    N, n = length(z), _nstates(m)
    xhat, P = _model_start(z, m)
    Phi, Q = state_transition(m, m.tau0), process_noise(m, m.tau0)
    h, R = _reading_row(m), _reading_var(m)
    X = Matrix{Float64}(undef, N, n)
    x_buf, Ph, K = Vector{Float64}(undef, n), Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    Ppred_buf, tmp, IKH = Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, n)
    @inbounds for k in 1:N
        k > 1 && _kalman_predict!(xhat, P, Phi, Q, x_buf, Ppred_buf, tmp)
        isfinite(z[k]) && _kalman_update!(xhat, P, z[k], h, R, Ph, K, IKH, Ppred_buf, tmp)
        for i in 1:n
            X[k, i] = xhat[i]
        end
    end
    return X
end

"""
    kalman_smooth(kf::KalmanResult) -> KalmanResult

Rauch-Tung-Striebel fixed-interval smoother over a filtered `KalmanResult`.
"""
function kalman_smooth(kf::KalmanResult)
    kf.smoothed && throw(ArgumentError("kalman_smooth: the result is already smoothed"))
    X, P = copy(kf.x), copy(kf.P)
    Phi = state_transition(kf.model, kf.model.tau0)
    N, n = size(X)
    A_buf = Matrix{Float64}(undef, n, n)
    B_buf = Matrix{Float64}(undef, n, n)
    d = Vector{Float64}(undef, n)
    dx = Vector{Float64}(undef, n)
    dP = Matrix{Float64}(undef, n, n)
    tmp = Matrix{Float64}(undef, n, n)
    Pk = Matrix{Float64}(undef, n, n)
    for k in N-1:-1:1
        P_kf = view(kf.P, :, :, k)
        Pp_next = view(kf.Ppred, :, :, k + 1)
        fill!(A_buf, 0.0) # RTS smoother gain C_k = P_k Φ' P_{k+1|k}⁻¹ with diagonal equilibration
        @inbounds for l in 1:n, j in 1:n
            phijl = Phi[j, l]
            phijl == 0.0 && continue
            for i in 1:n
                A_buf[i, j] += P_kf[i, l] * phijl
            end
        end
        @inbounds for i in 1:n
            d[i] = sqrt(max(Pp_next[i, i], floatmin()))
        end
        @inbounds for j in 1:n
            dj = d[j]
            for i in 1:n
                A_buf[i, j] /= dj
                B_buf[i, j] = Pp_next[i, j] / (d[i] * dj)
            end
        end
        rdiv!(A_buf, lu!(B_buf))
        @inbounds for j in 1:n
            dj = d[j]
            for i in 1:n
                A_buf[i, j] /= dj
            end
        end
        @inbounds for i in 1:n
            dx[i] = X[k + 1, i] - kf.xpred[k + 1, i]
        end
        @inbounds for i in 1:n
            s = kf.x[k, i]
            for j in 1:n
                s += A_buf[i, j] * dx[j]
            end
            X[k, i] = s
        end
        @inbounds for j in 1:n, i in 1:n
            dP[i, j] = P[i, j, k + 1] - Pp_next[i, j]
        end
        fill!(tmp, 0.0)
        @inbounds for j in 1:n, l in 1:n
            dplj = dP[l, j]
            for i in 1:n
                tmp[i, j] += A_buf[i, l] * dplj
            end
        end
        @inbounds for j in 1:n, i in 1:n
            Pk[i, j] = P_kf[i, j]
        end
        @inbounds for l in 1:n, j in 1:n
            cjl = A_buf[j, l]
            for i in 1:n
                Pk[i, j] += tmp[i, l] * cjl
            end
        end
        @inbounds for j in 1:n, i in 1:j
            v = 0.5 * (Pk[i, j] + Pk[j, i])
            P[i, j, k] = v
            P[j, i, k] = v
        end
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
    nis = sum(abs2, e) / n # normalized innovation squared (expected 1.0 under model)
    ec = e .- sum(e) / n
    acf_val = sum(ec[1:end-1] .* ec[2:end]) / sum(abs2, ec)
    bound = quantile(Normal(), 1 - alpha) / sqrt(n) # ±z_{1-α/2} / √n whiteness band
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
    X = zeros(N, n)
    if n > np
        mv = _markov_vars(m)
        w0 = rng === nothing ? randn(n - np) : randn(rng, n - np)
        @inbounds for j in 1:n-np
            X[1, np + j] = sqrt(mv[j]) * w0[j]
        end
    end
    x_cur = zeros(n)
    x_next = Vector{Float64}(undef, n)
    w_buf = Vector{Float64}(undef, n)
    @inbounds for j in 1:n
        x_cur[j] = X[1, j]
    end
    for k in 2:N
        @inbounds for i in 1:n
            w_buf[i] = rng === nothing ? randn() : randn(rng)
        end
        @inbounds for i in 1:n
            s = 0.0
            for j in 1:n
                s += Phi[i, j] * x_cur[j] + L[i, j] * w_buf[j]
            end
            x_next[i] = s
            X[k, i] = s
        end
        x_cur, x_next = x_next, x_cur
    end
    h = _reading_row(m)
    z = rng === nothing ? randn(N) : randn(rng, N)
    sr = sqrt(_reading_var(m))
    @inbounds for k in 1:N
        s = 0.0
        for j in 1:n
            s += X[k, j] * h[j]
        end
        z[k] = s + sr * z[k]
    end
    return PhaseData(z, m.tau0), X
end

"""
    prediction_error(kf::KalmanResult, data::PhaseData, horizons; burnin=0) -> Vector{Float64}

RMS reading prediction error in s of filtered `kf` on `data` at sample `horizons`.

- `burnin=0`: leading samples skipped before accumulating prediction errors.
"""
function prediction_error(kf::KalmanResult, data::PhaseData, horizons::AbstractVector{<:Integer}; burnin::Integer=0)
    z, X = data.x, kf.x
    N = length(z)
    N == size(X, 1) || throw(ArgumentError(
        "prediction_error: record has $N samples but filter result has $(size(X, 1))"))
    burnin >= 0 || throw(ArgumentError("prediction_error: burnin must be non-negative, got $burnin"))
    all(>=(0), horizons) || throw(ArgumentError("prediction_error: every horizon must be non-negative"))
    h_row = _reading_row(kf.model)
    pred = Vector{Float64}(undef, size(X, 1))
    w = Vector{Float64}(undef, size(X, 2))
    out = Vector{Float64}(undef, length(horizons))
    for (idx, h) in enumerate(horizons)
        mul!(w, transpose(state_transition(kf.model, h * kf.model.tau0)), h_row)
        mul!(pred, X, w)
        s, n_pairs = 0.0, 0
        @inbounds for k in burnin+1:N-h
            isfinite(z[k + h]) && isfinite(z[k]) || continue
            s += abs2(z[k + h] - pred[k])
            n_pairs += 1
        end
        n_pairs > 0 || throw(ArgumentError("prediction_error: no readings $h samples past the burn-in"))
        out[idx] = sqrt(s / n_pairs)
    end
    return out
end

prediction_error(::KalmanResult, ::FrequencyData, ::AbstractVector{<:Integer}; kw...) =
    _needs_phase("prediction_error")

function _kalman_nll(z::Vector{Float64}, x0::Vector{Float64}, P0::Matrix{Float64},
                     Phi::Matrix{Float64}, Q_base::Matrix{Float64}, Q::Matrix{Float64},
                     h::Vector{Float64}, R::Float64, delta::Float64,
                     q1::Float64, q2::Float64, burnin::Int,
                     xhat::Vector{Float64}, P::Matrix{Float64}, x_buf::Vector{Float64},
                     Ph::Vector{Float64}, K::Vector{Float64}, Ppred_buf::Matrix{Float64},
                     tmp::Matrix{Float64}, IKH::Matrix{Float64})
    (isfinite(q1) && isfinite(q2)) || return Inf
    copyto!(xhat, x0)
    copyto!(P, P0)
    Q[1, 1] = Q_base[1, 1] + q1 * delta + q2 * delta^3 / 3
    Q[1, 2] = Q[2, 1] = Q_base[1, 2] + q2 * delta^2 / 2
    Q[2, 2] = Q_base[2, 2] + q2 * delta
    s, n_valid = 0.0, 0
    @inbounds for k in eachindex(z)
        k > 1 && _kalman_predict!(xhat, P, Phi, Q, x_buf, Ppred_buf, tmp)
        zk = z[k]
        if isfinite(zk)
            nu, Sk = _kalman_update!(xhat, P, zk, h, R, Ph, K, IKH, Ppred_buf, tmp)
            if k > burnin && isfinite(nu) && Sk > 0
                s += log(Sk) + nu^2 / Sk # Gaussian innovation NLL (up to constant)
                n_valid += 1
            end
        end
    end
    return n_valid == 0 ? Inf : s
end

"""
    tune_q(data::PhaseData, m::ClockModel; burnin=length(data.x)÷10, maxiter=300) -> NamedTuple

Retune `(q1, q2)` of `m` on `data` by minimizing Gaussian innovation NLL via Nelder-Mead;
returns `(model, cost, converged, evaluations)`.

- `burnin=length(data.x)÷10`: leading innovations excluded from the likelihood.
- `maxiter=300`: maximum Nelder-Mead iterations.
"""
function tune_q(data::PhaseData, m::ClockModel; burnin::Integer=length(data.x) ÷ 10, maxiter::Integer=300)
    m.q1 > 0 && m.q2 > 0 || throw(ArgumentError("tune_q: needs a model with q1 > 0 and q2 > 0 to start from"))
    isapprox(data.tau0, m.tau0; rtol=1e-9) || throw(ArgumentError(
        "tune_q: record τ₀ = $(data.tau0) s but the model's is $(m.tau0) s"))
    burnin >= 0 || throw(ArgumentError("tune_q: burnin must be non-negative, got $burnin"))
    length(data.x) > burnin || throw(ArgumentError("tune_q: the burn-in leaves no readings"))
    maxiter >= 1 || throw(ArgumentError("tune_q: maxiter must be at least 1, got $maxiter"))
    z = Float64.(data.x)
    x0, P0 = _model_start(z, m)
    Phi = state_transition(m, m.tau0)
    Q_base = process_noise(_with(m; q1=0.0, q2=0.0), m.tau0)
    Q = copy(Q_base)
    h, R, delta = _reading_row(m), _reading_var(m), m.tau0
    n = length(x0)
    xhat, x_buf = Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    Ph, K = Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    P, Ppred_buf = Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, n)
    tmp, IKH = Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, n)
    b = Int(burnin)
    cost(theta) = _kalman_nll(z, x0, P0, Phi, Q_base, Q, h, R, delta, exp(theta[1]), exp(theta[2]), b,
                              xhat, P, x_buf, Ph, K, Ppred_buf, tmp, IKH)
    theta, c, converged, evaluations = _nelder_mead(cost, [log(m.q1), log(m.q2)]; maxiter)
    return (model=_with(m; q1=exp(theta[1]), q2=exp(theta[2])), cost=c, converged=converged, evaluations=evaluations)
end

tune_q(::FrequencyData, ::ClockModel; kw...) = _needs_phase("tune_q")

function _nelder_mead(f::FN, x0::Vector{Float64}; step=1.0, maxiter=300, ftol=1e-3, xtol=1e-3) where {FN}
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
        if fr < F[1] # standard Nelder-Mead reflection / expansion / contraction / shrink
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
