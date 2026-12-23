# Stein KAS-2 decoupled relative-state Kalman timescale.

function _inverse_weights(v::AbstractVector{Float64}, use::Vector{Int}, wmax::Float64)
    w = zeros(length(v))
    zeros_idx = [i for i in use if v[i] <= 0]
    if !isempty(zeros_idx)
        w[zeros_idx] .= 1.0
    elseif all(i -> isfinite(v[i]), use)
        w[use] .= 1.0 ./ v[use]
    else
        w[use] .= 1.0
    end
    w ./= sum(w)
    cap = max(wmax, 1 / length(use))
    cap < 1 || return w
    capped = Vector{Bool}(undef, length(w))
    _cap_weights!(w, cap, capped)
    if !any(i -> !capped[i] && w[i] > 0.0, use) # share excess equally when no uncapped clock has positive weight
        free = [i for i in use if !capped[i]]
        if !isempty(free)
            w[free] .= (1.0 - sum(w)) / length(free)
        end
    end
    return w
end

function _stein_start(d::Vector{Float64}, m::ClockModel, stop::Int)
    idx = findall(isfinite, d)
    z = d[idx[1]:max(min(length(d), idx[1] + stop - 1), idx[min(length(idx), 16)])]
    x0, P0 = _model_start(z, m; widen=1e5)
    ks = kalman_smooth(kalman_filter(PhaseData(z, m.tau0), m; x0, P0))
    return ks.x[1, :], ks.P[:, :, 1], idx[1]
end

function _stein(cc::ClockComparisons, models::AbstractVector{ClockModel}, pivot::Int, wmax::Float64)
    N, k = size(cc.x)
    length(models) == k || throw(ArgumentError("timescale: $(length(models)) models for $k clocks"))
    tau0 = cc.tau0
    all(m -> m.tau0 ≈ tau0, models) || throw(ArgumentError("timescale: the models' tau0 must be the comparisons' τ₀"))
    k * wmax >= 1 || throw(ArgumentError("timescale: wmax below 1/$k leaves weights that cannot sum to 1"))
    any(m -> _nstates(m) > _npoly(m), models) && throw(ArgumentError(
        "timescale: :stein has no flicker states; build the models with clock_model(...; flicker=false), " *
        "or use :greenhall or :jones_tryon"))
    ns = any(m -> m.q3 > 0, models) ? 3 : 2
    Phi = Matrix{Float64}(I, ns, ns)
    Phi[1, 2] = tau0
    if ns == 3
        Phi[2, 3] = tau0
        Phi[1, 3] = tau0^2 / 2
    end
    V = zeros(ns, k) # diagonal discrete process variances V[state, clock]
    for (i, m) in enumerate(models)
        V[1, i], V[2, i] = (m.q1 + _fm_q1(m)) * tau0, m.q2 * tau0
        ns == 3 && (V[3, i] = m.q3 * tau0)
    end
    r = Float64[_reading_var(m) for m in models]
    p = pivot
    isfinite(cc.x[1, p]) || throw(ArgumentError(
        "timescale: the pivot clock $p has no reading at the scale's first sample"))
    X, Y, W, E, Xh = fill(NaN, N, k), fill(NaN, N, k), zeros(N, k), fill(NaN, N, k), fill(NaN, N, k)
    S = zeros(ns, k) # Stein (2003) relative states S[:, i] = state_i - state_p vs pivot p
    P = [zeros(ns, ns) for _ in 1:k]
    S0 = zeros(ns, k)
    P0 = [zeros(ns, ns) for _ in 1:k]
    join = fill(N + 1, k)
    join[p] = 1
    for i in 1:k
        i == p && continue
        d = cc.x[:, i] .- cc.x[:, p]
        count(isfinite, d) > ns || continue
        md = ClockModel(tau0, r[i] + r[p], (V[1, i] + V[1, p]) / tau0, (V[2, i] + V[2, p]) / tau0,
                        ns == 3 ? (V[3, i] + V[3, p]) / tau0 : 0.0, ns == 3)
        S0[:, i], P0[i], join[i] = _stein_start(d, md, min(N, max(16, N ÷ 10)))
        if join[i] == 1
            S[:, i] = S0[:, i]
            copyto!(P[i], P0[i])
        end
    end
    members = [i for i in 1:k if join[i] == 1]
    xs = zeros(ns) # pivot state relative to the ensemble mean: x_p - z
    for m in 1:ns
        w = _inverse_weights(view(V, m, :), members, wmax)
        m == 1 && (W[1, :] = w)
        for i in members
            xs[m] -= w[i] * S[m, i]
        end
    end
    use, kept, prev_kept = Int[], Int[], Int[]
    sizehint!(use, k)
    sizehint!(kept, k)
    in_use = falses(k)
    xs_pred = Vector{Float64}(undef, ns)
    S_pred = Matrix{Float64}(undef, ns, k)
    pred = Vector{Float64}(undef, k)
    nu = Vector{Float64}(undef, k)
    K = Matrix{Float64}(undef, ns, k)
    Pm = Matrix{Float64}(undef, ns, ns)
    tmpP = Matrix{Float64}(undef, ns, ns)
    w_cache = Matrix{Float64}(undef, k, ns)
    for n in 1:N
        empty!(use)
        @inbounds for i in 1:k
            ok = n >= join[i] && isfinite(cc.x[n, i])
            in_use[i] = ok
            ok && push!(use, i)
        end
        if n > 1
            if ns == 2
                @inbounds begin
                    xs_pred[1] = xs[1] + tau0 * xs[2]
                    xs_pred[2] = xs[2]
                    for i in 1:k
                        S_pred[1, i] = S[1, i] + tau0 * S[2, i]
                        S_pred[2, i] = S[2, i]
                    end
                end
            else
                phi13 = tau0^2 / 2
                @inbounds begin
                    xs_pred[1] = xs[1] + tau0 * xs[2] + phi13 * xs[3]
                    xs_pred[2] = xs[2] + tau0 * xs[3]
                    xs_pred[3] = xs[3]
                    for i in 1:k
                        S_pred[1, i] = S[1, i] + tau0 * S[2, i] + phi13 * S[3, i]
                        S_pred[2, i] = S[2, i] + tau0 * S[3, i]
                        S_pred[3, i] = S[3, i]
                    end
                end
            end
            @inbounds for i in 1:k
                pred[i] = xs_pred[1] + (i == p ? 0.0 : S_pred[1, i])
            end
            fill!(nu, 0.0)
            fill!(K, 0.0)
            live = in_use[p]
            for i in 1:k # decoupled per-clock relative Kalman update
                i == p && continue
                n < join[i] && continue
                if n == join[i] # initialize late clock directly at its join epoch (no backward/forward inflation)
                    @inbounds for a in 1:ns
                        S[a, i] = S0[a, i]
                    end
                    copyto!(P[i], P0[i])
                    continue
                end
                Pi = P[i]
                @inbounds for b in 1:ns, a in 1:ns
                    s = 0.0
                    for l in 1:ns
                        s += Phi[a, l] * Pi[l, b]
                    end
                    tmpP[a, b] = s
                end
                @inbounds for b in 1:ns, a in 1:ns
                    s = a == b ? (V[a, i] + V[a, p]) : 0.0
                    for l in 1:ns
                        s += tmpP[a, l] * Phi[b, l]
                    end
                    Pm[a, b] = s
                end
                if live && in_use[i]
                    @inbounds begin
                        nui = cc.x[n, i] - cc.x[n, p] - S_pred[1, i]
                        nu[i] = nui
                        denom = Pm[1, 1] + r[i] + r[p]
                        for a in 1:ns
                            ka = Pm[a, 1] / denom
                            K[a, i] = ka
                            S[a, i] = S_pred[a, i] + ka * nui
                        end
                        for b in 1:ns, a in 1:ns
                            tmpP[a, b] = Pm[a, b] - K[a, i] * Pm[1, b]
                        end
                        for b in 1:ns, a in 1:b
                            v = 0.5 * (tmpP[a, b] + tmpP[b, a])
                            Pi[a, b] = v
                            Pi[b, a] = v
                        end
                    end
                else
                    @inbounds for a in 1:ns
                        S[a, i] = S_pred[a, i]
                    end
                    copyto!(Pi, Pm)
                end
            end
            copyto!(xs, xs_pred)
            empty!(kept)
            @inbounds for i in use
                n > join[i] && isfinite(cc.x[n - 1, i]) && push!(kept, i)
            end
            if isempty(kept)
                resize!(kept, length(use))
                copyto!(kept, use)
            end
            if live && length(use) >= 2 # update pivot state using inverse-diffusion state weights
                if kept != prev_kept
                    for m in 1:ns
                        w_cache[:, m] .= _inverse_weights(view(V, m, :), kept, wmax)
                    end
                    resize!(prev_kept, length(kept))
                    copyto!(prev_kept, kept)
                end
                @inbounds for m in 1:ns
                    s = 0.0
                    for i in kept
                        s += w_cache[i, m] * K[m, i] * nu[i]
                    end
                    xs[m] -= s
                end
                @inbounds for i in 1:k
                    W[n, i] = w_cache[i, 1]
                end
            else
                @inbounds for i in 1:k
                    W[n, i] = W[n - 1, i]
                end
            end
        end
        @inbounds for i in 1:k
            n < join[i] && continue
            Xh[n, i] = xs[1] + (i == p ? 0.0 : S[1, i])
            Y[n, i] = xs[2] + (i == p ? 0.0 : S[2, i])
        end
        if in_use[p]
            u = xs[1] - cc.x[n, p]
        elseif !isempty(use)
            w_u = _inverse_weights(view(V, 1, :), use, wmax)
            u = 0.0
            @inbounds for i in use
                u += w_u[i] * (Xh[n, i] - cc.x[n, i]) # order-independent weighted readout during pivot gap
            end
        else
            u = NaN
        end
        @inbounds for i in 1:k
            n < join[i] && continue
            X[n, i] = in_use[i] ? cc.x[n, i] + u : Xh[n, i]
        end
        if n > 1
            @inbounds for i in use
                n > join[i] && (E[n, i] = X[n, i] - pred[i])
            end
        end
    end
    return TimescaleResult(:stein, cc, collect((0:N-1) .* tau0), X, Y, W, E, Xh)
end
