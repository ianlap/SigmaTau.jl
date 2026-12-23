# Stein KAS-2 causal decoupled relative-state Kalman timescale.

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

function _stein_init_rel!(S::Matrix{Float64}, Pi::Matrix{Float64}, V::Matrix{Float64},
                          r::Vector{Float64}, i::Int, p::Int, ns::Int, tau0::Float64, d_val::Float64)
    @inbounds for a in 1:ns
        S[a, i] = 0.0
    end
    @inbounds S[1, i] = d_val
    fill!(Pi, 0.0)
    sx2 = V[1, i] + V[1, p] + r[i] + r[p]
    if sx2 == 0.0
        sx2 = (V[2, i] + V[2, p]) * tau0^2 + (ns == 3 ? (V[3, i] + V[3, p]) * tau0^4 : 0.0)
    end
    sy2 = V[2, i] + V[2, p] + sx2 / tau0^2
    @inbounds begin
        Pi[1, 1] = r[i] + r[p] # reading difference d_val already anchors phase
        Pi[2, 2] = 1e10 * sy2  # diffuse frequency prior learned at next co-measured step
        if ns == 3
            sd2 = V[3, i] + V[3, p] + sy2 / tau0^2
            Pi[3, 3] = 1e6 * sd2
        end
    end
    return nothing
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
    joined = falses(k)
    joined[p] = true
    obs = zeros(Int, k)
    obs[p] = 17
    is_late = falses(k)
    warm_late = 17 # 16 co-measured steps for late clock relative filter to settle before shocking pivot
    for i in 1:k
        i == p && continue
        if isfinite(cc.x[1, i])
            _stein_init_rel!(S, P[i], V, r, i, p, ns, tau0, cc.x[1, i] - cc.x[1, p])
            joined[i] = true
            obs[i] = 1
        else
            is_late[i] = true
        end
    end
    members = [i for i in 1:k if joined[i]]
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
            live = isfinite(cc.x[n, p])
            for i in 1:k # decoupled per-clock relative Kalman update
                i == p && continue
                if !joined[i]
                    if live && isfinite(cc.x[n, i]) # causal join at first co-measured epoch with pivot
                        _stein_init_rel!(S, P[i], V, r, i, p, ns, tau0, cc.x[n, i] - cc.x[n, p])
                        joined[i] = true
                        obs[i] = 1
                    end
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
                if live && isfinite(cc.x[n, i])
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
                    obs[i] += 1
                else
                    @inbounds for a in 1:ns
                        S[a, i] = S_pred[a, i]
                    end
                    copyto!(Pi, Pm)
                end
            end
        end
        empty!(use)
        @inbounds for i in 1:k
            ok = joined[i] && isfinite(cc.x[n, i])
            in_use[i] = ok
            ok && push!(use, i)
        end
        if n > 1
            copyto!(xs, xs_pred)
            live = in_use[p]
            empty!(kept)
            @inbounds for i in use
                if i == p
                    isfinite(cc.x[n - 1, p]) && push!(kept, p)
                else
                    min_obs = is_late[i] ? warm_late : 2
                    obs[i] >= min_obs && isfinite(cc.x[n - 1, i]) && push!(kept, i)
                end
            end
            if isempty(kept)
                resize!(kept, length(use))
                copyto!(kept, use)
            end
            if live && length(use) >= 2 && length(kept) >= 2 # update pivot state using inverse-diffusion weights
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
            joined[i] || continue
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
            joined[i] || continue
            X[n, i] = in_use[i] ? cc.x[n, i] + u : Xh[n, i]
        end
        if n > 1
            @inbounds for i in use
                obs[i] > 1 && (E[n, i] = X[n, i] - pred[i])
            end
        end
    end
    return TimescaleResult(:stein, cc, collect((0:N-1) .* tau0), X, Y, W, E, Xh)
end
