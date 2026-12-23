# Greenhall (2006) and Jones-Tryon (1983) reduced-covariance Kalman timescales.

function _rdiv_cov!(K::AbstractMatrix{Float64}, PHt::AbstractMatrix{Float64},
                    D::AbstractMatrix{Float64}, deq::AbstractVector{Float64})
    M, m = size(K)
    @inbounds for j in 1:m # diagonally equilibrate D before inversion (states mix s and 1/s scales)
        deq[j] = sqrt(max(D[j, j], floatmin()))
    end
    @inbounds for j in 1:m
        dj = deq[j]
        for row in 1:M
            K[row, j] = PHt[row, j] / dj
        end
        for i in 1:m
            D[i, j] /= deq[i] * dj
        end
    end
    if m == 1
        d11 = @inbounds D[1, 1]
        (d11 == 0.0 || !isfinite(d11)) && throw(SingularException(1))
        inv_d = 1.0 / d11
        @inbounds for row in 1:M
            K[row, 1] *= inv_d
        end
    elseif m == 2
        @inbounds begin
            d11, d12 = D[1, 1], D[1, 2]
            d21, d22 = D[2, 1], D[2, 2]
        end
        det = d11 * d22 - d12 * d21
        (det == 0.0 || !isfinite(det)) && throw(SingularException(1))
        inv_det = 1.0 / det
        @inbounds for row in 1:M
            k1, k2 = K[row, 1], K[row, 2]
            K[row, 1] = (k1 * d22 - k2 * d21) * inv_det
            K[row, 2] = (k2 * d11 - k1 * d12) * inv_det
        end
    else
        rdiv!(K, lu!(D))
    end
    @inbounds for j in 1:m
        dj = deq[j]
        for row in 1:M
            K[row, j] /= dj
        end
    end
    return nothing
end

function _iem_weights!(a::Vector{Float64}, P::Matrix{Float64}, use::Vector{Int}, r::Vector{Float64},
                       lam::Vector{Float64}, Pxx_buf::Matrix{Float64}, L_buf::Matrix{Float64},
                       iem_y::Vector{Float64}, iem_w::Vector{Float64},
                       keep_buf::Vector{Int}, quiet_buf::Vector{Int})
    empty!(quiet_buf)
    empty!(keep_buf)
    @inbounds for i in use
        r[i] == 0 && push!(quiet_buf, i)
    end
    if length(quiet_buf) < 2 # deduplicate noiseless clocks whose phase covariances are identical
        resize!(keep_buf, length(use))
        copyto!(keep_buf, use)
    else
        first_q = quiet_buf[1]
        @inbounds for i in use
            (r[i] != 0 || i == first_q) && push!(keep_buf, i)
        end
    end
    nk = length(keep_buf)
    s = @inbounds P[keep_buf[1], keep_buf[1]]
    @inbounds for j in 2:nk
        s = max(s, P[keep_buf[j], keep_buf[j]])
    end
    (s > 0.0 && isfinite(s)) || return false
    @inbounds for j in 1:nk
        kj = keep_buf[j]
        for i in 1:j
            v = P[keep_buf[i], kj] / s
            Pxx_buf[i, j] = v
            Pxx_buf[j, i] = v
        end
    end
    @inbounds for j in 1:nk # Cholesky factor L of normalized P_xx
        d = Pxx_buf[j, j]
        for m in 1:j-1
            d -= L_buf[j, m]^2
        end
        d > 0.0 || return false
        ljj = sqrt(d)
        ljj > 1e-6 || return false
        L_buf[j, j] = ljj
        inv_ljj = 1.0 / ljj
        for i in j+1:nk
            off = Pxx_buf[i, j]
            for m in 1:j-1
                off -= L_buf[i, m] * L_buf[j, m]
            end
            L_buf[i, j] = off * inv_ljj
        end
    end
    @inbounds for i in 1:nk # solve P_xx * w = 1 -> Greenhall (2006) IEM weights a = w / sum(w)
        rhs = 1.0
        for m in 1:i-1
            rhs -= L_buf[i, m] * iem_y[m]
        end
        iem_y[i] = rhs / L_buf[i, i]
    end
    wsum = 0.0
    @inbounds for i in nk:-1:1
        rhs = iem_y[i]
        for m in i+1:nk
            rhs -= L_buf[m, i] * iem_w[m]
        end
        wi = rhs / L_buf[i, i]
        iem_w[i] = wi
        wsum += wi
    end
    (wsum > 0.0 && isfinite(wsum)) || return false
    fill!(a, 0.0)
    @inbounds for j in 1:nk
        a[keep_buf[j]] = iem_w[j] / wsum
    end
    if length(quiet_buf) >= 2 # split combined quiet-clock weight using free-running lam ratios
        aq = @inbounds a[quiet_buf[1]]
        t = 0.0
        @inbounds for i in quiet_buf
            t += lam[i]
        end
        if t > 0.0
            @inbounds for i in quiet_buf
                a[i] = aq * (lam[i] / t)
            end
        else
            val = aq / length(quiet_buf)
            @inbounds for i in quiet_buf
                a[i] = val
            end
        end
    end
    return true
end

function _mul_pht!(PHt::AbstractMatrix{Float64}, P::Matrix{Float64},
                   H::AbstractMatrix{Float64}, M::Int, m::Int)
    if M >= 32 # BLAS crossover beats sparse H loop for larger state vectors
        mul!(PHt, P, transpose(H))
        return nothing
    end
    fill!(PHt, 0.0)
    @inbounds for row in 1:m, c in 1:M
        h = H[row, c]
        h == 0.0 && continue
        @simd for r in 1:M
            PHt[r, row] += P[r, c] * h
        end
    end
    return nothing
end

function _mul_hpht_add_r!(D::AbstractMatrix{Float64}, H::AbstractMatrix{Float64},
                          PHt::AbstractMatrix{Float64}, R::AbstractMatrix{Float64}, M::Int, m::Int)
    if M >= 32
        mul!(D, H, PHt)
        @inbounds for j in 1:m, i in 1:m
            D[i, j] += R[i, j]
        end
        return nothing
    end
    @inbounds for j in 1:m
        for i in 1:m
            D[i, j] = R[i, j]
        end
        for c in 1:M
            pht = PHt[c, j]
            for i in 1:m
                D[i, j] += H[i, c] * pht
            end
        end
    end
    return nothing
end

function _mul_add_kz!(Xhat::Vector{Float64}, K::AbstractMatrix{Float64},
                      z::AbstractVector{Float64}, M::Int, m::Int)
    if M >= 32
        mul!(Xhat, K, z, 1.0, 1.0)
        return nothing
    end
    @inbounds for j in 1:m
        zj = z[j]
        @simd for r in 1:M
            Xhat[r] += K[r, j] * zj
        end
    end
    return nothing
end

function _mul_sub_kpht_sym!(P::Matrix{Float64}, K::AbstractMatrix{Float64},
                            PHt::AbstractMatrix{Float64}, M::Int, m::Int)
    if M >= 32
        mul!(P, K, transpose(PHt), -1.0, 1.0)
    else
        @inbounds for j in 1:m, c in 1:M
            pht = PHt[c, j]
            @simd for r in 1:M
                P[r, c] -= K[r, j] * pht
            end
        end
    end
    @inbounds for c in 1:M, r in 1:c
        v = 0.5 * (P[r, c] + P[c, r])
        P[r, c] = v
        P[c, r] = v
    end
    return nothing
end

function _predict_ensemble_state!(Xhat::Vector{Float64}, P::Matrix{Float64}, x_buf::Vector{Float64},
                                  tmp::Matrix{Float64}, phis::Vector{Matrix{Float64}}, Q::Matrix{Float64},
                                  k::Int, ns::Int)
    M = length(Xhat)
    @inbounds for i in 1:k # block-diagonal Phi propagation over interleaved layout idx(i, s) = (s-1)*k + i
        phi_i = phis[i]
        ni = size(phi_i, 1)
        for a_idx in 1:ni
            s = 0.0
            for b_idx in 1:ni
                s += phi_i[a_idx, b_idx] * Xhat[(b_idx - 1) * k + i]
            end
            x_buf[(a_idx - 1) * k + i] = s
        end
        for a_idx in ni+1:ns
            x_buf[(a_idx - 1) * k + i] = Xhat[(a_idx - 1) * k + i]
        end
    end
    copyto!(Xhat, x_buf)
    fill!(tmp, 0.0)
    @inbounds for col in 1:M
        for i in 1:k
            phi_i = phis[i]
            ni = size(phi_i, 1)
            for b_idx in 1:ni
                pval = P[(b_idx - 1) * k + i, col]
                for a_idx in 1:ni
                    tmp[(a_idx - 1) * k + i, col] += phi_i[a_idx, b_idx] * pval
                end
            end
            for a_idx in ni+1:ns
                tmp[(a_idx - 1) * k + i, col] = P[(a_idx - 1) * k + i, col]
            end
        end
    end
    copyto!(P, Q)
    @inbounds for j in 1:k
        phi_j = phis[j]
        nj = size(phi_j, 1)
        for a_idx in 1:nj
            col = (a_idx - 1) * k + j
            for b_idx in 1:nj
                pab = phi_j[a_idx, b_idx]
                pab == 0.0 && continue
                bcol = (b_idx - 1) * k + j
                @simd for row in 1:M
                    P[row, col] += tmp[row, bcol] * pab
                end
            end
        end
        for a_idx in nj+1:ns
            col = (a_idx - 1) * k + j
            @simd for row in 1:M
                P[row, col] += tmp[row, col]
            end
        end
    end
    return nothing
end

function _reduce_covariance!(P::Matrix{Float64}, a::Vector{Float64}, u_vec::Vector{Float64},
                             v_vec::Vector{Float64}, k::Int, M::Int)
    # Greenhall (2006) projection P <- (I - 1 a') P (I - a 1') keeps ensemble phase variance bounded
    @inbounds for j in 1:M
        s = 0.0
        for i in 1:k
            s += a[i] * P[i, j]
        end
        u_vec[j] = s
    end
    @inbounds for j in 1:M
        uj = u_vec[j]
        for i in 1:k
            P[i, j] -= uj
        end
    end
    fill!(v_vec, 0.0)
    @inbounds for j in 1:k
        aj = a[j]
        aj == 0.0 && continue
        @simd for i in 1:M
            v_vec[i] += P[i, j] * aj
        end
    end
    @inbounds for j in 1:k
        @simd for i in 1:M
            P[i, j] -= v_vec[i]
        end
    end
    return nothing
end

function _model_phase_scale(m::ClockModel)
    tau0 = m.tau0
    Q = process_noise(m, tau0)
    sx2 = Q[1, 1] + _reading_var(m) + _pm_var(m)
    if sx2 == 0.0
        sx2 = Q[2, 2] * tau0^2 + (_npoly(m) == 3 ? Q[3, 3] * tau0^4 : 0.0)
    end
    return sx2
end

function _causal_model_prior(x_val::Float64, m::ClockModel, fallback_sx2::Float64)
    np, n = _npoly(m), _nstates(m)
    tau0 = m.tau0
    Q = process_noise(m, tau0)
    r, pm_v, fm_v = _reading_var(m), _pm_var(m), _fm_var(m)
    sx2 = _model_phase_scale(m)
    sx2 == 0.0 && (sx2 = fallback_sx2)
    sy2 = Q[2, 2] + (2.0 * (r + pm_v) + Q[1, 1]) / tau0^2
    sy2 == 0.0 && (sy2 = sx2 / tau0^2)
    x = zeros(n)
    x[1] = x_val
    P = zeros(n, n)
    P[1, 1] = 2.0 * sx2
    P[2, 2] = 2.0 * sy2
    if np == 3
        sd2 = Q[3, 3] + sy2 / tau0^2
        P[3, 3] = (m.q3 > 0 ? 2.0 : 1.0) * sd2
    end
    n_fm = _band_len(m.fm_band)
    for j in 1:n_fm
        P[np + j, np + j] = fm_v
    end
    for j in np+n_fm+1:n
        P[j, j] = pm_v
        P[1, 1] += pm_v
        P[1, j] = P[j, 1] = -pm_v
    end
    return x, P
end

function _reduced_kalman(cc::ClockComparisons, models::AbstractVector{ClockModel}, pivot::Int, algorithm::Symbol)
    N, k = size(cc.x)
    length(models) == k || throw(ArgumentError("timescale: $(length(models)) models for $k clocks"))
    tau0 = cc.tau0
    all(m -> m.tau0 ≈ tau0, models) || throw(ArgumentError("timescale: the models' tau0 must be the comparisons' τ₀"))
    ns = maximum(_nstates, models)
    M = ns * k
    idx(i, s) = (s - 1) * k + i
    Q, P = zeros(M, M), zeros(M, M)
    Xhat = zeros(M)
    G, F = zeros(k, M), zeros(k, M)
    phis = Vector{Matrix{Float64}}(undef, k)
    started = isfinite.(cc.x[1, :])
    freq_ready = falses(k)
    first_row = Int[started[i] ? 1 : 0 for i in 1:k]
    s_idx = findall(started)
    m1 = 0.0
    if !isempty(s_idx)
        for j in s_idx
            m1 += cc.x[1, j]
        end
        m1 /= length(s_idx)
    end
    fallback_sx2 = 0.0
    for m in models
        fallback_sx2 = max(fallback_sx2, _model_phase_scale(m))
    end
    g_off = Vector{Int}(undef, k + 1)
    g_col = Int[]
    g_coef = Float64[]
    f_off = Vector{Int}(undef, k + 1)
    f_col = Int[]
    for (i, m) in enumerate(models)
        phi, q, g = state_transition(m, tau0), process_noise(m, tau0), _reading_row(m)
        phis[i] = phi
        n = size(phi, 1)
        np = _npoly(m)
        x0, P0 = started[i] ? _causal_model_prior(cc.x[1, i] - m1, m, fallback_sx2) : (zeros(n), zeros(n, n))
        f_off[i] = length(f_col) + 1
        F[i, idx(i, 2)] = 1.0
        push!(f_col, idx(i, 2))
        for s in np .+ (1:_band_len(m.fm_band))
            F[i, idx(i, s)] = 1.0
            push!(f_col, idx(i, s))
        end
        g_off[i] = length(g_col) + 1
        for a in 1:n
            Xhat[idx(i, a)] = x0[a]
            G[i, idx(i, a)] = g[a]
            if g[a] != 0.0
                push!(g_col, idx(i, a))
                push!(g_coef, g[a])
            end
            for b in 1:n
                Q[idx(i, a), idx(i, b)] = q[a, b]
                P[idx(i, a), idx(i, b)] = P0[a, b]
            end
        end
    end
    g_off[k + 1] = length(g_col) + 1
    f_off[k + 1] = length(f_col) + 1
    r = Float64[_reading_var(m) for m in models]
    X, Y, W, E, Xh = fill(NaN, N, k), fill(NaN, N, k), zeros(N, k), fill(NaN, N, k), fill(NaN, N, k)
    a, lam = fill(1.0 / k, k), fill(1.0 / k, k)
    x_buf = Vector{Float64}(undef, M)
    tmp = Matrix{Float64}(undef, M, M)
    xpred = Vector{Float64}(undef, k)
    yhat = Vector{Float64}(undef, k)
    u_vec = Vector{Float64}(undef, M)
    v_vec = Vector{Float64}(undef, M)
    use = Int[]
    sizehint!(use, k)
    maxm = max(k - 1, 1)
    H_buf = Matrix{Float64}(undef, maxm, M)
    R_buf = Matrix{Float64}(undef, maxm, maxm)
    z_buf = Vector{Float64}(undef, maxm)
    PHt_buf = Matrix{Float64}(undef, M, maxm)
    D_buf = Matrix{Float64}(undef, maxm, maxm)
    K_buf = Matrix{Float64}(undef, M, maxm)
    d_eq = Vector{Float64}(undef, maxm)
    Pxx_buf = Matrix{Float64}(undef, k, k)
    L_buf = Matrix{Float64}(undef, k, k)
    iem_y = Vector{Float64}(undef, k)
    iem_w = Vector{Float64}(undef, k)
    keep_buf = Int[]
    quiet_buf = Int[]
    prev_use = Int[]
    sizehint!(keep_buf, k)
    sizehint!(quiet_buf, k)
    sizehint!(prev_use, k)
    for n in 1:N
        if n > 1
            # Causal 2nd-reading frequency initialization (cancels arbitrary frequency offsets at O(1) P)
            any_f = any(freq_ready)
            if !any_f
                need_f = [i for i in 1:k if started[i] && isfinite(cc.x[n, i])]
                if length(need_f) >= 2
                    sl_sum = 0.0
                    for i in need_f
                        sl_sum += (cc.x[n, i] - cc.x[first_row[i], i]) / ((n - first_row[i]) * tau0)
                    end
                    msl = sl_sum / length(need_f)
                    for i in need_f
                        Xhat[idx(i, 2)] = (cc.x[n, i] - cc.x[first_row[i], i]) / ((n - first_row[i]) * tau0) - msl
                        freq_ready[i] = true
                    end
                end
            else
                for i in 1:k
                    (started[i] && !freq_ready[i] && isfinite(cc.x[n, i])) || continue
                    n0 = first_row[i]
                    refs = [j for j in 1:k if freq_ready[j] && isfinite(cc.x[n, j]) && isfinite(cc.x[n0, j])]
                    isempty(refs) && continue
                    wa = Float64[a[j] for j in refs]
                    ws = sum(wa)
                    if ws > 0.0
                        wa ./= ws
                    else
                        fill!(wa, 1.0 / length(refs))
                    end
                    dt_i = (n - n0) * tau0
                    y_est = 0.0
                    for (t_idx, j) in enumerate(refs)
                        d_slope = ((cc.x[n, i] - cc.x[n, j]) - (cc.x[n0, i] - cc.x[n0, j])) / dt_i
                        fj = 0.0
                        for idx_f in f_off[j]:(f_off[j + 1] - 1)
                            fj += Xhat[f_col[idx_f]]
                        end
                        y_est += wa[t_idx] * (d_slope + fj)
                    end
                    Xhat[idx(i, 2)] = y_est
                    freq_ready[i] = true
                end
            end
            _predict_ensemble_state!(Xhat, P, x_buf, tmp, phis, Q, k, ns)
        end
        for i in 1:k # late-joining clock initialized causally against weighted active clocks
            (started[i] || !isfinite(cc.x[n, i])) && continue
            others = [j for j in 1:k if started[j] && isfinite(cc.x[n, j])]
            isempty(others) && continue
            wa = Float64[a[j] for j in others]
            ws = sum(wa)
            if ws > 0.0
                wa ./= ws
            else
                fill!(wa, 1.0 / length(others))
            end
            d_phase = 0.0
            for (t_idx, j) in enumerate(others)
                d_phase += wa[t_idx] * (cc.x[n, i] - cc.x[n, j])
            end
            x0, P0 = _causal_model_prior(d_phase, models[i], fallback_sx2)
            own = [idx(i, s) for s in eachindex(x0)]
            T = Matrix{Float64}(I, M, M)
            T[own, :] .= 0
            for (t_idx, j) in enumerate(others)
                wt = wa[t_idx]
                for col in 1:M
                    T[own[1], col] += wt * G[j, col]
                    T[own[2], col] += wt * F[j, col]
                end
                if _npoly(models[i]) == 3 && _npoly(models[j]) == 3
                    T[own[3], idx(j, 3)] += wt
                end
            end
            Xhat = T * Xhat
            Xhat[own] += x0
            P = T * P * T'
            P[own, own] += P0
            started[i] = true
            first_row[i] = n
        end
        empty!(use)
        @inbounds for i in 1:k
            started[i] && isfinite(cc.x[n, i]) && push!(use, i)
        end
        @inbounds for i in 1:k
            s = 0.0
            for idx_g in g_off[i]:(g_off[i + 1] - 1)
                s += g_coef[idx_g] * Xhat[g_col[idx_g]]
            end
            xpred[i] = s
        end
        if length(use) >= 2 # update with differences relative to first active clock p
            p = use[1]
            rest = view(use, 2:length(use))
            m = length(rest)
            H = view(H_buf, 1:m, :)
            R = view(R_buf, 1:m, 1:m)
            z = view(z_buf, 1:m)
            PHt = view(PHt_buf, :, 1:m)
            D = view(D_buf, 1:m, 1:m)
            K = view(K_buf, :, 1:m)
            deq = view(d_eq, 1:m)
            if use != prev_use
                @inbounds for col in 1:M
                    gp = G[p, col]
                    for row in 1:m
                        H[row, col] = G[rest[row], col] - gp
                    end
                end
                rp = @inbounds r[p]
                @inbounds for j in 1:m, i in 1:m
                    R[i, j] = i == j ? rp + r[rest[i]] : rp # correlated pivot reading noise r[p]
                end
                resize!(prev_use, length(use))
                copyto!(prev_use, use)
            end
            @inbounds for row in 1:m
                j = rest[row]
                z[row] = (cc.x[n, j] - cc.x[n, p]) - (xpred[j] - xpred[p])
            end
            _mul_pht!(PHt, P, H, M, m)
            _mul_hpht_add_r!(D, H, PHt, R, M, m)
            try
                _rdiv_cov!(K, PHt, D, deq)
            catch e
                e isa SingularException && algorithm === :jones_tryon || rethrow()
                throw(ArgumentError(
                    "timescale: the phase covariance of :jones_tryon grows without bound, and at sample $n " *
                    "the differences of the clocks are lost in it; :greenhall reduces it at every sample"))
            end
            _mul_add_kz!(Xhat, K, z, M, m)
            _mul_sub_kpht_sym!(P, K, PHt, M, m)
            n_use = length(use)
            fill!(lam, 0.0) # mean weights over active clocks only
            @inbounds for i in use
                lam[i] = 1.0 / n_use
            end
            @inbounds for row in 1:m
                csum = 0.0
                for i in use
                    csum += K[i, row]
                end
                lam[p] += csum / n_use
                lam[rest[row]] -= csum / n_use
            end
        end
        if !isempty(use)
            if !_iem_weights!(a, P, use, r, lam, Pxx_buf, L_buf, iem_y, iem_w, keep_buf, quiet_buf)
                fill!(a, 0.0)
                if length(use) >= 2
                    lsum = 0.0
                    @inbounds for i in use
                        lsum += lam[i]
                    end
                    @inbounds for i in use
                        a[i] = lam[i] / lsum
                    end
                else
                    @inbounds a[use[1]] = 1.0
                end
            end
        end
        algorithm === :greenhall && _reduce_covariance!(P, a, u_vec, v_vec, k, M)
        if pivot in use
            u = Xhat[pivot] - cc.x[n, pivot]
        elseif !isempty(use)
            u = 0.0
            @inbounds for i in use
                u += a[i] * (Xhat[i] - cc.x[n, i]) # order-independent weighted readout during pivot gap
            end
        else
            u = NaN
        end
        @inbounds for i in 1:k
            s = 0.0
            for idx_f in f_off[i]:(f_off[i + 1] - 1)
                s += Xhat[f_col[idx_f]]
            end
            yhat[i] = s
        end
        @inbounds for i in 1:k
            started[i] || continue
            X[n, i] = isfinite(cc.x[n, i]) ? cc.x[n, i] + u : Xhat[i]
            Xh[n, i], Y[n, i] = Xhat[i], yhat[i]
        end
        if n > 1
            @inbounds for i in use
                E[n, i] = X[n, i] - xpred[i]
            end
        end
        @inbounds for i in 1:k
            W[n, i] = algorithm === :jones_tryon ? NaN : a[i]
        end
    end
    return TimescaleResult(algorithm, cc, collect((0:N-1) .* tau0), X, Y, W, E, Xh)
end
