# EWFA and NIST AT1/AT2 causal ensemble timescales with frequency-step detection.

function _time_variances!(S::Matrix{Float64}, A::Matrix{Float64},
                          b::Vector{Float64}, r::AbstractMatrix{Float64}, m::Int)
    N, k = size(r)
    N > 2m || return fill(NaN, k)
    M = N - 2m
    fill!(S, Inf)
    fill!(A, 0.0)
    fill!(b, 0.0)
    for i in 1:k, j in i+1:k # N-cornered hat weighted LSQ over clock pairs only (reference cancels)
        n, s = 0, 0.0
        @inbounds for t in 1:M
            d = (r[t + 2m, i] - r[t + 2m, j]) - 2.0 * (r[t + m, i] - r[t + m, j]) + (r[t, i] - r[t, j])
            if isfinite(d)
                n += 1
                s += d^2
            end
        end
        n >= 8 && s > 0 || continue
        Sij = s / 2n
        S[i, j] = S[j, i] = Sij
        w = n / Sij^2
        A[i, i] += w
        A[j, j] += w
        A[i, j] += w
        A[j, i] += w
        b[i] += w * Sij
        b[j] += w * Sij
    end
    use = [i for i in 1:k if A[i, i] > 0]
    v = fill(NaN, k)
    if length(use) == 2
        i, j = use[1], use[2]
        v[i] = v[j] = S[i, j] / 2
    elseif length(use) > 2
        v[use] = (A[use, use] + 1e-12 * Diagonal(A[use, use])) \ b[use] # ridge handles singular pairs
        for i in use
            smin = minimum(view(S, i, :))
            v[i] = v[i] > 0 ? min(v[i], smin) : smin / 2 # S_ij = q_i + q_j => 0 < q_i <= min_j S_ij
        end
    end
    return v
end

function _solve_nch!(v::Vector{Float64}, S::Matrix{Float64}, A::Matrix{Float64}, b::Vector{Float64},
                     S_pair::Matrix{Float64}, C_pair::Matrix{Int}, oct::Int, k::Int)
    fill!(S, Inf)
    fill!(A, 0.0)
    fill!(b, 0.0)
    pidx = 0
    @inbounds for i in 1:k, j in i+1:k # N-cornered hat from running pairwise 2nd-difference sums
        pidx += 1
        n = C_pair[pidx, oct]
        s = S_pair[pidx, oct]
        n >= 8 && s > 0 || continue
        Sij = s / 2n
        S[i, j] = S[j, i] = Sij
        w = n / Sij^2
        A[i, i] += w
        A[j, j] += w
        A[i, j] += w
        A[j, i] += w
        b[i] += w * Sij
        b[j] += w * Sij
    end
    use = [i for i in 1:k if A[i, i] > 0]
    fill!(v, NaN)
    if length(use) == 2
        i, j = use[1], use[2]
        v[i] = v[j] = S[i, j] / 2
    elseif length(use) > 2
        v[use] = (A[use, use] + 1e-12 * Diagonal(A[use, use])) \ b[use]
        for i in use
            smin = minimum(view(S, i, :))
            v[i] = v[i] > 0 ? min(v[i], smin) : smin / 2 # S_ij = q_i + q_j => 0 < q_i <= min_j S_ij
        end
    end
    return v
end

_filter_constant(tau_min::Real, tau0::Real) = # Weiss & Weissert (1991) Eq. (10)
    (-1 + sqrt(1 / 3 + 4 * (tau_min / tau0)^2 / 3)) / 2
_at2_steady(sa2::Float64, s::Float64) = (-s + sqrt(s^2 + 4 * sa2 * s)) / 2 # AT2 steady-state freq variance

function _real_shift(Xo::Matrix{Float64}, X::Matrix{Float64}, r::Matrix{Float64}, p::Int, k::Int)
    jsum, jcnt = 0.0, 0
    @inbounds for i in 1:k
        if isfinite(r[p, i])
            jsum += Xo[p, i] - X[p, i] # align rewound scale to last issued epoch
            jcnt += 1
        end
    end
    return jcnt == 0 ? 0.0 : jsum / jcnt
end

function _flush_real_row!(Xo::Matrix{Float64}, Yo::Matrix{Float64}, Wo::Matrix{Float64}, Eo::Matrix{Float64},
                          X::Matrix{Float64}, Y::Matrix{Float64}, W::Matrix{Float64}, E::Matrix{Float64},
                          row::Int, shift::Float64, k::Int)
    @inbounds for i in 1:k
        Xo[row, i] = X[row, i] + shift
        Yo[row, i] = Y[row, i]
        Wo[row, i] = W[row, i]
        Eo[row, i] = E[row, i]
    end
    return nothing
end

function _at2_step(X::Matrix{Float64}, y_hist::Matrix{Float64}, Pf_hist::Matrix{Float64},
                   eps2::Vector{Float64}, sbt::Vector{Float64}, use::Vector{Bool},
                   from_u::Vector{Int}, Lmax::Vector{Int}, read_rows::Vector{Int},
                   u_cnt::Int, n::Int, tau::Float64, thr::Float64)
    count(use) < 3 && return 0, 0 # at least 3 active clocks are needed to identify which clock stepped
    inv_sax = inv_sbx = 0.0
    for j in eachindex(use)
        use[j] || continue
        inv_sax += tau^2 / eps2[j]
        inv_sbx += 1 / sbt[j]
    end
    best, u0_best, i_best = thr, 0, 0
    for i in eachindex(use)
        use[i] || continue
        sa2 = eps2[i] / tau^2
        for s in 2:min(Lmax[i] - 1, u_cnt - from_u[i])
            u0 = u_cnt - s # step-detector z-score over s read intervals
            n0 = read_rows[u0]
            var = Pf_hist[n0, i] + (sa2 + 1 / inv_sax) / s + (sbt[i] + 1 / inv_sbx) * (s + 1) * (2s + 1) / (6s)
            z = abs((X[n, i] - X[n0, i]) / (s * tau) - y_hist[n0, i]) / sqrt(var)
            z > best && ((best, u0_best, i_best) = (z, u0, i))
        end
    end
    return u0_best, i_best
end

function _at_timescale(cc::ClockComparisons, algorithm::Symbol, tau_min::Union{Nothing,Vector{Float64}},
                       memory::Float64, bias::Symbol, wmax::Float64, outlier::Float64,
                       mode::Symbol, step_threshold::Float64, lmax::Union{Nothing,Int}, step_inflate::Float64)
    N, k = size(cc.x)
    at2 = algorithm === :at2
    at1 = algorithm === :at1 || at2
    tau0, r = cc.tau0, cc.x
    est_tmin = at1 && tau_min === nothing
    tmin = tau_min === nothing ? fill(tau0, k) : copy(tau_min)
    length(tmin) == k || throw(ArgumentError("timescale: $(length(tmin)) tau_min values for $k clocks"))
    turned = est_tmin ? falses(k) : trues(k) # true once RWFM upturn seen (or tau_min given explicitly)
    mf = at1 ? Float64[_filter_constant(t, tau0) for t in tmin] : zeros(k)
    sbt = zeros(k)
    Pf = zeros(k)
    at2_inited = falses(k)

    X, Y, W, E = fill(NaN, N, k), fill(NaN, N, k), zeros(N, k), fill(NaN, N, k)
    ok = isfinite.(r[1, :])
    n_ok = count(ok)
    m0 = sum(r[1, ok]) / n_ok
    @inbounds for i in 1:k
        if ok[i]
            X[1, i] = r[1, i] - m0
            Y[1, i] = 0.0
            W[1, i] = 1.0 / n_ok
        end
    end
    seen = Vector{Bool}(ok)
    stage = Int[ok[i] ? 1 : 0 for i in 1:k] # 0=unseen, 1=phase aligned, 2=frequency initialized
    is_late = falses(k)
    join_row = Int[ok[i] ? 1 : 0 for i in 1:k]
    late_obs = zeros(Int, k)
    eps2 = ones(k)
    y = zeros(k)
    n_eps = zeros(Int, k)
    n_y = zeros(Int, k)
    have_var = !at1
    warm_init = 12
    warm_late = 18

    max_oct = at1 ? max(1, floor(Int, log2(max(N, 2)))) : 1
    npairs = k * (k - 1) ÷ 2
    S_pair = zeros(npairs, max_oct)
    C_pair = zeros(Int, npairs, max_oct)
    S_mat = Matrix{Float64}(undef, k, k)
    A_mat = Matrix{Float64}(undef, k, k)
    b_vec = Vector{Float64}(undef, k)
    v_buf = Vector{Float64}(undef, k)
    best_s = fill(Inf, k)
    falling = falses(k)

    read_rows = Int[1]
    sizehint!(read_rows, N)
    c_step = 0 # causal minimum spacing between consecutive active read epochs
    prev = 1

    Lmax = mode === :none ? Int[] : [lmax === nothing ? max(4, round(Int, t / tau0)) : lmax for t in tmin]
    eps2_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    y_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    Pf_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    tmin_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    sbt_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    neps_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    ny_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    stage_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    late_hist = mode === :none ? falses(0, 0) : falses(N, k)
    lobs_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    jrow_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    at2i_hist = mode === :none ? falses(0, 0) : falses(N, k)
    mf_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    turned_hist = mode === :none ? falses(0, 0) : falses(N, k)
    ju_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    prev_hist = mode === :none ? Int[] : ones(Int, N)
    blocked, replay, joined_u = zeros(Int, k), 0, ones(Int, k)
    blocked_u = zeros(Int, k)
    is_real = mode === :real
    Xo, Yo, Wo, Eo = is_real ? (fill(NaN, N, k), fill(NaN, N, k), zeros(N, k), fill(NaN, N, k)) : (X, Y, W, E)
    issued, pending, shift = 0, false, 0.0

    xhat = Vector{Float64}(undef, k)
    read = Vector{Bool}(undef, k)
    use = Vector{Bool}(undef, k)
    had = Vector{Bool}(undef, k)
    d_out = Vector{Float64}(undef, k)
    keep = Vector{Bool}(undef, k)
    d_use = Vector{Float64}(undef, k)
    wu = Vector{Float64}(undef, k)
    capped_buf = Vector{Bool}(undef, k)
    from_u = Vector{Int}(undef, k)

    n = 2
    while n <= N
        if is_real && n - 1 > issued
            if pending
                shift = _real_shift(Xo, X, r, prev_hist[issued], k)
                pending = false
            end
            _flush_real_row!(Xo, Yo, Wo, Eo, X, Y, W, E, n - 1, shift, k)
            issued = n - 1
        end
        if mode !== :none
            @inbounds for i in 1:k
                eps2_hist[n - 1, i] = eps2[i]
                y_hist[n - 1, i] = y[i]
                Pf_hist[n - 1, i] = Pf[i]
                tmin_hist[n - 1, i] = tmin[i]
                sbt_hist[n - 1, i] = sbt[i]
                neps_hist[n - 1, i] = n_eps[i]
                ny_hist[n - 1, i] = n_y[i]
                stage_hist[n - 1, i] = stage[i]
                late_hist[n - 1, i] = is_late[i]
                lobs_hist[n - 1, i] = late_obs[i]
                jrow_hist[n - 1, i] = join_row[i]
                at2i_hist[n - 1, i] = at2_inited[i]
                mf_hist[n - 1, i] = mf[i]
                turned_hist[n - 1, i] = turned[i]
                ju_hist[n - 1, i] = joined_u[i]
            end
            prev_hist[n - 1] = prev
        end
        @inbounds for i in 1:k
            n == blocked[i] + 1 && (eps2[i] *= step_inflate)
        end
        n_use = 0
        any_had = false
        @inbounds for i in 1:k
            xi = X[n - 1, i] + y[i] * tau0
            xhat[i] = xi
            ri = isfinite(r[n, i])
            read[i] = ri
            hi = ri && isfinite(xi)
            had[i] = hi
            any_had |= hi
            ui = ri && seen[i] && !is_late[i] && n > blocked[i]
            use[i] = ui
            n_use += ui
        end
        if n_use == 0
            @inbounds for i in 1:k
                ui = had[i] && !is_late[i] && n > blocked[i]
                use[i] = ui
                n_use += ui
            end
        end
        if n_use == 0 # hand-over: promote late clocks with >= 2 prior readings when no other clock can carry the scale
            @inbounds for i in 1:k
                ui = had[i] && is_late[i] && late_obs[i] >= 2 && n > blocked[i]
                use[i] = ui
                n_use += ui
            end
            if n_use > 0
                step_h = c_step == 0 ? (n - prev) : min(c_step, n - prev)
                dt_h = step_h * tau0
                j0 = n
                @inbounds for i in 1:k
                    use[i] && join_row[i] < j0 && (j0 = join_row[i])
                end
                if at1 && have_var
                    v_h = _time_variances!(S_mat, A_mat, b_vec, view(r, j0:n, :), max(1, step_h))
                    med_eps = 1.0
                    ne_cnt = 0
                    @inbounds for j in 1:k
                        if n_eps[j] > 0 && isfinite(eps2[j]) && eps2[j] > 0
                            ne_cnt += 1
                            d_use[ne_cnt] = eps2[j]
                        end
                    end
                    ne_cnt > 0 && (med_eps = _middle!(view(d_use, 1:ne_cnt)))
                    @inbounds for i in 1:k
                        use[i] || continue
                        if isfinite(v_h[i]) && v_h[i] > 0
                            eps2[i] = v_h[i]
                            n_eps[i] = min(10, max(1, late_obs[i] - 2))
                        else
                            se2, ce = 0.0, 0
                            for m in (join_row[i] + 2):(n - 1)
                                em = E[m, i]
                                if isfinite(em)
                                    se2 += em * em
                                    ce += 1
                                end
                            end
                            if ce > 0
                                eps2[i] = max(se2 / ce, floatmin())
                                n_eps[i] = min(10, ce)
                            else
                                eps2[i] = med_eps
                                n_eps[i] = 0
                            end
                        end
                        if at2
                            mf[i] = _filter_constant(max(tmin[i], dt_h), dt_h)
                            sbt[i] = (eps2[i] / dt_h^2) / (mf[i] * (mf[i] + 1))
                            Pf[i] = eps2[i] / dt_h^2
                            at2_inited[i] = true
                        end
                    end
                end
                @inbounds for i in 1:k
                    if use[i]
                        is_late[i] = false
                        n_y[i] = late_obs[i] - 1
                        joined_u[i] = length(read_rows) + 1
                    end
                end
            end
        end
        if at1 && have_var && isfinite(outlier) && n > 2 && n_use > 0
            nu_cnt = 0
            @inbounds for i in 1:k
                di = xhat[i] - r[n, i]
                d_out[i] = di
                if use[i]
                    nu_cnt += 1
                    d_use[nu_cnt] = di
                end
            end
            med = _middle!(view(d_use, 1:nu_cnt))
            nu_cnt = 0
            @inbounds for i in 1:k
                if use[i]
                    nu_cnt += 1
                    d_use[nu_cnt] = eps2[i]
                end
            end
            med_var = _middle!(view(d_use, 1:nu_cnt)) # variance of the median reference itself
            gap_out = c_step == 0 ? 1.0 : max(1.0, (n - prev) / c_step)
            n_keep = 0
            @inbounds for i in 1:k
                ki = use[i] && (abs(d_out[i] - med) <= outlier * sqrt(gap_out * (eps2[i] + med_var)))
                keep[i] = ki
                n_keep += ki
            end
            if n_keep > 0
                copyto!(use, keep)
                n_use = n_keep
            end
        end
        if n_use == 0 # all clocks dropped out or unstarted: free-run state prediction
            @inbounds for i in 1:k
                X[n, i] = xhat[i]
                Y[n, i] = y[i]
                W[n, i] = 0.0
                E[n, i] = NaN
            end
            if any_had
                copyto!(seen, had)
                prev = n
            end
            n += 1
            continue
        end

        step_n = n - prev
        c_step = c_step == 0 ? step_n : min(c_step, step_n)
        dt_nom = c_step * tau0
        dt = step_n * tau0
        push!(read_rows, n)
        u_cnt = length(read_rows)
        if at1 && n > replay
            max_o = est_tmin ? max_oct : 1
            for oct in 1:max_o
                m = 1 << (oct - 1)
                u_cnt > 2m || break
                n0, n1, n2 = read_rows[u_cnt], read_rows[u_cnt - m], read_rows[u_cnt - 2m]
                (n0 - n1 == n1 - n2) || continue
                pidx = 0
                @inbounds for i in 1:k, j in i+1:k
                    pidx += 1
                    (n0 > blocked[i] && n0 > blocked[j]) || continue
                    d = (r[n0, i] - r[n0, j]) - 2.0 * (r[n1, i] - r[n1, j]) + (r[n2, i] - r[n2, j])
                    if isfinite(d)
                        S_pair[pidx, oct] += d * d
                        C_pair[pidx, oct] += 1
                    end
                end
            end
            if est_tmin && u_cnt >= 18 &&
               (u_cnt == 18 || u_cnt == 32 ||
                (u_cnt <= 256 ? u_cnt % 16 == 0 : (u_cnt <= 1024 ? u_cnt % 64 == 0 : u_cnt % 256 == 0)))
                fill!(best_s, Inf)
                fill!(tmin, dt_nom)
                fill!(falling, false)
                fill!(turned, false)
                for oct in 1:max_oct
                    m = 1 << (oct - 1)
                    u_cnt - 2m >= 16 || break
                    _solve_nch!(v_buf, S_mat, A_mat, b_vec, S_pair, C_pair, oct, k)
                    for i in 1:k
                        s = sqrt(v_buf[i]) / m
                        if isfinite(s)
                            if s < best_s[i] && (10m <= u_cnt || falling[i])
                                falling[i] = true
                                best_s[i] = s
                                tmin[i] = m * dt_nom
                            elseif isfinite(best_s[i]) && 10m <= u_cnt && s > best_s[i]
                                falling[i] = false
                                turned[i] = true # observed ADEV upturn into RWFM
                            else
                                falling[i] = false
                            end
                        else
                            falling[i] = false
                        end
                    end
                end
                for i in 1:k
                    mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                    at2 && at2_inited[i] && (sbt[i] = (eps2[i] / dt_nom^2) / (mf[i] * (mf[i] + 1)))
                    mode !== :none && lmax === nothing && (Lmax[i] = max(4, round(Int, max(tmin[i], dt_nom) / dt_nom)))
                end
            end
        end
        if at1 && u_cnt == 2
            est_tmin && fill!(tmin, dt_nom)
            for i in 1:k
                mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                mode !== :none && lmax === nothing && (Lmax[i] = max(4, round(Int, max(tmin[i], dt_nom) / dt_nom)))
            end
        end

        wsum = 0.0
        inv_eps_sum = 0.0
        @inbounds for i in 1:k
            if use[i]
                wi = (at1 && have_var) ? 1.0 / eps2[i] : 1.0
                wu[i] = wi
                wsum += wi
                (at1 && have_var) && (inv_eps_sum += 1.0 / eps2[i])
            else
                wu[i] = 0.0
            end
        end
        @inbounds for i in 1:k
            wu[i] /= wsum
        end
        eps_x2 = (at1 && have_var) ? 1.0 / inv_eps_sum : 0.0 # harmonic ensemble prediction variance
        _cap_weights!(wu, max(wmax, 1 / n_use), capped_buf)
        u = 0.0
        @inbounds for i in 1:k
            use[i] && (u += wu[i] * (xhat[i] - r[n, i])) # weighted ensemble offset z - r_ref
        end

        N_tau_step = memory / dt_nom # nominal-step memory (one post-gap reading carries one dof)
        gap_ratio = dt / dt_nom # white-FM variance scales linearly with elapsed steps across a common gap
        @inbounds for i in 1:k
            if read[i] && stage[i] == 0 # brand-new late clock, 1st reading
                X[n, i] = r[n, i] + u
                stage[i] = 1
                is_late[i] = true
                join_row[i] = n
                joined_u[i] = u_cnt
                late_obs[i] = 1
                E[n, i] = NaN
            elseif read[i] && !seen[i] && !use[i] # returning after a gap
                X[n, i] = r[n, i] + u
                joined_u[i] = u_cnt
                E[n, i] = NaN
            elseif read[i]
                X[n, i] = r[n, i] + u
                if stage[i] == 1 # 2nd reading: initialize causal frequency relative to scale
                    y[i] = (X[n, i] - X[join_row[i], i]) / ((n - join_row[i]) * tau0)
                    n_y[i] = 1
                    stage[i] = 2
                    joined_u[i] = u_cnt
                    is_late[i] && (late_obs[i] += 1)
                    E[n, i] = NaN
                elseif is_late[i] # late clock characterization at zero weight
                    late_obs[i] += 1
                    E[n, i] = X[n, i] - xhat[i]
                    y[i] = (X[n, i] - X[join_row[i], i]) / ((n - join_row[i]) * tau0)
                    if late_obs[i] >= warm_late
                        is_late[i] = false
                        n_y[i] = late_obs[i] - 1
                        joined_u[i] = u_cnt
                        if at1
                            v_l = _time_variances!(S_mat, A_mat, b_vec, view(r, join_row[i]:n, :), c_step)
                            if isfinite(v_l[i]) && v_l[i] > 0
                                eps2[i] = v_l[i]
                            else
                                eps2[i] = max(E[n, i]^2 / gap_ratio, eps_x2, floatmin())
                            end
                            n_eps[i] = 10
                            if at2
                                mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                                sbt[i] = (eps2[i] / dt_nom^2) / (mf[i] * (mf[i] + 1))
                                Pf[i] = eps2[i] / dt_nom^2
                                at2_inited[i] = true
                            end
                        end
                    end
                else
                    E[n, i] = X[n, i] - xhat[i]
                    est = use[i] || n <= blocked[i]
                    if at1 && have_var && est && n_use > 1 # sole active clock's error against itself is zero
                        if bias === :paper
                            e_norm = abs(E[n, i]) / sqrt(gap_ratio)
                            ehat2 = (e_norm + (use[i] ? 2eps_x2 / sqrt(2π * eps2[i]) : 0.0))^2
                            n_eps[i] += 1
                            n_eff = min(Float64(n_eps[i] - 1)^0.75, N_tau_step) # sub-linear causal warm-up to memory
                            eps2[i] = max((ehat2 + n_eff * eps2[i]) / (1.0 + n_eff), floatmin())
                        else
                            other_w = 0.0 # compute 1 - w_i without cancellation or a 0.999 cap
                            for j in 1:k
                                j != i && (other_w += wu[j])
                            end
                            if other_w > 0.0
                                ehat2 = (E[n, i]^2 / gap_ratio) / other_w
                                n_eps[i] += 1
                                n_eff = min(Float64(n_eps[i] - 1)^0.75, N_tau_step)
                                eps2[i] = max((ehat2 + n_eff * eps2[i]) / (1.0 + n_eff), floatmin())
                            end
                        end
                    end
                    if est
                        yhat = (X[n, i] - X[prev, i]) / dt
                        n_y[i] += 1
                        if at2 && at2_inited[i]
                            sa2 = eps2[i] / (dt_nom * dt) # 1-step Kalman gain for RWFM + white phase
                            Phat = Pf[i] + sbt[i] * (dt / dt_nom)
                            y[i] = (sa2 * y[i] + Phat * yhat) / (sa2 + Phat)
                            Pf[i] = sa2 * Phat / (sa2 + Phat)
                        elseif at1
                            # Pure WFM before any RWFM upturn averages all steps seen so far;
                            # once tau_min is known/detected, clamp at Weiss & Weissert Eq. (10).
                            m_eff = turned[i] ? min(Float64(n_y[i] - 1), max(0.0, _filter_constant(tmin[i], dt))) :
                                    Float64(n_y[i] - 1)
                            y[i] = (m_eff * y[i] + yhat) / (m_eff + 1.0)
                        else
                            y[i] = yhat
                        end
                    end
                end
            else
                X[n, i] = xhat[i]
                E[n, i] = NaN
            end
        end
        if at1 && !have_var && u_cnt >= warm_init # seed causal NCH variances once initial pairs accumulate
            _solve_nch!(v_buf, S_mat, A_mat, b_vec, S_pair, C_pair, 1, k)
            ok_v = filter(s -> isfinite(s) && s > 0, v_buf)
            if !isempty(ok_v)
                max_ok = maximum(ok_v)
                for i in 1:k
                    good = isfinite(v_buf[i]) && v_buf[i] > 0
                    eps2[i] = good ? v_buf[i] : max_ok
                    n_eps[i] = good ? 10 : 1
                    if at2
                        mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                        sbt[i] = (eps2[i] / dt_nom^2) / (mf[i] * (mf[i] + 1))
                        Pf[i] = eps2[i] / dt_nom^2
                        at2_inited[i] = true
                    end
                end
                have_var = true
            end
        end
        copyto!(seen, read)
        prev = n
        @inbounds for i in 1:k
            Y[n, i] = y[i]
            W[n, i] = wu[i]
        end
        if mode !== :none && have_var && n > replay
            @inbounds for i in 1:k
                from_u[i] = max(blocked_u[i] + 1, joined_u[i], warm_init)
            end
            u0, i0 = _at2_step(X, y_hist, Pf_hist, eps2, sbt, use,
                               from_u, Lmax, read_rows, u_cnt, n, dt_nom, step_threshold)
            if i0 > 0 # detected step: rewind and rerun without clock i0
                n0 = read_rows[u0]
                blocked[i0] = n0 + max(1, round(Int, tmin[i0] / tau0))
                blocked_u[i0] = u0 + max(1, round(Int, tmin[i0] / dt_nom))
                replay = n
                pending = is_real
                @inbounds for i in 1:k
                    eps2[i] = eps2_hist[n0, i]
                    y[i] = y_hist[n0, i]
                    Pf[i] = Pf_hist[n0, i]
                    tmin[i] = tmin_hist[n0, i]
                    sbt[i] = sbt_hist[n0, i]
                    n_eps[i] = neps_hist[n0, i]
                    n_y[i] = ny_hist[n0, i]
                    stage[i] = stage_hist[n0, i]
                    is_late[i] = late_hist[n0, i]
                    late_obs[i] = lobs_hist[n0, i]
                    join_row[i] = jrow_hist[n0, i]
                    at2_inited[i] = at2i_hist[n0, i]
                    mf[i] = mf_hist[n0, i]
                    turned[i] = turned_hist[n0, i]
                    joined_u[i] = ju_hist[n0, i]
                end
                Pf[i0] = eps2[i0] / dt_nom^2
                prev = prev_hist[n0]
                resize!(read_rows, u0)
                @inbounds for i in 1:k
                    seen[i] = isfinite(r[prev, i])
                end
                n = n0 + 1
                continue
            end
        end
        n += 1
    end
    if is_real && N > issued
        pending && (shift = _real_shift(Xo, X, r, prev_hist[issued], k))
        for m in issued+1:N
            _flush_real_row!(Xo, Yo, Wo, Eo, X, Y, W, E, m, shift, k)
        end
    end
    @inbounds for i in eachindex(Xo)
        isnan(Xo[i]) && (Yo[i] = NaN)
    end
    return TimescaleResult(algorithm, cc, collect((0:N-1) .* tau0), Xo, Yo, Wo, Eo, Xo)
end
