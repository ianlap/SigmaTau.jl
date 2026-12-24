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

@inline function _oct_dof(M_eff::Float64, m::Int)
    fm = Float64(m) # SP 1065 Table 5 WFM overlapping AVAR EDF
    return max(1.0, (1.5 * M_eff / fm) * (4.0 * fm * fm / (4.0 * fm * fm + 5.0)))
end

@inline function _ring_block_size(N_mem::Float64, m::Int)
    if isfinite(N_mem) && N_mem < 1e15
        w_oct = max(round(Int, N_mem), 8 * m)
        return max(4, cld(w_oct, 4))
    end
    return typemax(Int) ÷ 4 # effectively infinite window when memory/dt_read is unbounded
end

@inline function _ring_query(S_ring::Array{Float64,3}, C_ring::Array{Int,3},
                             head::Matrix{Int}, pidx::Int, oct::Int, B::Int)
    h = head[pidx, oct]
    c_cur = C_ring[pidx, oct, h]
    s_tot = S_ring[pidx, oct, h]
    c_tot = Float64(c_cur)
    oldest = mod1(h + 1, 4)
    frac = max(0.0, 1.0 - c_cur / Float64(B))
    @inbounds for slot in 1:4
        slot == h && continue
        if slot == oldest
            s_tot += frac * S_ring[pidx, oct, slot]
            c_tot += frac * C_ring[pidx, oct, slot]
        else
            s_tot += S_ring[pidx, oct, slot]
            c_tot += Float64(C_ring[pidx, oct, slot])
        end
    end
    return s_tot, c_tot
end

# Closed-form exact 2- or 3-parameter nonnegative least squares over active subsets (zero alloc, trim-safe)
function _nnls3(g11::Float64, g12::Float64, g13::Float64, g22::Float64, g23::Float64, g33::Float64,
                h1::Float64, h2::Float64, h3::Float64, yWy::Float64, ncols::Int)
    best_sse = yWy
    t1, t2, t3 = 0.0, 0.0, 0.0
    # 1-variable subsets
    if g11 > 0.0 && h1 > 0.0
        a = h1 / g11; sse = yWy - a * h1
        if sse < best_sse; best_sse = sse; t1 = a; t2 = 0.0; t3 = 0.0; end
    end
    if g22 > 0.0 && h2 > 0.0
        a = h2 / g22; sse = yWy - a * h2
        if sse < best_sse; best_sse = sse; t1 = 0.0; t2 = a; t3 = 0.0; end
    end
    if ncols == 3 && g33 > 0.0 && h3 > 0.0
        a = h3 / g33; sse = yWy - a * h3
        if sse < best_sse; best_sse = sse; t1 = 0.0; t2 = 0.0; t3 = a; end
    end
    # 2-variable subsets (with tiny relative ridge for numerical stability)
    r11 = g11 * (1.0 + 1e-12) + 1e-30
    r22 = g22 * (1.0 + 1e-12) + 1e-30
    r33 = g33 * (1.0 + 1e-12) + 1e-30
    det12 = r11 * r22 - g12 * g12
    if det12 > 0.0
        a1 = (r22 * h1 - g12 * h2) / det12
        a2 = (r11 * h2 - g12 * h1) / det12
        if isfinite(a1) && isfinite(a2) && a1 >= 0.0 && a2 >= 0.0
            sse = yWy - (a1 * h1 + a2 * h2)
            if sse < best_sse; best_sse = sse; t1 = a1; t2 = a2; t3 = 0.0; end
        end
    end
    if ncols == 3
        det13 = r11 * r33 - g13 * g13
        if det13 > 0.0
            a1 = (r33 * h1 - g13 * h3) / det13
            a3 = (r11 * h3 - g13 * h1) / det13
            if isfinite(a1) && isfinite(a3) && a1 >= 0.0 && a3 >= 0.0
                sse = yWy - (a1 * h1 + a3 * h3)
                if sse < best_sse; best_sse = sse; t1 = a1; t2 = 0.0; t3 = a3; end
            end
        end
        det23 = r22 * r33 - g23 * g23
        if det23 > 0.0
            a2 = (r33 * h2 - g23 * h3) / det23
            a3 = (r22 * h3 - g23 * h2) / det23
            if isfinite(a2) && isfinite(a3) && a2 >= 0.0 && a3 >= 0.0
                sse = yWy - (a2 * h2 + a3 * h3)
                if sse < best_sse; best_sse = sse; t1 = 0.0; t2 = a2; t3 = a3; end
            end
        end
        # 3-variable subset
        c11 = r22 * r33 - g23 * g23
        c12 = g13 * g23 - g12 * r33
        c13 = g12 * g23 - g13 * r22
        c22 = r11 * r33 - g13 * g13
        c23 = g12 * g13 - r11 * g23
        c33 = r11 * r22 - g12 * g12
        det3 = r11 * c11 + g12 * c12 + g13 * c13
        if det3 > 0.0
            a1 = (c11 * h1 + c12 * h2 + c13 * h3) / det3
            a2 = (c12 * h1 + c22 * h2 + c23 * h3) / det3
            a3 = (c13 * h1 + c23 * h2 + c33 * h3) / det3
            if isfinite(a1) && isfinite(a2) && isfinite(a3) && a1 >= 0.0 && a2 >= 0.0 && a3 >= 0.0
                sse = yWy - (a1 * h1 + a2 * h2 + a3 * h3)
                if sse < best_sse; best_sse = sse; t1 = a1; t2 = a2; t3 = a3; end
            end
        end
    end
    return t1, t2, t3
end

# 4-step Gamma quasi-MLE (IRLS NNLS) for pairwise AVAR: P/m^2 + A/m [+ C*m].
# Returns (a_hat, c_hat, deviance, var_a, var_c) in unscaled phase^2 units.
function _gamma_fit3(fm::Vector{Float64}, y::Vector{Float64}, nu::Vector{Float64},
                     ys::Vector{Float64}, w::Vector{Float64}, no::Int, ncols::Int)
    @inbounds for o in 1:no
        ys[o] = y[o]
    end
    s_scale = _middle!(view(ys, 1:no))
    (isfinite(s_scale) && s_scale > 0.0) || return 0.0, 0.0, Inf, Inf, Inf
    @inbounds for o in 1:no
        ys[o] = y[o] / s_scale
    end
    y0_ref = ys[1]
    @inbounds for o in 1:no
        floor_y = max(ys[o], 0.25 * y0_ref / fm[o])
        w[o] = nu[o] / (2.0 * max(floor_y, 1e-15)^2)
    end
    t1, t2, t3 = 0.0, 0.0, 0.0
    for _ in 1:4
        g11 = g12 = g13 = g22 = g23 = g33 = 0.0
        h1 = h2 = h3 = yWy = 0.0
        @inbounds for o in 1:no
            wo = w[o]
            yo = ys[o]
            m = fm[o]
            x1 = 1.0 / (m * m)
            x2 = 1.0 / m
            x3 = ncols == 3 ? m : 0.0
            yWy += wo * yo * yo
            h1 += wo * x1 * yo
            h2 += wo * x2 * yo
            g11 += wo * x1 * x1
            g12 += wo * x1 * x2
            g22 += wo * x2 * x2
            if ncols == 3
                h3 += wo * x3 * yo
                g13 += wo * x1 * x3
                g23 += wo * x2 * x3
                g33 += wo * x3 * x3
            end
        end
        t1, t2, t3 = _nnls3(g11, g12, g13, g22, g23, g33, h1, h2, h3, yWy, ncols)
        @inbounds for o in 1:no
            m = fm[o]
            yh = max(t1 / (m * m) + t2 / m + (ncols == 3 ? t3 * m : 0.0), 1e-15)
            w[o] = nu[o] / (2.0 * yh * yh)
        end
    end
    dev = 0.0
    f11 = f12 = f13 = f22 = f23 = f33 = 0.0
    @inbounds for o in 1:no
        m = fm[o]
        yh = max(t1 / (m * m) + t2 / m + (ncols == 3 ? t3 * m : 0.0), 1e-15)
        dev += nu[o] * (ys[o] / yh + log(yh / max(ys[o], 1e-30)) - 1.0)
        if ncols == 3
            wo = 0.5 * nu[o] / (yh * yh)
            x1 = 1.0 / (m * m); x2 = 1.0 / m; x3 = m
            f11 += wo * x1 * x1; f12 += wo * x1 * x2; f13 += wo * x1 * x3
            f22 += wo * x2 * x2; f23 += wo * x2 * x3; f33 += wo * x3 * x3
        end
    end
    var_a = Inf
    var_c = Inf
    if ncols == 3
        r11 = f11 + 1e-12 * max(f11, 1e-30)
        r22 = f22 + 1e-12 * max(f22, 1e-30)
        r33 = f33 + 1e-12 * max(f33, 1e-30)
        c11 = r22 * r33 - f23 * f23
        c12 = f13 * f23 - f12 * r33
        c13 = f12 * f23 - f13 * r22
        c22 = r11 * r33 - f13 * f13
        c33 = r11 * r22 - f12 * f12
        det3 = r11 * c11 + f12 * c12 + f13 * c13
        if det3 > 0.0
            s2 = s_scale * s_scale
            var_a = (c22 > 0.0 && isfinite(c22 / det3)) ? (c22 / det3) * s2 : Inf
            var_c = (c33 > 0.0 && isfinite(c33 / det3)) ? (c33 / det3) * s2 : Inf
        end
    end
    return t2 * s_scale, t3 * s_scale, dev, var_a, var_c
end

# Weighted N-cornered hat returning per-clock estimate, standard error and pairwise min bound.
function _nch_wls_var!(v::Vector{Float64}, se::Vector{Float64}, smin::Vector{Float64},
                       A::Matrix{Float64}, b::Vector{Float64},
                       V_pair::Matrix{Float64}, Var_pair::Matrix{Float64}, k::Int)
    fill!(A, 0.0)
    fill!(b, 0.0)
    fill!(smin, Inf)
    @inbounds for i in 1:k, j in (i + 1):k
        vij = V_pair[i, j]
        var_ij = Var_pair[i, j]
        (isfinite(vij) && isfinite(var_ij) && var_ij > 0.0) || continue
        w = 1.0 / var_ij
        A[i, i] += w; A[j, j] += w
        A[i, j] += w; A[j, i] += w
        b[i] += w * vij; b[j] += w * vij
        if vij >= 0.0
            vij < smin[i] && (smin[i] = vij)
            vij < smin[j] && (smin[j] = vij)
        end
    end
    fill!(v, NaN)
    fill!(se, Inf)
    nu = 0
    @inbounds for i in 1:k
        A[i, i] > 0.0 && (nu += 1)
    end
    if nu == 2
        i1 = 0; i2 = 0
        @inbounds for i in 1:k
            if A[i, i] > 0.0
                i1 == 0 ? (i1 = i) : (i2 = i)
            end
        end
        v[i1] = v[i2] = 0.5 * V_pair[i1, i2]
        se[i1] = se[i2] = 0.5 * sqrt(Var_pair[i1, i2])
    elseif nu > 2
        idx = Vector{Int}(undef, nu)
        p = 0
        @inbounds for i in 1:k
            if A[i, i] > 0.0
                p += 1
                idx[p] = i
            end
        end
        Au = Matrix{Float64}(undef, nu, nu)
        bu = Vector{Float64}(undef, nu)
        @inbounds for r in 1:nu
            ir = idx[r]
            bu[r] = b[ir]
            for c in 1:nu
                Au[r, c] = A[ir, idx[c]]
            end
            Au[r, r] *= (1.0 + 1e-12)
        end
        F = lu!(Au; check=false)
        if issuccess(F)
            vu = F \ bu
            rhs = zeros(nu)
            @inbounds for r in 1:nu
                i = idx[r]
                v[i] = vu[r]
                fill!(rhs, 0.0)
                rhs[r] = 1.0
                col = F \ rhs
                se[i] = sqrt(max(0.0, col[r]))
            end
        end
    end
    return nothing
end

# Causal online tau_min update from 4-slot sliding-window pairwise octave variances:
# fits P/m^2 + A/m + C*m per pair by Gamma quasi-MLE with LRT gate (D_crit = 10) and WLS NCH (z_c = 1.25).
function _update_tau_min!(tmin::Vector{Float64}, turned::BitVector,
                          S_ring::Array{Float64,3}, C_ring::Array{Int,3}, R_head::Matrix{Int},
                          eps2::Vector{Float64}, have_var::Bool, u_cnt::Int, max_oct::Int,
                          dt_read::Float64, dt_nom::Float64, N_mem::Float64, k::Int,
                          A_mat::Matrix{Float64}, b_vec::Vector{Float64},
                          A_pair::Matrix{Float64}, VarA_pair::Matrix{Float64},
                          C_pair_m::Matrix{Float64}, VarC_pair::Matrix{Float64},
                          a_hat::Vector{Float64}, se_a::Vector{Float64}, smin_a::Vector{Float64},
                          c_hat::Vector{Float64}, se_c::Vector{Float64}, smin_c::Vector{Float64},
                          fm_buf::Vector{Float64}, y_buf::Vector{Float64}, nu_buf::Vector{Float64},
                          ys_buf::Vector{Float64}, w_buf::Vector{Float64})
    n_valid = 0
    m_cap = 1.0
    for oct in 1:max_oct
        m = 1 << (oct - 1)
        u_cnt - 2m >= max(16, 10m) || break
        n_valid += 1
        m_cap = Float64(m)
    end
    if n_valid < 3
        tm_early = max(dt_read, (u_cnt ÷ 4) * dt_read)
        @inbounds for i in 1:k
            turned[i] = false
            tmin[i] = tm_early
        end
        return nothing
    end
    fill!(A_pair, NaN); fill!(VarA_pair, NaN)
    fill!(C_pair_m, NaN); fill!(VarC_pair, NaN)
    pidx = 0
    for i in 1:k, j in (i + 1):k
        pidx += 1
        no_p = 0
        @inbounds for oct in 1:n_valid
            m = 1 << (oct - 1)
            B_oct = _ring_block_size(N_mem, m)
            sw, cw = _ring_query(S_ring, C_ring, R_head, pidx, oct, B_oct)
            if cw >= max(8.0, 6.0 * m) && sw > 0.0
                no_p += 1
                fm = Float64(m)
                fm_buf[no_p] = fm
                y_buf[no_p] = sw / (2.0 * cw * fm * fm)
                nu_buf[no_p] = _oct_dof(cw, m)
            end
        end
        no_p >= 3 || continue
        _, _, dev_null, _, _ = _gamma_fit3(fm_buf, y_buf, nu_buf, ys_buf, w_buf, no_p, 2)
        a_ij, c_ij, dev_full, va_ij, vc_ij = _gamma_fit3(fm_buf, y_buf, nu_buf, ys_buf, w_buf, no_p, 3)
        lrt = max(0.0, dev_null - dev_full)
        A_pair[i, j] = A_pair[j, i] = a_ij
        VarA_pair[i, j] = VarA_pair[j, i] = max(va_ij, (0.05 * a_ij)^2)
        C_pair_m[i, j] = C_pair_m[j, i] = lrt >= 10.0 ? c_ij : 0.0
        VarC_pair[i, j] = VarC_pair[j, i] = vc_ij
    end
    _nch_wls_var!(a_hat, se_a, smin_a, A_mat, b_vec, A_pair, VarA_pair, k)
    _nch_wls_var!(c_hat, se_c, smin_c, A_mat, b_vec, C_pair_m, VarC_pair, k)
    m_upper = Float64(max(u_cnt, 16))
    @inbounds for i in 1:k
        ai = if isfinite(a_hat[i]) && a_hat[i] > 0.0 && a_hat[i] <= smin_a[i] && a_hat[i] > se_a[i]
            a_hat[i]
        elseif have_var && isfinite(eps2[i]) && eps2[i] > 0.0
            eps2[i] * (dt_read / dt_nom) # per reading, as the octave variances
        elseif isfinite(smin_a[i]) && smin_a[i] > 0.0
            0.5 * smin_a[i]
        else
            NaN # white FM level unknown: no crossover to report
        end
        has_c = ai > 0.0 && isfinite(c_hat[i]) && c_hat[i] > 0.0 && (k == 2 || c_hat[i] > 1.25 * se_c[i])
        ci = has_c ? min(c_hat[i], isfinite(smin_c[i]) && smin_c[i] > 0.0 ? smin_c[i] : c_hat[i]) : 0.0
        if k == 2 && !(isfinite(smin_c[i]) && smin_c[i] > 0.0)
            has_c = false
            ci = 0.0
        end
        if has_c && ci > 0.0
            m_est = clamp(sqrt(ai / ci), 1.0, m_upper)
            turned[i] = true
            tmin[i] = m_est * dt_read
        else
            turned[i] = false
            tmin[i] = m_cap * dt_read
        end
    end
    return nothing
end

# Median of the last 9 reading intervals: turns times into numbers of readings, which one close pair must not change.
function _reading_interval!(buf::Vector{Float64}, read_rows::Vector{Int}, tau0::Float64)
    u = length(read_rows)
    m = min(length(buf), u - 1)
    @inbounds for j in 1:m
        buf[j] = read_rows[u - j + 1] - read_rows[u - j]
    end
    return _middle!(view(buf, 1:m)) * tau0
end

# Variances per nominal step (white FM and frequency random walk) scale with the step, their histories too.
function _rescale_variances!(eps2::Vector{Float64}, sbt::Vector{Float64}, eps2_hist::Matrix{Float64},
                             sbt_hist::Matrix{Float64}, ratio::Float64, n::Int)
    eps2 .*= ratio
    sbt .*= ratio
    @inbounds for i in axes(eps2_hist, 2), m in 1:min(n - 1, size(eps2_hist, 1))
        eps2_hist[m, i] *= ratio
        sbt_hist[m, i] *= ratio
    end
    return nothing
end

@inline function _at2_sbt(eps2_i::Float64, mf_i::Float64, n_y_i::Int, dt_nom::Float64,
                          est_tmin::Bool, turned_i::Bool)
    m_u = (est_tmin && !turned_i) ? max(mf_i, 0.12 * Float64(max(n_y_i, 2))) : mf_i
    return (eps2_i / dt_nom^2) / (m_u * (m_u + 1.0))
end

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

# Normal deviate with the tail of Student's t at nu degrees of freedom, within 0.5 % for nu >= 10: the variance
# of a clock rests on few readings early in the record.
function _t_to_normal(t::Float64, nu::Int)
    f = Float64(max(nu, 1))
    return (8f + 1) / (8f + 3) * sqrt(f * log1p(t^2 / f))
end

function _third_smallest(v::Vector{Int}, use::Vector{Bool})
    a = b = c = typemax(Int)
    for i in eachindex(use)
        use[i] || continue
        x = v[i]
        x < a ? ((a, b, c) = (x, a, b)) : x < b ? ((b, c) = (x, b)) : x < c && (c = x)
    end
    return c
end

function _at2_step(X::Matrix{Float64}, y_hist::Matrix{Float64}, Pf_hist::Matrix{Float64},
                   eps2_hist::Matrix{Float64}, sbt_hist::Matrix{Float64}, neps_hist::Matrix{Int},
                   eps2::Vector{Float64}, sbt::Vector{Float64}, use::Vector{Bool},
                   from_u::Vector{Int}, u_min::Int, Lmax::Vector{Int}, read_rows::Vector{Int},
                   u_cnt::Int, n::Int, c_step::Int, tau::Float64, thr::Float64)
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
        for lag in 2:min(Lmax[i] - 1, u_cnt - max(from_u[i], u_min))
            u0 = u_cnt - lag
            n0 = read_rows[u0]
            s = (n - n0) / c_step # elapsed nominal steps, more than lag across a common gap
            sa2 = eps2_hist[n0, i] / tau^2 # of the window start: the step has inflated the present ones
            var = Pf_hist[n0, i] + (sa2 + 1 / inv_sax) / s + (sbt_hist[n0, i] + 1 / inv_sbx) * (s + 1) * (2s + 1) / (6s)
            t = abs((X[n, i] - X[n0, i]) / (s * tau) - y_hist[n0, i]) / sqrt(var)
            t > best || continue # the normal deviate is never larger
            z = _t_to_normal(t, neps_hist[n0, i])
            z > best && ((best, u0_best, i_best) = (z, u0, i))
        end
    end
    return u0_best, i_best
end

# Clock to blame for a step found over the window from epoch n0: the one that departs most from the inverse-variance
# mean of the others, with the variances at n0 because those after a step already carry its error.
function _at2_blame(X::Matrix{Float64}, y_hist::Matrix{Float64}, Pf_hist::Matrix{Float64},
                    eps2_hist::Matrix{Float64}, sbt_hist::Matrix{Float64}, use::Vector{Bool},
                    from_u::Vector{Int}, own_u::Vector{Int}, found_u::Vector{Int}, u0::Int, read_rows::Vector{Int},
                    Lmax::Vector{Int}, n::Int, c_step::Int, tau::Float64, dt_read::Float64, z_min::Float64,
                    i_found::Int)
    n0 = read_rows[u0]
    s = (n - n0) / c_step
    k = length(use)
    dev, prec = zeros(k), zeros(k)
    n_known, m_u, L, stepped = 0, 1, typemax(Int), false
    for i in 1:k
        use[i] && from_u[i] <= u0 || continue
        n_known += 1
        m_u = max(m_u, own_u[i])
        L = min(L, Lmax[i])
        stepped |= found_u[i] > 0
    end
    # After an earlier step, against the mean frequency of the clock over a stretch before the window, the same for all:
    # the estimate y of a clock back from its exclusion may still lag behind its own step. Not across a long common gap.
    if stepped
        m_u = max(m_u, u0 - L)
        while m_u < u0 && (n0 - read_rows[m_u]) / c_step * tau > 2L * dt_read
            m_u += 1
        end
    end
    own = stepped && u0 - m_u >= 10
    m0 = own ? read_rows[m_u] : n0
    l = (n0 - m0) / c_step
    for i in 1:k
        use[i] && from_u[i] <= u0 || continue
        y0 = own ? (X[n0, i] - X[m0, i]) / (l * tau) : y_hist[n0, i]
        v0 = own ? eps2_hist[n0, i] / (tau^2 * l) + sbt_hist[n0, i] * (l + 1) * (2l + 1) / (6l) : Pf_hist[n0, i]
        dev[i] = (X[n, i] - X[n0, i]) / (s * tau) - y0
        prec[i] = 1 / (v0 + eps2_hist[n0, i] / (tau^2 * s) + sbt_hist[n0, i] * (s + 1) * (2s + 1) / (6s))
    end
    n_known < 3 && return i_found # two clocks depart from each other by the same amount
    best, i_best = 0.0, i_found
    for i in 1:k
        prec[i] > 0 || continue
        p_rest = d_rest = 0.0
        for j in 1:k
            j == i && continue
            p_rest += prec[j]
            d_rest += prec[j] * dev[j]
        end
        z = abs(dev[i] - d_rest / p_rest) / sqrt(1 / prec[i] + 1 / p_rest)
        z > best && ((best, i_best) = (z, i))
    end
    # No clock changed its frequency: the estimate of the clock found lags behind its own old step.
    return own && best < z_min && found_u[i_found] > 0 ? i_found : i_best
end

function _at_timescale(cc::ClockComparisons, algorithm::Symbol, tau_min::Union{Nothing,Vector{Float64}},
                       memory::Float64, init_sigma::Union{Nothing,Vector{Float64}},
                       bias::Symbol, wmax::Float64, outlier::Float64,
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
    have_init = at1 && init_sigma !== nothing
    w_pending = falses(k) # clocks seeded at median init_sigma awaiting NCH replacement at warm_init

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
    provisional = falses(k) # carries the scale since a hand-over less than warm_late readings ago
    join_row = Int[ok[i] ? 1 : 0 for i in 1:k]
    late_obs = zeros(Int, k)
    eps2 = ones(k)
    y = zeros(k)
    n_eps = zeros(Int, k)
    n_y = zeros(Int, k)
    ny_eff = zeros(Float64, k) # continuous effective frequency averaging count for AT1
    have_var = !at1
    warm_init = 12
    seed_u = 0 # read epoch at which the starting variances were seeded
    init_seeded = false # whether init_sigma has been applied at u_cnt == 2
    init_dt_read = 0.0 # reading interval assumed when init_sigma seeded at u_cnt == 2
    init_seeded_flag = falses(k)
    warm_late = 18

    max_oct = est_tmin ? max(1, floor(Int, log2(max(N, 2)))) : 1
    npairs = k * (k - 1) ÷ 2
    S_pair = zeros(npairs, 1)
    C_pair = zeros(Int, npairs, 1)
    S_ring = est_tmin ? zeros(npairs, max_oct, 4) : zeros(0, 0, 0)
    C_ring = est_tmin ? zeros(Int, npairs, max_oct, 4) : zeros(Int, 0, 0, 0)
    R_head = est_tmin ? ones(Int, npairs, max_oct) : zeros(Int, 0, 0)
    S_mat = Matrix{Float64}(undef, k, k)
    A_mat = Matrix{Float64}(undef, k, k)
    b_vec = Vector{Float64}(undef, k)
    v_buf = Vector{Float64}(undef, k)
    A_pair = est_tmin ? Matrix{Float64}(undef, k, k) : zeros(0, 0)
    VarA_pair = est_tmin ? Matrix{Float64}(undef, k, k) : zeros(0, 0)
    C_pair_m = est_tmin ? Matrix{Float64}(undef, k, k) : zeros(0, 0)
    VarC_pair = est_tmin ? Matrix{Float64}(undef, k, k) : zeros(0, 0)
    a_hat = est_tmin ? Vector{Float64}(undef, k) : Float64[]
    se_a = est_tmin ? Vector{Float64}(undef, k) : Float64[]
    smin_a = est_tmin ? Vector{Float64}(undef, k) : Float64[]
    c_hat = est_tmin ? Vector{Float64}(undef, k) : Float64[]
    se_c = est_tmin ? Vector{Float64}(undef, k) : Float64[]
    smin_c = est_tmin ? Vector{Float64}(undef, k) : Float64[]
    fm_buf = est_tmin ? Vector{Float64}(undef, max_oct) : Float64[]
    y_buf = est_tmin ? Vector{Float64}(undef, max_oct) : Float64[]
    nu_buf = est_tmin ? Vector{Float64}(undef, max_oct) : Float64[]
    ys_buf = est_tmin ? Vector{Float64}(undef, max_oct) : Float64[]
    w_buf = est_tmin ? Vector{Float64}(undef, max_oct) : Float64[]

    read_rows = Int[1]
    sizehint!(read_rows, N)
    c_step = 0 # causal minimum spacing between consecutive active read epochs, the unit of the variances
    dt_buf = Vector{Float64}(undef, 9)
    dt_read = 0.0
    prev = 1

    Lmax = mode === :none ? Int[] : [lmax === nothing ? max(4, round(Int, t / tau0)) : lmax for t in tmin]
    eps2_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    y_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    Pf_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    tmin_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    sbt_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    neps_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    ny_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    nyeff_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    stage_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    late_hist = mode === :none ? falses(0, 0) : falses(N, k)
    prov_hist = mode === :none ? falses(0, 0) : falses(N, k)
    lobs_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    jrow_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    at2i_hist = mode === :none ? falses(0, 0) : falses(N, k)
    mf_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    turned_hist = mode === :none ? falses(0, 0) : falses(N, k)
    ju_hist = mode === :none ? zeros(Int, 0, 0) : zeros(Int, N, k)
    wpend_hist = (mode === :none || !have_init) ? falses(0, 0) : falses(N, k)
    init_flg_hist = (mode === :none || !have_init) ? falses(0, 0) : falses(N, k)
    init_dtr_hist = (mode === :none || !have_init) ? Float64[] : zeros(N)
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
    found_u = zeros(Int, k) # read epoch at which a step of the clock was last found
    own_u = Vector{Int}(undef, k)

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
                nyeff_hist[n - 1, i] = ny_eff[i]
                stage_hist[n - 1, i] = stage[i]
                late_hist[n - 1, i] = is_late[i]
                prov_hist[n - 1, i] = provisional[i]
                lobs_hist[n - 1, i] = late_obs[i]
                jrow_hist[n - 1, i] = join_row[i]
                at2i_hist[n - 1, i] = at2_inited[i]
                mf_hist[n - 1, i] = mf[i]
                turned_hist[n - 1, i] = turned[i]
                ju_hist[n - 1, i] = joined_u[i]
                have_init && (wpend_hist[n - 1, i] = w_pending[i])
                have_init && (init_flg_hist[n - 1, i] = init_seeded_flag[i])
            end
            have_init && (init_dtr_hist[n - 1] = init_dt_read)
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
        if any(provisional)
            carried, back = false, false
            @inbounds for i in 1:k
                provisional[i] && continue
                carried |= use[i]
                back |= had[i] && !is_late[i] && n > blocked[i]
            end
            @inbounds for i in 1:k
                provisional[i] || continue
                if back && !carried # an earlier clock is read again and takes the scale back
                    provisional[i] = false
                    is_late[i] = true
                    late_obs[i] = n_y[i] + 1
                    n_use -= use[i]
                    use[i] = false
                elseif length(read_rows) + 1 - joined_u[i] >= warm_late # read epochs since the hand-over
                    provisional[i] = false
                end
            end
        end
        if n_use == 0
            @inbounds for i in 1:k
                ui = had[i] && !is_late[i] && n > blocked[i]
                use[i] = ui
                n_use += ui
            end
        end
        hand_over = false
        if n_use == 0 # hand-over: promote late clocks with >= 2 prior readings when no other clock can carry the scale
            @inbounds for i in 1:k
                ui = had[i] && is_late[i] && late_obs[i] >= 2 && n > blocked[i]
                use[i] = ui
                n_use += ui
            end
            hand_over = n_use > 0
        end
        if n_use > 0
            step_n = n - prev
            if step_n < c_step && have_var # a closer pair of readings: convert the variances to the new unit
                _rescale_variances!(eps2, sbt, eps2_hist, sbt_hist, step_n / c_step, n)
            end
            c_step = c_step == 0 ? step_n : min(c_step, step_n)
        end
        if hand_over
            dt_h = c_step * tau0
            m_h = max(1, round(Int, (dt_read > 0 ? dt_read : dt_h) / tau0)) # rows between readings
            j0 = n
            @inbounds for i in 1:k
                use[i] && join_row[i] < j0 && (j0 = join_row[i])
            end
            if at1 && have_var
                v_h = _time_variances!(S_mat, A_mat, b_vec, view(r, j0:n, :), m_h)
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
                    si_init = have_init ? init_sigma[i] : NaN
                    if isfinite(si_init) && si_init > 0
                        dt_ref = dt_read > 0 ? dt_read : dt_h
                        eps2[i] = max(dt_h * dt_ref * si_init^2, floatmin())
                        n_eps[i] = 10
                        w_pending[i] = false
                    elseif isfinite(v_h[i]) && v_h[i] > 0
                        eps2[i] = v_h[i] * (c_step / m_h)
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
                            eps2[i] = max(se2 / ce * (c_step / m_h), floatmin())
                            n_eps[i] = min(10, ce)
                        else
                            eps2[i] = med_eps
                            n_eps[i] = 0
                        end
                    end
                    if at2
                        mf[i] = _filter_constant(max(tmin[i], dt_h), dt_h)
                        sbt[i] = _at2_sbt(eps2[i], mf[i], max(late_obs[i] - 1, 2), dt_h, est_tmin, turned[i])
                        Pf[i] = eps2[i] / dt_h^2
                        at2_inited[i] = true
                    end
                end
            end
            @inbounds for i in 1:k
                if use[i]
                    is_late[i] = false
                    provisional[i] = true
                    n_y[i] = late_obs[i] - 1
                    ny_eff[i] = Float64(n_y[i])
                    joined_u[i] = length(read_rows) + 1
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
            gap_out = (n - prev) / c_step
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

        dt_nom = c_step * tau0
        dt = (n - prev) * tau0
        push!(read_rows, n)
        u_cnt = length(read_rows)
        if have_init && !init_seeded && u_cnt == 2
            init_ok = 0
            @inbounds for i in 1:k
                si = init_sigma[i]
                if isfinite(si) && si > 0 && ok[i]
                    init_ok += 1
                    d_use[init_ok] = max((dt_nom * si)^2, floatmin())
                end
            end
            if init_ok >= max(1, n_ok - 1) # only seed at reading 2 when at most one starting clock lacks a value
                med_init = _middle!(view(d_use, 1:init_ok))
                @inbounds for i in 1:k
                    si = init_sigma[i]
                    has_si = isfinite(si) && si > 0
                    if has_si
                        eps2[i] = max((dt_nom * si)^2, floatmin())
                        n_eps[i] = 10
                        w_pending[i] = false
                        ok[i] && (init_seeded_flag[i] = true)
                    elseif seen[i] && !is_late[i]
                        # Start unvalued clocks at the median known variance instead of zero weight
                        # until the N-cornered hat replaces them at warm_init.
                        eps2[i] = med_init
                        n_eps[i] = 10
                        w_pending[i] = true
                        init_seeded_flag[i] = true
                    end
                    if at2 && (has_si || (seen[i] && !is_late[i]))
                        mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                        sbt[i] = _at2_sbt(eps2[i], mf[i], max(n_y[i], 2), dt_nom, est_tmin, turned[i])
                        Pf[i] = eps2[i] / dt_nom^2
                        at2_inited[i] = true
                    end
                end
                have_var = true
                seed_u = u_cnt
                init_dt_read = dt_nom
            end
            init_seeded = true
        end
        dt_read = _reading_interval!(dt_buf, read_rows, tau0)
        if have_init && init_dt_read > 0 && u_cnt <= 9 && dt_read < init_dt_read
            scale_r = dt_read / init_dt_read
            @inbounds for i in 1:k
                if init_seeded_flag[i]
                    eps2[i] = max(eps2[i] * scale_r, floatmin())
                    if at2 && at2_inited[i]
                        sbt[i] *= scale_r
                        Pf[i] *= scale_r
                    end
                    if mode !== :none
                        for m in 1:n-1
                            eps2_hist[m, i] *= scale_r
                            at2 && (sbt_hist[m, i] *= scale_r)
                            at2 && (Pf_hist[m, i] *= scale_r)
                        end
                    end
                end
            end
            init_dt_read = dt_read
        end
        N_mem = memory / dt_read # in readings: one post-gap reading carries one dof
        if at1 && n > replay
            max_o = est_tmin ? max_oct : 1
            for oct in 1:max_o
                m = 1 << (oct - 1)
                u_cnt > 2m || break
                n0, n1, n2 = read_rows[u_cnt], read_rows[u_cnt - m], read_rows[u_cnt - 2m]
                (n0 - n1 == n1 - n2) || continue
                B_oct = est_tmin ? _ring_block_size(N_mem, m) : 0
                pidx = 0
                @inbounds for i in 1:k, j in i+1:k
                    pidx += 1
                    (n0 > blocked[i] && n0 > blocked[j]) || continue
                    d = (r[n0, i] - r[n0, j]) - 2.0 * (r[n1, i] - r[n1, j]) + (r[n2, i] - r[n2, j])
                    if isfinite(d)
                        d2 = d * d
                        if oct == 1
                            S_pair[pidx, 1] += d2 / (n0 - n1) # per grid step
                            C_pair[pidx, 1] += 1
                        end
                        if est_tmin
                            h = R_head[pidx, oct]
                            if C_ring[pidx, oct, h] >= B_oct
                                h = mod1(h + 1, 4)
                                R_head[pidx, oct] = h
                                S_ring[pidx, oct, h] = 0.0
                                C_ring[pidx, oct, h] = 0
                            end
                            S_ring[pidx, oct, h] += d2
                            C_ring[pidx, oct, h] += 1
                        end
                    end
                end
            end
            if est_tmin && u_cnt >= 18 &&
               (u_cnt == 18 || u_cnt == 32 ||
                (u_cnt <= 256 ? u_cnt % 16 == 0 : (u_cnt <= 1024 ? u_cnt % 64 == 0 : u_cnt % 256 == 0)))
                _update_tau_min!(tmin, turned, S_ring, C_ring, R_head, eps2, have_var, u_cnt, max_oct,
                                 dt_read, dt_nom, N_mem, k, A_mat, b_vec, A_pair, VarA_pair, C_pair_m, VarC_pair,
                                 a_hat, se_a, smin_a, c_hat, se_c, smin_c, fm_buf, y_buf, nu_buf, ys_buf, w_buf)
                for i in 1:k
                    mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                    at2 && at2_inited[i] && (sbt[i] = _at2_sbt(eps2[i], mf[i], n_y[i], dt_nom, est_tmin, turned[i]))
                    mode !== :none && lmax === nothing && (Lmax[i] = max(4, round(Int, max(tmin[i], dt_read) / dt_read)))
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
                if stage[i] == 1 # 2nd reading after missing the previous one: set frequency before entering scale
                    y[i] = (X[n, i] - X[join_row[i], i]) / ((n - join_row[i]) * tau0)
                    n_y[i] = 1
                    ny_eff[i] = 1.0
                    stage[i] = 2
                    is_late[i] && (late_obs[i] += 1)
                end
                joined_u[i] = u_cnt
                E[n, i] = NaN
            elseif read[i]
                X[n, i] = r[n, i] + u
                if stage[i] == 1 # 2nd reading: initialize causal frequency relative to scale
                    y[i] = (X[n, i] - X[join_row[i], i]) / ((n - join_row[i]) * tau0)
                    n_y[i] = 1
                    ny_eff[i] = 1.0
                    stage[i] = 2
                    joined_u[i] = u_cnt
                    is_late[i] && (late_obs[i] += 1)
                    E[n, i] = NaN
                elseif is_late[i] # late clock characterization at zero weight
                    late_obs[i] += 1
                    E[n, i] = X[n, i] - xhat[i]
                    y[i] = (X[n, i] - X[join_row[i], i]) / ((n - join_row[i]) * tau0)
                else
                    E[n, i] = X[n, i] - xhat[i]
                    est = use[i] || n <= blocked[i]
                    if at1 && have_var && est && n_use > 1 # sole active clock's error against itself is zero
                        if bias === :paper
                            e_norm = abs(E[n, i]) / sqrt(gap_ratio)
                            ehat2 = (e_norm + (use[i] ? 2eps_x2 / sqrt(2π * eps2[i]) : 0.0))^2
                            n_eps[i] += 1
                            n_eff = min(Float64(n_eps[i] - 1)^0.75, N_mem) # sub-linear causal warm-up to memory
                            eps2[i] = max((ehat2 + n_eff * eps2[i]) / (1.0 + n_eff), floatmin())
                        else
                            other_w = 0.0 # compute 1 - w_i without cancellation or a 0.999 cap
                            for j in 1:k
                                j != i && (other_w += wu[j])
                            end
                            if other_w > 0.0
                                ehat2 = (E[n, i]^2 / gap_ratio) / other_w
                                n_eps[i] += 1
                                n_eff = min(Float64(n_eps[i] - 1)^0.75, N_mem)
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
                            # Track continuous effective averaging count so frequency noise decays
                            # smoothly when tau_min grows or RWFM ends, rather than freezing stale y.
                            m_eff = turned[i] ? min(ny_eff[i], max(0.0, _filter_constant(tmin[i], dt))) :
                                    ny_eff[i]
                            y[i] = (m_eff * y[i] + yhat) / (m_eff + 1.0)
                            ny_eff[i] = m_eff + 1.0
                        else
                            y[i] = yhat
                        end
                    end
                end
                if is_late[i] # promote after 2 readings with init_sigma, else warm_late
                    si_init = have_init ? init_sigma[i] : NaN
                    has_si = isfinite(si_init) && si_init > 0
                    if late_obs[i] >= (has_si ? 2 : warm_late)
                        m_read = max(1, round(Int, dt_read / tau0)) # rows between readings
                        is_late[i] = false
                        n_y[i] = late_obs[i] - 1
                        ny_eff[i] = Float64(n_y[i])
                        joined_u[i] = u_cnt
                        if at1
                            if has_si
                                dt_ref = dt_read > 0 ? dt_read : dt_nom
                                eps2[i] = max(dt_nom * dt_ref * si_init^2, floatmin())
                                n_eps[i] = 10
                                w_pending[i] = false
                            else
                                v_l = _time_variances!(S_mat, A_mat, b_vec, view(r, join_row[i]:n, :), m_read)
                                if isfinite(v_l[i]) && v_l[i] > 0
                                    eps2[i] = v_l[i] * (c_step / m_read)
                                else
                                    eps2[i] = max(E[n, i]^2 / gap_ratio, eps_x2, floatmin())
                                end
                                n_eps[i] = 10
                            end
                            if at2
                                mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                                sbt[i] = _at2_sbt(eps2[i], mf[i], max(n_y[i], 2), dt_nom, est_tmin, turned[i])
                                Pf[i] = eps2[i] / dt_nom^2
                                at2_inited[i] = true
                            end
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
                    si_init = have_init ? init_sigma[i] : NaN
                    if isfinite(si_init) && si_init > 0
                        dt_ref = dt_read > 0 ? dt_read : dt_nom
                        eps2[i] = max(dt_nom * dt_ref * si_init^2, floatmin())
                        n_eps[i] = 10
                    else
                        good = isfinite(v_buf[i]) && v_buf[i] > 0
                        eps2[i] = (good ? v_buf[i] : max_ok) * c_step
                        n_eps[i] = good ? 10 : 1
                    end
                    if at2
                        tm0 = est_tmin ? max(dt_nom, (u_cnt ÷ 2) * dt_read) : max(tmin[i], dt_nom)
                        mf[i] = _filter_constant(tm0, dt_nom)
                        sbt[i] = _at2_sbt(eps2[i], mf[i], n_y[i], dt_nom, est_tmin, turned[i])
                        Pf[i] = eps2[i] / dt_nom^2
                        at2_inited[i] = true
                    end
                end
                have_var = true
                seed_u = u_cnt
            end
        end
        if at1 && have_init && any(w_pending) && u_cnt >= warm_init # seed clocks missing init_sigma
            _solve_nch!(v_buf, S_mat, A_mat, b_vec, S_pair, C_pair, 1, k)
            ok_v = Float64[eps2[j] for j in 1:k if !w_pending[j] && isfinite(eps2[j]) && eps2[j] > 0]
            med_v = isempty(ok_v) ? NaN : _middle!(ok_v)
            for i in 1:k
                w_pending[i] || continue
                good = isfinite(v_buf[i]) && v_buf[i] > 0
                if good
                    eps2[i] = v_buf[i] * c_step
                    n_eps[i] = 10
                elseif isfinite(med_v)
                    eps2[i] = med_v
                    n_eps[i] = 1
                else
                    continue
                end
                w_pending[i] = false
                if at2
                    mf[i] = _filter_constant(max(tmin[i], dt_nom), dt_nom)
                    sbt[i] = _at2_sbt(eps2[i], mf[i], n_y[i], dt_nom, est_tmin, turned[i])
                    Pf[i] = eps2[i] / dt_nom^2
                    at2_inited[i] = true
                end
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
                from_u[i] = max(blocked_u[i] + 1, joined_u[i], seed_u)
                own_u[i] = max(found_u[i], joined_u[i], seed_u)
            end
            u3 = _third_smallest(from_u, use) # with two clocks at its start a window cannot tell which one stepped
            u0, i0 = _at2_step(X, y_hist, Pf_hist, eps2_hist, sbt_hist, neps_hist, eps2, sbt, use,
                               from_u, u3, Lmax, read_rows, u_cnt, n, c_step, dt_nom, step_threshold)
            if i0 > 0 # detected step: rewind and rerun without clock i0
                i0 = _at2_blame(X, y_hist, Pf_hist, eps2_hist, sbt_hist, use,
                                from_u, own_u, found_u, u0, read_rows, Lmax, n, c_step, dt_nom, dt_read,
                                step_threshold / 2, i0)
                if u_cnt - u3 < Lmax[i0] # the step may be older than the third clock
                    u1, _ = _at2_step(X, y_hist, Pf_hist, eps2_hist, sbt_hist, neps_hist, eps2, sbt, use, from_u, 1,
                                      Lmax .+ (u_cnt - u3), read_rows, u_cnt, n, c_step, dt_nom, step_threshold)
                    u1 >= from_u[i0] && (u0 = u1)
                end
                n0 = read_rows[u0]
                unread = max(0, n - n0 - (u_cnt - u0) * round(Int, dt_read / tau0)) # a gap does not count
                blocked[i0] = n0 + max(1, round(Int, tmin[i0] / tau0)) + unread
                found_u[i0] = u_cnt
                blocked_u[i0] = u0 + max(1, round(Int, tmin[i0] / dt_read))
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
                    ny_eff[i] = nyeff_hist[n0, i]
                    stage[i] = stage_hist[n0, i]
                    is_late[i] = late_hist[n0, i]
                    provisional[i] = prov_hist[n0, i]
                    late_obs[i] = lobs_hist[n0, i]
                    join_row[i] = jrow_hist[n0, i]
                    at2_inited[i] = at2i_hist[n0, i]
                    mf[i] = mf_hist[n0, i]
                    turned[i] = turned_hist[n0, i]
                    joined_u[i] = ju_hist[n0, i]
                    have_init && (w_pending[i] = wpend_hist[n0, i])
                    have_init && (init_seeded_flag[i] = init_flg_hist[n0, i])
                end
                have_init && (init_dt_read = init_dtr_hist[n0])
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
