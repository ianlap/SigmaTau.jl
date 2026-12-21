# EWFA and NIST AT1/AT2 ensemble timescales with frequency-step detection.

function _time_variances!(D::Matrix{Float64}, S::Matrix{Float64}, A::Matrix{Float64},
                          b::Vector{Float64}, r::AbstractMatrix{Float64}, m::Int)
    N, k = size(r)
    N > 2m || return fill(NaN, k)
    M = N - 2m
    @inbounds for i in 1:k, t in 1:M
        D[t, i] = r[t + 2m, i] - 2.0 * r[t + m, i] + r[t, i] # 2nd difference at lag m
    end
    fill!(S, Inf)
    fill!(A, 0.0)
    fill!(b, 0.0)
    for i in 1:k, j in i+1:k+1 # N-cornered hat weighted LSQ over clock pairs (index k+1 = reference)
        n, s = 0, 0.0
        @inbounds for t in 1:M
            d = j <= k ? D[t, i] - D[t, j] : D[t, i]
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
    use = [i for i in 1:k+1 if A[i, i] > 0]
    v = fill(NaN, k + 1)
    isempty(use) || (v[use] = (A[use, use] + 1e-12 * Diagonal(A[use, use])) \ b[use]) # ridge handles singular pairs
    for i in use
        v[i] > 0 || (v[i] = minimum(view(S, i, :)) / 2)
    end
    return v[1:k]
end

_filter_constant(tau_min::Real, tau0::Real) = # Weiss & Weissert (1991) Eq. (10)
    (-1 + sqrt(1 / 3 + 4 * (tau_min / tau0)^2 / 3)) / 2
_at2_steady(sa2::Float64, s::Float64) = (-s + sqrt(s^2 + 4 * sa2 * s)) / 2 # AT2 steady-state freq variance

function _start(r::AbstractMatrix{Float64})
    rows = findall(n -> any(isfinite, view(r, n, :)), axes(r, 1))
    head = rows[1:min(length(rows), max(16, length(rows) ÷ 10))]
    return last(head), length(head) < 2 ? 1 : round(Int, _middle(Float64.(diff(head))))
end

function _estimate_tau_min(cc::ClockComparisons, c::Int)
    N, k = size(cc.x)
    best, tmin, falling = fill(Inf, k), fill(c * cc.tau0, k), falses(k)
    D_buf = Matrix{Float64}(undef, max(N - 2c, 0), k)
    S_buf = Matrix{Float64}(undef, k + 1, k + 1)
    A_buf = Matrix{Float64}(undef, k + 1, k + 1)
    b_buf = Vector{Float64}(undef, k + 1)
    m = c
    while N - 2m >= 16c
        v = _time_variances!(D_buf, S_buf, A_buf, b_buf, cc.x, m)
        for i in 1:k
            s = sqrt(v[i]) / m
            falling[i] = isfinite(s) && s < best[i] && (10m <= N || falling[i])
            if falling[i]
                best[i] = s
                tmin[i] = m * cc.tau0
            end
        end
        m *= 2
    end
    return tmin
end

function _initial_variance(cc::ClockComparisons, stop::Int, c::Int)
    N, k = size(cc.x)
    v = fill(NaN, k)
    starts = Int[something(findfirst(isfinite, view(cc.x, :, i)), 0) for i in 1:k]
    D_buf = Matrix{Float64}(undef, max(min(stop, N) - 2c, 0), k)
    S_buf = Matrix{Float64}(undef, k + 1, k + 1)
    A_buf = Matrix{Float64}(undef, k + 1, k + 1)
    b_buf = Vector{Float64}(undef, k + 1)
    done = falses(k)
    for i in 1:k
        (done[i] || starts[i] == 0) && continue
        a = starts[i]
        tv = _time_variances!(D_buf, S_buf, A_buf, b_buf, view(cc.x, a:min(N, a + stop - 1), :), c)
        for j in i:k
            if starts[j] == a
                v[j] = tv[j]
                done[j] = true
            end
        end
    end
    ok = filter(s -> isfinite(s) && s > 0, v)
    isempty(ok) && return ones(k)
    return Float64[isfinite(s) && s > 0 ? s : maximum(ok) for s in v]
end

function _slope(cc::ClockComparisons, i::Int, a::Int, stop::Int)
    rows = a:min(size(cc.x, 1), a + stop - 1)
    ok = isfinite.(cc.x[rows, i])
    count(ok) >= 2 || return NaN
    t = (rows[ok] .- 1) .* cc.tau0
    tc = t .- sum(t) / length(t)
    return sum(tc .* cc.x[rows[ok], i]) / sum(abs2, tc)
end

function _initial_frequency(cc::ClockComparisons, stop::Int, w::Vector{Float64})
    s = Float64[isfinite(cc.x[1, i]) ? _slope(cc, i, 1, stop) : NaN for i in axes(cc.x, 2)]
    fit = isfinite.(s)
    mean_s = sum(w[fit] .* s[fit]) / sum(w[fit])
    return Float64[fit[i] ? s[i] - mean_s : 0.0 for i in eachindex(s)]
end

function _joining_frequency(cc::ClockComparisons, i::Int, n::Int, stop::Int,
                            w::AbstractVector{Float64}, y::AbstractVector{Float64})
    s, sw = 0.0, 0.0
    for j in eachindex(w)
        sj = w[j] > 0 && j != i ? _slope(cc, j, n, stop) : NaN
        isfinite(sj) && ((s, sw) = (s + w[j] * (sj - y[j]), sw + w[j]))
    end
    si = _slope(cc, i, n, stop)
    return isfinite(si) && sw > 0 ? si - s / sw : 0.0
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

function _at2_step(X::Matrix{Float64}, y_hist::Matrix{Float64}, Pf_hist::Matrix{Float64},
                   eps2::Vector{Float64}, sbt::Vector{Float64}, use::Vector{Bool},
                   from::Vector{Int}, Lmax::Vector{Int}, n::Int, c::Int, tau::Float64, thr::Float64)
    inv_sax = inv_sbx = 0.0
    for j in eachindex(use)
        use[j] || continue
        inv_sax += tau^2 / eps2[j]
        inv_sbx += 1 / sbt[j]
    end
    best, n0_best, i_best = thr, 0, 0
    for i in eachindex(use)
        use[i] || continue
        sa2 = eps2[i] / tau^2
        for s in 2:min(Lmax[i] - 1, (n - from[i]) ÷ c)
            n0 = n - s * c # Parker (1999) step-detector z-score over lag s*tau
            var = Pf_hist[n0, i] + (sa2 + 1 / inv_sax) / s + (sbt[i] + 1 / inv_sbx) * (s + 1) * (2s + 1) / (6s)
            z = abs((X[n, i] - X[n0, i]) / (s * tau) - y_hist[n0, i]) / sqrt(var)
            z > best && ((best, n0_best, i_best) = (z, n0, i))
        end
    end
    return n0_best, i_best
end

function _at_timescale(cc::ClockComparisons, algorithm::Symbol, tau_min::Union{Nothing,Vector{Float64}},
                       memory::Float64, bias::Symbol, wmax::Float64, outlier::Float64,
                       mode::Symbol, step_threshold::Float64, lmax::Union{Nothing,Int}, step_inflate::Float64)
    N, k = size(cc.x)
    at2 = algorithm === :at2
    at1 = algorithm === :at1 || at2
    tau0, r = cc.tau0, cc.x
    stop, c = _start(r)
    tmin = tau_min === nothing ? (at1 ? _estimate_tau_min(cc, c) : fill(tau0, k)) : tau_min
    length(tmin) == k || throw(ArgumentError("timescale: $(length(tmin)) tau_min values for $k clocks"))
    mf = at1 ? Float64[_filter_constant(t, c * tau0) for t in tmin] : zeros(k)
    N_tau = max(1.0, min(memory, N * tau0 / 4) / (c * tau0))
    X, Y, W, E = zeros(N, k), zeros(N, k), zeros(N, k), fill(NaN, N, k)
    eps2 = at1 ? _initial_variance(cc, stop, c) : ones(k)
    ok = isfinite.(r[1, :])
    X[1, :] = r[1, :] .- sum(r[1, ok]) / count(ok)
    seen = Vector{Bool}(ok)
    prev = 1
    w = ok ./ eps2
    y = _initial_frequency(cc, stop, at1 ? _cap_weights!(w ./ sum(w), max(wmax, 1 / count(ok))) : w)
    sbt = eps2 ./ (c * tau0)^2 ./ (mf .* (mf .+ 1)) # σ_β² τ per clock
    Pf = Float64[_at2_steady(eps2[i] / (c * tau0)^2, sbt[i]) for i in 1:k]
    W[1, :] = ok ./ count(ok)
    Lmax = mode === :none ? Int[] : [lmax === nothing ? max(4, round(Int, t / (c * tau0))) : lmax for t in tmin]
    eps2_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    y_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    Pf_hist = mode === :none ? zeros(0, 0) : zeros(N, k)
    prev_hist = mode === :none ? Int[] : ones(Int, N)
    blocked, replay, joined = zeros(Int, k), 0, ones(Int, k)
    is_real = mode === :real
    Xo, Yo, Wo, Eo = is_real ? (zeros(N, k), zeros(N, k), zeros(N, k), fill(NaN, N, k)) : (X, Y, W, E)
    issued, pending, shift = 0, false, 0.0
    xhat = Vector{Float64}(undef, k)
    read = Vector{Bool}(undef, k)
    use = Vector{Bool}(undef, k)
    had = Vector{Bool}(undef, k)
    d = Vector{Float64}(undef, k)
    keep = Vector{Bool}(undef, k)
    d_use = Vector{Float64}(undef, k)
    wu = Vector{Float64}(undef, k)
    capped_buf = Vector{Bool}(undef, k)
    from_buf = Vector{Int}(undef, k)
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
            ui = ri && seen[i] && n > blocked[i]
            use[i] = ui
            n_use += ui
        end
        if n_use == 0
            @inbounds for i in 1:k
                ui = had[i] && n > blocked[i]
                use[i] = ui
                n_use += ui
            end
        end
        if at1 && isfinite(outlier) && n > 2 && n_use > 0
            nu_cnt = 0
            @inbounds for i in 1:k
                di = xhat[i] - r[n, i]
                d[i] = di
                if use[i]
                    nu_cnt += 1
                    d_use[nu_cnt] = di
                end
            end
            med = _middle!(view(d_use, 1:nu_cnt))
            n_keep = 0
            @inbounds for i in 1:k
                ki = use[i] && (abs(d[i] - med) <= outlier * sqrt(eps2[i]))
                keep[i] = ki
                n_keep += ki
            end
            if n_keep > 0
                copyto!(use, keep)
                n_use = n_keep
            end
        end
        if n_use == 0 # all clocks dropped out: free-run state prediction
            @inbounds for i in 1:k
                X[n, i] = xhat[i]
                Y[n, i] = y[i]
            end
            if any_had
                copyto!(seen, had)
                prev = n
            end
            n += 1
            continue
        end
        wsum = 0.0
        inv_eps_sum = 0.0
        @inbounds for i in 1:k
            if use[i]
                wi = at1 ? 1.0 / eps2[i] : 1.0
                wu[i] = wi
                wsum += wi
                at1 && (inv_eps_sum += 1.0 / eps2[i])
            else
                wu[i] = 0.0
            end
        end
        @inbounds for i in 1:k
            wu[i] /= wsum
        end
        eps_x2 = at1 ? 1.0 / inv_eps_sum : 0.0 # harmonic ensemble prediction variance
        _cap_weights!(wu, max(wmax, 1 / n_use), capped_buf)
        u = 0.0
        @inbounds for i in 1:k
            use[i] && (u += wu[i] * (xhat[i] - r[n, i])) # weighted ensemble offset z - r_ref
        end
        @inbounds for i in 1:k
            if read[i] && !seen[i] && !use[i]
                X[n, i] = r[n, i] + u
                joined[i] = n
                isfinite(xhat[i]) || (y[i] = _joining_frequency(cc, i, n, stop, wu, view(Y, n - 1, :)))
            elseif read[i]
                X[n, i] = r[n, i] + u
                E[n, i] = X[n, i] - xhat[i]
                est = use[i] || n <= blocked[i]
                if at1 && est && n_use > 1 # sole active clock's error against itself is zero
                    ehat2 = bias === :paper ? (abs(E[n, i]) + (use[i] ? 2eps_x2 / sqrt(2π * eps2[i]) : 0.0))^2 :
                            E[n, i]^2 / (1 - min(wu[i], 0.9)) # folded-normal vs (1 - w_i) unbiasing
                    eps2[i] = (ehat2 + N_tau * eps2[i]) / (1 + N_tau)
                end
                if est
                    m = n - prev
                    yhat = (X[n, i] - X[prev, i]) / (m * tau0)
                    if at2
                        sa2 = eps2[i] / (c * m * tau0^2) # 1-step Kalman gain for RWFM + white phase
                        Phat = Pf[i] + sbt[i] * m / c
                        y[i] = (sa2 * y[i] + Phat * yhat) / (sa2 + Phat)
                        Pf[i] = sa2 * Phat / (sa2 + Phat)
                    else
                        mi = at1 ? max(0.0, _filter_constant(tmin[i], m * tau0)) : 0.0 # Weiss & Weissert (1991) Eq. (10): 0 past sqrt(2)*tau_min
                        y[i] = (mi * y[i] + yhat) / (mi + 1)
                    end
                end
            else
                X[n, i] = xhat[i]
            end
        end
        copyto!(seen, read)
        prev = n
        @inbounds for i in 1:k
            Y[n, i] = y[i]
            W[n, i] = wu[i]
        end
        if mode !== :none && n > replay
            @inbounds for i in 1:k
                from_buf[i] = max(blocked[i] + 1, joined[i])
            end
            n0, i0 = _at2_step(X, y_hist, Pf_hist, eps2, sbt, use,
                               from_buf, Lmax, n, c, c * tau0, step_threshold)
            if i0 > 0 # detected step: rewind and rerun without clock i0
                blocked[i0] = n0 + max(1, round(Int, tmin[i0] / tau0))
                replay = n
                pending = is_real
                @inbounds for i in 1:k
                    eps2[i] = eps2_hist[n0, i]
                    y[i] = y_hist[n0, i]
                    Pf[i] = Pf_hist[n0, i]
                end
                Pf[i0] = eps2[i0] / (c * tau0)^2
                prev = prev_hist[n0]
                @inbounds for i in 1:k
                    seen[i] = isfinite(r[prev, i])
                    joined[i] = min(joined[i], n0)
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
