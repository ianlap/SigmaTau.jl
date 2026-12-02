# Ensemble timescale algorithms: EWFA, NIST AT1/AT2 (with step detection), Greenhall, Jones-Tryon, and Stein KAS-2.

using LinearAlgebra: lu!, rdiv!

"""
Output of [`timescale`](@ref): each clock's phase `x` in s, frequency `y`, `weights`,
prediction `error` in s, and estimated phase `xhat` in s.
"""
struct TimescaleResult
    "Timescale algorithm (`:ewfa`, `:at1`, `:at2`, `:greenhall`, `:jones_tryon`, or `:stein`)."
    algorithm::Symbol
    "Input multi-clock comparisons."
    comparisons::ClockComparisons
    "Sample times in seconds."
    t::Vector{Float64}
    "Clock minus timescale phase `(N, K)` in seconds."
    x::Matrix{Float64}
    "Clock fractional frequency relative to the timescale `(N, K)`."
    y::Matrix{Float64}
    "Clock weights `(N, K)` (`NaN` for `:jones_tryon`)."
    weights::Matrix{Float64}
    "One-step prediction errors `(N, K)` in seconds."
    error::Matrix{Float64}
    "Estimated clock phase relative to the timescale `(N, K)` in seconds."
    xhat::Matrix{Float64}
end

function Base.show(io::IO, ::MIME"text/plain", r::TimescaleResult)
    n, k = size(r.x)
    print(io, uppercase(String(r.algorithm)), " timescale from ", k, " clocks, ", n, " samples")
    @printf(io, "\n  final weights %s", join((@sprintf("%.3f", w) for w in r.weights[end, :]), ", "))
end

"""
    timescale_phase(r::TimescaleResult) -> PhaseData{Float64}

Reference minus timescale phase `x_i - z_i` in s (`NaN` where no clock is read).
"""
function timescale_phase(r::TimescaleResult)
    c = r.comparisons.x
    u = Float64[(i = findfirst(isfinite, view(c, n, :))) === nothing ? NaN : r.x[n, i] - c[n, i]
                for n in axes(c, 1)]
    return PhaseData(u, r.comparisons.tau0; source=uppercase(String(r.algorithm)))
end

"""
    implicit_mean(r::TimescaleResult, truth) -> PhaseData{Float64}

Implicit ensemble mean `Σ a_i (truth_i - xhat_i)` in s for a `:greenhall` timescale
against simulated `truth` `(N, 3, K)`.
"""
function implicit_mean(r::TimescaleResult, truth::AbstractArray{<:Real,3})
    r.algorithm === :greenhall ||
        throw(ArgumentError("implicit_mean: the implicit mean belongs to :greenhall, not :$(r.algorithm)"))
    size(truth, 1) == size(r.weights, 1) && size(truth, 3) == size(r.weights, 2) ||
        throw(ArgumentError(
            "implicit_mean: truth is $(size(truth)), the scale has $(size(r.weights, 1)) samples and " *
            "$(size(r.weights, 2)) clocks"))
    m = Float64[sum(r.weights[n, i] * (truth[n, 1, i] - r.xhat[n, i]) for i in axes(r.weights, 2))
                for n in axes(r.weights, 1)]
    return PhaseData(m, r.comparisons.tau0; source="IEM")
end

function _middle!(s::AbstractVector{Float64})
    sort!(s) # manual median for juliac --trim
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

_middle(v::Vector{Float64}) = _middle!(copy(v))

function _cap_weights!(w::Vector{Float64}, wmax::Float64, capped::Vector{Bool})
    fill!(capped, false)
    k = length(w)
    while true
        excess = 0.0
        n_over = 0
        @inbounds for i in 1:k
            if w[i] > wmax
                excess += w[i]
                n_over += 1
                w[i] = wmax
                capped[i] = true
            end
        end
        n_over == 0 && return w
        excess -= wmax * n_over
        fsum = 0.0
        has_free = false
        @inbounds for i in 1:k
            if !capped[i] && w[i] > 0.0
                fsum += w[i]
                has_free = true
            end
        end
        has_free || return w
        @inbounds for i in 1:k
            if !capped[i] && w[i] > 0.0
                w[i] += (excess * w[i]) / fsum
            end
        end
    end
end

_cap_weights!(w::Vector{Float64}, wmax::Float64) = _cap_weights!(w, wmax, Vector{Bool}(undef, length(w)))

function _time_variances!(D::Matrix{Float64}, S::Matrix{Float64}, A::Matrix{Float64},
                          b::Vector{Float64}, r::AbstractMatrix{Float64}, m::Int)
    N, k = size(r)
    N > 2m || return fill(NaN, k)
    M = N - 2m
    @inbounds for i in 1:k, t in 1:M
        D[t, i] = r[t + 2m, i] - 2.0 * r[t + m, i] + r[t, i]
    end
    fill!(S, Inf)
    fill!(A, 0.0)
    fill!(b, 0.0)
    for i in 1:k, j in i+1:k+1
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
    isempty(use) || (v[use] = (A[use, use] + 1e-12 * Diagonal(A[use, use])) \ b[use])
    for i in use
        v[i] > 0 || (v[i] = minimum(view(S, i, :)) / 2)
    end
    return v[1:k]
end

function _time_variances(r::AbstractMatrix{Float64}, m::Int) # N-cornered hat on 2nd diffs at lag m
    N, k = size(r)
    N > 2m || return fill(NaN, k)
    return _time_variances!(Matrix{Float64}(undef, N - 2m, k),
                            Matrix{Float64}(undef, k + 1, k + 1),
                            Matrix{Float64}(undef, k + 1, k + 1),
                            Vector{Float64}(undef, k + 1), r, m)
end

_filter_constant(tau_min::Real, tau0::Real) = # Weiss & Weissert (1991) Eq. (10)
    (-1 + sqrt(1 / 3 + 4 * (tau_min / tau0)^2 / 3)) / 2
_at2_steady(sa2::Float64, s::Float64) = (-s + sqrt(s^2 + 4 * sa2 * s)) / 2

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

"""
    timescale(cc::ClockComparisons; algorithm=:at1, tau_min=nothing, memory=20*86400.0,
              bias=:paper, wmax=1.0, outlier=Inf, models=nothing, pivot=1, steps=false,
              step_threshold=5.0, lmax=nothing, step_inflate=4.0) -> TimescaleResult

Form an ensemble timescale from multi-clock phase comparisons `cc`.

- `algorithm=:at1`: `:ewfa`, `:at1`, `:at2`, `:greenhall`, `:jones_tryon`, or `:stein`.
- `tau_min=nothing`: per-clock white-to-RWFM crossover in s for AT1/AT2 (estimated when `nothing`).
- `memory=20*86400.0`: exponential averaging time in s for AT1/AT2 variance estimates.
- `bias=:paper`: prediction-error bias compensation (`:paper` or `:exact`).
- `wmax=1.0`: maximum weight allowed for any single clock (`1/K <= wmax <= 1`).
- `outlier=Inf`: σ-threshold for AT1/AT2 outlier exclusion.
- `models=nothing`: per-clock `ClockModel` vector (required for Kalman scales).
- `pivot=1`: 1-based pivot clock index for Kalman scales.
- `steps=false`: `:at2` frequency-step detection (`false`, `:best`, or `:real`).
- `step_threshold=5.0`, `lmax=nothing`, `step_inflate=4.0`: step-detector threshold, max lag, and variance inflation.
"""
function timescale(cc::ClockComparisons; algorithm::Symbol=:at1,
                   tau_min::Union{Nothing,Real,AbstractVector{<:Real}}=nothing,
                   memory::Real=20 * 86400.0, bias::Symbol=:paper, wmax::Real=1.0,
                   outlier::Real=Inf, models::Union{Nothing,AbstractVector{ClockModel}}=nothing,
                   pivot::Integer=1, steps::Union{Bool,Symbol}=false, step_threshold::Real=5.0,
                   lmax::Union{Nothing,Integer}=nothing, step_inflate::Real=4.0)
    algorithm in (:ewfa, :at1, :at2, :greenhall, :jones_tryon, :stein) ||
        throw(ArgumentError(
            "timescale: algorithm must be :ewfa, :at1, :at2, :greenhall, :jones_tryon or :stein, got :$algorithm"))
    bias in (:paper, :exact) || throw(ArgumentError("timescale: bias must be :paper or :exact, got :$bias"))
    mode = steps === true ? :best : steps === false ? :none : steps
    mode in (:none, :best, :real) || throw(ArgumentError("timescale: steps must be false, :best or :real, got :$steps"))
    mode !== :none && algorithm !== :at2 && throw(ArgumentError("timescale: steps needs algorithm :at2"))
    kalman = algorithm in (:stein, :greenhall, :jones_tryon)
    kalman || models === nothing ||
        throw(ArgumentError("timescale: :$algorithm takes no models; they are for :greenhall, :jones_tryon and :stein"))
    tau_min === nothing || all(>(0), tau_min) ||
        throw(ArgumentError("timescale: tau_min must be positive, got $tau_min"))
    memory >= 0 || throw(ArgumentError("timescale: memory must be ≥ 0, got $memory"))
    step_threshold > 0 || throw(ArgumentError("timescale: step_threshold must be positive, got $step_threshold"))
    N, k = size(cc.x)
    N >= 3 || throw(ArgumentError("timescale: needs three or more samples"))
    n1 = findfirst(n -> any(isfinite, view(cc.x, n, :)), 1:N)
    n1 === nothing && throw(ArgumentError("timescale: no clock has a reading"))
    if n1 > 1 # prepend NaN/0 rows before first reading
        r = timescale(ClockComparisons(cc.x[n1:N, :], cc.tau0; names=cc.names, reference=cc.reference);
                      algorithm, tau_min, memory, bias, wmax, outlier, models, pivot,
                      steps, step_threshold, lmax, step_inflate)
        lead(A, v) = vcat(fill(v, n1 - 1, k), A)
        return TimescaleResult(algorithm, cc, collect((0:N-1) .* cc.tau0), lead(r.x, NaN), lead(r.y, NaN),
                               lead(r.weights, algorithm === :jones_tryon ? NaN : 0.0),
                               lead(r.error, NaN), lead(r.xhat, NaN))
    end
    if kalman
        models === nothing && throw(ArgumentError("timescale: :$algorithm needs models, one ClockModel per clock"))
        1 <= pivot <= k || throw(ArgumentError("timescale: pivot $pivot is not one of the $k clocks"))
        count(_noiseless, models) <= 1 || throw(ArgumentError(
            "timescale: two or more clock models have no noise, so the filter cannot weigh their readings"))
        algorithm === :stein && return _stein(cc, models, Int(pivot), Float64(wmax))
        return _reduced_kalman(cc, models, Int(pivot), algorithm)
    end
    k * wmax >= 1 || throw(ArgumentError("timescale: wmax below 1/$k leaves weights that cannot sum to 1"))
    at2 = algorithm === :at2
    at1 = algorithm === :at1 || at2
    tau0, r = cc.tau0, cc.x
    stop, c = _start(r)
    tmin = tau_min === nothing ? (at1 ? _estimate_tau_min(cc, c) : fill(tau0, k)) :
           tau_min isa Real ? fill(Float64(tau_min), k) : Float64.(tau_min)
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
    y = _initial_frequency(cc, stop, at1 ? _cap_weights!(w ./ sum(w), max(Float64(wmax), 1 / count(ok))) : w)
    sbt = eps2 ./ (c * tau0)^2 ./ (mf .* (mf .+ 1)) # σ_β² τ per clock
    Pf = Float64[_at2_steady(eps2[i] / (c * tau0)^2, sbt[i]) for i in 1:k]
    W[1, :] = ok ./ count(ok)
    Lmax = mode === :none ? Int[] : [lmax === nothing ? max(4, round(Int, t / (c * tau0))) : Int(lmax) for t in tmin]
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
                p = prev_hist[issued]
                jsum, jcnt = 0.0, 0
                @inbounds for i in 1:k
                    if isfinite(r[p, i])
                        jsum += Xo[p, i] - X[p, i]
                        jcnt += 1
                    end
                end
                shift = jcnt == 0 ? 0.0 : jsum / jcnt
                pending = false
            end
            @inbounds for i in 1:k
                Xo[n - 1, i] = X[n - 1, i] + shift
                Yo[n - 1, i] = Y[n - 1, i]
                Wo[n - 1, i] = W[n - 1, i]
                Eo[n - 1, i] = E[n - 1, i]
            end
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
        if n_use == 0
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
        eps_x2 = at1 ? 1.0 / inv_eps_sum : 0.0
        _cap_weights!(wu, max(Float64(wmax), 1 / n_use), capped_buf)
        u = 0.0
        @inbounds for i in 1:k
            use[i] && (u += wu[i] * (xhat[i] - r[n, i]))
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
                if at1 && est
                    ehat2 = bias === :paper ? (abs(E[n, i]) + (use[i] ? 2eps_x2 / sqrt(2π * eps2[i]) : 0.0))^2 :
                            E[n, i]^2 / (1 - min(wu[i], 0.9))
                    eps2[i] = (ehat2 + N_tau * eps2[i]) / (1 + N_tau)
                end
                if est
                    m = n - prev
                    yhat = (X[n, i] - X[prev, i]) / (m * tau0)
                    if at2
                        sa2 = eps2[i] / (c * m * tau0^2)
                        Phat = Pf[i] + sbt[i] * m / c
                        y[i] = (sa2 * y[i] + Phat * yhat) / (sa2 + Phat)
                        Pf[i] = sa2 * Phat / (sa2 + Phat)
                    else
                        mi = at1 ? _filter_constant(tmin[i], m * tau0) : 0.0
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
        if pending
            p = prev_hist[issued]
            jsum, jcnt = 0.0, 0
            @inbounds for i in 1:k
                if isfinite(r[p, i])
                    jsum += Xo[p, i] - X[p, i]
                    jcnt += 1
                end
            end
            shift = jcnt == 0 ? 0.0 : jsum / jcnt
        end
        @inbounds for m in issued+1:N, i in 1:k
            Xo[m, i] = X[m, i] + shift
            Yo[m, i] = Y[m, i]
            Wo[m, i] = W[m, i]
            Eo[m, i] = E[m, i]
        end
    end
    @inbounds for i in eachindex(Xo)
        isnan(Xo[i]) && (Yo[i] = NaN)
    end
    return TimescaleResult(algorithm, cc, collect((0:N-1) .* tau0), Xo, Yo, Wo, Eo, Xo)
end

function _at2_step(X, y_hist, Pf_hist, eps2, sbt, use, from, Lmax, n, c, tau, thr)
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
            n0 = n - s * c
            var = Pf_hist[n0, i] + (sa2 + 1 / inv_sax) / s + (sbt[i] + 1 / inv_sbx) * (s + 1) * (2s + 1) / (6s)
            z = abs((X[n, i] - X[n0, i]) / (s * tau) - y_hist[n0, i]) / sqrt(var)
            z > best && ((best, n0_best, i_best) = (z, n0, i))
        end
    end
    return n0_best, i_best
end

function _iem_weights(Pxx::Matrix{Float64}, quiet::AbstractVector{Bool}, split::Vector{Float64})
    g = findall(quiet)
    keep = length(g) < 2 ? collect(axes(Pxx, 1)) : [i for i in axes(Pxx, 1) if !(i in g) || i == first(g)]
    P = Pxx[keep, keep]
    s = maximum(diag(P))
    s > 0 || return nothing
    C = cholesky(Symmetric(P ./ s); check=false)
    (issuccess(C) && minimum(diag(C.U)) > 1e-6) || return nothing
    w = C \ ones(length(keep))
    a = zeros(size(Pxx, 1))
    a[keep] = w ./ sum(w)
    if length(g) >= 2
        t = sum(split[g])
        a[g] = a[first(g)] .* (t > 0 ? split[g] ./ t : fill(1 / length(g), length(g)))
    end
    return a
end

function _rdiv_cov!(K::AbstractMatrix{Float64}, PHt::AbstractMatrix{Float64},
                    D::AbstractMatrix{Float64}, deq::AbstractVector{Float64})
    M, m = size(K)
    @inbounds for j in 1:m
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
    if length(quiet_buf) < 2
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
    @inbounds for j in 1:nk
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
    @inbounds for i in 1:nk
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
    if length(quiet_buf) >= 2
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
    if M >= 32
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
    g_off = Vector{Int}(undef, k + 1)
    g_col = Int[]
    g_coef = Float64[]
    f_off = Vector{Int}(undef, k + 1)
    f_col = Int[]
    for (i, m) in enumerate(models)
        phi, q, g = state_transition(m, tau0), process_noise(m, tau0), _reading_row(m)
        phis[i] = phi
        n = size(phi, 1)
        x0, P0 = started[i] ? _model_start(cc.x[:, i], m; zero_drift=true) : (zeros(n), zeros(n, n))
        f_off[i] = length(f_col) + 1
        F[i, idx(i, 2)] = 1.0
        push!(f_col, idx(i, 2))
        for s in _npoly(m) .+ (1:_band_len(m.fm_band))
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
            @inbounds for i in 1:k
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
        end
        for i in 1:k # late-joining clock initialized against highest-weight active clock
            (started[i] || !isfinite(cc.x[n, i])) && continue
            d = cc.x[n:N, i:i] .- cc.x[n:N, :]
            others = [j for j in 1:k if started[j] && isfinite(d[1, j]) &&
                      count(isfinite, view(d, :, j)) > _npoly(models[i])]
            isempty(others) && continue
            j = others[argmax(a[others])]
            x0, P0 = _model_start(d[:, j], models[i]; widen=1e5)
            own = [idx(i, s) for s in eachindex(x0)]
            T = Matrix{Float64}(I, M, M)
            T[own, :] .= 0
            T[own[1], :] = G[j, :]
            T[own[2], :] = F[j, :]
            _npoly(models[i]) == 3 && _npoly(models[j]) == 3 && (T[own[3], idx(j, 3)] = 1.0)
            Xhat = T * Xhat
            Xhat[own] += x0
            P = T * P * T'
            P[own, own] += P0
            started[i] = true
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
        if length(use) >= 2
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
                    R[i, j] = i == j ? rp + r[rest[i]] : rp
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
            fill!(lam, 1.0 / k)
            @inbounds for row in 1:m
                csum = 0.0
                for i in 1:k
                    csum += K[i, row]
                end
                lam[p] += csum / k
                lam[rest[row]] -= csum / k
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
        if algorithm === :greenhall # Greenhall (2006) covariance reduction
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
        end
        p = pivot in use ? pivot : (isempty(use) ? 0 : use[1])
        u = p == 0 ? NaN : Xhat[p] - cc.x[n, p]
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
    return wmax < 1 ? _cap_weights!(w, wmax) : w
end

function _stein_start(d::Vector{Float64}, m::ClockModel, stop::Int)
    idx = findall(isfinite, d)
    z = d[idx[1]:max(min(length(d), idx[1] + stop - 1), idx[min(length(idx), 16)])]
    x0, P0 = _model_start(z, m; widen=1e5)
    ks = kalman_smooth(kalman_filter(PhaseData(z, m.tau0), m; x0, P0))
    Phi = state_transition(m, -(idx[1] - 1) * m.tau0)
    return Phi * ks.x[1, :], Phi * ks.P[:, :, 1] * Phi'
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
    V = zeros(ns, k)
    for (i, m) in enumerate(models)
        V[1, i], V[2, i] = (m.q1 + _fm_q1(m)) * tau0, m.q2 * tau0
        ns == 3 && (V[3, i] = m.q3 * tau0)
    end
    r = Float64[_reading_var(m) for m in models]
    p = pivot
    isfinite(cc.x[1, p]) || throw(ArgumentError(
        "timescale: the pivot clock $p has no reading at the scale's first sample"))
    X, Y, W, E, Xh = fill(NaN, N, k), fill(NaN, N, k), zeros(N, k), fill(NaN, N, k), fill(NaN, N, k)
    S = zeros(ns, k)
    P = [zeros(ns, ns) for _ in 1:k]
    for i in 1:k
        i == p && continue
        d = cc.x[:, i] .- cc.x[:, p]
        count(isfinite, d) > ns || continue
        md = ClockModel(tau0, r[i] + r[p], (V[1, i] + V[1, p]) / tau0, (V[2, i] + V[2, p]) / tau0,
                        ns == 3 ? (V[3, i] + V[3, p]) / tau0 : 0.0, ns == 3)
        S[:, i], P[i] = _stein_start(d, md, min(N, max(16, N ÷ 10)))
    end
    members = findall(isfinite, cc.x[1, :])
    xs = zeros(ns)
    for m in 1:ns
        w = _inverse_weights(view(V, m, :), members, wmax)
        m == 1 && (W[1, :] = w)
        for i in members
            xs[m] -= w[i] * S[m, i]
        end
    end
    from = [something(findfirst(isfinite, view(cc.x, :, i)), N + 1) for i in 1:k]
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
            ok = isfinite(cc.x[n, i])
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
            for i in 1:k
                i == p && continue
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
                isfinite(cc.x[n - 1, i]) && push!(kept, i)
            end
            if isempty(kept)
                resize!(kept, length(use))
                copyto!(kept, use)
            end
            if live && length(use) >= 2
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
        u = in_use[p] ? xs[1] - cc.x[n, p] : 0.0
        @inbounds for i in 1:k
            n < from[i] && continue
            Xh[n, i] = xs[1] + (i == p ? 0.0 : S[1, i])
            X[n, i] = in_use[i] && in_use[p] ? cc.x[n, i] + u : Xh[n, i]
            Y[n, i] = xs[2] + (i == p ? 0.0 : S[2, i])
        end
        if n > 1
            @inbounds for i in use
                E[n, i] = X[n, i] - pred[i]
            end
        end
    end
    return TimescaleResult(:stein, cc, collect((0:N-1) .* tau0), X, Y, W, E, Xh)
end
