# Exact EDF of MTOTDEV, HTOTDEV, MHTOTDEV and Thêo1 from the lag between windows (source of the constants in src/windowedf.jl).

using FFTW, LinearAlgebra, Printf, Random
using SigmaTau: _window_edf

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

const SPAN = Dict(:theo1 => 1, :mtotdev => 3, :htotdev => 3, :mhtotdev => 4) # window length in units of m
const LAG_WINDOWS = 40 # lags summed; M²/EDF is linear in M beyond them

width(est, m) = est === :theo1 ? m + 1 : est === :htotdev ? 3m + 1 : SPAN[est] * m

mirror(w) = vcat(w:-1:1, 1:w, w:-1:1)

function box_differences(E, m, weights) # weighted differences of m-sample sums of the rows of E, at every start
    P = vcat(zeros(1, size(E, 2)), cumsum(E, dims=1))
    S = P[m+1:end, :] .- P[1:end-m, :]
    n = size(S, 1) - (length(weights) - 1) * m
    return sum(weights[i] .* S[(i-1)*m .+ (1:n), :] for i in eachindex(weights))
end

function window_rows(est, m) # squared terms of one window (rows) as weights on its phase samples (columns)
    if est === :theo1
        h = m ÷ 2
        L = zeros(h, m + 1)
        for d in 0:h-1
            c = 1 / sqrt(h - d)
            L[d+1, 1] += c
            L[d+1, h-d+1] -= c
            L[d+1, h+d+1] -= c
            L[d+1, m+1] += c
        end
        return L
    elseif est === :mhtotdev
        t = range(-1, 1, length=4m)
        q = Matrix(qr(hcat(ones(4m), t, t .^ 2)).Q)[:, 1:3]
        return box_differences((I - q * q')[mirror(4m), :], m, (1.0, -3.0, 3.0, -1.0))
    end
    w, h = 3m, 3m ÷ 2
    slope = zeros(w)
    slope[1:h] .-= 1 / h
    slope[w-h+1:w] .+= 1 / h
    D = Matrix(1.0I, w, w) .- ((1:w) .- (w + 1) / 2) * (slope ./ (w - h))'
    Y = box_differences(D[mirror(w), :], m, (1.0, -2.0, 1.0))[1:6m, :]
    est === :mtotdev && return Y
    return hcat(zeros(6m), Y) .- hcat(Y, zeros(6m)) # frequency weights to phase weights
end

function base_rows(est, alpha, m) # weights on the white (even α) or sampled flicker PM (odd α) process summed into the phase
    R = window_rows(est, m)
    for _ in 1:(2 - alpha) ÷ 2
        R = reverse(cumsum(reverse(R, dims=2), dims=2), dims=2)
    end
    return R
end

t2log(t) = t == 0 ? 0.0 : t^2 * log(abs(t))

function flicker_gacv(k) # generalized autocovariance -Δ²[t² ln|t|](k) of sampled flicker PM
    k < 200 && return -(t2log(k + 1.0) - 2t2log(k) + t2log(k - 1.0))
    u = 1.0 / k^2
    return -(2log(k) + 3 - u / 6 - u^2 / 30 - u^3 / 84)
end

function autocorrelation2(G) # K[a+w, b+w] = Σ G[p,q] G[p+a,q+b]
    w = size(G, 1)
    n = nextprod((2, 3, 5), 2w)
    A = zeros(n, n)
    A[1:w, 1:w] .= G
    K = irfft(abs2.(rfft(A)), n)
    ix = mod.(-(w - 1):(w - 1), n) .+ 1
    return K[ix, ix]
end

function lag_nodes(m, J) # lags evaluated for flicker noises: dense near multiples of m/2, geometric between
    s = Set{Int}(0:min(J, 24))
    for k in 0:24, sgn in (-1, 1)
        d = 0.0
        while d <= m / 2
            j = round(Int, k * m / 2 + sgn * d)
            0 <= j <= J && push!(s, j)
            d = max(d + 1, 1.15d)
        end
    end
    j = 12.0m
    while j < J
        push!(s, round(Int, j))
        j *= 1.03
    end
    push!(s, J)
    return sort!(collect(s))
end

function lag_profile(est, alpha, m, J) # (tr(L C₀ L'), r_j for j = 0..J)
    R = base_rows(est, alpha, m)
    G = R' * R
    w = size(G, 1)
    r = zeros(J + 1)
    if iseven(alpha)
        K = autocorrelation2(G)
        for j in 0:min(J, w - 1)
            r[j+1] = K[w+j, w+j]
        end
        return tr(G), r
    end
    c = [flicker_gacv(k) for k in 0:J+w]
    t = sum(G[p, q] * c[abs(p-q)+1] for p in 1:w, q in 1:w)
    K = autocorrelation2(G)
    js = lag_nodes(m, J)
    for part in Iterators.partition(js, 64)
        C = [c[abs(j+a)+1] for a in -(w-1):(w-1), j in part]
        r[part .+ 1] .= vec(sum(C .* (K * C), dims=1))
    end
    for (a, b) in zip(js, js[2:end]), j in a+1:b-1 # linear between the nodes
        r[j+1] = r[a+1] + (r[b+1] - r[a+1]) * (j - a) / (b - a)
    end
    return t, r
end

function exact_edfs(est, alpha, m, Ms)
    J = (m >= 1024 ? 10 : LAG_WINDOWS) * width(est, m)
    t, r = lag_profile(est, alpha, m, J)
    s0, s1 = cumsum(r), cumsum((0:J) .* r)
    return [(k = min(M, J + 1); (M * t)^2 / (2 * (M * s0[k] - s1[k]) - M * r[1])) for M in Ms]
end

function fit_positions(est, m)
    w = SPAN[est] * m
    s = Set(1:10)
    union!(s, max.(1, round.(Int, w .* (1:60) ./ 60)))
    for k in 1:2SPAN[est], d in (0.9, 0.96, 0.985, 1.0, 1.015, 1.04, 1.1)
        push!(s, max(1, round(Int, d * k * m / 2)))
    end
    union!(s, max.(1, round.(Int, w .* (0.004, 0.008, 0.012))))
    union!(s, round.(Int, w .* (1.05, 1.15, 1.3, 1.5, 1.8, 2.2, 3, 4, 6, 10, 20, 50, 200, 1000, 10000)))
    return sort!(collect(s))
end

function test_positions(est, m) # drawn at random, not used in the fit
    w = SPAN[est] * m
    rng = Xoshiro(1000m + length(String(est)))
    return sort!(unique!(vcat(1:4, rand(rng, 1:w, 60), round.(Int, w .* exp.(rand(rng, 40) .* log(3000))))))
end

function minimax(X; iterations=300) # smallest largest |X*b - 1| by Lawson's reweighting
    scale = [norm(x) for x in eachcol(X)]
    Y = X ./ scale'
    w = ones(size(X, 1))
    best, b_best = Inf, zeros(size(X, 2))
    for _ in 1:iterations
        b = (sqrt.(w) .* Y) \ sqrt.(w)
        e = abs.(Y * b .- 1)
        worst = maximum(e)
        worst < best && ((best, b_best) = (worst, b ./ scale))
        w .*= e ./ worst .+ 1e-3
        w ./= sum(w) / length(w)
    end
    return best, b_best
end

# The forms of src/windowedf.jl. Each returns (basis of the head, basis of the tail, factor), with factor·basis·b = 1/EDF.
p_of(r) = r.M / r.m
averaged(span) = (r -> [((r.M - 1 / r.M) / (span * r.m))^k for k in 0:6], r -> [1, -1 / p_of(r)], r -> 1.0, r -> 1 / p_of(r))
const FORMS = Dict{Tuple{Symbol,Int},NTuple{4,Function}}()
for alpha in 2:-1:-2
    FORMS[(:mtotdev, alpha)] = averaged(3)
end
for alpha in 2:-1:-4
    FORMS[(:mhtotdev, alpha)] = averaged(4)
end
for alpha in 0:-1:-2
    FORMS[(:theo1, alpha)] = (r -> (v = (r.M - 1 / r.M) / r.m; vcat([v^k for k in 0:5], [1, v] ./ r.m)),
                              r -> [1, -1 / p_of(r), 1 / r.m, -1 / p_of(r) / r.m], r -> 1.0, r -> 1 / p_of(r))
end
FORMS[(:theo1, 1)] = (
    r -> (p = p_of(r); y = log(p); L = log(r.m); vcat([1, 1 / r.M, L^2, log(r.M) * L^2], r.m * p .* [1, p, y, y^2, y^3, p * y])),
    r -> (L = log(r.m); [r.m, -r.m / p_of(r), L^2, -L^2 / p_of(r)]),
    r -> 1 / (r.M * (7.8518 + 4.2544log(r.m) + 4.1767log(r.m)^2)^2),
    r -> 1 / (r.M * (7.8518 + 4.2544log(r.m) + 4.1767log(r.m)^2)^2))
FORMS[(:htotdev, 2)] = (
    r -> (u = p_of(r) / 3; o = isodd(r.m); [1, 1 / r.m, u, u^2, u^3, u / r.m, max(0, 1 - 0.5 / u), o, o * (1 - 1 / r.M), o / r.m]),
    r -> [1, -1 / p_of(r), 1 / r.m, -1 / p_of(r) / r.m, isodd(r.m) / r.m], r -> 1 / r.M, r -> 1 / r.M)
FORMS[(:htotdev, 1)] = (
    r -> (u = p_of(r) / 3; y = log(u); L = log(r.m); q = 1 - 1 / r.M; k = max(0, 1 - 0.5 / u);
          vcat(r.m * u .* [1, u, u^2, u^3, y, y^2, u * y], [1, q, u, (u * L)^2, k * L, k * L^2, isodd(r.m) * q])),
    r -> (L = log(r.m); [r.m, -r.m / p_of(r), L^2, -L^2 / p_of(r), 1, isodd(r.m) * L^2]),
    r -> 1 / (r.M * (log(r.m) + 0.6647)^2), r -> 1 / (r.M * (log(r.m) + 0.6647)^2))

function averaging_factors(est, alpha) # (fit, test), above the range of the direct sum
    if est === :theo1
        alpha == -1 && return (50, 54, 64, 80, 100, 128, 200, 256, 512, 1024), (58, 90, 180, 300, 700)
        alpha == 1 && return (50, 64, 80, 128, 200, 256, 512, 1024, 2048, 4096), (58, 90, 300, 700, 3000)
        return (130, 160, 200, 256, 512, 1024, 2048), (144, 180, 300, 700)
    elseif est === :mhtotdev
        isodd(alpha) && return (13, 14, 16, 19, 24, 32, 48, 64, 96, 128), (15, 37, 90, 150)
        return (33, 34, 40, 48, 64, 96, 128, 192), (37, 55, 90, 150)
    elseif est === :htotdev
        alpha == 1 && return (17, 18, 20, 23, 24, 32, 33, 48, 64, 96, 128, 256, 512, 1024), (19, 37, 55, 90, 300, 700)
        return (44, 45, 48, 64, 65, 96, 128, 129, 256, 512, 1024), (47, 55, 90, 181, 300, 700)
    end
    isodd(alpha) && return (17, 18, 20, 23, 24, 28, 33, 40, 48, 64, 96, 128, 256), (19, 37, 90, 180)
    return (44, 45, 48, 57, 64, 96, 128, 256), (47, 55, 90, 180)
end

points(est, alpha, ms, positions) =
    reduce(vcat, [(Ms = positions(est, m); [(m=m, M=M, edf=e) for (M, e) in zip(Ms, exact_edfs(est, alpha, m, Ms))]) for m in ms])

function fit_case(est, alpha)
    head, tail, head_factor, tail_factor = FORMS[(est, alpha)]
    fit_ms, test_ms = averaging_factors(est, alpha)
    F = points(est, alpha, fit_ms, fit_positions)
    T = points(est, alpha, test_ms, test_positions)
    io = IOBuffer()
    for (part, basis, factor, inside) in (("head", head, head_factor, r -> r.M <= SPAN[est] * r.m),
                                          ("tail", tail, tail_factor, r -> r.M >= SPAN[est] * r.m))
        matrix(R) = reduce(vcat, [permutedims(Float64.(basis(r))) .* (r.edf * factor(r)) for r in R])
        residual, b = minimax(matrix(filter(inside, F)))
        b = round.(b, sigdigits=6)
        unseen = maximum(abs, matrix(filter(inside, T)) * b .- 1)
        @printf(io, "%-9s α = %2d %s  fit %.2f %%, unseen m and M %.2f %%\n    (%s)\n", est, alpha, part,
                100residual, 100unseen, join(string.(b), ", "))
    end
    e = [_window_edf(est, alpha, r.m, r.M) / r.edf - 1 for r in T]
    worst = argmax(abs.(e))
    @printf(io, "    shipped function on the unseen points: largest error %+.2f %% (m = %d, M = %d)\n",
            100e[worst], T[worst].m, T[worst].M)
    return String(take!(io))
end

cases = sort!(collect(keys(FORMS)), by=k -> (String(k[1]), -k[2]))
isempty(ARGS) || filter!(k -> String(k[1]) in ARGS, cases)
reports = Vector{String}(undef, length(cases))
Threads.@threads :dynamic for i in eachindex(cases)
    reports[i] = fit_case(cases[i]...)
end
foreach(print, reports)
