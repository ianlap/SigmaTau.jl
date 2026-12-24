# Exact PM bias/EDF of TOTDEV, PM bias of HTOTDEV and small-m MTOT/HTOT bias (source of src/edf.jl tables).

using LinearAlgebra, Printf

const CONST = (
    kappa=0.93,
    c_fpm=4.75,
    htot=Dict(2 => (c=2.0, s0=0.125, a=1.0, b=0.03), 1 => (c=2.5, s0=0.16, a=0.6, b=0.04)),
)

function factor(noise, n) # F with Σ = F*F' for n phase samples (:white, :sampled, :kasdin)
    noise == :white && return Matrix{Float64}(I, n, n)
    if noise == :sampled
        g(t) = t == 0 ? 0.0 : t^2 * log(abs(t))
        D(k) = 2 * (g(k + 1) - 2g(k) + g(k - 1))
        return Matrix(cholesky(Symmetric([D(n) - D(abs(i - j)) / 2 for i in 1:n, j in 1:n])).L)
    end
    h = ones(4n)
    for k in 1:4n-1
        h[k + 1] = h[k] * (k - 0.5) / k
    end
    H = [i >= j ? h[i - j + 1] : 0.0 for i in 3n+1:4n, j in 1:4n]
    return Matrix(cholesky(Symmetric(H * H')).L)
end

function tot_op(N, m) # TOTVAR operator M with TOTVAR = ||Mx||^2
    M = zeros(N - 2, N)
    function put!(row, k, c)
        if k < 1
            row[1] += 2c
            row[2 - k] -= c
        elseif k > N
            row[N] += 2c
            row[2N - k] -= c
        else
            row[k] += c
        end
    end
    for n in 2:N-1
        row = @view M[n - 1, :]
        put!(row, n - m, 1.0)
        put!(row, n, -2.0)
        put!(row, n + m, 1.0)
    end
    return M ./ sqrt(2.0 * (N - 2) * m^2)
end

function htot_window(m) # single TOTHVAR window operator (3m+1 phase samples -> 6m diffs)
    L = 3m
    D = zeros(L, L + 1)
    for j in 1:L
        D[j, j] = -1
        D[j, j + 1] = 1
    end
    h = L ÷ 2
    lo = cld(L, 2) + 1
    slope = zeros(L)
    slope[1:h] .= -1 / h
    slope[lo:L] .= 1 / (L - lo + 1)
    slope ./= isodd(L) ? (L + 1) / 2 : L / 2
    P = I - ((0:L-1) .- Float64(h)) * slope'
    E = zeros(3L, L)
    for k in 1:L
        E[k, L + 1 - k] = 1
        E[L + k, k] = 1
        E[2L + k, L + 1 - k] = 1
    end
    B = zeros(6m, 3L)
    for j in 1:6m
        B[j, j:j+m-1] .= 1
        B[j, j+m:j+2m-1] .= -2
        B[j, j+2m:j+3m-1] .= 1
    end
    return B * E * P * D ./ sqrt(36.0 * m^3)
end

function htot_G(F, m)
    N = size(F, 1)
    W = htot_window(m)
    q = W' * W
    n = N - 3m
    Q = zeros(N, N)
    for o in 0:n-1
        @views Q[o+1:o+3m+1, o+1:o+3m+1] .+= q
    end
    return F' * Q * F ./ n
end

function parent(Fw::Matrix, m, d) # E[AVAR] (d=2) or E[HVAR] (d=3)
    c = d == 2 ? [1.0, -2, 1] : [-1.0, 3, -3, 1]
    v = zeros(d * m + 1)
    v[1:m:end] .= c
    return sum(abs2, Fw' * v) / (sum(abs2, c) / (d == 2 ? 3 : 10 / 3) * m^2)
end
parent(noise::Symbol, m, d) = parent(factor(noise, d * m + 1), m, d)

edf(G) = tr(G)^2 / sum(abs2, G)
lsq(X, y) = (X ./ y) \ ones(length(y)) # relative-residual least squares
worst(model, exact) = 100 * maximum(abs.(model ./ exact .- 1))
grid(lo, hi) = filter(m -> lo <= m <= hi, unique(vcat(2:16, round.(Int, 2 .^ (4:0.25:12)))))

Ns = (512, 1024)
F = Dict((noise, N) => factor(noise, N) for noise in (:white, :sampled), N in Ns)

tot = Dict{Tuple{Symbol,Int,Int},Tuple{Float64,Float64}}()
for noise in (:white, :sampled), N in Ns, m in grid(2, N ÷ 2)
    A = tot_op(N, m) * F[(noise, N)]
    G = A * A'
    tot[(noise, N, m)] = (tr(G) / parent(noise, m, 2), edf(G))
end

println("TOTVAR, white PM")
white_keys = [key for key in keys(tot) if key[1] == :white]
@printf("  B = 1 + (8/3)·⌊m/2⌋/(N − 2): largest difference %.1e\n",
        maximum(abs(tot[(n, N, m)][1] - 1 - (8 / 3) * (m ÷ 2) / (N - 2)) for (n, N, m) in white_keys))
@printf("  EDF = 72N²B²/(140N + 225m + 64m²): largest residual %.1f %%\n",
        worst([72.0 * N^2 * tot[(n, N, m)][1]^2 / (140N + 225m + 64.0 * m^2) for (n, N, m) in white_keys],
              [tot[key][2] for key in white_keys]))

ms = grid(3, 256)
gk = [
    [1 / 512 (m / 512)^2; 1 / 1024 (m / 1024)^2] \
    [tot[(:sampled, N, m)][1]^2 / tot[(:sampled, N, m)][2] for N in Ns]
    for m in ms
]
L = log.(ms)
cg = lsq(hcat(ones(length(ms)), L, L .^ 2), ms ./ first.(gk))
g(m) = m / (cg[1] + cg[2] * log(m) + cg[3] * log(m)^2)
println("\nFlicker PM (sampled process)")
@printf("  AVAR interior, N/EDF → g(m) = m/(%.3f + %.3f ln m + %.3f ln² m): largest residual %.1f %%\n",
        cg..., worst(g.(ms), first.(gk)))
@printf("  κ for m ≥ 16: %.3f to %.3f\n", extrema(last.(gk)[ms .>= 16])...)
sampled_keys = [key for key in keys(tot) if key[1] == :sampled]
@printf("  TOTVAR EDF = B²/(g/N + %.2f·(m/N)²): largest residual %.1f %%\n", CONST.kappa,
        worst([tot[(n, N, m)][1]^2 / (g(m) / N + CONST.kappa * (m / N)^2) for (n, N, m) in sampled_keys],
              [tot[key][2] for key in sampled_keys]))

ms = grid(8, 512)
Fk = factor(:kasdin, 1024)
kk(Fn, noise, m) = (sum(abs2, tot_op(1024, m) * Fn) / parent(noise, m, 2) - 1) * 1023 / m
ks = [kk(F[(:sampled, 1024)], :sampled, m) for m in ms]
kd = [kk(Fk, :kasdin, m) for m in ms]
ck = hcat(ones(length(ms)), log.(ms)) \ ((ks .+ kd) ./ 2)
@printf("  TOTVAR B = 1 + (%.3f + %.3f ln m)·τ/T: largest error in B %.1f %% (sampled), %.1f %% (Kasdin)\n", ck...,
        (worst(1 .+ (ck[1] .+ ck[2] .* log.(ms)) .* ms ./ 1023, 1 .+ kx .* ms ./ 1023) for kx in (ks, kd))...)

ms = grid(2, 512)
hb(Fw::Matrix, m) = sum(abs2, htot_window(m) * Fw) / parent(Fw, m, 3)
hb(noise::Symbol, m) = hb(factor(noise, 3m + 1), m)
Bw = hb.(:white, ms)
Bf = (hb.(:sampled, ms) .+ hb.(:kasdin, ms)) ./ 2
odd = isodd.(ms)
cw = lsq(hcat(odd, -odd ./ ms, .!odd, -.!odd ./ ms), Bw)
println("\nTOTHVAR bias")
@printf("  white PM: B = %.4f − %.4f/m (odd m), %.4f − %.4f/m (even m): largest residual %.2f %%\n", cw...,
        worst(hcat(odd, -odd ./ ms, .!odd, -.!odd ./ ms) * cw, Bw))
Lc = CONST.c_fpm .+ log.(ms)
X = hcat(1 ./ Lc, log.(ms) ./ Lc, -odd ./ ms, -.!odd ./ ms)
cf = lsq(X, Bf)
@printf("  flicker PM: B = (%.3f + %.3f ln m)/(%.2f + ln m) − %.3f/m (odd m) or %.3f/m (even m)\n",
        cf[1], cf[2], CONST.c_fpm, cf[3], cf[4])
@printf("    largest residual, m ≥ 16: %.1f %% (sampled), %.1f %% (Kasdin); m = 2: %+.1f %%, %+.1f %%\n",
        (worst((X * cf)[ms .>= 16], hb.(n, ms[ms .>= 16])) for n in (:sampled, :kasdin))...,
        (100 * ((X * cf)[1] / hb(n, 2) - 1) for n in (:sampled, :kasdin))...)

println("\nTOTHVAR EDF, residual of the form by τ/T (N = 1024), and its largest for m ≥ 16 at both lengths")
for (alpha, noise, gg) in ((2, :white, m -> 2.45), (1, :sampled, g))
    p = CONST.htot[alpha]
    form(N, m, B) = B^2 * (N / gg(m)) * (1 - p.a * exp(-(N - 3m) / (p.b * N))) / (1 + p.c * min(m / (N - 1), p.s0))
    res = Dict{Tuple{Int,Int},Float64}()
    for N in Ns, m in unique(vcat(grid(2, (N - 1) ÷ 3), round.(Int, range(0.25N, (N - 1) / 3, length=12))))
        G = htot_G(F[(noise, N)], m)
        res[(N, m)] = form(N, m, tr(G) / parent(noise, m, 3)) / edf(G) - 1
    end
    near(s) = argmin(m -> abs(m / 1023 - s), [m for (N, m) in keys(res) if N == 1024])
    taus_s = (1 / 64, 1 / 16, 1 / 8, 1 / 4, 0.29, 0.31, 0.325, 1 / 3)
    println("  ", rpad(noise == :white ? "white PM" : "flicker PM", 12),
            join((@sprintf("%.3f: %+.0f %%", m / 1023, 100 * res[(1024, m)]) for m in near.(taus_s)), "   "),
            @sprintf("   largest %.0f %%", 100 * maximum(abs(v) for ((N, m), v) in res if m >= 16)))
end

function cumsum_n(Fw, k)
    for _ in 1:k
        Fw = cumsum(Fw, dims=1)
    end
    return Fw
end

println(
    "\nTOTHVAR bias at m = 2 … 15, α = 0 … −4 (MTOT: α = 2 … −2), ",
    "and its largest distance from either flicker model",
)
for alpha in 0:-1:-4
    noises = iseven(alpha) ? (:white,) : (:sampled, :kasdin)
    B = [[hb(cumsum_n(factor(noise, 3m + 1), (2 - alpha) ÷ 2), m) for m in 2:15] for noise in noises]
    println("  (", join((@sprintf("%.4f", b) for b in sum(B) ./ length(B)), ", "), "),",
            iseven(alpha) ? "" : @sprintf("   ±%.1f %%", 50 * maximum(abs.(B[1] ./ B[2] .- 1))))
end

wfm_ratios = map((256, 1024)) do N
    Fw = cumsum_n(factor(:white, N), 1)
    [edf(htot_G(Fw, m)) / (((N - 1) / m) / (0.559 + 1.004 * m / (N - 1))) for m in 2:15]
end
println("\nTOTHVAR white FM, exact EDF over Howe (2005) at m = 2 … 15:")
println("  (", join((@sprintf("%.3f", v) for v in sum(wfm_ratios) ./ 2), ", "), ")")
