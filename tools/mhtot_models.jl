# Exact bias and EDF of MHTOTDEV (source of `_MHTOT_B*` in src/edf.jl; its EDF now comes from tools/window_edf.jl).

using LinearAlgebra, Printf

const NOISES = (
    (2, "white PM"), (1, "flicker PM"), (0, "white FM"), (-1, "flicker FM"),
    (-2, "random-walk FM"), (-3, "flicker-walk FM"), (-4, "random-run FM"),
)

function boxes(len, m) # third difference of m-sample box sums at every start
    D = zeros(len - 4m + 1, len)
    for j in axes(D, 1)
        D[j, j:j+m-1] .= 1
        D[j, j+m:j+2m-1] .= -3
        D[j, j+2m:j+3m-1] .= 3
        D[j, j+3m:j+4m-1] .= -1
    end
    return D
end

function window_op(m) # M with M'M the window quadratic form (detrend, mirror, difference, normalize)
    L = 4m
    t = range(-1, 1, length=L)
    q = Matrix(qr(hcat(ones(L), t, t .^ 2)).Q)[:, 1:3]
    P = I - q * q'
    E = zeros(3L, L)
    for k in 1:L
        E[k, L + 1 - k] = 1
        E[L + k, k] = 1
        E[2L + k, L + 1 - k] = 1
    end
    return boxes(3L, m) * (E * P) ./ sqrt((8m + 1) * 6.0 * m^4)
end

function factor(alpha, n; sampled=false) # F with Σ = F*F' for n phase samples (Kasdin or sampled 1/f)
    F = Matrix{Float64}(I, n, n)
    if isodd(alpha) && sampled
        g(t) = t == 0 ? 0.0 : t^2 * log(abs(t))
        D(k) = 2 * (g(k + 1) - 2g(k) + g(k - 1))
        F = Matrix(cholesky(Symmetric([D(n) - D(abs(i - j)) / 2 for i in 1:n, j in 1:n])).L)
    elseif isodd(alpha)
        h = ones(4n)
        for k in 1:4n-1
            h[k + 1] = h[k] * (k - 0.5) / k
        end
        H = [i >= j ? h[i - j + 1] : 0.0 for i in 3n+1:4n, j in 1:4n]
        F = Matrix(cholesky(Symmetric(H * H')).L)
    end
    for _ in 1:(isodd(alpha) ? 1 - alpha : 2 - alpha) ÷ 2
        cumsum!(F, F, dims=1)
    end
    return F
end

function bias(alpha, m) # single-window bias; flicker averages Kasdin and sampled 1/f models
    d = vcat(ones(m), fill(-3.0, m), fill(3.0, m), fill(-1.0, m)) ./ sqrt(6.0 * m^4)
    modes = isodd(alpha) ? (false, true) : (false,)
    B = Float64[]
    for sampled in modes
        F = factor(alpha, 4m; sampled)
        push!(B, sum(abs2, window_op(m) * F) / sum(abs2, F' * d))
    end
    return sum(B) / length(B), (maximum(B) / minimum(B) - 1) / 2
end

println("Bias B = E[MHTOTVAR] / E[MHVAR]\n\nnoise              m = 16     64    256   and at m = 2 … 15")
for (alpha, name) in NOISES
    println(rpad(name, 16), join((@sprintf("%7.4f", bias(alpha, m)[1]) for m in (16, 64, 256))),
            "   (", join((@sprintf("%.4f", bias(alpha, m)[1]) for m in 2:15), ", "), ")",
            isodd(alpha) ? @sprintf("   flicker models ±%.1f %% at m = 2", 100 * bias(alpha, 2)[2]) : "")
end

println(
    "\nEDF = b·T/τ − c + d·τ/T + e·(τ/T)³, least squares on relative residuals, ",
    "16 ≤ m ≤ N/4, N = 512, 1024, 2048\n",
)
println("noise                 b       c       d       e   largest residual")
for (alpha, name) in NOISES
    s, y = Float64[], Float64[]
    for N in (512, 1024, 2048)
        F = factor(alpha, N)
        for m in filter(<=(N ÷ 4), unique(round.(Int, 2 .^ (4:0.25:9))))
            L = 4m
            n = N - L + 1
            W = window_op(m)
            q = W' * W
            Q = zeros(N, N)
            for o in 0:n-1
                @views Q[o+1:o+L, o+1:o+L] .+= q
            end
            G = F' * Q * F
            push!(s, m / (N - 1))
            push!(y, tr(G)^2 / sum(abs2, G))
        end
    end
    X = hcat(1 ./ s, -ones(length(s)), s, s .^ 3)
    coef = (X ./ y) \ ones(length(y))
    println(rpad(name, 16), @sprintf("%8.4f%8.3f%8.2f%8.1f%10.1f %%", coef..., 100 * maximum(abs.(X * coef ./ y .- 1))))
    alpha == 2 || continue
    ratios = map((256, 1024)) do N
        map(2:15) do m
            n = N - 4m + 1
            W = window_op(m)
            q = W' * W
            Q = zeros(N, N)
            for o in 0:n-1
                @views Q[o+1:o+4m, o+1:o+4m] .+= q
            end
            tr(Q)^2 / sum(abs2, Q) / ([(N - 1) / m, -1, m / (N - 1), (m / (N - 1))^3]' * coef)
        end
    end
    println(
        "  white PM, exact EDF over the model at m = 2 … 15: (",
        join((@sprintf("%.3f", v) for v in sum(ratios) ./ 2), ", "),
        ")",
    )
end
