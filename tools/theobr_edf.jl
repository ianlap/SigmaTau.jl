# Monte Carlo ThêoBR ratio scatter and correlation with Thêo1 (source of `_THEOBR_SCATTER` in src/edf.jl).

using SigmaTau, Distributions, Printf, Random, Statistics
using SigmaTau: _theobr_ratio, _theo1_core, _theo1_edf, _theobr_edf, _THEOBR_U, _THEOBR_SCATTER

const NAMES = ("white FM", "flicker FM", "random-walk FM")
const LADDERS = (("T/2", :half, false), ("T/10", :tenth, true))

function sample(alpha, N, ms, nrec, seed)
    R = zeros(nrec, 2)
    T = zeros(nrec, length(ms))
    Threads.@threads for s in 1:nrec
        x = Vector{Float64}(noise_gen(PhaseData, N, 1.0; h=Dict(alpha => 1.0), rng=Xoshiro(seed + s)).x)
        R[s, 1] = _theobr_ratio(x, 1.0)
        R[s, 2] = _theobr_ratio(x, 1.0; howe=true)
        T[s, :] = _theo1_core(x, ms, 1.0) .^ 2
    end
    return R, T
end

factors(N, us) = [clamp(2 * round(Int, u * N / 1.5), 10, 2 * ((N - 1) ÷ 2)) for u in us]

println("1. Relative scatter of R, measured and modeled")
for (k, alpha) in enumerate((0, -1, -2)), (j, (name, key, _)) in enumerate(LADDERS)
    sc = _THEOBR_SCATTER[key]
    @printf("  %-14s %-4s", NAMES[k], name)
    for (N, nrec) in ((64, 4000), (128, 4000), (256, 4000), (512, 4000), (2048, 2000), (8192, 400))
        R, _ = sample(alpha, N, [10], nrec, 1000N + 100k)
        @printf("  N = %d: %.3f %.3f", N, std(R[:, j]) / mean(R[:, j]), sc.c[k] * sqrt(1 + (sc.n0 / N)^1.5))
    end
    println()
end

println("2. Correlation of ln R with ln Thêo1 at τ/T = ", _THEOBR_U[2:end], ", N = 2048")
for (k, alpha) in enumerate((0, -1, -2))
    R, T = sample(alpha, 2048, factors(2048, _THEOBR_U[2:end]), 4000, 5000k)
    for (j, (name, _, _)) in enumerate(LADDERS)
        @printf("  %-14s %-4s", NAMES[k], name)
        for i in axes(T, 2)
            @printf(" %5.2f", cor(log.(R[:, j]), log.(T[:, i])))
        end
        println()
    end
end

println("   ρ that gives the simulated EDF at T/2 (the values used on flicker and random-walk FM), N = 512, 1024, 2048 and their mean")
for (k, alpha) in ((2, -1), (3, -2))
    ρ = zeros(3, length(_THEOBR_U) - 1)
    for (i, (N, nrec)) in enumerate(((512, 40_000), (1024, 30_000), (2048, 20_000)))
        ms = factors(N, _THEOBR_U[2:end])
        R, T = sample(alpha, N, ms, nrec, 10^7 + 100_000N)
        sR = log1p(_THEOBR_SCATTER.half.c[k]^2 * (1 + (_THEOBR_SCATTER.half.n0 / N)^1.5))
        for (l, m) in enumerate(ms)
            V = R[:, 1] .* T[:, l]
            sT = log1p(2 / _theo1_edf(alpha, m, N))
            ρ[i, l] = (log1p(var(V) / mean(V)^2) - sR - sT) / (2sqrt(sR * sT))
        end
    end
    for row in (eachrow(ρ)..., vec(mean(ρ, dims=1)))
        println("  ", rpad(NAMES[k], 14), join((@sprintf(" %5.2f", r) for r in row)))
    end
end

println("3. EDF measured and modeled, and coverage of the 68.3 % interval, N = 300 and 1024")
covers(v, truth, nu) = v * nu / quantile(Chisq(nu), 0.8415) <= truth <= v * nu / quantile(Chisq(nu), 0.1585)
for N in (300, 1024), (k, alpha) in enumerate((0, -1, -2))
    us = (0.02, 0.1, 0.2, 0.4, 0.6)
    ms = factors(N, us)
    R, T = sample(alpha, N, ms, 4000, 9000N + 100k)
    ffm = if alpha == -1
        mean(
            mean(adev(noise_gen(PhaseData, N, 1.0; h=Dict(-1 => 1.0), rng=Xoshiro(77N + s)),
                      [N ÷ 32, N ÷ 16, N ÷ 8]; ci=false).dev .^ 2)
            for s in 1:2000
        )
    else
        0.0
    end
    truth(tau) = alpha == 0 ? 1 / 2tau : alpha == -1 ? ffm : (2π^2 / 3) * tau * (1 + 1 / (2tau^2))
    for (j, (name, _, howe)) in enumerate(LADDERS)
        @printf("  N = %-4d %-14s %-4s", N, NAMES[k], name)
        for (i, m) in enumerate(ms)
            V = R[:, j] .* T[:, i]
            nu = _theobr_edf(alpha, m, N; howe=howe)
            @printf("  %.2f T: %5.1f %5.1f, %2.0f %%",
                    us[i], 2mean(V)^2 / var(V), nu, 100mean(covers(v, truth(0.75m), nu) for v in V))
        end
        println()
    end
end
