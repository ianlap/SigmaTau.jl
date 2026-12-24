# test/stab/pdev_edf_mc.jl — fast regression tripwire for the PVAR (PDEV) EDF
# model wired in `src/edf.jl::_pvar_edf`, after Vernotte–Chen–Rubiola
# 2020 (arXiv:2005.13631).
#
# White PM is exact and has its own test at the end. For the other noises this is
# NOT a precision check — the model is published, not measured here. A tiny fresh
# Monte Carlo (N=1025, R=200) re-measures the EDF as ν = 2·E[V]²/Var[V]
# (the paper's Eq. 19) at a few (α, m) cells inside the m ≤ N/4 validity window
# and asserts it falls within a loose multiplicative tolerance of `_pvar_edf`, so
# a silent drift in the kernel or the synthesis is caught. With R=200 the EDF
# sampling SE is ≈ √(2/200) ≈ 10 %, hence the deliberately loose 25 % tolerance.

using Test
using Random
using Statistics
using SigmaTau
using SigmaTau: _gen_powerlaw_y, _pvar_edf

@testset "PDEV/PVAR EDF regression (fast MC tripwire)" begin
    N    = 1025
    tau0 = 1.0
    R    = 200
    ms   = [4, 16, 64]                       # all in the m ≤ N/4 (=256) window
    seed = 20260531
    # Process-stable seed (plain integer arithmetic), deterministic across Julia
    # versions. α+3 maps {-2..2} → {1..5}.
    sd(alpha, r) = seed + 1_000_003 * r + 7919 * (alpha + 3) + N

    for alpha in (2, 0, -2)
        V = Matrix{Float64}(undef, length(ms), R)   # PVAR estimates (dev²)
        for r in 1:R
            rng = Xoshiro(sd(alpha, r))
            pd  = PhaseData(cumsum(_gen_powerlaw_y(float(alpha), N; rng=rng)), tau0)
            V[:, r] = pdev(pd, ms; ci=false).dev .^ 2
        end

        for k in eachindex(ms)
            m       = ms[k]
            meanV   = mean(@view V[k, :])
            varV    = var(@view V[k, :])
            edf     = 2 * meanV^2 / varV
            edf_pred = _pvar_edf(alpha, m, N)

            @test isfinite(edf) && edf > 0
            @test isfinite(edf_pred) && edf_pred > 0
            @test isapprox(edf, edf_pred; rtol = 0.25)
        end
    end

    # Cheap structural checks on the public API (one representative record).
    rng = Xoshiro(sd(0, 1))
    pd  = PhaseData(cumsum(_gen_powerlaw_y(0.0, N; rng=rng)), tau0)
    grid = [1, 2, 4, 8, 16, 32, 64, 128]

    r = pdev(pd, grid)                        # ci=true (default)
    @test length(r.edf) == length(grid)
    @test all(isfinite, r.edf) && all(>(0), r.edf)
    @test all(isfinite, ci_lower(r)) && all(isfinite, ci_upper(r))
    @test all(ci_lower(r) .<= r.dev .+ 1e-12) && all(r.dev .<= ci_upper(r) .+ 1e-12)
    @test !isempty(r.noise_type)
    # EDF decreases with τ across the formula window (m ≤ N/4).
    @test issorted(r.edf[1:6]; rev = true)

    rf = pdev(pd, grid; ci = false)      # empty-CI contract preserved
    @test isempty(rf.edf) && isempty(rf.noise_type)
    @test isempty(rf.ci)
    @test rf.neff == N .- 2 .* grid      # pdev: N − 2m windows, even with ci=false

    # PVAR(τ₀) ≡ AVAR(τ₀): kernel identity at m = 1, and EDF uses ADEV's value.
    @test pdev(pd, [1]; ci = false).dev[1] == adev(pd, [1]; ci = false).dev[1]
    @test _pvar_edf(0, 1, N) == SigmaTau._calc_edf_core(0, 2, 1, 1, 1, N)
end

@testset "PDEV EDF on white PM is exact" begin
    edf(m, N) = SigmaTau.calculate_edf(:pdev, [1.0], [:WPM], [m], [Float64(m)], N, N - 1.0)[1]
    # At m = 2 the weights 1/2, -1/2, -1/2, 1/2 correlate by -1/4, -1/2, 1/4 at lags 1, 2, 3, so with
    # M = N - 4 windows EDF = M^2 / (M + (M-1)/8 + (M-2)/2 + (M-3)/8). The published fit gives 192.5 at N = 256.
    for N in (16, 256, 1024)
        M = N - 4
        @test edf(2, N) ≈ 4M^2 / (7M - 6)
    end
    # Quadratic form of the kernel itself: EDF = tr(Q)^2 / tr(Q^2)
    N = 24
    form(x, m) = pdev(PhaseData(x, 1.0), [m]; ci=false).dev[1]^2
    unit(i...) = [Float64(k in i) for k in 1:N]
    for m in (2, 3, 4, 7, 8, 9, 11)
        d = [form(unit(i), m) for i in 1:N]
        Q = [i == j ? d[i] : (form(unit(i, j), m) - d[i] - d[j]) / 2 for i in 1:N, j in 1:N]
        @test edf(m, N) ≈ sum(d)^2 / sum(abs2, Q)
    end
    # No window, one window, and averaging factors whose cubes overflow Int64
    @test isnan(edf(12, 24))
    @test edf(12, 25) ≈ 1
    @test edf(3 * 10^7, 10^8) ≈ edf(3 * 10^4, 10^5) rtol = 1e-6
end

@testset "PDEV EDF on FM noises is exact for instantaneous readings at m = 2 to 8" begin
    edf(noise, m, N) = SigmaTau.calculate_edf(:pdev, [1.0], [noise], [m], [Float64(m)], N, N - 1.0)[1]
    # Exact lag sums for continuous noise read at an instant (N = 64, 256, 1024, 4096), 256-bit arithmetic
    for (noise, m, values) in (
            (:WFM,  2, (40.4494, 168.4456, 680.4447, 2728.4445)),
            (:FFM,  2, (41.8827, 174.6042, 705.5017, 2829.0940)),
            (:RWFM, 2, (34.7356, 145.0790, 586.4580, 2351.9752)),
            (:RWFM, 8, (6.5411,  31.3801,  130.7868, 528.4226)))
        @test all(isapprox.(edf.(noise, m, (64, 256, 1024, 4096)), values; atol=1e-3))
    end
    # Exact quadratic form tr(QΣ)² / tr((QΣ)²) directly from the kernel and continuous instantaneous GACV
    N = 21
    gacv(α, k) = (t = abs(Float64(k)); α == 0 ? -t : α == -1 ? (t == 0 ? 0.0 : t^2 * log(t)) : t^3)
    for (noise, α) in ((:WFM, 0), (:FFM, -1), (:RWFM, -2))
        S = [gacv(α, i - j) for i in 1:N, j in 1:N]
        for m in 2:8
            form(i...) = pdev(PhaseData([Float64(k in i) for k in 1:N], 1.0), [m]; ci=false).dev[1]^2
            d = form.(1:N)
            Q = [i == j ? d[i] : (form(i, j) - d[i] - d[j]) / 2 for i in 1:N, j in 1:N]
            A = Q * S
            @test edf(noise, m, N) ≈ sum(A[i, i] for i in 1:N)^2 / sum(A .* A') rtol = 1e-8
        end
    end
    # Single window, no window (also above m = 8), and flicker tail scaling
    for noise in (:WFM, :FFM, :RWFM)
        @test edf(noise, 8, 17) ≈ 1.0
        @test isnan(edf(noise, 8, 16)) && isnan(edf(noise, 9, 18))
        @test edf(noise, 8, 10^6) / (10^6 - 16) ≈ edf(noise, 8, 10^4) / (10^4 - 16) rtol = 1e-3
    end
end
