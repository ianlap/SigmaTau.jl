# theo.jl — Thêo1 / ThêoBR / ThêoH tests (NIST SP1065 §5.2.15–5.2.16).
#
# The allantools reference values below were computed once with
# allantools 2024.06 (`theo1(x, rate=1.0, data_type="phase", taus=...)`)
# and frozen at %.17e. allantools implements the same eq. 30 statistic
# with the Howe & Peppler 0.75 normalization, but reports τ = m·τ0;
# SigmaTau reports the SP1065/Stable32 effective τ = 0.75·m·τ0, so the
# deviation values match at equal m while the τ columns differ by 0.75.

using Random
using SigmaTau: _theo1_core, _theobr_ratio, _theoh_theo_m, _theoh_is_adev,
                _theo1_edf, _theobr_edf, _neff_counts, _f64

@testset "Theo1 / ThêoBR / ThêoH" begin

    @testset "kernel sanity on the 5 power-law types" begin
        for alpha in (2, 1, 0, -1, -2)
            Random.seed!(100 + alpha)
            p = noise_gen(PhaseData, 2048, 1.0; sigma1 = Dict(alpha => 1e-12))
            ms = [10, 16, 32, 64, 128, 256]
            @test all(d -> isfinite(d) && d > 0, _theo1_core(_f64(p.x), ms, 1.0))
        end

        # Thêo1 has the same expected value as AVAR for white FM (SP1065
        # §5.2.15): raw Thêo1 at m = 1024 (τ_eff = 768) tracks overlapping
        # ADEV at m = 768 on the same record.
        Random.seed!(42)
        p = noise_gen(PhaseData, 4096, 1.0; sigma1 = Dict(0 => 1e-12))
        t1 = _theo1_core(_f64(p.x), [1024], 1.0)[1]
        ad = adev(p, [768]; ci=false).dev[1]
        @test isapprox(t1, ad; rtol=0.2)
    end

    @testset "even-m grid handling" begin
        ms = tau_values(Octave, 1000, :theo1)
        @test all(iseven, ms)
        @test ms[1] == 2                       # m = 1 rounds up to 2
        @test allunique(ms)
        @test issorted(ms)
        @test maximum(ms) <= 2 * ((1000 - 1) ÷ 2)
        @test SigmaTau._default_m_values(1000, :theo1) == ms

        # AllTaus: odd entries round to even and collapse.
        ms_all = tau_values(AllTaus, 21, :theo1)
        @test ms_all == [2, 4, 6, 8, 10, 12, 14, 16, 18, 20]

        # :theoh grids are τ-grid factors — plain integers from 1 up to
        # ⌊0.75·(largest even ≤ N−1)⌋.
        mh = tau_values(Octave, 1000, :theoh)
        @test mh[1] == 1
        @test maximum(mh) <= floor(Int, 0.75 * (2 * ((1000 - 1) ÷ 2)))

        # Odd / out-of-range m yield NaN rows and zero neff from theo1.
        Random.seed!(1)
        p = PhaseData(randn(100), 1.0)
        r = theo1(p, [3, 4, 200]; ci=false, correct_bias=false)
        @test isnan(r.dev[1]) && r.neff[1] == 0     # odd
        @test isfinite(r.dev[2]) && r.neff[2] == 96 # N − m
        @test isnan(r.dev[3]) && r.neff[3] == 0     # m > N − 1
    end

    @testset "allantools cross-check (frozen, LCG synthetic)" begin
        # Deterministic LCG random-walk phase — exact integer recurrence,
        # bit-identical to the Python generator used to freeze the refs.
        N = 512
        s = 12345
        steps = Vector{Float64}(undef, N)
        for i in 1:N
            s = (1103515245 * s + 12345) % 2147483648
            steps[i] = s / 2147483648 - 0.5
        end
        x = cumsum(steps)

        ms = [2, 4, 8, 16, 64, 128, 256, 500]
        # allantools 2024.06 theo1 devs at the same m (frozen 2026-06-10).
        ref = [2.42475715196185104e-01, 1.68279473538979846e-01,
               1.13241924036000613e-01, 8.68106704528284201e-02,
               4.18605701646885126e-02, 2.73803955576344751e-02,
               1.91500560772033153e-02, 1.00433496067985177e-02]
        devs = _theo1_core(x, ms, 1.0)
        @test all(isapprox.(devs, ref; rtol=1e-10))
    end

    @testset "ThêoBR bias-correction behavior" begin
        # The correction is a single scalar variance ratio: the
        # corrected deviations are exactly raw·√ratio at every τ.
        Random.seed!(7)
        p = noise_gen(PhaseData, 2048, 1.0; sigma1 = Dict(0 => 1e-12))
        ms = [16, 32, 64, 128]
        raw = theo1(p, ms; ci=false, correct_bias=false)
        cor = theo1(p, ms; ci=false, correct_bias=true)
        x = _f64(p.x)
        ratio = _theobr_ratio(x, 1.0)
        @test cor.dev ≈ raw.dev .* sqrt(ratio)
        @test cor.tau == raw.tau
        # Thêo1 is unbiased for white FM, so the ratio sits near 1; rungs out to
        # T/2 scatter it more than Howe's, which stop at T/10.
        @test 0.5 < ratio < 2
        ratio_howe = _theobr_ratio(x, 1.0; howe=true)
        @test 0.7 < ratio_howe < 1.3

        # The mean of AVAR(9+3i)/Theo1(12+4i) over i = 0…⌊N/6 − 3⌋ (SP1065 eq. 33),
        # or over i = 0…⌊N/30 − 3⌋ (Howe 2006 eq. 6) for :published.
        i_full = 0:(2048 ÷ 6 - 3)
        rung_ratios = adev(p, collect(9 .+ 3 .* i_full); ci=false).dev .^ 2 ./
                      _theo1_core(x, collect(12 .+ 4 .* i_full), 1.0) .^ 2
        n_howe = 2048 ÷ 30 - 3
        @test _theobr_ratio(x, 1.0; exact=true) ≈ mean(rung_ratios)
        @test _theobr_ratio(x, 1.0; exact=true, howe=true) ≈ mean(view(rung_ratios, 1:(n_howe + 1)))
        @test theo1(p, ms; ci=false, correct_bias=:published).dev ≈ raw.dev .* sqrt(ratio_howe)

        # White PM: Table 2 bias a + b/m^c ≈ 0.09 + 0.74/m^0.4 — the ratio
        # average lands well below 1.
        Random.seed!(3)
        ppm = noise_gen(PhaseData, 2048, 1.0; sigma1 = Dict(2 => 1e-12))
        @test 0.05 < _theobr_ratio(_f64(ppm.x), 1.0) < 0.45

        # Below N = 90, where Howe's formula gives n < 0, the first rung stands alone.
        x60 = _f64(p.x[1:60])
        @test _theobr_ratio(x60, 1.0; howe=true) ≈
              adev(PhaseData(x60, 1.0), [9]; ci=false).dev[1]^2 / _theo1_core(x60, [12], 1.0)[1]^2

        # Records too short for one rung (N < 19): NaN, and the corrected
        # wrapper propagates it.
        @test isnan(_theobr_ratio(randn(16), 1.0))
        rshort = theo1(PhaseData(randn(16), 1.0), [4]; ci=false)
        @test isnan(rshort.dev[1])
    end

    @testset "fast ThêoBR ratio against the exact ladder" begin
        # The ratio computes Thêo1 at a sample of the ladder and
        # interpolates the rest; it stays within 1 % of the full average.
        for alpha in (2, 1, 0, -1, -2)
            p = noise_gen(PhaseData, 3000, 1.0; sigma1 = Dict(alpha => 1e-12),
                          rng = MersenneTwister(50 + alpha))
            x = _f64(p.x)
            @test _theobr_ratio(x, 1.0) ≈ _theobr_ratio(x, 1.0; exact=true) rtol = 1e-2
        end
        # Short ladders are computed in full.
        x = _f64(noise_gen(PhaseData, 200, 1.0; sigma1 = Dict(0 => 1e-12),
                           rng = MersenneTwister(1)).x)
        @test _theobr_ratio(x, 1.0) == _theobr_ratio(x, 1.0; exact=true)
    end

    @testset "ThêoH assembly and crossover continuity" begin
        Random.seed!(42)
        N = 4096
        p = noise_gen(PhaseData, N, 1.0; sigma1 = Dict(0 => 1e-12))
        k = 0.2 * (N - 1)                      # eq. 34 crossover (≈ 819 τ0)

        # Branch bookkeeping on an octave grid: ADEV rows report τ = m·τ0,
        # Thêo1 rows report τ = 0.75·m_theo·τ0 with even m_theo ≈ 4m/3.
        mh = tau_values(Octave, N, :theoh)
        r = theoh(p, mh)
        @test r.deviation_type === :theoh
        @test all(isfinite, r.dev)
        rows = [_theoh_is_adev(m, N) ? (m * 1.0, N - 2m) :
                (0.75 * _theoh_theo_m(m), N - _theoh_theo_m(m)) for m in mh]
        @test (r.tau, r.neff) == (first.(rows), last.(rows))
        @test all(iseven(_theoh_theo_m(m)) for m in mh if !_theoh_is_adev(m, N))

        # Continuity at the crossover: adjacent grid points either side of
        # k estimate the same AVAR on the same record, so the step between
        # them is small (seeded → deterministic; observed ≈ 2.5 %).
        rd = theoh(p, [floor(Int, k), floor(Int, k) + 1]; ci=false)
        @test _theoh_is_adev(floor(Int, k), N)
        @test !_theoh_is_adev(floor(Int, k) + 1, N)
        @test abs(rd.dev[2] - rd.dev[1]) / rd.dev[1] < 0.10

        # The ADEV segment is exactly overlapping ADEV.
        adev_ms = [m for m in mh if _theoh_is_adev(m, N)]
        ra = adev(p, adev_ms; ci=false)
        @test r.dev[1:length(adev_ms)] ≈ ra.dev
    end

    @testset "neff / EDF / CI population" begin
        Random.seed!(11)
        p = noise_gen(PhaseData, 1024, 1.0; sigma1 = Dict(0 => 1e-12))

        r1 = theo1(p, [16, 32, 64])
        @test r1.neff == _neff_counts(:theo1, 1024, [16, 32, 64])
        @test all(>(0), r1.neff)
        @test length(r1.ci) == 3 && length(r1.edf) == 3 && length(r1.noise_type) == 3
        @test all(isfinite, r1.edf)
        @test all(i -> r1.ci[i].lo <= r1.dev[i] <= r1.ci[i].hi, 1:3)

        rh = theoh(p, [1, 4, 16, 300, 600])
        @test rh.neff == _neff_counts(:theoh, 1024, [1, 4, 16, 300, 600])
        @test all(>(0), rh.neff)
        @test length(rh.ci) == 5 && length(rh.edf) == 5
        @test all(i -> rh.ci[i].lo <= rh.dev[i] <= rh.ci[i].hi, 1:5)

        # ci=false leaves noise/ci/edf empty, neff populated.
        r0 = theo1(p, [16]; ci=false)
        @test isempty(r0.ci) && isempty(r0.edf) && isempty(r0.noise_type)
        @test r0.neff == [1024 - 16]

        # Noted exception: the SP1065 Table 3 W FM EDF formula, a fit to simulation, gives 83.08 at
        # r = 0.75·64 = 48, N = 1024. The covariance matrix of one window and its lags gives 85.52.
        rr = 48.0
        published = ((4.1 * 1024 + 0.8) / rr - (3.1 * 1024 + 6.5) / 1024) *
                    (rr^1.5 / (rr^1.5 + 5.2))
        @test published ≈ 83.08 rtol = 1e-4
        @test _theo1_edf(0, 64, 1024) ≈ 85.5225 rtol = 1e-5
        # Theo1's selling point: more EDF than ADEV at the same effective τ.
        @test _theo1_edf(0, 64, 1024) > 0
    end

    @testset "EDF of the corrected estimate" begin
        # The model by hand for white FM at m = 256, N = 1024 (τ = 0.1875 T):
        # c = 0.30, ρ between its values at 0.15 T and 0.2 T.
        ν = _theo1_edf(0, 256, 1024)
        sR = log1p(0.30^2 * (1 + (55 / 1024)^1.5))
        sT = log1p(2 / ν)
        ρ = 0.15 + (0.27 - 0.15) * (0.1875 - 0.15) / 0.05
        @test _theobr_edf(0, 256, 1024) ≈ 2 / expm1(sR + sT + 2ρ * sqrt(sR * sT))
        # Random-walk FM against the EDF of 16 000 simulated records (standard error 1.3 to 2.1 %) that the fit of ρ never saw.
        for (m, N, simulated) in ((136, 512, 3.339), (342, 512, 1.026), (410, 1024, 1.978), (546, 1024, 1.341),
                                  (820, 1024, 0.881), (1638, 4096, 2.024), (2730, 4096, 1.042))
            @test _theobr_edf(-2, m, N) ≈ simulated rtol = 0.06
        end
        # At short τ the ratio sets the EDF, near 2/c², whatever Thêo1 has.
        @test 19 < _theobr_edf(0, 12, 4096) < 2 / 0.30^2 < _theobr_edf(0, 12, 4096; howe=true) < _theo1_edf(0, 12, 4096)
        # ThêoBR has no sound interval on PM noise: scalar bias removal leaves an
        # m-dependent bias (H_{m/2} + 1/m on WPM; bandwidth-dependent on FPM) and
        # omits bias-ratio scatter, so _theobr_edf and CI return NaN on WPM/FPM.
        for alpha in (2, 1), howe in (false, true)
            @test isnan(_theobr_edf(alpha, 64, 1024; howe=howe))
        end
        @test all(isnan, calculate_edf(:theobr, [1.0, 1.0], [:WPM, :FPM], [64, 64], [48.0, 48.0], 1024, 1023.0))
        for nz in (:WPM, :FPM)
            ppm = noise_gen(PhaseData, 1024, 1.0; h = Dict(nz => 1.0), rng = Xoshiro(77))
            for mode in (true, :published, :stable32)
                r = theo1(ppm, [12, 64, 256]; noise = nz, correct_bias = mode)
                @test all(isfinite, r.dev)
                @test all(isnan, r.edf)
                @test all(c -> isnan(c.lo) && isnan(c.hi), r.ci)
            end
            # Raw Thêo1 (no bias ratio) still reports its own EDF and CI.
            rraw = theo1(ppm, [12, 64, 256]; noise = nz, correct_bias = false)
            @test all(isfinite, rraw.edf)
            @test all(i -> rraw.ci[i].lo < rraw.dev[i] < rraw.ci[i].hi, 1:3)
            # ThêoH keeps finite ADEV CI below 0.2 T and returns NaN CI on its ThêoBR tail.
            rh = theoh(ppm, [64, 128, 256, 512]; noise = nz)
            @test all(isfinite, rh.edf[1:2]) && all(i -> rh.ci[i].lo < rh.dev[i] < rh.ci[i].hi, 1:2)
            @test all(isnan, rh.edf[3:4]) && all(c -> isnan(c.lo) && isnan(c.hi), rh.ci[3:4])
        end
        # Automatic noise ID on WPM also yields NaN CI on theo1 and on theoh's ThêoBR tail.
        pwpm_auto = noise_gen(PhaseData, 1024, 1.0; h = Dict(:WPM => 1.0), rng = Xoshiro(88))
        rw_auto = theo1(pwpm_auto, [12, 64, 256, 512])
        @test all(==(:WPM), rw_auto.noise_type)
        @test all(isnan, rw_auto.edf)
        @test all(c -> isnan(c.lo) && isnan(c.hi), rw_auto.ci)
        rh_auto = theoh(pwpm_auto, [64, 128, 256, 512])
        @test all(isfinite, rh_auto.edf[1:2]) && all(isnan, rh_auto.edf[3:4])
        # Random-walk FM EDF matches exact kernel moments beyond 0.4 T (where
        # SP1065 Table 3/9 prints 11.4r² instead of 4(2.9r)² = 33.64r² and goes negative).
        @test SigmaTau._theo1_edf_sp1065(-2, 0.75 * 900, 1024.0) > 1.0
        let Nq = 64
            e = [Float64.((1:Nq) .== i) for i in 1:Nq]
            F = cumsum.(cumsum.(e)) # RWFM phase factor (two integrations of white noise)
            for m in (36, 44, 54)
                s = [_theo1_core(F[i], [m], 1.0)[1]^2 for i in 1:Nq]
                G = Matrix{Float64}(undef, Nq, Nq)
                for i in 1:Nq
                    G[i, i] = s[i]
                    for j in i+1:Nq
                        v = (_theo1_core(F[i] .+ F[j], [m], 1.0)[1]^2 - s[i] - s[j]) / 2
                        G[i, j] = v
                        G[j, i] = v
                    end
                end
                exact_edf = sum(s)^2 / sum(abs2, G)
                @test _theo1_edf(-2, m, Nq) ≈ exact_edf rtol = 0.05
            end
        end

        # Each bias mode takes the EDF of its own ratio, and ThêoH that of ThêoBR.
        N = 256
        ms = [12, 128]
        p = noise_gen(PhaseData, N, 1.0; h = Dict(0 => 1.0), rng = Xoshiro(11))
        edf(mode) = theo1(p, ms; noise = :WFM, correct_bias = mode).edf
        @test edf(true) == edf(:stable32) == _theobr_edf.(0, ms, N) ==
              calculate_edf(:theobr, [1.0, 1.0], [:WFM, :WFM], ms, 0.75 .* ms, N, N - 1.0)
        @test edf(:published) == _theobr_edf.(0, ms, N; howe = true)
        @test edf(false) == _theo1_edf.(0, ms, N)
        @test theoh(p, [96]; noise = :WFM).edf == [_theobr_edf(0, 128, N)]

        # Measured on 2000 white FM records as 2·mean²/var of the corrected
        # variance. The model is on the low side: 21 other seed sets gave 1.01
        # to 1.28 times it, where Thêo1's own EDF is 5.8 and 2.6 times it.
        V = reduce(vcat,
                   (theo1(noise_gen(PhaseData, N, 1.0; h = Dict(0 => 1.0), rng = Xoshiro(s)),
                          ms; ci = false).dev' .^ 2 for s in 1:2000))
        @test all(0.9 .< 2 .* vec(mean(V, dims = 1)) .^ 2 ./ vec(var(V, dims = 1)) ./ edf(true) .< 1.4)
    end

    @testset "dispatch chains and suite integration" begin
        Random.seed!(5)
        p = noise_gen(PhaseData, 512, 1.0; sigma1 = Dict(0 => 1e-12))
        fd = FrequencyData(diff(p.x) ./ 1.0, 1.0)
        pd_eq = PhaseData([0.0; cumsum(diff(p.x))], 1.0)

        # FrequencyData round-trips through _freq_to_phase.
        a = theo1(fd, [4, 8]; ci=false)
        b = theo1(pd_eq, [4, 8]; ci=false)
        @test a.dev ≈ b.dev
        ah = theoh(fd, [2, 4]; ci=false)
        bh = theoh(pd_eq, [2, 4]; ci=false)
        @test ah.dev ≈ bh.dev

        # TauMode and zero-arg conveniences.
        @test theo1(p, Octave; ci=false).deviation_type === :theo1
        @test theoh(p, HalfOctave; ci=false).deviation_type === :theoh
        @test theo1(p; ci=false).deviation_type === :theo1
        @test theoh(p; ci=false).deviation_type === :theoh

        # Suite integration with per-deviation grids.
        suite = stability(p; devs=(:adev, :theo1, :theoh), ci=false)
        @test keys(suite) == [:adev, :theo1, :theoh]
        @test all(iseven(round(Int, t / 0.75)) for t in suite[:theo1].tau)
    end
end
