# timescale.jl — EWFA, AT1 and the reduced Kalman timescale on simulated ensembles with a known truth.

using Test
using SigmaTau
using Random
using Statistics

@testset "timescales" begin
    q = [1.0, 4.0, 9.0, 16.0] .* 1e-24                    # white FM levels
    ms = [ClockModel(; tau0=1.0, q1=qi) for qi in q]
    cc, _ = simulate_ensemble(ms, 50000; reference=0, rng=MersenneTwister(1))
    adev1(r) = adev(timescale_phase(r), [1]; ci=false).dev[1]
    late = 25000:50000

    ew = timescale(cc; algorithm=:ewfa)
    @test all(ew.weights .≈ 0.25)
    @test adev1(ew) ≈ sqrt(sum(q)) / 4 rtol=0.05            # σ² of an equal mean

    wopt = (1 ./ q) ./ sum(1 ./ q)
    wlate(r) = vec(mean(r.weights[late, :]; dims=1))
    at = timescale(cc)                                      # unbiased (1 - w_i) compensation by default
    @test wlate(at) ≈ wopt rtol=0.1
    @test adev1(at) ≈ sqrt(sum(wopt .^ 2 .* q)) rtol=0.05   # the inverse-variance optimum
    @test adev1(at) < sqrt(q[1])                            # better than the best clock
    @test all(sum(at.weights; dims=2) .≈ 1)
    @test timescale_phase(at).x ≈ at.x[:, 3] .- cc.x[:, 3]   # the same through any clock
    @test at.xhat === at.x                                  # no filter state apart from the scale's own phases
    ex = timescale(cc; bias=:exact)                         # exact for independent errors
    @test wlate(ex) ≈ wopt rtol=0.02
    # Weiss & Weissert (1991) Eq. (6) K term: converges to its analytical fixed point.
    at_paper = timescale(cc; bias=:paper)
    @test wlate(at_paper) ≈ [0.5820, 0.2477, 0.1090, 0.0614] rtol=0.05
    # The paper's constants: m from τ_min (eq. 10), per clock.
    @test SigmaTau._filter_constant(1.0, 1.0) ≈ (sqrt(5 / 3) - 1) / 2
    @test SigmaTau._filter_constant(100.0, 1.0) > SigmaTau._filter_constant(10.0, 1.0)
    @test adev1(timescale(cc; tau_min=[50, 200, 200, 200])) ≈ adev1(at) rtol=0.05
    # τ_min below τ₀ is rejected; past sqrt(2)*τ_min the gap filter constant clamps to 0.
    @test_throws ArgumentError timescale(cc; tau_min=0.5 * cc.tau0)
    xg_all = copy(cc.x[1:500, :])
    xg_all[200:230, :] .= NaN                               # 31-sample all-clock gap (span = 32*τ₀)
    rg_all = timescale(ClockComparisons(xg_all, cc.tau0); algorithm=:at1, tau_min=2.0 * cc.tau0)
    @test rg_all.y[231, :] ≈ (rg_all.x[231, :] .- rg_all.x[199, :]) ./ (32 * cc.tau0)
    # A short record with random-walk FM: the weights fall with the noise.
    rw = [ClockModel(; tau0=1.0, q1=1e-24 * 4.0^k, q2=1e-30 * 4.0^k) for k in 0:3]
    short, _ = simulate_ensemble(rw, 4096; reference=0, rng=Xoshiro(42))
    at_short = timescale(short)
    @test all(<(0), diff(vec(mean(at_short.weights[2048:end, :]; dims=1))))

    @testset "EWFA is the plain mean of the phases" begin
        # Kettering 2023, section 3.1: the mean of the clocks' frequency steps
        # steers the scale, which without gaps is the mean of their phases.
        m = timescale_phase(ew).x
        @test m .- m[1] ≈ -(vec(sum(cc.x; dims=2)) ./ size(cc.x, 2) .- sum(cc.x[1, :]) / size(cc.x, 2)) atol=1e-15
        @test_throws MethodError timescale(cc; algorithm=:ewfa, tau_y=10.0)
    end

    @testset "AT2" begin
        # Same weights as AT1 (the time update is AT1's); frequency by the
        # Kalman update, which in steady state is AT1's filter (eq 17).
        a2 = timescale(cc; algorithm=:at2)
        @test wlate(a2) ≈ wlate(at) rtol=0.05
        @test all(sum(a2.weights; dims=2) .≈ 1)
        τs = [1, 10, 100, 1000, 5000]
        @test adev(timescale_phase(a2), τs; ci=false).dev ≈ adev(timescale_phase(at), τs; ci=false).dev rtol=0.1
        # Units of eqs 13-18: from m(m+1) = σα²/(σ_β²τ) the steady state of the
        # recursion has gain P̂/(σα²+P̂) = 1/(1+m), the AT1 constant of eq 17.
        for (m, σα²) in ((0.5, 4e-26), (30.0, 1e-24), (4000.0, 3e-23))
            s = σα² / (m * (m + 1))
            P = SigmaTau._at2_steady(σα², s)
            P̂ = P + s
            @test σα² * P̂ / (σα² + P̂) ≈ P rtol=1e-12            # a fixed point of (15)
            @test σα² / P̂ ≈ m rtol=1e-9                           # eq 17 with τ-scaled σ_β
        end
        # Random-walk FM clocks: the same steady state, so the same stability up to N/10.
        rw2 = timescale(short; algorithm=:at2)
        @test adev(timescale_phase(rw2), [1, 100, 400]; ci=false).dev ≈
              adev(timescale_phase(at_short), [1, 100, 400]; ci=false).dev rtol=0.15
        x = copy(cc.x)
        x[30000:30100, 1] .= NaN
        x[1:5, 2] .= NaN
        g = timescale(ClockComparisons(x, 1.0); algorithm=:at2)
        @test all(isfinite, timescale_phase(g).x) && all(iszero, g.weights[30000:30100, 1])
        @test all(isfinite, timescale(ClockComparisons(cc.x[1:10, :], 1.0); algorithm=:at2).x)
    end

    @testset "AT2 frequency-step detector" begin
        sms = [ClockModel(; tau0=1.0, q1=q, q2=q * 1e-8) for q in (1e-22, 2e-22, 4e-22, 8e-22)]
        sc, _ = simulate_ensemble(sms, 8000; reference=0, rng=MersenneTwister(5))
        sx = copy(sc.x)
        sx[4001:end, 2] .+= (1:4000) .* 5e-11     # clock 2 steps in frequency
        stepped = ClockComparisons(sx, 1.0)
        off = timescale(stepped; algorithm=:at2)
        on = timescale(stepped; algorithm=:at2, steps=true)
        # Caught at once, the clock kept out of the scale for τ_min and the scale
        # rerun from the step: much steadier at long τ than letting the filter
        # adapt (0.06 to 0.14 of it over 20 seeds). τ_min is given there: its
        # default comes from the record, which holds the step.
        @test all(iszero, on.weights[4001:4020, 2]) && off.weights[4005, 2] > 0.1
        a1000(; kw...) = adev(timescale_phase(timescale(stepped; algorithm=:at2, tau_min=1024.0, kw...)),
                              [1000]; ci=false).dev[1]
        @test a1000(; steps=true) < 0.2 * a1000()
        @test timescale(stepped; algorithm=:at2, steps=false).x == off.x
        # Out of the scale the clock is still estimated (Weiss & Weissert 1991, §4),
        # so its frequency holds the step 20 samples on (0.96 ± 0.08 of it over 200 seeds).
        @test on.y[4020, 2] - on.y[3990, 2] ≈ 5e-11 rtol=0.45
        # :real keeps what was issued: identical up to the catch, and the scale
        # stays continuous where the rerun corrects it.
        re = timescale(stepped; algorithm=:at2, steps=:real)
        @test re.weights[1:4000, :] == on.weights[1:4000, :] && re.x[1:4000, :] == off.x[1:4000, :]
        @test all(iszero, re.weights[4010:4020, 2]) && all(isfinite, timescale_phase(re).x)
        @test re.y[4020, 2] - re.y[3990, 2] ≈ 5e-11 rtol=0.45
        @test maximum(abs, diff(timescale_phase(re).x)) < 20 * maximum(abs, diff(timescale_phase(off).x))
        @test adev(timescale_phase(re), [1000]; ci=false).dev[1] < adev(timescale_phase(off), [1000]; ci=false).dev[1]
        @test timescale(stepped; algorithm=:at2, steps=true).x == on.x
        @test_throws ArgumentError timescale(stepped; algorithm=:at2, steps=:fast)
        # Eq 20 reads the same however the units are chosen: a scaled phase
        # (all variances ∝ c²) and a scaled τ₀ (frequencies ∝ 1/a) change nothing.
        for (c, a) in ((1e3, 1.0), (1.0, 10.0))
            u = timescale(ClockComparisons(sx .* c, a); algorithm=:at2, steps=true)
            @test u.weights ≈ on.weights rtol=1e-6
        end
        @test_throws ArgumentError timescale(stepped; steps=true)
        # At the default 5σ a step-free ensemble triggers nothing (at the paper's
        # 4σ the noisier clocks do: 53 false steps in 24 such runs).
        free = timescale(sc; algorithm=:at2)
        @test timescale(sc; algorithm=:at2, steps=:best).weights == free.weights
        @test timescale(sc; algorithm=:at2, steps=:real).weights == free.weights
        # Readings at every fourth sample: the interval of the equations is the
        # time between readings (Weiss & Weissert 1991, §2.8), so the scale is
        # that of the readings alone, the caught step included.
        x4 = fill(NaN, 32000, 4)
        x4[1:4:end, :] = sx
        ref_stepped = Dict((; algorithm=:ewfa) => timescale(stepped; algorithm=:ewfa),
                           (; algorithm=:at1) => timescale(stepped; algorithm=:at1),
                           (; algorithm=:at2, steps=:real) => re)
        for kw in ((; algorithm=:ewfa), (; algorithm=:at1), (; algorithm=:at2, steps=:real))
            @test timescale(ClockComparisons(x4, 0.25); kw...).x[1:4:end, :] ≈ ref_stepped[kw].x rtol=1e-9
        end
        # Sparse readings with tau_min below 0.71 * dt_nom must not produce negative sbt or DomainError.
        let xs = cumsum(1e-12 .* randn(Xoshiro(7101), 400, 3); dims=1)
            ys = fill(NaN, 400, 3)
            ys[1:4:end, :] = xs[1:4:end, :]
            for tm in (1.0, 2.0, 2.8, 3.0), st in (false, :best, :real)
                rs = timescale(ClockComparisons(ys, 1.0); algorithm=:at2, tau_min=tm, steps=st)
                @test all(isfinite, timescale_phase(rs).x[1:4:end])
            end
        end
        # Step rewind across a late clock's join restores stage, is_late, late_obs and joined_u,
        # and advancing joined_u at late warm-up completion prevents false steps on late clocks.
        let N_rw = 400
            for (step_row, w4_min) in ((200, 0.25), (205, 0.25), (0, 0.20)), st in (:best, :real)
                bad = 0
                w4_f = Float64[]
                for sd in 1:30
                    rng = Xoshiro(7200 + sd)
                    xrw = cumsum(1e-12 .* randn(rng, N_rw, 4); dims=1)
                    step_row > 0 && (xrw[step_row+1:end, 2] .+= 3e-12 .* (1:(N_rw - step_row)))
                    xrw[1:202, 4] .= NaN
                    xrw_f = copy(xrw)
                    xrw_f[:, 4] .+= 1e-11 .* (0:(N_rw - 1))
                    r0 = timescale(ClockComparisons(xrw, 1.0); algorithm=:at2, tau_min=100.0, steps=st)
                    rf = timescale(ClockComparisons(xrw_f, 1.0); algorithm=:at2, tau_min=100.0, steps=st)
                    bad += maximum(abs, timescale_phase(rf).x .- timescale_phase(r0).x) > 1e-14
                    push!(w4_f, mean(rf.weights[230:400, 4]))
                end
                @test bad == 0
                @test median(w4_f) > w4_min
            end
        end
        # Early missed readings and uneven spacing seed the variances after reading 12: windows start
        # no earlier than that, so no clock is left out without a step and later steps are still found.
        let N_sd = 300, uneven = accumulate(+, [1; repeat([2, 2, 3], 70)])
            excluded, found = 0, 0
            for sd in 1:40
                xm = cumsum(1e-12 .* randn(Xoshiro(7700 + sd), N_sd, 4); dims=1)
                xm[[5, 8, 11], :] .= NaN
                rm = timescale(ClockComparisons(xm, 1.0); algorithm=:at2, tau_min=1e9, steps=:best)
                excluded += any(iszero, rm.weights[end, :])
                xu = cumsum(1e-12 .* randn(Xoshiro(7800 + sd), uneven[end], 4); dims=1)
                for (at_read, rate) in ((15, 8e-12), (150, 12e-12))
                    n_st = uneven[at_read]
                    xu[n_st+1:end, 1] .+= rate .* (1:(uneven[end] - n_st))
                end
                yu = fill(NaN, size(xu))
                yu[uneven, :] = xu[uneven, :]
                ru = timescale(ClockComparisons(yu, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
                found += any(iszero, ru.weights[uneven[151:170], 1])
            end
            @test excluded == 0
            @test found == 40
        end
        # Windows are measured in elapsed time: after a gap common to all clocks, a clock with a
        # rate offset and no step stays in the scale.
        for G in (1, 9)
            excluded = 0
            for sd in 1:40
                rng = Xoshiro(7900 + sd)
                xg = cumsum(1e-12 .* randn(rng, 300, 4) .+ 1e-11 .* randn(rng, 4)'; dims=1)
                xg[201:200+G, :] .= NaN
                rg = timescale(ClockComparisons(xg, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
                excluded += any(iszero, rg.weights[201+G:end, :])
            end
            @test excluded == 0
        end
        # The clock that departs from the others is blamed, not the one whose variance its error inflates:
        # a step of the best clock leaves the scale, also when it falls inside a common gap.
        for (s_bl, rate, G) in (([1.0, 2.0, 3.0], 12e-12, 0), ([1.0, 1.0, 2.0, 3.0], 12e-12, 9),
                                ([1.0, 1.0, 2.0, 3.0], 36e-12, 9))
            w_bl = (1 ./ s_bl .^ 2) ./ sum(1 ./ s_bl .^ 2)
            kept, others = 0, 0
            for sd in 1:40
                xb = cumsum(1e-12 .* randn(Xoshiro(8000 + sd), 400, length(s_bl)) .* s_bl'; dims=1)
                opt = xb * w_bl
                xb[201:end, 1] .+= rate .* (1:200)
                xb[201:200+G, :] .= NaN
                rb = timescale(ClockComparisons(xb, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
                dev = -timescale_phase(rb).x .- opt
                kept += abs(dev[400] - dev[260]) / 140 > 0.2 * rate
                others += any(iszero, rb.weights[201+G:end, 2:end])
            end
            @test kept == 0
            @test others == 0
        end
        # A step is tested against the variances of the window start, not those it has inflated itself:
        # it is found early in an unevenly read record, and for a clock that joined late.
        rows_e = accumulate(+, [1; repeat([2, 2, 3], 50)])
        early, joined, false_e = 0, 0, 0
        for sd in 1:20
            xe = cumsum(1e-12 .* randn(Xoshiro(8900 + sd), rows_e[end], 4) .* [1.0 1.0 2.0 3.0]; dims=1)
            ge = fill(NaN, size(xe))
            ge[rows_e, :] = xe[rows_e, :]
            re = timescale(ClockComparisons(ge, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
            false_e += any(iszero, re.weights[rows_e[20:end], :])
            ge[:, 1] .+= 12e-12 .* max.(0, (1:rows_e[end]) .- rows_e[45])
            re = timescale(ClockComparisons(ge, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
            early += any(iszero, re.weights[rows_e[46:65], 1])
            xj = xe[1:250, :]
            xj[1:119, 1] .= NaN
            xj[151:end, 1] .+= 12e-12 .* (1:100)
            rj = timescale(ClockComparisons(xj, 1.0); algorithm=:at2, steps=:best)
            joined += any(iszero, rj.weights[151:170, 1])
        end
        @test early == 20
        @test joined == 20
        @test false_e <= 1
        # Early variances rest on about ten readings, so the test statistic is a Student t: two-sided tails of
        # t = 5 and 9 with 10 and of t = 5 with 60 degrees of freedom, as normal deviates (exact values).
        for (t, nu, z) in ((5.0, 10, 3.4614), (9.0, 10, 4.6043), (5.0, 60, 4.5530))
            @test SigmaTau._t_to_normal(t, nu) ≈ z rtol=0.005
        end
        excluded = count(1:400) do sd
            xq = cumsum(1e-12 .* randn(Xoshiro(89000 + sd), 300, 4) .* [1.0 2.0 3.0 4.0]; dims=1)
            rq = timescale(ClockComparisons(xq, 1.0); algorithm=:at2, tau_min=1e9, steps=:best)
            any(iszero, rq.weights[20:end, :])
        end
        @test excluded <= 4
        # A step while one of three clocks is away: two clocks cannot tell which one stepped, so the decision
        # waits for the third, and the rewind goes back to the step itself.
        for (s_aw, D) in (([1.0, 2.0, 3.0], 10), ([1.0, 1.0, 1.0], 60))
            blamed, peak = [0, 0, 0], Float64[]
            for sd in 1:20
                xa = cumsum(1e-12 .* randn(Xoshiro(9970 + sd), 400, 3) .* s_aw'; dims=1)
                xa[150:149+D, 3] .= NaN
                n_st = 150 + D ÷ 2
                xs = copy(xa)
                xs[n_st+1:end, 1] .+= 12e-12 .* (1:400-n_st)
                r0, rs = (timescale(ClockComparisons(z, 1.0); algorithm=:at2, tau_min=32.0, steps=:best) for z in (xa, xs))
                blamed .+= iszero.([rs.weights[n_st+25, 1], rs.weights[n_st+25, 2], rs.weights[165+D, 3]])
                push!(peak, maximum(abs, timescale_phase(rs).x[n_st:300] .- timescale_phase(r0).x[n_st:300]))
            end
            @test blamed == [20, 0, 0]
            @test median(peak) < 100e-12
        end
        # A clock back from its exclusion whose frequency estimate still lags behind its step does not testify
        # against the healthy one when a third clock steps the same way, nor does its lag count as a new step.
        for (first, gap) in ((25.0, 100), (50.0, 200))
            out = [0, 0]
            for sd in 1:20
                x2 = cumsum(1e-12 .* randn(Xoshiro(9900 + sd), 210 + gap, 3); dims=1)
                x2[151:end, 1] .+= first * 1e-12 .* (1:60+gap)
                x2[151+gap:end, 2] .+= 25e-12 .* (1:60)
                r2 = timescale(ClockComparisons(x2, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
                out .+= [any(iszero, r2.weights[151+gap:end, i]) for i in 2:3]
            end
            @test out == [20, 0]
        end
        # Without an earlier step there is no lag: soon after a long common gap the best clock is blamed for its step.
        wrong = 0
        for sd in 1:20
            x2 = cumsum(1e-12 .* randn(Xoshiro(9950 + sd), 5180, 3) .* [1 5 5]; dims=1)
            x2[5106:end, 1] .+= 15e-12 .* (1:75)
            x2[101:5100, :] .= NaN
            r2 = timescale(ClockComparisons(x2, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
            wrong += any(iszero, r2.weights[5106:end, 2:3])
        end
        @test wrong == 0
        # A common gap longer than the exclusion does not use it up: a large step inside it leaves the scale.
        for (n_st, G, tm) in ((200, 20, nothing), (200, 60, 32.0), (120, 9, nothing))
            kept = 0
            for sd in 1:20
                xg = cumsum(1e-12 .* randn(Xoshiro(9950 + sd), n_st + G + 80, 4) .* [1.0 1.0 2.0 3.0]; dims=1)
                opt = xg * ([1, 1, 1 / 4, 1 / 9] ./ (85 / 36))
                xg[n_st+1:end, 1] .+= 36e-12 .* (1:G+80)
                xg[n_st+1:n_st+G, :] .= NaN
                rg = timescale(ClockComparisons(xg, 1.0); algorithm=:at2, tau_min=tm, steps=:best)
                dev = -timescale_phase(rg).x .- opt
                kept += abs(dev[n_st+G+60] - dev[n_st+G+20]) / 40 > 0.2 * 36e-12
                tm === nothing || @test all(iszero, rg.weights[n_st+G+1:n_st+G+30, 1]) # out for tau_min after the gap
            end
            @test kept == 0
        end
        # A step found shortly before or at the reading that ends a late clock's warm-up rewinds into the
        # warm-up: the clock still gets no weight before its 18th reading.
        for n_st in (195, 197), sd in 1:10
            xl = cumsum(1e-12 .* randn(Xoshiro(8500 + sd), 260, 5); dims=1)
            xl[1:179, 5] .= NaN
            xl[n_st:end, 1] .+= 40e-12 .* (1:261-n_st)
            rl = timescale(ClockComparisons(xl, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
            @test iszero(rl.weights[n_st, 1]) && iszero(rl.weights[1:197, 5]) && rl.weights[198, 5] > 0
        end
        # With only 2 active clocks, step attribution is unidentifiable: the detector
        # must not let reference noise or clock order break a tie.
        let N_tie = 400
            for st in (:best, :real)
                ref_flips = 0
                perm_flips = 0
                for sd in 1:30
                    rng = Xoshiro(7300 + sd)
                    xt = cumsum(1e-12 .* randn(rng, N_tie, 2); dims=1)
                    xt[201:end, 1] .+= 1e-11 .* (1:(N_tie - 200))
                    ref = cumsum(5e-12 .* randn(rng, N_tie))
                    r0 = timescale(ClockComparisons(xt, 1.0); algorithm=:at2, tau_min=100.0, steps=st)
                    rr = timescale(ClockComparisons(xt .- ref, 1.0); algorithm=:at2, tau_min=100.0, steps=st)
                    r1 = timescale(ClockComparisons(xt .- xt[:, 1], 1.0); algorithm=:at2, tau_min=100.0, steps=st)
                    rp = timescale(ClockComparisons(xt[:, [2, 1]], 1.0); algorithm=:at2, tau_min=100.0, steps=st)
                    ref_flips += (maximum(abs, rr.weights .- r0.weights) > 1e-10 ||
                                  maximum(abs, r1.weights .- r0.weights) > 1e-10)
                    perm_flips += maximum(abs, rp.weights[:, [2, 1]] .- r0.weights) > 1e-10
                end
                @test ref_flips == 0
                @test perm_flips == 0
            end
        end
    end

    @testset "caps, gaps and outliers" begin
        capped = timescale(cc; wmax=0.4)
        @test maximum(capped.weights[late, :]) <= 0.4 + 1e-12
        x = copy(cc.x)
        x[30000:30100, 1] .= NaN
        gap = timescale(ClockComparisons(x, 1.0))
        @test all(iszero, gap.weights[30000:30100, 1]) && all(isnan, gap.error[30000:30100, 1])
        clean = timescale(ClockComparisons(x, 1.0); outlier=4)
        x[40000, 2] += 1e-9
        r = timescale(ClockComparisons(x, 1.0); outlier=4)
        @test r.weights[40000, 2] == 0                      # a 1 ns jump is left out
        @test abs(timescale_phase(r).x[40000] - timescale_phase(clean).x[40000]) < 1e-11
        @test timescale(ClockComparisons(x, 1.0)).weights[40000, 2] > 0   # not by default
        # After a gap common to all clocks the errors have grown with it, and so has the limit.
        x[41000:41098, :] .= NaN
        @test all(>(0), timescale(ClockComparisons(x, 1.0); outlier=4).weights[41099, :])
    end

    @testset "a clock back from a gap joins anew" begin
        # No paper gives a rule. The clock has no weight at its first reading
        # after the gap and the scale does not step there.
        x = cc.x[1:8000, :]
        x[3001:5000, 1] .= NaN
        cg = ClockComparisons(x, 1.0)
        function rejoin(; kw...)                            # step at the return over the scale's rms step
            r = timescale(cg; kw...)
            e = timescale_phase(r).x
            @test r.weights[5001, 1] == 0 && r.weights[5002, 1] > 0
            abs(e[5001] - e[5000]) / sqrt(mean(abs2, diff(e[1:3000])))
        end
        @test rejoin(; algorithm=:ewfa) < 8
        @test rejoin(; algorithm=:at1) < 8
        @test rejoin(; algorithm=:at2, steps=true) < 8
        @test rejoin(; algorithm=:stein, models=ms, pivot=2) < 8
        # While a single clock runs alone, its ε² is not updated against itself.
        m3 = [ClockModel(; tau0=1.0, q1=qi) for qi in (1e-24, 4e-24, 9e-24)]
        c3, _ = simulate_ensemble(m3, 6000; reference=0, rng=Xoshiro(7))
        x3 = copy(c3.x)
        x3[2001:4000, 2:3] .= NaN
        at_full = timescale(c3; bias=:exact)
        at_solo = timescale(ClockComparisons(x3, 1.0); bias=:exact)
        @test at_solo.weights[4050, 1] ≈ at_full.weights[4050, 1] atol=0.02
        # Without the 0.999 guard, a dominant clock above weight 0.999 still loses
        # weight when it degrades instead of locking into an absorbing corner.
        let tau0_d = 86400.0, N_d = 600, s_d = [1e-15, 1e-15, 1e-12, 1e-12]
            stuck = 0
            for sd in 1:20
                rng = Xoshiro(5300 + sd)
                xd = zeros(N_d, 4)
                for j in 1:4
                    p = 0.0
                    for n in 2:N_d
                        a = (j == 1 && n > 150) ? 1e-11 * sqrt(tau0_d) : s_d[j] * sqrt(tau0_d)
                        p += a * randn(rng)
                        xd[n, j] = p
                    end
                end
                xd[51:end, 2] .= NaN # remaining maser enters >0.999 weight before failing at day 151
                rd = timescale(ClockComparisons(xd .- xd[:, 3], tau0_d); tau_min=1e9)
                stuck += rd.weights[end, 1] > 0.1
            end
            @test stuck == 0
        end
        # After a gap common to all clocks, E^2 is divided by the number of elapsed steps
        # (dt / dt_nom) and weighted against nominal-step memory so weights stay accurate.
        let sg = [1.0, 2, 3, 4] .* 1e-12, wog = (1 ./ sg .^ 2) ./ sum(1 ./ sg .^ 2)
            for (t0, Ng, G, lim) in ((86400.0, 1000, 30, 0.18), (1.0, 4000, 1000, 0.08))
                h = Ng ÷ 2
                errs = Float64[]
                for sd in 1:30
                    rng = Xoshiro(6400 + sd)
                    xg = zeros(Ng, 4)
                    for j in 1:4
                        a = sg[j] * sqrt(t0)
                        p = 0.0
                        for n in 2:Ng
                            p += a * randn(rng)
                            xg[n, j] = p
                        end
                    end
                    xg[h+1:h+G, :] .= NaN
                    rg = timescale(ClockComparisons(xg, t0); tau_min=1e9)
                    push!(errs, sqrt(sum(abs2, rg.weights[h + G + 2, :] .- wog) / sum(abs2, wog)))
                end
                @test median(errs) < lim
            end
        end
    end

    @testset "one extra close reading changes nothing" begin
        # Daily readings on an hourly grid with one more an hour after that of day 50: the memory, the
        # online tau_min, the variances and the step detector are those of the record without it.
        day = 86400.0
        function hourly(d, extra)
            a = fill(NaN, 24 * (size(d, 1) - 1) + 1, size(d, 2))
            a[1:24:end, :] = d
            extra && (a[24*50+2, :] = d[51, :] .+ (d[52, :] .- d[51, :]) ./ 24)
            return ClockComparisons(a, 3600.0)
        end
        for alg in (:at1, :at2)
            failed = [Float64[], Float64[]]
            found = 0
            for sd in 1:20
                g = 1e-10 .* randn(Xoshiro(8100 + sd), 151, 4) .* [1.0 2.0 2.0 3.0]
                g[56:end, 1] .*= 10                         # the best clock fails 5 days later
                d = cumsum(g; dims=1)
                for (q, extra) in enumerate((false, true))
                    rx = timescale(hourly(d, extra); algorithm=alg, tau_min=1e9)
                    push!(failed[q], mean(rx.weights[24 .* (65:110) .+ 1, 1]))
                end
                alg === :at2 || continue
                d = cumsum(1e-10 .* randn(Xoshiro(8130 + sd), 151, 4) .* [1.0 1.0 2.0 3.0]; dims=1)
                d[57:end, 1] .+= 12e-10 .* (1:95)
                rx = timescale(hourly(d, true); algorithm=:at2, tau_min=32day, steps=:best)
                found += any(iszero, rx.weights[24 .* (57:87) .+ 1, 1])
            end
            @test mean(failed[2]) ≈ mean(failed[1]) rtol=0.1
            @test alg === :at1 || found == 20
        end
        m16 = [ClockModel(; tau0=day, q1=1e-20 / day * k, q2=3 * 1e-20 / day * k / (16day)^2) for k in (1, 4, 4, 9)]
        long = [Float64[], Float64[]]
        for sd in 1:8
            c16, _ = simulate_ensemble(m16, 1300; reference=0, rng=Xoshiro(8160 + sd))
            for (q, extra) in enumerate((false, true))
                zx = timescale_phase(timescale(hourly(c16.x, extra); algorithm=:at1)).x[1:24:end]
                push!(long[q], adev(PhaseData(zx[200:end], day), [32]; ci=false).dev[1])
            end
        end
        @test sqrt(mean(abs2, long[2]) / mean(abs2, long[1])) < 1.05
        # The variances stored for a rewind, of a late clock and at a hand-over follow the same unit.
        apart = [Float64[], Float64[]]
        found = 0
        for sd in 1:20
            rng = Xoshiro(8800 + sd)
            two = cumsum(1e-10 .* randn(rng, 131, 5) .* [1.0 1.0 1.0 2.0 3.0]; dims=1)
            two[50:end, 1] .+= 12e-10 .* (1:82)               # found across the extra reading
            two[62:end, 2] .+= 5e-10 .* (1:70)
            rx = timescale(hourly(two, true); algorithm=:at2, tau_min=32day, steps=:best)
            found += any(iszero, rx.weights[24 .* (61:71) .+ 1, 2])
            joins = cumsum(1e-10 .* randn(rng, 131, 5) .* [1.0 2.0 2.0 3.0 1.0]; dims=1)
            joins[1:60, 5] .= NaN
            hand = cumsum(1e-10 .* randn(rng, 131, 4); dims=1)
            hand[1:88, 2:3] .= NaN
            hand[1:93, 4] .= NaN                              # still warming up when 2 and 3 take over
            hand[101:end, 1] .= NaN
            for (q, (d, days)) in enumerate(((joins, 78:89), (hand, 112:121)))
                a, b = (timescale(hourly(d, e); algorithm=:at2, tau_min=1e9).weights[24 .* days .+ 1, :] for e in (false, true))
                push!(apart[q], mean(abs, a .- b))
            end
        end
        @test found >= 17
        @test mean(apart[1]) < 0.02 && mean(apart[2]) < 0.02
        # So do those at the start of a detector window that reaches back across the extra reading.
        early = count(1:20) do sd
            back = cumsum(1e-10 .* randn(Xoshiro(8820 + sd), 131, 4); dims=1)
            back[49:end, 1] .+= 4e-10 .* (1:83)
            rb = timescale(hourly(back, true); algorithm=:at2, tau_min=32day, steps=:real)
            any(iszero, rb.weights[24 .* (49:57) .+ 1, 1])
        end
        @test early >= 14
    end

    @testset "the unit of phase changes nothing" begin
        # Clocks a million times quieter give the same weights and the same scale: no absolute floor.
        # A power of two is exact in floating point, so there the result is the same to the last bit.
        for sd in 1:4
            mu = [ClockModel(; tau0=1.0, q1=1e-24, q2=3e-24 / m^2) for m in (8.0, 32.0, 128.0, 1e6, 32.0)]
            cu, _ = simulate_ensemble(mu, 2048; reference=0, rng=Xoshiro(8300 + sd))
            xu = copy(cu.x)
            xu[1:700, 5] .= NaN                             # joins late
            xu[900:905, :] .= NaN
            for kw in ((; algorithm=:ewfa), (; algorithm=:at1), (; algorithm=:at1, bias=:paper, outlier=4),
                       (; algorithm=:at2), (; algorithm=:at2, steps=:best))
                r1 = timescale(ClockComparisons(xu, 1.0); kw...)
                rs = timescale(ClockComparisons(xu .* 1e-6, 1.0); kw...)
                rb = timescale(ClockComparisons(xu .* 2.0^-20, 1.0); kw...)
                @test rs.weights ≈ r1.weights rtol=1e-6
                @test isequal(rb.weights, r1.weights) && isequal(rb.x, r1.x .* 2.0^-20)
            end
        end
    end

    @testset "a clock that joins late starts from its own readings" begin
        # Weiss & Weissert 1991, §2.7: ε² starts from the clock's own
        # characterization. The best clock, with a rate of 10⁻¹¹, joins at
        # sample 20001: it has its weight at once (1.02 of the optimum, 0.99 to
        # 1.06 over 40 seeds) and the scale keeps its rate (within 4×10⁻¹⁴).
        x = copy(cc.x)
        x[:, 1] .+= (0:49999) .* 1e-11
        x[1:20000, 1] .= NaN
        lj = ClockComparisons(x, 1.0)
        @test mean(timescale(lj).weights[20002:22000, 1]) ≈ wopt[1] rtol=0.1
        turn(e) = abs((e[end] - e[20001]) / 29999 - (e[20000] - e[1]) / 19999)
        lj_ew = timescale(lj; algorithm=:ewfa)
        @test turn(timescale_phase(lj_ew).x) < 2e-13
        # :stein measures it against the pivot over its first tenth of the
        # record (2×10⁻¹⁴; 5×10⁻¹⁴ at most over 20 seeds, 1.1×10⁻¹³ from 16 readings).
        @test turn(timescale_phase(timescale(lj; algorithm=:stein, models=ms, pivot=2)).x) < 6e-14
        # Its start is taken against the scale, so a reference that changes
        # its rate before the join leaves the scale as it is. τ_min is given:
        # its estimate takes some of the reference's noise.
        ρ = 1e-11 .* max.(0, (1:50000) .- 10000)
        lj_ref = Dict{NamedTuple,TimescaleResult}((; algorithm=:ewfa) => lj_ew)
        for kw in ((; algorithm=:ewfa), (; algorithm=:at1, tau_min=1000.0),
                   (; algorithm=:greenhall, models=ms), (; algorithm=:jones_tryon, models=ms))
            ref = get!(() -> timescale(lj; kw...), lj_ref, kw)
            @test timescale(ClockComparisons(x .- ρ, 1.0); kw...).x[:, 2] ≈ ref.x[:, 2] rtol=1e-4
        end
        # First read while no other clock is: the scale has no reading at
        # those samples, and the clock joins when the others are back.
        al = copy(x)
        al[20001:20010, 2:4] .= NaN
        @test findall(isnan, timescale_phase(timescale(ClockComparisons(al, 1.0))).x) == 20001:20010
        # Before its first reading a clock is NaN in x, y and xhat, in every
        # scale. Rows before any reading are left out: the scale is that of
        # the rows after them.
        cut = cc.x[1:2000, :]
        cut[1:300, 1] .= NaN
        lead = ClockComparisons([fill(NaN, 5, 4); cut], 1.0)
        for kw in ((; algorithm=:ewfa), (; algorithm=:at2), (; algorithm=:greenhall, models=ms),
                   (; algorithm=:jones_tryon, models=ms), (; algorithm=:stein, models=ms, pivot=2))
            r, s = timescale(lead; kw...), timescale(ClockComparisons(cut, 1.0); kw...)
            @test all(isnan, [r.x[1:305, 1]; r.y[1:305, 1]; r.xhat[1:305, 1]]) && all(isfinite, r.x[306:end, :])
            @test isequal(r.x[6:end, :], s.x) && isequal(r.weights[6:end, :], s.weights)
        end
        @test_throws "no clock has a reading" timescale(ClockComparisons(fill(NaN, 10, 4), 1.0))
        # Hand-over: late clocks with >= 2 prior readings carry the scale when old clocks stop.
        ho2 = copy(cc.x[1:60, 1:2])
        ho2[31:60, 1] .= NaN
        ho2[1:13, 2] .= NaN
        ho2_min = copy(cc.x[1:60, 1:2])
        ho2_min[31:60, 1] .= NaN
        ho2_min[1:28, 2] .= NaN
        for alg in (:ewfa, :at1, :at2), xho in (ho2, ho2_min)
            rho = timescale(ClockComparisons(xho, 1.0); algorithm=alg)
            @test all(==(1.0), rho.weights[31:60, 2]) && all(isfinite, timescale_phase(rho).x)
        end
        # A hand-over is provisional: three good clocks that miss a few readings take the scale back from
        # a new clock 100 times noisier, and the scale returns to the course it had without the miss.
        for alg in (:ewfa, :at1, :at2), (n_new, n_miss) in ((2, 1), (5, 1), (12, 2), (17, 2), (15, 12))
            alg === :ewfa && n_new > 12 && continue          # its warm-up ends within the readings compared
            shift = Float64[]
            for sd in 1:10
                xp = cumsum(1e-12 .* randn(Xoshiro(8200 + sd), 300, 4) .* [1.0 1.0 1.0 100.0]; dims=1)
                xp[1:119-n_new, 4] .= NaN
                xm = copy(xp)
                xm[120:119+n_miss, 1:3] .= NaN
                zp, zm = (timescale_phase(timescale(ClockComparisons(q, 1.0); algorithm=alg)).x for q in (xp, xm))
                push!(shift, zm[121+n_miss] - zp[121+n_miss])
            end
            @test sqrt(mean(abs2, shift)) < 3e-12
        end
        # Also when a good clock steps while it is away: the rewind goes back into the outage with the
        # hand-over still provisional.
        let shift = Float64[]
            for sd in 1:10
                xp = cumsum(1e-12 .* randn(Xoshiro(8600 + sd), 200, 4) .* [1.0 1.0 1.0 100.0]; dims=1)
                xp[1:111, 4] .= NaN
                xm = copy(xp)
                xm[122:end, 1] .+= 12e-12 .* (1:79)
                xm[120:125, 1:3] .= NaN
                rm = timescale(ClockComparisons(xm, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
                rp = timescale(ClockComparisons(xp, 1.0); algorithm=:at2, tau_min=32.0, steps=:best)
                @test iszero(rm.weights[126, 1])
                push!(shift, timescale_phase(rm).x[160] - timescale_phase(rp).x[160])
            end
            @test sqrt(mean(abs2, shift)) < 1e-11
        end
        # Only a clock with a frequency (two readings) can carry the scale, and with too few readings for
        # pair variances the weights come from the clocks' own prediction errors, not from a common value.
        noisy_w = Float64[]
        for sd in 1:20
            xh = cumsum(1e-12 .* randn(Xoshiro(8400 + sd), 80, 5) .* [1.0 1.0 1.0 10.0 1.0]; dims=1)
            xh[41:end, 1:2] .= NaN
            xh[1:34, 3:4] .= NaN
            xh[1:39, 5] .= NaN
            rh = timescale(ClockComparisons(xh, 1.0); tau_min=1e9)
            @test rh.weights[41, 5] == 0 && sum(rh.weights[41, 3:4]) ≈ 1
            push!(noisy_w, rh.weights[41, 4])
        end
        @test median(noisy_w) < 0.1                         # 0.5 from a common value
        m5 = fill(ClockModel(; tau0=1.0, q1=1e-24), 5)
        for alg in (:ewfa, :at1, :at2)
            ratios = Float64[]
            for sd in 1:20
                c5, _ = simulate_ensemble(m5, 400; reference=0, rng=Xoshiro(3000 + sd))
                x5 = copy(c5.x)
                x5[61:400, 1:2] .= NaN
                x5[1:50, 3:5] .= NaN
                r5 = timescale(ClockComparisons(x5, 1.0); algorithm=alg)
                @test all(isapprox.(vec(sum(r5.weights[61:400, 3:5]; dims=2)), 1.0; atol=1e-12))
                @test all(>(0), r5.weights[end, 3:5])
                z5 = timescale_phase(r5).x
                push!(ratios, adev(PhaseData(z5[100:400], 1.0), [1]; ci=false).dev[1] / (1e-12 / sqrt(3)))
            end
            @test median(ratios) < 1.08
        end
    end

    @testset "the start tells quiet clocks from noisy ones" begin
        # A fifth clock 10⁴ times and a reference 10² times as noisy as the
        # best clock. After the 12-sample causal warm-up, the differences-only
        # N-cornered hat isolates the noisy clock (weight < 10⁻²) and the scale
        # matches the optimal 4-clock stability despite the noisy reference.
        ρ = cumsum(1e-11 .* randn(MersenneTwister(2), 50000))
        z = cumsum(1e-10 .* randn(MersenneTwister(3), 50000))
        r = timescale(ClockComparisons(hcat(cc.x, z) .- ρ, 1.0))
        @test r.weights[13, 5] < 1e-2 && r.weights[33, 5] < 1e-2
        @test wlate(r)[1:4] ≈ wopt rtol=0.05
        e = r.x[:, 1] .- cc.x[:, 1]                         # true time less the scale
        # Check ADEV from reading 1 up to N/10 (5000 s): 12-step equal-weight warm-up
        # adds ~sqrt(1 + 12/50000 * 400/0.702) ≈ 1.07 at m=1 and <2% at m=10..5000.
        e_dev_all = adev(PhaseData(e, 1.0), [1, 10, 100, 1000, 5000]; ci=false).dev
        at_dev_all = adev(timescale_phase(at), [1, 10, 100, 1000, 5000]; ci=false).dev
        @test e_dev_all[1] < 1.25 * at_dev_all[1]
        @test e_dev_all[2:end] ≈ at_dev_all[2:end] rtol=0.05
        @test adev(PhaseData(e[50:end], 1.0), [1, 10, 100, 1000, 5000]; ci=false).dev ≈ at_dev_all rtol=0.05
        # Multi-seed early weight accuracy (13:200) and ADEV from reading 1 up to N/10
        # for both explicit and online tau_min.
        let w_acc = zeros(4), isolated = 0, a_ratios = Float64[], a_auto = Float64[]
            for sd in 1:20
                rng = Xoshiro(6300 + sd)
                cs, _ = simulate_ensemble(ms, 1000; reference=0, rng=rng)
                rs = cumsum(1e-11 .* randn(rng, 1000))
                zs = cumsum(1e-10 .* randn(rng, 1000))
                rr = timescale(ClockComparisons(hcat(cs.x, zs) .- rs, 1.0); tau_min=1e9)
                isolated += rr.weights[13, 5] < 1e-2
                w_acc .+= vec(mean(rr.weights[13:200, 1:4]; dims=1))
                # 4-clock ADEV from reading 1 up to N/10 (100 s) relative to optimal weights
                r4 = timescale(ClockComparisons(cs.x .- rs, 1.0); tau_min=1e9)
                r4a = timescale(ClockComparisons(cs.x .- rs, 1.0))
                e4 = r4.x[:, 1] .- cs.x[:, 1]
                e4a = r4a.x[:, 1] .- cs.x[:, 1]
                o4 = cs.x * wopt
                d_opt = adev(PhaseData(o4, 1.0), [1, 10, 100]; ci=false).dev
                push!(a_ratios, maximum(adev(PhaseData(e4, 1.0), [1, 10, 100]; ci=false).dev ./ d_opt))
                push!(a_auto, maximum(adev(PhaseData(e4a, 1.0), [1, 10, 100]; ci=false).dev ./ d_opt))
            end
            @test isolated == 20
            w_mean = w_acc ./ 20
            @test all(<(0), diff(w_mean)) && w_mean[1] > 0.55
            @test median(a_ratios) < 1.08
            @test median(a_auto) < 1.12
        end
        # Reference invariance: AT1 and AT2 depend only on clock differences,
        # never on the external reference (ref = clock 1, noisy ref, or quadratic drift).
        m_at = [ClockModel(; tau0=1.0, q1=1e-24 * 4.0^i, q2=1e-29 * 4.0^i) for i in 0:3]
        cc_at, _ = simulate_ensemble(m_at, 4096; reference=0, rng=Xoshiro(77))
        c_ext = noise_gen(PhaseData, 4096, 1.0; h=Dict(2 => 1e-19, 0 => 1e-22), rng=Xoshiro(78)).x
        c_quad = 0.5 * 1e-10 .* collect(0.0:4095) .^ 2
        for alg in (:at1, :at2)
            r0 = timescale(cc_at; algorithm=alg)
            for c_cm in (-cc_at.x[:, 1], c_ext, c_quad)
                r1 = timescale(ClockComparisons(cc_at.x .+ c_cm, 1.0); algorithm=alg)
                @test maximum(abs, r1.x .- r0.x) < 1e-7 * maximum(abs, r0.x)
                @test maximum(abs, r1.y .- r0.y) < 1e-7 * maximum(abs, r0.y)
                # The weights differ by rounding alone, in proportion to one rounding step of the largest reading
                # over the best clock's step in τ₀. Measured: real rounding reaches 0.15 of that ratio, errors of
                # 5 eps() times the reading at each epoch, with random signs, 1.45. Not a strict bound.
                step = eps(max(maximum(abs, cc_at.x .+ c_cm), maximum(abs, cc_at.x)))
                @test maximum(abs, r1.weights .- r0.weights) < 2 * step / sqrt(m_at[1].q1)
            end
        end
        # Two clocks have only one difference pair: equal initial weights regardless of reference.
        cc_2 = ClockComparisons(cc_at.x[:, 1:2], 1.0)
        r2_0 = timescale(cc_2; algorithm=:at1)
        r2_e = timescale(ClockComparisons(cc_2.x .+ c_ext, 1.0); algorithm=:at1)
        @test r2_0.weights[2, :] == [0.5, 0.5]
        @test r2_e.x ≈ r2_0.x rtol=1e-10
        # Starting NCH variances satisfy 0 < v_i <= min_j S_ij (since S_ij = q_i + q_j),
        # keeping two good clocks balanced even alongside a 100x noisier clock.
        let tau0_s = 86400.0, s_3 = [1.0, 1.0, 100.0] .* 1e-12
            S_m, A_m, b_m = Matrix{Float64}(undef, 3, 3), Matrix{Float64}(undef, 3, 3), Vector{Float64}(undef, 3)
            wo_3 = (1 ./ s_3 .^ 2) ./ sum(1 ./ s_3 .^ 2)
            bounded = 0
            late_ratios = Float64[]
            for sd in 1:30
                rng = Xoshiro(6100 + sd)
                x3 = zeros(1000, 3)
                for j in 1:3
                    a = s_3[j] * sqrt(tau0_s)
                    p = 0.0
                    for n in 2:1000
                        p += a * randn(rng)
                        x3[n, j] = p
                    end
                end
                v3 = SigmaTau._time_variances!(S_m, A_m, b_m, x3[1:32, :] .- x3[1:32, 1], 1)
                bounded += all(i -> 0 < v3[i] <= minimum(view(S_m, i, :)) * (1 + 1e-12), 1:3)
                r3 = timescale(ClockComparisons(x3 .- x3[:, 1], tau0_s); tau_min=1e9)
                z3 = x3[:, 1] .- timescale_phase(r3).x
                o3 = x3 * wo_3
                push!(late_ratios, adev(PhaseData(z3[250:end], tau0_s), [1]; ci=false).dev[1] /
                                   adev(PhaseData(o3[250:end], tau0_s), [1]; ci=false).dev[1])
            end
            @test bounded == 30
            @test median(late_ratios) < 1.12
        end
        # 12-reading warm-up cuts start-up deviation loss on 2 masers + 6 Cs (N = 60 d).
        let tau0_m = 86400.0, N_m = 60, s1_m = [1e-13, 1.5e-13, fill(5e-12, 6)...], s2_m = [1e-19, 2e-19, fill(3e-19, 6)...]
            v0_m = s1_m .^ 2 .* tau0_m .+ s2_m .^ 2 .* tau0_m^3 ./ 3
            wo_m = (1 ./ v0_m) ./ sum(1 ./ v0_m)
            a1_m, a6_m = Float64[], Float64[]
            for sd in 1:30
                rng = Xoshiro(6200 + sd)
                y0_m = 1e-13 .* randn(rng, 8)
                xm = zeros(N_m, 8)
                for j in 1:8
                    f, p = y0_m[j], 0.0
                    c1, c2 = s1_m[j] * sqrt(tau0_m), s2_m[j] * sqrt(tau0_m)
                    for n in 2:N_m
                        f += c2 * randn(rng)
                        p += f * tau0_m + c1 * randn(rng)
                        xm[n, j] = p
                    end
                end
                om = (xm .- (0:N_m-1) .* tau0_m .* permutedims(y0_m)) * wo_m
                rm = timescale(ClockComparisons(xm .- xm[:, 1], tau0_m))
                zm = xm[:, 1] .- timescale_phase(rm).x
                push!(a1_m, adev(PhaseData(zm, tau0_m), [1]; ci=false).dev[1] /
                            adev(PhaseData(om, tau0_m), [1]; ci=false).dev[1])
                push!(a6_m, adev(PhaseData(zm, tau0_m), [6]; ci=false).dev[1] /
                            adev(PhaseData(om, tau0_m), [6]; ci=false).dev[1])
            end
            @test median(a1_m) < 9.5
            @test median(a6_m) < 7.0
        end
    end

    @testset "offsets, gaps near the start and short records (AT1)" begin
        # Frequency offsets 1000 times the clocks' noise: weights unchanged,
        # also with the outlier test on, which never rejects every clock.
        off = ClockComparisons(cc.x .+ (0:size(cc.x, 1)-1) .* [1e-9 -2e-9 3e-9 0.5e-9], 1.0)
        @test wlate(timescale(off)) ≈ wlate(at) rtol=0.1
        @test wlate(timescale(off; outlier=4)) ≈ wlate(at) rtol=0.1
        # τ₀ = 1000 s keeps its weights.
        slow = timescale(ClockComparisons(cc.x[1:5000, :], 1000.0))
        @test vec(mean(slow.weights[2500:end, :]; dims=1)) ≈ wopt rtol=0.15
        x = copy(cc.x)
        x[1:5, 2] .= NaN
        x[7, 3] = NaN
        @test wlate(timescale(ClockComparisons(x, 1.0))) ≈ wlate(at) rtol=0.1
        for n in (3, 10, 15)
            r = timescale(ClockComparisons(cc.x[1:n, :], 1.0))
            @test all(isfinite, r.x) && all(sum(r.weights; dims=2) .≈ 1)
        end
    end

    @testset "offsets, late starters and short records (EWFA)" begin
        # Frequency offsets of 1 ns/s per clock change nothing, a clock that
        # starts late joins at its first reading, and a short record runs.
        off = cc.x .+ (0:size(cc.x, 1)-1) .* [1e-9 -2e-9 3e-9 0.5e-9]
        @test all(timescale(ClockComparisons(off, 1.0); algorithm=:ewfa).weights[end, :] .≈ 0.25)
        x = copy(cc.x)
        x[1:5, 2] .= NaN
        joined = timescale(ClockComparisons(x, 1.0); algorithm=:ewfa)
        @test all(isfinite, timescale_phase(joined).x) && all(iszero, joined.weights[1:5, 2])
        @test joined.weights[end, 2] ≈ 0.25
        @test abs(adev1(joined) - adev1(ew)) < 0.05 * adev1(ew)
        @test size(timescale(ClockComparisons(cc.x[1:3, :], 1.0); algorithm=:ewfa).x, 1) == 3
    end

    rk = timescale(cc; algorithm=:greenhall, models=ms)
    @testset "Greenhall Kalman" begin
        @test vec(mean(rk.weights[late, :]; dims=1)) ≈ wopt rtol=0.01   # Greenhall 2003: ∝ 1/q1
        @test adev1(rk) ≈ sqrt(sum(wopt .^ 2 .* q)) rtol=0.05
        # Dissimilar clocks with white PM: quieter than every clock out to 100 s.
        mix = [ClockModel(; tau0=1.0, R=1e-24, q1=isodd(k) ? 1e-22 : 1e-24, q2=isodd(k) ? 1e-32 : 1e-28) for k in 1:4]
        cm, _ = simulate_ensemble(mix, 50000; reference=0, rng=Xoshiro(3))
        τs = [1, 10, 100]
        best = minimum(reduce(hcat, (adev(cm[i], τs; ci=false).dev for i in 1:4)); dims=2)
        rmix = timescale(cm; algorithm=:greenhall, models=mix)
        @test all(adev(timescale_phase(rmix), τs; ci=false).dev .< vec(best))
        x = copy(cc.x)
        x[30000:30100, 1] .= NaN
        g = timescale_phase(timescale(ClockComparisons(x, 1.0); algorithm=:greenhall, models=ms))
        @test maximum(abs, g.x[29000:31000] .- timescale_phase(rk).x[29000:31000]) < 5e-11
        @test_throws ArgumentError timescale(cc; algorithm=:greenhall)
        # Two noiseless clocks and one with reading noise: the weights stay ∝ 1/q1,
        # not the gain's row mean (1/3 each for the noisy one).
        mx = [ClockModel(; tau0=1.0, R=r, q1=q, q2=1e-30) for (r, q) in zip([0.0, 0.0, 1e-25], [1e-24, 4e-24, 2.5e-25])]
        cx, _ = simulate_ensemble(mx, 4000; reference=0, rng=Xoshiro(5))
        @test vec(mean(timescale(cx; algorithm=:greenhall, models=mx).weights[2000:end, :]; dims=1)) ≈
              [0.190, 0.048, 0.762] atol=0.01
        # Noiseless readings: every pivot gives the same scale; with white PM
        # they differ by the pivots' own reading noise.
        @test timescale_phase(timescale(cc; algorithm=:greenhall, models=ms, pivot=3)).x ≈
              timescale_phase(rk).x atol=1e-12
        @test_throws ArgumentError timescale(cc; algorithm=:greenhall, models=ms, pivot=5)
        # Jones–Tryon: the same filter unreduced; the scale is a clock's reading
        # less its phase estimate, equal at every clock for noiseless readings.
        jt = timescale(cc; algorithm=:jones_tryon, models=ms)
        @test jt.algorithm === :jones_tryon && all(isnan, jt.weights)
        @test maximum(abs, jt.y .- rk.y) < 1e-3 * std(rk.y[late, 1])   # frequency estimates agree (Theorem 1)
        @test timescale_phase(timescale(cc; algorithm=:jones_tryon, models=ms, pivot=3)).x ≈
              timescale_phase(jt).x atol=1e-12
        @test adev1(rk) < adev1(jt) < 1.6 * adev1(rk)             # the reduction quiets the scale at short τ
        # Without the reduction the phase variances grow without bound (Greenhall
        # 2003 §4): on noiseless readings of random-run FM the clock differences
        # are lost in them near sample 3000, and the reduced filter runs on.
        mr = fill(ClockModel(; tau0=1.0, q3=1e-32), 4)
        cr, _ = simulate_ensemble(mr, 16384; reference=0, rng=Xoshiro(1))
        @test_throws "grows without bound" timescale(cr; algorithm=:jones_tryon, models=mr)
        @test timescale(cr; algorithm=:greenhall, models=mr).weights[end, :] ≈ fill(0.25, 4) atol=1e-3
        # Models with a drift state: the drift starts at zero (JT83 Fig. 1), as the
        # filter sees only the differences of the drifts. The scale stays that of
        # the models without one (within 8×10⁻¹⁰ s over 20 seeds); a drift fitted
        # to the first readings carried it off by 85 µs.
        md = [ClockModel(; tau0=1.0, q1=qi, drift=true) for qi in q]
        @test maximum(abs, timescale_phase(timescale(cc; algorithm=:greenhall, models=md)).x .-
                           timescale_phase(rk).x) < 5e-9
        # Greenhall 2006 §7: clocks 1 and 2 read without noise, clock 3 with noise of
        # variance 10. The implicit mean is Σ aᵢ(xᵢ − x̂ᵢ) (3.13). The corrected clocks
        # stay about it with the variances printed in §9.1, and its ADEV is the theory
        # of §9.2 (the paper's Fig. 3), evaluated here at τ = 1 and 8.
        g7 = [ClockModel(; tau0=1.0, R, q1, q2)
              for (R, q1, q2) in ((0.0, 4.0, 0.37), (0.0, 25.0, 0.031), (10.0, 4.0, 0.37))]
        c7, t7 = simulate_ensemble(g7, 20000; reference=0, rng=MersenneTwister(9))
        r7 = timescale(c7; algorithm=:greenhall, models=g7)
        iem = implicit_mean(r7, t7)
        @test vec(mean(abs2, t7[:, 1, :] .- r7.xhat .- iem.x; dims=1)) ≈ [1.101, 1.101, 2.31] rtol=0.08
        @test adev(iem, [1, 8]; ci=false).dev ≈ [1.405, 0.844] rtol=0.05
        @test r7.xhat[:, 1] ≈ r7.x[:, 1]                       # the pivot is read at its own estimate
        # Without reading noise the corrected clocks agree: the readout is the mean, reversed.
        g0 = [ClockModel(; tau0=1.0, q1=m.q1, q2=m.q2) for m in g7]
        c0, t0 = simulate_ensemble(g0, 5000; reference=0, rng=MersenneTwister(9))
        r0 = timescale(c0; algorithm=:greenhall, models=g0)
        @test implicit_mean(r0, t0).x ≈ -timescale_phase(r0).x
        @test r0.xhat ≈ r0.x
        # A clock without a reading has no weight (§10): the readout stays the mean
        # through the gap, and the scale does not step when the clock returns.
        xg = copy(c0.x)
        xg[1001:3000, 3] .= NaN
        rg = timescale(ClockComparisons(xg, 1.0); algorithm=:greenhall, models=g0)
        eg = timescale_phase(rg).x
        @test all(iszero, rg.weights[1001:3000, 3])
        @test implicit_mean(rg, t0).x ≈ -eg
        @test abs(eg[3001] - eg[3000]) < 12 * sqrt(mean(abs2, diff(eg[1:1000])))
        # A late-joining clock has NaN xhat and weight 0 before it joins.
        xl = copy(c0.x)
        xl[1:500, 3] .= NaN
        rl = timescale(ClockComparisons(xl, 1.0); algorithm=:greenhall, models=g0)
        @test all(isfinite, implicit_mean(rl, t0).x)
        @test_throws ArgumentError implicit_mean(at, t0)
        a1 = timescale_phase(rmix).x
        a2 = timescale_phase(timescale(cm; algorithm=:greenhall, models=mix, pivot=2)).x
        @test 1e-13 < std(a1 .- a2) < 3e-12                    # about the readings' noise, √R = 1e-12 s
        # Absent clocks are excluded from the reduced-filter mean weights lam.
        m6 = [ClockModel(; tau0=1.0, q1=q1, q2=q2) for (q1, q2) in
              ((1e-24, 1e-30), (4e-24, 2e-30), (9e-24, 5e-31),
               (2e-24, 3e-30), (5e-24, 1e-31), (1.6e-23, 4e-30))]
        c6, _ = simulate_ensemble(m6, 5000; reference=0, rng=Xoshiro(5))
        x6 = copy(c6.x)
        x6[2000:3000, 4:6] .= NaN
        r6 = timescale(ClockComparisons(x6, 1.0); algorithm=:greenhall, models=m6)
        r3 = timescale(ClockComparisons(c6.x[:, 1:3], 1.0); algorithm=:greenhall, models=m6[1:3])
        @test all(>=(0), r6.weights[2000:3000, :])
        @test mean(r6.weights[2000:3000, 1] ./ r6.weights[2000:3000, 2]) ≈
              mean(r3.weights[2000:3000, 1] ./ r3.weights[2000:3000, 2]) rtol=0.01
        # Reference invariance: adding any common-mode signal c(t) (constant/ramp,
        # switching reference to clock 1, or a noisy external reference) leaves
        # :greenhall and :jones_tryon outputs, weights, and IEM unchanged.
        mref = [ClockModel(; tau0=1.0, R=1e-20, q1=1e-24 * 4.0^i) for i in 0:2]
        cref0, tref = simulate_ensemble(mref, 400; reference=0, rng=Xoshiro(33))
        t_ref = collect(0.0:399)
        c_lin = 1e-4 .+ 1e-8 .* t_ref
        c_noisy = noise_gen(PhaseData, 400, 1.0; h=Dict(2 => 1e-19, 0 => 1e-22), rng=Xoshiro(34)).x
        for alg in (:greenhall, :jones_tryon)
            r_base = timescale(cref0; algorithm=alg, models=mref)
            for c_cm in (c_lin, -cref0.x[:, 1], c_noisy)
                r_cm = timescale(ClockComparisons(cref0.x .+ c_cm, 1.0); algorithm=alg, models=mref)
                @test r_cm.x ≈ r_base.x rtol=1e-8
                @test r_cm.y ≈ r_base.y rtol=1e-8
                @test r_cm.xhat ≈ r_base.xhat rtol=1e-8
                if alg === :greenhall
                    @test r_cm.weights ≈ r_base.weights atol=1e-9
                    @test implicit_mean(r_cm, tref).x ≈ implicit_mean(r_base, tref).x rtol=1e-8
                end
            end
        end
        # Clock-order invariance during a pivot gap with reading noise, and unstarted column 1.
        mpiv = [ClockModel(; tau0=1.0, R=1e-20 * i, q1=1e-24 * i, q2=1e-30 * i) for i in 1:4]
        mpiv_id = fill(ClockModel(; tau0=1.0, R=1e-20, q1=1e-24, q2=1e-30), 4)
        cpiv, _ = simulate_ensemble(mpiv, 400; reference=0, rng=Xoshiro(11))
        xpiv = copy(cpiv.x)
        xpiv[150:200, 1] .= NaN
        perm = [3, 1, 4, 2]
        invp = invperm(perm)
        for models_case in (mpiv, mpiv_id), alg in (:greenhall, :jones_tryon, :stein)
            r0 = timescale(ClockComparisons(xpiv, 1.0); algorithm=alg, models=models_case, pivot=1)
            r1 = timescale(ClockComparisons(xpiv[:, perm], 1.0);
                           algorithm=alg, models=models_case[perm], pivot=invp[1])
            tol = alg === :jones_tryon ? 1e-8 : 1e-10
            @test r1.x[:, invp] ≈ r0.x rtol=tol
            @test timescale_phase(r1).x ≈ timescale_phase(r0).x rtol=tol
            tp0 = timescale_phase(r0).x
            @test all(isapprox(r0.x[n, i] - xpiv[n, i], tp0[n]; atol=1e-20)
                      for n in 150:200, i in 2:4)
        end
        # Unstarted column 1 read during a pivot gap in :stein has NaN in r.x[:, 1],
        # yet timescale_phase skips it and reads from an active started clock.
        xun = copy(cpiv.x)
        xun[1:49, 1] .= NaN
        xun[50, 2] = NaN
        xun[51:end, 1] .= NaN
        runst = timescale(ClockComparisons(xun, 1.0); algorithm=:stein, models=mpiv, pivot=2)
        tpu = timescale_phase(runst).x
        @test isnan(runst.x[50, 1]) && isfinite(tpu[50]) && tpu[50] == runst.x[50, 3] - xun[50, 3]
    end

    @testset "Stein Kalman (KAS-2)" begin
        # Stein 2003 eqs 4.1–7.3: weights ∝ 1/variance of the matching noise (Levine 2012 §XVI).
        st = timescale(cc; algorithm=:stein, models=ms)
        @test st.algorithm === :stein
        # Noiseless readings: the estimate is the readout, past the start.
        @test st.xhat[2:end, :] ≈ st.x[2:end, :]
        @test vec(mean(st.weights[late, :]; dims=1)) ≈ wopt rtol=1e-12
        @test st.weights[1, :] ≈ wopt                         # from the first sample on
        @test adev1(st) ≈ sqrt(sum(wopt .^ 2 .* q)) rtol=0.05
        # The same optimum as Greenhall's reduced Kalman scale, to a few percent at every τ.
        τs = [1, 10, 100]
        @test adev(timescale_phase(st), τs; ci=false).dev ≈ adev(timescale_phase(rk), τs; ci=false).dev rtol=0.05
        # Clocks differing in white FM and random-walk FM: quieter than each clock, as in the paper's figs 2–4.
        mix = [ClockModel(; tau0=1.0, q1=isodd(i) ? 1e-22 : 1e-24, q2=isodd(i) ? 1e-32 : 1e-28) for i in 1:4]
        cm, _ = simulate_ensemble(mix, 20000; reference=0, rng=Xoshiro(3))
        best = minimum(reduce(hcat, (adev(cm[i], τs; ci=false).dev for i in 1:4)); dims=2)
        sm = timescale(cm; algorithm=:stein, models=mix)
        @test all(adev(timescale_phase(sm), τs; ci=false).dev .< vec(best))
        @test vec(sm.weights[end, :]) ≈ [1, 100, 1, 100] ./ 202 rtol=1e-12
        # The pivot is a choice of reference. The scale starts as the weighted
        # mean of its clocks, and on clocks of one shape another pivot gives
        # the same scale (within 2×10⁻¹⁵ s over 20 seeds; 15 ns apart before).
        s3 = timescale(cc; algorithm=:stein, models=ms, pivot=3)
        @test s3.weights[late, :] ≈ st.weights[late, :]
        @test maximum(abs, timescale_phase(s3).x .- timescale_phase(st).x) < 2e-14
        # wmax cuts the weights as in KAS-2; a gap in one clock is carried through.
        sc = timescale(cc; algorithm=:stein, models=ms, wmax=0.3)
        @test maximum(sc.weights[late, :]) ≈ 0.3 && all(sum(sc.weights; dims=2) .≈ 1)
        xg = copy(cc.x)
        xg[30000:30100, 2] .= NaN
        sg = timescale_phase(timescale(ClockComparisons(xg, 1.0); algorithm=:stein, models=ms))
        @test maximum(abs, sg.x[29000:31000] .- timescale_phase(st).x[29000:31000]) < 5e-11
        @test_throws ArgumentError timescale(cc; algorithm=:stein)
        @test_throws ArgumentError timescale(cc; algorithm=:stein, models=ms, pivot=9)
        @test_throws ArgumentError timescale(cc; algorithm=:stein, models=ms, wmax=0.2)
        @test_throws "no noise" timescale(cc; algorithm=:stein,
                                          models=[ClockModel(; tau0=1.0), ClockModel(; tau0=1.0), ms[3]])
        @test sum(SigmaTau._inverse_weights([0.0, 1e-38, 1e-38], [1, 2, 3], 0.5)) ≈ 1.0
        @test sum(SigmaTau._inverse_weights([1.0, 1.0, 1.0, 1.0], [1, 2], 0.3)) ≈ 1.0
        # Late-joining clock initializes directly at its join epoch without backward-then-forward
        # covariance inflation: its decoupled relative state matches a time-shifted record identically.
        for q3 in (0.0, 1e-36)
            ml = [ClockModel(; tau0=1.0, R=1e-20, q1=1e-24 * i, q2=1e-30 * i, q3=q3 * i) for i in 1:3]
            cl_full, _ = simulate_ensemble(ml, 3000; reference=0, rng=Xoshiro(17))
            xl_cut = copy(cl_full.x[1:2000, :])
            xl_cut[1:1000, 3] .= NaN
            r_late = timescale(ClockComparisons(xl_cut, 1.0); algorithm=:stein, models=ml, pivot=1)
            r_sub = timescale(ClockComparisons(cl_full.x[1001:3000, :], 1.0); algorithm=:stein, models=ml, pivot=1)
            @test all(isnan, r_late.x[1:1000, 3]) && all(isfinite, r_late.x[1001:2000, 3])
            @test (r_late.xhat[1001:2000, 3] .- r_late.xhat[1001:2000, 1]) ≈
                  (r_sub.xhat[1:1000, 3] .- r_sub.xhat[1:1000, 1]) atol=1e-20
            @test (r_late.y[1001:2000, 3] .- r_late.y[1001:2000, 1]) ≈
                  (r_sub.y[1:1000, 3] .- r_sub.y[1:1000, 1]) atol=1e-22
        end
    end

    @testset "flicker states in the Kalman scales" begin
        # Flicker FM: the clocks' frequencies follow the truth through the
        # Markov states, the reduction leaves the unreduced filter's
        # frequencies as they are, and Stein's three-state clocks refuse.
        mf = [ClockModel(; tau0=1.0, q1=1e-26, flicker_fm=1e-26, tau_max=1e3),
              ClockModel(; tau0=1.0, q1=1e-26, flicker_fm=4e-26, tau_max=1e3), ClockModel(; tau0=1.0, q1=1e-24)]
        cf, tf = simulate_ensemble(mf, 8192; reference=0, rng=MersenneTwister(11))
        gf = timescale(cf; algorithm=:greenhall, models=mf)
        rest = 2000:8192
        @test cor(gf.y[rest, 1] .- gf.y[rest, 2], tf[rest, 2, 1] .- tf[rest, 2, 2]) > 0.75
        @test maximum(abs, timescale(cf; algorithm=:jones_tryon, models=mf).y .- gf.y) < 1e-6 * std(gf.y[rest, 1])
        @test_throws ArgumentError timescale(cf; algorithm=:stein, models=mf)
        # A flicker level without states is white noise to every filter,
        # Stein's included: 2h₋₁τ₀ of white FM, so the weights go as 1/(q1 + 2h₋₁τ₀).
        h = [1.0, 2.0, 0.5, 0.0] .* 1e-25
        low = [ClockModel(; tau0=1.0, q1=q[i], flicker_fm=h[i], tau_max=1.0) for i in 1:4]
        @test timescale(cc; algorithm=:stein, models=low).weights[end, :] ≈ (1 ./ (q .+ 2h)) ./ sum(1 ./ (q .+ 2h))
        # Flicker PM on two of three equal clocks: the weights stay equal,
        # and past the shortest τ the scale is quieter than with that
        # flicker folded into R.
        hp = [0.0, 2.2e-22, 2.2e-21]
        mp = [ClockModel(; tau0=1.0, q1=1e-24, q2=1e-30, flicker_pm=h) for h in hp]
        fold = [clock_model(Dict(1 => h, 0 => 2e-24, -2 => 1e-30 / 2π^2); tau0=1.0, flicker=false) for h in hp]
        cp, _ = simulate_ensemble(mp, 16384; reference=0, rng=MersenneTwister(31))
        gp = timescale(cp; algorithm=:greenhall, models=mp)
        scale(r) = adev(timescale_phase(r), [16, 32, 64]; ci=false).dev
        @test gp.weights[end, :] ≈ fill(1 / 3, 3) rtol=0.01
        @test all(scale(gp) .< 0.95 .* scale(timescale(cp; algorithm=:greenhall, models=fold)))
        @test maximum(abs, timescale(cp; algorithm=:jones_tryon, models=mp).y .- gp.y) < 1e-6 * std(gp.y[rest, 1])
        # Two noiseless clocks and one whose readings carry flicker PM states: those
        # readings are not noiseless, so only the first two share a weight (∝ 1/q1).
        mq = [ClockModel(; tau0=1.0, q1=q, q2=1e-30, flicker_pm=i == 3 ? 2.2e-20 : 0.0)
              for (i, q) in enumerate([1e-24, 4e-24, 2.5e-25])]
        cq, _ = simulate_ensemble(mq, 8192; reference=0, rng=Xoshiro(5))
        wq = vec(mean(timescale(cq; algorithm=:greenhall, models=mq).weights[4000:end, :]; dims=1))
        @test wq ≈ [0.407, 0.106, 0.488] atol=0.02
        @test wq[1] / wq[2] ≈ 4 rtol=0.05
    end

    @testset "causality and memory" begin
        # Adding readings at the end (including a late-joining clock right before the cut
        # and a large frequency step after it) changes nothing before them, across every algorithm.
        mc = [ClockModel(; tau0=2.0, R=1e-22 * i, q1=1e-24 * 4.0^(i - 1), q2=2e-29 * i) for i in 1:4]
        cc_c, _ = simulate_ensemble(mc, 600; reference=0, rng=Xoshiro(10))
        xf = copy(cc_c.x)
        xf[1:344, 4] .= NaN
        xf[351:end, 2] .+= 1e-8 .* (1:250) .* 2.0
        cf = ClockComparisons(xf, 2.0)
        for kw in ((; algorithm=:ewfa), (; algorithm=:at1), (; algorithm=:at1, bias=:paper),
                   (; algorithm=:at2), (; algorithm=:at2, steps=:real),
                   (; algorithm=:greenhall, models=mc), (; algorithm=:jones_tryon, models=mc),
                   (; algorithm=:stein, models=mc, pivot=1))
            r_full = timescale(cf; kw...)
            for N1 in (10, 50, 350)
                r_pre = timescale(ClockComparisons(xf[1:N1, :], 2.0); kw...)
                @test isequal(r_full.x[1:N1, :], r_pre.x)
                @test isequal(r_full.y[1:N1, :], r_pre.y)
                @test isequal(r_full.weights[1:N1, :], r_pre.weights)
                @test isequal(r_full.xhat[1:N1, :], r_pre.xhat)
                @test isequal(r_full.error[1:N1, :], r_pre.error)
            end
        end
        # Memory is never silently shortened to N*tau0/4, and distinct memories diverge once reached.
        # At N=100, (n_eps-1)^0.75 reaches 30.9 > N/4 = 25, so both prefix equality against N=5000
        # and divergence between memory=28 and memory=20d directly catch min(memory, N*tau0/4).
        c100 = ClockComparisons(cc.x[1:100, :], 1.0)
        c2k = ClockComparisons(cc.x[1:2000, :], 1.0)
        c5k = ClockComparisons(cc.x[1:5000, :], 1.0)
        c10k = ClockComparisons(cc.x[1:10000, :], 1.0)
        @test isequal(timescale(c5k; memory=20 * 86400.0).weights[1:100, :],
                      timescale(c100; memory=20 * 86400.0).weights)
        @test maximum(abs, timescale(c100; memory=28.0).weights .-
                           timescale(c100; memory=20 * 86400.0).weights) > 1e-4
        @test isequal(timescale(c5k; memory=20 * 86400.0).weights[1:2000, :],
                      timescale(c2k; memory=20 * 86400.0).weights)
        @test maximum(abs, timescale(c10k; memory=50.0).weights .- timescale(c10k; memory=500.0).weights) > 0.01
        @test maximum(abs, timescale(c10k; memory=500.0).weights .- timescale(c10k; memory=20 * 86400.0).weights) > 0.005
        # Online causal tau_min tracks the true RWFM crossover from reading 1 up to N/10 over 20 seeds.
        let ms_rw = [ClockModel(; tau0=1.0, q1=1e-24 * k, q2=3 * 1e-24 * k / 16.0^2) for k in (1, 4, 9, 16)],
            ms_r = [1, 16, 64, 400]
            cc_rw, _ = simulate_ensemble(ms_rw, 4096; reference=0, rng=Xoshiro(12))
            @test adev(timescale_phase(timescale(cc_rw; algorithm=:at1)), [1, 16]; ci=false).dev ≈
                  adev(timescale_phase(timescale(cc_rw; algorithm=:at1, tau_min=16.0)), [1, 16]; ci=false).dev rtol=0.06
            for (alg, lim) in ((:at1, [1.06, 1.06, 1.20, 1.20]), (:at2, [1.06, 1.06, 1.10, 1.10]))
                on_a = [Float64[] for _ in ms_r]
                or_a = [Float64[] for _ in ms_r]
                for sd in 1:20
                    c_rw, _ = simulate_ensemble(ms_rw, 4096; reference=0, rng=Xoshiro(7600 + sd))
                    d_on = adev(timescale_phase(timescale(c_rw; algorithm=alg)), ms_r; ci=false).dev
                    d_or = adev(timescale_phase(timescale(c_rw; algorithm=alg, tau_min=16.0)), ms_r; ci=false).dev
                    for i in eachindex(ms_r)
                        push!(on_a[i], d_on[i])
                        push!(or_a[i], d_or[i])
                    end
                end
                ratios = [sqrt(mean(abs2, on_a[i]) / mean(abs2, or_a[i])) for i in eachindex(ms_r)]
                @test all(ratios .< lim)
            end
        end
        # Significance-gated pairwise Gamma fit avoids false upturns on unequal pure WFM
        # (both AT1 and AT2, checking ADEV from reading 1 up to N/10 over 20 seeds).
        let N_u = 2048, m_u = [1, 16, 128, 200], s_u = [1.0, 10.0, 10.0, 10.0]
            for alg in (:at1, :at2)
                ratios = Float64[]
                for sd in 1:20
                    rng = Xoshiro(7400 + sd)
                    xu = cumsum(randn(rng, N_u, 4) .* s_u'; dims=1)
                    ref = cumsum(5.0 .* randn(rng, N_u))
                    ccu = ClockComparisons(xu .- ref, 1.0)
                    ra = timescale(ccu; algorithm=alg)
                    ro = timescale(ccu; algorithm=alg, tau_min=1e9)
                    za = PhaseData(ref .- timescale_phase(ra).x, 1.0)
                    zo = PhaseData(ref .- timescale_phase(ro).x, 1.0)
                    push!(ratios, maximum(adev(za, m_u; ci=false).dev ./ adev(zo, m_u; ci=false).dev))
                end
                @test median(ratios) < 1.10
                @test quantile(ratios, 0.90) < 1.15
            end
        end
        # Sliding-window online tau_min forgets old RWFM after a halfway noise change.
        let N_c = 6000, n_sw = 3000, tau0_c = 3600.0, s_c = [1.0, 2.0, 3.0, 4.0]
            s2f(s, M) = isfinite(M) ? sqrt(3.0) * s / M : 0.0
            a_on = Float64[]; a_or = Float64[]
            for sd in 1:15
                rng = Xoshiro(7500 + sd)
                xc = zeros(N_c, 4)
                mpre = [16.0, Inf, 64.0, 64.0]
                mpst = [Inf, 16.0, 64.0, 64.0]
                for j in 1:4
                    f = 0.0; p = 0.0
                    s2a, s2b = s2f(s_c[j], mpre[j]), s2f(s_c[j], mpst[j])
                    for n in 2:N_c
                        f += (n <= n_sw ? s2a : s2b) * randn(rng)
                        p += f + s_c[j] * randn(rng)
                        xc[n, j] = p
                    end
                end
                ref = cumsum(5.0 .* randn(rng, N_c))
                ccc = ClockComparisons(xc .- ref, tau0_c)
                ron = timescale(ccc; algorithm=:at1)
                ror = timescale(ccc; algorithm=:at1, tau_min=[1e9, 16.0, 64.0, 64.0] .* tau0_c)
                zon = PhaseData((ref .- timescale_phase(ron).x)[4001:end], tau0_c)
                zor = PhaseData((ref .- timescale_phase(ror).x)[4001:end], tau0_c)
                push!(a_on, adev(zon, [256]; ci=false).dev[1])
                push!(a_or, adev(zor, [256]; ci=false).dev[1])
            end
            @test sqrt(mean(abs2, a_on) / mean(abs2, a_or)) < 3.5
        end
    end

    @testset "starting values from init_sigma" begin
        @test_throws "init_sigma is for :at1 and :at2" timescale(cc; algorithm=:ewfa, init_sigma=ones(4))
        @test_throws "init_sigma values for" timescale(cc; init_sigma=[1e-12, 2e-12])
        @test_throws "positive or NaN" timescale(cc; init_sigma=[1e-12, -1e-12, 1e-12, 1e-12])

        r_def = timescale(cc; algorithm=:at1)
        r_exp = timescale(cc; algorithm=:at1, init_sigma=nothing)
        @test isequal(r_def.x, r_exp.x) && isequal(r_def.weights, r_exp.weights)

        tau0_m = 86400.0
        q1_m = vcat([1.0, 1.0], fill(10_000.0, 6)) .* 1e-26 # 100:1 in sigma
        s_m = sqrt.(q1_m ./ tau0_m)
        rng_m = Xoshiro(9_400_002)
        xm = hcat([cumsum(sqrt(q1_m[i] * tau0_m) .* randn(rng_m, 60)) for i in 1:8]...)
        ccm = ClockComparisons(xm, tau0_m)
        rm_def = timescale(ccm; algorithm=:at1)
        rm_ini = timescale(ccm; algorithm=:at1, init_sigma=s_m)
        @test rm_ini.weights[2, 1] > 0.45
        @test rm_def.weights[2, 1] ≈ 1 / 8
        # Missing one clock's init_sigma (NaN) starts at the median known variance until NCH seeds it
        s_miss = copy(s_m); s_miss[8] = NaN
        rm_miss = timescale(ccm; algorithm=:at1, init_sigma=s_miss)
        @test rm_miss.weights[2, 8] < 0.001
        @test rm_miss.weights[2, 1] > 0.45
        @test isfinite(rm_miss.weights[end, 8]) && rm_miss.weights[end, 8] > 0.0
        # Dropouts, late clock, AT2 steps=:best/:real, prefix causality, power-of-two scaling
        xd = copy(xm); xd[15, 2] = NaN; xd[30, 5] = NaN; xd[1:10, 7] .= NaN
        ccd = ClockComparisons(xd, tau0_m)
        rd_full = timescale(ccd; algorithm=:at2, init_sigma=s_m, steps=:real)
        rd_pre = timescale(ClockComparisons(xd[1:25, :], tau0_m); algorithm=:at2, init_sigma=s_m, steps=:real)
        @test isequal(rd_pre.x, rd_full.x[1:25, :]) && isequal(rd_pre.weights, rd_full.weights[1:25, :])
        @test all(isfinite, rd_full.weights[2:end, 1])
        rd_best = timescale(ccd; algorithm=:at2, init_sigma=s_m, steps=:best)
        @test all(isfinite, rd_best.weights[2:end, 1])
        sc = ldexp(1.0, 10)
        ra = timescale(ccm; algorithm=:at1, init_sigma=s_m)
        rb = timescale(ClockComparisons(xm .* sc, tau0_m); algorithm=:at1, init_sigma=s_m .* sc)
        @test isequal(rb.x, ra.x .* sc) && isequal(rb.weights, ra.weights)
    end

    @testset "frequency initialized on first return after a gap (A1)" begin
        tau0_a = 86400.0
        q1_a = vcat([1.0, 1.0], fill(10_000.0, 6)) .* 1e-26
        s_a = sqrt.(q1_a ./ tau0_a)
        opt_w = (1.0 ./ q1_a) ./ sum(1.0 ./ q1_a)
        rng_a = Xoshiro(9_500_001)
        xa = hcat([cumsum(sqrt(q1_a[i] * tau0_a) .* randn(rng_a, 60)) for i in 1:8]...)
        xa .+= (0:59) .* tau0_a .* [1e-12, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]'
        opt_d = adev(PhaseData(xa * opt_w, tau0_a), [1]; ci=false).dev[1]

        # Absent at reading 2 (and absent for readings 2..5)
        for gap_rows in (2:2, 2:5)
            xg = copy(xa)
            xg[gap_rows, 1] .= NaN
            ccg = ClockComparisons(xg, tau0_a)
            ret = last(gap_rows) + 1
            for alg in (:ewfa, :at1, :at2)
                rd = timescale(ccg; algorithm=alg)
                @test rd.y[ret, 1] ≈ 1e-12 atol=2e-14
                if alg !== :ewfa
                    ri = timescale(ccg; algorithm=alg, init_sigma=s_a)
                    @test ri.y[ret, 1] ≈ 1e-12 atol=2e-14
                    @test adev(timescale_phase(ri), [1]; ci=false).dev[1] / opt_d < 1.5
                end
            end
            # Default call (no init_sigma) must also avoid the jump on entry
            p_def = timescale_phase(timescale(ccg; algorithm=:at1)).x
            @test abs(p_def[ret + 1] - p_def[ret]) < 5e-9
            # steps=:real with replay preserves initialized frequency
            rr = timescale(ccg; algorithm=:at2, init_sigma=s_a, steps=:real)
            @test rr.y[ret, 1] ≈ 1e-12 atol=2e-14
            @test adev(timescale_phase(rr), [1]; ci=false).dev[1] / opt_d < 1.5
        end
        # Late clock with a gap between its 1st and 2nd reading initializes y at its 2nd reading
        xl = copy(xa)
        xl[1:4, 8] .= NaN
        xl[6, 8] = NaN
        xl[:, 8] .+= (0:59) .* tau0_a .* 1e-12
        rl = timescale(ClockComparisons(xl, tau0_a); algorithm=:at1)
        @test rl.y[7, 8] ≈ 1e-12 atol=5e-13
    end

    @testset "init_sigma scales by reading interval, not shortest gap (A2)" begin
        D = 86400.0
        q = fill(1e-26, 8)
        s1 = sqrt.(q ./ D)
        # Hourly grid with daily readings, one extra reading 1 h after day 10, late clock 8 joining day 6
        rng = Xoshiro(84_001)
        x0 = hcat([cumsum(sqrt(q[i] * 3600.0) .* randn(rng, 24 * 60)) for i in 1:8]...)
        x = fill(NaN, size(x0))
        x[1:24:end, :] .= x0[1:24:end, :]
        x[1:24*5, 8] .= NaN
        x[24*10+2, :] .= x0[24*10+2, :]
        r = timescale(ClockComparisons(x, 3600.0); algorithm=:at1, init_sigma=s1)
        w8 = r.weights[findfirst(>(0), r.weights[:, 8]), 8]
        @test 0.08 < w8 < 0.18
        # Long first interval (L = 7 d) then daily: clock 8 without init_sigma starts near 1/8, not ~0.4
        rng2 = Xoshiro(85_001)
        x2 = hcat([cumsum(sqrt(q[i] * D) .* randn(rng2, 90)) for i in 1:8]...)
        x2[2:7, :] .= NaN
        si = copy(s1); si[8] = NaN
        r2 = timescale(ClockComparisons(x2, D); algorithm=:at1, init_sigma=si)
        w8_l = r2.weights[findfirst(n -> r2.weights[n, 8] > 0 && n > 1, 1:90), 8]
        @test w8_l < 0.28
        # L = 7 d with 3x starting values still detects a 20-sigma step on clock 2
        rng3 = Xoshiro(86_001)
        x3 = hcat([cumsum(sqrt(q[i] * D) .* randn(rng3, 120)) for i in 1:8]...)
        x3[2:7, :] .= NaN
        x3[31:end, 2] .+= 20 * s1[1] * D .* (1:90)
        r3 = timescale(ClockComparisons(x3, D); algorithm=:at2, steps=:best, tau_min=10D, init_sigma=s1 .* 3.0)
        @test any(r3.weights[31:end, 2] .== 0.0)
    end

    @testset "partial init_sigma and late arrival with init_sigma (A3)" begin
        tau0_m = 86400.0
        q1_m = vcat([1.0, 1.0], fill(10_000.0, 6)) .* 1e-26
        s_m = sqrt.(q1_m ./ tau0_m)
        opt_w = (1.0 ./ q1_m) ./ sum(1.0 ./ q1_m)
        rng_m = Xoshiro(82_001)
        xm = hcat([cumsum(sqrt(q1_m[i] * tau0_m) .* randn(rng_m, 60)) for i in 1:8]...)
        ccm = ClockComparisons(xm, tau0_m)
        opt_d = adev(PhaseData(xm * opt_w, tau0_m), [1]; ci=false).dev[1]
        base_d = adev(timescale_phase(timescale(ccm; algorithm=:at1)), [1]; ci=false).dev[1]
        # Values for two caesiums only keep equal weights until reading 12 (never worse than none)
        s_cs2 = fill(NaN, 8); s_cs2[3:4] .= s_m[3:4]
        r_cs2 = timescale(ccm; algorithm=:at1, init_sigma=s_cs2)
        @test sum(r_cs2.weights[5, 1:2]) ≈ 0.25 atol=1e-12
        @test adev(timescale_phase(r_cs2), [1]; ci=false).dev[1] / base_d < 1.05
        # Single-clock value also keeps equal weights until reading 12
        s_one = fill(NaN, 8); s_one[1] = s_m[1]
        r_one = timescale(ccm; algorithm=:at1, init_sigma=s_one)
        @test r_one.weights[2, 1] ≈ 1 / 8 atol=1e-12
        @test r_one.weights[11, 1] ≈ 1 / 8 atol=1e-12
        # Both masers absent at day 1 join after their 2nd reading (day 3) instead of day 19
        xb = copy(xm); xb[1, 1:2] .= NaN
        rb = timescale(ClockComparisons(xb, tau0_m); algorithm=:at1, init_sigma=s_m)
        @test rb.weights[4, 1] > 0.45
        @test adev(timescale_phase(rb), [1]; ci=false).dev[1] / opt_d < 10.0
    end

    @test_throws ArgumentError timescale(cc; algorithm=:at3)
    # Keywords that do not apply, or are out of range, are refused.
    @test_throws "steps needs algorithm :at2" timescale(cc; algorithm=:greenhall, models=ms, steps=:best)
    @test_throws "takes no models" timescale(cc; algorithm=:ewfa, models=ms)
    @test_throws "tau_min must be positive" timescale(cc; tau_min=-5.0)
    @test_throws "memory must be ≥ 0" timescale(cc; memory=-1.0)
    @test_throws "step_threshold must be positive" timescale(cc; algorithm=:at2, steps=:best, step_threshold=0.0)
    @test_throws ArgumentError timescale(cc; wmax=0.2)
end
