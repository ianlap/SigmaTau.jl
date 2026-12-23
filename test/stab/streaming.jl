# streaming.jl — streaming accumulator equivalence tests.
#
# The correctness contract of `StreamingStability` is exact batch parity:
# after pushing x[1:k], `snapshot(acc).dev` must reproduce the batch
# `adev/mdev/hdev/mhdev(PhaseData(x[1:k], tau0), m_values; ci=false)` at
# every supported m (NaN where the batch gives NaN, identical neff). The
# scheme is Dobrogowski & Kasznia 2007 (IEEE FCS, pp. 877–882): running sums
# of squared second differences (eqs. 6–9) and the inner-sum/overall-sum
# form for the modified family (eqs. 10–14), generalized here to the
# third-difference family for :hdev/:mhdev.

using Test
using Random
using SigmaTau

@testset "Streaming accumulators (Dobrogowski–Kasznia)" begin
    # Fixed-seed mixed power-law fixture (WPM + RWFM), same recipe as the
    # reference-parity testset. tau0 ≠ 1 so normalization errors can't hide.
    Random.seed!(20260610)
    N    = 600
    tau0 = 0.5
    x    = randn(N) .* 1e-9 .+ cumsum(cumsum(randn(N) .* 1e-12))

    # Non-octave m's included; checkpoints straddle each kernel's activation
    # boundary (e.g. mhdev at m=33 needs t = 4m+1 = 133 for its 2nd window;
    # at m=64 it needs t = 257).
    ms          = [1, 2, 5, 8, 33, 64]
    checkpoints = (2, 3, 7, 50, 132, 133, 257, 400, N)
    batch_fns   = Dict(:adev => adev, :mdev => mdev, :hdev => hdev, :mhdev => mhdev)
    # NaN exactly where the batch gives NaN, equal to 1e-10 elsewhere.
    same(a, b) = isequal(isnan.(a), isnan.(b)) &&
                 all(isapprox(p, q; rtol=1e-10) for (p, q) in zip(a, b) if !isnan(q))

    @testset "sample-by-sample batch equivalence: $dev" for dev in
            (:adev, :mdev, :hdev, :mhdev)
        acc = StreamingStability(dev, tau0, ms)
        bad = Int[]
        for k in 1:N
            push!(acc, x[k])
            k in checkpoints || continue
            r  = snapshot(acc)
            rb = batch_fns[dev](PhaseData(x[1:k], tau0), ms; ci=false)
            ok = nsamples(acc) == k && r.deviation_type == dev && r.tau == rb.tau &&
                 r.neff == rb.neff && same(r.dev, rb.dev) &&
                 isempty(r.ci) && isempty(r.edf) && isempty(r.noise_type)   # no CI in snapshots
            ok || push!(bad, k)
        end
        @test isempty(bad)    # checkpoints where the snapshot and the batch differ
    end

    @testset "append! chunked feeding ≡ sample-by-sample: $dev" for dev in
            (:adev, :mdev, :hdev, :mhdev)
        acc_chunked = StreamingStability(dev, tau0, ms)
        # Irregular chunk sizes, including a 1-sample chunk and a big tail.
        i = 1
        for len in (1, 7, 64, 100, 13, 250, N)   # last chunk clipped to N
            hi = min(i + len - 1, N)
            hi < i && break
            append!(acc_chunked, x[i:hi])
            i = hi + 1
        end
        @test nsamples(acc_chunked) == N

        acc_single = StreamingStability(dev, tau0, ms)
        for v in x
            push!(acc_single, v)
        end

        r_chunked = snapshot(acc_chunked)
        r_single  = snapshot(acc_single)
        # Identical push order → identical arithmetic → bitwise equality.
        @test isequal(r_chunked.dev, r_single.dev)
        @test r_chunked.neff == r_single.neff

        # And both match the batch kernel on the full record.
        @test same(r_chunked.dev, batch_fns[dev](PhaseData(x, tau0), ms; ci=false).dev)
    end

    @testset "do-nothing accumulator: defined empty/NaN behavior" begin
        acc = StreamingStability(:adev, 1.0, [1, 2, 4])
        @test nsamples(acc) == 0
        r = snapshot(acc)
        @test r isa StabilityResult
        @test r.deviation_type == :adev
        @test r.tau == [1.0, 2.0, 4.0]
        @test all(isnan, r.dev)
        @test r.neff == [0, 0, 0]
        @test isempty(r.ci) && isempty(r.edf) && isempty(r.noise_type)

        # One sample in: still below every activation threshold.
        push!(acc, 1e-9)
        @test nsamples(acc) == 1
        @test all(isnan, snapshot(acc).dev)
        @test snapshot(acc).neff == [0, 0, 0]
    end

    @testset "a sample that is not finite is refused, the sums stay intact" begin
        acc = append!(StreamingStability(:adev, 1.0, [1, 2]), cumsum(sin.(1:20)))
        before = snapshot(acc).dev
        @test_throws ArgumentError push!(acc, NaN)
        @test_throws ArgumentError push!(acc, Inf)
        @test nsamples(acc) == 20 && snapshot(acc).dev == before
    end

    @testset "memory bound: ring buffer sized to the kernel's deepest lag" begin
        @test [length(StreamingStability(d, 1.0, [1, 5, 64]).buf) for d in (:adev, :mdev, :hdev, :mhdev)] ==
              [2, 3, 3, 4] .* 64 .+ 1
    end

    @testset "periodic inner-sum rebuild prevents roundoff drift" begin
        rng = MersenneTwister(42)
        N_drift = 50_000
        t = 0:N_drift-1
        w = 1e-12 .* randn(rng, N_drift)
        x_drift = 1e-9 .* t .^ 2 .+ w
        acc = append!(StreamingStability(:mhdev, 1.0, [1]), x_drift)
        # Compare to drift-free batch mhdev (since _mhdev_core's _prefix_sums_detrended
        # only removes a linear trend, leaving ~0.65% cancellation error on 1e-9*t^2).
        @test snapshot(acc).dev[1] ≈ mhdev(PhaseData(w, 1.0), [1]; ci=false).dev[1] rtol=1e-6

        # Multi-m grid: small m must still rebuild on its own period, not maximum(ms).
        ms_wide = [1, 2, 4, 8, 16, 64, 256, 1024, 4096]
        acc_wide = append!(StreamingStability(:mhdev, 1.0, ms_wide), x_drift)
        @test snapshot(acc_wide).dev[1] ≈ mhdev(PhaseData(w, 1.0), [1]; ci=false).dev[1] rtol=1e-6

        # Large constant phase offset (100 s) and linear ramp (1e-4 s/s) over a wide m grid:
        # exact offset subtraction and per-m rebuilds keep m=1 accurate to machine precision.
        w_fm = cumsum(1e-12 .* randn(MersenneTwister(43), N_drift))
        x_off = 100.0 .+ w_fm
        x_ramp = 1e-4 .* t .+ w_fm
        for (dev, bfn) in ((:mdev, mdev), (:mhdev, mhdev))
            s_off = snapshot(append!(StreamingStability(dev, 1.0, ms_wide), x_off)).dev
            ref_off = bfn(PhaseData(x_off .- x_off[1], 1.0), ms_wide; ci=false).dev
            @test s_off ≈ ref_off rtol=1e-11
            s_ramp = snapshot(append!(StreamingStability(dev, 1.0, ms_wide), x_ramp)).dev
            ref_w = bfn(PhaseData(w_fm, 1.0), ms_wide; ci=false).dev
            @test s_ramp ≈ ref_w rtol=1e-5
            # Power-of-two unit scaling is exact.
            s_scaled = snapshot(append!(StreamingStability(dev, 1.0, ms_wide), x_off .* 2.0^20)).dev
            @test s_scaled ./ 2.0^20 ≈ s_off rtol=1e-14
        end
    end

    @testset "constructor validation" begin
        @test_throws ArgumentError StreamingStability(:totdev, 1.0, [1, 2])  # can't stream
        @test_throws ArgumentError StreamingStability(:theo1, 1.0, [2, 4])   # can't stream
        @test_throws ArgumentError StreamingStability(:adev, 0.0, [1, 2])    # tau0 ≤ 0
        @test_throws ArgumentError StreamingStability(:adev, -1.0, [1, 2])
        @test_throws ArgumentError StreamingStability(:adev, 1.0, Int[])     # empty m grid
        @test_throws ArgumentError StreamingStability(:adev, 1.0, [0, 2])    # m < 1
    end
end
