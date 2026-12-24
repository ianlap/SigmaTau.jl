# test/stab/stable32gen.jl — the reference kernels and bias-corrected TOTDEV
# against Stable32 and allantools on the 8192-point stable32gen.DAT record.
#
# Stable32 prints 4-5 significant figures, so the floor is rtol = 1e-4. It
# reports MTOTDEV uncorrected but bias-corrects TOTDEV (B = 1 − a·τ/T) and
# HTOTDEV (1/√(1+a)), so the raw kernels differ from it at the FFM/RWFM rows
# by exactly those factors; `totdev` corrected for Stable32's noise type
# matches every row at 1e-4.
# allantools reports every estimator raw and is matched at 1e-11 (the CSV is
# written at %.17e), TOTDEV at 1e-7.

using Test
using SigmaTau

@testset "Stable32 on stable32gen.DAT" begin
    dir = joinpath(@__DIR__, "..", "fixtures", "validation")
    x = parse.(Float64, strip.(readlines(joinpath(dir, "stable32gen.DAT"))[11:end]))
    @test length(x) == 8192
    x_cs = pushfirst!(cumsum(x), 0.0)
    # Stable32 type => (raw deviation at m, rtol)
    raw = Dict(
        "Overlapping Allan"    => (m -> sqrt(LK.adev_var(x, m, 1.0)), 1e-4),
        "Modified Allan"       => (m -> sqrt(LK.mdev_var(x, m, 1.0, x_cs)), 1e-4),
        "Overlapping Hadamard" => (m -> sqrt(LK.hdev_var(x, m, 1.0)), 1e-4),
        "Time"                 => (m -> m * sqrt(LK.mdev_var(x, m, 1.0, x_cs)) / sqrt(3.0), 1e-4),
        "Modified Total"       => (m -> sqrt(LK.mtotdev_var(x, m, 1.0)), 5e-4),
        "Total"                => (m -> sqrt(LK.totdev_var_howe(x, m, 1.0)), 0.02),   # B ≤ 1.5 %
        "Hadamard Total"       => (m -> sqrt(LK.htotdev_var(x, m, 1.0)), 0.10),       # 1/√(1+a) ≤ 8.4 %
        "Allan"                => (m -> adev(PhaseData(x), [m]; ci=false, overlapping=false).dev[1], 1e-4),
        "Hadamard"             => (m -> hdev(PhaseData(x), [m]; ci=false, overlapping=false).dev[1], 1e-4))
    # CSV columns: Type, AF, Tau, N, Alpha, MinSigma, Sigma, MaxSigma
    rows = [(r[1], parse(Int, r[2]), parse(Float64, r[7]))
            for r in split.(readlines(joinpath(dir, "stable32out", "stable32_data_full.csv"))[2:end], ',')
            if length(r) >= 7 && haskey(raw, r[1])]
    raw_cache = Dict{Tuple{String,Int},Float64}()
    eval_raw(k, m) = get!(() -> raw[k][1](m), raw_cache, (String(k), m))
    @test length(rows) >= 50
    @test isempty([(k, m) for (k, m, ref) in rows
                   if !isapprox(eval_raw(k, m), ref; rtol=raw[k][2])])

    pd = PhaseData(x, 1.0)
    # Non-overlapped ADEV / HDEV: Stable32's counts, and its intervals from the
    # stride-1 EDF at Stable32's noise type.
    csv = split.(readlines(joinpath(dir, "stable32out", "stable32_data_full.csv"))[2:end], ',')
    αsym = Dict(2 => :WPM, 1 => :FPM, 0 => :WFM, -1 => :FFM, -2 => :RWFM)
    for (k, d, est) in (("Allan", 2, adev), ("Hadamard", 3, hdev))
        s32 = filter(r -> r[1] == k, csv)
        ms = [parse(Int, r[2]) for r in s32]
        @test est(pd, ms; ci=false, overlapping=false).neff == [parse(Int, r[4]) for r in s32]
        edf = SigmaTau._nonoverlapped_edf(d, [αsym[parse(Int, r[5])] for r in s32], ms, length(x))
        lo, σ, hi = (parse.(Float64, getindex.(s32, c)) for c in 6:8)
        l, h = confidence_intervals(σ, edf, 0.683)
        @test all(isapprox.(l, lo; rtol=1e-3)) && all(isapprox.(h, hi; rtol=1e-3))
    end
    # Without the per-m drift removal, and with B1 at the record length, the
    # labels are Stable32's at every τ but 256 s, where R(n) reads its white PM
    # as flicker PM.
    oa = filter(r -> r[1] == "Overlapping Allan", csv)
    ms = [parse(Int, r[2]) for r in oa]
    ours = identify_noise(x, ms; remove_drift=false, b1_length=:record)
    @test ms[ours .!= [αsym[parse(Int, r[5])] for r in oa]] == [256]
    @test ours[ms .== 256] == [:FPM]
    tot = filter(r -> r[1] == "Total", csv)
    ms = [parse(Int, r[2]) for r in tot]
    B = bias_correction([αsym[parse(Int, r[5])] for r in tot], :totvar, ms, length(x); published=true)
    @test length(tot) >= 10
    @test all(isapprox.(totdev(pd, ms; ci=false, correct_bias=false).dev ./ sqrt.(B),
                        parse.(Float64, getindex.(tot, 7)); rtol=1e-4))
    # Stable32 reads white FM from τ = 1024. The exact likelihood of the record, drift removed, rejects that,
    # but does not tell flicker from random-walk FM.
    @test !(:WFM in totdev(pd, [1024, 2048, 4096]).noise_type)

    # correct_bias=:stable32 is Stable32's bias convention for each estimator:
    # its σ on the rows where the two programs read the same noise type, and on
    # every row with Stable32's noise type imposed.
    for (k, est, n_same) in (("Total", totdev, 9), ("Modified Total", mtotdev, 9), ("Time Total", ttotdev, 9),
                             ("Hadamard Total", (p, m; kw...) -> htotdev(p, m; remove_drift=false, kw...), 9))
        s32 = filter(r -> r[1] == k, csv)
        r = est(pd, [parse(Int, r[2]) for r in s32]; correct_bias=:stable32)
        same = [αsym[parse(Int, r[5])] for r in s32] .== r.noise_type
        @test count(same) == n_same
        @test r.dev[same] ≈ parse.(Float64, getindex.(s32, 7))[same] rtol = 1e-4
        imposed = est(pd, [parse(Int, r[2]) for r in s32]; correct_bias=:stable32, noise=[αsym[parse(Int, r[5])] for r in s32])
        @test all(isapprox.(imposed.dev, parse.(Float64, getindex.(s32, 7)); rtol=1e-4))
    end
    @test_throws ArgumentError totdev(pd, [4]; correct_bias=:sp1065)

    # Thêo1 with Stable32's bias removal, past its 3000-point limit: the two
    # rows of its ThêoH run that are not ADEV.
    th = filter(r -> r[1] == "ThêoH" && parse(Float64, r[7]) > 0, csv)
    ms32, s32 = [parse(Int, r[2]) for r in th], parse.(Float64, getindex.(th, 7))
    @test theo1(pd, ms32; ci=false, correct_bias=:stable32).dev ≈ s32 rtol = 1e-4
    # The default runs the same ladder on the full record. Howe's, which stops
    # at T/10, reads 2.4 times lower here: the record is white PM to 250 s, FM beyond.
    @test theo1(pd, ms32; ci=false).dev ≈ s32 rtol = 0.02
    @test all(2.3 .< s32 ./ theo1(pd, ms32; ci=false, correct_bias=:published).dev .< 2.6)

    # allantools CSV columns: Type, AF, Tau, N, Sigma (raw totdev is _totdev_core)
    raw["Total"] = (m -> SigmaTau._totdev_core(x, [m], 1.0)[1], 0.0)
    at = [(r[1], parse(Int, r[2]), parse(Float64, r[5]))
          for r in split.(readlines(joinpath(dir, "allantools_out", "allantools_data_full.csv"))[2:end], ',')
          if length(r) >= 5 && r[5] != "nan" && haskey(raw, r[1])]
    @test length(at) >= 30
    @test isempty([(k, m) for (k, m, ref) in at
                   if !isapprox(k == "Total" ? raw[k][1](m) : eval_raw(k, m), ref;
                                rtol = k == "Total" ? 1e-7 : 1e-11)])
end
