# Instantaneous-reading FM EDFs for ADEV, MDEV, HDEV, MHDEV (overlapping, non-overlapping, m = 1, α = -3, -4).

using Test
using SigmaTau

@testset "Instantaneous-reading FM EDFs" begin
    edf(est, noise, m, N) = calculate_edf(est, [1.0], [noise], [m], [Float64(m)], N, N - 1.0)[1]

    @testset "N = 1024, m = 1 exact sums and Greenhall-Riley (2003) p. 8 old edf" begin
        @test isapprox.(edf.(:adev, (:WFM, :FFM, :RWFM), 1, 1024), (681.6, 900.3, 908.5); atol=0.051) |> all
        @test isapprox.(edf.(:hdev, (:WFM, :FFM, :RWFM, :FWFM, :RRFM), 1, 1024),
                        (525.4, 649.1, 799.2, 906.6, 779.1); atol=0.051) |> all
        # Greenhall & Riley (2003) §4 p. 8 "old edf" for overlapped ADEV, WFM, N = 1025 (3 significant figures)
        for (m, ref, tol) in ((1, 682.0, 0.51), (2, 584.0, 0.51), (4, 354.0, 0.51), (8, 186.3, 0.051),
                              (16, 93.4, 0.051), (32, 45.8, 0.051), (64, 21.8, 0.051), (128, 9.83, 0.0051),
                              (256, 4.01, 0.0051), (512, 1.0, 1e-12))
            @test edf(:adev, :WFM, m, 1025) ≈ ref atol = tol
        end
    end

    @testset "Same statistic at m = 1 gets identical EDF everywhere" begin
        N = 1024
        g0 = SigmaTau._gap_record(PhaseData(zeros(N), 1.0))
        for nz in (:WPM, :FPM, :WFM, :FFM, :RWFM)
            a = edf(:adev, nz, 1, N)
            for est in (:mdev, :totdev, :mtotdev, :pdev)
                @test edf(est, nz, 1, N) == a
            end
            @test SigmaTau._nonoverlapped_edf(2, [nz], [1], N)[1] == a
            α = SigmaTau._alpha_from_noise(nz)
            if α <= 0
                @test SigmaTau._gap_edf(:adev, g0, α, 1) ≈ a rtol = 1e-12
                @test SigmaTau._gap_edf(:mdev, g0, α, 1) ≈ a rtol = 1e-12
            end
        end
        for nz in (:WPM, :FPM, :WFM, :FFM, :RWFM, :FWFM, :RRFM)
            h = edf(:hdev, nz, 1, N)
            for est in (:mhdev, :htotdev, :mhtotdev)
                @test edf(est, nz, 1, N) == h
            end
            @test SigmaTau._nonoverlapped_edf(3, [nz], [1], N)[1] == h
            α = SigmaTau._alpha_from_noise(nz)
            if α <= 0
                @test SigmaTau._gap_edf(:hdev, g0, α, 1) ≈ h rtol = 1e-12
                @test SigmaTau._gap_edf(:mhdev, g0, α, 1) ≈ h rtol = 1e-12
            end
        end
    end

    @testset "Exact quadratic form tr(QΣ)² / tr((QΣ)²) for overlapping and non-overlapping" begin
        N = 25
        gacv(α, k) = begin
            t = abs(Float64(k))
            α ==  0 && return -t
            α == -1 && return t == 0 ? 0.0 : t^2 * log(t)
            α == -2 && return t^3
            α == -3 && return t == 0 ? 0.0 : -t^4 * log(t)
            return -t^5
        end
        function quad_edf(fn, m, α)
            S = [gacv(α, i - j) for i in 1:N, j in 1:N]
            form(i...) = fn(PhaseData([Float64(k in i) for k in 1:N], 1.0), [m]; ci=false).dev[1]^2
            d = form.(1:N)
            Q = [i == j ? d[i] : (form(i, j) - d[i] - d[j]) / 2 for i in 1:N, j in 1:N]
            A = Q * S
            return sum(A[i, i] for i in 1:N)^2 / sum(A .* A')
        end
        for (est, fn, αs, ms) in (
                (:adev,  adev,  ((:WFM, 0), (:FFM, -1), (:RWFM, -2)), (1, 2, 3, 4, 8)),
                (:mdev,  mdev,  ((:WFM, 0), (:FFM, -1), (:RWFM, -2)), (1, 2, 3, 4, 6)),
                (:hdev,  hdev,  ((:WFM, 0), (:FFM, -1), (:RWFM, -2), (:FWFM, -3), (:RRFM, -4)), (1, 2, 3, 4, 6)),
                (:mhdev, mhdev, ((:WFM, 0), (:FFM, -1), (:RWFM, -2), (:FWFM, -3), (:RRFM, -4)), (1, 2, 3, 4)))
            for (nz, α) in αs, m in ms
                @test edf(est, nz, m, N) ≈ quad_edf(fn, m, α) rtol = 1e-8
            end
        end
        for (d, fn, αs, ms) in (
                (2, (p, m; ci=false) -> adev(p, m; ci=ci, overlapping=false),
                 ((:WFM, 0), (:FFM, -1), (:RWFM, -2)), (1, 2, 3, 4)),
                (3, (p, m; ci=false) -> hdev(p, m; ci=ci, overlapping=false),
                 ((:WFM, 0), (:FFM, -1), (:RWFM, -2), (:FWFM, -3), (:RRFM, -4)), (1, 2, 3, 4)))
            for (nz, α) in αs, m in ms
                @test SigmaTau._nonoverlapped_edf(d, [nz], [m], N)[1] ≈ quad_edf(fn, m, α) rtol = 1e-8
            end
        end
    end

    @testset "Non-overlapping large M does not fall back to overlapping Table 2" begin
        # Non-overlapping WFM adev has exact lag-1 correlation -1/2 (zero beyond lag 1),
        # so EDF = M^2 / (M + (M - 1) / 2) = 2M^2 / (3M - 1) at every m >= 1.
        for m in (1, 4, 32, 100)
            N = 200 * m + 2m + 1 # M = 201 > _GR_JMAX
            M = 201
            @test SigmaTau._nonoverlapped_edf(2, [:WFM], [m], N)[1] ≈ 2 * M^2 / (3M - 1) rtol = 1e-12
            # Non-overlapping RWFM adev has lag-1 correlation +1/4 (zero beyond lag 1):
            # EDF = M^2 / (M + (M - 1)/8) = 8M^2 / (9M - 1)
            @test SigmaTau._nonoverlapped_edf(2, [:RWFM], [m], N)[1] ≈ 8 * M^2 / (9M - 1) rtol = 1e-12
        end
    end

    @testset "Large m scaling, single window, no window, and handover smoothness" begin
        for est in (:adev, :mdev, :hdev, :mhdev)
            αs = (est === :adev || est === :mdev) ? (:WFM, :FFM, :RWFM) : (:WFM, :FFM, :RWFM, :FWFM, :RRFM)
            d = (est === :adev || est === :mdev) ? 2 : 3
            mod = (est === :mdev || est === :mhdev)
            for nz in αs
                # Single term -> EDF = 1; too short -> NaN
                m = 100
                L = mod ? (d + 1) * m : d * m + 1
                @test edf(est, nz, m, L) ≈ 1.0
                @test isnan(edf(est, nz, m, L - 1))
                # Large m without integer overflow
                @test edf(est, nz, 10^6, 10^7) ≈ edf(est, nz, 10^3, 10^4) rtol = 1e-3
                # Smooth across handover m = 32 -> 33 and m = 64 -> 65 at fixed r = 10
                for mc in (32, 64)
                    N1 = (mod ? d + 1 : d) * mc + 10 * mc
                    N2 = (mod ? d + 1 : d) * (mc + 1) + 10 * (mc + 1)
                    @test edf(est, nz, mc, N1) ≈ edf(est, nz, mc + 1, N2) rtol = 1e-3
                end
            end
        end
    end

    @testset "Fixed 256-bit exact values for large-m small-r quadratures" begin
        # Unmodified quadrature branch (edf.jl:364): m = 100, M > 256, r < rcut
        for (est, nz, N, ref) in (
                (:adev, :WFM, 460, 4.827882),
                (:hdev, :WFM, 560, 4.439792),
                (:adev, :FFM, 600, 5.271020),
                (:hdev, :FFM, 700, 4.745958))
            @test edf(est, nz, 100, N) ≈ ref rtol = 1e-3
        end
        # Modified even-alpha quadrature branch (edf.jl:396): m = 100, M = 280 (r = 2.8)
        for (est, nz, N, ref) in (
                (:mdev,  :WFM,  579, 3.429417),
                (:mdev,  :RWFM, 579, 2.520306),
                (:mhdev, :WFM,  679, 3.177589),
                (:mhdev, :RRFM, 679, 2.260361))
            @test edf(est, nz, 100, N) ≈ ref rtol = 1e-3
        end
    end
end
