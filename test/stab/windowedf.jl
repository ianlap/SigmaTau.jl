# EDF of the total estimators and Thêo1 from the lag between windows, against exact values from other code.

@testset "EDF from the lag between windows" begin
    window_edf(method, alpha, m, M) = SigmaTau._window_edf(method, alpha, m, M)

    @testset "short windows are exact" begin
        # (estimator, α, m, phase samples, EDF): full covariance matrix of the record, from the published definitions.
        for (method, alpha, m, N, edf) in (
            (:theo1, 2, 10, 11, 2.31742974), (:theo1, 1, 10, 16, 7.6932), (:theo1, 0, 4, 16, 9.14285714),
            (:theo1, -1, 10, 40, 8.13768532), (:theo1, -2, 10, 40, 5.68755643), (:mtotdev, 2, 4, 16, 4.72806479),
            (:mtotdev, 1, 3, 9, 2.33806899), (:mtotdev, 0, 3, 9, 2.11634449), (:mtotdev, -1, 3, 9, 1.70128017),
            (:mtotdev, -2, 8, 64, 4.62874341), (:htotdev, 2, 5, 40, 21.6305996), (:htotdev, 1, 3, 10, 2.81310175),
            (:htotdev, 0, 4, 16, 4.50325291), (:htotdev, -1, 5, 40, 7.14776444), (:htotdev, -2, 5, 40, 6.57070083),
            (:htotdev, -3, 4, 16, 2.11046431), (:htotdev, -4, 3, 10, 1.3519507), (:mhtotdev, 2, 5, 45, 9.02307941),
            (:mhtotdev, 1, 4, 20, 3.35038903), (:mhtotdev, 0, 3, 12, 2.2995036), (:mhtotdev, -1, 5, 45, 5.54548048),
            (:mhtotdev, -2, 5, 45, 5.366103), (:mhtotdev, -3, 4, 20, 1.89514331), (:mhtotdev, -4, 4, 20, 1.46042626))
            @test SigmaTau._calc_edf_at(method, alpha, m, Float64(m), N, N - 1.0) ≈ edf rtol = 1e-7
        end
    end

    @testset "kernel moments, $method" for (method, core, m, lowest) in (
        (:theo1, SigmaTau._theo1_core, 6, -2), (:mtotdev, _mtotdev_core, 5, -2),
        (:htotdev, _htotdev_core, 5, -4), (:mhtotdev, _mhtotdev_core, 5, -4))
        # The squared deviation is x'Qx, and x = F·w with white w: EDF = tr(F'QF)² / ‖F'QF‖².
        N = 34
        sq(x) = core(x, [m], 1.0)[1]^2
        e = [Float64.((1:N) .== i) for i in 1:N]
        s = sq.(e)
        Q = [i == j ? s[i] : (sq(e[i] .+ e[j]) - s[i] - s[j]) / 2 for i in 1:N, j in 1:N]
        F = Float64.((1:N) .== (1:N)')
        for alpha in 2:-2:lowest
            G = F' * Q * F
            exact = sum(G[i, i] for i in 1:N)^2 / sum(abs2, G)
            @test SigmaTau._calc_edf_at(method, alpha, m, Float64(m), N, N - 1.0) ≈ exact rtol = 1e-7
            F = cumsum(F, dims=1)
        end
    end

    @testset "longer windows within 1 %" begin
        # (estimator, α, m, windows, EDF): lag sums at m and M that the fits of tools/window_edf.jl never saw.
        for (method, alpha, m, M, edf) in (
            (:theo1, 2, 700, 3, 9.44979), (:theo1, 2, 700, 349, 596.89), (:theo1, 2, 700, 39181, 34055.2),
            (:theo1, 1, 300, 3, 6.74772), (:theo1, 1, 300, 183, 94.5154), (:theo1, 1, 300, 21480, 5547.99),
            (:theo1, 0, 144, 3, 2.06664), (:theo1, 0, 700, 349, 5.52943), (:theo1, 0, 144, 37988, 1509.96),
            (:theo1, -1, 90, 3, 1.21797), (:theo1, -1, 300, 183, 2.40964), (:theo1, -1, 90, 18222, 512.362),
            (:theo1, -2, 180, 3, 1.04658), (:theo1, -2, 180, 127, 1.66978), (:theo1, -2, 180, 22042, 210.205),
            (:mtotdev, 2, 55, 3, 3.5136), (:mtotdev, 2, 55, 85, 5.63261), (:mtotdev, 2, 55, 9148, 305.825),
            (:mtotdev, 1, 37, 3, 2.46036), (:mtotdev, 1, 37, 73, 3.94409), (:mtotdev, 1, 37, 3261, 108.616),
            (:mtotdev, 0, 90, 3, 2.0453), (:mtotdev, 0, 90, 183, 3.44632), (:mtotdev, 0, 90, 24883, 302.943),
            (:mtotdev, -1, 19, 3, 1.6873), (:mtotdev, -1, 19, 38, 2.99539), (:mtotdev, -1, 19, 8925, 481.709),
            (:mtotdev, -2, 180, 4, 1.31317), (:mtotdev, -2, 180, 260, 1.79158), (:mtotdev, -2, 180, 23431, 105.584),
            (:htotdev, 2, 55, 3, 49.053), (:htotdev, 2, 300, 471, 881.726), (:htotdev, 2, 55, 9148, 7123.16),
            (:htotdev, 1, 55, 3, 11.0575), (:htotdev, 1, 55, 85, 25.4954), (:htotdev, 1, 55, 9148, 1298.0),
            (:htotdev, 1, 300, 4, 15.4869), (:htotdev, 1, 300, 471, 47.4563), (:htotdev, 1, 300, 60203, 2893.59),
            (:mhtotdev, 2, 90, 3, 4.03176), (:mhtotdev, 2, 90, 210, 6.37379), (:mhtotdev, 2, 90, 14654, 255.905),
            (:mhtotdev, 1, 37, 3, 2.68592), (:mhtotdev, 1, 37, 96, 4.2655), (:mhtotdev, 1, 37, 18390, 516.544),
            (:mhtotdev, 0, 55, 3, 2.23818), (:mhtotdev, 0, 55, 142, 3.68795), (:mhtotdev, 0, 55, 5627, 95.6474),
            (:mhtotdev, -1, 15, 3, 1.94031), (:mhtotdev, -1, 15, 44, 3.67685), (:mhtotdev, -1, 15, 3388, 200.755),
            (:mhtotdev, -2, 150, 3, 1.64356), (:mhtotdev, -2, 150, 377, 3.19089), (:mhtotdev, -2, 150, 29607, 170.416),
            (:mhtotdev, -3, 37, 3, 1.39303), (:mhtotdev, -3, 37, 96, 2.94562), (:mhtotdev, -3, 37, 18390, 409.781),
            (:mhtotdev, -4, 90, 3, 1.17683), (:mhtotdev, -4, 90, 210, 2.01144), (:mhtotdev, -4, 90, 14654, 106.802))
            @test window_edf(method, alpha, m, M) ≈ edf rtol = 0.01
        end
        # HTOTDEV at τ = T/3: the calculated column of Howe et al. (2005) Table II.
        for (alpha, edf) in zip(0:-1:-4, (3.447, 2.448, 2.044, 1.676, 1.313))
            @test window_edf(:htotdev, alpha, 1000, 1) ≈ edf rtol = 0.01
        end
    end

    @testset "HTOTDEV is MTOTDEV on frequency" begin
        # The reason `_window_edf` takes HTOTDEV on FM from MTOTDEV at α + 2, checked on the kernels.
        # The variances differ by m²/3: 1/6 against 1/2 in front, and phase against frequency.
        x = cumsum(cumsum(randn(Xoshiro(11), 200)))
        ms = [2, 3, 7, 16, 40, 66]
        @test SigmaTau._htotdev_core(x, ms, 1.0) ≈ SigmaTau._mtotdev_core(diff(x), ms, 1.0) .* ms ./ sqrt(3) rtol = 1e-9
    end

    @testset "Thêo1 on white PM in closed form" begin
        for m in (2, 4, 6, 8, 10, 24, 40), M in (1, 2, 3, m ÷ 2 + 1, m, m + 1, m + 2, 10m)
            @test window_edf(:theo1, 2, m, M) ≈ SigmaTau._lag_sum_edf(:theo1, 2, m, M) rtol = 1e-12
        end
    end

    @testset "no EDF" begin
        @test isnan(window_edf(:mtotdev, 0, 10, 0))        # no window fits
        @test isnan(window_edf(:mtotdev, -3, 10, 100))     # divergent noise
        @test isnan(window_edf(:mhtotdev, -5, 10, 100))
        @test isnan(window_edf(:htotdev, -5, 10, 100))
        @test isnan(window_edf(:theo1, 0, 11, 100))        # Thêo1 needs even m
    end
end
