# The bias factors of the modified and Hadamard totals below m = 16, and the
# small-m EDF of HTOTDEV (white FM) and MHTOTDEV (white PM), against the exact
# moments of the kernels. For x = F·w with white w, E[σ²] is the kernel's
# squared output summed over the columns of F, and the EDF is tr(G)² / ‖G‖²
# with G = F'QF from polarization. Derived independently of the kernels in
# tools/total_pm_models.jl and tools/mhtot_models.jl.

using SigmaTau: _totdev_core, _mtotdev_core, _mdev_core, _htotdev_core, _hdev_core, _mhtotdev_core, _mhdev_core,
                bias_correction, calculate_edf

@testset "Total-family bias and EDF below m = 16 are the kernels' exact moments" begin
    N = 128
    white = [Float64.((1:N) .== j) for j in 1:N]    # white PM
    walk = cumsum.(white)                           # white FM
    sq(core, x, m) = core(x, [m], 1.0)[1]^2
    for (var, core, parent, noise, F) in ((:mtot, _mtotdev_core, _mdev_core, :WPM, white),
                                          (:htot, _htotdev_core, _hdev_core, :WFM, walk),
                                          (:mhtot, _mhtotdev_core, _mhdev_core, :WPM, white)), m in (2, 3)
        @test bias_correction([noise], var, [m], N)[1] ≈ sum(sq.(core, F, m)) / sum(sq.(parent, F, m)) rtol = 2e-4
    end

    function exact_edf(core, F, m)
        s = sq.(core, F, m)
        G = Matrix{Float64}(undef, N, N)
        for i in 1:N
            G[i, i] = s[i]
            for j in i+1:N
                v = (sq(core, F[i] + F[j], m) - s[i] - s[j]) / 2
                G[i, j] = v
                G[j, i] = v
            end
        end
        return sum(s)^2 / sum(abs2, G)
    end

    @test calculate_edf(:mhtotdev, [1.0], [:WPM], [2], [2.0], N, N - 1.0)[1] ≈ exact_edf(_mhtotdev_core, white, 2) rtol = 0.03
    for m in (2, 3, 4)
        @test calculate_edf(:htotdev, [1.0], [:WFM], [m], [Float64(m)], N, N - 1.0)[1] ≈ exact_edf(_htotdev_core, walk, m) rtol = 0.03
    end
    for m in 2:7
        @test calculate_edf(:totdev, [1.0], [:WFM], [m], [Float64(m)], N, N - 1.0)[1] ≈ exact_edf(_totdev_core, walk, m) rtol = 1e-12
    end
end
