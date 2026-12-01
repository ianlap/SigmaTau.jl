# Generate committed power-law phase records (alpha = +2..-4, N = 4096) for validation cross-checks.

using SigmaTau, FFTW, Random, Printf

const N = 4096
const OUT = joinpath(@__DIR__, "..", "..", "test", "fixtures", "validation", "noise")
mkpath(OUT)

fixture_name(alpha) = alpha > 0 ? "alpha_p$(alpha).txt" : (alpha == 0 ? "alpha_0.txt" : "alpha_m$(-alpha).txt")

for alpha in 2:-1:-4
    seed = 20261108 + 17 * (alpha + 4)
    x = noise_gen(PhaseData, N, 1.0; h=Dict(alpha => 1.0), rng=Xoshiro(seed)).x
    x ./= maximum(abs, x) # unit-scale so %.12e preserves precision
    open(joinpath(OUT, fixture_name(alpha)), "w") do io
        println(io, "# SigmaTau cross-check fixture: phase, tau0 = 1 s, N = $N, alpha = $alpha")
        println(io, "# Kasdin-Walter synthesis, Xoshiro seed $seed")
        for v in x
            @printf(io, "%.12e\n", v)
        end
    end
end
println("wrote ", readdir(OUT))
