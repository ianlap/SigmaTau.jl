# # Three clocks and the three-cornered hat
#
# A pairwise measurement between two clocks yields their combined noise
# rather than the stability of either clock alone. When three clocks are
# compared in pairs, individual clock stabilities can be separated using
# either the three-cornered hat, which operates on the three pairwise
# deviations ([Gray and Allan (1974)](@cite gray-1974-three-cornered-hat);
# [SP1065 §10.14](@cite riley-2008-sp1065)), or the Groslambert
# covariance, which operates directly on the three difference records
# ([Vernotte et al. (2016)](@cite vernotte-2016-gcov)). This tutorial
# simulates three clocks with known noise levels, separates them with both
# methods, and illustrates the conditions where each method breaks down.

using SigmaTau
using Random

# ## Three clocks and their comparisons
#
# Simulate three independent clocks with WFM noise of ``σ_y = 1.0``,
# ``1.2``, and ``1.5 × 10^{-12}`` at 1 s, then form the three
# simultaneous pairwise differences:

τ₀ = 1.0
N  = 16_384
σ₁ = [1.0e-12, 1.2e-12, 1.5e-12]          # white FM: σ_y at 1 s

clock(σ, seed) =
    noise_gen(PhaseData, N, τ₀; sigma1 = Dict(0 => σ), rng = Xoshiro(seed)).x
a, b, c = clock(σ₁[1], 1), clock(σ₁[2], 2), clock(σ₁[3], 3)

ab = PhaseData(a .- b, τ₀)
bc = PhaseData(b .- c, τ₀)
ca = PhaseData(c .- a, τ₀)
nothing #hide

# ## The hat
#
# For independent clocks, the Allan variance of a pairwise difference
# equals the sum of the two individual clock variances,
# ``σ_{ab}^2 = σ_a^2 + σ_b^2``. Solving the three pairwise equations
# recovers each individual variance:
#
# ```math
# σ_a^2 = \tfrac{1}{2} \left( σ_{ab}^2 + σ_{ca}^2 - σ_{bc}^2 \right)
# ```
#
# ([SP1065 §10.14, Eqs. (68) and (69)](@cite riley-2008-sp1065)).
# [`ncornered_hat`](@ref) takes the pairwise results for A−B, B−C, and
# C−A and returns the separated results for clocks A, B, and C:

m = 2 .^ (0:10)
τ = m .* τ₀

hat = ncornered_hat(adev(ab, m), adev(bc, m), adev(ca, m);
                    names = ["clock A", "clock B", "clock C"])

# Each separated clock is returned as a [`StabilityResult`](@ref)
# accessible by index or name (such as `hat[1]` or `hat["clock A"]`),
# complete with confidence intervals:

using Plots

plot(hat; legend = :bottomleft)
plot!(τ, σ₁' ./ sqrt.(τ); ls = :dash, color = :gray, label = ["true" "" ""])

# The separated curves match the simulated noise levels of all three
# clocks. Any variance estimator whose variance is additive for independent
# clocks can be used in place of `adev`, such as [`mdev`](@ref) or
# [`hdev`](@ref).
#
# Confidence intervals from a three-cornered hat are wider than those of a
# direct measurement against a noiseless reference because variance
# subtraction reduces the EDF. The separated variance retains 0.4 of the
# single-clock EDF when all three clocks have equal stability, and even
# less for the quietest clock in an unequal trio
# ([SP1065 §10.14, Eq. (70)](@cite riley-2008-sp1065)). For clock A here,
# Eq. (70) predicts a fraction of 0.22. Because the simulation provides the
# isolated clock `a`, the retained EDF fraction can be verified directly
# (columns are ``τ`` and the retained EDF ratio):

alone = adev(PhaseData(a, τ₀), m)
[τ hat[1].edf ./ alone.edf][1:4, :]

# ## Where the hat fails
#
# Because the three-cornered hat subtracts one sample variance from the
# sum of two others, the resulting variance estimate can turn negative.
# This occurs when one clock is much quieter than the other two, when the
# clocks are correlated, or when statistical uncertainty is large at long
# ``τ``. Consequently, SP1065 recommends the method for clocks of
# comparable stability rather than as a substitute for a low-noise
# reference ([§10.14](@cite riley-2008-sp1065)). Whenever the estimated
# variance is negative, `ncornered_hat` reports `NaN` for the deviation.
# Below, clock A is replaced with a clock four times quieter than B; the
# columns list ``τ``, the three-cornered hat estimate, and the true
# deviation:

q  = clock(0.3e-12, 4)
qb = PhaseData(q .- b, τ₀)
cq = PhaseData(c .- q, τ₀)

hat_q = ncornered_hat(adev(qb, m), adev(bc, m), adev(cq, m))[1]
[τ hat_q.dev 0.3e-12 ./ sqrt.(τ)]

# Up to 64 s, the estimate stays within roughly one-third of the true
# value; from 128 s onward, negative variance estimates yield `NaN`.
#
# ## The noise of the instruments
#
# Each pairwise measurement also includes noise from its measurement
# instrument, which the standard three-cornered hat attributes to the
# clocks themselves. To demonstrate this effect, add 2 ps rms of
# independent white PM counter noise to each pairwise record:

rng = Xoshiro(10)
counter() = 2e-12 .* randn(rng, N)

ab_n = PhaseData(ab.x .+ counter(), τ₀)
bc_n = PhaseData(bc.x .+ counter(), τ₀)
ca_n = PhaseData(ca.x .+ counter(), τ₀)
nothing #hide

# [`groslambert`](@ref) operates directly on the difference records
# instead of their individual deviations, multiplying and averaging the
# second differences of the two records that share a common clock
# ([Vernotte et al. (2016), Eq. (7)](@cite vernotte-2016-gcov)). Because
# independent counter noise appears in only one record per pair, its
# cross-product averages to zero, leaving only the common clock variance
# ([Groslambert et al. (1981), Eqs. (17) to (19)](@cite groslambert-1981-crosscorrelations);
# [Vernotte et al. (2016), Eqs. (13) and (15)](@cite vernotte-2016-gcov)).
# The columns below list ``τ``, the three-cornered hat estimate, the
# Groslambert covariance estimate, and the true deviation of clock A:

hat_n = ncornered_hat(adev(ab_n, m), adev(bc_n, m), adev(ca_n, m))
gcov  = groslambert(ab_n, bc_n, ca_n, m)

[τ hat_n[1].dev gcov[1].dev σ₁[1] ./ sqrt.(τ)][1:6, :]

# Counter noise more than doubles the three-cornered hat estimate at 1 s,
# whereas the Groslambert covariance remains within roughly 10% of the
# true clock deviation:

plot([hat_n[1], gcov[1]]; label = ["hat" "covariance"], legend = :bottomleft)
plot!(τ, σ₁[1] ./ sqrt.(τ); ls = :dash, color = :gray, label = "clock A, true")

# When instrument noise is absent, the three difference records sum to
# zero identically, so both estimators produce the exact same value:

groslambert(ab, bc, ca, m)[1].dev ≈ hat[1].dev

# Both methods require simultaneous measurements. As noted in SP1065 and
# Groslambert et al., non-simultaneous comparisons can produce biased or
# negative variance estimates
# ([Groslambert et al. (1981), Eqs. (4) to (6)](@cite groslambert-1981-crosscorrelations)).
#
# ## A clock that is not resolved
#
# By default, both functions compute a ``χ^2`` confidence interval from
# the EDF of the separated variance. This approximation is valid when a
# clock dominates its pairwise measurements, but it becomes overly narrow
# when a quieter clock is no longer resolved, and no interval is returned
# below 1 EDF. For three clocks, passing `interval = :klts` to
# `groslambert` selects the KLTS interval of
# [Lantz et al. (2019)](@cite lantz-2019-klts) instead. When the data
# cannot rule out a noiseless clock, the lower bound drops to 0 and the
# upper bound serves as an upper limit. For the quiet clock from
# [Where the hat fails](@ref) at 95% confidence, the columns below list
# ``τ``, the lower and upper bounds, and the true deviation:

klts = groslambert(qb, bc, cq, m; interval = :klts, confidence = 0.95)[1]
[τ ci_lower(klts) ci_upper(klts) 0.3e-12 ./ sqrt.(τ)]

# From 8 s onward, the data establish only an upper bound. At 2 s, the
# interval excludes the true value; see the [`groslambert`](@ref)
# docstring for simulated coverage comparisons of both interval methods.
#
# ## More than three clocks
#
# For ``N`` clocks, pass an upper-triangular matrix of pairwise results to
# [`ncornered_hat`](@ref) or pairwise records to [`groslambert`](@ref);
# only one entry per clock pair is needed
# ([SP1065 §10.14, Eqs. (71) and (72)](@cite riley-2008-sp1065)). Adding a
# fourth clock alongside the first three gives:

x = [a, b, c, clock(1.3e-12, 5)]
pairs = Matrix{StabilityResult}(undef, 4, 4)
for i in 1:4, j in i+1:4
    pairs[i, j] = adev(PhaseData(x[i] .- x[j], τ₀), m)
end
hat4 = ncornered_hat(pairs)

[τ hat[1].edf hat4[1].edf][end-3:end, :]

# The columns list ``τ``, the EDF of clock A from three clocks, and its
# EDF from four clocks. Adding the fourth clock contributes three extra
# comparisons, increasing the EDF at long averaging times where it is
# lowest.
#
# ## Clocks read against one reference
#
# Multi-channel counters typically measure each clock against a single
# common reference rather than in direct pairs. [`ClockComparisons`](@ref)
# stores these common-reference measurements, and both `ncornered_hat` and
# `groslambert` accept it directly by differencing each pair to cancel the
# reference and treating the reference itself as the final clock. Measuring
# clocks B and C against A reproduces the three-clock system from the
# first section:

cc = ClockComparisons([b .- a c .- a], τ₀; names = ["B", "C"], reference = "A")

ncornered_hat(cc, m)[3].dev ≈ hat[1].dev

# The CLI command [`sigmatau hat`](../reference/cli.md#hat) performs the
# same separation directly from file columns.
#
# ## Which to use
#
# | Available data | Recommended method |
# |:---|:---|
# | Clocks measured against one reference | Either function on a [`ClockComparisons`](@ref) |
# | Pairwise stability deviations | [`ncornered_hat`](@ref) |
# | Simultaneous pairwise records | [`groslambert`](@ref) (rejects uncorrelated instrument noise) |
# | Three records with a potentially unresolved clock | [`groslambert`](@ref) with `interval = :klts` |
# | Two measurements of a single clock | [`cross_adev`](@ref) ([Two-channel measurements](../guide/cross.md)) |
