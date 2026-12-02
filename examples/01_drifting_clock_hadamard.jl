# # A drifting clock and the Hadamard family
#
# Most frequency sources exhibit frequency drift
# ([SP1065 §5.19](@cite riley-2008-sp1065)). On a stability plot, linear
# frequency drift obscures the underlying clock noise at long averaging
# times because the drift variance grows faster than the noise variance.
# This tutorial simulates a drifting clock and recovers its noise in two
# ways: first with the Hadamard deviation, which rejects linear frequency
# drift directly, and second by removing the drift before computing the
# Allan deviation. The final sections examine the time error of the clock
# and the use of total estimators on a short record.

using SigmaTau
using Random

# ## One day of a drifting clock
#
# The simulated clock has white FM (WFM) noise of ``σ_y = 10^{-11}`` at
# 1 s and a linear frequency drift of ``2 × 10^{-10}`` per day, sampled
# every second for one day. [`noise_gen`](@ref) generates the noise
# component. Because deterministic drift is not stochastic noise, it is
# added directly to the fractional frequency as ``Dt``.

τ₀ = 1.0                    # sample interval, in seconds
N  = 86_400                 # one day
σ₁ = 1.0e-11                # white FM: σ_y at 1 s
D  = 2.0e-10 / 86_400       # drift, per second

wfm   = noise_gen(FrequencyData, N, τ₀; sigma1 = Dict(0 => σ₁), rng = Xoshiro(1))
clock = FrequencyData(wfm.y .+ D .* τ₀ .* (0:N-1), τ₀)

# Each estimator below is evaluated at the same octave averaging factors from
# 1 s to 8192 s so that the resulting curves align point for point.

m = 2 .^ (0:13)
τ = m .* τ₀
nothing #hide

# ## The drift in the Allan deviation
#
# The phase of a clock with linear frequency drift ``D`` grows as
# ``Dt^2/2``. Because the Allan variance relies on the second difference of
# phase over ``τ``, which equals ``Dτ^2`` for this term, the drift adds
#
# ```math
# σ_{y,\mathrm{drift}}^2(τ) = \frac{D^2τ^2}{2}
# ```
#
# to the noise variance. The drift deviation scales as ``τ`` whereas WFM
# noise scales as ``τ^{-1/2}``, so the two contributions intersect at an
# averaging time of

σ_noise = σ₁ ./ sqrt.(τ)
σ_drift = D .* τ ./ sqrt(2)
τ_cross = (sqrt(2) * σ₁ / D)^(2/3)      # in seconds

# Beyond this crossover, the Allan deviation reflects the drift rather than
# the WFM noise:

using Plots

r_adev = adev(clock, m)

plot(r_adev; label = "ADEV", legend = :bottomleft)
plot!(τ, σ_noise; ls = :dash, color = :gray, label = "white FM of the clock")
plot!(τ, σ_drift; ls = :dot, color = :gray, label = "drift, Dτ/√2")

# Because the curve rises at long averaging times, noise identification
# misclassifies the drift as random-walk FM (RWFM). The resulting
# confidence intervals at those averaging times therefore assume a noise
# process that is not actually present:

r_adev.noise_type[end-1:end]

# ## The Hadamard deviation
#
# [`hdev`](@ref) uses the third difference of phase rather than the second
# difference used by [`adev`](@ref). Because the third difference of the
# quadratic phase term ``Dt^2/2`` is zero, linear frequency drift
# contributes nothing to the Hadamard variance
# ([SP1065 §5.2.8](@cite riley-2008-sp1065)), and no prior drift removal is
# needed:

r_hdev = hdev(clock, m)

plot([r_adev, r_hdev]; label = ["ADEV" "HDEV"], legend = :bottomleft)
plot!(τ, σ_noise; ls = :dash, color = :gray, label = "white FM of the clock")

# The Hadamard deviation tracks the true WFM noise across the entire range
# of ``τ``. At short averaging times, both curves coincide because both
# estimators are normalized to match the standard variance for WFM noise
# ([SP1065 §5.2](@cite riley-2008-sp1065)).
#
# ## Removing the drift
#
# The alternative is the standard approach recommended in SP1065: estimate
# the drift, subtract it from the record, and compute the Allan deviation
# on the residual noise ([§5.19 and §11.2](@cite riley-2008-sp1065)).
# [`drift_fit`](@ref) performs a linear least-squares fit to the
# fractional frequency, which is the optimal drift estimator under WFM noise
# ([SP1065 §5.22](@cite riley-2008-sp1065)), and returns the drift rate per
# day along with its standard error:

drift = drift_fit(clock)
drift.rate, drift.rate_stderr        # per day; the drift put in was 2e-10

# [`detrend`](@ref) subtracts the fitted line, so the Allan deviation of
# the detrended record matches the Hadamard deviation of the raw record:

r_flat = adev(detrend(clock), m)

plot([r_flat, r_hdev]; label = ["ADEV, drift removed" "HDEV"], legend = :bottomleft)
plot!(τ, σ_noise; ls = :dash, color = :gray, label = "white FM of the clock")

# However, the two estimators differ in statistical confidence. At the same
# averaging time, the Hadamard deviation has fewer equivalent degrees of
# freedom (EDF) than the Allan deviation
# ([SP1065 §5.2](@cite riley-2008-sp1065)). The columns below list ``τ`` in
# seconds, the ADEV EDF after drift removal, and the HDEV EDF for the last
# three points:

[τ r_flat.edf r_hdev.edf][end-2:end, :]

# Removing the drift therefore yields narrower confidence intervals when
# a linear drift model fits the data. By contrast, [`hdev`](@ref) requires
# no drift model, which SP1065 notes is more convenient when comparing
# multiple sources with different drift rates
# ([§11.2](@cite riley-2008-sp1065)). See
# [Gaps, outliers and drift](../guide/preparing.md) for details on drift
# fitting and residual checks.
#
# ## Phase noise and time error
#
# Two related estimators preserve the drift rejection of the third phase
# difference. Like [`mdev`](@ref), [`mhdev`](@ref) averages phase over
# ``τ`` before differencing, which separates white PM from flicker PM;
# use it when phase noise dominates a drifting clock at short averaging
# times. [`htdev`](@ref) is the corresponding time deviation in seconds,
# analogous to [`tdev`](@ref) for `mdev`.
#
# Comparing `tdev` and `htdev` on this clock illustrates how frequency drift
# inflates the apparent time error. The columns list ``τ``, TDEV, and
# HTDEV in seconds:

r_tdev  = tdev(clock, m)
r_htdev = htdev(clock, m)

[τ r_tdev.dev r_htdev.dev][[1, 5, 9, 13], :]

# At 1 s and 16 s, the two values agree within roughly 10%. Beyond the
# crossover, TDEV rises due to the drift, whereas HTDEV continues to
# measure the time error of the WFM noise alone.
#
# ## A short record
#
# If the record ends after three hours, estimates at the longest averaging
# times rely on only a few independent differences, resulting in wide
# confidence intervals. A total estimator extends the record by reflection
# to increase the degrees of freedom at large ``τ``. [`htotdev`](@ref) is
# the total form of the Hadamard deviation and retains linear drift
# rejection ([SP1065 §5.2.14](@cite riley-2008-sp1065)).

short = FrequencyData(clock.y[1:10_800], τ₀)
m_long = [256, 512, 1024, 2048]

r_h  = hdev(short, m_long)
r_ht = htotdev(short, m_long)

[r_h.tau r_h.edf r_ht.edf]

# The columns list ``τ``, the HDEV EDF, and the HTOTDEV EDF. The gain in
# EDF increases toward the longest averaging times, narrowing the
# confidence intervals where data are scarcest:

plot([r_h, r_ht]; label = ["HDEV" "HTOTDEV"], legend = :bottomleft)
plot!(r_h.tau, σ₁ ./ sqrt.(r_h.tau); ls = :dash, color = :gray,
      label = "white FM of the clock")

# Total estimators introduce a noise-dependent bias, which `SigmaTau`
# identifies and removes automatically
# ([Bias correction](../explanation/bias.md)). For a short record of a
# drifting clock dominated by phase noise, [`mhtotdev`](@ref) provides the
# total form of `mhdev`
# ([MHTOTDEV bias and EDF](../explanation/mhtotdev.md)).
#
# ## Which to use
#
# | Condition | Recommended estimator |
# |:---|:---|
# | Linear frequency drift | [`hdev`](@ref) |
# | Drift with phase noise separation needed | [`mhdev`](@ref) |
# | Drift with time error output needed | [`htdev`](@ref) |
# | Drift on a short record at long ``τ`` | [`htotdev`](@ref), or [`mhtotdev`](@ref) with phase noise |
# | No drift, or drift already removed | Allan family (higher EDF at the same ``τ``) |
#
# See [Choosing an estimator](../guide/choosing.md) for additional
# estimator selection criteria.
