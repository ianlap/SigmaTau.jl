# # From one clock to a time scale
#
# While a stability curve characterizes the noise spectrum of a clock, the
# same noise parameters expressed as a state-space model allow a Kalman
# filter to track the clock, predict its phase during holdover, and weight
# it within an ensemble. This tutorial takes a simulated clock from a
# phase record through a power-law fit, a [`ClockModel`](@ref), Kalman
# filtering, and holdover validation, then builds a time scale from four
# clocks. Because all data are simulated, each estimate can be compared
# directly against the true state.

using SigmaTau
using Random

# ## A day of one clock
#
# Simulate a one-day record sampled at 1 s intervals against a reference
# with 1 ps of white PM measurement noise. The clock has WFM noise of
# ``10^{-12}`` at 1 s, a flicker FM floor of ``10^{-13}``, and RWFM noise
# that dominates near 1000 s. [`simulate_clock`](@ref) generates both the
# noisy phase record and the underlying state trajectories, including the
# true clock phase:

τ₀ = 1.0
N  = 86_400
truth = ClockModel(; tau0 = τ₀, R = 1e-24, q1 = 1e-24, q2 = 3e-29,
                   flicker_fm = 1e-26 / 2log(2), tau_max = N)
p, x = simulate_clock(truth, N; rng = Xoshiro(1))
nothing #hide

# [`powerlaw_fit`](@ref) estimates the five power-law noise coefficients
# ``h_α`` from the modified Hadamard deviation of the record:

fit = powerlaw_fit(p)

#-

using Plots

r = mhdev(p)
plot(r; label = "measured")
plot!(r.tau, powerlaw_sigma(fit, r.tau; deviation = :mhdev); label = "fit",
      ls = :dash, color = :black, legend = :bottomleft)

# ## From the fit to a state model
#
# [`clock_model`](@ref) converts the fitted power-law levels into
# state-space noise parameters: white PM maps to the measurement variance
# `R`, while WFM and RWFM map to the process noise levels `q1` and `q2`
# driving phase and frequency ([Noise levels](@ref)). Because flicker
# noise has no exact finite-dimensional state representation, flicker FM
# is approximated by a small bank of Markov states added to the frequency
# ([Flicker states](@ref)); setting `flicker = false` omits those states.

model = clock_model(fit)

# The fit also estimates a small flicker PM level even though the
# simulated clock contains none. Since flicker PM never reaches a quarter
# of the total Allan variance, `clock_model` allocates no states for it.
# The matrix below compares the fitted model parameters against the true
# simulation parameters:

[model.R           truth.R
 model.q1          truth.q1
 model.flicker_fm  truth.flicker_fm
 model.q2          truth.q2]

# All four fitted parameters lie within 13% of the true values.

# ## The filter
#
# [`kalman_filter`](@ref) estimates the clock phase and frequency at each
# sample:

kf = kalman_filter(p, model)
nothing #hide

# Because each raw reading equals the true clock phase plus measurement
# noise, the simulation enables direct comparison of the raw measurement
# error against the filtered state error. The columns list the RMS error
# of the raw readings, the RMS error of the Kalman estimate, and the
# filter's reported phase standard deviation, in seconds:

rms(v) = sqrt(sum(abs2, v) / length(v))
k = 1001:N
[rms(p.x[k] .- x[k, 1])  rms(kf.x[k, 1] .- x[k, 1])  sqrt(kf.P[1, 1, end])]

# The filtered estimate improves on the raw measurements, and its actual
# RMS error matches the standard deviation reported by the filter.
#
# ## Holdover
#
# On measured hardware records, the true phase is unknown, so the model
# must be validated directly against the data. [`holdover`](@ref) tests
# prediction accuracy by propagating the state forward without updates
# from each sample past the first quarter of the record and comparing
# against subsequent readings ([Holdover](../reference/holdover.md)).
# Passing `limit` also computes the holdover duration before the predicted
# error exceeds 1 ns:

tau = [10, 100, 1000, 10_000]
h = holdover(p, model; tau, limit = 1e-9)

# Here `rms` is the empirical holdover error and `claimed` is the
# filter's predicted standard deviation. The columns list the holdover
# duration and the `rms / claimed` ratio for the full model and for the
# model with flicker FM states omitted:

h0 = holdover(p, clock_model(fit; flicker = false); tau)
[tau  h.rms ./ h.claimed  h0.rms ./ h0.claimed]

# With flicker states included, the empirical error matches the filter's
# predicted uncertainty within 4%. Without them, the actual error is
# similar, but the filter underpredicts its uncertainty by up to a factor
# of 1.5.
#
# [`innovation_check`](@ref) evaluates the filter's one-step prediction
# residuals instead. Because it is a stricter statistical test on a record
# of this length, both models fail it; the full model fails because its
# innovation variance is 3% higher than expected
# ([Testing the model](@ref)).
#
# ## Four clocks
#
# Next, simulate four clocks with WFM and RWFM noise, where each clock has
# twice the amplitude noise of the preceding one.
# [`simulate_ensemble`](@ref) samples all four against a common reference;
# setting `reference = 0` provides an ideal reference so that the
# stability of each clock and of the combined time scale appears directly:

clocks = [ClockModel(; tau0 = τ₀, q1 = 1e-24 * 4.0^i, q2 = 1e-30 * 4.0^i)
          for i in 0:3]
cc, _ = simulate_ensemble(clocks, N; reference = 0, rng = Xoshiro(2))
cc

# A time scale forms a weighted average of its member clocks. Equal
# weighting (`:ewfa`) allows the noisiest clock to dominate the scale,
# whereas AT1 estimates each clock's prediction error from the data and
# weights by its inverse
# ([Weiss and Weissert (1991), Eqs. (1)–(10)](@cite weiss-weissert-1991-at2)):

ewfa = timescale(cc; algorithm = :ewfa)
at1  = timescale(cc; algorithm = :at1)

# The Kalman time scale (`:greenhall`) derives its weights from state-space
# clock models ([Greenhall (2003), §4.2](@cite greenhall-2003-jones-tryon)).
# For a measured ensemble, [`clock_models`](@ref) fits these models
# directly from the pairwise comparisons. The ratios below compare the
# fitted RWFM levels against the true simulation values:

fitted = clock_models(cc)
round.([c.q2 for c in fitted] ./ [c.q2 for c in clocks]; sigdigits = 2)

#-

kalman = timescale(cc; algorithm = :greenhall, models = fitted)
nothing #hide

# [`timescale_phase`](@ref) returns the reference offset relative to the
# time scale, which equals the time-scale error when the reference is
# ideal. The columns list ``τ`` alongside the Allan deviation of the best
# clock, the equal-weight scale, AT1, and the Kalman scale:

m = [1, 10, 100, 1000, 10_000]
σ(scale) = adev(timescale_phase(scale), m; ci = false).dev
[m  adev(cc[1], m; ci = false).dev  σ(ewfa)  σ(at1)  σ(kalman)]

# Here, AT1 outperforms the best individual clock at every ``τ``. The
# Kalman scale matches AT1 up to 100 s, then degrades relative to the best
# clock from 1000 s onward because a single day of data does not reveal
# enough of the RWFM noise to fit `q2` accurately, as shown by the ratios
# above ([Fitted models](@ref)).

m = 2 .^ (0:14)
plot(adev(cc[1], m); label = "best clock", color = :gray)
plot!(adev(timescale_phase(ewfa), m); label = "equal weights")
plot!(adev(timescale_phase(at1), m); label = "AT1")
plot!(adev(timescale_phase(kalman), m); label = "Kalman, fitted models",
      legend = :bottomleft)

# In a physical laboratory setup where the reference is a real clock or
# frequency standard, `timescale_phase` returns that reference relative to
# the ensemble scale.
#
# ## Where next
#
# | Topic | Reference |
# |:---|:---|
# | Model states and noise levels | [The clock model](../explanation/clock_model.md) |
# | Kalman filter, smoother, and tuning | [Kalman filter](../reference/kalman.md) |
# | Least-squares and model-based holdover | [Holdover](../reference/holdover.md) |
# | Time-scale comparison, steps, and missing readings | [Clock ensembles](../reference/ensemble.md) |
# | Steering a clock onto a reference | [Steering](../reference/steering.md) |
#
# Both `sigmatau holdover --kalman` and `sigmatau timescale` run these
# workflows from the [CLI](../reference/cli.md), and the Explorer
# provides them on the **Holdover** and **Ensemble** pages.
