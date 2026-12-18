# Kalman filter

[`kalman_filter`](@ref) estimates the phase and frequency of a clock from its
phase record, along with frequency drift when the [`ClockModel`](@ref)
includes a drift state. The states and noise levels of that model are derived
in [The clock model](../explanation/clock_model.md). The same filter serves as
the predictor for the [holdover test](holdover.md) and the estimator for the
[steering loop](steering.md), while the Kalman [time scales](ensemble.md) run
it across multiple clocks.

## From a record to a filter

Fitting the noise spectrum yields the clock model, which in turn configures
the filter.

```@example kalman
using SigmaTau, Random

# white FM of 1e-12 at 1 s on a flicker floor of 1e-13, read with 1 ps of white PM
h = Dict(2 => 8π^2 * 1e-24, 0 => 2e-24, -1 => 1e-26 / 2log(2))
p = noise_gen(PhaseData, 16_384, 1.0; h, rng = Xoshiro(1))
fit = powerlaw_fit(p)
```

```@example kalman
m = clock_model(fit)
```

The model retains any flicker FM identified by the fit as Markov states
spanning the averaging times where that noise is significant
([Flicker states](@ref)).

```@example kalman
kf = kalman_filter(p, m)
kf.x[end, 1:2]                  # phase (s) and frequency at the last sample
```

Each row of `kf.x` holds the state at one sample, and `kf.P[:, :, k]` holds
its covariance at sample ``k``. A `NaN` entry marks a gap, so the filter
predicts across it without a measurement update.

By default, the filter initializes by fitting a line to the first 16 finite
readings (or fewer if fewer are available). When the model includes a drift
state, it fits a parabola instead.

[`kalman_smooth`](@ref) runs a backward pass over the filtered output so that
every estimate incorporates future readings as well as past ones. Smoothing
is appropriate for post-processed records, whereas the forward filter alone
reflects only what is available in real time.

```@example kalman
ks = kalman_smooth(kf)
# 1σ of the phase at sample 8000, smoothed over filtered
sqrt(ks.P[1, 1, 8000] / kf.P[1, 1, 8000])
```

## Kalman recursion

Each sample is a reading ``z_k = h^{\mathsf T} X_k + v_k`` of the
[`ClockModel`](@ref) state ``X_k``, combining the phase, any Markov phase
states from flicker PM, and white measurement noise ``v_k`` of variance ``R``.
Between samples, the state advances via the transition matrix ``Φ``
([`state_transition`](@ref)) and accumulates process noise of covariance ``Q``
([`process_noise`](@ref)). The filter implements the standard Kalman recursion
([Särkkä and Svensson (2023), Theorem 6.6](@cite sarkka-2023-bayesian-filtering)):

```math
\begin{aligned}
X^-_k &= Φ X_{k-1}, & P^-_k &= Φ P_{k-1} Φ^{\mathsf T} + Q, \\
ν_k &= z_k - h^{\mathsf T} X^-_k, & S_k &= h^{\mathsf T} P^-_k h + R, \\
K_k &= P^-_k h / S_k, & X_k &= X^-_k + K_k ν_k .
\end{aligned}
```

The covariance is updated in Joseph form
([Stein (2003), Eq. (5.8)](@cite stein-2003-demystified)), which remains
symmetric and positive semidefinite under floating-point round-off:

```math
P_k = (I - K_k h^{\mathsf T})\, P^-_k\, (I - K_k h^{\mathsf T})^{\mathsf T}
      + R\, K_k K_k^{\mathsf T} .
```

## Testing the model

Under a well-specified model, the innovations (each reading minus its one-step
prediction) are uncorrelated and match the variance predicted by the filter.
[`innovation_check`](@ref) tests both properties against the record:

```@example kalman
innovation_check(kf)
```

`nis` is the mean square of the innovations divided by their expected variance,
and `acf` is their lag-1 autocorrelation; here, both fall within their expected
intervals. Setting `flicker = false` omits flicker FM from the model, causing
the check to fail:

```@example kalman
m0 = clock_model(fit; flicker = false)
innovation_check(kalman_filter(p, m0))
```

An `nis` above its upper bound indicates that the model underestimates the
clock noise. Because long records produce narrow confidence intervals, this
test can also reject models that still predict accurately
([What the states buy](@ref)).

A more direct check is whether multi-step prediction errors match the
filter's predicted uncertainty. Calling [`holdover`](@ref) with a model
evaluates predictions from many starting points across the record and lists
the realized RMS error beside the claimed standard deviation:

```@example kalman
tau = [10, 100, 1000]
a, b = holdover(p, m; tau), holdover(p, m0; tau)
[a.rms ./ a.claimed  b.rms ./ b.claimed]    # with the states, and without
```

With the Markov states included, the realized errors match the claimed
values. Without them, the filter understates the uncertainty, and the
discrepancy grows with the prediction horizon.

## Prediction

[`holdover_error`](@ref) propagates the final state covariance forward and
returns the model's predicted standard deviation of the time error at each
holdover time.

```@example kalman
holdover_error(kf, [60.0, 3600.0])    # after a minute and after an hour, in seconds
```

[`prediction_error`](@ref) measures the realized equivalent inside the record:
the RMS difference between each reading and the prediction made a fixed number
of samples earlier.

## Tuning in place of states

[`tune_q`](@ref) avoids adding Markov states by keeping only white FM and
random-walk FM, then optimizing those two diffusion levels to maximize the
innovation likelihood
([Tryon and Jones (1983), Eq. (5.1)](@cite tryon-1983-parameters)) from a
flicker-free fit.

```@example kalman
m3 = clock_model(powerlaw_fit(p; alphas = [2, 0, -2]))
t = tune_q(p, m3)
c, d = holdover(p, t.model; tau), holdover(p, m3; tau)
# RMS error over that with the states: tuned, and as fitted
[c.rms ./ a.rms  d.rms ./ a.rms]
```

Because the tuned levels match the one-step innovation variance, the
one-sample-ahead claimed error matches the realized error (`t.converged`
indicates whether the search ended within tolerance, and `t.cost` is -2 ln L).
At longer horizons, however, the tuned covariance and [`holdover_error`](@ref)
are unreliable, because the predictions still come from a model that omits
flicker noise.

In simulation, tuned models produced holdover predictions 2 % to 55 % worse
than models with flicker states. Moreover, the errors claimed by the tuned
models at 1000 s and 10 000 s overestimated the realized errors by a factor of
2 to 8 ([What the states buy](@ref)).

## Simulated clocks

[`simulate_clock`](@ref) generates a phase record from a [`ClockModel`](@ref)
and returns the underlying true states for direct comparison with filter
estimates. The simulated record obeys the state-space model exactly, including
Markov states, whereas power-law records from [`noise_gen`](@ref) approximate
them.

```@example kalman
truth_model = ClockModel(; tau0 = 1.0, R = 1e-22, q1 = 1e-24, q2 = 1e-30)
q, X = simulate_clock(truth_model, 4096; rng = Xoshiro(2))
kq = kalman_filter(q, truth_model)
err = kq.x[1001:end, 1] .- X[1001:end, 1]
# RMS phase error over the filter's 1σ
sqrt(sum(abs2, err) / length(err)) / sqrt(kq.P[1, 1, end])
```

```@docs
kalman_filter
KalmanResult
kalman_smooth
innovation_check
prediction_error
holdover_error
tune_q
simulate_clock
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> p = PhaseData(2e-9 .* (0:199), 1.0);    # a clock that gains 2 ns each second

julia> m = ClockModel(; tau0 = 1.0, R = 1e-20, q1 = 1e-22, q2 = 1e-26);

julia> kf = kalman_filter(p, m)
KalmanResult, 200 samples, 2 states

julia> kf.x[end, 2] ≈ 2e-9
true
```

```jldoctest
julia> using SigmaTau

julia> m = ClockModel(; tau0 = 1.0, R = 1e-20, q1 = 1e-22, q2 = 1e-26);

julia> kf = kalman_filter(PhaseData(zeros(200), 1.0), m);

julia> ks = kalman_smooth(kf)
Smoothed KalmanResult, 200 samples, 2 states

julia> ks.P[1, 1, 100] < kf.P[1, 1, 100]    # the later samples add information
true

julia> round.(holdover_error(kf, [10.0, 100.0, 1000.0]); sigdigits = 3)
3-element Vector{Float64}:
 4.82e-11
 1.63e-10
 2.12e-9
```
