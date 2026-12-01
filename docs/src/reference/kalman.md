# Kalman filter

[`kalman_filter`](@ref) estimates the phase and the frequency of one clock
from its phase record, and the frequency drift where the model has a drift
state. It runs on a [`ClockModel`](@ref), whose states and noise levels
[The clock model](../explanation/clock_model.md) derives. The same filter
is the predictor of the [holdover test](holdover.md) and the estimator of
the [steering loop](steering.md), and the Kalman
[time scales](ensemble.md) run one over several clocks.

## From a record to a filter

A fit of the noise gives the model, and the model gives the filter.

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

The model keeps the flicker FM that the fit found, as Markov states over
the averaging times at which it matters ([Flicker states](@ref)).

```@example kalman
kf = kalman_filter(p, m)
kf.x[end, 1:2]                  # phase (s) and frequency at the last sample
```

Each row of `kf.x` is the state at one sample, and `kf.P[:, :, k]` is its
covariance at sample ``k``. A `NaN` sample is a gap, which the filter
predicts across without an update. By default the filter fits a line to
the first 16 finite readings, or fewer if necessary. With a drift state it
fits a parabola.

[`kalman_smooth`](@ref) runs back over the result, so that every estimate
uses the readings after it as well as those before. That suits a record
analyzed afterwards. The filter alone gives what a clock running in real
time can know.

```@example kalman
ks = kalman_smooth(kf)
# 1σ of the phase at sample 8000, smoothed over filtered
sqrt(ks.P[1, 1, 8000] / kf.P[1, 1, 8000])
```

## Kalman recursion

Each sample is a reading ``z_k = h^{\mathsf T} X_k + v_k`` of the state
``X_k`` of [`ClockModel`](@ref): the phase, plus the Markov phase states of
a model with flicker PM, plus white noise ``v_k`` of variance ``R``. From
one sample to the next the state moves by ``Φ``
([`state_transition`](@ref)) and gathers noise of covariance ``Q``
([`process_noise`](@ref)). The filter is the standard recursion
([Särkkä and Svensson (2023), Theorem 6.6](@cite sarkka-2023-bayesian-filtering)):

```math
\begin{aligned}
X^-_k &= Φ X_{k-1}, & P^-_k &= Φ P_{k-1} Φ^{\mathsf T} + Q, \\
ν_k &= z_k - h^{\mathsf T} X^-_k, & S_k &= h^{\mathsf T} P^-_k h + R, \\
K_k &= P^-_k h / S_k, & X_k &= X^-_k + K_k ν_k .
\end{aligned}
```

The covariance is updated in the Joseph form
([Stein (2003), Eq. (5.8)](@cite stein-2003-demystified)), which stays
symmetric and positive semidefinite under round-off:

```math
P_k = (I - K_k h^{\mathsf T})\, P^-_k\, (I - K_k h^{\mathsf T})^{\mathsf T}
      + R\, K_k K_k^{\mathsf T} .
```

## Testing the model

The record tests the model. Under the right model the innovations, each
reading less its prediction, are uncorrelated and have the variance that
the filter expects, and [`innovation_check`](@ref) tests both.

```@example kalman
innovation_check(kf)
```

`nis` is the mean square of the innovations over their expected variance,
and `acf` is their lag-1 autocorrelation. Here both are inside their
intervals. With `flicker = false` the model of the same fit leaves the
flicker FM out and fails:

```@example kalman
m0 = clock_model(fit; flicker = false)
innovation_check(kalman_filter(p, m0))
```

An `nis` above its interval says that the model has too little noise. On a
long record the intervals are narrow, and the test also fails models that
predict well ([What the states buy](@ref)). The holdover test asks the
more direct question, whether the prediction errors are as large as the
filter claims. [`holdover`](@ref) with a model predicts from many points of
the record and returns the RMS error beside the claim:

```@example kalman
tau = [10, 100, 1000]
a, b = holdover(p, m; tau), holdover(p, m0; tau)
[a.rms ./ a.claimed  b.rms ./ b.claimed]    # with the states, and without
```

With the states the errors are those claimed. Without them the filter
claims too little, and more so the longer the prediction.

## Prediction

[`holdover_error`](@ref) carries the last estimate forward and returns the
standard deviation of the time error that the model gives after each
holdover time.

```@example kalman
holdover_error(kf, [60.0, 3600.0])    # after a minute and after an hour, in seconds
```

[`prediction_error`](@ref) measures the same thing inside the record: the
RMS difference between the readings and the predictions made a number of
samples earlier.

## Tuning in place of states

[`tune_q`](@ref) is a remedy that adds no states. It keeps a model of
white and random-walk FM and searches their two levels for the largest
likelihood of the innovations ([Tryon and Jones (1983), Eq. (5.1)](@cite tryon-1983-parameters)),
starting from a fit without flicker terms.

```@example kalman
m3 = clock_model(powerlaw_fit(p; alphas = [2, 0, -2]))
t = tune_q(p, m3)
c, d = holdover(p, t.model; tau), holdover(p, m3; tau)
# RMS error over that with the states: tuned, and as fitted
[c.rms ./ a.rms  d.rms ./ a.rms]
```

The tuned levels give the innovations the variance the filter claims, so the
error claimed one sample ahead is the error made (`t.converged` says
that the search ended within tolerance, `t.cost` is -2 ln L). Farther ahead
the covariance of the tuned filter, and with it [`holdover_error`](@ref),
is not to be relied on, and the predictions are those of a model that lacks
the flicker. In simulation they were 2 to 55 % worse than those of models
with flicker states, and the errors the tuned models claimed at 1000 and
10 000 s were too large, 2 to 8 times the errors made ([What the states buy](@ref)).

## Simulated clocks

[`simulate_clock`](@ref) draws a record from a model and returns the true
states behind it, so that an estimate can be compared with the truth. The
record follows the model exactly, Markov states included, which
[`noise_gen`](@ref) records of power-law noise do only approximately.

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
