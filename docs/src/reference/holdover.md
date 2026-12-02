# Holdover

When a clock loses its reference, it runs freely using the frequency (and
optional drift) estimated before the outage. [`holdover`](@ref) evaluates
holdover accuracy across a phase record by estimating the frequency over a
training stretch, and the drift as well when `drift = true`, then projecting
from the final reading of that stretch at time ``t`` and comparing against the
subsequent record:

```math
e(τ) = x(t + τ) - x(t) - \hat{y}\,τ - \tfrac{1}{2} \hat{D}\,τ^2 .
```

This residual is the time interval error ``x(t + τ) - x(t)`` defined in
[ITU-T G.810, clause 4.5.14](@cite ITU-G810), minus the estimated frequency
and drift terms. Every valid sample serves as a starting point, following the
sliding test of [Delporte et al. (2000)](@cite delporte-2000-extrapolation), so
the statistics at each holdover time draw on the entire record.

```@example holdover
using SigmaTau, Random

# white FM of 1e-11 at 1 s that gives way to random-walk FM near 400 s
p = noise_gen(PhaseData, 65_536, 1.0; h = Dict(0 => 2e-22, -2 => 1e-28),
              rng = Xoshiro(1))
h = holdover(p; train = 512, tau = [16, 64, 256, 1024], limit = 1e-9)
```

The output columns list the holdover time, the RMS error, the 95 % quantile
error, the largest error, and the number of trials. When `limit` is provided,
the line above the table reports the holdover time at which the 95 % column
reaches that threshold.

## The training stretch

This mode requires no clock model because the frequency is estimated directly
as the slope of a least-squares line over the training stretch. For white FM
of level ``q_1`` and random-walk FM of level ``q_2`` ([Noise levels](@ref))
fitted over ``T`` seconds, the variance of the holdover error is

```math
σ_e^2(τ) = q_1 τ \left(1 + \frac{6τ}{5T}\right)
         + q_2 \left(\frac{τ^3}{3} + \frac{13\,T τ^2}{35}\right) .
```

Within each bracket, the first term gives the clock noise accumulated over
``τ``, while the second term gives the error from estimating the frequency over
a finite stretch. The first terms, ``q_1 τ`` and ``q_2 τ^3/3``, equal
``τ^2 σ_y^2(τ)``, which is the mean square error of an optimal predictor on
each noise type ([Allan (1987), Table III](@cite allan-1987-prediction)).

The second terms impose a trade-off on the training duration: a longer
stretch averages down white FM, whereas random-walk FM causes the true
frequency to wander over that span. Balancing both terms yields an optimal
`train` duration of ``\sqrt{42 q_1 / 13 q_2}``, about 400 s for this clock.

```@example holdover
q1, q2 = 1e-22, 2π^2 * 1e-28              # h₀/2 and 2π²h₋₂
σe(τ, T) = sqrt(q1 * τ * (1 + 6τ / 5T) + q2 * (τ^3 / 3 + 13T * τ^2 / 35))
T = [64, 128, 256, 512, 1024, 4096]
# the stretch, the RMS error measured 256 s on, and the form
[T  [holdover(p; train, tau = [256]).rms[1] for train in T]  σe.(256, T)]
```

This expression assumes a continuous fit over the stretch. With 64 samples, it
matches discrete white FM within 0.1 % and random-walk FM within 2 %; with
1024 samples, it agrees within 0.2 % on both.

Individual realizations vary around the theoretical curve. Across 1000
simulated records with these parameters, the median measured RMS stayed within
0.5 % of the formula for stretches up to 1024 samples and 1.5 % below it at
4096 samples, while the mean square agreed within 1 % at every stretch; 80 % of
records fell within 3 % at 64 samples and within 15 % at 4096 samples.

Setting `drift = true` fits a parabola to estimate frequency drift as well.
Under a linear fit, an unmodeled drift ``D`` leaves a systematic mean error of
``\tfrac{1}{2} D τ (τ + T)``, which appears in the `mean` field of the result.

Estimating a third polynomial coefficient increases sensitivity to noise. For a
clock without drift and a 256-sample training stretch, the ratio of the
parabolic RMS error to the linear RMS error is:

| Noise | ``τ = T/16`` | ``T/4`` | ``T`` | ``4T`` |
|:---|---:|---:|---:|---:|
| white FM | 1.13 | 1.51 | 2.96 | 8.65 |
| flicker FM | 1.11 | 1.31 | 2.07 | 4.81 |
| random-walk FM | 0.82 | 0.92 | 1.27 | 2.18 |

On random-walk FM, the parabolic fit outperforms the linear fit when the
holdover duration is shorter than two-fifths of the training stretch.

With `anchor = false`, each prediction starts from the fitted value at ``t``
rather than the last reading, matching the extrapolated polynomial analyzed
by Delporte et al. This option averages down white PM in the readings, but on
random-walk FM it introduces the fit residual at ``t`` as an initial phase
offset.

## Predicted from a noise model

Calling [`holdover`](@ref) directly on a noise model computes the expected
holdover error for that noise process. The input can be a [`PowerLawFit`](@ref),
a [`NoiseFit`](@ref), a [`ClockModel`](@ref), or a `Dict` of the power-law
levels ``h_α``, such as those from a datasheet.

```@example holdover
fit = powerlaw_fit(p)
pred = holdover(fit; train = 512, tau = [16, 64, 256, 1024], limit = 1e-9)
```

The columns following the 95 % error break down the contribution of each noise
type as a standard deviation. For this record, the ratios of measured RMS error
to predicted standard deviation are:

```@example holdover
h.rms ./ pred.sigma
```

Because the holdover error is a weighted sum of phase samples, its variance
follows directly from the spectrum of the sampled record integrated by
[`powerlaw_sigma`](@ref). Flicker noise is therefore evaluated without
approximation, with no state model standing in for it.

The comparison tables on this page are computed from these analytical
predictions. For a long stretch with `anchor = false`, they agree within 0.2 %
at 4096 samples with the closed-form expressions of
[Delporte et al. (2000), Eqs. (11)–(13) and (17)–(19)](@cite delporte-2000-extrapolation)
for a parabola and a line on white, flicker, and random-walk FM. The
prediction models random noise only; any unmodeled drift under a linear fit
adds its deterministic mean error.

## With a Kalman filter as the predictor

Passing both a record and a [`ClockModel`](@ref) runs the holdover test using
the [Kalman filter](kalman.md) as the predictor. After a single pass over the
record, the filter propagates its state estimate ``τ`` ahead from every sample
past the first `train` seconds without further updates and compares the
prediction against the reading at that future time.

```@example holdover
m = clock_model(fit)
k = holdover(p, m; tau = [16, 64, 256, 1024])
```

`claimed` is the standard deviation predicted by the filter itself, equal to
[`holdover_error`](@ref) combined with the noise of the target reading.
Placing `rms` and `claimed` side by side tests whether the model captures the
clock noise at each holdover horizon: an `rms` well above `claimed` indicates
that the model underestimates noise at that ``τ``.

A [`ClockModel`](@ref) built from a fit retains flicker FM as Markov states
wherever it accounts for at least a quarter of the model's Allan variance
([Where the states sit](@ref)). Because this simulated clock has no true
flicker FM and the fit finds too little for a state, `m` has only two states.
Setting `flicker = false` omits those states unconditionally; in simulation,
the filter for a clock on its flicker floor understated the realized error by
a factor of 1.4 to 9.1 ([What the states buy](@ref)).

Both `sigmatau holdover --kalman` and the Explorer fit the clock model solely
to the initial training stretch. Consequently, the noise levels are not learned
from the later readings used to score the predictions.

Given the true model, the filter's prediction is the conditional mean of the
phase, which minimizes mean square error among all predictors
([Särkkä and Svensson (2023), §2.4 and Theorem 6.6](@cite sarkka-2023-bayesian-filtering)).
A least-squares line approaches this bound only near its optimal stretch and
falls behind away from it. For a clock of white and random-walk FM across
holdover times from 0.1 to 6 times the optimal stretch, the ratio of the
line's standard deviation to the filter's is:

| Stretch, over the best | 1/4 | 1/2 | 1 | 2 | 4 | 16 |
|:---|:---|:---|:---|:---|:---|:---|
| line over filter | 1.12 to 1.35 | 1.04 to 1.14 | 1.02 to 1.07 | 1.04 to 1.14 | 1.12 to 1.35 | 1.53 to 2.33 |

Measured RMS errors from simulated records of that clock matched these ratios
within 5 %.

!!! note "At the longest holdover times"
    The ratio of `rms` to `claimed` is least certain at the longest
    holdover times because `rms` rests on fewer independent trials while
    `claimed` depends on how well one training stretch resolves slow noise.
    Across 2000 simulated records of 8192 samples for each clock, using the
    first quarter as the training stretch, the ratio at 2048 s fell within
    these bounds in four records out of five:

    | Clock | With the true model | With the model fitted to the stretch |
    |:---|:---|:---|
    | white FM | 0.58 to 1.5 | 0.31 to 1.3 |
    | white FM, random-walk FM from 390 s | 0.59 to 1.4 | 0.51 to 8.1 |

    At ``τ_0``, the ratio with the fitted model was 0.98 to 1.04. On white FM
    alone, the fit detected spurious flicker or random-walk FM in 57 % of the
    records, giving a median claim 1.5 times that of the true model. On the
    second clock, the fit found less than 1 % of the random-walk FM in 64 % of
    the records, giving a median claim half that of the true model; a ratio
    well above 1 at long ``τ`` therefore indicates that the training stretch
    was too short to capture the slow noise.

    Because the stretch fit spans averaging times up to one-eighth to
    one-quarter of the stretch (256 s here), claims past that range
    extrapolate the model. On those same records, the fitted model's claim
    over that of the true model was 0.97 to 1.8 at 256 s and 0.97 to 6.2 at
    2048 s on white FM, and 0.63 to 1.4 and 0.20 to 1.7 on the second clock
    (standard errors of 3.5 % or less). `sigmatau holdover --kalman` reports
    that upper fit limit as `fit_tau_max`, and the Explorer draws the claimed
    curve as dotted past it.

## Holdover and the time deviation

The time variance measures the mean square of a closely related prediction
error. With ``\bar{x}`` denoting the phase averaged over ``τ``, the definitions
of ``\mathrm{Mod}\,σ_y(τ)`` and ``σ_x(τ)``
([IEEE Std 1139-2022, Eqs. (A.26) and (A.29)](@cite ieee1139-2022-definitions))
give

```math
σ_x^2(τ) = \tfrac{1}{6} \left\langle \left( \bar{x}(t + 2τ) - 2\,\bar{x}(t + τ)
           + \bar{x}(t) \right)^2 \right\rangle ,
```

where the expression inside the expectation is the next ``τ``-average minus the
line through the two preceding averages. Thus, ``\sqrt{6}`` [`tdev`](@ref)
equals the RMS error of a holdover predictor that estimates frequency from two
``τ``-averages and predicts the third. The third difference acts identically on
three averages with a parabolic fit (estimating drift): its mean square is
``6τ^2\,\mathrm{Mod}\,σ_H^2(τ)``, making that holdover error ``\sqrt{20}``
[`htdev`](@ref), as shown in [The Hadamard time deviation](@ref).

Passing `grow = k` instead of `train` sets each training stretch to ``k``
times the holdover time, so longer predictions are trained over
proportionally longer stretches:

```@example holdover
g = holdover(p; grow = 2)                 # a line over 2τ, then τ ahead
mτ = Int.(g.tau ./ p.tau0)
[g.tau  g.rms ./ (sqrt(6) .* tdev(p, mτ; ci = false).dev)]
```

The two quantities differ in how they treat readings: TDEV averages phase over
``τ``, whereas the holdover test compares a single future reading against a
least-squares fit. At ``τ = τ_0``, an average reduces to a single reading and
the two values are equal; above ``τ_0``, the ratio depends on the noise type,
settling within a few octaves on FM noise while continuing to rise on PM noise:

| Noise | Line over ``2τ``, over ``\sqrt{6}`` TDEV | Parabola over ``3τ``, over ``\sqrt{20}`` HTDEV |
|:---|:---|:---|
| white FM | ``\sqrt{8/5}`` = 1.26 | 1.22 |
| flicker FM | 1.31 | 1.31 |
| random-walk FM | ``\sqrt{452/231}`` = 1.40 | 1.42 |
| flicker PM | 1.3 at ``4τ_0``, 1.9 at ``4096τ_0`` | 1.1 at ``4τ_0``, 1.4 at ``4096τ_0`` |
| white PM | ``\sqrt{τ/3τ_0}`` | ``\sqrt{τ/10τ_0}`` |

The simulated record above transitions from the white FM ratio toward the
random-walk FM ratio as random-walk noise takes over. On FM noise, the
holdover error runs parallel to the scaled time deviation at 1.2 to 1.4 times
its value, so reading a scaled time deviation as a holdover error understates
the error of a least-squares fit by that factor. On white PM, block averaging
smooths noise that a single target reading does not, causing the two curves to
diverge; with a fixed `train` length, this relation disappears because the
stretch no longer scales with ``τ``.

```@docs
holdover
HoldoverResult
HoldoverPrediction
```
