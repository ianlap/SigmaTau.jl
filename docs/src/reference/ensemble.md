# Clock ensembles

A time scale is a paper clock: a weighted average of several clocks at each
instant, maintained as the phase offset of each clock from that average. An
ensemble scale can achieve better stability than its best member clock and
continues uninterrupted when an individual clock drops out. [`timescale`](@ref)
constructs a time scale using any of six algorithms from clocks measured
against a common reference.

## Comparisons

All clocks are measured against one common reference at the same epochs,
either simultaneously by a multi-channel counter or sequentially by a switch.
[`ClockComparisons`](@ref) stores these readings with one column per clock.
[`simulate_ensemble`](@ref) generates a comparison dataset from a
[`ClockModel`](@ref) for each clock and returns the underlying true states so
that a scale can be evaluated against true time.

```@example ensemble
using SigmaTau, Random

# white FM of 1, 2 and 4 × 10⁻¹² at 1 s, each clock with random-walk FM
ms = [ClockModel(; tau0 = 1.0, q1 = q, q2 = 1e-6q) for q in (1e-24, 4e-24, 1.6e-23)]
cc, truth = simulate_ensemble(ms, 20_000; reference = 0, rng = Xoshiro(1))
cc
```

`cc[i]` gives the record of clock ``i`` against the reference, and `cc[i, j]`
gives the difference record of clock ``i`` against clock ``j``, in which the
reference noise cancels. Setting `reference = 0` uses an ideal noise-free
reference, which is available in simulation but not in laboratory
measurements.

```@docs
ClockComparisons
simulate_ensemble
clock_models
```

## Time scales

[`timescale`](@ref) returns the phase and frequency of each clock relative to
the scale, along with its weight at every sample. Three algorithms average
clock predictions and estimate weights or frequencies directly from the
comparisons:

- `:ewfa` assigns equal weight to every clock
  ([Kettering (2023), §3.1](@cite kettering-2023-clock-ensemble)).
- `:at1`, the NIST algorithm, weights each clock by the inverse of its mean
  squared prediction error
  ([Weiss and Weissert (1991), Eqs. (1)–(10)](@cite weiss-weissert-1991-at2)).
- `:at2` adds a variance state to each AT1 frequency estimate along with a
  detector for frequency steps (Eqs. (11)–(22) of the same paper).

Three algorithms run a Kalman filter over a [`ClockModel`](@ref) for each
clock:

- `:greenhall` reduces the filter covariance after each measurement update,
  yielding the weights that minimize each step variance of the scale
  ([Greenhall (2003)](@cite greenhall-2003-jones-tryon);
  [Greenhall (2006)](@cite greenhall-2006-measurement-noise)).
- `:jones_tryon` runs the same filter without covariance reduction
  ([Jones and Tryon (1983)](@cite jones-tryon-1983-estimating-time)).
- `:stein` filters the difference between each clock and a pivot clock,
  applying separate weight sets for phase, frequency, and aging
  ([Stein (2003)](@cite stein-2003-demystified)).

See [Time scale algorithms](@ref) for the full equations and initialization
rules.

```@example ensemble
r = timescale(cc; algorithm = :at1)
```

AT1 adapts its weights empirically from the record. In contrast, the reduced
Kalman scale derives weights from the clock models (here, the true models),
matching the inverse of the white FM levels:

```@example ensemble
g = timescale(cc; algorithm = :greenhall, models = ms)
round.(g.weights[end, :]; digits = 3)
```

[`timescale_phase`](@ref) extracts the reference relative to the scale as a
phase record. Against the ideal reference in this simulation, that series is
the time error of the scale, so its Allan deviation measures the stability of
the scale itself:

```@example ensemble
using Plots

m = 2 .^ (0:10)
σ(algorithm; kw...) = adev(timescale_phase(timescale(cc; algorithm, kw...)), m)
plot(adev(cc[1], m); label = "clock 1, the best", color = :gray)
plot!(σ(:ewfa); label = ":ewfa")
plot!(σ(:at1); label = ":at1")
plot!(σ(:greenhall; models = ms); label = ":greenhall", legend = :bottomleft)
```

Equal weighting lets the noisiest clock dominate, making `:ewfa` less stable
than the best single clock. Both weighted scales overlap here and outperform
every individual clock.

### The scales compared

For independent clocks, no fixed-weight average achieves a smaller Allan
variance at averaging time ``τ`` than ``1/\sum_i σ_i^{-2}(τ)``, which
corresponds to weighting clocks by their inverse Allan variances at ``τ``.
The tables below report the simulated Allan deviation of each scale divided
by that bound, using true models and noiseless readings. Dividing each scale
by the optimal fixed-weight average of the same realization removes sample
scatter from the ratio; the `:ewfa` and best-clock rows follow analytically
from the models.

When four clocks have both white FM and random-walk FM levels stepping by a
factor of 4 per clock, a single set of weights is optimal at every ``τ`` (400
simulated records of 32 768 samples; the last `:at1` entry has uncertainty
0.02):

| Scale | ``τ_0`` | ``16τ_0`` | ``256τ_0`` | ``4096τ_0`` |
|:---|---:|---:|---:|---:|
| `:greenhall`, `:stein`, `:jones_tryon` | 1.00 | 1.00 | 1.00 | 1.00 |
| `:at1` | 1.00 | 1.00 | 1.00 | 1.00 |
| `:ewfa` | 2.66 | 2.66 | 2.66 | 2.66 |
| best clock | 1.15 | 1.15 | 1.15 | 1.15 |

[Greenhall (2006), §7](@cite greenhall-2006-measurement-noise) examines three
clocks of white and random-walk FM with ``(q_1, q_2)`` = (4, 0.37),
(25, 0.031), and (4, 0.37) at ``τ_0 = 1``. Because the second clock is the
noisiest at short ``τ`` and the quietest at long ``τ``, the optimal weights
shift with averaging time. Without reading noise, matching
[Greenhall (2007), §3](@cite greenhall-2007-measurement-noise-corrections)
(400 records of 8192 samples; `:at1` and `:at2` from ``64τ_0`` onward have
uncertainty 0.06):

| Scale | ``τ_0`` | ``4τ_0`` | ``16τ_0`` | ``64τ_0`` | ``256τ_0`` | ``1024τ_0`` |
|:---|---:|---:|---:|---:|---:|---:|
| `:greenhall` | 1.01 | 1.07 | 1.08 | 1.08 | 1.01 | 1.00 |
| `:stein` | 1.03 | 1.17 | 1.18 | 1.09 | 1.01 | 1.00 |
| `:jones_tryon` | 3.10 | 2.63 | 1.38 | 1.01 | 1.00 | 1.00 |
| `:at1` | 1.00 | 1.01 | 1.08 | 1.47 | 1.54 | 1.54 |
| `:at2` | 1.00 | 1.01 | 1.09 | 1.51 | 1.58 | 1.58 |
| `:ewfa` | 1.39 | 1.24 | 1.01 | 1.51 | 1.77 | 1.79 |
| best clock | 1.47 | 1.50 | 1.60 | 1.12 | 1.08 | 1.08 |

The reduced Kalman scale stays within 10 % of the bound across all averaging
times, whereas the unreduced scale starts three times above the bound at
``τ_0`` and reaches it from ``64τ_0`` onward. The 2007 paper reports the same
behavior: within 1.09 times the bound for the reduced scale, and for the
unreduced scale reaching the bound from ``64τ_0`` while trailing below
``32τ_0``.

Because `:at1` and `:at2` derive weights from one-step prediction errors,
they meet the bound at short ``τ`` but rise roughly 50 % above it at long
``τ``, where the best single clock is 30 % to 47 % more stable than the
scale. The unreduced Kalman filter is more sensitive to long-term model
accuracy: it stayed within 1 % of `:greenhall` on the four identically shaped
clocks, degraded by 5 % to 12 % on four pure white FM clocks, and was 5.7
times less stable at ``τ_0`` on four clocks whose white FM and random-walk
FM rankings were reversed.

### Fitted models

The Kalman scales depend directly on model accuracy. [`clock_models`](@ref)
estimates a [`ClockModel`](@ref) for each clock from comparisons of three or
more clocks by separating individual stabilities with the Groslambert
covariance ([`groslambert`](@ref)) and fitting a power law to each curve.

```@example ensemble
fitted = clock_models(cc)
# made with q1 = 1e-24, 4e-24, 1.6e-23 and q2 = 1e-6 q1
[[m.q1 for m in fitted] [m.q2 for m in fitted]]
```

The fitted white FM levels agree with the true values within 5 %. Because
random-walk FM only emerges near the longest ``τ`` of 20 000 samples, its
estimates scatter widely: the first ``q_2`` is 50 times too large here, and
across 16 realizations the fitted ``q_2`` spanned 0 to 32 times truth.

With those 20 000-sample fitted models, `:greenhall` and `:stein` stayed
within 2 % of `:greenhall` on the true models up to 100 s and were 25 % less
stable at 1000 s (where `:at1`, which requires no model, trailed by 2 %),
while `:jones_tryon` was 1.9 times less stable at every ``τ``. Increasing the
record to 200 000 samples narrowed fitted ``q_2`` to between 0.25 and 2.4
times truth, bringing `:greenhall` and `:stein` within 5 % of the true-model
scale up to 10 000 s and `:jones_tryon` within 5 % to 10 % (with `:at1` within
2 % everywhere). On clocks whose optimal weights are constant across ``τ``,
the record must be long enough to resolve slow noise before a Kalman scale
matches AT1.

With four or more clocks, [`clock_models`](@ref) weights reference pairs by
their noise (`weighted = true` in [`groslambert`](@ref)) so each quiet clock
is evaluated primarily against other quiet clocks. In simulation (three quiet
clocks alongside three clocks with ``10^5`` times their white FM, 20 000
samples, 120 records), weighted estimation recovered every clock's white FM
within 21 % of truth, keeping `:greenhall` within 1 % of the true-model
scale up to 100 s (4 % worse at 1000 s in the median, 1.6 times worse at
worst).

Under equal pair weights on the same ensemble, the fitted white FM of the
quiet clocks spanned 0 to 2500 times truth and `:greenhall` degraded by a
factor of 100 at 1000 s in the median. With only three clocks, only one
comparison pair exists for each clock, so a clock much quieter than the
other two cannot be resolved.

When a record cannot resolve a clock's white FM, the fit can return
``q_1 = 0``, causing a Kalman scale to assign nearly all weight to that
clock. In simulation (four clocks with white FM stepping by factors of 4),
this occurred in 25 % of 200-sample records and 8 % of 1000-sample records
(nearly always on the quietest clock), and in 3 % of 4000-sample three-clock
records; `:greenhall` and `:stein` then degraded by 10 % to 16 % at ``τ_0``
and by up to 2.4 times at ``8τ_0`` on 200-sample records. The CLI and the
Explorer warn when this happens; in Julia, inspect `q1` on the fitted
models (note that `:at1` uses no model).

Comparison records may contain missing readings: [`groslambert`](@ref) omits
difference terms involving gaps, and clocks sampled together every tenth
epoch are fitted at multiples of ten. Across four gap scenarios in simulation
(four clocks, 20 000 samples: one clock absent for 10 % of the record, one
clock joining one-third into the record, 10 % random gaps across all clocks,
and all clocks sampled every tenth epoch), `:greenhall` and `:stein` on fitted
models stayed within 2 % of the true-model scale up to 100 s and were 4 % to
17 % less stable at 1000 s (versus 7 % to 10 % without gaps), while
`:jones_tryon` was 1.2 to 1.4 times less stable across ``τ`` (versus 1.3
without gaps).

### Reading noise and the pivot

When reading noise is present, the corrected clocks no longer agree
identically, so the scale must be read out at one clock specified by `pivot`
(that clock's reading minus its estimated phase). That readout retains the
white PM of the pivot clock's measurements: in simulation with three equal
clocks of white FM ``10^{-12}`` at 1 s and 10 ps of white PM, the readout
Allan deviation exceeded the implicit ensemble mean by a factor of 29 at
``τ_0`` and 1.2 at ``1024τ_0``.

[`implicit_mean`](@ref) computes that ideal ensemble mean in simulation using
known true phases, which is unobservable in real measurements
([Greenhall (2006), §4](@cite greenhall-2006-measurement-noise)). Averaging
the readouts across all three clocks using the scale weights reduced readout
noise by a factor of 1.67 at ``τ_0`` and 1.15 at ``1024τ_0`` relative to a
single pivot readout.

Without reading noise, all choices of `pivot` produce identical `:greenhall`
and `:jones_tryon` scales. Because `:stein` runs filters referenced solely to
one pivot, its scale depends slightly on `pivot`: by less than 0.1 % in
Allan deviation on the four identically shaped clocks, and by up to 3.7 % on
Greenhall's three clocks.

### Two clocks

Two clocks yield only a single difference record, which cannot distinguish
which clock is quieter. Because `:at1` and `:at2` initialize from clock
differences alone, two clocks start with equal variances and retain equal
weights regardless of the external reference.

## Time scale algorithms

#### Averaging scales

Let ``x_i`` denote the phase of clock ``i`` against the scale, ``y_i`` its
frequency, and ``z_i`` its reading against the reference. Each clock predicts
its next phase, and the scale is placed where the weighted prediction errors
sum to zero
([Weiss and Weissert (1991), Eqs. (1)–(2)](@cite weiss-weissert-1991-at2),
without the drift term of Eq. (1)):

```math
\hat{x}_i = x_i(t) + y_i(t)\,τ, \qquad
x_i(t + τ) = z_i(t + τ) + \sum_j w_j \bigl[\hat{x}_j - z_j(t + τ)\bigr] .
```

A clock without a reading retains its prediction and is excluded from the
sum. When a clock first joins or returns after a gap, its phase is
initialized from the scale and it enters the weighted sum on the next
sample, preventing phase steps on the scale; if every clock read at a sample
is returning from a gap, all participate. Because the published sources omit
this case, the return rule is this package's own;
[Weiss and Weissert (1991), §1](@cite weiss-weissert-1991-at2) specify only
the goal of adding and removing clocks with minimal impact on the scale.

In these three averaging scales, ``τ`` is the elapsed time since the last
epoch with at least one reading, because frequency comes from consecutive
readings ([Weiss and Weissert (1991), §2.8](@cite weiss-weissert-1991-at2)).
Clocks sampled together every tenth step therefore produce the scale of
those epochs alone, using constants evaluated at that spacing; a clock
sampled less often than the others re-joins at each of its readings and never
accumulates weight. In `:ewfa`, `:at1` and `:at2`, a joining clock with at
least two consecutive readings carries the scale when no other clock is read. For 18
readings this is provisional: an earlier clock that is read again takes the
scale back.

All six algorithms are strictly causal by default: no output at epoch ``n``
depends on readings after ``n``, and appending readings at the end of a record
leaves all earlier epochs unchanged (the sole non-causal mode is explicit
post-processing step detection, `steps = :best`).

The scale starts at the mean of the initial readings with zero initial
frequency; each clock initializes its frequency causally on its second reading
relative to the scale, canceling any constant frequency offset. A clock joining
after the initial epoch is monitored at zero weight over its first 18 readings
to estimate its relative frequency and (for `:at1`/`:at2`) pairwise-difference
variance before entering the weighted sum.

`:ewfa` assigns equal weights to all clocks and sets ``y_i`` to the latest
frequency step, ``[x_i(t) - x_i(t - τ)]/τ``
([Kettering (2023), §3.1](@cite kettering-2023-clock-ensemble)). When every
clock is read at every sample, the scale equals the mean of the clock phases.
The thesis does not treat missing readings; under the gap rule above, the
scale preserves its phase when a clock drops out, while its frequency shifts
by the noise of one frequency step until the clock returns.

`:at1` implements the NIST scale of
[Weiss and Weissert (1991), Eqs. (3)–(10)](@cite weiss-weissert-1991-at2),
weighting clocks by the inverse variances of their prediction errors:

```math
w_i = \frac{ε_x^2}{ε_i^2}, \qquad ε_x^2 = \Bigl(\sum_i ε_i^{-2}\Bigr)^{-1} ,
```

where ``ε_i^2`` warms up causally with sub-linear effective count
``n_{\text{eff}} = \min\bigl((n_i - 1)^{3/4},\, N_τ\bigr)`` until it reaches
the requested exponential averaging time ``N_τ = \text{memory}/τ`` (`memory` is
never shortened silently; for unevenly spaced readings ``τ`` is here the median
of the last nine reading intervals). By default (`bias = :exact`), the unbiased variance
update ``\hat{ε}_i^2 = (\hat{x}_i - x_i)^2 / (1 - w_i)`` is used so weights
converge to the inverse-variance optimum even when one clock dominates;
passing `bias = :paper` selects the folded-normal compensation of
[Weiss and Weissert (1991), Eqs. (5)–(8)](@cite weiss-weissert-1991-at2):

```math
\hat{ε}_i = |\hat{x}_i - x_i| + K_i, \qquad K_i = \frac{2 ε_x^2}{\sqrt{2π ε_i^2}} .
```

After a 12-read-epoch equal-weight warm-up, ``ε_i^2`` is seeded causally from
the past readings alone using an N-cornered hat over pairwise clock differences
([Gray and Allan (1974)](@cite gray-1974-three-cornered-hat);
[SP1065 §10.14](@cite riley-2008-sp1065)), so the external reference cancels
while isolating individual noise; weighting each pair by the inverse variance
of its sum is this package's own addition. The hat needs eight second
differences, each over two equal successive intervals. Readings on Monday,
Wednesday and Friday give one a week; readings on Monday and Thursday, or in
close pairs, never give one, and then the weights stay equal and no step is
looked for.

Passing `init_sigma` supplies starting ADEV or HDEV values ``σ_y(τ)`` per clock
at the reading interval (setting ``ε_i^2 = τ^2 σ_y^2(τ)`` as in
[Weiss and Weissert (1991), §2.7](@cite weiss-weissert-1991-at2), scaled to the
reading interval even after a closer pair or a long first gap). If all starting
clocks or all but one have a value, weights start at reading 2 and a single
`NaN` clock starts at the median starting variance of the known clocks (never
forced to zero weight) until the N-cornered hat replaces it at reading 12. If
two or more starting clocks are `NaN`, weights remain equal until reading 12,
when the known clocks take their `init_sigma` values and the others use the
N-cornered hat. A clock absent at the first reading that has a value joins after
its second reading (once its frequency is initialized) instead of waiting 18
readings.

The frequency estimate updates as an exponential average of frequency steps
(warming up as the cumulative mean frequency until ``m_i`` steps accumulate):

```math
y_i(t + τ) = \frac{1}{m_i + 1} \Bigl[\frac{x_i(t + τ) - x_i(t)}{τ} + m_i\,y_i(t)\Bigr],
\qquad m_i = \frac{1}{2} \Bigl[\Bigl(\frac{1}{3} + \frac{4 τ_{\min,i}^2}{3 τ^2}\Bigr)^{1/2} - 1\Bigr] ,
```

where ``τ_{\min,i}`` is the averaging time at which the clock's Allan
deviation reaches its minimum. When `tau_min = nothing`, ``τ_{\min,i}`` is
estimated causally online from sliding-window pairwise octave second
differences (window length ``\max(\text{memory}/τ, 8m)`` at octave stride ``m``):
each clock pair is fit to a three-term WPM/WFM/RWFM Allan-variance model by
Gamma quasi-maximum likelihood with a deviance gate on the RWFM term before
solving a weighted N-cornered hat for per-clock ``τ_{\min,i}``. Before a
statistically significant RWFM upturn is observed, `:at1` tracks a continuous
effective averaging count so frequency errors decay smoothly after noise
changes, and `:at2` scales its unturned ``σ_β^2 τ`` smoothly with sample count.

With one reading a day, ``8m`` readings are too few to resolve a minimum at a
few days: for daily readings of clocks whose Allan deviation turns up within
about two weeks, pass `tau_min`, above all when the other clocks are at most ten
times noisier. A longer window helps them little and is slower to forget a
change of noise.

`:at2` keeps the AT1 weights and filters the frequency steps ``\bar{y}_i``
with a scalar Kalman filter
([Weiss and Weissert (1991), Eqs. (11)–(18)](@cite weiss-weissert-1991-at2)),
using white FM step variance ``σ_α^2 = ε_i^2/τ^2`` and frequency random-walk
variance ``σ_β^2 τ`` per interval:

```math
\hat{P} = P + σ_β^2 τ, \qquad
y_i \leftarrow \frac{σ_α^2\,y_i + \hat{P}\,\bar{y}_i}{σ_α^2 + \hat{P}}, \qquad
P \leftarrow \frac{σ_α^2\,\hat{P}}{σ_α^2 + \hat{P}} .
```

``σ_β^2 τ`` is fixed at initialization via
``m_i(m_i + 1) = σ_α^2/(σ_β^2 τ)``, where ``P`` starts at its steady-state
value. Because ``σ_α^2`` tracks ``ε_i^2``, the filter's memory adapts to the
clock while reducing to the AT1 filter in steady state.

#### Frequency steps

With `steps = :best` or `:real`, `:at2` checks each clock for a frequency step
after every sample, following
[Weiss and Weissert (1991), §4](@cite weiss-weissert-1991-at2). Across
windows of 2 to `lmax` − 1 readings ending at the current sample,
the mean frequency over the window is compared with the estimate ``y_i`` at
the start of the window using a difference variance of

```math
P_{-s} + \frac{σ_{α,i}^2 + σ_{αx}^2}{s}
+ \bigl(σ_{β,i}^2 τ + σ_{βx}^2 τ\bigr) \frac{(s + 1)(2s + 1)}{6s} ,
```

where ``s`` is the length of the window in units of ``τ``, any gap included,
which sums the initial estimate variance, the white FM of an ``s``-interval
mean, and the frequency random walk across the window for both the clock and
the scale, where ``σ_{αx}^2 = (\sum_i σ_{α,i}^{-2})^{-1}`` and
``σ_{βx}^2`` is defined analogously (Eqs. (21)–(22)). The variances of the clock
are those at the start of the window, because later ones contain the error of
the step itself; they rest on few readings early in the record, so the
standardized difference is taken as a Student ``t`` with as many degrees of
freedom as the variance has had updates (10 at the start) and turned into the
normal deviate of
the same tail. The largest
deviate exceeding `step_threshold` marks a step at the start of its
window. The step is attributed to the clock whose frequency change departs
most, in units of its standard deviation, from the inverse-variance mean of
the changes of the other clocks, again with the variances at the start of the
window. These changes are counted from the ``y_i`` before the window. The ``y_i`` of
a clock back from its exclusion may still lag behind its step, so once a step has
been found they are counted from each clock's own mean frequency over a stretch
before the window. This stretch is the same for all clocks: at most the shortest
of their ``τ_{\min}``, and not across a long common gap. With fewer than 10
readings, ``y_i`` is used. If no clock changed by at least half of `step_threshold`
and the clock found has stepped before, the detector has only found its lag, and
that clock is excluded again. Steps are looked for
provided the window does not precede the clock's latest join, its post-step
return, or the reading at which the starting variances were seeded, and holds at
least three clocks from its start on (with two clocks, both exhibit the same
opposite frequency change and attribution is unidentifiable). A step while only
two clocks are read is therefore looked for once a third is back, and the rerun
then starts at the step itself.

Attribution has limits where in effect only two clocks are left. A third clock
that joins only after the step cannot tell which of the others stepped, and if a
clock is away so long that the others have taken up the step in their ``y_i``,
the returning clock may be blamed instead. With three clocks, single readings missed by any
of them also shorten the windows, so small steps are found later or not at all.

A later step of another clock may also be blamed on a healthy one. With three clocks
and a second step in the same direction soon after a large one, this happens

- if any ``τ_{\min}`` is shorter than 10 readings, or a clock missed one of the 10
  readings before the second step (the changes are then counted from ``y_i``);
- in part of the cases if the first step was above about 100 times the noise of a reading.

If the second step follows within about 10 readings of the first, the healthy clock
may be blamed whatever the direction.

The stretch before the window replaces ``y_i`` for the rest of the record once a step
has been found, also after the lag is gone. Where it is much shorter than a clock's
``τ_{\min}`` it is the noisier of the two, and a wrong clock is blamed more often than
with ``y_i``:

- for small steps, near the noise of a single reading, if one clock has a
  ``τ_{\min}`` of 10 to 12 readings and the others one of hundreds;
- for clocks of unequal noise with a ``τ_{\min}`` of 100 readings or more, if a clock
  missed a reading, or a long common gap ended, 10 to 50 readings before the step.

When a step is detected, the scale reruns from the step epoch with that
clock's weight set to zero and its ``P`` raised to ``σ_α^2``, suppressing
further step tests until the rerun catches up to the current sample. The
clock remains unweighted for ``τ_{\min,i}``, not counting a gap in the readings
before the detection, while continuing to update its
frequency and ``ε_i^2`` against the scale, and ``ε_i^2`` is multiplied by
`step_inflate` upon its return. `:best` overwrites the scale history from the
step onward (suited to post-processing), whereas `:real` preserves previously
issued scale values and alters only subsequent epochs (suited to real-time
operation).

This detector departs from the paper in five respects: it uses the variance
expression above instead of Eq. (20); its windows end at the current sample
with minimum length two intervals (whereas Eq. (19) ends one measurement
earlier); it blames the clock that departs most from the others, not the one
with the largest inequality; its default threshold is 5 standard deviations
rather than 4; and it explicitly defines the resets for ``P`` and ``ε_i^2``, which the paper
omits. [Frequency-step detection](@ref) reports detection rates and false
alarms in simulation.

#### Kalman scales

`:greenhall` runs one joint Kalman filter over the states of all clocks,
driven by each model's transition and process noise with clock reading
differences as measurements. After each measurement update, the phase block
``P_{xx}`` of the state covariance ``P`` is reduced:

```math
P \leftarrow S P S^\mathsf{T}, \qquad
S = \begin{pmatrix} I - \mathbf{1} a^\mathsf{T} & 0 \\ 0 & I \end{pmatrix}, \qquad
a = \frac{P_{xx}^{-1} \mathbf{1}}{\mathbf{1}^\mathsf{T} P_{xx}^{-1} \mathbf{1}}
```

([Greenhall (2006), Eqs. (3.11)–(3.12) and (5.1)](@cite greenhall-2006-measurement-noise)).
This reduction preserves the frequency estimates and yields the weights ``a``
that minimize each step variance of the scale
([Greenhall (2003), Theorems 1 and 2](@cite greenhall-2003-jones-tryon);
Theorem B.2 of the 2006 paper with reading noise). With `R = 0` everywhere,
this matches the reduced Kalman scale of 2003; with `R > 0`, it implements
the IEMx algorithm of 2006, returning ``a`` as the weights of the implicit
ensemble mean ([`implicit_mean`](@ref)).

Clocks missing a reading at an epoch are excluded from the measurement vector
and from ``a``, which is formed over the observed clocks alone
([Greenhall (2006), §10](@cite greenhall-2006-measurement-noise)). Unread
clocks propagate via model prediction, so the scale does not step when their
readings resume.

A clock first observed after the initial epoch attaches causally to the
``a``-weighted average of active clocks co-measured with it, anchoring its
phase on its first reading and setting its relative frequency from its first
two co-measured readings with a model-scaled initial covariance. Because the
reference cancels in the difference, the scale does not step at initialization;
the sources omit late clock insertion
([Greenhall (2003), §5](@cite greenhall-2003-jones-tryon) notes it as an open
practical issue), so this procedure is this package's own.

When reading noise is present, the corrected phases ``x_i - \hat{x}_i`` no
longer coincide and their weighted mean cannot be directly observed (§4 of the
2006 paper). The scale is therefore read out at clock `pivot` as its reading
minus its estimated phase, carrying the white PM of that clock's readings;
when `pivot` has a missing reading, the readout uses the ``a``-weighted average
of active clocks' ``\hat{x}_i - z_i`` so the scale stays independent of clock
column order. When `R = 0` everywhere, all pivots yield the exact same scale.

Clocks read at the first sample initialize causally from their centered initial
phase at epoch 1 and centered two-point frequency difference at epoch 2 with a
model-scaled prior covariance, so any common-mode signal from the external
reference cancels; initial frequency errors remain in the scale as a constant
frequency offset
([Greenhall (2007), §2](@cite greenhall-2007-measurement-noise-corrections)).
For models with drift, the drift state starts at zero with a model-scaled prior
variance ([Jones and Tryon (1983), Fig. 1](@cite jones-tryon-1983-estimating-time)),
so the scale drift reflects a weighted mean of the clock drifts rather than an
unobservable common drift error.

Models with flicker FM carry their Markov states into the joint filter,
matching
[Davis et al. (2005), Eqs. (3.1)–(3.6) and (4.1)](@cite davis-greenhall-stacey-2005-flicker)
when `R = 0`, and the returned clock frequency includes those states.
Markov states for flicker PM belong strictly to measurement noise and are
excluded from the clock phases forming the scale; because the cited papers
assume white reading noise, this extension is this package's own (see
[Flicker states](@ref)).

`:jones_tryon` runs the same joint filter without covariance reduction,
reading the scale at `pivot` as in
[Jones and Tryon (1983), §4](@cite jones-tryon-1983-estimating-time), which
[Greenhall (2003), Eq. (10)](@cite greenhall-2003-jones-tryon) terms the raw
Kalman scale and shows to be unstable at short averaging times. While the
frequency estimates match `:greenhall`, the weights are returned as `NaN`
because the implied Kalman-gain weights (Eq. (19) of the 2003 paper) are not
evaluated.

Relative to the 1983 paper, this implementation uses the integrated process
noise of [`process_noise`](@ref) instead of a diagonal matrix (Eq. (2.2)),
accounts for shared pivot reading noise across differences instead of
assuming independent measurement errors (Eq. (2.6)), and omits the paper's
error detection and correction logic (Eqs. (4.6)–(4.13)). Missing readings
simply drop the corresponding differences from the measurement update (§2 of
the paper) and late clocks initialize as in `:greenhall`; however, because
the scale takes part of a returning clock's accumulated prediction error, it
steps after a gap. Without covariance reduction, the phase variances grow
unboundedly ([Greenhall (2003), §4](@cite greenhall-2003-jones-tryon)), causing
very long records with noiseless readings and minimal white FM to eventually
lose clock differences to numerical ill-conditioning and halt with an error.

`:stein` implements the KAS-2 algorithm of [Stein (2003)](@cite stein-2003-demystified),
also described in [Levine (2012), §XVI](@cite levine-2012-statistical-modeling).
Each clock's phase, frequency, and (when `q3 > 0`) aging receive independent
shocks of variance ``q_1 τ``, ``q_2 τ``, and ``q_3 τ`` (Eq. (3.1)), and each
clock differenced against `pivot` runs its own Kalman filter (Eq. (5.8)). The
pivot shocks follow from constraining the weighted shocks across all clocks
to sum to zero using separate weight vectors for each state (Eqs. (4.1),
(6.2), and (7.1)–(7.2)), and the other clocks are reconstructed from the pivot
plus their filtered differences.

Weights are inversely proportional to shock variances
([Erickson et al. (2011), §3.1](@cite erickson-2011-symmetricom-time-scale)),
capped at `wmax` (the returned weights are the phase weights), and the scale
is read at `pivot` as in `:greenhall`. Unlike the paper, which runs filters
for every clock pair, this implementation filters differences against one
pivot only, so the scale depends on the choice of `pivot`. Models containing
Markov flicker states are rejected (pass `flicker = false` to `clock_model`),
while sub-threshold flicker levels count as white noise as in the other
filters.

To initialize without external state values (after Eq. (7.3) of the paper),
each clock difference starts causally at its first co-measured epoch with
`pivot` using a diffuse frequency/aging prior anchored to its reading
difference, and the scale starts as the weighted mean of the initial clocks;
a late-joining clock runs its relative filter for 16 co-measured steps before
contributing shocks to the pivot, preventing startup rate steps. This startup
procedure is this package's own. Missing
readings propagate via prediction, and a clock's first reading after a gap
is excluded from the pivot's shock update because its innovation spans the
gap, preventing scale steps. While `pivot` itself is unread, no differences
can be measured, so every clock runs on prediction, active clocks are aligned
through the phase-weighted average readout over active clocks (preserving
clock-order invariance and pairwise reading differences), and the scale steps
when `pivot` returns.

!!! note "What the learned weights are optimal for"
    `:at1` and `:at2` weight each clock by its one-sample prediction error.
    At averaging times far beyond one sample interval, if clocks differ in
    their long-term noise processes, the scale can become less stable than its
    best member clock; with only two clocks, differences cannot identify the
    better clock, so weights remain equal when one is read against the other.

    Neither algorithm models random-walk frequency drift (random-run FM):
    [Weiss and Weissert (1991), §§1–2](@cite weiss-weissert-1991-at2) assume
    white FM, flicker or random-walk FM, and a known fixed drift. Among
    clocks dominated by random-run FM, weights wander and can collapse onto a
    single clock. In simulation (four equal clocks of random-run FM, 16 384
    samples, 20 records), the Hadamard deviation of the scale from 16 to
    1024 s was 0.74 to 0.79 of a single clock for `:at1` and 0.89 to 0.98 for
    `:at2` (versus 0.50 for equal weights); capping weights at `wmax = 0.3`
    improved these ratios to 0.52–0.54 and 0.61–0.69.

!!! note "Missing readings"
    No scale steps when a clock drops out. When readings resume after a gap,
    `:jones_tryon` steps, as does `:stein` when the returning clock is its
    pivot (use a pivot that is read continuously for `:stein`). The other
    scales do not step; [Clocks that drop out and return](@ref) reports the
    measured step sizes in simulation.

## Frequency-step detection

With `steps = :best` or `:real`, `:at2` monitors each clock for frequency
steps. A clock that triggers the detector is unweighted for ``τ_{\min}``,
the scale is recomputed from the step epoch, and the clock continues
updating its frequency estimate while excluded
([Weiss and Weissert (1991), §4](@cite weiss-weissert-1991-at2)); see
[Frequency steps](@ref) for the test equation and departures from the paper.

In simulation, a frequency step was injected into one of four clocks having
white FM of ``1.4 × 10^{-11}`` at the sample interval (20 records of 8000
samples, `tau_min` estimated online, threshold 5):

| Step | Caught | Samples until caught: least, median, most |
|:---|:---|:---|
| ``1 × 10^{-10}`` | 20 of 20 | 2, 2, 2 |
| ``5 × 10^{-11}`` | 20 of 20 | 3, 4, 9 |
| ``2 × 10^{-11}`` | 20 of 20 | 17, 29, 40 |
| ``1 × 10^{-11}`` | 19 of 20 | 52, 126, 256 |

Steps several times larger than the clock's white FM are caught almost
immediately, whereas steps comparable to the white FM require tens to
hundreds of samples and may go undetected. On the same ensemble without injected steps, a
threshold of 4 produced 5 false alarms across 24 records (raising the scale's
Allan deviation at ``τ_0`` by up to 2 %), whereas
thresholds of 5 and 6 produced none; the paper uses 4.

The benefit of step detection is clearest on five equal clocks of white and
random-walk FM with ``τ_{\min}`` = 40 samples (20 records). Steps of 3 and
10 times the clock's white FM were caught and re-entered the scale after one
``τ_{\min}`` holding 0.97 to 0.98 of the step in their frequency estimates.

Larger steps required two exclusion cycles because the initial post-step
outlier inflates ``ε_i^2`` and reduces filter trust in new readings: at
first return, the clock had tracked only 0.45 of a 30× step and 0.05 of a
100× step, returned with weight ≤ 0.001, triggered a second detection, and
recovered 0.98 of the step at second return. At return, the scale stepped by
0.4 to 1.3 times its usual step, losing only 44 to 56 ns over 200 samples
after the step compared with 830 to 1680 ns without step detection.

## Clocks that drop out and return

A `NaN` in the comparison matrix denotes a missing reading. An unread clock
propagates on its prediction and takes no part in the scale at that epoch,
so no scale steps when a clock drops out. Across a gap, however, the clock's
prediction accumulates error, which every scale except `:jones_tryon` (and
`:stein` on its pivot) isolates when readings resume:

- In `:ewfa`, `:at1`, `:at2`, and `:stein`, a returning clock re-joins using
  the same rule as a new clock: its phase is reset to the scale at return,
  and its weight resumes on the next sample (a package-specific rule, as the
  sources do not specify return handling).
- `:greenhall` assigns zero weight in the mean while a clock is unread,
  following [Greenhall (2006), §10](@cite greenhall-2006-measurement-noise).
- `:jones_tryon` omits missing differences from the measurement vector
  ([Jones and Tryon (1983), §2](@cite jones-tryon-1983-estimating-time)),
  causing the scale to absorb part of the accumulated prediction error when
  the clock returns.

In simulation, three clocks with white FM of 1, 2, and ``4 × 10^{-12}`` at
1 s ran at frequency offsets of 0, ``1 × 10^{-12}``, and ``-2 × 10^{-12}``
while one clock dropped out for ``g`` samples. The table reports the median
scale step at return divided by the scale's RMS step across 2000 records
(standard error about 3 %; for an ordinary step, the median-to-RMS ratio is
0.67):

| Scale, and the clock unread | ``g = 10`` | ``g = 100`` | ``g = 2000`` |
|:---|---:|---:|---:|
| all but `:jones_tryon`, the noisiest clock | 0.7 to 0.8 | 0.7 to 0.8 | 0.7 to 0.8 |
| all but `:jones_tryon`, the best clock | 1.0 to 1.4 | 1.1 to 1.4 | 1.1 to 1.4 |
| `:jones_tryon`, the noisiest clock | 0.8 | 1.5 | 8.0 |
| `:jones_tryon`, the best clock | 3.4 | 11 | 63 |
| `:stein`, its pivot | 2.6 | 7.6 | 40 |

During a gap, the remaining clocks carry the scale, so the step at return
reflects those clocks alone: slightly larger when the quietest clock returns,
and independent of gap length. Under `:jones_tryon`, by contrast, the step
grows with both gap duration and clock quality.

A clock whose first reading occurs after the start initializes against the
scale (the common reference cancels in both averaging and Kalman scales,
yielding an ordinary step at the join; because the published sources omit
late insertion, as noted in
[Greenhall (2003), §5](@cite greenhall-2003-jones-tryon), these rules are
this package's own):

- In `:ewfa`, `:at1`, and `:at2`, it is monitored at zero weight over its first
  18 readings to estimate its relative frequency and (for `:at1`/`:at2`)
  pairwise-difference variance against the active clocks; if all earlier clocks
  stop before that warm-up ends, late clocks with at least two consecutive prior
  readings are promoted immediately to carry the scale.
- In `:greenhall` and `:jones_tryon`, it attaches causally to the
  ``a``-weighted average of active clocks co-measured with it, anchoring phase
  on its first reading and relative frequency on its second reading.
- In `:stein`, it initializes its relative filter at its first co-measured
  reading with `pivot` and monitors for 16 co-measured steps before entering
  the pivot shock sum.

In simulation with three clocks whose white FM variances stood in ratio
1 : 4 : 16 and one clock starting at sample 1001 of 8192, the rate change at
the join matched normal clock noise for `:ewfa`, `:greenhall`, and
`:jones_tryon`. Under `:at1` and `:at2`, when the quietest clock joined
late, the rate changed 1.3 times as much (its frequency estimate error over
819 samples multiplied by its 0.74 weight). Because `:stein` initializes a
late clock against `pivot` over that tenth of the record, the pivot's noise
enters directly: when the quietest clock joined late, the rate changed 1.2
times as much with the middle clock as pivot and 2.4 times as much with the
noisiest clock as pivot, so `:stein` should use the quietest clock present
from the start as its pivot.

`:stein` references every clock to `pivot`. While `pivot` is unread, no
differences are observed, every clock runs on prediction, and the scale
steps when `pivot` returns; a `:stein` scale therefore requires a pivot
clock read throughout the record.

`:ewfa` preserves phase across a gap but not frequency stability, because it
propagates each clock using only its last single-step frequency. When a
clock drops out, the scale's frequency shifts by the noise of that single
step until the clock returns: with the noisiest clock unread for 2000
samples, the mean frequency shift across the gap was 37 times larger than
without the gap, compared with 1.0 to 1.2 times for the other scales.

Clocks do not need to be sampled at every epoch of the grid. Because `:ewfa`,
`:at1`, and `:at2` advance by the interval since the previous read epoch
([Weiss and Weissert (1991), §2.8](@cite weiss-weissert-1991-at2)), clocks
read together every tenth sample produce the scale of those samples alone;
however, a clock read less frequently than the others re-joins at each
reading and never gains weight. For clocks on asynchronous schedules, form
the scale on their shared epochs, since the Kalman scales accept staggered
readings whenever available but then lean heavily on the most frequently
sampled clock.

```@docs
timescale
TimescaleResult
timescale_phase
implicit_mean
```
