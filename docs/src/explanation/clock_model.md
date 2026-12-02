# The clock model

The [Kalman filter](../reference/kalman.md), the Kalman
[time scales](../reference/ensemble.md), the Kalman predictor of the
[holdover test](../reference/holdover.md), and the
[steering loop](../reference/steering.md) describe a clock using a few
states driven by white noise. This page gives the model, the relation of
its levels to the coefficients ``h_α`` of [Power-law noise](noise.md),
the two ways in which flicker noise enters the model, and their accuracy
and trade-offs in simulation. [`ClockModel`](@ref) holds a model, and
[`clock_model`](@ref) builds one from a noise fit.

## The states

With phase ``x``, frequency ``y``, and frequency drift ``d``, the model is
that of [Zucca and Tavella (2015), Eq. (1)](@cite zucca-2015-clock-jumps)
without its deterministic terms:

```math
dx = y\,dt + \sqrt{q_1}\,dW_1, \qquad dy = d\,dt + \sqrt{q_2}\,dW_2,
\qquad dd = \sqrt{q_3}\,dW_3 .
```

The ``W_i`` are independent Wiener processes: white noise of two-sided
spectral density ``q_1`` drives the phase, ``q_2`` drives the frequency,
and ``q_3`` drives the drift. A model without a drift state leaves out
``d`` and ``W_3``. The clock is read every ``τ_0`` seconds, and each
reading is the phase plus white noise of variance ``R``:

```math
z_k = x(kτ_0) + v_k .
```

## Noise levels

Each driving noise gives one power law of the one-sided spectrum
``S_y(f) = \sum_α h_α f^α``. White noise of two-sided density ``q`` has
the one-sided density ``2q``, and each integration divides the spectrum by
``(2πf)^2``. White PM of variance ``R`` per sample is flat in ``S_x`` up
to the Nyquist frequency ``1/(2τ_0)``, at the level ``2τ_0 R``.

| Noise | ``α`` | ``S_y(f)`` | Level | Allan variance |
|:---|---:|:---|:---|:---|
| white PM | 2 | ``8π^2 τ_0 R\,f^2`` | ``R = h_2/(8π^2 τ_0)`` | ``3R/τ^2`` |
| white FM | 0 | ``2q_1`` | ``q_1 = h_0/2`` | ``q_1/τ`` |
| random-walk FM | −2 | ``2q_2/(2πf)^2`` | ``q_2 = 2π^2 h_{-2}`` | ``q_2 τ/3`` |
| random-run FM | −4 | ``2q_3/(2πf)^4`` | ``q_3 = 8π^4 h_{-4}`` | does not converge |

The Hadamard variance converges for all three FM terms, to
``q_1/τ + q_2 τ/6 + 11 q_3 τ^3/120``
([Greenhall (2003), Eq. (6)](@cite greenhall-2003-jones-tryon)). The
process noise of
[Koppang and Leland (1999), §II](@cite koppang-1999-lqg-masers) has the
same ``h_0/2`` and ``2π^2 h_{-2}``.

```@example clockmodel
using SigmaTau

m = ClockModel(; tau0 = 1.0, R = 1e-22, q1 = 1e-24, q2 = 1e-30)
τ = [1.0, 100.0, 1e4]
closed = sqrt.(3m.R ./ τ .^ 2 .+ m.q1 ./ τ .+ m.q2 .* τ ./ 3)
# the Allan deviation of the model, and the closed form
round.([powerlaw_sigma(m, τ) closed]; sigdigits = 4)
```

The flicker noises, ``α`` = 1, −1 and −3, have spectra that no finite set
of such states produces. [`clock_model`](@ref) treats them in one of two
ways. By default flicker FM and flicker PM are kept as Markov states
([Flicker states](@ref)). With `flicker = false`, flicker FM is left out
of the model and flicker PM is counted as white noise of the readings
([Flicker PM in the readings](@ref)), which leaves the two or three
states above. Flicker-walk FM is left out either way.

!!! warning "`flicker = false` leaves the flicker FM of a fit out"
    [`powerlaw_fit`](@ref) fits flicker FM by default, and
    `clock_model(fit; flicker = false)` omits it, so the model contains
    less noise than the fit found. A fit whose only frequency noise is
    flicker FM is rejected because the resulting model would have no
    process noise.

    On a clock with a flicker floor, a filter without flicker states
    underestimates its actual error by several times
    ([What the states buy](@ref)). The `:stein` time scale of
    [`timescale`](@ref) is the only case that requires a model without
    those states.

## Over one step

Over a step of ``δ`` seconds the state ``X = (x, y, d)`` moves to
``Φ(δ) X + w``, with

```math
Φ(δ) = \begin{pmatrix} 1 & δ & δ^2/2 \\ 0 & 1 & δ \\ 0 & 0 & 1 \end{pmatrix}
```

and ``w`` the driving noises gathered over the step, of covariance
([Greenhall (2003), Eq. (5)](@cite greenhall-2003-jones-tryon);
[Zucca and Tavella (2015), Eq. (3)](@cite zucca-2015-clock-jumps))

```math
Q(δ) = \begin{pmatrix}
q_1 δ + q_2 δ^3/3 + q_3 δ^5/20 & q_2 δ^2/2 + q_3 δ^4/8 & q_3 δ^3/6 \\
q_2 δ^2/2 + q_3 δ^4/8 & q_2 δ + q_3 δ^3/3 & q_3 δ^2/2 \\
q_3 δ^3/6 & q_3 δ^2/2 & q_3 δ
\end{pmatrix} .
```

[`state_transition`](@ref) and [`process_noise`](@ref) return the two for
any step. Because the driving noises are white, two steps compose into
one, ``Q(a + b) = Φ(b)\,Q(a)\,Φ(b)^\mathsf{T} + Q(b)``. A filter that
predicts across a gap sample by sample therefore lands where one step of
the length of the gap would, and an estimate can be carried any time ahead
in one step, as [`holdover_error`](@ref) does.

```@example clockmodel
Φ, Q = state_transition(m, 5.0), process_noise(m, 5.0)
process_noise(m, 10.0) ≈ Φ * Q * Φ' + Q
```

!!! note "Continuous time and sampled records"
    The model is defined in continuous time, so its Allan variance matches
    the table at every ``τ``. [`noise_gen`](@ref) draws the power law of a
    sampled record ([Simulated noise](@ref)), which [`powerlaw_sigma`](@ref)
    evaluates. On random-walk FM, the sampled record has half as much
    Allan variance again at ``τ_0`` and agrees within 1 % from
    ``16τ_0``.

    On a `noise_gen` record of random-walk FM alone, the filter of the
    matching model therefore underpredicted the error by a factor of 1.3
    one sample ahead and 1.02 at 16 samples. On a record from
    [`simulate_clock`](@ref), which draws from the continuous-time model
    itself, the two agreed within 1 %. The difference matters only when
    random-walk FM dominates at ``τ_0``.

## Flicker PM in the readings

Flicker PM is correlated noise in the readings rather than white noise.
A filter whose ``R`` includes only white PM therefore treats its readings
as quieter than they are.

In simulation, a clock with white FM of ``10^{-12}`` at 1 s was read
through PM having an Allan deviation at ``τ_0`` of 3.2 ps or 32 ps, with
half or nine tenths of that Allan variance from flicker PM. At nine
tenths flicker PM, the innovations of that filter had 7.5 times the
expected variance with 3.2 ps and 20 times with 32 ps, and its phase
estimate had 2.8 and 3.3 times the Allan deviation of the clock at
``τ_0``.

With `flicker = false`, [`clock_model`](@ref) therefore folds the flicker
PM into ``R``. A filter averages out PM faster than its own response and
tracks slower variations as clock phase, so ``R`` represents the averaged
portion, just as the measurement variance of
[Van Dierendonck et al. (1984), Eqs. (68)–(69)](@cite van-dierendonck-1984-allan-kalman)
represents the phase noise outside a tracking loop's bandwidth. With
``σ_{\mathrm{PM}}^2(τ)`` denoting the combined Allan variance of white
and flicker PM, and ``m`` denoting the last lag where it exceeds the FM
terms,

```math
R = \frac{(mτ_0)^2\,σ_{\mathrm{PM}}^2(mτ_0)}{3} .
```

For white PM alone, this expression equals ``h_2/(8π^2 τ_0)`` at every
lag. For flicker PM, it grows with the logarithm of ``m``: in three test
cases, it lay 3 to 7 % above the flicker PM variance between
``f = 1/(9mτ_0)`` and the Nyquist frequency. The paper supplies the
principle, and the formula above is specific to this package.

```@example clockmodel
h = Dict(2 => 8π^2 * 1e-24, 1 => 2e-22, 0 => 2e-24, -2 => 1e-30 / 2π^2)
clock_model(h; tau0 = 1.0, flicker = false)    # white PM alone: R = 1e-24
```

No white ``R`` fully models flicker PM because its slow component is
still tracked as clock phase and its innovations remain correlated. Across
the four cases of the same simulation, the normalized innovations of the
folded model had 0.57 to 0.69 of the expected variance and a lag-1
autocorrelation of 0.28 to 0.63, so [`innovation_check`](@ref) fails the
folded model on such a clock. The Markov states described below, which are
the default, model the flicker PM directly.

The noise fit must include the flicker PM term for either treatment to
work, since otherwise flicker PM is misclassified as white FM. On the
same clock, [`powerlaw_fit`](@ref) with `alphas = [2, 0, -2]` returned 2.6
and 4.3 times the true ``q_1`` at 3.2 ps (for one half and nine tenths
flicker), and 93 and 216 times at 32 ps. When ``α = 1`` was included in
the fit, the median was within 1 % of the true value.

Individual records of 65 536 samples stayed within 10 % at 3.2 ps and
ranged from zero to twice the true value at 32 ps, where white FM is only
a small fraction of the stability curve. In every record, the fit
separated the two PM types, recovering the flicker PM level within 8 %.

## Flicker states

A finite state cannot make a ``1/f`` spectrum, but a few first-order
Markov processes follow one over the span of averaging times that matters.

### Flicker FM

[Davis et al. (2005), Eqs. (2.1) and (2.10)](@cite davis-greenhall-stacey-2005-flicker)
model flicker FM as a sum of independent Markov frequency processes
``m_j`` that add to the frequency,

```math
dx = \Bigl(y + \sum_j m_j\Bigr) dt + \sqrt{q_1}\,dW_1, \qquad
dm_j = -\frac{m_j}{T_j}\,dt + \sqrt{\frac{2σ^2}{T_j}}\,dW_{m_j} ,
```

each stationary with the same variance ``σ^2``, and with time constants
``T_j`` that rise geometrically. One process has the one-sided spectrum
``4σ^2 T/(1 + (2πfT)^2)`` and the Allan variance

```math
σ_y^2(τ) = σ^2\,\frac{g(τ/T)}{(τ/T)^2}, \qquad
g(u) = 2u - 3 + 4e^{-u} - e^{-2u} ,
```

which peaks at ``τ = 1.89\,T`` (their Eq. (2.5)). Over a step of ``δ``,
with ``a = e^{-δ/T}``, the process decays by ``a`` and moves the phase by
``T(1 - a)`` times its value (Eq. (2.7)), and it adds to the process noise
(Eqs. (2.8)–(2.9))

```math
Q_{xx} \mathrel{+}= σ^2 T^2 g(δ/T), \qquad Q_{xm} = σ^2 T (1 - a)^2,
\qquad Q_{mm} = σ^2 (1 - a^2) .
```

A ladder of such processes with time constants a factor ``ρ`` apart has
the spectrum ``σ^2/(f \ln ρ)`` inside its span, so ``S_y = h_{-1}/f``
needs

```math
σ^2 = h_{-1} \ln ρ ,
```

with a ripple of ``± 2/\cosh(π^2/\ln ρ)`` in the spectrum: 3.5 % at a ratio
of 8, 5.5 % at 10 and 11 % at 16. With the ratio 16 and the unit variances
of the paper's Figure 4, the relation gives the level of that figure,
``\log_{10} σ_y = -0.15``.

```@example clockmodel
using Plots

g(u) = 2u - 3 + 4exp(-u) - exp(-2u)
τs = 10 .^ range(0, 5; length = 200)
T = 10.0 .^ (0:5)                       # six time constants, a decade apart
each = [log(10) * g(t / Tj) / (t / Tj)^2 for t in τs, Tj in T]    # h₋₁ = 1
plot(τs, sqrt.(each); xscale = :log10, yscale = :log10, color = :gray, label = "",
     xlabel = "τ (s)", ylabel = "σ_y(τ)", ylims = (0.1, 2), size = (640, 330))
plot!(τs, sqrt.(sum(each; dims = 2)); lw = 2.5, label = "sum of the six processes")
hline!([sqrt(2log(2))]; ls = :dash, label = "flicker FM, √(2 ln 2 · h₋₁)")
```

The paper places its first process to peak at ``τ_0`` and spaces the rest
by factors of 8 or 16. Here, the first time constant sits at the lower end
of the flicker band, the spacing ratio is 10, and the variance follows
from ``h_{-1}`` by the relation above.

Any variance that the ladder lacks at ``τ_0`` is added as white FM so
that the model's Allan variance there matches the ``2h_{-1}`` of sampled
flicker FM. A ladder starting at ``τ_0`` then stays between 0.94 and 1.03
times the Allan deviation of sampled flicker FM across its band, reading
lowest at the upper end where the ladder stops.

### Flicker PM

The same construction shifted up by one integration yields flicker PM
states. Markov phase processes ``p_j`` of variance
``σ^2 = h_1 \ln 10/(4π^2)`` add to each reading rather than to the clock
phase,

```math
z_k = x(kτ_0) + \sum_j p_j(kτ_0) + v_k ,
```

so flicker PM remains measurement noise with memory rather than clock
noise, allowing the filter to estimate ``p_j`` and separate them from the
phase. Any variance that the ladder lacks at ``τ_0`` is added to ``R`` as
white PM, giving a ladder from ``τ_0`` that stays between 0.99 and 1.03
times the Allan deviation of sampled flicker PM across its band. While the
paper treats only flicker FM in a filter without measurement noise, Markov
states in the readings are specific to this package.

```@example clockmodel
clock_model(h; tau0 = 1.0)
```

### Where the states sit

States are placed only where a flicker component is significant. The band
for each flicker runs from the first to the last ``τ``, between ``τ_0``
and `tau_max`, where it contributes at least a quarter of the model's
Allan variance.

Time constants start at the lower end and rise by decades until reaching
the upper end, requiring ``1 + ⌈\log_{10}(τ_2/τ_1)⌉`` states for a band
from ``τ_1`` to ``τ_2``. A flicker component that never reaches a quarter
of the variance receives no states, though `fm_band` and `pm_band` can
place states manually.

| Clock | Band | States |
|:---|:---|---:|
| maser: white FM ``10^{-12}`` at 1 s, flicker floor ``1.5 × 10^{-13}``, random-walk FM from ``2 × 10^4`` s | 18 s to 56 000 s | 5 |
| quartz: flicker floor ``10^{-12}`` from 1 s, random-walk FM from 3000 s | 1.3 s to 7500 s | 5 |
| white FM ``10^{-12}`` at 1 s, flicker floor ``10^{-14}``, random-walk FM from 390 s | none | 0 |

A band starting above ``τ_0`` leaves the ladder incomplete at its lower
end because other noises hold three quarters of the variance there. Across
seven complete models, with one or both flickers and with or without
random-walk FM, the Allan deviation stayed between 0.94 and 1.03 times
that of the target power law from ``τ_0`` to `tau_max`.

### What the states buy

The figures in this section come from simulation on records of 65 536
samples at 1 s from [`noise_gen`](@ref).

**Flicker FM.** Two clocks, 256 records each, had models fitted to the
whole record with [`powerlaw_fit`](@ref), and the Kalman predictor of
[`holdover`](@ref) was started after 8192 s. The four models are
`clock_model(fit)` of a fit with `alphas = [2, 0, -2]`, the same model
retuned on the record by [`tune_q`](@ref),
`clock_model(fit; flicker = false)` of the default fit, and
`clock_model(fit)` of the default fit.

The first table gives the median RMS prediction error at 10, 100, 1000,
and 10 000 s divided by that of the true levels with states.

| Model | Maser | Quartz |
|:---|:---|:---|
| fit without a flicker FM term | 1.01, 1.10, 1.36, 1.51 | 1.06, 1.26, 1.43, 1.27 |
| the same, retuned | 1.02, 1.13, 1.41, 1.55 | 1.07, 1.29, 1.45, 1.28 |
| default fit, flicker FM left out | 1.10, 1.15, 1.09, 1.22 | 1.25, 1.27, 1.40, 1.25 |
| default fit, flicker FM kept | 1.00, 1.00, 1.00, 1.04 | 1.00, 1.00, 1.00, 1.00 |

The second table gives the ratio of the median RMS error to the error
predicted by the filter.

| Model | Maser | Quartz |
|:---|:---|:---|
| fit without a flicker FM term | 1.08, 1.06, 0.58, 0.24 | 1.09, 0.71, 0.31, 0.14 |
| the same, retuned | 1.07, 0.96, 0.49, 0.20 | 1.03, 0.63, 0.28, 0.13 |
| default fit, flicker FM left out | 1.4, 2.4, 3.8, 2.7 | 9.1, 7.5, 3.4, 1.6 |
| default fit, flicker FM kept | 1.04, 1.02, 1.02, 1.04 | 0.99, 1.00, 1.01, 0.99 |

The standard error of a median is 0.03 or less in the first table and
2.5 % or less in the second, except for the maser with its flicker FM
omitted, where it reaches 8 % at 1000 s and 20 % at 10 000 s.

- **Omitted flicker term (`alphas = [2, 0, -2]`):** Without a flicker FM
  term, the fit spreads the flicker noise across white and random-walk FM.
  Its predictions are up to 51 % worse, and at long horizons the filter
  overpredicts its error by a factor of 4 to 7.
- **Retuned two-state model ([`tune_q`](@ref)):** Retuning the two levels
  by maximum likelihood does not bring long predictions closer to the
  true-state model, leaving them 2 to 55 % worse. The predicted
  uncertainty matches at one sample ahead, where `tune_q` fits the
  levels, but overpredicts the actual error by a factor of 2 to 8 at 1000
  and 10 000 s.
- **Flicker FM fitted but omitted (`flicker = false`):** Removing the
  fitted flicker FM noise causes the filter to underestimate its error by
  a wide margin. At 10 000 s on the maser, the ratio depended on how much
  random-walk FM each fit found, lying between 1.4 and 30 in four records
  out of five; in 3 of the 256 quartz records, the fit placed all FM noise
  into the flicker term, leaving no clock noise and causing the filter to
  underpredict its error by thousands of times.
- **Full model with Markov states:** Keeping the fitted flicker FM states
  keeps predictions within 4 % of the true-level model and keeps predicted
  errors within 5 % of the realized error.

Because the decade-spaced ladder is an approximation, a long record
resolves its residual mismatch. [`innovation_check`](@ref) failed every
model in the tables on every record except the true-level model with
states, which had a lag-1 autocorrelation of 0.017 on the maser and −0.017
on the quartz against a test bound of ±0.0077.

When states spanned from ``τ_0`` to the record length instead of the
default band, the test passed on 225 of the 256 maser records, while
median predictions changed by 0.3 % at 10 000 s and less below it. On
the quartz clock, whose default band already starts near ``τ_0``, nothing
changed.

**Flicker PM.** In the four cases of [Flicker PM in the readings](@ref),
the innovations of the model with states had 0.98 to 0.99 of the expected
variance and a lag-1 autocorrelation of −0.009 to −0.014, compared with
0.28 to 0.63 for the folded model. That residual correlation remains
outside the check's bound, so the test passed on only 4 of the 64 records.

Compared with the folded model, Markov states improved one-step-ahead
reading predictions by 4 and 10 % at 3.2 ps and by 15 and 25 % at 32 ps,
with gains of 0.5 to 6 % at 10 s and 0.3 to 2 % at 100 s. The phase
estimate itself improved less, with RMS error 2 to 8 % smaller than the
folded model (which was itself 2 to 8 % smaller than using white PM alone
as ``R``), because the slow part of flicker PM cannot be distinguished
from clock phase by any of the three models.

**In a time scale.** In the `:greenhall` time scale of three equal clocks
with flicker PM on the readings of two, adding states kept the weights
equal and changed the Allan deviation of the implicit ensemble mean by at
most 0.2 %. The scale read at the clock without flicker PM was 11 to 14 %
quieter at 16 to 64 s than with the folded model, 16 % noisier at 1 s, and
identical from 1000 s onward.

Among unequal clocks, the weights shifted: adding flicker PM of 35 times
the quietest clock's Allan deviation at ``τ_0`` reduced that clock's
weight from 0.76 to 0.75 with the folded model and to 0.69 with states.

The state levels are only as accurate as the underlying fit. At the
longest ``τ`` of a short record, flicker FM and random-walk FM remain
difficult to distinguish.
