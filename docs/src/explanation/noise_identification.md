# Noise identification

The confidence interval of a deviation depends on which power-law noise
dominates at that averaging time, and so do the bias corrections of the
total and Thêo estimators ([SP1065 §5.5.1](@cite riley-2008-sp1065)).
Unless the noise type is stated, every estimator finds it from the record
with [`identify_noise`](@ref), one averaging time at a time. This page
describes the tests, where the package departs from the published
procedure, and how far a label can be trusted.

## What depends on the label

The label sets the equivalent degrees of freedom (EDF) of the estimate.
Here is one Allan deviation, at 16 averaged points of a 1024-point record,
under each label in turn:

```@example noiseid
using SigmaTau, Random

p = noise_gen(PhaseData, 1024, 1.0; sigma1 = Dict(:WFM => 1e-12), rng = Xoshiro(1))
for n in (:WPM, :FPM, :WFM, :FFM, :RWFM)
    r = adev(p, [64]; noise = n)
    lo, hi = round.((ci_lower(r)[1], ci_upper(r)[1]) ./ r.dev[1]; digits = 2)
    println(rpad(n, 6), "EDF ", lpad(round(r.edf[1]; digits = 1), 5),
            "   interval ", lo, " to ", hi, " of the estimate")
end
```

Taking one FM noise for another moves the interval a little. Taking FM for
PM makes it several times too narrow: the overlapping terms of the estimate
are nearly uncorrelated under white PM, so its EDF follows the record
length and not the number of averaged points. The rules below are weighted
against that mistake.

## The lag-1 autocorrelation test

The main test is that of
[Riley and Greenhall (2004)](@cite riley-2004-lag1-acf), also given in
[SP1065 §5.5.5 and §5.5.6](@cite riley-2008-sp1065). For averaging factor
``m``:

1. The phase is decimated by ``m``, which leaves the phase record at sample
   interval ``mτ_0``, and a least-squares quadratic is removed from it, as
   allantools does.
2. The lag-1 autocorrelation ``r_1`` of the series gives
   ``δ = r_1/(1 + r_1)``.
3. If ``δ ≥ 0.25`` the series is differenced and step 2 repeated, up to
   `dmax` times: twice for the Allan family, three times for the Hadamard
   family.
4. After ``d`` differences the exponent of the noise is
   ``α = 2 - 2(δ + d)``.

The estimate is a real number. On the unsampled record (``m = 1``) it is
rounded to the nearest integer, following the published procedure. The test
is reliable from about 30 points ([SP1065 §5.5.6](@cite riley-2008-sp1065)),
and it is used while ``N/m ≥ 30``.

Samples farther than five standard deviations from the mean of the record
are left out of the test.

## Decimated records

The test is derived for discrete-time noise with the spectrum
``(2 \sin πf)^{-2δ}``. A record decimated by ``m ≥ 2`` behaves as a
continuous process read at intervals, and on three noise types the
difference is large enough to change the label. The package allows for
each.

**Flicker FM and random-walk FM.** The second differences of decimated
phase have lag-1 correlations of ``(9 \ln 3 - 16 \ln 2)/(8 \ln 2) ≈ -0.217``
and 1/4 on these two noise types, whereas the discrete-time model gives −1/3
and 0. The estimate therefore settles on ``α = -1.45`` and −2.4 instead of
−1 and −2. After a third difference it reads −3.0, −3.93, and −4.57 on
random-walk, flicker-walk, and random-run FM, matching the generalized
autocovariances of
[Greenhall and Riley (2003)](@cite greenhall-2003-edf-stability).

For ``m ≥ 2``, the limits between the FM labels are placed halfway between
those readings at −0.72, −1.92, −3.46, and −4.25, rather than at the
half-integers. Rounding at −1.5 cuts through the middle of the flicker FM
distribution: in simulation (4096 points), flicker FM keeps its label in
71 % of records at ``m = 8`` and 48 % at ``m = 64`` with rounding, compared
to 100 % and 87 % with these limits.

**Flicker PM.** Decimation whitens flicker PM. On records of 16 384
points, the lag-1 estimate averages 1.0 at ``m = 1``, 1.5 at ``m = 16``, and
1.8 at ``m = 256``, so the lag-1 test by itself mislabels flicker PM as
white PM in 45 % of records at ``m = 16`` and 94 % at ``m = 256``. Starting
at ``m = 4``, any white PM result is therefore checked with ``R(n)``, the
ratio of the modified to the plain Allan variance
([SP1065 §5.5.2 and §5.10](@cite riley-2008-sp1065)), which uses every
sample of the record.

Because ``R(n)`` equals ``1/m`` on white PM and falls only as ``1/\ln m``
on flicker PM, a result closer to the flicker PM value is relabeled as
flicker PM. With this check, flicker PM retains its label in 99 % or more
of those records, while white PM is mislabeled in at most 0.3 %.

**PM or FM.** With few decimated points, the lag-1 test can mistake FM for
PM, which causes overly narrow intervals. In simulation (8192 points), white
FM was mislabeled as PM in 8 % of records at 64 points and 22 % at 32
points. By contrast, ``R(n)`` equals 1/2, 27/40, and 33/40 on white,
flicker, and random-walk FM, compared to 0.26 on flicker PM at ``m = 16``
and smaller values at larger ``m``.

From ``m = 16`` onward, a PM result stands only if ``R(n)`` is closer to
its flicker PM value than to 1/2; otherwise it is reported as white FM.
Together with the conditions below 30 points in the next section, this rule
prevented any of 1500 simulated white FM records from being labeled PM at
any averaging factor from 64 to 2048.

## Fewer than 30 averaged points

Below 30 points the lag-1 estimate is too noisy, and the package turns to
the ``B_1`` ratio, as [Stable32](@cite hamilton-2008-stable32-manual) does.
``B_1`` is the standard variance of the ``m``-averaged frequency values
divided by their Allan variance. Its expected value depends on the number
of values ``N`` and on the slope ``μ`` of the Allan variance, ``σ_y^2(τ) ∝
τ^μ`` ([SP1065 §5.5.2 and §5.7](@cite riley-2008-sp1065)):

```math
B_1(N, μ) = \frac{N\,(1 - N^{μ})}{2\,(N - 1)\,(1 - 2^{μ})} ,
```

which is ``N/2`` on random-walk FM, ``N \ln N / (2 (N-1) \ln 2)`` on
flicker FM, 1 on white FM, and ``2(N+1)/(3N)`` on PM. The measured ratio is
compared with the geometric means of neighboring values, and a PM result is
split into white and flicker PM with ``R(n)``. The test stops at
random-walk FM.

Three choices here are specific to this package.

- **The length ``N``.** The expected ratios are evaluated at the number of
  averaged values used to compute ``B_1``, matching the definition of
  ``N``. Passing `identify_noise(...; b1_length=:record)` evaluates them at
  the full record length instead, matching Stable32 more closely. At the
  full record length, the random-walk FM threshold lies above what a few
  values can reach: in simulation (1024 points, 6 to 24 averaged values),
  record-length thresholds find random-walk FM in no record and flicker FM
  in 0 to 29 %, whereas the default finds them in 48 to 76 % and 22 to 77 %
  (with white FM accuracy changing from 93 to 100 % down to 65 to 97 %).
- **A floor of 6 values.** With 2 to 4 values the ratio is unreliable, so
  below 6 averaged values the label from ``⌊N/6⌋`` (the longest averaging
  factor with at least 6 values) is reused. The threshold of 6 comes from
  simulation rather than from the literature.
- **Two conditions for PM.** In a sum of power-law noises, the dominant
  type only becomes redder toward longer ``τ``. A result from fewer than 30
  points is therefore labeled PM only if the result at ``⌊N/30⌋`` (the
  longest averaging factor with at least 30 points) is PM, and ``R(n)`` at
  ``m`` agrees. With 6 points or more, ``R(n)`` must fall below the midpoint
  of ``1/m`` and 1/2 (where white PM and white FM hold equal shares of the
  Allan variance) to distinguish white PM from flicker PM. With fewer than
  6 points, ``R(n)`` must fall on the white PM side of the limit between
  the two PM types, evaluated at ``⌊N/4⌋`` when ``m`` is larger. Below
  ``m = 16`` (reached with fewer than 30 points only on records shorter than
  480 samples), a PM result from the ``B_1`` test substitutes for ``R(n)``.
  Every other result takes the FM type from the ``B_1`` ratio, mapping a PM
  result from ``B_1`` to white FM.

These conditions protect against both errors. Neither is FM noise labeled PM
from a handful of points, nor is white PM mislabeled FM: in simulation
(1024 points), the ``B_1`` ratio by itself mislabels white PM as FM in one
record in six at 16 averaged points and one in three at 8, applying an FM
bias factor to PM noise in total estimators, whereas these conditions
preserve the white PM label down to 2 points.

The cost falls on flicker PM with fewer than 6 averaged points, which is
labeled white FM in 78 % of 1024-point records and 86 % of 8192-point
records, and never flicker PM. Its confidence interval becomes wider as a
result, and the total, modified total, and Hadamard total variances read
19 %, 10 %, and 25 % high at 4 points.

With `b1_length=:record`, neither the floor nor the PM conditions apply, so
the ``B_1`` result stands subject only to the ``R(n)`` check of the
previous section. Passing `identify_noise(...; b1=false)` disables the
``B_1`` ratio altogether, returning the FM type found at ``⌊N/30⌋``
whenever fewer than 30 points remain.

With `remove_drift=true` (the default) and `b1_length=:averaged`, the
``B_1`` fallback removes the least-squares quadratic from the phase record
and compares the sample variance of all overlapping ``m``-averaged frequency
values against the overlapping Hadamard variance ``\mathrm{HVAR}(τ)``, using
expectations fitted to the quadratic forms of that drift-invariant ratio
(within 5 % of the exact values from 6 averaged values up) rather than the
undetrended SP1065 limits. This recovers random-walk FM
identification (which quadratic detrending lowers by 2.5× against the
undetrended Allan-variance ``B_1`` limits) while keeping the label invariant
to linear frequency drift. Passing `remove_drift=false` evaluates the
undetrended SP1065 ``B_1`` ratio directly. Note that deterministic drift
still enters the Allan deviation itself; remove it with [`detrend`](@ref)
when estimating noise stability.

## The Hadamard family

The Hadamard estimators converge for two more noise types, flicker-walk FM
(``α = -3``) and random-run FM (``α = -4``), so their labels are found with
up to three differences ([SP1065 §5.5.6](@cite riley-2008-sp1065)). They
are also blind to linear frequency drift, and by default their labels are
too: the noise type is identified on the record less its least-squares
quadratic.

The ``B_1`` ratio is not used on that detrended record, because its published
limits assume the drift remains in the data: in simulation at 16 averaged
values, removing the quadratic lowered the mean ratio from 7.8 to 3.2 on
random-walk FM and from 2.2 to 1.7 on flicker FM. Moreover, the ``B_1``
test stops at random-walk FM, two types short of what the Hadamard family
converges for.

With fewer than 30 averaged points, an FM label therefore reuses the label
found at ``⌊N/30⌋`` (the longest averaging factor with at least 30 points),
and a PM label remains subject to the two conditions above. Any transition
from one FM type to another beyond that averaging time is not detected
automatically; specify it with `noise`.

Passing `remove_drift=false` to [`hdev`](@ref), [`mhdev`](@ref),
[`htdev`](@ref), [`htotdev`](@ref), or [`mhtotdev`](@ref) identifies the
noise on the unmodified record with the ``B_1`` ratio, matching Stable32.
The deviation itself is unchanged except through the bias factor of
`htotdev` and `mhtotdev`, which depends on the label.

In simulation on white FM with a drift that dominates the Allan deviation
at the longest averaging times, the default labeled 16, 8, and 4 averaged
values white FM in 98 % of records, whereas `remove_drift=false` labeled
them random-walk FM in every record. Conversely, on flicker-walk and
random-run FM, `remove_drift=false` identified neither type below 30
points, whereas the default kept the labels found at 30 points (see the
tables below).

## How far to trust a label

Share of simulated records of pure noise (8192 points, 2000 records per
type for the Allan family and 1000 for the Hadamard family) in which the estimator reports the true type, by the number of
averaged points ``N/m``. Sampling error is about 1.5 points.

| Allan family | 128 | 64 | 32 | 16 | 8 | 4 |
|:---|---:|---:|---:|---:|---:|---:|
| white PM | 100 | 100 | 100 | 99 | 99 | 99 |
| flicker PM | 100 | 99 | 98 | 97 | 95 | 0 |
| white FM | 100 | 100 | 99 | 89 | 73 | 64 |
| flicker FM | 98 | 86 | 55 | 62 | 33 | 23 |
| random-walk FM | 100 | 98 | 90 | 69 | 54 | 49 |

| Hadamard family | 128 | 64 | 32 | 16 | 8 | 4 |
|:---|---:|---:|---:|---:|---:|---:|
| white PM | 100 | 100 | 100 | 100 | 100 | 100 |
| flicker PM | 100 | 99 | 98 | 98 | 96 | 0 |
| white FM | 100 | 100 | 99 | 100 | 100 | 100 |
| flicker FM | 98 | 86 | 51 | 51 | 51 | 51 |
| random-walk FM | 98 | 92 | 82 | 82 | 82 | 82 |
| flicker-walk FM | 98 | 90 | 72 | 72 | 72 | 72 |
| random-run FM | 100 | 98 | 88 | 88 | 88 | 88 |

From 64 points up the label is right in at least 86 % of records. Flicker
FM is the hard case throughout: at 32 points the lag-1 test finds it in
half of the records. Below 30 points the Hadamard family repeats the FM
label found at 30, an FM label of the Allan family is weak evidence of the
type, and flicker PM is not found with fewer than 6 points.

The confidence intervals hold up better than the labels, because an
incorrect label is usually a neighbor. In the same simulation, the 68.3 %
interval of the Allan, modified Allan, Hadamard, and modified Hadamard
deviations (with automatic noise identification) holds the true value in
64 to 76 % of records across every FM noise and every ``N/m`` in the
tables, with the low end on Allan deviation of random-walk FM at 8 and 4
points.

On PM noise, coverage is 66 to 73 % at 32 points or more and 66 to 78 %
below, with one exception: at 4 points, Allan and Hadamard deviations of
flicker PM are labeled white FM and hold the true value in 96 % of records.
Those intervals are conservative and wide, with an upper-to-lower limit
ratio of 2.2 and 2.6 compared to 1.25 and 1.3 under the true label.

A record whose noise type changes is harder, because near the crossing no
label is right. On simulated records where white or flicker PM gives way
to FM between 1/64 and 1/8 of the record, the 68.3 % interval of the
Allan, Hadamard, and total deviations held the true value in 64 to 96 % of
records at 16 to 4 averaged points, and that of the modified total and
Hadamard total deviations in 58 to 86 %.

Three things a label is not:

- It is not a component of the record. Where two noise types cross, the
  test reads the type between them, as the example below shows.
- It is not evidence of noise. A periodic or wandering term moves the
  labels near its time scale: in simulation a sinusoid on white FM was read
  as flicker FM and random-walk FM at averaging times a sixteenth and an
  eighth of its period.
- It is not shared between the families. The Allan and Hadamard families
  identify the noise separately and can differ at the same ``τ``.

```@example noiseid
p = noise_gen(PhaseData, 16384, 1.0; sigma1 = Dict(:WFM => 1e-12, :RWFM => 1e-14),
              rng = Xoshiro(1))
r = adev(p)
foreach((τ, n) -> println(lpad(Int(τ), 5), " s  ", n), r.tau, r.noise_type)
```

The record holds white FM and random-walk FM that cross near
``τ = 100`` s, and no flicker FM.

## Stating the noise type

When the noise type is known, state it. Every estimator that reports an
interval takes `noise`:

```@example noiseid
r = adev(p, [64, 128, 256]; noise = :WFM)
println(join(r.noise_type, " "))
```

| `noise` | Label at each ``τ`` |
|:---|:---|
| `:auto` | identified from the record (the default) |
| a label, such as `:WFM` | that type everywhere |
| a vector of labels | one per averaging factor |
| a [`PowerLawFit`](@ref) | the strongest component of the fitted model at that ``τ`` |

A fitted model gives labels that change once, at the crossing, with no
flicker FM between:

```@example noiseid
f = powerlaw_fit(p; alphas = [0, -2])
println(join(adev(p; noise = f).noise_type, " "))
```

The CLI accepts `--noise auto`, `--noise fit`, or a label, and the Explorer
provides the same choice under **Noise type**. A noise type redder than an
estimator supports counts as the reddest type it converges for; for example,
passing `:RRFM` to [`adev`](@ref) is treated as `:RWFM`.

[Coming from Stable32](../guide/from_stable32.md) lists the points at which
these labels differ from Stable32's, with the option that reproduces each
where there is one.
