# Preprocessing

These functions prepare a record for analysis by removing a trend,
filling missing samples, and finding or replacing outliers. Each returns a
new record without modifying its input.
[Gaps, outliers and drift](../guide/preparing.md) explains when each step
is needed and what biases or artifacts it can introduce.

[`read_phase`](@ref) and [`read_frequency`](@ref) apply the first two
while they read, with the keywords `detrend` and `fillgaps`, and
[`read_data`](@ref) the second.

```@docs
detrend
fillgaps
find_outliers
remove_outliers
```

## Gap filling

A gap of ``n`` samples takes the ``n`` samples before it, reversed in time
and inverted in sign. A straight line is added so that the low-pass
filtered fill meets the filtered data at both ends (the paper's Appendix;
its Eq. (3) is the filter, with the constant of the authors' script,
[Champagne et al. (2021)](@cite champagne-2021-gap-filling-script)). The
gaps are taken in the paper's order, in the five steps of the authors'
preprint
([Howe et al. (2021), Sec. II-D](@cite howe-2021-imputation-algorithm)),
which adds the first step and the passing over of the fifth:

1. A gap of one sample takes the mean of its neighbors.
2. The gap after the longest run of data is filled first,
3. then each gap in turn to the end of the record, so a fill may rest on
   an earlier one.
4. The record is reversed and steps 2 and 3 are run again, which fills the
   gaps before the longest run from the data after them.
5. Where the run before a gap is shorter than the gap, the samples come
   from the run after it, and half from each side where both are shorter.
   Where neither holds half, the gap is passed over and returned to after
   step 4.

The steps repeat until no gap remains. An `ErrorException` is thrown if an
iteration fills no gaps, because the gaps exceed the available surrounding
data.

The reflected samples carry the noise of the record only where the series
that is filled lies between white noise and a random walk. In a smoother
series, such as the phase of flicker or random-walk FM, the joins stand out
of the noise. In a rougher one, such as the frequency of white or flicker
PM, the error of the level at a join adds up across the gap. The papers
prescribe neither the series nor the length of the filter, and this
package sets both from the record:

- **Series.** `form=:auto` reads the two-sample deviation of the frequency
  samples past the gaps, at the averaging factors ``m = 1, 2, 4, …`` that
  are supported by at least ``8m`` terms. The frequency is filled when that
  deviation has nowhere fallen to ``1/\sqrt{2}`` of its value at ``τ_0``,
  the fall of white FM in one octave, or has risen more than 10 % above
  its minimum by the last factor, which indicates flicker or random-walk
  FM. Otherwise the phase is filled.
- **Filter.** The script's filter averages over about 16 samples. Here it
  averages over the longest of those factors at which the two-sample
  deviation of the series being filled is within 10 % of its lowest value.
- **Trend.** A least-squares parabola in phase, or line in frequency, is
  set aside while the series is filled and put back after. The filter
  mirrors each block of samples at its ends, and a slope would pull the
  filtered ends off the data. In simulation a phase record with a
  frequency offset of ``100σ_y(τ_0)`` and one gap of 30 %, filled with the
  script's filter and the trend left in, read 48 times high at ``τ_0``.

### Differences from the reference script

Five implementation details intentionally differ from the reference script.
The reference script fills the gaps before the longest run from the data
before them, without the reversal of step 4. Its filter gain is one bin
off in the mirrored half of the spectrum, and its line stops short of the
end offset. Where half the fill comes from each side, it filters the left
half twice and adds a middle sample only for gaps of 4j + 1 samples, and
it filters whole runs for the levels beside a gap, whereas this
implementation filters only a local window around each gap.

!!! warning "A filled record is not the record"
    Fill only for a function that needs a complete record, such as the
    spectra, the total, Thêo, parabolic, and dynamic deviations, and the
    cross estimators. The Allan and Hadamard deviations, their modified
    and time forms, and [`tierms`](@ref) omit terms that reference a
    missing sample without introducing bias, and [`mtie`](@ref) takes the
    peak-to-peak of the valid samples in each window (see
    [Timestamps and gaps](@ref)).

    In simulation (4096 samples; the five power-law noises and seven sums
    of two of them; phase and frequency records; one to six gaps removing
    up to 30 % of the record; with and without a frequency offset and
    drift; the mean of 1000 records each) the Allan deviation of the
    filled record was within 6 % of that of the whole record from ``τ_0``
    to ``256τ_0``, and within 10 % at ``256τ_0`` for a gap of 30 % at the
    end of the record. The modified Allan deviation was within 4 % up to
    ``16τ_0``. Gap filling does not preserve three features:

    - The modified Allan deviation of white PM at long ``τ``, which
      resolves an error of level that the Allan deviation does not. With
      30 % of the record missing it read up to 1.3 times high at
      ``256τ_0``, and 1.9 times for a frequency record with six gaps.
    - The phase step across a gap of a frequency record, so that the
      errors of many gaps add. With gaps of 1 to 12 samples removing a
      fifth of a frequency record, white PM read 1.3 and 1.9 times high
      in the Allan deviation at ``64τ_0`` and ``256τ_0`` (4.7 and 19 times
      in the modified one), flicker PM 1.5 times high at ``256τ_0`` and
      white FM 7 % high, and white PM with flicker FM read 14 % low there.
      The same gaps in a phase record left the Allan deviation within 9 %.
    - A periodic term above the noise floor. On a phase record of
      white FM with a sine in the frequency, of period 512 samples and
      amplitude ``3σ_y(τ_0)``, the Allan deviation read 1.15 times high
      and the modified one 1.39 times at ``256τ_0`` across one gap of
      30 %, where the frequency is filled (1.00 with `form=:phase`). Past
      gaps of 1 to 12 samples, where the phase is filled in nine records
      in ten, it read 1.44 times high at ``τ_0`` (1.00 with
      `form=:frequency`), and 1.05 times at a third of that amplitude.
      Remove any strong periodic component before filling and restore it
      afterward.

    The choice of series matters most where gaps are many. Random-walk FM
    filled as phase read 1.4 times high at ``τ_0`` with one gap of 30 %
    and 12 times with the short gaps above. A frequency record of white PM
    filled as frequency read 1.9 and 5 times high at ``256τ_0``.

## Frequency drift

[`drift_fit`](@ref) fits a model to the fractional frequency of a record
and reports the drift rate with its standard error. Five estimators are
available for linear drift, each suited to a different dominant noise
type. [`drift_fit`](@ref) estimates the drift without modifying the record,
whereas [`detrend`](@ref) subtracts a fitted line, parabola, or `DriftFit`
model.

### Drift models

- `:linear`, ``y(t) = a + bt``: a constant drift ``b``.
- `:quadratic`, ``y(t) = a + bt + ct^2``: a drift that changes linearly
  with time.
- `:log`, ``y(t) = a\ln(1 + bt) + c``: the stabilization of an oscillator.
- `:diffusion`, ``y(t) = a + b\sqrt{t + c}``.

The linear, log, and diffusion models are the frequency drift models of
[SP1065 §5.22](@cite riley-2008-sp1065) and of the Drift function of
[Stable32](@cite hamilton-2008-stable32-manual); the constant ``c`` of the
log model is in the form its test suite reports. ``t`` runs from 0 at the
first sample, so ``a`` of the linear model is the frequency there.
Stable32 counts the samples from 1 and reports the intercept one sample
interval earlier; the slope is the same.

### Drift fitting methods

`method` chooses the estimator of the linear model; the other models take
`:frequency_fit`. With ``N`` phase samples ``x_n`` at the interval ``τ_0``
and ``M = N - 1`` frequency samples ``y_n``:

| `method`             | Drift ``b``                                    | Least variance on |
|:---------------------|:-----------------------------------------------|:------------------|
| `:frequency_fit`     | slope of the least-squares line through ``y``  | white FM          |
| `:phase_fit`         | ``2c`` of the least-squares parabola ``a + bt + ct^2`` through ``x`` | white PM |
| `:bisection`         | difference of the mean frequencies of the two halves of the record, over half its length | |
| `:second_difference` | mean of the second differences of ``x``, over ``τ_0^2`` | random-walk FM |
| `:four_point`        | the four-point estimator, below                |                   |

These are the Linear Fit and Bisection Fit of Stable32 for frequency data
and its Quadratic Fit, Avg of 2nd Diffs and 3-Point Fit for phase data
([SP1065 §5.21 and §5.22](@cite riley-2008-sp1065)); the three-point fit
and the bisection are one estimator, ``4[x_N - 2x_{mid} + x_1]/T^2`` on a
record of length ``T`` with an odd number of phase samples
([Weiss and Hackman 1992, Eq. (1)](@cite weiss-1992-three-point)). The
four-point estimator of
[Greenhall 1997, Eq. (3)](@cite greenhall-1997-drift-estimator) is not in
Stable32. With ``w_n = \sum_{j \le n} x_j``, ``n_1`` the integer nearest
``N/10`` and ``r = n_1/N``, it is

```math
b = \frac{6}{N^3 τ_0^2\, r(1 - r)}
    \left[w_N - w_0 - \frac{w_{N-n_1} - w_{n_1}}{1 - 2r}\right].
```

Every method returns the true drift on a record without noise. On a noisy
record the variance of the estimate depends on the noise, and
[Greenhall 1997, Table 1](@cite greenhall-1997-drift-estimator) gives it
for each method and power-law noise. The variance of the bisection is
within a factor 1.4 of the least on white FM, flicker FM, and random-walk
FM. That of the four-point estimator is within a factor 1.6 of the least
on all five noises, white PM to random-walk FM. At a given record length,
the variances of the bisection and of the frequency fit on white PM, and
that of the mean second difference on white FM, grow with the number of
samples.

### Standard errors of drift estimates

The standard errors of `:frequency_fit` and `:phase_fit` are those of
least squares, from the scatter of the residuals, and that of
`:second_difference` is the standard deviation of the mean of the second
differences ([Barnes 1983, §II to §IV](@cite barnes-1983-drift)). Each
standard error assumes the noise type for which its estimator has minimum
variance. On a redder noise it is too small, as on a record with flicker
FM or random-walk FM: on the quartz oscillators of Barnes 1983, Table 6,
about 17 times for the fit to phase and 5 times for the fit to frequency.
On a whiter noise it is too large. The deviation of the residuals shows
whether they are white.

`:bisection` and `:four_point` have no standard error computed from the
record (`NaN`). On a record of length ``T`` their variances are

```math
\frac{8}{T^2}\,σ_y^2\!\left(\frac{T}{2}\right)
\qquad\text{and}\qquad
\frac{A^2}{T^2}\,\mathrm{Mod}\,σ_y^2\!\left(\frac{T}{3}\right),
\quad 3.14 \le A \le 3.80,
```

for any of the five noises
([Weiss and Hackman 1992, Eq. (7)](@cite weiss-1992-three-point);
[Greenhall 1997, §5](@cite greenhall-1997-drift-estimator)), with the
deviations of the record less its true drift. The record itself cannot
measure them at these averaging times, so they are extrapolated from the
deviations at shorter ones based on the identified or assumed noise type.

### Missing readings in drift fits

A `PhaseData` record is differenced to frequency first, except for
`:phase_fit` and `:four_point`, and missing samples are skipped.
`:four_point` needs a record without gaps, and so does `:phase_fit` of a
`FrequencyData` record, which is integrated to phase.

```@docs
drift_fit
DriftFit
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> y = FrequencyData(1e-9 .+ 2e-15 .* (0:999), 1.0);

julia> round(drift_fit(y).rate; sigdigits=4)
1.728e-10

julia> round(drift_fit(y; method=:four_point).rate; sigdigits=4)
1.728e-10

julia> x = PhaseData([2.0 + 3k + 0.5k^2 for k in 0:10], 1.0);

julia> r = detrend(x, drift_fit(x; method=:bisection));

julia> maximum(abs, r.x .- 2.0) < 1e-12
true
```
