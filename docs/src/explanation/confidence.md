# Confidence intervals

A deviation computed from a finite record is an estimate, and its last
points rest on a handful of independent averages. Every estimator except
[`mtie`](@ref) and [`tierms`](@ref) therefore reports, at each averaging
time, the equivalent degrees of freedom (EDF) of its variance estimate and
a confidence interval. This page gives the interval, the EDF model behind
each estimator with its source, and how well the intervals hold in
simulation.

## The χ² interval

The variance estimates of stability analysis are treated as χ² variables
([SP1065 §5.3](@cite riley-2008-sp1065)): if ``σ^2`` is the true variance
and ``s^2`` its estimate with ``ν`` degrees of freedom, ``ν s^2/σ^2``
follows the χ² distribution with ``ν`` degrees of freedom. The two-sided
interval for the deviation at confidence level ``p`` is then

```math
s\,\sqrt{\frac{ν}{χ^2_{(1+p)/2}(ν)}} \;\le\; σ \;\le\;
s\,\sqrt{\frac{ν}{χ^2_{(1-p)/2}(ν)}} ,
```

where ``χ^2_q(ν)`` is the ``q`` quantile of that distribution
([SP1065 §5.3.2, Eq. (45)](@cite riley-2008-sp1065)). This is
[`confidence_intervals`](@ref). The EDF need not be an integer, and any
positive value gives an interval.

The default level is 68.3 %, the one-sigma level usual on stability plots.
`confidence` changes it:

```@example conf
using SigmaTau, Random

p = noise_gen(PhaseData, 4096, 1.0; sigma1 = Dict(:WFM => 1e-12), rng = Xoshiro(1))
adev(p, [1, 16, 256, 1024]; confidence = 0.95)
```

The interval is not symmetric. A χ² distribution with few degrees of
freedom has a long upper tail, so at the last point of the table the upper
limit lies several times farther from the estimate than the lower one. An
error bar of plus or minus one standard error would misstate both.

[`ci_lower`](@ref) and [`ci_upper`](@ref) return the limits as vectors.
Passing `ci=false` skips the EDF, the confidence interval, and noise
identification when no bias factor depends on it, which is faster when only
the deviation is needed.

## Equivalent degrees of freedom

The EDF is the ``ν`` for which the χ² distribution has the mean and
variance of the estimate,
``ν = 2\,E[s^2]^2 / \mathrm{Var}[s^2]``
([Greenhall and Riley (2003), Eq. (1)](@cite greenhall-2003-edf-stability)).
It depends on the estimator, on the noise type, which sets how strongly the
terms of the estimate are correlated, on the averaging factor and on the
record length ([SP1065 §5.4](@cite riley-2008-sp1065)). It falls as ``τ``
grows, and it is the reason for preferring one estimator to another at long
``τ``:

```@example conf
using Plots

plt = plot(xscale = :log10, yscale = :log10, xlabel = "τ (s)", ylabel = "EDF",
           legend = :bottomleft, size = (640, 380))
for (est, name) in ((adev, "ADEV"), (mdev, "MDEV"), (totdev, "TOTDEV"), (theo1, "Thêo1"))
    r = est(p; noise = :WFM)
    plot!(plt, r.tau, r.edf; label = name, marker = :circle, markersize = 3)
end
r = theo1(p; noise = :WFM, correct_bias = false)
plot!(plt, r.tau, r.edf; label = "Thêo1, bias not removed", linestyle = :dash)
plt
```

The record is white FM of 4096 points. At ``τ = 1024`` s (a quarter of the
record), the Allan deviation has 4 degrees of freedom and the total
deviation has 6.

Thêo1 has 19.5 degrees of freedom at 768 s and 8.5 at 1536 s before bias
removal, and 7.8 and 3.3 as [`theo1`](@ref) returns it, because the ratio that
removes the bias is an estimate as well
([How well the intervals hold](@ref) gives the model).

[`calculate_edf`](@ref) holds the models:

| Estimator | EDF model | Source |
|:---|:---|:---|
| `adev`, `hdev` | continuous phase noise read at an instant on FM noises (`α ≤ 0`), matching the "old edf" of Greenhall and Riley; Greenhall–Riley §3.6 on PM noises | [Greenhall and Riley (2003), §3.6 and §4](@cite greenhall-2003-edf-stability) |
| `mdev`, `mhdev` | the same instantaneous-reading model on FM noises (exact discrete box average of phase); Greenhall–Riley §3.6 on PM noises | the same |
| `tdev`, `htdev` | the EDF of `mdev`, `mhdev`: the time deviations are those deviations scaled | |
| `adev`, `hdev` with `overlapping=false` | the same model for terms one averaging time apart | the same, §3.1 |
| `totdev` | ``b\,T/τ - c`` on the FM noises (exact rational EDF below ``8τ_0`` on white FM); a model of this package on PM noise; `adev` EDF at ``m = 1`` | [Greenhall et al. (1999), Eq. (26)](@cite greenhall-1999-totvar); [Total estimators on PM noise](@ref) |
| `mtotdev`, `ttotdev`, `htotdev`, `mhtotdev` | sum over the lag between windows from ``m = 2``; parent EDF at ``m = 1`` | [EDF of the total estimators and Thêo1](@ref) |
| `theo1`, `theoh` | the same sum and, with the bias removed, reduced on FM noise for the scatter of the bias ratio (a model of this package, below) and `NaN` (no interval) on PM noise; `theoh` takes the EDF of `adev` below its crossover | the same |
| `pdev` | exact sum over the lag between windows on white PM (all ``m ≥ 2``) and on FM noises at ``m = 2`` to 8 (instantaneous readings); published approximation on flicker PM and from ``m = 9`` on FM; `adev` EDF at ``m = 1`` | [Vernotte et al. (2021)](@cite vernotte-2021-pvar-noninteger), Eq. (19) and Eqs. (16), (18), (22)–(24) |
| `mtie`, `tierms` | none: no interval | |

At ``m = 1`` the total deviations and `pdev` equal their parent (`adev` or
`hdev`) term for term, or a fixed fraction of it, and take its EDF.

The result also carries `neff`, the number of terms averaged. It is not the
EDF: overlapping terms are correlated, and the 2048 terms at the last point
of the first example hold only a few degrees of freedom.

On a record with gaps the estimators that skip missing samples compute the
EDF directly from the autocorrelation of their valid-term mask and the
generalized autocovariance of the noise type (instantaneous on FM,
Greenhall–Riley on PM), accounting for multi-block and random dropouts
([Timestamps and gaps](@ref)).

### Readings assumed by the intervals

On FM noises (`α = 0` to `−4`), the EDFs of `adev`, `mdev`, `hdev`, `mhdev`
(overlapping, non-overlapping, and gap-skipping), `pdev` at `m = 1` to 8, and
the total estimators at `m = 1` assume **phase read at an instant** (effective
measurement bandwidth wide compared with ``1/τ_0``). Their generalized phase
autocovariances are ``-|t|``, ``t^2 \ln|t|``, ``|t|^3``, ``-t^4 \ln|t|``, and
``-|t|^5``. This matches records from time-interval counters timing 1 PPS or
10 PPS zero crossings ([Banerjee and Matsakis (2023)](@cite banerjee-2023-timekeeping)),
wideband dual-mixer phase comparators, and gap-free plain reciprocal
(``Π``-type) frequency counters summed to phase, where each frequency sample is
``[x((k+1)τ_0) - x(kτ_0)]/τ_0``. It agrees with the "old edf" column of
[Greenhall and Riley (2003), §4](@cite greenhall-2003-edf-stability) and
removes the step that their published algorithm introduces when switching to
``F = ∞`` above 100 terms.

By contrast, [Greenhall and Riley (2003), Eq. (2)](@cite greenhall-2003-edf-stability)
models each phase reading as an average over the full sampling interval
``τ_0`` (appropriate for phase-averaging time-tag analyzers), and instruments
such as the Keysight 53230A in its documented continuous frequency mode
(`SENSe:FREQuency:MODE CONTinuous`,
[Keysight 53200A Programmer's Reference](@cite keysight-53200a-prog)) perform
resolution-enhanced counting rather than plain reciprocal edge-to-edge
counting; [Dunker, Hauglin, and Rønningen (2016)](@cite dunker-2016-53230a) measure
long-term temporal correlations and a frequency bias in `CONT` mode (noting
that they do not know exactly how the `CONT` mode operates), whereas the
undocumented `RCON` mode outputs raw back-to-back reciprocal counts.

On records whose phase readings are averaged over the whole of ``τ_0``, the
instantaneous model differs from the averaged-phase EDF at small ``m`` (most at
``m = 1``: 14.8 % lower on white FM and 16.5 % higher on random-walk FM for
`adev`, 15.6 % lower on white FM and 11.4 % lower on flicker FM for `hdev`;
and up to 13.5 % higher on white FM at ``m = 4``). For the 68.3 % interval on
long averaged records (``N = 1024`` to 4096), coverage shifts by 3 to 4 points
at ``m = 1`` on white FM and random-walk FM (`adev`), 2.8 points on flicker FM
(`hdev`), 3.0 points on random-run FM, 1.6 points on flicker-walk FM, 0.5 points
on random-walk FM (`hdev`), and nearly nothing on flicker FM (`adev`). On white
FM `adev`/`hdev` it also shifts by 1.8 to 2.9 points at ``m = 3`` to 8 and by
1 to 1.5 points at ``m = 12`` to 16. Compared with the exact averaged-phase
model, the difference on white FM `adev`/`hdev` is 2.95 % / 3.26 % at
``m = 32``, 1.52 % / 1.68 % at ``m = 64``, 0.78 % / 0.86 % at ``m = 128``, and
falls below 0.5 % only by ``m = 256`` (0.39 % / 0.43 %); on `mdev`/`mhdev` and
on `α ≤ −1` for `adev`/`hdev`, it is below 0.5 % by ``m = 16``. Thinning an
averaged record by a factor of four or more reduces its averaging time to at
most ``τ_0/4``, where the instantaneous model again applies. PM noises (white
and flicker PM) depend on the measurement bandwidth and keep the Greenhall–Riley
model unchanged.

**Comparing with `allantools` and Stable32.** Both programs implement the
``τ_0``-averaged phase model of [Greenhall and Riley (2003), §3.6](@cite greenhall-2003-edf-stability),
so their FM EDFs differ from SigmaTau's instantaneous-reading EDFs at small
``m`` (at ``m = 1``: −14.8 % on white FM and +16.5 % on random-walk FM for
`adev`, −15.6 % on white FM and −11.4 % on flicker FM for `hdev`; and at large
``m``: within 0.5 % by ``m = 16`` for `mdev`/`mhdev` and ``α ≤ −1``, and by
``m = 256`` for white FM `adev`/`hdev`). In Monte Carlo simulation on
instantaneous FM records (40 000 records per noise and length, ``N = 32`` to
4096), the instantaneous EDFs give nominal 68.3 % and 95 % interval coverage
(rms error 0.26 and 0.13 percentage points at ``N = 1024`` and 4096 where EDF ≥
20). The validation suite keeps the averaged-phase model as a test-only helper
and checks the FM reference values of `allantools` and Stable32 against it at
the original tolerances.

## EDF of the total estimators and Thêo1

The modified total, Hadamard total, and modified Hadamard total variances
and Thêo1 average one quadratic form over ``M`` windows of the record, each
one sample after the last. Detrending and reflection stay inside the
window, so the terms squared in a window are ``L x`` with a fixed matrix
``L``, and the terms of two windows ``j`` samples apart have the covariance
``L C_j L^\mathsf{T}``, where ``C_j[p,q] = s(j + q - p)`` and ``s`` is the
generalized autocovariance of the phase. The method of
[Greenhall and Riley (2003), Eq. (6)](@cite greenhall-2003-edf-stability)
then gives

```math
ν = \frac{M^2\,t^2}{M r_0 + 2\sum_{j=1}^{M-1}(M-j)\,r_j}, \qquad
r_j = \lVert L C_j L^\mathsf{T} \rVert_F^2, \quad
t = \operatorname{tr}(L C_0 L^\mathsf{T}) .
```

``r_j`` depends on ``m`` and the noise alone, not on the record length. The
sum is exact for Gaussian noise for which the estimator converges.

| | Windows ``M`` | Window (phase samples) |
|:---|:---|:---|
| `theo1` | ``N - m`` | ``m + 1`` |
| `mtotdev`, `ttotdev` | ``N - 3m + 1`` | ``3m`` |
| `htotdev` | ``N - 3m`` | ``3m + 1`` |
| `mhtotdev` | ``N - 4m + 1`` | ``4m`` |

The package evaluates the sum directly for windows of up to 130 samples (49
on flicker noises, where it stops at a lag of four windows), and for Thêo1
on white PM at every ``m``. For longer windows it uses fits to the sum made
by [`tools/window_edf.jl`](https://github.com/ianlap/SigmaTau.jl/blob/main/tools/window_edf.jl).
On all noises for the modified total and modified Hadamard total variances,
and on FM noise for the other two, long windows leave a function of
``p = M/m`` alone (with a ``1/m`` term for Thêo1). Once the windows no longer
all overlap, ``M ≥`` one window, it is ``ν = p/(a_0 - a_1/p)``, the form of
the standard variances.

On PM noise, Thêo1 and the Hadamard total variance do not average the
phase. Their EDF then grows as ``M`` on white PM and with powers of
``\ln m`` on flicker PM, and has no limit in ``M/m``.

The fits are within 1 % of the sum for ``m`` up to about 1000 on every noise
type (checked to 500 for `mhtotdev`), at averaging factors and record lengths
not used in fitting: 0.95 % for `htotdev` on flicker PM, 0.75 % on white PM
for the modified forms, and 0.7 % or less elsewhere. Beyond that, flicker PM
with very few windows drifts away: with a single window, -2.7 % for `htotdev`
at ``m = 4096`` and +4.8 % for `theo1` at ``m = 60\,000``.

The phase is modeled as white PM or sampled flicker PM
([Two models of flicker PM](@ref)), and as sums of these for the redder
noises. Another discrete model gives another EDF at small ``m``. Records of
[`noise_gen`](@ref) have the same white and random-walk noises but a flicker
PM with more power at high frequency, on which the EDF of `theo1` and
`htotdev` is up to 23 % higher than calculated (at 1024 points) and the
interval correspondingly wide. On flicker FM and flicker-walk FM the two
models differ by up to 7 %, at small ``m``.

The published formulas for these estimators are fits to simulation
([SP1065 §5.2.15](@cite riley-2008-sp1065),
[Howe and Peppler (2001), Table 2](@cite howe-2001-total-estimators),
[Howe et al. (2005), Table I](@cite howe-2005-tothvar)). On FM noise and from
``m = 16`` they differ from the sum by up to 25 % for the total variances and
36 % for Thêo1.

## How well the intervals hold

The share of simulated records whose 68.3 % interval contains the true
deviation should be 68.3 %. It is given here with the noise type stated,
which tests the EDF model and the χ² form, and with the label found
automatically, which is what a default call does. The true deviation is
that of the parent estimator (the Allan deviation for `totdev` and `theo1`,
the modified Allan deviation for `mtotdev`, and so on), from the mean
variance of all the records.

| Estimators | Noise type stated | Automatic label |
|:---|:---|:---|
| `adev`, `mdev`, `hdev`, `mhdev` | 65 to 77 % | 65 to 76 % on FM noise, 65 to 77 % on PM noise; 96 % on flicker PM at 4 averaged points |
| `pdev` | 65 to 79 % | 65 to 79 % |
| `totdev` | 65 to 82 % | 62 to 82 % |
| `mtotdev` | 65 to 77 % | 65 to 75 % |
| `htotdev` | 65 to 81 %; 59 % on flicker PM at ``m = 2`` | 62 to 81 %; 60 % on flicker PM at ``m = 2`` |
| `mhtotdev` | 68 to 75 % | 68 to 75 % |
| `theo1` on FM noise | 64 to 83 % | 64 to 84 % |

The first row is for records of 8192 points at 4 to 128 averaged points,
2000 records per noise type. The others are for 1024 points, from
``m = 1`` (``m = 2`` for the modified, Hadamard, and modified Hadamard
totals) to the longest averaging time of each estimator, and for `theo1`
from ``9τ_0`` to half the record, with 4000 records per noise type for
`totdev` and 8000 for `pdev` and the last four rows. Every noise type
the estimator converges for is included, and the sampling error is 0.5 to 1.1
points. A record with no interval counts as a miss: 5 % of white FM records
at ``9τ_0`` are labeled PM, for which `theo1` gives none. At the longest averaging time
of `htotdev` and `mhtotdev` the record holds a single Hadamard difference,
for which `hdev` and `mhdev` give no value; the true variance there is the
mean square of that difference.

With the noise type stated the intervals are right within a few points or
somewhat wide. The widest belong to white and flicker PM at the longest
averaging times.

For the total estimators and Thêo1 this excess is the χ² form itself. With
few windows the estimate is a sum of squares of unequal weight, which a
single ``ν`` does not describe. Even with the exact EDF, and no bias to
correct, the 68.3 % interval holds the true value in up to 83 % of records
near the longest averaging times and the 95 % interval in up to 97.5 %.

The EDF of `pdev` on white, flicker, and random-walk FM at ``m = 2`` to 8 is
the exact lag sum for instantaneous readings (and `adev`'s EDF at ``m = 1``).
On flicker PM and from ``m = 9`` on FM noises, `pdev` uses the published
approximation of [Vernotte et al. (2021)](@cite vernotte-2021-pvar-noninteger).
On long records at ``m = 9``, that approximation agrees within 0.4 % on flicker
and random-walk FM and reads 2.7 % high on white FM (rising to 3.7 % up to
``0.28\,T``); between ``0.3\,T`` and ``0.45\,T`` it is anywhere from 11 % too
low to 17 % too high. On flicker PM at ``m = 2``, the exact EDF depends on the
measurement bandwidth and differs from the approximation by a few percent.

The automatic label costs most where both the bias factor and the EDF depend
on it, and where the label is least certain, namely flicker FM. With 16
averaged points or fewer, the Hadamard total deviation reuses the label
found at 30 points (which is right in half of the records), so its interval
holds the true value in 62 to 65 % of records on flicker FM. The total
deviation holds it in 62 to 64 % on flicker and random-walk FM at half the
record.

Flicker PM with fewer than 6 averaged points errs in the opposite direction:
it is labeled white FM, making the interval of the Allan and Hadamard
deviations several times wider than necessary
([Noise identification](noise_identification.md) reports the label accuracy
behind this).

The interval of [`theo1`](@ref) accounts for the scatter of its bias ratio.
[Howe (2006), §6](@cite howe-2006-theoh) and
[SP1065 §5.4.4](@cite riley-2008-sp1065) assign ThêoBR the EDF of Thêo1,
which treats the bias ratio as exact.

However, that ratio is itself an estimate with a scatter of 26 to 32 % in
variance on FM noise across every tested record length (256 to 16 384
points), and one draw multiplies every averaging time. Using the Thêo1 EDF
with the automatic label held the true value in only 16 to 32 % of FM
records at ``9τ_0`` and ``12τ_0``, 35 to 51 % at ``48τ_0`` and ``96τ_0``,
and 51 to 65 % from a fifth of the record onward, where [`theoh`](@ref) uses
ThêoBR.

SigmaTau therefore gives ThêoBR an EDF of its own on white, flicker, and
random-walk FM. It models the ratio ``R`` and Thêo1 as jointly lognormal:
with ``c`` the relative scatter of ``R``, ``ν`` the EDF of Thêo1, and ``ρ``
the coupling of the two on the log scale,

```math
s_R^2 = \ln\bigl(1 + c^2\,[1 + (N_0/N)^{3/2}]\bigr), \qquad
s_T^2 = \ln(1 + 2/ν), \qquad
\mathrm{EDF} = \frac{2}{\exp(s_R^2 + s_T^2 + 2ρ\,s_R s_T) - 1} .
```

``c``, ``N_0``, and ``ρ`` are measured in simulation for each of the three
noise types and each ratio (`tools/theobr_edf.jl`). ``ρ`` is the measured
correlation of ``\ln R`` and ``\ln`` Thêo1, except with the default ratio on
flicker and random-walk FM. There it is the value that gives the simulated
EDF, because with few degrees of freedom the two are not lognormal and the
correlation (up to 0.84 and 0.89) overstates the coupling. On a long record, ``c``
is 0.30, 0.28, and 0.26 by default and 0.105, 0.088, and 0.074 with
`correct_bias = :published`; the ``N_0`` term (55 and 225 points) makes
the scatter 5 % and 35 % larger on 256 points and 1 % and 5 % larger on
1024 points.

With the default ratio ``ρ`` rises from zero at short averaging times to
0.77 on white FM and 0.50 on flicker FM near half the record, and to 0.33 on
random-walk FM near 0.4 of it. On records of 4096 points or more, the EDF at short
averaging times approaches ``2/c^2`` (22 to 30) regardless of Thêo1's EDF,
and from a fifth of the record onward it is 0.4 to 0.8 of Thêo1's EDF
(0.6 to 0.95 with `correct_bias = :published`).

The model is this package's own. On 512 to 4096 simulated points and from
``0.05\,T`` it is by default within 5 % of the measured EDF on random-walk FM
and within 13 % on white and flicker FM, mostly below it. On random-walk FM
it is up to about 10 % below at shorter averaging times and on 64 points.
With `correct_bias = :published` it is within 8 % from ``0.05\,T`` and up to 26 % below at shorter averaging times. The
share for `theo1` in the table is with this EDF. With the automatic label and
`correct_bias = :published` it was 70 to 81 % on white FM, 65 to 71 % on
flicker FM, and 62 to 67 % on random-walk FM, against 64 to 80 % with the
noise type stated. The deviations are those of the published ThêoBR. For
[`theoh`](@ref), which uses the default ratio, the share at the two ThêoBR
points of an octave run was 81 to 85 %, 69 to 71 %, and 63 to 67 %.

On white and flicker PM noise, scalar ThêoBR leaves a large ``m``-dependent bias (and omits the
scatter of the ratio on flicker PM), so no sound interval for the Allan
deviation exists; SigmaTau returns `NaN` for the EDF and confidence limits
of ThêoBR and the ThêoBR segment of [`theoh`](@ref) where the noise is
white or flicker PM ([Bias correction](bias.md)). At short averaging times
on a record whose noise type changes further out, ThêoBR is likewise biased.

## What the interval leaves out

The interval describes the scatter of an estimate of Gaussian power-law
noise of the stated type. It does not include:

- **A wrong label.** The label is itself an estimate
  ([Noise identification](noise_identification.md)). State the noise type
  when it is known.
- **Deterministic terms.** Drift, a periodic term, steps and outliers are
  not noise. They move the estimate, not the interval. Find and remove
  them first ([Gaps, outliers and drift](../guide/preparing.md)).
- **The bias correction.** A bias factor is the expected ratio for one
  noise type, applied to one record, and it follows the label
  ([Bias correction](bias.md)).
- **The reference.** A record compares two clocks and holds the noise of
  both, and of the measurement system
  ([Two-channel measurements](../guide/cross.md)).
