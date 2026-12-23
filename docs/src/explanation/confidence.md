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

Thêo1 has 19 degrees of freedom at 768 s and 8 at 1536 s before bias
removal, and 8 and 3 as [`theo1`](@ref) returns it, because the ratio that
removes the bias is an estimate as well
([How well the intervals hold](@ref) gives the model).

[`calculate_edf`](@ref) holds the models:

| Estimator | EDF model | Source |
|:---|:---|:---|
| `adev`, `hdev` | full algorithm for the overlapped estimators, from the generalized autocovariance of each noise type | [Greenhall and Riley (2003), §3.6](@cite greenhall-2003-edf-stability) |
| `mdev`, `mhdev` | the same algorithm for the modified variances | the same |
| `tdev`, `htdev` | the EDF of `mdev`, `mhdev`: the time deviations are those deviations scaled | |
| `adev`, `hdev` with `overlapping=false` | the same algorithm for terms one averaging time apart | the same, §3.1 |
| `totdev` | ``b\,T/τ - c`` on the FM noises (exact rational EDF below ``8τ_0`` on white FM); a model of this package on PM noise | [Greenhall et al. (1999), Eq. (26)](@cite greenhall-1999-totvar); [Total estimators on PM noise](@ref) |
| `mtotdev`, `ttotdev` | ``(T/τ)/(b_0 + b_1 τ/T)`` from ``τ = 16τ_0``, the EDF of `mdev` below | [Howe and Peppler (2001), Table 2](@cite howe-2001-total-estimators) |
| `htotdev` | the same form on the FM noises (corrected below ``16τ_0`` on white FM); a model of this package on PM noise | [Howe et al. (2005), Table I](@cite howe-2005-tothvar); [Total estimators on PM noise](@ref) |
| `mhtotdev` | a model of this package | [MHTOTDEV bias and EDF](@ref) |
| `theo1`, `theoh` | empirical formulas, not taken below 1; with the bias removed, reduced on FM noise for the scatter of the bias ratio (a model of this package, below) and `NaN` (no interval) on PM noise; `theoh` takes the EDF of `adev` below its crossover | [SP1065 §5.2.15, Table 3](@cite riley-2008-sp1065) |
| `pdev` | approximation for white PM to random-walk FM | [Vernotte et al. (2021)](@cite vernotte-2021-pvar-noninteger) |
| `mtie`, `tierms` | none: no interval | |

At ``m = 1`` the total deviations equal their parent term for term, or a
fixed fraction of it, and take its EDF.

The result also carries `neff`, the number of terms averaged. It is not the
EDF: overlapping terms are correlated, and the 2048 terms at the last point
of the first example hold only a few degrees of freedom.

On a record with gaps the estimators that skip missing samples compute the
EDF directly from the autocorrelation of their valid-term mask and the
Greenhall–Riley generalized autocovariance of the noise type, accounting for
multi-block and random dropouts ([Timestamps and gaps](@ref)).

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
| `adev`, `mdev`, `hdev`, `mhdev` | 66 to 77 %; 81 % on flicker PM at 4 averaged points | 64 to 76 % on FM noise, 66 to 78 % on PM noise; 96 % on flicker PM at 4 averaged points |
| `pdev` | 66 to 75 % | 66 to 75 % |
| `totdev` | 66 to 83 % | 59 to 81 % |
| `mtotdev` | 66 to 78 % | 65 to 78 % |
| `htotdev` | 65 to 82 % | 58 to 78 % |
| `mhtotdev` | 65 to 77 % | 65 to 77 % |
| `theo1` on FM noise | 66 to 86 % | 63 to 84 % |

The first row is for records of 8192 points at 4 to 128 averaged points,
1000 records per noise type. The others are for 1024 points, from
``m = 1`` to the longest averaging time of each estimator, and for `theo1`
from ``9τ_0`` to half the record, 2000 records per noise type. Every noise
type the estimator converges for is included, and the sampling error is 1
to 1.5 points.

With the noise type stated the intervals are right within a few points or
somewhat wide. The widest belong to white and flicker PM at the longest
averaging times.

The automatic label costs most where both the bias factor and the EDF depend
on it, and where the label is least certain, namely flicker FM. With 16
averaged points or fewer, the Hadamard total deviation reuses the label
found at 30 points (which is right in half of the records), so its interval
holds the true value in 58 to 64 % of records, and the total deviation
holds it in 59 % at half the record.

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
with the automatic label held the true value in only 15 to 30 % of FM
records at ``9τ_0`` and ``12τ_0``, 34 to 50 % at ``48τ_0`` and ``96τ_0``,
and 51 to 65 % from a fifth of the record onward, where [`theoh`](@ref) uses
ThêoBR.

SigmaTau therefore gives ThêoBR an EDF of its own on white, flicker, and
random-walk FM. It models the ratio ``R`` and Thêo1 as jointly lognormal:
with ``c`` the relative scatter of ``R``, ``ν`` the EDF of Thêo1, and ``ρ``
the correlation of the two on the log scale,

```math
s_R^2 = \ln\bigl(1 + c^2\,[1 + (N_0/N)^{3/2}]\bigr), \qquad
s_T^2 = \ln(1 + 2/ν), \qquad
\mathrm{EDF} = \frac{2}{\exp(s_R^2 + s_T^2 + 2ρ\,s_R s_T) - 1} .
```

``c``, ``N_0``, and ``ρ`` are measured in simulation for each of the three
noise types and each ratio (`tools/theobr_edf.jl`). On a long record, ``c``
is 0.30, 0.28, and 0.26 by default and 0.105, 0.088, and 0.074 with
`correct_bias = :published`; the ``N_0`` term (55 and 225 points) makes
the scatter 5 % and 35 % larger on 256 points and 1 % and 5 % larger on
1024 points.

``ρ`` rises from zero at short averaging times to between 0.77 and 0.89
near half the record. On records of 4096 points or more, the EDF at short
averaging times approaches ``2/c^2`` (22 to 30) regardless of Thêo1's EDF,
and from a fifth of the record onward it is 0.4 to 0.6 of Thêo1's EDF
(0.5 to 0.9 with `correct_bias = :published`).

The model is this package's own. By default it is within 25 % of the EDF
measured on simulated white and flicker FM, mostly below it, and down to
about 0.6 of it on random-walk FM beyond ``0.4\,T``, so it errs toward a wide
interval. With `correct_bias = :published` it is up to 35 % below at short
averaging times and, on flicker FM from a fifth of the record, 10 to 45 %
above, where the EDF is under 7 and the interval still held the true value
in 69 to 78 % of the records. The share for `theo1` in the table is with
this EDF; with `correct_bias = :published` it was 63 to 82 % with the
automatic label, and at the two ThêoBR points of an octave [`theoh`](@ref)
run 68 to 85 %. The deviations are those of the published ThêoBR.

On random-walk FM [SP1065 Table 3](@cite riley-2008-sp1065) (repeated in
Table 9) prints ``+ 11.4\,τ^2`` in the numerator of the Thêo1 EDF formula,
omitting the square on ``2.9`` when scaling the Allan variance formula
``(N-1)^2 - 3m(N-1) + 4m^2`` by ``N \to 4.4N`` and ``m \to 2.9τ``. That
typo sends the published expression below 1 beyond ``0.42\,T`` and negative
beyond ``0.63\,T``. SigmaTau uses ``4(2.9τ)^2 = 33.64\,τ^2``, which stays
above 1 across all valid averaging times and matches the exact quadratic-form
EDF within a few percent beyond ``0.2\,T``, while keeping the floor at 1
([Howe (2006), Eq. (8)](@cite howe-2006-theoh)). On white and flicker PM
noise, scalar ThêoBR leaves a large ``m``-dependent bias (and omits the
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
