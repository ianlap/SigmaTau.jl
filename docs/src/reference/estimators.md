# Estimators

Every estimator takes a [`PhaseData`](@ref) or a [`FrequencyData`](@ref)
record and returns a [`StabilityResult`](@ref). The averaging factors
``m``, with ``τ = mτ_0``, are passed as the second argument in one of three
forms:

```julia
adev(data)                  # the octave grid, up to the limit of the estimator
adev(data, Decade)          # another grid, a TauMode
adev(data, [1, 10, 100])    # the averaging factors, as a vector or a range
```

The common keywords and their defaults are listed below.

| Keyword | Taken by | Effect |
|:--------|:---------|:-------|
| `ci=true` | all | Identify the noise type at each ``τ`` and report the equivalent degrees of freedom and the confidence interval. `false` returns only the deviation and `neff` (plus the noise type used for the bias factor in `totdev`, `mtotdev`, `ttotdev`, `htotdev`, and `mhtotdev`) |
| `confidence=0.683` | all | The confidence level of the interval |
| `noise=:auto` | all but `mtie` and `tierms` | The noise type used for the interval and bias factor: identified automatically at each ``τ``, or specified explicitly |
| `correct_bias=true` | the total estimators and `theo1` | The bias factors divided out: package defaults (`true`), `:published`, `:stable32`, or none (`false`) |
| `remove_drift=true` | `hdev`, `mhdev`, `htdev`, `htotdev`, `mhtotdev` | Identify the noise type after removing linear frequency drift from the record; `false` identifies it on the unmodified record, matching Stable32 |
| `overlapping=true` | `adev`, `hdev` | `false` selects the non-overlapped estimator |
| `dead_time=0` | `adev` | Correct a complete frequency record for dead time between readings, with `noise` specified; see [Dead time](@ref) |

`mtie` and `tierms` report no interval and accept `ci` and `confidence`
without effect.

[Choosing an estimator](../guide/choosing.md) compares the estimators.
[Noise identification](../explanation/noise_identification.md),
[Confidence intervals](../explanation/confidence.md), and
[Bias correction](../explanation/bias.md) explain what the keywords
select. Some estimators omit terms that reference a missing sample,
whereas others require a complete record; see
[Timestamps and gaps](@ref) for the full list.

## Allan family

### Allan variance

For ``N`` phase samples ``x_i`` at interval ``τ_0`` and averaging time
``τ = mτ_0``, the overlapping Allan variance is

```math
σ_y^2(τ) = \frac{1}{2τ^2(N-2m)} \sum_{i=1}^{N-2m} \left(x_{i+2m} - 2x_{i+m} + x_i\right)^2 .
```

[`adev`](@ref) returns the square root of this variance and integrates
frequency records to phase before evaluating the difference. The overlapping
form uses every start
([IEEE Std 1139-2022, Eq. (A.23)](@cite ieee1139-2022-definitions),
[SP1065 §5.2.4, Eq. (11)](@cite riley-2008-sp1065), and
[Allan (1966)](@cite allan-1966-statistics)). The non-overlapped form takes
one start every ``m`` samples; it has the same expectation but fewer degrees
of freedom, and matches Stable32's Normal Allan deviation and allantools'
`adev` ([SP1065 §5.2.2, Eq. (7)](@cite riley-2008-sp1065)).

Both forms use the EDF algorithm of
[Greenhall and Riley (2003), §3.6](@cite greenhall-2003-edf-stability),
with stride 1 in units of the averaging time for the non-overlapped form.
For overlapping ADEV with gaps, the EDF is computed from the number of valid
terms summed. Specify `noise` explicitly when a slow periodic or wandering
component makes automatic noise identification unreliable at long averaging
times.

```@docs
adev
mdev
tdev
```

## Hadamard family

```@docs
hdev
mhdev
htdev
```

## Total estimators

```@docs
totdev
mtotdev
ttotdev
htotdev
mhtotdev
```

## Thêo1 and ThêoH

### Thêo1 definition and bias

For an even averaging factor ``m``,

```math
\begin{aligned}
\mathrm{Thêo1}(m, τ_0, N) = {} & \frac{1}{0.75\,(N-m)(mτ_0)^2} \sum_{i=1}^{N-m} \sum_{δ=0}^{m/2-1} \frac{1}{m/2-δ} \\
& \times \left[\left(x_i - x_{i-δ+m/2}\right) + \left(x_{i+m} - x_{i+δ+m/2}\right)\right]^2
\end{aligned}
```

at the effective averaging time ``τ = 0.75\,mτ_0``
([Howe and Peppler (2003), Eq. (1)](@cite howe-2003-theo1);
[Howe and Tasset (2004), Eq. (1)](@cite howe-2004-theo1);
[IEEE Std 1139-2022, Eq. (A.35)](@cite ieee1139-2022-definitions)).
[SP1065 §5.2.15, Eq. (30)](@cite riley-2008-sp1065) prints the sum without
the factor 0.75, which the white-FM bias of 1 in its Table 2 requires.
The published definition uses ``m ≥ 10``. SigmaTau accepts even factors
starting at ``m = 2`` and reports ``0.75mτ_0`` as Stable32 does.
Allantools reports the same deviations at ``mτ_0``.

#### Bias and intervals

- `correct_bias=true`: apply the ThêoBR correction. The Thêo1 variance is
  multiplied by the mean ratio of the Allan variance at ``m = 9 + 3i`` to
  Thêo1 at ``m = 12 + 4i``, two factors with the same averaging time, over
  ``i = 0, …, n`` with ``n = \lfloor N/6 - 3 \rfloor``
  ([SP1065 §5.2.16, Eq. (33)](@cite riley-2008-sp1065);
  [IEEE Std 1139-2022, Eq. (A.37)](@cite ieee1139-2022-definitions)). The
  ratio is measured on the record, so no noise type is identified. One ratio
  removes the bias where it changes little with ``m``, as on FM noise of one
  type. On white and flicker PM the bias changes with ``m`` throughout
  ([Howe (2006), Table 3](@cite howe-2006-theoh)), and the corrected
  variance was 1.04 to 1.25 times the Allan variance at 0.2 to 0.7 of the
  record length in simulation (``N = 2048``). This correction requires
  ``N ≥ 19``; `false` returns Thêo1 uncorrected.
- `correct_bias=:published`: the same correction with
  ``n = \lfloor N/30 - 3 \rfloor``, as given in
  [Howe (2006), Eq. (6)](@cite howe-2006-theoh), which stops at a
  tenth of the record. Where the noise type changes within the record
  beyond that point, the ratio is that of the short averaging times at which
  it is measured: with PM giving way to FM the corrected variance at long
  ``τ`` was 0.18 to 0.77 times the Allan variance in simulation.
- `correct_bias=:stable32`: the correction of a Stable32 Thêo1 or ThêoH
  run with automatic noise identification. The
  [Stable32 User Manual](@cite hamilton-2008-stable32-manual) gives it as
  the default ratio, computed from at most 3000 phase samples (its setting
  `MaxTheoBRPts`), and cites
  [Taylor and Howe (2010)](@cite taylor-2010-fast-theobr) as the method.
  For a longer record this package takes every ``b``-th sample,
  ``b = \lceil N/3000 \rceil``, and adds ``0.00055\,(b - 1)`` to the
  ratio. The term is the linear correction that Taylor and Howe fitted on
  simulated FM noise for a record averaged in blocks of ``b`` samples
  (their Eq. (4)). The deviations agree to all five digits reported by
  Stable32 at each of the 181 averaging factors of a Thêo1 run on its
  1001-point `PHASE.DAT` record (``b = 1``) and at the two Thêo1 points of
  a ThêoH run on an 8192-point record (``b = 3``), where block averaging
  gives deviations 6.5 % higher. Sampling every ``b``-th point and the
  formula for ``b`` are inferred from that agreement, and no other ``b``
  values have been compared.

  With a noise type entered by hand, Stable32 applies the bias that its
  manual tabulates for the type, which is that of
  [SP1065 Table 2](@cite riley-2008-sp1065). It is 1 for white FM, so
  `correct_bias=false` matches a Stable32 run made for white FM. This
  package has no option for the tabulated bias of the other noise types.
- `ci`, `noise`, `confidence`: as in [`adev`](@ref). Uncorrected Thêo1
  takes the EDF of the empirical formulas of
  [SP1065 Table 3](@cite riley-2008-sp1065). With the correction, the EDF on
  white, flicker, and random-walk FM also carries the scatter of the ratio
  (see the note below).

!!! note "Interval of the corrected estimate"
    [Howe (2006), §6](@cite howe-2006-theoh) and
    [SP1065 §5.4.4](@cite riley-2008-sp1065) give ThêoBR the EDF of Thêo1,
    which takes the ratio as exact. The ratio is estimated from the same
    record. On FM noise of one type it scattered by 26 to 30 % in simulation
    (7 to 11 % under `correct_bias=:published`) on records of 1024 to 8192
    samples, by 27 to 32 % (10 to 14 %) on 256 samples, and one draw
    multiplies every ``τ``. With the published EDF the 68.3 % interval then
    held the true value in 15 to 31 % of records at ``τ ≤ 12τ_0`` and in 51
    to 62 % beyond a fifth of the record (``N = 1024``). This package
    therefore models the ratio and Thêo1 as jointly lognormal, with the
    scatter of the ratio and its correlation with Thêo1 measured in
    simulation; the same intervals then held the true value in 63 to 86 %
    of records, the higher figures at long ``τ``, where a χ² interval is
    wider than the distribution of Thêo1
    ([Howe (2006), §6](@cite howe-2006-theoh)). The model is this package's
    own. It does not cover white and flicker PM, where the error is the bias
    that one ratio leaves and the interval can miss the true value at most
    ``τ``.

!!! note "Length of the ThêoBR average"
    SP1065 Eq. (33), the Stable32 manual, and IEEE Std 1139-2022 Eq. (A.37)
    give ``n = \lfloor N/6 - 3 \rfloor``, which runs the Allan variance
    terms out to half the record. Howe (2006),
    [Howe and Tasset (2004), Eq. (4)](@cite howe-2004-theo1),
    [McGee and Howe (2007)](@cite mcgee-2007-theoh), and
    [Taylor and Howe (2010), Eq. (1)](@cite taylor-2010-fast-theobr) all give
    ``n = \lfloor 0.1N/3 - 3 \rfloor``, which keeps them within the first
    tenth. This package takes the longer average by default, and the shorter
    one under `correct_bias=:published`. In simulation (``N = 2048``) the two
    fail in different places. Where white or flicker PM gave way to FM within
    the record, the shorter average read 0.18 to 0.77 of the Allan variance at
    long ``τ`` and the longer 0.56 to 1.12. On a record of one FM noise type
    the last terms of the longer average hold one or two Allan variance
    samples each: its ratio scattered 2.5 times more (white FM, 5 to 95 %:
    0.58 to 1.41 against 0.83 to 1.16) and averaged 7 to 9 % low, at every
    record length tried, so ThêoBR at short ``τ`` is less certain than ADEV
    there.

The double sum costs ``O(Nm)`` per averaging factor. On long records the
ThêoBR ratio computes Thêo1 at 48 of its ``n + 1`` factors and interpolates
the rest, which stays within 0.7 % of the full average; the longer average
still makes the default call about 2.5 times slower than `:published` on
very long records. The `:stable32` ratio computes every factor.

```@docs
theo1
theoh
```

## Parabolic deviation

```@docs
pdev
```

## Time interval error

```@docs
mtie
tierms
```

## Telecom masks

The ITU-T recommendations limit the wander of a clock, or of a
synchronization interface, by masks on MTIE and TDEV over the observation
interval ``τ``. [`mask_check`](@ref) compares an [`mtie`](@ref) or a
[`tdev`](@ref) result with one of them, and [`TELECOM_MASKS`](@ref) lists
the masks with the measurement that the recommendations prescribe. The
CLI checks a result with [`analyze --mask`](cli.md), and Explorer plots
the limits on the [Stability](../explorer/stability.md#Masks) page.

```@docs
TELECOM_MASKS
telecom_mask
mask_check
```

## Dynamic stability

[`dadev`](@ref) and [`dhdev`](@ref) compute a deviation inside a window
that slides along the record and return the map ``σ_y(t, τ)`` as a
[`DynamicStabilityResult`](@ref). See
[Dynamic stability](../guide/plotting.md#Dynamic-stability) for plotting
examples.

```@docs
dadev
dhdev
```

## Three-cornered hat

[`ncornered_hat`](@ref) and [`groslambert`](@ref) separate the deviations
of three or more clocks that are measured against each other, and return
them as a [`HatResult`](@ref) with the names of the clocks. The tutorial
[Three clocks and the three-cornered hat](../tutorials/03_three_cornered_hat.md)
demonstrates both methods.

### Pairwise variance and EDF

The three-cornered hat is due to
[Gray and Allan (1974)](@cite gray-1974-three-cornered-hat).
For independent clocks the variance measured between clocks ``i`` and
``j`` is ``s_{ij}^2(τ) = σ_i^2(τ) + σ_j^2(τ)``, and the variance of clock
``i`` follows from the ``N(N-1)/2`` measured ones as

```math
\hat σ_i^2(τ) = \frac{1}{N-2} \left( \sum_{j \ne i} s_{ij}^2
    - \frac{1}{N-1} \sum_{j<k} s_{jk}^2 \right)
```

([SP1065 §10.14, Eqs. (71) and (72)](@cite riley-2008-sp1065)). For three
clocks this is
``\hat σ_a^2 = \tfrac{1}{2}(s_{ab}^2 + s_{ac}^2 - s_{bc}^2)``.

The estimate can be negative for a clock much more stable than the others,
for clocks that are correlated, and where few terms are averaged, most
often at long ``τ``; `dev` is `NaN` there. Measurement noise on a pair
contributes to the variance estimates of both clocks, whereas
[`groslambert`](@ref) cancels uncorrelated instrument noise when given the
difference records.

- `edf` and `ci` are filled when every input has an EDF, at the confidence
  level of the inputs. The variance of ``\hat σ_i^2`` follows from that of
  each pairwise variance, ``2s_{ij}^4/ν_{ij}``, and from the covariance
  ``2σ_c^4/\sqrt{ν_1 ν_2}`` of two pairs that share clock ``c``
  ([Vernotte and Lantz (2019), Appendix B](@cite vernotte-2019-tch-gcov-uncertainty),
  with the EDF ``ν`` of each record in place of their number of independent
  measurements). `edf` is the equivalent
  ``2\hat σ_i^4/\mathrm{Var}(\hat σ_i^2)``, and `ci` its ``χ^2`` interval.
  For three clocks with a common EDF this is the loss of degrees of freedom
  of [SP1065, Eq. (70)](@cite riley-2008-sp1065). The interval is too
  narrow for a clock that is no longer resolved under the others (see
  [`groslambert`](@ref)), and none is given below 1 EDF: the limits are
  `NaN` there.
- `noise_type` is empty, and `neff` is the minimum across the inputs at each
  ``τ``.

### Groslambert covariance

The second differences of ``x_i - x_j`` and ``x_i - x_k`` have only clock
``i`` in common, so for independent clocks

```math
\hat σ_i^2(τ) = \frac{1}{2τ^2} \left\langle Δ^2(x_i - x_j)\; Δ^2(x_i - x_k) \right\rangle ,
\qquad Δ^2 x_n = x_{n+2m} - 2x_{n+m} + x_n ,
```

averaged over the record and, with more than three clocks, over every pair
``(j, k)`` of the others.

On records that close, ``(x_i - x_j) + (x_j - x_k) + (x_k - x_i) = 0``, the
estimate equals that of [`ncornered_hat`](@ref) on the Allan variances of
the records. The two differ when each record carries noise of its own,
such as that of the counter that measured it: that noise biases the hat and
averages out of the covariance
([Groslambert et al. (1981), Eqs. (9) and (17) to (19)](@cite groslambert-1981-crosscorrelations);
[Vernotte et al. (2016), Eqs. (13) and (15)](@cite vernotte-2016-gcov)).
Like the hat, the estimate can be negative for a clock much more stable
than the others; `dev` is `NaN` there.

With `weighted = true` and four clocks or more, the mean over the pairs
``(j, k)`` is weighted: each pair counts by
``1/(\hat σ_{ij}^2\,\hat σ_{ik}^2)``, the inverse of the product of the
Allan variances of its two records, which the variance of its term follows
([Vernotte and Lantz (2019), Appendix B](@cite vernotte-2019-tch-gcov-uncertainty)).
A quiet clock is then read against the other quiet clocks, and the noisy
ones no longer set the uncertainty of its estimate. The paper gives the
variance of a term; weighting the pairs by it is the package's own, and the
result is no longer the hat. In simulation (three clocks beside three with
``10^5`` times their white FM, 20 000 samples, 60 records) the estimate of
the best clock had a mean of 1.00 times the truth and a spread of 4 % at
``τ_0``, against a spread of 180 times the truth unweighted. The weights come
from the same record, at the next shorter ``τ`` of the grid, and at the
longest ``τ``, where each record has a few terms, the weighted estimate
reads low: for five equal clocks of 4096 samples, 0.97 of the truth at a
sixteenth of the record, 0.94 at an eighth and 0.90 at a quarter, where the
unweighted estimate has no bias.

A phase record may have missing samples (`NaN`). A term that references a
missing sample is omitted from both the cross-products and the Allan
variance of each record
([SP1065 §10.4](@cite riley-2008-sp1065)), and the average runs over the
terms that remain across all pairs ``(j, k)`` together. The handbook gives
the rule for the Allan variance of one record; its use on the products is
this package's extension. With three clocks, a missing sample in one record
removes that term for every clock. In simulation (three clocks, 20 000 samples; a clock
unread for a tenth or for half of the record, a clock that joins late, a
tenth of all readings missing at random), the mean of the estimates of a
resolved clock stayed within 2 % of that without gaps up to ``80τ_0``.

`edf` is the equivalent
``2\hat σ_i^4/\mathrm{Var}(\hat σ_i^2)``. The variance of the estimate is
that of a mean of products of Gaussian second differences
([Vernotte and Lantz (2019), Appendix B](@cite vernotte-2019-tch-gcov-uncertainty)).
Each record's Allan variance enters it, and the geometric mean of the
records' EDF for their identified noise types stands for the number of
independent measurements, a choice of this package. Where missing samples
cost terms, the EDF of each record is scaled to the terms that remain; in
the simulation above the 95 % interval then covered the true value of a
resolved clock in 90 to 100 % of the records, and in 93 to 96 % without
gaps.

#### Groslambert intervals

With `interval=:chi2` the interval is the ``χ^2`` interval on `edf`; none
is given below 1 EDF. It holds for a clock that dominates its records. For
a clock more stable than the others it becomes too narrow once the clock
is no longer resolved, and its lower bound then lies above the true value.

With `interval=:klts`, for three clocks, the interval is that of
[Lantz et al. (2019)](@cite lantz-2019-klts): quantiles of the posterior
distribution of the three clock variances, given the sample covariance of
the three records. The prior is uniform in the logarithm of each variance,
from ``10^{-5}`` times the smallest estimate to ``10^3`` times the largest.
The noise of the measuring instruments is estimated from the closure of
the records (their Eq. (9)), and the number of degrees of freedom is the
geometric mean of the records' EDF. A lower bound that would depend on the
lower limit of the prior is reported as 0: the record does not exclude
zero. The interval is given also where the estimate is negative. It is
computed on a grid in place of the random draws of the paper, in about
0.1 s for each ``τ``, and agrees within 2 % with the KLTS bounds of
[SigmaTheta](@cite vernotte-2025-sigmatheta) on the same inputs.

In simulation (4096 samples; a white FM clock beside two clocks two and
three times noisier, with instrument noise in each record; 400 records),
the 95 % ``χ^2`` interval covered the true value of the most stable clock
in 94 % of the records at ``10τ_0``. At ``100τ_0`` four records in ten
gave a negative estimate, and the interval covered the true value in 60 %
of the others. The KLTS interval covered it in 92 % of all records at
``10τ_0``, in 86 % at ``20τ_0``, where the clock is barely resolved and
the prior draws the upper bound down, and in 99 % or more from ``50τ_0``.

```@docs
ncornered_hat
groslambert
HatResult
```

## Two channels

[`cross_adev`](@ref) estimates the Allan deviation of a device from two
simultaneous records that share the device and nothing else: the noise of
the two channels, or of the two references, averages toward zero.
[Two-channel measurements](../guide/cross.md) explains when the method
applies and which noise sources it cannot cancel. The cross-spectra are on
the [Spectra](spectra.md#Cross-spectra) page.

```@docs
cross_adev
CrossStabilityResult
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> p = PhaseData(collect(1.0:10.0), 1.0);   # constant frequency offset

julia> round.(adev(p, [1, 2]; ci=false).dev; sigdigits=4)
2-element Vector{Float64}:
 0.0
 0.0

julia> round.(mdev(p, [1, 2]; ci=false).dev; sigdigits=4)
2-element Vector{Float64}:
 0.0
 0.0

julia> round.(pdev(p, [1, 2]; ci=false).dev; sigdigits=4)
2-element Vector{Float64}:
 0.0
 0.0
```

```jldoctest
julia> using SigmaTau

julia> p = PhaseData([0.0, 1.0, 0.5, 2.0, 1.5], 1.0);

julia> mtie(p, [1, 3]).dev
2-element Vector{Float64}:
 1.5
 2.0

julia> round.(tierms(p, [1, 3]).dev; sigdigits=4)
2-element Vector{Float64}:
 0.9682
 1.458
```
