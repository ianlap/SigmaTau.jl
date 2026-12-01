# Noise and statistics

An estimator called with `ci=true` identifies the noise type at each
averaging time, computes the equivalent degrees of freedom and the
confidence limits, and corrects the bias of a total estimator. The
functions that do each step are exported for use on their own, beside
[`noise_gen`](@ref), which simulates the records that this documentation
tries them on.

| Function | Step |
|:---------|:-----|
| [`noise_gen`](@ref) | Simulates power-law noise ([Simulated noise](../explanation/noise.md#Simulated-noise)) |
| [`identify_noise`](@ref) | Names the noise type at each ``τ`` ([Noise identification](../explanation/noise_identification.md)) |
| [`noise_id_nnls`](@ref) | Fits an amount of every noise type ([Fitting a model to a record](../explanation/noise.md#Fitting-a-model-to-a-record)) |
| [`calculate_edf`](@ref) | Gives the equivalent degrees of freedom ([Confidence intervals](../explanation/confidence.md#Equivalent-degrees-of-freedom)) |
| [`bias_correction`](@ref) | Gives the bias factor of a total estimator ([Bias correction](../explanation/bias.md)) |
| [`confidence_intervals`](@ref) | Gives the confidence limits ([Confidence intervals](../explanation/confidence.md)) |
| [`bias_b1`](@ref), [`bias_b2`](@ref), [`bias_b3`](@ref) | Give Barnes's bias functions for samples with dead time ([Dead time](../explanation/dead_time.md)) |

## Noise

```@docs
noise_gen
identify_noise
noise_id_nnls
```

## EDF, bias and confidence intervals

### EDF by estimator

- `:adev`, `:mdev`, `:hdev`, `:mhdev`: the full version of the algorithm of
  [Greenhall and Riley (2003), §3.6](@cite greenhall-2003-edf-stability),
  for the overlapping estimator. The result is `NaN` where the variance
  does not converge for the noise type (flicker-walk and random-run FM with
  `:adev` and `:mdev`).
- `:totdev`: ``b\,T/τ - c`` on white, flicker and random-walk FM
  ([Greenhall et al. (1999), Eq. (26)](@cite greenhall-1999-totvar), with
  the coefficients as rounded in
  [SP1065 Table 7](@cite riley-2008-sp1065)). On white and flicker PM, the
  model of [Total estimators on PM noise](@ref). At ``m = 1``, the EDF of
  `:adev`.
- `:mtotdev`: ``(T/τ)/(b_0 + b_1τ/T)`` from ``τ = 16τ_0``
  ([Howe and Peppler (2001), Table 2](@cite howe-2001-total-estimators)),
  and the EDF of `:mdev` below it. SP1065 Table 8 gives a different
  approximation, which is not used.
- `:htotdev`: the same form on white FM to random-run FM, with the
  coefficients of
  [Howe et al. (2005), Eq. (7) and Table I](@cite howe-2005-tothvar). The
  paper states it for ``τ ≥ 16τ_0``; it is applied here from ``m = 2``. On
  white and flicker PM, the model of [Total estimators on PM noise](@ref).
  At ``m = 1``, the EDF of `:hdev`.
- `:mhtotdev`: the model of [MHTOTDEV bias and EDF](@ref), and the EDF of
  `:mhdev` at ``m = 1``.
- `:theo1`: the empirical formulas of
  [SP1065 §5.2.15, Table 3](@cite riley-2008-sp1065), for white PM to
  random-walk FM, not taken below 1.
- `:theobr`: Thêo1 with the bias removed, as [`theo1`](@ref) returns it by
  default. On white, flicker and random-walk FM the EDF of `:theo1` is
  reduced for the scatter of the bias ratio, which is estimated from the
  same record (see [`theo1`](@ref)); on PM it is that of `:theo1`.
- `:pdev`: the approximation of
  [Vernotte et al. (2021), Eqs. (16), (18) and (22) to (24)](@cite vernotte-2021-pvar-noninteger),
  for white PM to random-walk FM, and the EDF of `:adev` at ``m = 1``.

### Total-estimator bias factors

The formulas below use ``s = τ/T = m/(N-1)``.

- `var_type = :totvar` (total variance against Allan variance):
  ``B = 1 - a\,s`` with ``a = 1/(3\ln 2)`` for flicker FM and ``a = 3/4``
  for random-walk FM
  ([Greenhall et al. (1999), Eq. (25) and Table I](@cite greenhall-1999-totvar);
  [SP1065 §5.11, Eq. (52)](@cite riley-2008-sp1065)), and ``B = 1`` for
  white FM. On PM noise the estimator reads high:
  ``B = 1 + (8/3)⌊m/2⌋/(N-2)`` for white PM, which is exact, and
  ``B = 1 + (0.593 + 0.068\ln m)\,s`` for flicker PM.
- `:mtot` (modified total against modified Allan): ``B = 0.995``, 0.851,
  0.771, 0.717 and 0.679 for white PM, flicker PM, white FM, flicker FM and
  random-walk FM, independent of ``τ`` from ``τ = 16τ_0``
  ([Howe and Peppler (2001), Table 2](@cite howe-2001-total-estimators),
  which lists ``a = B - 1``). At ``m = 2, …, 15`` the exact expectation at
  that ``m`` is used, up to 6 % from the published value, and ``B = 1/2``
  at ``m = 1``, exactly.
- `:htot` (Hadamard total against Hadamard): the same five values for white
  FM to random-run FM
  ([Howe et al. (2005), Table I](@cite howe-2005-tothvar)), with the same
  values below ``m = 16``. On PM noise the estimator reads high:
  ``B = 1.384 - 0.28/m`` (even ``m``) or ``1.370 - 0.82/m`` (odd ``m``) for
  white PM, and ``(5.15 + 1.44\ln m)/(4.75 + \ln m)`` less ``0.11/m``
  (even) or ``0.40/m`` (odd) for flicker PM. ``B = 1`` at ``m = 1``, where
  the estimate is the Hadamard deviation.
- `:mhtot` (modified Hadamard total against modified Hadamard):
  ``B = 0.900``, 0.822, 0.792, 0.783, 0.787, 0.800 and 0.820 for white PM
  to random-run FM from ``m = 16``, the exact value at each
  ``m = 2, …, 15``, and 124/225 at ``m = 1``.

A noise type not listed for a `var_type`, or any other `var_type`, gives
``B = 1``.

The PM values of `:totvar` and `:htot`, the values of `:mtot` and `:htot`
below ``m = 16`` and all of `:mhtot` have no published source: they are the
expectation of each statistic, computed in this package (see
[Total estimators on PM noise](@ref) and [MHTOTDEV bias and EDF](@ref)).
`published=true` leaves them out. It gives ``B = 1`` on PM for `:totvar` and
`:htot`, and the published value of `:mtot` and `:htot` at every ``m > 1``.
`:mhtot` is unchanged.

!!! note "SP1065 Table 11"
    [SP1065 §5.12](@cite riley-2008-sp1065) lists modified total bias
    factors of 1.06 to 1.31 and describes them as the ratio of the expected
    modified total variance to the modified Allan variance. The estimator
    reads low, so that ratio is below 1, and those values are not used.

```@docs
DEFAULT_CONFIDENCE
calculate_edf
bias_correction
confidence_intervals
```

## Bias functions for dead time

```@docs
bias_b1
bias_b2
bias_b3
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> using Random

julia> p = noise_gen(PhaseData, 4096, 1.0; sigma1=Dict(:WFM => 1e-12), rng=Xoshiro(1));

julia> adev(p, [1]; ci=false).dev[1] ≈ 1e-12
true
```

```jldoctest
julia> using SigmaTau

julia> bias_b1(4, 1, :RWFM)          # N/2 without dead time
2.0

julia> round(bias_b1(8, 2, 0.2); sigdigits=4)
1.629

julia> bias_b2(36, :RWFM)            # 100 s measured once an hour
53.5

julia> round(sqrt(bias_b2(36, :FFM)); digits=3)
1.915

julia> bias_b3(2, 8, 36, :WPM)
8.0

julia> round(bias_b3(2, 4, 2, :FFM); sigdigits=4)
0.7052
```
