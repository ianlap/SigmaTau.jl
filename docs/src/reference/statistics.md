# Noise and statistics

When called with `ci=true`, an estimator identifies the noise type at each
averaging time, computes the equivalent degrees of freedom (EDF) and
confidence limits, and applies any total-estimator bias correction. The
underlying functions are exported for standalone use alongside
[`noise_gen`](@ref), which simulates test records for this documentation.

| Function | Step |
|:---------|:-----|
| [`noise_gen`](@ref) | Simulates power-law noise ([Simulated noise](../explanation/noise.md#Simulated-noise)) |
| [`identify_noise`](@ref) | Identifies the noise type at each ``τ`` ([Noise identification](../explanation/noise_identification.md)) |
| [`noise_id_nnls`](@ref) | Fits a nonnegative mixture of all noise types ([Fitting a model to a record](../explanation/noise.md#Fitting-a-model-to-a-record)) |
| [`calculate_edf`](@ref) | Computes the equivalent degrees of freedom ([Confidence intervals](../explanation/confidence.md#Equivalent-degrees-of-freedom)) |
| [`bias_correction`](@ref) | Computes the bias factor of a total estimator ([Bias correction](../explanation/bias.md)) |
| [`confidence_intervals`](@ref) | Computes χ² confidence limits ([Confidence intervals](../explanation/confidence.md)) |
| [`bias_b1`](@ref), [`bias_b2`](@ref), [`bias_b3`](@ref) | Compute Barnes's bias functions for samples with dead time ([Dead time](../explanation/dead_time.md)) |

## Noise

```@docs
noise_gen
identify_noise
noise_id_nnls
```

## EDF, bias and confidence intervals

### EDF by estimator

[`calculate_edf`](@ref) selects the EDF model by estimator and noise type,
returning `NaN` when the variance diverges (flicker-walk and random-run FM
for `:adev` and `:mdev`). Full formulas, parameter tables, and simulation
coverage results appear in [Confidence intervals](../explanation/confidence.md),
[Total estimators on PM noise](../explanation/total_pm.md), and
[MHTOTDEV bias and EDF](../explanation/mhtotdev.md).

| Estimator | Noise range | Model summary | Source |
|:----------|:------------|:--------------|:-------|
| `:adev`, `:mdev`, `:hdev`, `:mhdev` | Convergent power laws | Full overlapping generalized-autocovariance algorithm | [Greenhall and Riley (2003), §3.6](@cite greenhall-2003-edf-stability) |
| `:totdev` | WPM to RWFM | ``b\,T/τ - c`` on FM; package PM model for WPM and FPM; `:adev` EDF at ``m = 1`` | [Greenhall et al. (1999), Eq. (26)](@cite greenhall-1999-totvar); [SP1065 Table 7](@cite riley-2008-sp1065); [Total estimators on PM noise](../explanation/total_pm.md) |
| `:mtotdev` | WPM to RWFM | ``(T/τ)/(b_0 + b_1 τ/T)`` from ``τ = 16τ_0`` (SP1065 Table 8 is not used); `:mdev` EDF below ``16τ_0`` | [Howe and Peppler (2001), Table 2](@cite howe-2001-total-estimators) |
| `:htotdev` | WPM to RRFM | Same rational form from ``m = 2`` on FM; package PM model for WPM and FPM; `:hdev` EDF at ``m = 1`` | [Howe et al. (2005), Eq. (7) and Table I](@cite howe-2005-tothvar); [Total estimators on PM noise](../explanation/total_pm.md) |
| `:mhtotdev` | WPM to RRFM | Package four-term polynomial in ``τ/T`` from ``m = 2``; `:mhdev` EDF at ``m = 1`` | [MHTOTDEV bias and EDF](../explanation/mhtotdev.md) |
| `:theo1` | WPM to RWFM | Empirical formulas, clamped to at least 1 | [SP1065 §5.2.15, Table 3](@cite riley-2008-sp1065) |
| `:theobr` | WPM to RWFM | `:theo1` EDF reduced on WFM, FFM, and RWFM for bias-ratio scatter; `:theo1` EDF on PM | [`theo1`](@ref); [Confidence intervals](../explanation/confidence.md) |
| `:pdev` | WPM to RWFM | Non-integer-stride PDEV approximation; `:adev` EDF at ``m = 1`` | [Vernotte et al. (2021), Eqs. (16), (18), and (22) to (24)](@cite vernotte-2021-pvar-noninteger) |

### Total-estimator bias factors

[`bias_correction`](@ref) returns the variance ratio
``B = E[\text{total variance}] / E[\text{parent variance}]`` so estimators
divide the deviation by ``\sqrt{B}``; any unlisted noise type or
`var_type` returns ``B = 1``. Full formulas, exact values for ``m < 16``,
and derivations appear in [Bias correction](../explanation/bias.md),
[Total estimators on PM noise](../explanation/total_pm.md), and
[MHTOTDEV bias and EDF](../explanation/mhtotdev.md).

| `var_type` | Parent | Noise range | Bias factor ``B`` | Source |
|:-----------|:-------|:------------|:------------------|:-------|
| `:totvar` | Allan | WFM, FFM, RWFM; WPM, FPM | ``1`` (WFM) or ``1 - a\,τ/T`` (FFM, RWFM); package ``τ/T`` forms above 1 on PM | [Greenhall et al. (1999), Eq. (25) and Table I](@cite greenhall-1999-totvar); [SP1065 §5.11, Eq. (52)](@cite riley-2008-sp1065); [Total estimators on PM noise](../explanation/total_pm.md) |
| `:mtot` | Modified Allan | WPM to RWFM | ``0.995`` to ``0.679`` for ``m ≥ 16``; exact expectation for ``2 ≤ m ≤ 15``; ``1/2`` at ``m = 1`` | [Howe and Peppler (2001), Table 2](@cite howe-2001-total-estimators); [Bias correction](../explanation/bias.md) |
| `:htot` | Hadamard | WFM to RRFM; WPM, FPM | ``0.995`` to ``0.679`` on FM for ``m ≥ 16`` (exact for ``2 ≤ m ≤ 15``); package ``m``-dependent forms above 1 on PM; ``1`` at ``m = 1`` | [Howe et al. (2005), Table I](@cite howe-2005-tothvar); [Total estimators on PM noise](../explanation/total_pm.md) |
| `:mhtot` | Modified Hadamard | WPM to RRFM | ``0.900`` to ``0.783`` across all seven noises for ``m ≥ 16``; exact for ``2 ≤ m ≤ 15``; ``124/225`` at ``m = 1`` | [MHTOTDEV bias and EDF](../explanation/mhtotdev.md) |

Passing `published=true` omits the package-derived PM models and exact
``m < 16`` values: `:totvar` and `:htot` return ``B = 1`` on PM noise,
`:mtot` and `:htot` apply their published ``m ≥ 16`` constants to every
``m > 1``, and `:mhtot` is unchanged.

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
