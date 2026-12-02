# Estimators and noise types

This page serves as a quick reference for the estimator names, noise labels, confidence intervals, and bias corrections displayed in the Explorer. For full mathematical definitions and references, see the Background pages, and for guidance on choosing an estimator for a given measurement goal, see [Choosing an estimator](../guide/choosing.md).

## Estimators

Every estimator operates on phase data at averaging times ``τ = mτ_0`` taken from the τ grid in the [side panel](panel.md#Options). When a frequency record is loaded, the Explorer integrates it to phase before computing deviations.

The frequency estimators return dimensionless fractional frequency deviations ``σ_y(τ)``:

| Estimator | Name | What it gives |
|:----------|:-----|:--------------|
| ADEV | Overlapping Allan deviation, [`adev`](@ref) | The standard measure of fractional frequency stability |
| MDEV | Modified Allan deviation, [`mdev`](@ref) | Separates white PM from flicker PM, whereas ADEV gives nearly the same slope for both |
| HDEV | Overlapping Hadamard deviation, [`hdev`](@ref) | Rejects linear frequency drift |
| MHDEV | Modified Hadamard deviation, [`mhdev`](@ref) | Separates white PM from flicker PM while rejecting linear frequency drift |
| PDEV | Parabolic deviation, [`pdev`](@ref) | Deviation matched to Ω counter readings; separates white PM and flicker PM like MDEV |
| TOTDEV | Total deviation, [`totdev`](@ref) | ADEV variant that gains extra degrees of freedom at long averaging times |
| MTOTDEV | Modified total deviation, [`mtotdev`](@ref) | Total deviation form of MDEV |
| HTOTDEV | Hadamard total deviation, [`htotdev`](@ref) | Total deviation form of HDEV |
| MHTOTDEV | Modified Hadamard total deviation, [`mhtotdev`](@ref) | Total deviation form of MHDEV |
| Thêo1 | [`theo1`](@ref) | An estimate of ADEV extending out to three quarters of the record duration |
| ThêoH | [`theoh`](@ref) | Combines ADEV at short averaging times with bias-corrected Thêo1 at long averaging times |

The time estimators return time deviations ``σ_x(τ)`` in seconds:

| Estimator | Name | What it gives |
|:----------|:-----|:--------------|
| TDEV | Time deviation, [`tdev`](@ref) | MDEV scaled by ``τ/\sqrt{3}`` |
| HTDEV | Hadamard time deviation, [`htdev`](@ref) | MHDEV scaled by ``τ/\sqrt{10/3}``, defined in this package |
| TTOTDEV | Time total deviation, [`ttotdev`](@ref) | MTOTDEV scaled by ``τ/\sqrt{3}`` |
| MTIE | Maximum time interval error, [`mtie`](@ref) | Largest peak-to-peak time error observed within any window of duration ``τ`` |
| TIE rms | Rms time interval error, [`tierms`](@ref) | Root mean square change in time error over duration ``τ`` |

ADEV, MDEV, HDEV, MHDEV, TDEV, HTDEV, MTIE, and TIE rms skip any summation term that touches a missing sample. The total and Thêo estimators require a complete record without gaps.

On a record of ``10^5`` samples, MTOTDEV, HTOTDEV, MHTOTDEV, TTOTDEV, and both Thêo estimators take a few seconds to compute, whereas the overlapping estimators finish in a fraction of a second.

## Noise types

Clock phase and frequency noise is modeled as a sum of power-law spectral densities, ``S_y(f) = \sum_α h_α f^α``. The noise label at a given averaging time identifies the power-law term that dominates there, where PM stands for phase modulation and FM stands for frequency modulation:

| Label | Noise | ``α`` | ADEV | MDEV |
|:------|:------|------:|:-----|:-----|
| WPM | White PM | 2 | ``τ^{-1}`` | ``τ^{-3/2}`` |
| FPM | Flicker PM | 1 | ``τ^{-1}``, nearly | ``τ^{-1}`` |
| WFM | White FM | 0 | ``τ^{-1/2}`` | ``τ^{-1/2}`` |
| FFM | Flicker FM | −1 | ``τ^{0}`` | ``τ^{0}`` |
| RWFM | Random-walk FM | −2 | ``τ^{1/2}`` | ``τ^{1/2}`` |
| FWFM | Flicker-walk FM | −3 | none | none |
| RRFM | Random-run FM | −4 | none | none |

The last two columns list the asymptotic log-log slope of each deviation. HDEV follows ADEV, MHDEV and PDEV follow MDEV, and the total and Thêo estimators follow the underlying deviations they extend. Because the Allan variances do not converge for FWFM or RRFM, those two labels appear only for the Hadamard family, where they take slopes of ``τ^1`` and ``τ^{3/2}`` respectively ([Power-law noise](../explanation/noise.md) gives the complete table).

Unless a fixed type is selected under **Noise type** in the side panel, each run determines the label by automatic [noise identification](../explanation/noise_identification.md). That label sets the equivalent degrees of freedom (EDF) used for confidence intervals, as well as the bias factor applied to total and Thêo estimators.

## Confidence intervals

Each deviation's confidence interval is computed from a ``χ^2`` distribution with the estimate's equivalent degrees of freedom (EDF) at the level set by **Confidence intervals**. Because EDF depends on the estimator, noise type, averaging time, and record length, it decreases toward longer averaging times, causing intervals to widen. Choosing 68.3 % corresponds to one standard deviation of a normal distribution. See [Confidence intervals](../explanation/confidence.md) for the exact formulas and accuracy checks.

MTIE and TIE rms do not carry confidence intervals.

## Bias correction

Because total estimators and Thêo1 reuse data segments across the record to increase degrees of freedom, their expectations differ from the underlying Allan or Hadamard deviations by a noise-dependent bias factor. The **Bias correction** option selects which set of factors to apply:

| Choice | Factors |
|:-------|:--------|
| **Exact** | Factors computed by SigmaTau.jl for every noise type and averaging factor |
| **Published tables** | Factors from NIST SP 1065 and the original estimator papers |
| **As Stable32** | Factors matching Stable32 for each estimator |
| **None** | Uncorrected raw estimates, matching allantools |

[Bias correction](../explanation/bias.md) lists all factors with their sources and illustrates how each setting shifts each estimator.
