# Synthesis

The Synthesis page defines noise models for up to eight simulated clocks, previews the analytical stability curve of each model, and generates synthetic time-domain records. Use it to inspect how each noise process shapes a stability curve and to generate test records with known noise for evaluating estimators or time scales.

[![The Synthesis page with two clocks](../assets/explorer/synthesis.png)](../assets/explorer/synthesis.png)

## The noise of a clock

Each clock model is a sum of up to four independent noise processes. Each process has two linked fields representing the same noise level in two forms: the [clock model](../explanation/clock_model.md) coefficient and the power-law coefficient ``h_α`` in ``S_y(f) = h_α f^α``. Editing either field updates the other automatically; setting a level to 0 omits that process.

| Noise | Model | Unit | Power law |
|:------|:------|:-----|:----------|
| White PM | ``R`` | s² | ``h_2 = 8π^2τ_0 R`` |
| White FM | ``q_1`` | s | ``h_0 = 2 q_1`` |
| Random-walk FM | ``q_2`` | 1/s | ``h_{-2} = q_2/(2π^2)`` |
| Random-run FM | ``q_3`` | 1/s³ | ``h_{-4} = q_3/(8π^4)`` |

These conversions follow [`ClockModel`](@ref). Because ``R`` is the variance of white PM on a single phase sample, the corresponding ``h_2`` depends on the sample interval ``τ_0``. Because the Synthesis page does not include flicker noise, use [`noise_gen`](@ref) in Julia to simulate flicker FM or flicker PM.

Click **Add a clock** to append a new clock initialized with the last clock's noise parameters, or click **Remove** to delete one. Edit the text field beside a clock's color swatch to rename it.

## Predicted stability

The preview plot displays the analytical deviation predicted by each model on the octave τ grid for **Samples** samples at interval **τ₀**. Use **Preview** to select MDEV, ADEV, or MHDEV. The curves are evaluated analytically using [`powerlaw_sigma`](@ref) and update immediately as values change, without simulating any time series.

Because ADEV and MDEV do not converge for random-run FM, any clock with a nonzero ``q_3`` level is plotted only when **Preview** is set to MHDEV.

## Generating the clocks

Click **Generate** to simulate the configured clocks using **Samples**, **τ₀**, and **Seed**, matching [`simulate_clock`](@ref) and [`simulate_ensemble`](@ref). Reusing the same seed reproduces the exact records. Multiple clocks are simulated simultaneously against a shared ideal reference with common timestamps.

Generated clocks are appended to any clocks already loaded. Generating one clock opens the [Data](data.md) page; generating two or more opens the [Ensemble](ensemble.md) page, which forms a time scale from them. Click **Run analysis** to analyze the generated records like any other dataset.

| Field | Range |
|:------|:------|
| **Samples** | Whole number, 64 or more |
| **τ₀ (s)** | Greater than 0 |
| **Seed** | Whole number, 0 or more |
