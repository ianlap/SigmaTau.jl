# Ensemble

The Ensemble page analyzes a group of clocks measured against a common reference across three views:

- **Time scale** combines the clocks into a weighted ensemble that is more stable than any single clock, plotting the stability of the scale, the stability of each clock, and the clock weights over time.
- **N-cornered hat** separates the individual stability of each clock from paired comparisons without forming a scale ([The N-cornered hat](ensemble.md#The-N-cornered-hat)).
- **Two channels** treats two columns of one file as simultaneous measurements of a single device and extracts their shared noise ([Two channels](ensemble.md#Two-channels-of-one-device)).

[![The Ensemble page](../assets/explorer/ensemble.png)](../assets/explorer/ensemble.png)

## The clocks

The Ensemble page draws its clocks from the first available source in this order:

1. Two or more clock columns from one loaded file measured at the same instants against a common reference (plain multi-column files, named-column tables, or RINEX clock files).
2. An ensemble simulated together on the [Data](data.md#Simulated-records) or [Synthesis](synthesis.md) page.
3. Four simulated clocks of 16384 samples at 1 s generated automatically when no file or simulated ensemble is loaded.

If a loaded file provides too few clocks (a single clock, or two columns where one is marked as the reference), the Ensemble page does not fall back to simulated clocks; instead, it reports how many clocks the file contains and waits for additional columns selected via **Import settings…** on the Data page or loaded from another file.

A note in the side panel lists the active clocks. Any clock marked as **Reference** or removed with × is excluded from **Time scale**, whereas hidden clocks remain included. **N-cornered hat** includes the **Reference** clock because it forms pairwise differences in which the common reference cancels (unless **The reference counts as a clock** is unchecked).

All three views (**Time scale**, **N-cornered hat**, and **Two channels**) read the columns directly as configured in the [import dialog](data.md#The-import-dialog). Drift removal, outlier removal, and the analysis range from the Data page do not apply on the Ensemble page; Data page gap filling does not apply either, except that **Two channels** always fills gaps by reflection.

When phase columns contain gaps (missing samples), **Time scale** forms the scale without the missing clock at those epochs ([Clocks that drop out and return](../reference/ensemble.md#Clocks-that-drop-out-and-return)). Greenhall, Jones–Tryon, and Stein first fit a clock model to each clock using epochs where that clock and at least two others are present; if a file leaves a clock with too few co-measured samples, the model fit fails, whereas AT1, AT2, and EWFA still form a scale. Frequency columns with missing samples cannot be read.

## Settings

These controls appear in the side panel for the **Time scale** view.

| Setting | Algorithms | Effect |
|:--------|:-----------|:-------|
| **Algorithm** | | Selects one of the six time-scale algorithms listed below |
| **Pivot clock** | Greenhall, Jones–Tryon, Stein | Sets the clock at which the scale is read |
| **Largest weight** | AT1, AT2, Stein | Caps any single clock's weight between ``1/k`` (for ``k`` clocks) and 1 (no cap) |
| **Frequency steps** | AT2 | Selects **Off**, **Best**, or **Real** for detecting frequency steps and adjusting the scale |
| **Models** | Greenhall, Jones–Tryon, Stein (simulated clocks) | Selects **As simulated** (true generation models) or **Fitted** (models estimated from comparisons, as for a file) |
| **Flicker states** | Greenhall, Jones–Tryon (fitted models) | Switches **Off** or **On** whether each clock's model retains flicker FM and flicker PM |
| **Clocks against** | | Selects **Reference** or **Scale** for plotting individual clock curves ([What is shown](ensemble.md#What-is-shown)) |

| Algorithm | Scale |
|:----------|:------|
| **AT1** | Weights each clock by the inverse of its running prediction-error variance ([Weiss and Weissert (1991)](@cite weiss-weissert-1991-at2)) |
| **AT2** | Extends AT1 by tracking each clock's frequency with a Kalman filter from the same paper. With **Frequency steps** enabled, a clock exhibiting a step is temporarily down-weighted: **Best** recomputes the scale from the step onward, whereas **Real** preserves previously issued values and corrects subsequent ones |
| **EWFA** | Assigns equal weight to every clock ([Kettering (2023), §3.1](@cite kettering-2023-clock-ensemble)) |
| **Greenhall** | Runs a joint Kalman filter over all clocks using the covariance reduction of [Greenhall (2003)](@cite greenhall-2003-jones-tryon), read at the pivot clock |
| **Jones–Tryon** | Runs the joint Kalman filter without covariance reduction ([Jones and Tryon (1983)](@cite jones-tryon-1983-estimating-time)), so individual clock weights are not defined |
| **Stein** | Implements the KAS-2 scale of [Stein (2003)](@cite stein-2003-demystified) and [Levine (2012)](@cite levine-2012-statistical-modeling): a Kalman filter on each clock's difference from the pivot, with separate phase, frequency, and aging weights (the plotted weights are the phase weights) |

[`timescale`](@ref) documents the equations of each algorithm and any departures from the published references. The three Kalman scales require three or more clocks and a noise model for each clock; for file-based clocks, those models are fitted from the comparisons using [`clock_models`](@ref).

For simulated clocks, **Models** compares ideal versus estimated modeling. **As simulated** uses the true noise models used to generate the clocks, whereas **Fitted** estimates models from the comparisons alone, showing what a record of that length resolves. The two choices diverge most at long averaging times, where the fit resolves the random-walk FM of the quietest clock least accurately ([Fitted models](../reference/ensemble.md#Fitted-models)): across 20 simulated 100 000-sample records of four clocks with variances stepped by factors of 4, Greenhall stayed at 0.87 of the best clock across all averaging times with **As simulated**, compared with 0.87 up to 100 s, 0.93 at 1000 s, and 1.03 at 3000 s with **Fitted**. Because the fit has no term for random-run FM, it fails on clocks dominated by that noise.

Each fitted model includes white FM, random-walk FM, and white PM reading noise. With **Flicker states** off, flicker PM is folded into reading noise and flicker FM is omitted. With **Flicker states** on, flicker FM is also fitted and any detected flicker FM and flicker PM are retained as [Markov states](../explanation/clock_model.md#Flicker-states) across the averaging times where each is significant. On short records, noise fluctuations can trigger false flicker terms: across four simulated 2048-sample clocks with pure white and random-walk FM, one clock received two flicker FM states.

The Ensemble page recomputes automatically whenever it is opened or when the clocks or settings change, so no **Run** is needed.

## What is shown

The upper plot shows the Allan deviation of the time scale against the reference as a solid line, together with each clock as a dotted line. The status line above the plot names the algorithm, sample count, sample interval, and reference, and notes when flicker states are active.

With simulated clocks, the reference is ideal, so the solid curve shows the true stability of the scale. With measured files, the solid curve includes the reference noise and therefore reflects the scale stability only at averaging times where the reference is more stable than the scale.

**Clocks against** determines what the dotted clock curves represent:

- **Reference**: plots each clock as measured against the reference, placing the scale and individual clocks on a common reference for direct comparison (recommended for simulated clocks).
- **Scale**: plots each clock against the computed scale (useful for measured files whose reference may be noisier than the clocks under test).

A clock plotted against the scale does not show the clock's stability in isolation because the scale contains a fraction ``w`` of that clock (its weight), which cancels in the difference. With inverse-variance weights on independent clocks, the scale reaches ``\sqrt{w}`` of the clock's deviation while the clock against the scale sits at ``\sqrt{1 - w}``. Consequently, a clock holding more than half the weight appears below the scale curve even though the scale is more stable.

For simulated clocks, a note below the table reports the scale's stability as a fraction of the best clock at the shortest averaging time, alongside the theoretical limit for optimal fixed weights, ``σ^{-2} = \sum_i σ_i^{-2}`` ([Weiss and Weissert (1991), Eq. (4) and Appendix A](@cite weiss-weissert-1991-at2)). For ``N`` identical independent clocks that limit is ``1/\sqrt{N}``, moving closer to 1 as the clocks become more unequal (for example, 0.87 for four clocks with variances in geometric ratio 4).

The **Weights** plot tracks each clock's weight over time, and the table summarizes each clock:

| Column | Holds |
|:-------|:------|
| **Weight** | Final weight at the end of the record |
| **Mean** | Mean weight over the second half of the record |
| **RMS error** | RMS prediction error over the second half, in seconds |
| **White FM** | Fitted white FM parameter ``q_1`` for Kalman scales |

Because Jones–Tryon defines no clock weights, the weights plot is omitted and both weight columns stay empty.

If the model fit assigns zero white FM to a clock because the record does not resolve it, a Kalman scale assigns nearly all weight to that clock and tracks it closely; a note below the table identifies any such clock (AT1 does not use clock models). With **Flicker states** enabled, a note below the table lists the Markov state count per clock (such as `2 FM + 1 PM`) or reports that no clock required flicker states.

## The N-cornered hat

A pairwise comparison contains the combined noise of both clocks. With three or more independent clocks compared in pairs, individual clock variances can be isolated because each pair's variance equals the sum of its two clocks' variances, yielding enough equations to solve for every clock ([Gray and Allan (1974)](@cite gray-1974-three-cornered-hat); [SP1065 §10.14](@cite riley-2008-sp1065)). [`ncornered_hat`](@ref) documents the equations and confidence intervals.

[![The N-cornered hat on the Ensemble page](../assets/explorer/ensemble-hat.png)](../assets/explorer/ensemble-hat.png)

For a loaded file, each column is measured against the file's reference, and the Ensemble page forms every pairwise difference so the common reference cancels. Because the reference itself serves as an additional corner, a file with two clock columns provides three clocks in total; simulated clocks have an ideal reference (which contributes no noise), so at least three simulated clocks are required.

| Setting | Effect |
|:--------|:-------|
| **Method** | Selects **Hat**, **Groslambert covariance**, or **Groslambert, KLTS interval**, described below |
| **Deviation** | Selects the separated deviation: ADEV, MDEV, HDEV, MHDEV, PDEV, TDEV, or HTDEV (the two covariance methods apply to ADEV only) |
| **Columns hold** | Shown for 3-column files: **Clocks** (each column measured against a common reference) or **Pairs** (differences A−B, B−C, and C−A measured independently) |
| **The reference counts as a clock** | Shown for files with 3 or more clocks; unchecking excludes the reference so the hat solves only the file's clocks |

| Method | Result |
|:-------|:-------|
| **Hat** | Computes the deviation of every pair and solves the linear system for each clock ([`ncornered_hat`](@ref)) |
| **Groslambert covariance** | Computes the average product of second differences between pairs sharing a clock ([`groslambert`](@ref); [Vernotte et al. (2016)](@cite vernotte-2016-gcov)). Noise unique to a single measurement channel, such as counter noise, drops out; for three clocks against one reference this matches the Hat on ADEV, while differing for **Pairs** |
| **Groslambert, KLTS interval** | Uses the Groslambert covariance with the confidence interval of [Lantz et al. (2019)](@cite lantz-2019-klts) instead of the ``χ^2`` interval; available for three clocks with no missing samples |

**τ grid** and **Confidence** below the method controls match the averaging time grid and confidence level on the [Stability](panel.md#Options) page, and changes sync in both directions. When phase columns contain gaps, **Hat** and **Groslambert covariance** skip terms that touch missing samples.

The plot draws each clock's separated deviation as a solid line with confidence intervals over the measured pair deviations in thin dotted lines. The table lists each clock's deviation at the shortest τ and the count of averaging times where it is **Resolved**.

Because the hat subtracts one measured variance from combinations of others, estimates can turn negative when a clock is much more stable than the others, when clocks share correlated noise, or when few samples remain (typically at long ``τ``). Since a negative variance has no real deviation, that clock is unresolved at that τ and no point is plotted; with the KLTS interval, a ▽ marker shows the upper limit implied by the measurements.

## Two channels of one device

When one device is measured simultaneously across two independent channels or against two independent references, the two records share only the device noise. The **Two channels** view uses two columns from the loaded file to compute the [two-channel measurements](../guide/cross.md): the cross Allan deviation ([`cross_adev`](@ref)) and the cross-spectrum ([`cross_psd_y`](@ref)). Simulated clocks are not offered in this view.

| Setting | Effect |
|:--------|:-------|
| **Channel A**, **Channel B** | Selects the two columns to cross-correlate (defaulting to the first two clocks of the file) |
| **τ grid** | Selects the averaging time grid, shared with the [Stability](panel.md#Options) page |

Both channels are read directly as imported, and because cross-spectral and cross-deviation estimates require evenly sampled records without missing samples, gaps in either channel are always filled by reflection regardless of the Data page's gap-filling setting. A note below the table reports how many samples were filled in each channel and warns if filled samples exceed 30 % of a record, matching the Data page threshold.

The upper plot displays the cross Allan deviation as a solid line with uncertainty bars spanning ``\sqrt{σ_{ab}^2 - u}`` to ``\sqrt{σ_{ab}^2 + u}``, where ``u`` is the standard uncertainty of the cross variance ([Vernotte and Lantz (2019)](@cite vernotte-2019-tch-gcov-uncertainty)), overlaid on dotted curves of each individual channel's ADEV. Wherever the cross variance does not exceed ``u``, the device lies below the channel measurement floor and a ▽ marker plots the upper bound ``\sqrt{σ_{ab}^2 + u}``. The lower plot shows the positive real part of the cross-spectrum ``S_y(f)``, a dashed curve for the residual noise floor left by uncorrelated channel noise after averaging, and the individual spectrum of each channel. The table lists the cross deviation and both single-channel deviations at every averaging time.
