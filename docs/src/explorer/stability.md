# Stability

The Stability page plots the frequency or time deviations of the latest analysis run against averaging time on logarithmic axes, and lists the numeric results beside the plot. The Explorer opens on this page.

[![The Stability page with one clock](../assets/explorer/stability.png)](../assets/explorer/stability.png)

## The readout

Above the plot, a summary line presents the main results at a glance. With one clock loaded, it reports four items for the estimator selected in [the table](#The-table):

- Its lowest deviation value and the averaging time where that minimum occurs (or notes that the curve has not turned up when the minimum is at the longest τ).
- Its deviation value at the shortest averaging time.
- The identified noise types from short to long τ.

With several clocks loaded, the readout names the most stable clock at the averaging time set in [Compare at τ](#Several-clocks) for the first estimator, along with how many times higher the next clock is. In a narrow window, only the first two items stay visible.

## The plot

**Frequency σy(τ)** and **Time σx(τ)** switch between fractional frequency deviations (dimensionless) and time deviations (in seconds). The page displays one kind of estimator at a time, and [Estimators and noise types](estimators.md) lists which estimators belong to each axis.

With one clock, each estimator appears as a separate colored line named in the legend. With several clocks, color identifies the clock and line style identifies the estimator, with the line styles listed in the status bar.

The text beside the axis buttons summarizes the active [side panel](panel.md#Options) settings: the confidence level, the τ grid, the bias correction (when a total or Thêo estimator is active), and the assumed noise type when automatic noise identification is not used.

| Control | Effect |
|:--------|:-------|
| **Noise ID** | Displays the noise type identified at each averaging time in a strip above the plot |
| **CI band** | Draws confidence intervals as a shaded band; when off, they appear as error bars |
| **Fit** | Overlays the [noise model](#The-noise-model) and lists its coefficients |
| **Pin run** | Keeps the curves of the current run on the plot as [pinned runs](#Pinned-runs) |
| Mask menu | On the time axis, overlays a [telecom mask](#Masks) |

Hovering over a plot point shows its averaging time and deviation value, together with the EDF and noise type used for its confidence interval (MTIE and TIE rms have no confidence interval). Both **Noise ID** and **CI band** depend on confidence interval calculations, so both are disabled when **Confidence intervals** is off in the side panel.

## Noise identification

The strip above the plot shows the noise type identified at each averaging time, grouped into stretches of matching type. It uses the first estimator in the active list that reports noise types, and it appears on the frequency axis only. [Noise types](estimators.md#Noise-types) explains the labels, and [Noise identification](../explanation/noise_identification.md) describes how they are determined.

Each label reflects the dominant local slope at that averaging time rather than an isolated noise source in the clock signal. For example, the record in the figure above contains white PM, white FM, and random-walk FM. Its stretches of FPM and FFM appear in the crossover regions between those noises, where the local slope matches an intermediate type ([How far to trust a label](../explanation/noise_identification.md#How-far-to-trust-a-label)).

With one clock, a dashed line above each stretch shows the theoretical slope of that noise type for that estimator, and dotted vertical lines mark transitions between types. Where a curve diverges from its slope guide, multiple noise processes are mixing or the label does not fit cleanly. With several clocks, each clock gets its own color-outlined strip and no slope guides are drawn.

## The table

With one clock, **Per-τ results** lists the computed values for the estimator chosen in its menu:

| Column | Holds |
|:-------|:------|
| **τ (s)** | The averaging time |
| **σ** | The deviation value |
| **EDF** | The equivalent degrees of freedom of the estimate |
| **noise** | The noise type at that averaging time |

Hovering over a row displays its [confidence interval](../explanation/confidence.md) and the number of terms in the estimate. All computed values are included in the TSV and JSON [exports](export.md).

Clicking a plot point or a **Per-τ results** row toggles selection of that averaging time τ. When a τ is selected, a vertical dashed marker line with its τ label appears on the plot, and the matching row in **Per-τ results** is highlighted and scrolled into view. Clicking the same τ again clears the selection.

## The noise model

**Fit** draws a power-law noise model, ``S_y(f) = \sum_α h_α f^α``, as a dotted line beneath each ADEV, MDEV, HDEV, MHDEV, and TDEV curve, showing the deviation produced by the model for each estimator. Under the table, **Noise model** lists every positive coefficient ``h_α`` and the model's ADEV at 1 s, 10 s, 100 s, 1000 s, ``10^4`` s, and one day, up to half the record span.

The model is fitted to the MHDEV of the record on the octave grid using nonnegative least squares over the five noise types from white PM to random-walk FM, matching [`powerlaw_fit`](@ref). Because the fit does not depend on the active estimator list or τ grid, a noise type absent from the data can still appear with a small positive coefficient; compare the dotted model curves against the measured curves before relying on a coefficient.

### A model built by hand

**Edit** opens a component list that replaces the automatic fit. Choose a noise type, enter the span of averaging times where that noise dominates the MHDEV (leaving either end blank keeps that end open), and press **Add**. Each component's level is fitted over its span to the residual MHDEV left by the other components, and all levels are refitted whenever a component is added or removed, as [`add_component!`](@ref) does. The Explorer updates the analysis automatically after each change.

While the component editor is open, a dashed gray line shows the residual MHDEV left by the current components. **Undo** removes the most recent component, and **Back to the automatic fit** clears them all. Each of the seven noise types can be added once.

The **From the fitted model** choice under **Noise type** in the side panel always uses the automatic fit, even when a manual model has been built here.

## Masks

On the time axis, the mask menu beside the checkboxes overlays ITU-T wander limits across MTIE and TDEV. With one clock, a summary card below the table reports how MTIE and TDEV compare against the selected mask:

| Text | Meaning |
|:-----|:--------|
| **passes, 8.6× under** | Every value is at or below its limit, with the closest point a factor of 8.6 under |
| **fails, 2.1× over** | The worst value exceeds its limit by a factor of 2.1 |
| **no τ in the mask's range** | The mask does not cover any averaging time in the run |

| Menu entry | Mask |
|:-----------|:-----|
| **G.811 PRC**, **G.811.1 ePRC** | Wander generation of a primary reference clock, and of an enhanced primary reference clock |
| **G.812 type I**, **types II, III** | Wander generation of a node clock of type I, and of types II and III |
| **G.813 SEC opt 1**, **opt 2** | Wander generation of an SDH equipment clock, options 1 and 2 |
| **G.8262 EEC opt 1**, **opt 2**, **G.8262.1 eEEC** | Wander generation of a synchronous equipment clock, options 1 and 2, and of an enhanced synchronous equipment clock |
| **G.8272 PRTC-A**, **PRTC-B**, **G.8272.1 ePRTC** | Wander generation of a primary reference time clock of class A, class B, and enhanced class |
| **G.823 PRC**, **SSU**, **SEC**, **PDH interface** | Network wander limits at the four interface types |

The card and the tooltip on each mask line identify the ITU-T recommendation edition and table used for the limits, and [`TELECOM_MASKS`](@ref) lists the full set. Although the recommendations specify measuring MTIE and TDEV through a 10 Hz low-pass filter (or at 1 sample/s unfiltered for a 1 PPS output), the Explorer applies no filter and checks the record as measured, matching [`mask_check`](@ref).

## Pinned runs

**Pin run** keeps the curves of the last run on the plot as thin broken lines beneath subsequent runs. Each pinned run appears as a chip beside the button (**Pin 1**, **Pin 2**, and so on); hovering over a chip lists its estimators, τ grid, analysis range, and drift removal settings, and clicking × removes it.

To inspect the effect of a setting change, pin a baseline run, change drift removal, analysis range, or bias correction, and run again. Pins are included in plot image exports, while data exports and saved sessions omit them.

## Tables of phase noise

A [table of phase noise](data.md#A-table-of-phase-noise) opened on the Data page behaves as a clock on the Stability page. Its curves show the ADEV, MDEV, HDEV, MHDEV, and TDEV contributed by the noise inside its frequency band, without confidence intervals or noise type labels, and other estimators return no curve. Hovering over a row in **Per-τ results** reports the additional noise that frequencies outside the table's band would contribute.

## Several clocks

With several clocks loaded, the side card becomes **Compare at τ**, showing each clock's deviation at one selected averaging time for the first three estimators on the active axis. The lowest value in each column is bolded to highlight the most stable clock at that τ. Clicking on the plot snaps the comparison line to the nearest averaging time in the run and marks it with a vertical dashed line; the card's τ menu performs the same selection.

[![Three clocks on the Stability page](../assets/explorer/stability-clocks.png)](../assets/explorer/stability-clocks.png)
