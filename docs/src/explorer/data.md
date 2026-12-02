# Data

The Data page manages the loaded clock records: where each record comes from, how it was parsed, its summary statistics, and what preparation steps run before each analysis. When multiple clocks are loaded, it shows the clock selected in the [list of clocks](panel.md#Clocks).

[![The Data page with a record of one clock](../assets/explorer/data.png)](../assets/explorer/data.png)

## Opening a file

Click **Open a file…** to load a text file of readings, or drop a file anywhere in the window. Once a file is loaded, the card displays its filename, import summary, and three actions:

| Button | Action |
|:-------|:-------|
| **Import settings…** | Reopens the import dialog for the active file |
| **Open another file…** | Replaces the active clock with another file |
| **+ Add clock** | Opens a file as an additional clock while keeping existing clocks loaded |

Supported file formats match [`read_data`](@ref):

- Delimited text columns (whitespace, commas, or tabs) with `NaN` for missing samples; lines starting with `#` are skipped, and a leading row of text labels is used as column names.
- Stable32 phase and frequency files (`.phd`, `.frd`) and TimeLab files (`.tim`), reading the sample interval from the file header.
- Counter readings, one per line in SCPI scientific notation (`+9.999999999E+06`), where frequencies in hertz become fractional frequency and time intervals become phase.
- Tables with named columns and ISO 8601 timestamps.
- BIPM files for UTC − UTC(k) and rapid UTC (UTCr − UTC(k)).
- RINEX clock files (`.clk`), from which individual clocks are selected in a list.
- Phase noise tables with offset frequency beside ``ℒ(f)``, ``S_φ(f)``, ``S_x(f)``, or ``S_y(f)``, which load as a [table of phase noise](#A-table-of-phase-noise).

Gzip-compressed files (`.gz`) are decompressed automatically when opened.

Under **Or open a real record**, three bundled sample datasets open through the import dialog and replace any currently loaded clocks:

| Record | Clocks |
|:-------|:-------|
| **Five time scales** | UTCr − UTC(k) for NIST, USNO, PTB, OP, and NICT, one sample per day from 2013 (BIPM rapid UTC) |
| **Two quartz oscillators in orbit** | Ultra-stable oscillators on the GRACE-FO satellites against GPS time, sampled every 30 s for 5.8 days |
| **GNSS and station clocks** | One day of 21 clocks against a hydrogen maser: Galileo, GPS, and GLONASS satellites, plus masers, caesium, rubidium, and crystal clocks on the ground (GFZ) |

For **GNSS and station clocks**, the dialog preselects six clocks: one satellite per constellation (E08, G08, R05) and three station masers (HERS, PIE1, ZECK), which populate both a time scale and an N-cornered hat on the [Ensemble](ensemble.md) page. Any of the remaining clocks can be selected with a click.

Their sources, licenses, and citations are listed in `app/web/ui/samples/README.md`.

## The import dialog

The import dialog previews the top of the file along with settings inferred from the column names, header, and value magnitudes. When multiple columns contain readings (such as `maser1 phase (s)` and `maser2 phase (s)`), each is preselected as a clock and the load button displays the count (for example, **Load 6 clocks**). Always verify the inferred settings, especially the record type, before loading.

[![The import dialog with a file of three clocks](../assets/explorer/import.png)](../assets/explorer/import.png)

Each column header provides a menu:

| Choice | The column holds |
|:-------|:-----------------|
| **Ignore** | Data to skip |
| **Time (s)**, **Time (days, MJD)**, **Time (h)**, **Time (min)** | The timestamp of each reading in that unit |
| **Clock** | Readings for one clock |

Every column marked **Clock** becomes a separate clock measured against the same reference at the same timestamps; clicking a column name toggles it as a clock. Explorer strips units and the words *phase* or *freq* from the default clock name (`maser1 phase (s)` becomes `maser1`), unless stripping them would give two columns the same name.

| Setting | Meaning |
|:--------|:--------|
| **Record type** | **Phase (time error)** or **Fractional frequency** |
| **Phase units**, **Frequency units** | Seconds to picoseconds for phase, and fractional, ppm, ppb, or ppt for frequency. The field below accepts a custom multiplier expression using numbers, `pi`, `+ - * /`, and parentheses, such as `1/(2*pi*5e14)` for optical carrier phase in radians |
| **Sample interval τ₀** | Derived from the time column step or file header; enter it manually if neither provides it |
| **Measured against** | Reference name displayed beside **As measured** in the clocks list |
| **Clock name**, **Clock names** | Clock labels used on plots and in exports |
| **Remember for files like this** | Automatically applies these settings to subsequent files with the same extension, column count, and column names without reopening the dialog |

When the time column skips intervals, the dialog reports the number of gaps, total missing samples, and percentage of the span they represent. Those missing intervals enter the record as missing samples.

The dialog also flags suspicious units: when phase changes by more than 1 s, when fractional frequency exceeds ``10^{-3}``, or when the filename or column name contains `rad`, `ns`, `ps`, `ppb`, `ppm`, or `Hz` while unity scaling is selected. Selecting the matching unit or entering a scaling factor clears the warning. For files loaded without the dialog, the record check repeats this warning, and `sigmatau check` prints it to standard error.

In Stable32 files (`.phd`, `.frd`), zero values mark missing samples (except the first and last samples of a phase file). The dialog counts these zeros and treats them as missing samples by default; enable **Keep zeros as readings** if zeros in quantized data are valid measurements.

When a file loads using remembered settings, the status bar notes it. Stable32 files containing zeros still open the dialog unless the remembered settings explicitly enable **Keep zeros as readings**. Use **Import settings…** on the Data page to reopen the dialog at any time. Because remembered settings match on file extension, column count, and column names, check the summary line under the filename when mixing distinct file types that share a layout.

## Simulated records

**Synthesize** generates a synthetic record in place of an opened file using the specified sample count, sample interval, and seed. The simulated signal combines white FM and random-walk FM with standard deviations of ``10^{-12}`` and ``10^{-14}`` per sample, respectively; reusing the same seed reproduces the exact record.

| Field | Range |
|:------|:------|
| **Clocks** | 1 to 8 |
| **Samples** | 64 to 10,000,000 |
| **τ₀ (s)** | Sample interval |
| **Seed** | Whole number |

When generating multiple clocks, each successive clock has twice the deviation of the previous one, and all share one ideal reference for testing time scales on the [Ensemble](ensemble.md) page. To build records from custom noise levels, use the [Synthesis](synthesis.md) page.

## The record check

The record check updates automatically whenever a record loads or its preparation settings change, summarizing the prepared data:

| Line | Meaning |
|:-----|:--------|
| **Samples** | Total phase samples, including missing ones. A frequency record of ``N`` readings produces ``N + 1`` phase samples |
| **Span** | Sample count multiplied by the sample interval |
| **Start** | UTC timestamp of the first sample, for files with timestamps |
| **Gaps** | Count of missing samples |
| **Filled** | Count and percentage of samples inserted by **Fill gaps by reflection** (shown only when nonzero) |
| **Points past 5σ** | Outliers detected by [`find_outliers`](@ref) (frequency samples beyond five scaled median absolute deviations from the median), marked on the phase plot |
| **Check the unit** | Warning shown only when the record magnitudes or names suggest a different unit than the selected scaling |
| **Frequency drift** | Slope of a least-squares line through the fractional frequency per day (labeled **Drift left** after quadratic removal) |

Plot time axes automatically scale from seconds (up to 2 minutes) through minutes, hours, days, and years (past two years). The record chip uses the same formatting (`τ₀ 5 d · 28.7 yr`).

## Preparing the record

These three preparation steps run before every analysis, check, and plot; see [Gaps, outliers and drift](../guide/preparing.md) for guidance on when each is needed.

**Drift removal** fits a polynomial to the non-missing phase samples by least squares and subtracts it. **Linear** removes a line (frequency offset), and **Quadratic** removes a parabola (frequency offset and linear frequency drift). The record check displays the removed offset and drift.

**Fill gaps by reflection** fills missing samples as [`fillgaps`](@ref) does by reflecting adjacent valid data into each gap. Missing samples include skipped timestamps, `NaN` entries, and Stable32 zeros treated as gaps. For frequency records with missing samples, gap filling is enabled automatically because frequency data cannot be integrated to phase across missing samples.

Because filled samples were never measured, the record check counts them and the record chip displays their share of the span. Testing up to 30 % missing data keeps ADEV within a few percent of the complete record; above 30 %, the import dialog, record check, and status bar flag the share because the results increasingly reflect the gap filler rather than the clock.

Clicking **remove** beside the outlier count replaces flagged outliers as [`remove_outliers`](@ref) does while leaving missing samples unchanged; click **undo** to restore them.

## Dead time between readings

When a counter measures for part of each interval and pauses before the next, dead time biases the resulting Allan deviation ([Dead time](../explanation/dead_time.md)). For frequency records, the check card includes two fields at the bottom:

| Field | Meaning |
|:------|:--------|
| **Dead time (s)** | Elapsed time from the end of one reading to the start of the next (leave empty when each reading spans the full interval) |
| **Noise type** | White PM through random-walk FM: the assumed noise type for the dead-time bias correction, since noise identification cannot run directly on dead-time data |

The interval between readings remains the record's ``τ_0``, so each reading averages over ``τ_0`` minus the dead time (displayed below the fields). With nonzero dead time, the [Stability](stability.md) page computes ADEV only, dividing by the bias functions ``\sqrt{B_2 B_3}`` for the specified noise type (matching [`adev`](@ref) with `dead_time`) at ``τ = m`` times the reading gate time, as noted in the plot caption. The [Spectrum](spectrum.md) page does not compute spectra for dead-time records. Because the correction requires every sample, it is disabled while **Fill gaps by reflection** is enabled.

!!! note "Records with gaps"
    A phase record with missing samples is analyzed directly by estimators that omit gapped terms ([Estimators and noise types](estimators.md)). Estimators that require a complete record stop the run with an error, and the [Spectrum](spectrum.md#Records-with-gaps) page omits the spectrum. A frequency record with missing samples cannot be read with **Fill gaps by reflection** turned off, so the record check displays only that checkbox until you turn gap filling back on.

## The phase plot and the analysis range

The **Phase** view plots the prepared phase record with detected outliers marked. Drag to zoom, and double-click to restore the full axis range. The plotted line leaves gaps where samples are missing. Records longer than 4000 samples are downsampled into 1332 bins using the minimum and maximum of each bin plus the endpoints, preserving all peak outliers in the display.

Click **Select range** so dragging selects a sub-range of the record for analysis. The selected range (at least 16 samples) is shaded, with its bounds displayed above the plot. Stability, Spectrum, Dynamic, Holdover, Steering, Histogram, and Autocorrelation then analyze only that interval, with drift removal fitted to the selection, while the record check and phase plot retain the full record. Click **whole record** to clear the selection; each clock stores its own range.

## Frequency drift

The **Frequency drift** view plots the prepared fractional frequency and fits one of four models by least squares, matching [`drift_fit`](@ref):

| Model | Frequency |
|:------|:----------|
| **Linear** | ``a + b\,t`` |
| **Quadratic** | ``a + b\,t + c\,t^2`` |
| **Log** | ``a \ln(1 + b\,t) + c`` |
| **Diffusion** | ``a + b\sqrt{t + c}`` |

**Estimator** selects how linear drift is estimated; the nonlinear models always use least squares.

| Estimator | Drift | Least variance on |
|:----------|:------|:------------------|
| **Line through frequency** | Slope of a least-squares line through the frequency | White FM |
| **Parabola through phase** | Twice the curvature of a least-squares parabola through the phase | White PM |
| **Bisection (three-point)** | Difference between second-half and first-half mean frequency divided by half the record length | |
| **Mean second difference** | Mean of the phase second differences | Random-walk FM |
| **Four-point** | Estimator of [Greenhall 1997](@cite greenhall-1997-drift-estimator) from four summed phase segments | |

The bisection estimator stays close to minimum variance across white, flicker, and random-walk FM, while the four-point estimator performs well across all power-law noise types and requires a gap-free record. See [`drift_fit`](@ref) for formulas and references.

The summary line above the plot reports the drift rate at the end of the record (per day), its standard error, and the residual RMS; hover over it to inspect the fit coefficients. Enable **Residuals** to plot the post-fit frequency residuals.

Ordinary least-squares standard errors assume white residuals and therefore underestimate uncertainty when flicker or random-walk FM is present. The mean second difference standard error is the standard deviation of the mean of the differences and assumes random-walk FM. The bisection and four-point estimators do not report a standard error because their uncertainty depends on stability at averaging times longer than the record can measure.

To fit drift on the raw unadjusted signal, set **Drift removal** to **None**, because this view fits the frequency after any selected removal step.

## Histogram and statistics

The **Histogram** view plots the sample distribution and summary statistics matching Stable32 ([`sample_statistics`](@ref), [`sample_histogram`](@ref)). Use **Phase** and **Frequency** above the plot to toggle between the record's native quantity and its converted counterpart. A strongly non-normal distribution (such as a bimodal histogram) often indicates a step or artifact in the data.

| Statistic | Meaning |
|:----------|:--------|
| **Points** | Valid sample count and missing sample count |
| **Min**, **Max**, **Mean**, **Median** | Summary statistics of valid samples |
| **Std dev** | Sample standard deviation with ``n - 1`` in the denominator |
| **Std dev (freq.)** | Fractional frequency standard deviation (for phase records, matching Stable32's Std Dev) |
| **σ<sub>y</sub>(τ<sub>0</sub>)** | Allan deviation at the sample interval |
| **Noise** | Identified noise type at the sample interval |

Because phase standard deviation grows with record length under frequency noise, it characterizes only that specific span. Frequency standard deviation (**Std dev (freq.)**) can be compared directly with **σ<sub>y</sub>(τ<sub>0</sub>)**; for white FM, the two agree up to estimator scatter.

**Bins** sets the histogram bin count (leaving it empty applies Scott's rule up to 1000 bins). **Normal curve** overlays a Gaussian curve with the sample mean and standard deviation scaled to expected bin counts. When samples are far from zero compared to their spread (such as a frequency offset with low noise), the plot subtracts the mean and notes it in the axis title.

## Autocorrelation

The **Autocorrelation** view plots sample autocorrelation versus lag, matching Stable32 ([`acf`](@ref)). Set **m** to the averaging factor (phase decimated every ``m`` samples, frequency averaged over ``m`` samples) and **Lags** to the maximum lag (defaulting to half the series length, capped at 1000). The lag-1 frequency autocorrelation separates the power-law noise types ([SP1065 §5.5.4](@cite riley-2008-sp1065)):

| Noise | Autocorrelation of frequency at lag 1 |
|:------|:--------------------------------------|
| White PM | ``-1/2`` |
| Flicker PM | ``-1/3`` |
| White FM | 0 |
| Flicker FM and more divergent noises | Positive, approaching 1 as record length grows |

Periodic disturbances appear as oscillations at their period. The summary beside the plot shows ``r_1``, the lag-1 estimate of ``α`` that [`identify_noise`](@ref) rounds to a noise type, and that identified type. Mixed noise produces an intermediate ``α``. Autocorrelation requires at least ``30 m`` samples and a complete record, so turn on **Fill gaps by reflection** if the record has missing samples.

## A table of phase noise

A two-column file of offset frequency in hertz and power spectral density (such as an export from a phase-noise analyzer or datasheet) loads as a clock with deviations and a spectrum, without a time-domain record. The import dialog selects this mode automatically when column headers match (`dBc`, ``ℒ(f)``, ``S_φ``, ``S_x``, ``S_y``) or when the first column spans two or more decades in a few rows beside levels between −250 and −20 dBc/Hz; **Phase noise** can also be selected manually at the top of the dialog. Select the column quantity:

| Choice | Quantity | Converted to ``S_x(f)`` by |
|:-------|:---------|:---------------------------|
| **ℒ(f) in dBc/Hz** | Single-sideband phase noise | ``S_φ = 2 × 10^{ℒ/10}``, then as ``S_φ`` |
| **S_φ(f) in rad²/Hz** | Phase in radians | ``S_x = S_φ/(2πν_0)^2`` |
| **S_x(f) in s²/Hz** | Phase as time | Used directly |
| **S_y(f) in 1/Hz** | Fractional frequency | ``S_x = S_y/(2πf)^2`` |

``ℒ(f)`` and ``S_φ(f)`` require the carrier frequency ``ν_0`` in hertz ([IEEE Std 1139-2022, Eqs. (A.13) and (A.15)](@cite ieee1139-2022-definitions)).

The Data page plots the imported table on a log-log scale. The check card displays the point count, offset frequency range, and quantity, along with fields for the carrier and integration band:

| Field | Effect |
|:------|:-------|
| **Carrier (Hz)** | Carrier frequency for ``ℒ`` and ``S_φ``. The [Spectrum](spectrum.md) page adopts this value automatically so the plotted phase noise matches the imported table |
| **Band from**, **to (Hz)** | Lower and upper offset limits used to compute deviations (defaulting to the table bounds). Points outside the band are shown in gray on the plot |

Running the analysis computes ADEV, MDEV, HDEV, MHDEV, and TDEV for any of those estimators in the list using [`spectrum_sigma`](@ref) (the same calculation as `sigmatau phasenoise`) over averaging times from the reciprocal of the upper offset to one tenth of the reciprocal of the lower offset. Because these values come from a spectrum rather than time-domain samples, they carry no confidence intervals. Hovering over a row in the per-τ table on the [Stability](stability.md) page shows how much variance would be added by extending the spectrum below or above the band. For white and flicker PM, the high-frequency integral diverges, so ADEV and HDEV depend on the measurement bandwidth equal to the upper band limit; see [Power-law noise](../explanation/noise.md#A-measured-spectrum) for the conversion formulas.

Loading a phase-noise table alongside a 1 s time-domain record of the same oscillator displays both short-term and long-term stability on one plot. The Dynamic, Holdover, Steering, and Ensemble pages operate only on time-domain records and omit phase-noise tables. Saved sessions preserve the table along with its carrier and band settings.
