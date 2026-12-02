# The side panel

The side panel configures the analysis: the active clocks, estimators, options, and the **Run analysis** button. Its contents depend on the active page and whether multiple clocks are loaded:

| Page | Side panel contents |
|:-----|:--------------------|
| [Stability](stability.md) | Clocks (when more than one is loaded), **Estimators**, **Options**, and **Run analysis** |
| [Spectrum](spectrum.md) | Hidden when one clock is loaded; shows clocks and **Run analysis** when multiple clocks are loaded |
| [Data](data.md), [Dynamic](dynamic.md), [Holdover](holdover.md), [Steering](steering.md) | Hidden when one clock is loaded; shows clocks only when multiple clocks are loaded, because these pages update automatically |
| [Synthesis](synthesis.md), [Ensemble](ensemble.md), [Live](live.md) | Clocks (when more than one is loaded) and that page's dedicated controls |

The display and analysis settings for Spectrum, Dynamic, Holdover, and Steering sit in a toolbar above their plots regardless of clock count. Dynamic, Steering, and the N-cornered hat and Two channels views on Ensemble also expose the **τ grid** in their toolbars; this is the same shared grid configured under **Options**.

When one clock is loaded, the Spectrum page hides the side panel because it has no estimators or options of its own. Instead, when inputs have changed or a run is active, **Run analysis** (or **Cancel**) appears directly in the Spectrum toolbar alongside **Run** on the rail and `F5`.

The side panel starts folded into the left rail so plots can use the full window width. Click **Settings** on the rail to open it. In windows 1280 px wide or wider, **Settings** pins the panel beside the page and remembers this preference; in narrower windows, it overlays the page and closes with `Esc` or an outside click (the **Results** card behaves the same way). While the panel is closed, **Run** on the rail triggers the analysis on Stability and Spectrum.

## Clocks

The **Clocks** list appears whenever more than one clock is loaded. Add clocks in four ways: click **+ Add clock** to open another file, select multiple value columns in the [import dialog](data.md#The-import-dialog), simulate multiple clocks on the [Data](data.md#Simulated-records) or [Synthesis](synthesis.md) page, or load readings from a [live measurement](live.md).

Each row displays the clock's plot color, name, source, and sample count. Eight distinct colors are available and repeat from the ninth clock onward.

| Control | Action |
|:--------|:-------|
| Click row | Opens that clock on the Data page |
| ◉ | Hides the clock from plots, tables, and the report; click ○ to show it again. Hidden clocks are still analyzed and included in table and JSON exports |
| × | Removes the clock. Removing one clock from a jointly simulated group re-simulates the remaining clocks |

### Reference

Clocks imported from the same file were measured against a common reference at identical timestamps. Selecting a clock in **Reference** re-references every other clock in that file by subtracting the chosen clock's phase (``x_i - x_R``) and removes the chosen reference clock from the plots. Use this to compare clock B against clock A when both were measured against a third clock. Select **As measured** to restore the original readings.

Clocks from separate files do not share timestamps or an original reference, so they cannot be selected as the reference and remain as measured when another file's clock is chosen.

## Estimators

The **Estimators** list selects which deviations **Run analysis** computes. With one clock, each estimator gets its own plot color; with multiple clocks, colors identify clocks and line styles identify estimators. Click `×` on a row to remove an estimator.

Click **+ Add estimator** to open the picker for all sixteen estimators, with a search box that filters by name and description:

| Group | Estimators |
|:------|:-----------|
| Allan family | ADEV, MDEV, HDEV, MHDEV, PDEV |
| Total | TOTDEV, MTOTDEV, HTOTDEV, MHTOTDEV |
| Thêo | Thêo1, ThêoH |
| Time | TDEV, HTDEV, TTOTDEV, MTIE, TIE rms |

The first three groups compute fractional frequency deviations ``σ_y(τ)``, and the Time group computes time deviations ``σ_x(τ)`` in seconds. The Stability page plots one quantity at a time. See [Estimators and noise types](estimators.md) for definitions, gap compatibility, and runtime notes on long records.

## Options

Options apply globally to all clocks and estimators. When multiple clocks are loaded, **Options** folds into a collapsible summary showing the current τ grid and confidence level.

| Option | Choices | Effect |
|:-------|:--------|:-------|
| **τ grid** | Octave, Half octave, Quarter octave, Decade, Half decade, All τ | Sets the averaging times: `1, 2, 4, …` sample intervals for Octave, or every integer multiple supported by the record for All τ |
| **Confidence intervals** | On or off, at 68.3 %, 90 %, 95 %, or 99 % | Controls [confidence intervals](../explanation/confidence.md). Turning this off computes deviations only, without intervals, EDF, or noise identification |
| **τ range (s)** | Minimum and maximum averaging time | Excludes averaging times outside these bounds; leave a field empty for no limit |
| **Bias correction** | Exact, Published tables, As Stable32, None | Sets the [bias correction](../explanation/bias.md) applied to TOTDEV, MTOTDEV, HTOTDEV, MHTOTDEV, TTOTDEV, and Thêo1 |
| **Noise type** | Identified at each τ, From the fitted model, or one of the seven noise types | Selects the noise model used for confidence intervals and bias factors |
| **Table delimiter** | TSV (tab), CSV (comma) | Sets the delimiter used when copying result tables or exporting them from the **File** menu. The selected delimiter is saved in `localStorage` |

Explorer defaults to the Octave grid, 68.3 % confidence intervals, Exact bias correction, noise type identified at each τ, and `TSV (tab)` table delimiter.

The four bias correction choices map to the `correct_bias` keyword of the Julia estimators: **Exact** is `true`, **Published tables** is `:published`, **As Stable32** is `:stable32`, and **None** is `false`.

**Identified at each τ** determines the noise type via [noise identification](../explanation/noise_identification.md). **From the fitted model** selects the dominant term at each averaging time from the power-law model fitted to the record (shown by **Fit** on the [Stability](stability.md#The-noise-model) page). Choosing a fixed noise type applies that single type at every averaging time when the clock's noise behavior is already known.

## Running

**Run analysis** computes every selected estimator for every non-reference clock, along with the spectra, noise model, and mask checks (`F5` and `Ctrl+Enter` trigger the same run). The button turns amber when the record, estimators, or options have changed since the last run, and changes to **Cancel** while a run is active. The status line beneath it reports the number of estimators, sample or clock count, and elapsed time of the last run.
