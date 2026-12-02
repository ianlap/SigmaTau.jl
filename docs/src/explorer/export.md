# Exports, sessions and reports

The **File** menu saves on-screen plots, result tables for the active page, an HTML analysis report, and complete sessions. In a browser, each export triggers a file download; in the desktop app, a dialog prompts for the save location.

| Entry | File | Holds |
|:------|:-----|:------|
| **Plot as PNG** | `sigmatau-<page>.png` | Visible plots on the active page at twice their on-screen pixel dimensions |
| **Plot as SVG** | `sigmatau-<page>.svg` | Visible plots as vector graphics |
| **… as TSV** / **… as CSV** | `sigmatau-<table>.tsv` / `sigmatau-<table>.csv` | Result table for the active page ([Results](#Results)); the format follows **Table delimiter** in the [side panel options](panel.md#Options) |
| **… as JSON** | `sigmatau-<table>.json` | Complete backend output returned for those results |
| **Stability report (HTML, prints to PDF)** | `sigmatau-report.html` | Self-contained Stability analysis report formatted for printing |
| **Save session…** | `sigmatau-session.json` | Loaded clocks, raw file data, and configuration settings |
| **Open session…** | | Restores a saved session file |

## Plots

Exported images capture the plots exactly as displayed on screen, preserving the current zoom range and any pinned runs. In the light theme, plot margins are transparent; in the dark theme, the export retains the dark card background.

On pages with multiple plots, such as the two spectra on Spectrum or per-clock maps on Dynamic, a single export combines all visible plots in their on-screen layout. In a browser, hovering over an individual plot reveals a camera icon that downloads that plot alone as a PNG.

## Results

The **File** menu's table and JSON export entries are labeled according to the active page. Because Data, Synthesis, Live, and Help do not produce result tables of their own, those entries are grayed out on those pages.

On pages that display result tables on screen (Stability, Holdover, Steering, and Ensemble), each table header also includes a **Copy** button. Clicking **Copy** copies the active page's result table to the clipboard using the delimiter selected by **Table delimiter** (`TSV` or `CSV`) in the [side panel options](panel.md#Options), and reports the copied row count in the status bar.

| Page | Entry | File | One line for each |
|:-----|:------|:-----|:------------------|
| Stability | **Stability results** | `sigmatau-results` | clock, estimator, and averaging time |
| Spectrum | **Spectra** | `sigmatau-spectrum` | clock and Fourier frequency |
| Dynamic | **Dynamic maps** | `sigmatau-dynamic` | clock, window, and averaging time |
| Holdover | **Holdover table** | `sigmatau-holdover` | clock and holdover time |
| Steering | **Steering table** | `sigmatau-steering` | clock and averaging time |
| Ensemble, Time scale | **Time scale table** | `sigmatau-timescale` | averaging time of the scale, then clock and averaging time |
| Ensemble, N-cornered hat | **Hat results** | `sigmatau-hat` | clock, estimator, and averaging time |
| Ensemble, Two channels | **Cross-channel results** | `sigmatau-cross` | averaging time |

The exported text table uses tabs (TSV) or commas (CSV) according to **Table delimiter** in the [side panel options](panel.md#Options), which also switches the **File** menu label between **… as TSV** and **… as CSV**. For Stability, the columns are:

| Column | Holds |
|:-------|:------|
| `clock` | Clock name |
| `estimator` | Estimator identifier, such as `adev` |
| `tau_s` | Averaging time in seconds |
| `sigma` | Computed deviation |
| `ci_lo`, `ci_hi` | Lower and upper confidence bounds (empty when confidence intervals are off) |
| `edf` | Equivalent degrees of freedom |
| `noise` | Noise type label, such as `WFM` |
| `neff` | Number of terms in the estimate |

The Stability JSON file contains the [`sigmatau analyze`](../reference/cli.md#JSON) output for each clock with the clock's name added: record check, run settings, deviations, spectra, fitted noise model, and mask checks (as a JSON array when multiple clocks are loaded). Both the delimited table and the JSON file include all clocks with results, including hidden clocks.

The delimited tables for the other pages include all currently displayed clocks and match the columns of the CLI's CSV output ([Command-line reference](../reference/cli.md)), with units in the column names:

| Table | Columns |
|:------|:--------|
| Spectra | `clock`, `f_hz`, `sy`, `sx`, and `L_dbc_hz` when the lower plot shows ℒ(f) |
| Dynamic maps | `clock`, `deviation`, `t_s` (window center), `tau_s`, `dev` |
| Holdover table | `clock`, `train_s`, `tau_s`, `rms_s`, `quantile_s`, `worst_s`, `mean_s`, `trials`, `limit_s`, `time_to_limit_s`, `claimed_s`, and the `reference_s` and `predicted_s` curves of the plot |
| Steering table | `clock`, `tau_s`, `free`, `steered`, `predicted` |
| Time scale table | `clock`, `against`, `tau_s`, `adev`, `weight`, `weight_mean`, `error_rms_s` (first the scale against the reference, then each clock against the scale or reference as plotted) |
| Hat results | `clock`, `estimator`, `tau_s`, `sigma`, `ci_lo`, `ci_hi`, `edf`, `neff` for each separated clock |
| Cross-channel results | `tau_s`, `cross`, `uncertainty`, `channel_a`, `channel_b` (`cross` is empty where the covariance is not positive) |

For Spectrum, Dynamic, Holdover, Steering, and Ensemble (Time scale, N-cornered hat, and Two channels), the JSON file contains the backend output returned for the active view, using the clock names shown on screen. Tables are not exported if the page has not yet been computed for the current settings; open the page first so it computes.

## The report

The report is a standalone HTML document with embedded figures that prints cleanly to PDF from any browser. It records the inputs, settings, and results of the analysis:

| Section | Holds |
|:--------|:------|
| Analysis | Selected estimators, τ grid and limits, confidence level, bias correction, noise type, and reference clock |
| Records | For each clock: filename, SHA-256 hash, record type, sample count, sample interval, span, gaps, outliers, drift, and preparation settings |
| Stability | Frequency and time stability plots on a white background |
| Results | Per-clock, per-estimator tables listing averaging time, deviation, confidence interval, EDF, noise type, and term count |
| Reproduce | Equivalent `sigmatau analyze` command for each clock |

Because the report records the settings currently on screen, Explorer disables report export while results are out of date; run the analysis first. Hidden clocks are omitted from the report.

The commands under **Reproduce** reference each file by basename without its directory path and print CSV. Running those commands in the directory containing the input files with the same version of `sigmatau` reproduces the deviations in the report. The SHA-256 hash verifies the exact input data analyzed; for gzip-compressed files, the filename and hash correspond to the decompressed content passed to the backend.

## Sessions

**Save session…** writes a single JSON file containing:

- every clock, including its file content, import settings, preparation settings, analysis range, and any hand-built noise model;
- the selected reference clock;
- the estimators and options in the side panel;
- the display settings for Stability, Spectrum, and Dynamic, plus the settings for Holdover and Steering.

Saved sessions do not store computed results. Loading a file with **Open session…** (or dropping it onto the window) replaces the current clocks and settings and triggers a fresh analysis. Pinned runs and the settings for Synthesis, Ensemble, and Live are not included in session files.

Because a session file embeds the clock records themselves, its file size scales with the data. Share a session file to pass a complete dataset and analysis configuration to a colleague.
