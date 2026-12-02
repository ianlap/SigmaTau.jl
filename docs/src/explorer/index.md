# The Explorer

SigmaTau Explorer is the graphical interface for the package. Load a clock record, inspect it, and view the deviations, spectra, dynamic stability, and holdover time error for one or more clocks with every setting on screen. Explorer can also simulate clocks from a noise model, form a time scale from an ensemble, and follow a live measurement as readings arrive.

Every calculation is performed by the [`sigmatau`](../guide/cli.md) CLI, which runs the same Julia functions as the package. Because the analysis report includes the exact command lines for each clock, any Explorer run can be repeated from a terminal.

Explorer comes both as a standalone desktop app and as web pages served locally to a browser. Both show the same interface; [Install and run](install.md) explains how to launch each one.

## A first analysis

When Explorer starts, it loads a simulated record of 16384 phase samples at 1 s and runs an initial analysis so every page has results to display before a file is opened.

[![The explorer at start, on the Stability page](../assets/explorer/window.png)](../assets/explorer/window.png)

1. **Open the record.** On the [Data](data.md) page, click **Open a file…**, or drop a file anywhere in the window. The import dialog previews the top of the file so each column role, reading type (phase or fractional frequency), and unit can be specified.
2. **Check the data.** The record check displays the sample count, span, gaps, points past 5σ, and frequency drift beside a plot of the phase. Drift removal, gap filling, and outlier removal are configured there.
3. **Choose the estimators.** Click **Settings** on the left rail to open the [side panel](panel.md), then click **+ Add estimator** to select from the list. Under **Options**, set the τ grid, confidence level, bias correction, noise type, and table delimiter.
4. **Run the analysis.** Click **Run** on the rail, click **Run analysis** in the side panel, or press F5.
5. **Read the results.** Inspect the outputs on the [Stability](stability.md), [Spectrum](spectrum.md), [Dynamic](dynamic.md), [Holdover](holdover.md), and [Steering](steering.md) pages.
6. **Save the results.** Use the **File** menu to save plots, result tables, an HTML report, or the full [session](export.md).

## The window

| Part | Holds |
|:-----|:------|
| Tabs | The nine pages in four groups: data sources ([Data](data.md), [Synthesis](synthesis.md), [Live](live.md)), single-clock analysis ([Stability](stability.md), [Spectrum](spectrum.md), [Dynamic](dynamic.md)), clock modeling ([Holdover](holdover.md), [Steering](steering.md)), and multi-clock analysis ([Ensemble](ensemble.md)) |
| Record chip | Displays the active record: its name, sample count, percentage of samples filled across gaps (if any), sample interval, span, and any removed offset or drift. When multiple clocks are loaded, it shows the clock count and total samples. Clicking the chip opens the Data page; the chip is hidden in windows 1140 px wide or narrower |
| **File** menu | Provides [exports](export.md) for plots, result tables, and reports, as well as saving and opening sessions |
| Theme button | Switches between system, light, and dark themes; the selected theme is saved across sessions |
| **?** | Opens the [help menu](#The-help) to search this manual or view sections for the active page |
| Rail | Along the left edge: **Settings** opens the side panel, **Results** opens the result card beside the plot in windows narrower than 1280 px, and **Run** runs the analysis on the Stability and Spectrum pages while the side panel is closed |
| [Side panel](panel.md) | Holds the clocks, estimators, options, and **Run analysis** button, or the dedicated settings on the Synthesis, Ensemble, and Live pages. It starts folded into the rail so plots can use the full window width |
| Status bar | Indicates whether the displayed results match the current inputs and warns when gap filling exceeds the 30 % tested range |

## When results are computed

Changing the record, estimators, or options, or opening a new file, does not start an analysis automatically. Instead, the **Run** button and status bar turn amber, and the Stability and Spectrum pages retain the previous results until **Run analysis** is clicked again. Canceling an active run leaves the previous results on screen.

Explorer runs an analysis automatically in five situations: at startup on the default simulated record, when changing the reference clock while results are present, when opening a saved session, when loading readings from a live measurement, and when editing a hand-built noise model.

| Output | When computed |
|:-------|:--------------|
| Stability, Spectrum | When **Run analysis** is triggered |
| Data record check and phase plot | Whenever the record or its preparation changes |
| Data frequency drift fit | Whenever the drift model or estimator changes |
| Dynamic, Holdover, Steering | When opening the page after the record or page settings change |
| Synthesis predicted stability | Immediately as each parameter value is entered |
| Ensemble | When opening the page after the clocks or page settings change |
| Live | Continuously with each incoming batch of readings |

## Keyboard and mouse

| Key | Action |
|:----|:-------|
| F5, or Ctrl+Enter (Cmd+Enter on macOS) | Run the analysis. During a run: cancel it, or restart it if the inputs have changed since it started |
| 1 to 9 | Switch to Data, Synthesis, Live, Stability, Spectrum, Dynamic, Holdover, Steering, or Ensemble |
| ? | Open the help menu |
| F1 | Open the help topic for the page in view |
| Esc | Cancel a run, close a dialog, or close the help menu |

On any plot, hover to read values, drag to zoom, and double-click to restore the full axis range.

## The help

Explorer embeds this manual (without its screenshots) as built-in help. Click **?** in the top bar or press `?` to open the help menu:

| Entry | Opens |
|:------|:------|
| **Search the help** | Finds sections where every typed word matches the start of a word, prioritizing title matches. Typing `tau`, `sigma`, or the name of another Greek symbol in the manual also matches that symbol. Press Enter to open the first result |
| **On this page** | Lists the sections of the manual for the active page |
| **Contents of the help** | Opens the manual from the first page with a table of contents beside the text |
| **Keyboard and mouse**, **Estimators and noise types** | Jumps directly to those two reference pages |
| **Documentation on the web** | Opens the full package documentation in a web browser, including the Julia API and CLI reference |

Press F1 to open the help section for the active page. Links that point outside the Explorer manual open in a web browser.
