# Dynamic

The Dynamic page shows whether the stability of a clock signal changes over the duration of the record. It computes the Allan or Hadamard deviation inside a sliding window that steps along the record and plots the result as a map of time against averaging time ([Galleani and Tavella (2009)](@cite galleani-2009-davar)). Whereas a single curve of ``σ_y(τ)`` averages across the entire record, the dynamic map reveals steps in noise level, bursts, or disturbed intervals at the times when they occur.

[![The Dynamic page](../assets/explorer/dynamic.png)](../assets/explorer/dynamic.png)

## Settings

The controls sit in a toolbar above the map.

| Setting | Effect |
|:--------|:-------|
| **Estimator** | **DADEV** computes the dynamic Allan deviation ([`dadev`](@ref)); **DHDEV** computes the dynamic Hadamard deviation ([`dhdev`](@ref)), which is insensitive to linear frequency drift within each window |
| **Window** | Sets the window length to 1/4, 1/8, 1/16, or 1/32 of the record (minimum 16 samples). With one clock, the toolbar displays the samples per window and total window count |
| **View** | Switches between **Map** (2D heatmap) and **3D waterfall** (an interactive surface that rotates when dragged) |
| **τ grid** | Selects the averaging time grid, shared with the [Stability](panel.md#Options) page |

Each window advances by half its length, so a 1/8-record window produces 15 overlapping windows. The map evaluates all τ values from the active grid that fit within a single window. Shorter windows track faster changes in stability, but they reach shorter maximum averaging times and show higher statistical scatter because each cell uses fewer samples.

The Dynamic page computes its maps automatically whenever the page opens or when the record, Data page preparation, analysis range, or dynamic settings change. No **Run** is needed, and the estimator list on the Stability page has no effect here. The record must have no gaps or missing samples.

## The map

Each row represents one window positioned at its center time, and each column represents one averaging time. Color encodes the deviation on a logarithmic scale, progressing from the card background color at the lowest deviation to the strongest accent color at the highest.

When a clock's noise is stationary, each column stays uniform in color from top to bottom within normal estimation scatter. Changes in stability during the record appear as color shifts down the columns.

Hovering over a cell displays its exact values, and clicking pins that cell. The **Selected cell** card then reports the window center time, the averaging time, the deviation in that window, and under **Whole record** the corresponding ADEV or HDEV over the full record from the latest Stability run (this field stays blank if that estimator was not run or that τ was not on its grid).

The map does not display confidence intervals. Because each row is the deviation of a single window, its statistical uncertainty matches that of [`adev`](@ref) or [`hdev`](@ref) on a record of the window's length.

## Several clocks

With several clocks loaded, each clock gets its own map or **3D waterfall** surface, all plotted on a single shared color scale. Up to 3 clocks sit side by side in one row, 4 clocks wrap into a 2-column grid, and 5 or more clocks wrap into a 3-column grid that scrolls vertically. In multi-clock mode, cell pinning is disabled, and dragging rotates one waterfall surface at a time.

Below the maps, **Compare at τ** plots every clock's windowed deviation against window center time at one chosen averaging time, with a dotted horizontal line showing each clock's whole-record deviation from the last run. Switch the compared τ using the card's menu or, in **Map** view, by clicking any column in a map. If a clock has a different sample interval, it is plotted at its nearest available averaging time within half an octave, which the legend notes.
