# Spectrum

The Spectrum page displays the record in the frequency domain: the fractional frequency power spectral density ``S_y(f)`` in the upper plot, and either the single-sideband phase noise ``ℒ(f)`` at a chosen carrier frequency or the phase spectrum ``S_x(f)`` in the lower plot. Both plots share a frequency axis, so zooming in on one zooms the other.

[![The Spectrum page](../assets/explorer/spectrum.png)](../assets/explorer/spectrum.png)

## What is computed

Each analysis run computes both spectra for every clock from the record prepared on the [Data](data.md) page within its analysis range. The estimator selections in the side panel do not affect the spectra.

Both quantities are one-sided power spectral densities estimated by Welch's method, as [`psd_y`](@ref) and [`psd_x`](@ref) compute them: the record is split into 50 %-overlapping segments, each segment is tapered with a Hann window, and the squared transforms are averaged. The segment length is the largest power of two up to one quarter of the record length, giving Fourier frequencies from the reciprocal of the segment duration up to ``1/(2τ_0)``.

A [table of phase noise](data.md#A-table-of-phase-noise) is plotted directly from its own tabulated points without Welch averaging, converting the table values to ``S_x(f)`` and ``S_y(f) = (2πf)^2 S_x(f)``.

| Plot | Quantity | Unit |
|:-----|:---------|:-----|
| Upper | ``S_y(f)``, fractional frequency | 1/Hz |
| Lower | ``ℒ(f)`` at the carrier | dBc/Hz |
| Lower | ``S_x(f)``, phase as time | s²/Hz |

!!! warning "The low end of the lower plot"
    Because the phase spectrum of FM noise is steep, the Hann taper leaks power from the lowest frequencies into adjacent higher bins. In simulation, ``S_x(f)`` agrees within 2 % from the eighth bin upward for white and flicker FM, whereas on random-walk FM it remains twice too high at the 16th bin ([`psd_x`](@ref)). For records with steep FM noise, read the low-frequency behavior from ``S_y(f)``, which is shallower by ``f^2`` (skipping its first bin as well, see [`psd_y`](@ref)).

## Settings

The display settings sit in a toolbar above the plots and update the view immediately without rerunning the analysis. When one clock is loaded and the results are out of date or an analysis is in progress, a **Run analysis** (or **Cancel**) button also appears in this toolbar to start or stop the analysis directly without opening the side panel.

| Setting | Effect |
|:--------|:-------|
| **Carrier for ℒ(f)** | The carrier frequency ``ν_0`` in hertz (10 MHz by default). Accepts scientific notation such as `10e6` |
| **ℒ(f) dBc/Hz** or **Sx(f)** | Switches the lower plot between phase noise and phase spectrum |
| Averaging | **Log-binned** averages the density into ten bins per frequency decade; **Welch, every bin** plots every raw Welch bin |
| **Slope guides** | Labels stretches of ``S_y(f)`` whose log-log slope matches a power-law noise type |
| **Run analysis** / **Cancel** | Appears with one clock when inputs have changed or a run is active, to start or stop the analysis from the toolbar |

Phase noise is derived from the phase spectrum by ``ℒ(f) = \frac{1}{2}(2πν_0)^2 S_x(f)`` in decibels ([IEEE Std 1139-2022, Eqs. (A.13) and (A.15)](@cite ieee1139-2022-definitions)). The record determines ``S_x(f)``, and the carrier frequency scales ``ℒ(f)``: the same clock record reads 20 dB higher at a 100 MHz carrier than at 10 MHz.

## Slope guides

With one clock, labels such as **f⁰ white FM** mark stretches of ``S_y(f)`` that match a power-law slope. The log-binned spectrum is divided into three stretches with equal numbers of points, a line is fitted to each on logarithmic axes, and a stretch is labeled whenever its slope falls within 0.35 of an integer from −2 to 2.

Because the three stretches have fixed boundaries, a stretch that crosses between two noise types is labeled according to its average slope. For example, the record shown above contains white PM, white FM, and random-walk FM with no flicker noise, so its first and third stretches each span two noise types.

| Slope of ``S_y(f)`` | Noise |
|:--------------------|:------|
| ``f^2`` | White PM |
| ``f^1`` | Flicker PM |
| ``f^0`` | White FM |
| ``f^{-1}`` | Flicker FM |
| ``f^{-2}`` | Random-walk FM |

[Power-law noise](../explanation/noise.md) relates these frequency-domain slopes to the time-domain slopes of the stability deviations.

## Several clocks

With several clocks loaded, the spectra are overlaid in each clock's color, and no slope guides are drawn.

## Records with gaps

Computing a spectrum requires an evenly sampled record without missing samples. When an analysis runs on a record with gaps, the stability curves are still computed, while the Spectrum page displays **No spectrum: the record has gaps** instead of plots (or names the gapped clock in a note above the plots when other clocks have valid spectra). To compute a spectrum, fill the gaps on the [Data](data.md#Preparing-the-record) page or select an analysis range that has no gaps.

A clock loaded with [dead time](data.md#Dead-time-between-readings) has no spectrum either, since the analysis computes its ADEV only.
