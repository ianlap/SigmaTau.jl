# Live

The Live page tracks a measurement as it runs, reading one sample at a time from an instrument or simulator and updating the stability curves with each new point so that long-τ estimates fill in as the record grows.

[![The Live page during a measurement](../assets/explorer/live.png)](../assets/explorer/live.png)

## The source

| Source | Reads from | Fields |
|:-------|:-----------|:-------|
| **Simulator** | A simulated clock with white PM, white FM, and random-walk FM, emitting one reading per sample interval | None |
| **Network** | The SCPI TCP socket of a networked instrument (such as an LXI counter, typically on port 5025) | **Address** (`host:port`) and **Query** |
| **Serial / file** | A serial device or a file of readings (read immediately to end-of-file) | **Path** and **Query** |

Explorer sends the **Query** string before each reading (defaulting to `READ?` for network instruments). Leave **Query** empty if an instrument streams readings continuously without polling.

Because Explorer opens a serial port as a file, configure the port line settings before starting the measurement. On Linux, use `stty -F /dev/ttyUSB0 9600 raw`; on macOS, use `stty -f`.

When running Explorer in a browser, serial ports and files are opened on the machine running [`serve.py`](install.md#In-a-browser,-from-the-repository), which allows local serial and file access only when bound to its default loopback address.

## The readings

Explorer parses the first numeric token on each incoming line and ignores trailing fields separated by commas, semicolons, or whitespace.

| Setting | Meaning |
|:--------|:--------|
| **Readings** | **Counter frequency (Hz)**, **Fractional frequency**, or **Phase (s)** (the simulator outputs phase) |
| **Nominal (Hz)** | Reference frequency used to normalize counter readings; if left empty, Explorer uses the first reading rounded to four significant digits |
| **τ₀ (s)** | Interval between consecutive readings (such as the counter gate time) |
| **Estimators** | Any combination of ADEV, MDEV, HDEV, and MHDEV |

Each counter frequency reading ``ν`` is converted to fractional frequency ``y = ν/ν_0 - 1`` relative to the nominal frequency ``ν_0``. A small error in ``ν_0`` introduces only a constant frequency offset, to which ADEV, MDEV, HDEV, and MHDEV are insensitive.

Explorer does not measure sample timestamps itself, so set **τ₀ (s)** to the interval between consecutive readings. Frequency readings are treated as contiguous averages over the full interval, without dead-time correction ([Counter readings](../guide/choosing.md#Counter-readings)).

Live measurements cannot skip samples. If an instrument returns the SCPI no-measurement sentinel (`9.91E+37`) or a line that does not begin with a number, the live run stops and displays that response as an error.

## While it runs

Click **Start** to begin collecting readings and **Stop** to halt. The status bar at the top shows the run state, sample count, elapsed span, and latest reading. Both plots refresh roughly four times per second:

| Plot | Shows |
|:-----|:------|
| **σ(τ) so far** | Selected deviations computed across all collected readings on the octave grid |
| **Fractional frequency** | Fractional frequency for the most recent 5000 readings |

Deviations match [`adev`](@ref), [`mdev`](@ref), [`hdev`](@ref), and [`mhdev`](@ref), updated incrementally via running sums with [`StreamingStability`](@ref) ([Dobrogowski and Kasznia (2007)](@cite dobrogowski-2007-realtime-adev)). Streaming curves carry no confidence intervals or noise identification. Hover over a point to see its term count; points at the longest averaging times rely on very few terms and therefore fluctuate the most as new readings arrive.

## Afterwards

| Button | Action |
|:-------|:-------|
| **Save readings** | Saves the collected readings to a text file (one per line) with a header specifying the record type, sample interval, and source. Counter frequencies are saved as fractional frequency |
| **Analyze readings** | Loads the readings as a new clock, switches to the [Stability](stability.md) page, and runs a full analysis with confidence intervals, noise identification, and all selected estimators (requires a stopped measurement with at least 16 readings) |
