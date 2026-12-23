# Data and files

The readers construct a record from a text file, and [`save`](@ref) and
[`load`](@ref) store records, results, and suites.
[Reading and saving data](../tutorials/02_reading_your_data.md)
demonstrates these functions on an example file.

| File | Read with |
|:-----|:----------|
| Columns of numbers, with or without a time column | [`read_phase`](@ref), [`read_frequency`](@ref) |
| Stable32 and TimeLab files, counter readings, tables with named columns, BIPM files of UTC − UTC(k) and UTCr − UTC(k), RINEX clock files | [`read_data`](@ref), which detects the format automatically |
| A file that [`save`](@ref) wrote | [`load`](@ref) |

The CLI and Explorer read the same file formats
([The record](cli.md#The-record);
[Opening a file](../explorer/data.md#Opening-a-file)).

## Columns of numbers

### Plain-file header

Leading comment lines beginning with `#` are skipped, except for three
recognized header keys:

- `# tau0: 10.0` gives the sample interval in seconds;
- `# start: 2026-11-08T21:41:03Z` gives the UTC time of the first sample
  ([`start_time`](@ref));
- `# data interval 1.0 s`, or `# sample interval: 1.0 s`, gives the sample
  interval when no `# tau0:` line is present.

[`save`](@ref) writes the first two keys, so a saved record is read back
without keywords. A Stable32 export begins with header lines terminated by
`# Header End`; those lines are skipped after reading the `Tau:` sample
interval. Blank lines and `#` comments are skipped throughout the file.

### Plain-file time column

The sample interval is taken from the `tau0` keyword, or from the file
header if omitted, or from the time column step. An error is thrown if
none of these provides a sample interval.

The time column also determines sample placement. Timestamps are mapped
onto an even grid, and any missing reading inserts a `NaN` sample at the
corresponding grid position (see [Timestamps and gaps](@ref)). If no
readings are missing, the file is read as written.

The initial grid step is the mean of all steps shorter than 1.5 times the
shortest step. It is rounded to the fewest significant figures (at most
six) such that the rounded step stays within both 1 % and one standard
error of the least-squares timestamp slope, and every timestamp falls
within a quarter step of its grid index.

If no rounded candidate meets both conditions, the step defaults to the
total timestamp span divided by the number of steps. Because of this
rounding criterion, jittered or coarsely rounded timestamps yield a clean
``τ_0``, whereas exact timestamps retain their exact step regardless of
record length.

A column that is not monotonic, or whose steps are not integer multiples
of a common step within a quarter step, is not treated as a time axis and
leaves samples in file order. In that case, ``τ_0`` is the median step
(which must be positive) unless given by `tau0` or the header.

When the last skipped header line contains one column name per column, the
time column unit is parsed from its name as in [`read_data`](@ref). A name
containing `mjd` selects MJD regardless of step size, and an explicit time
unit such as `time (ms)` sets that unit. Otherwise, the column is
interpreted as MJD when values lie between 30000 and 90000, the median
step is under 0.05 d, values have more than four decimal places, and the
column name (if present) contains neither a time unit, `sec`, nor
`elapsed`. An MJD column is converted to seconds and populates
[`start_time`](@ref).

Unnamed MJD values with longer steps are interpreted as seconds, so daily
MJD data require a header line of column names or `tau0=86400`.
Conversely, unnamed timestamps in seconds that satisfy all three MJD
conditions are misinterpreted as MJD; pass `tau0` explicitly for such
files and disregard the inferred start time.

```@docs
read_phase
read_frequency
```

## Timestamps and gaps

A time column places the samples. The readers fit its steps to an even
grid of step ``τ_0``, and a reading that is missing from the file leaves a
missing sample, `NaN`, in its place, so the samples on either side of it
keep their distance in time. A file without a time column is taken as
evenly sampled in file order. See [Plain-file time column](@ref) for the
grid rules.

ISO 8601 timestamps and MJD values also give the record the UTC time of
its first sample, which [`save`](@ref) writes and the readers read back:

```@docs
start_time
```

What a function does with missing samples depends on what it computes:

| Functions | With missing samples |
|:----------|:---------------------|
| [`adev`](@ref), [`mdev`](@ref), [`tdev`](@ref), [`hdev`](@ref), [`mhdev`](@ref), [`htdev`](@ref), [`tierms`](@ref) | Leave out every term that reads a missing sample |
| [`mtie`](@ref) | Uses the peak-to-peak range of valid samples in each window |
| [`totdev`](@ref), [`mtotdev`](@ref), [`ttotdev`](@ref), [`htotdev`](@ref), [`mhtotdev`](@ref), [`pdev`](@ref), [`theo1`](@ref), [`theoh`](@ref), [`dadev`](@ref), [`dhdev`](@ref), [`acf`](@ref), [`cross_adev`](@ref), [`cross_psd_y`](@ref), [`cross_psd_x`](@ref), and `adev` and `hdev` with `overlapping=false` | Throw an error |
| [`StreamingStability`](@ref), [`LiveStability`](@ref) | Throw an error on `NaN` and leave the accumulator state unchanged |
| [`psd_y`](@ref), [`psd_x`](@ref), [`ssb_phase_noise`](@ref) | Return `NaN` at every frequency |
| [`detrend`](@ref), [`drift_fit`](@ref), [`find_outliers`](@ref), [`summarize`](@ref), [`sample_statistics`](@ref), [`sample_histogram`](@ref) | Operate on the non-`NaN` samples |
| [`groslambert`](@ref) | Skips terms with missing phase samples for `interval=:chi2`; other inputs with gaps throw an error |
| [`fillgaps`](@ref) | Returns a record without missing samples |
| [`remove_outliers`](@ref) | Replaces the outliers and leaves the missing samples missing |

The estimators of the first row follow
[SP1065 §10.4](@cite riley-2008-sp1065): a term is included only when every
phase sample in its difference is valid (three samples for ADEV, four for
HDEV, and every sample inside the averaged blocks for MDEV and MHDEV). For
noise identification, each gap is bridged by linear interpolation. `neff`
records the number of valid terms summed, and the EDF is evaluated for a
gap-free record yielding that same `neff`.

In a frequency record a missing sample loses the phase change across it,
so a term counts only when no missing sample lies within its span, and one
gap in the middle of the record removes most of the terms at long
averaging times. Converting such a record with `PhaseData` throws an
error.

[Gaps](../guide/preparing.md#Gaps) compares the three ways to handle a
record with gaps: skip gapped terms, extract a complete segment, or fill
the gaps.

## Instrument files

[`read_data`](@ref) reads the files that instruments and their programs
write and returns phase or frequency as stored in the file.
[`detect_format`](@ref) returns the detected format symbol.

### Instrument file formats

- `:columns`: numeric columns, read as [`read_phase`](@ref) reads them by
  default. The record is phase, or frequency when the median magnitude of
  the samples is under ``10^{-11}``. Phase residuals from a low-noise
  comparison can fall below this threshold; pass `kind=:phase` for such
  files.
- `:stable32`: a Stable32 `.phd` (phase) or `.frd` (frequency) file. A
  `Type:` line in its header overrides the extension. ``τ_0`` is that of
  the `Tau:` header line, else the step of the time tags. With two columns
  or more, the first holds the time tags and the last the samples. Time
  tags above 30000 at steps under one day are read as MJD.
- `:timelab`: a TimeLab `.tim` file. Its `TIC` block holds the phase
  samples in seconds, which are multiplied by the `Scale Factor` of the
  header, and `Sample Interval` is ``τ_0``. A file with another kind of
  block throws an error.
- `:counter`: readings of a counter in the format `+1.00000000012345E+07`,
  one on each line, alone or after a timestamp in seconds or ISO 8601.
  Readings of median size under 1 are taken as time intervals in seconds
  and make a phase record. Larger ones are taken as frequencies in hertz
  and make the frequency record ``(f - f_0)/f_0`` about `nominal`. A
  reading of `9.91E+37`, the SCPI value for not a number, becomes `NaN`.
  Without timestamps `tau0` must be given: it is the gate time.
- `:table`: columns under a line of names, as in a CSV export, described
  below.
- `:bipm_utc`: a `UTC - UTC(k)` file of the BIPM, with one row every five
  days that holds the MJD and the difference in nanoseconds, or a rapid UTC
  file `UTCr - UTC(k)` with one row a day. The record is phase in seconds.
- `:rinex_clk`: a RINEX clock file. The record is the clock bias, in
  seconds, of one satellite (`AS` records) or station (`AR` records),
  chosen by `column`. Exponents written with `D` are read. A compressed
  file must be unpacked first.

!!! note "Gaps in Stable32 files"
    Stable32 marks a missing sample with a value of zero
    ([Stable32 manual, "Gaps & Outliers"](@cite hamilton-2008-stable32-manual)).
    This reader does the same: a zero in a `:stable32` file becomes `NaN`,
    except the first and the last sample of phase data. `keep_zeros=true`
    keeps every zero as a sample, as a record of quantized readings needs.

### Named columns

In a `:table` file the time column is the first whose name is `t`, `time`,
`timestamp`, `date`, `datetime`, `utc`, `epoch`, `elapsed`, `sec`,
`seconds`, or `mjd`, with or without a unit in brackets after it, else the
first column that holds ISO 8601 timestamps. Numbers in it are read as
seconds, or in the unit that its name gives when that is one of the units
of time listed below, as in `time (ms)`: minutes and hours are not among
them. They are read as days when the name contains `mjd`, or when they meet
the MJD conditions of [`read_phase`](@ref) and the name has neither `sec`,
`elapsed`, nor one of those units.

The clock column is `column`. By default it is the other column of a file
with a time column and one more, else the only column whose name holds
`phase`, `time err`, `tie`, `pps`, `time offset`, `time diff`, or `x`, else
the only one whose name holds `freq`, `ffe`, `osc`, `fractional`, `ratio`,
or `y`. If no column matches unambiguously, an error lists the available
column names.

A unit in the name of the clock column sets the type of the record and
converts the samples. The units of time `ps`, `ns`, `us`, `µs`, `ms`, and
`s` make it phase, in seconds. The units `ppt`, `ppb`, and `ppm` and the
ratios of times from `ps/s` to `s/s` make it fractional frequency, and so
does `Hz`, about `nominal`. Without a unit, the words in the name
determine the record type: the record is frequency when the name holds one
of the frequency words and none of the phase words, and phase otherwise.

A row without a number in the clock column is a missing reading. With a
time column such rows are left out before the grid is fitted, so a column
logged at a longer interval than the table keeps its own interval.

### Timestamps

Where a file has timestamps, they place the samples as in
[`read_phase`](@ref): they give ``τ_0`` when the keyword and the header do
not, and a reading missing from the file leaves a `NaN` sample. ISO 8601
timestamps and MJD values give the record its [`start_time`](@ref).

```@docs
read_data
detect_format
INPUT_FORMATS
```

## A first look

[`summarize`](@ref) checks a record before analysis. The other three
functions produce the equivalents of Stable32's Statistics, Histogram, and
Autocorrelation functions: sample statistics, a histogram, and
autocorrelation at an averaging factor.

### Histogram binning

[`sample_histogram`](@ref) computes the sample histogram and overlaid
normal curve, matching Stable32's Histogram function
([Stable32 User Manual](@cite hamilton-2008-stable32-manual)). A
distribution far from normal (such as bimodal data) indicates a problem
with the record ([SP1065 §5.17](@cite riley-2008-sp1065)).

The bins have equal widths and span the samples measured. By default their
width follows Scott's rule,

```math
h = 3.49\, s\, n^{-1/3},
```

which minimizes the integrated mean squared error of the histogram of a
normal sample of ``n`` values with standard deviation ``s``
([Scott (1979)](@cite scott-1979-histograms)), with at most 1000 bins.

The normal curve with the mean and standard deviation of the samples gives
the expected count in a bin of width ``h`` centered on ``v``:

```math
c(v) = \frac{n h}{s \sqrt{2π}} \exp\left(-\frac{(v - \bar{v})^2}{2 s^2}\right).
```

### Interpreting autocorrelation

[`acf`](@ref) computes the sample autocorrelation at averaging factor
``m``, matching Stable32's Autocorrelation function
([Stable32 User Manual](@cite hamilton-2008-stable32-manual)):

```math
r_k = \frac{\sum_{t=1}^{N-k} (z_t - \bar{z})(z_{t+k} - \bar{z})}
           {\sum_{t=1}^{N} (z_t - \bar{z})^2}, \qquad k = 0, 1, …, K
```

([SP1065 §5.5.3, Eq. (47)](@cite riley-2008-sp1065)). The series ``z_t``
is the phase taken every ``m`` samples, or the frequency averaged over
``m`` samples without overlap: the same series used by lag-1 noise
identification ([SP1065 §5.5.5](@cite riley-2008-sp1065)). White
frequency noise has ``r_k ≈ 0`` beyond lag 0, white phase noise read as
frequency has ``r_1 ≈ -1/2``, and the divergent noises stay near 1 over
many lags; a periodic component shows as an oscillation.

The returned `alpha` estimates the power-law exponent from lag 1 after
removing quadratic drift from phase and differencing until stationary.
It can fall between two noise types for a mixture
([Riley and Greenhall (2004)](@cite riley-2004-lag1-acf)). The `noise`
field is the discrete label from [`identify_noise`](@ref).

```@docs
summarize
sample_statistics
sample_histogram
acf
```

## Saving and loading

### Saved Records

A `PhaseData` or `FrequencyData` record is written as two columns, the
sample time ``(i-1)τ_0`` in seconds and the sample, after a comment header:

```
# SigmaTau phase data
# source: user
# tau0: 1.0
0.0     -1.7881e-10
1.0     2.1406e-10
…
```

The columns are separated by a comma when `path` ends in `.csv`, and by a
tab otherwise. `source` is `"user"` for a record made from a vector, and
the path of the file for a record that was read. If the record has a
`start_time`, [`save`](@ref) also writes `# start: 2026-11-08T21:41:03Z`.

[`read_phase`](@ref) and [`read_frequency`](@ref) skip the header, take
``τ_0`` and the start time from it, and return the record as it was saved.
Any other program can read the file as a two-column table.

### Saved Results

A `StabilityResult` is written as a tab-separated table with one row for
each ``τ`` and the columns `tau`, `dev`, `noise_type`, `ci_lower`,
`ci_upper`, `edf`, and `neff`. Comment lines before it give the format
version, the estimator, ``τ_0``, the number of samples, the confidence
level, and whether the result has intervals. Without intervals, the
interval and EDF columns hold `NaN`.

A `StabilitySuite` is written as one such table for each result, after a
header with the package version, the time of writing, `source_file`, the
kind of data, ``τ_0``, the number of samples, the confidence level, the
``τ`` grid, and the estimators.

!!! note "FileIO.jl"
    FileIO.jl exports `save` and `load` as well. With both packages loaded,
    write `SigmaTau.save(path, data)` and `SigmaTau.load(path)`.

```@docs
save
load
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> s = sample_statistics(FrequencyData([1.0, 3.0, 2.0, NaN, 6.0], 1.0));

julia> (s.n, s.gaps, s.min, s.max, s.mean, s.median)
(4, 1, 1.0, 6.0, 3.0, 2.5)

julia> s.adev ≈ sqrt(((3 - 1)^2 + (2 - 3)^2) / 4)
true

julia> h = sample_histogram(FrequencyData([0.0, 1.0, 1.5, 2.0, 4.0], 1.0); bins = 2);

julia> (h.edges, h.counts)
([0.0, 2.0, 4.0], [3, 2])

julia> a = acf(FrequencyData([1.0, -1.0, 1.0, -1.0, 1.0, -1.0], 1.0); lags = 2);

julia> a.r ≈ [1.0, -5 / 6, 4 / 6]
true
```
