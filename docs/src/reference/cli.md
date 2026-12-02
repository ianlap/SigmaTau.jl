# Command-line reference

```text
sigmatau COMMAND [FILE] [options]
```

Each invocation runs one command on one file. An option that takes a value can
be written `--tau0 1` or `--tau0=1`. Running `sigmatau help COMMAND`, or
`--help` after a command, prints the options for that command; see
[Command line](../guide/cli.md) for common tasks.

The sample outputs on this page are generated when the documentation builds.
They display numbers to four significant digits, whereas the program writes
full precision.

```@setup cliref
using SigmaTau
include(joinpath(pkgdir(SigmaTau), "docs", "transcripts.jl"))
```

## Commands

| Command | Result |
|:---|:---|
| `analyze FILE` | deviations against averaging time, each with its confidence interval, EDF, and noise type |
| `check FILE` | summary of the record (samples, span, gaps, outliers, drift, and sample statistics), with histogram and autocorrelation on request |
| `spectrum FILE` | the Welch spectra ``S_y(f)`` and ``S_x(f)`` |
| `dynamic FILE` | the Allan or Hadamard deviation in a window that slides along the record |
| `drift FILE` | the fit of a frequency drift model |
| `holdover FILE` | the time error of the clock left to run on a frequency learned from the record, against holdover time |
| `steer FILE` | the Allan deviation of the record steered to its reference in replay, beside that of the record and of the steady state that the clock model predicts |
| `cross FILE --with FILE2` | the cross Allan deviation and cross-spectrum of two channels, also as `--column A,B` of one file |
| `timescale FILE --column LIST` | a time scale from several clocks read against one reference |
| `hat FILE --column LIST` | the deviation of each of three or more clocks that are measured against one another |
| `model --synth N --clock-model R:Q1:Q2:Q3` | the deviations that a clock model predicts |
| `phasenoise TABLE --carrier HZ` | the deviations that a table of the phase noise ``ℒ(f)``, or of another spectrum, gives over its band |
| `report FILE` | the analysis of `analyze` as one HTML file |
| `live SOURCE` | deviations kept up to date while readings arrive |
| `completion SHELL` | a completion script for `bash`, `zsh`, `fish`, or `powershell` |
| `version` | the version of the package |
| `help [COMMAND]` | the commands, or the options of one |

## The record

Every command except `live`, `model`, and `phasenoise` reads a record and
accepts the options in this section.

### Reading

| Option | Meaning |
|:---|:---|
| `--input-format FMT` | layout of the file: `columns`, `stable32`, `timelab`, `counter`, `table`, `bipm_utc`, or `rinex_clk`. By default `auto`, which detects it as [`read_data`](@ref) does |
| `--phase`, `--freq` | samples are phase in seconds, or fractional frequency. A file of columns is treated as phase unless `--freq` is given. Other layouts specify their quantity, and either flag overrides them |
| `--tau0 SECONDS` | sample interval. Defaults to the interval in the file header, or the step of the time column otherwise |
| `--column COL` | column of the clock: its 1-based number, or its name in a table whose first line names the columns. Defaults to 2, or the column picked by [`read_data`](@ref) in a table. In a RINEX clock file, the clock's name (case-insensitive), defaulting to the first clock. Passing a name for a file without column names is rejected. `timescale` and `hat` take a list of two or more, `2,3,4`, and `cross` takes a list of two; in a RINEX clock file, pass clock names (`G08,E12,PIE1`) or their 1-based numbers in order of first appearance |
| `--time-column COL` | column of the time, by number or name. Defaults to 1. `--time-column 0` reads a file that has no time column |
| `--reference-column COL` | column to subtract from the clock's, by number or name, for clocks measured against one reference in one file |
| `--header N` | number of lines to skip after the leading `#` lines, such as a line of column names |
| `--delim CHAR` | character between fields, `'\t'` for a tab. Defaults to a comma when the first data line has one, a tab when a table or `.tsv` file has one, and whitespace otherwise |
| `--scaling X` | scale factor applied to the samples, such as `1e-9` for nanoseconds |
| `--nominal HZ` | nominal frequency, for readings in hertz. Defaults to their mean, rounded to four significant figures |
| `--keep-zeros` | read zeros in a Stable32 `.phd` or `.frd` file as valid samples. By default, zeros mark missing samples as in Stable32, except for the first and last samples of a phase file |

Column files are read as [`read_phase`](@ref) or [`read_frequency`](@ref)
reads them: leading `#` lines are skipped, and a `# tau0:` line among them
sets the sample interval. Other layouts are read by [`read_data`](@ref).

A table whose first line names its columns is parsed by its dedicated reader
regardless of whether `--column` gives a name or a number, and any unit in
the column name is applied automatically (so `phase_ns` needs no `--scaling`).
When `--header` is given, that table is read positionally as plain columns
instead: the first `--header` lines are skipped, column-name units are
ignored, and `--scaling` sets the unit. Because `--time-column` and
`--reference-column` belong to plain columns, they require `--header` on a
table and are rejected without it, though a column named `MJD` is still
scaled from days in either mode.

A file compressed with gzip (`.gz`) must be unpacked before reading.

Internally, the program converts every record to phase: a frequency file of
``N`` samples integrates to ``N + 1`` phase samples, and the reported count
reflects that conversion. A frequency file with missing samples must be
filled with `--fill-gaps` for any analysis; when the filler inserts more
than 30 % of the record (beyond its tested range), a warning is printed to
standard error.

### Preparing

| Option | Meaning |
|:---|:---|
| `--fill-gaps` | fill missing samples as [`fillgaps`](@ref) does: both readings shown as absent by the time column and explicit `NaN` entries |
| `--range A:B` | keep seconds `A` to `B`, counted from the first sample. Either end can be left open: `3600:` or `:86400` |
| `--remove-outliers` | replace outliers and fill their places as [`remove_outliers`](@ref) does |
| `--remove-drift MODE` | fit a line (`linear`) or a parabola (`quadratic`) to the phase by least squares and remove it. Defaults to `none` |

The steps apply in the order listed in the table. `--remove-drift` always
operates on phase regardless of what the file holds: `linear` removes a
frequency offset, and `quadratic` removes both an offset and a linear
frequency drift. Its fit excludes missing samples and samples inserted by
`--fill-gaps`, and the JSON output reports the removed coefficients.

### Simulated records

| Option | Meaning |
|:---|:---|
| `--synth N` | in place of `FILE`, simulate a record of `N` phase samples: white FM of ``10^{-12}`` at one sample interval, and a random walk of the frequency in steps of ``10^{-14}`` |
| `--seed S` | seed of the simulation. Defaults to 42 |
| `--clock-model R:Q1:Q2:Q3` | simulate a clock from this [`ClockModel`](@ref) instead: white PM variance `R` in s², and diffusion coefficients of white FM, random-walk FM, and random-run FM. Repeat to simulate multiple clocks |
| `--clocks K` | simulate `K` clocks (from 2 to 64) with white FM and random-walk FM, each a factor of 2 above the previous clock in deviation |
| `--column I` | which simulated clock the command reads. Defaults to 1 |

The sample interval of a simulated record is `--tau0`, or 1 s by default.

## Output

| Option | Meaning |
|:---|:---|
| `--format FMT` | `table` (the default at a terminal: aligned CSV with numbers to four significant digits and constant columns hoisted above the table), `csv` (the default in a pipe or with `--out`), or `json` |
| `--out PATH`, `-o PATH` | write output to a file instead of standard output |
| `--series N` | include roughly `N` samples of the record in the JSON output for plotting |
| `--quiet`, `-q` | suppress the standard-error notice when writing a file and the `--mask` verdict beside CSV output |

Missing or undefined values appear as empty fields in CSV and `null` in JSON,
never as `NaN`. `model` and `live` write JSON only, and `report` writes
HTML: `live` and `report` reject `--format`, while `model` accepts only
`--format json`.

### JSON

Each response is a single JSON object on one line with `schema_version` set
to 1; within a version, members may be added, while existing members are not
renamed or removed. The examples on this page are indented for readability,
with `…` denoting omitted array elements or members. Here is the output of
`analyze`:

```@example cliref
sigmatau_json("analyze --synth 1024 --devs adev,tdev --m 1,8 --series 2 --format json") # hide
```

`record` describes the record after preparation and appears for every command
that reads a record except `timescale` and `hat`:

| Member | Meaning |
|:---|:---|
| `quantity` | `"phase"` or `"frequency"`, indicating what the file holds |
| `n`, `tau0`, `span_s` | number of phase samples, sample interval, and their product in seconds |
| `start` | UTC time of the first sample when provided by the file, else `""` |
| `gaps` | number of missing samples |
| `filled` | number of samples inserted by `--fill-gaps` |
| `outliers`, `outlier_t`, `outlier_x` | number of outliers flagged by [`find_outliers`](@ref) under default settings, plus the times and phases of the first 500 |
| `drift_per_day` | least-squares slope of the fractional frequency, per day |
| `removed_offset`, `removed_drift_per_day` | frequency offset and drift removed by `--remove-drift` |
| `series` | with `--series N`, the times and phases of the retained samples: all samples if the record has `N` or fewer, otherwise the first sample, the last sample, and the lowest, highest, and first missing (`null`) sample from each of `(N − 2) ÷ 3` equal stretches so plots preserve the full span, all outliers, and all gaps |

`analysis` records the call settings for `analyze`, `check`, `spectrum`,
`dynamic`, and `drift`. Within it, `tau_mode` names the averaging grid (or
`"m"` when `--m` specifies explicit factors, which are listed in `m`), and
`range` holds the two endpoints of `--range`.

Each entry of `results` corresponds to one deviation. Its `axis` is
`"sigma_x"` for deviations in seconds (TDEV, HTDEV, TTOTDEV, MTIE, and
TIE rms) and `"sigma_y"` for fractional-frequency deviations.

When a command fails with `--format json`, the object holds `error` and
`exit_code` instead of results. `live` and `model`, which emit JSON only,
follow this behavior without requiring `--format json`:

```@example cliref
sigmatau_json("analyze missing.dat --format json") # hide
```

## `analyze`

| Option | Meaning |
|:---|:---|
| `--devs LIST` | comma-separated deviations. Defaults to `adev,mdev,hdev,mhdev` |
| `--grid GRID` | grid of averaging factors: `octave` (the default), `half-octave`, `quarter-octave`, `decade`, `half-decade`, or `all` |
| `--m LIST` | explicit averaging factors, such as `1,2,5,10`, in place of a grid |
| `--tau-min S`, `--tau-max S` | omit averaging times below or above `S` seconds |
| `--confidence P` | confidence level of the intervals. Defaults to 0.683 |
| `--no-ci` | omit confidence intervals, EDF, and noise types other than those required by the bias factors of `totdev`, `mtotdev`, `ttotdev`, `htotdev`, and `mhtotdev` |
| `--noise TYPE` | noise type used for intervals and bias factors: `auto` (the default, identified at each averaging time), `fit` (the dominant term at each averaging time from [`powerlaw_fit`](@ref)), or one of `WPM`, `FPM`, `WFM`, `FFM`, `RWFM`, `FWFM`, `RRFM` across all averaging times |
| `--dead-time S` | for frequency readings separated by `S` seconds of dead time: the Allan deviation divided by the bias functions, matching the `dead_time` keyword of [`adev`](@ref) ([Dead time](@ref)). Requires `--devs adev`, a `--noise` from `WPM` to `RWFM`, and `--tau0` (the averaging time of one reading; the time column holds the period between readings). Echoed in JSON as `dead_time` |
| `--bias MODE` | bias correction for total deviations and Thêo1: `exact` (the default), `published`, `stable32`, or `none`, corresponding to `correct_bias = true`, `:published`, `:stable32`, and `false` ([Bias correction](../explanation/bias.md)) |

Supported deviations are `adev`, `mdev`, `hdev`, `mhdev`, `pdev`, `totdev`,
`mtotdev`, `htotdev`, `mhtotdev`, `theo1`, `theoh`, `tdev`, `htdev`,
`ttotdev`, `mtie`, and `tierms`, each matching the function of that name
([Estimators](estimators.md)). A grid stops at the longest valid averaging
time for each deviation, whereas `--m` passes all factors to every
deviation and writes an empty value where a factor exceeds an estimator's
reach. At least eight samples are required.

The CSV output has a row for each deviation and averaging time:

```text
source,quantity,deviation,tau,dev,ci_lower,ci_upper,edf,neff,noise_type
```

`tau` is in seconds, and `neff` is the number of terms averaged.

Four options add extra output; the first three require `--format json`:

| Option | Member |
|:---|:---|
| `--spectrum` | `spectrum`, matching the `spectrum` command. `--nperseg N` sets the segment length. For a record with gaps, `spectrum` holds `{"error": "…"}` while deviations still compute normally |
| `--fit` | `powerlaw`, the power-law model fitted by [`powerlaw_fit`](@ref) to the modified Hadamard deviation of the record |
| `--component NOISE:A:B` | `powerlaw`, built sequentially with [`noise_fit`](@ref): `NOISE` (a name such as `WFM` or a value of ``α``) is fitted between `A` and `B` seconds to the residual left by preceding components. Either end can be left open; repeat the option for each component in order |
| `--mask NAME` | `masks`, the limits of an ITU-T wander mask along with checks against each MTIE and TDEV result. `NAME` is one of [`TELECOM_MASKS`](@ref), such as `G811`, `G8262_opt1`, `G8272_PRTC_A`, `G8272_PRTC_B`, or `G823_SSU`, or `all`. With CSV output, the table is unchanged and each check prints as a line on standard error (such as `sigmatau: MTIE passes, 3.2× under G8272_PRTC_A`) unless `--quiet` is passed |

```@example cliref
sigmatau_json("analyze --synth 1024 --component WFM::8 --component RWFM:32: --format json"; only = "powerlaw") # hide
```

`alphas`, `h`, and `noise_types` define the power-law model
``S_y(f) = \sum_α h_α f^α``. `mode` is `"fit"` with `--fit` and
`"components"` with `--component`, which adds `components` and `residual`
(the deviation left unmodeled by the components).

`curves` holds the model deviations at the averaging times of each ADEV,
MDEV, TDEV, HDEV, and MHDEV result, and `sigma_at` evaluates the model's
Allan deviation at 1 s, 10 s, 100 s, 1000 s, ``10^4`` s, and one day up to
half the record length. `clock_model` holds the white levels `R`, `q1`, `q2`,
and `q3` of [`clock_model`](@ref) with `flicker = false` (or `null` when
flicker FM is the fit's only frequency noise, which that model would lack);
if the record or a component cannot be fitted, `powerlaw` holds an `error`
member instead.

```@example cliref
sigmatau_json("analyze --synth 1024 --devs mtie,tdev --mask G811 --format json"; only = "masks") # hide
```

`source` names the edition of the recommendation and the tables supplying
the limits. `mtie` and `tdev` hold the mask limits in seconds at the
averaging times `tau` (from 0.1 s to ``10^6`` s, or `null` outside the
recommendation's range), and each entry of `checks` evaluates one result
against the mask as returned by [`mask_check`](@ref).

## `check`

| Option | Meaning |
|:---|:---|
| `--quantity Q` | `phase` or `frequency`: the samples that the statistics, the histogram and the autocorrelation describe. By default those of the record |
| `--histogram` | the histogram of the samples, from [`sample_histogram`](@ref) |
| `--bins N` | with `--histogram`, the number of bins. By default Scott's rule, with at most 1000 |
| `--acf` | the autocorrelation of the samples, from [`acf`](@ref) |
| `--m M` | with `--acf`, the averaging factor, 1 by default |
| `--lags K` | with `--acf`, the largest lag. By default half the series, and at most 1000 |

At least three samples are required. Because unscaled nanoseconds, radians, or
hertz can produce plausible-looking deviations, `check` also flags suspected
unit mismatches: a phase span exceeding 1 s, a fractional frequency above
``10^{-3}``, or a filename or `--column` containing `rad`, `ns`, `ps`, `ppb`,
`ppm`, or `Hz` while `--scaling` is 1. Each warning prints as
`sigmatau: warning: …` on standard error (unless `--quiet` is given) and
appears in the JSON `warnings` array (empty when none occur).

The CSV output is a single summary row:

```text
source,quantity,n,tau0,span_s,gaps,filled,outliers,drift_per_day,statistics_of,min,max,mean,median,std,std_y,adev,noise_type
```

Columns up to `drift_per_day` match the `record` members in JSON output, and
the remaining columns match `statistics` computed by
[`sample_statistics`](@ref) on the quantity named by `statistics_of`. With
`--histogram`, the CSV output instead prints the bin table
`bin_lower,bin_upper,count`; with `--acf`, it prints the lag table
`lag,tau,acf`. In JSON, both `histogram` and `acf` appear alongside
`statistics`:

```@example cliref
sigmatau_json("check --synth 1024 --quantity frequency --format json"; only = "statistics") # hide
```

```@example cliref
sigmatau_json("check --synth 1024 --quantity frequency --acf --m 4 --format json"; only = "acf") # hide
```

`histogram` holds `edges`, `counts`, `n`, `mean`, and `std` of the samples.
Noise types come from [`identify_noise`](@ref), and `acf.alpha` gives the
lag-1 estimate of ``α`` (`null` with fewer than 30 points). Computing the
autocorrelation requires a record without gaps.

## `spectrum`

| Option | Meaning |
|:---|:---|
| `--nperseg N` | segment length, clamped to the record length if larger. Defaults to the largest power of two up to a quarter of the record (at least 16) |

The spectra match [`psd_y`](@ref) and [`psd_x`](@ref), using a Hann taper
and 50 % segment overlap on a gap-free record of at least 16 samples. The CSV
columns are `f,sy,sx`, omitting the zero-frequency bin.

```@example cliref
sigmatau_json("spectrum --synth 1024 --format json"; only = "spectrum") # hide
```

## `dynamic`

| Option | Meaning |
|:---|:---|
| `--devs NAME` | `adev` (the default) or `hdev` |
| `--window N` | window length in samples. Defaults to the largest power of two up to an eighth of the record (at least 16) |
| `--step N` | window step in samples. Defaults to half the window length |
| `--grid GRID` | grid of averaging factors within each window. Defaults to `octave` |

Results match [`dadev`](@ref) or [`dhdev`](@ref), which require a gap-free
record (pass `--fill-gaps` if gaps are present). The CSV columns are
`t,tau,dev`, with one row per window and averaging time, where `t` is the
window center in seconds from the first sample.

```@example cliref
sigmatau_json("dynamic --synth 1024 --format json"; only = "dynamic") # hide
```

`dev` contains one row per window and one column per averaging time.

## `drift`

| Option | Meaning |
|:---|:---|
| `--drift-model MODEL` | `linear` (the default), `quadratic`, `log`, or `diffusion` |
| `--method METHOD` | estimator for the linear model: `frequency_fit` (the default), `phase_fit`, `bisection`, `second_difference`, or `four_point` |

The fit matches [`drift_fit`](@ref), which defines the models, coefficients,
and estimators. The CSV output is one row:

```text
source,quantity,model,method,a,a_err,b,b_err,c,c_err,drift_per_day,drift_per_day_err,rms,n
```

`a`, `b`, and `c` are the fitted coefficients (with `c` empty for the linear
model), and `n` is the number of frequency samples fitted. Any standard error
not provided by the chosen method is empty in CSV and `null` in JSON.

```@example cliref
sigmatau_json("drift --synth 1024 --series 2 --format json"; only = "drift") # hide
```

With `--series`, `series` holds the frequency samples kept and the fit at
their times.

## `holdover`

| Option | Meaning |
|:---|:---|
| `--train SECONDS` | length of the training stretch, on which the frequency is fitted. By default a quarter of the record |
| `--grow K` | in place of `--train`, a training stretch `K` times as long as each holdover time. `K` is 2 or more, and 3 or more with `--fit-drift` |
| `--times LIST` | holdover times in seconds: `60,3600,14400`. By default the octave multiples of ``τ_0`` up to the training stretch, or to half of what the record has left after it where that is less. With `--grow` they are those that leave half the record for the trials, and with `--kalman` those up to half of what the record has left after the stretch |
| `--fit-drift` | fit a parabola to the stretch, which also carries the frequency drift on. By default a line |
| `--no-anchor` | start each trial from the fitted value at the end of the stretch rather than the last reading |
| `--kalman` | predict with a Kalman filter instead of a least-squares fit. Cannot be combined with `--grow`, `--no-anchor`, or `--fit` |
| `--limit SECONDS` | also report the holdover time at which the error reaches this threshold |
| `--confidence P` | fraction of trials covered by `quantile`. Defaults to 0.95 for this command |
| `--fit` | with JSON, include the error predicted for the same test by the fitted power-law model |

This test runs [`holdover`](@ref), described in [Holdover](holdover.md). The
training stretch and holdover times must be integer multiples of the sample
interval, and the record requires at least 16 samples. With `--kalman`, the
training stretch requires at least 65 samples (260 samples in the record by
default) because the clock model is fitted to it. The CSV output has one row
per holdover time:

```@example cliref
sigmatau("holdover clock.dat --train 512 --times 16,64,256 --limit 2e-10") # hide
```

`rms`, `quantile`, `worst`, and `mean` are the time-error statistics across
the `n` trials in seconds, and with `--grow`, `train` equals `K` times the
row's holdover time. `limit` is empty without `--limit`, `time_to_limit` is
the holdover time where `quantile` reaches the limit (0 if already exceeded
at the first holdover time, or empty if not reached by the last), and
`claimed` is empty without `--kalman`.

```@example cliref
sigmatau_json("holdover clock.dat --train 512 --times 16,64,256 --limit 2e-10 --fit --format json"; only = "holdover") # hide
```

`drift` and `anchor` record the fit type and starting point used. `grow`
holds `K` for `--grow` (with `train` set to `null`) and 0 otherwise, while
`limit` is `null` without `--limit` and `time_to_limit` is `null` when the
limit is not reached.

`reference` equals ``\sqrt{6}`` times the time deviation at each holdover
time, or ``\sqrt{20}`` times the Hadamard time deviation with `--fit-drift`:
by definition, these are the RMS errors of predicting the next
``τ``-average of phase from the two preceding averages with a line, or from
the three preceding averages with a parabola. The `--grow 2` test (and
`--grow 3` with `--fit-drift`) provides the single-reading least-squares
counterpart; an entry is `null` when the record is too short for the
deviation at that ``τ``.

With `--fit`, `predicted` holds the [`HoldoverPrediction`](@ref) of the
power-law model fitted by [`powerlaw_fit`](@ref): `sigma` and `quantile`
give its RMS error and quantile at each holdover time, and `budget` gives
the variance in s² contributed by each noise type in `alphas`. When model
fitting fails, `predicted` holds an `error` message instead.

With `--kalman`, the predictor is the Kalman filter of a [`ClockModel`](@ref),
matching `holdover(data, model)`. After one pass over the record, the filter
propagates its estimate ``τ`` ahead from every sample past the initial
training stretch without updates and compares it against the reading at that
time. The model is built via [`clock_model`](@ref) from a [`powerlaw_fit`](@ref)
on the initial training stretch alone (so noise levels are not learned from
the scored readings): it holds white FM, random-walk FM, white PM reading
noise, any flicker FM and flicker PM as
[Markov states](../explanation/clock_model.md#Flicker-states) over relevant
averaging times up to the record length, and a drift state when `--fit-drift`
is set.

```@example cliref
sigmatau("holdover clock.dat --train 512 --times 16,64,256 --kalman") # hide
```

`claimed` is the standard deviation predicted by the filter at each holdover
time. In JSON, `claimed` is an array alongside a `model` object containing
`R`, `q1`, `q2`, `q3`, `flicker_fm`, and `flicker_pm` (with `anchor` set to
`false`). `fit_tau_max` is the longest averaging time of the stretch fit
(between one-eighth and one-quarter of the training stretch), beyond which
`claimed` extrapolates the model
([With a Kalman filter as the predictor](@ref)); an `rms` above `claimed`
indicates more clock noise at that holdover time than the model captures.

## `steer`

| Option | Meaning |
|:---|:---|
| `--time-constant SECONDS` | gains of a critically damped loop with this time constant, by pole placement |
| `--integral` | with `--time-constant`, add an integral gain acting on the running sum of phase |
| `--cost P:F:U` | instead of `--time-constant`, gains minimizing the sum of `P`·phase², `F`·frequency², and `U`·steer² (with `P` and `U` positive) |
| `--interval SECONDS` | time between steers as an integer multiple of the sample interval. Defaults to every sample |
| `--train SECONDS` | length of the initial stretch used to fit the clock model. Defaults to a quarter of the record |
| `--fit-drift` | add a drift state to the clock model, which the loop cancels ahead of feedback |
| `--grid GRID`, `--m LIST` | averaging times, as in `analyze` |

The input record represents the free-running clock against its reference,
which the command replays through the loop described in
[Steering](steering.md). Either `--time-constant` or `--cost` is required to
obtain gains from [`steering_gains`](@ref) or [`lqg_gains`](@ref), and
[`steer`](@ref) generates the steered record. As in `holdover --kalman`, the
clock model is fitted to the initial stretch alone while the loop runs over
the full record and reports statistics from the end of that stretch onward;
the stretch requires at least 65 samples and must leave 16 samples after it
(at least 81 samples total, or 260 by default). The CSV output has one row per
averaging time:

```@example cliref
sigmatau("steer clock.dat --time-constant 64 --m 1,16,256") # hide
```

`free` and `steered` are the Allan deviations of the original and steered
records. `predicted` is the steady-state prediction from
`steer(model, gains; readings=true)` for the settled loop including reading
noise; it is empty when steers occur less often than every sample or when
the model includes random-run FM.

```@example cliref
sigmatau_json("steer clock.dat --time-constant 64 --m 1,16,256 --format json"; only = "steer") # hide
```

`gains` holds the phase gain in s⁻¹, the dimensionless frequency gain, and
the integral gain in s⁻¹, matching [`SteeringGains`](@ref).
`time_constants` (in seconds) and `frequencies` (in Hz) describe the loop
poles from [`steering_poles`](@ref), `drift` indicates whether the model
has a drift state, and `model` holds its parameters as in
`holdover --kalman`.

`phase_rms` is the steered phase RMS in seconds, and `steers_rms` is the
RMS steer in fractional frequency. `predicted` holds the standard deviations
`phase`, `frequency`, and `steers` alongside `adev` from
[`SteeringPrediction`](@ref) (`phase` and `adev` include reading noise), or
an `error` message if unavailable; with `--series N`, `series` holds `t`,
`steered` phase, and `correction` at up to `N` points across the record.

## `cross`

| Option | Meaning |
|:---|:---|
| `--with FILE2` | second channel, read with the same options as `FILE` |
| `--column A,B` | instead of `--with`, two channels as two columns of `FILE` (numbers or names), each read like a single `--column` |
| `--grid GRID`, `--m LIST` | averaging factors, as in `analyze` |
| `--nperseg N` | segment length for the cross-spectrum, as in `spectrum` |

Both records must have the same length and sample interval, at least 16
samples, and no gaps ([Two-channel measurements](../guide/cross.md)). The
CSV output reports [`cross_adev`](@ref) with one row per averaging time:

```text
tau,covar,dev,uncertainty,dev_a,dev_b,neff
```

The JSON output holds `with` (the second filename, or `value_cols` for two
columns), `record` and `record_b` for the two prepared channels (including
samples inserted by `--fill-gaps`), `cross_adev`, and the
[`cross_psd_y`](@ref) result:

```@example cliref
sigmatau_json("cross a.dat --with b.dat --freq --format json"; only = "cross_spectrum") # hide
```

## `timescale`

| Option | Meaning |
|:---|:---|
| `--column LIST` | columns of the clocks (two or more) read against one common reference, by number or name: `2,3,4`. In a named table, each column applies the unit in its name and keeps that column name in output; in a RINEX clock file, clocks are selected and named by their RINEX clock names against the file's reference clock. Omitting this option prints an error listing available column numbers |
| `--algorithm ALG` | `at1` (the default), `at2`, `ewfa`, `greenhall`, `jones_tryon`, or `stein`, matching the algorithms of [`timescale`](@ref) |
| `--wmax W` | with `at1`, `at2`, or `stein`, maximum weight allowed for any clock, from `1/K` to 1. Defaults to 1 (unconstrained) |
| `--steps MODE` | with `at2`, detect clock frequency steps: `best` or `real` |
| `--pivot K` | with `greenhall`, `jones_tryon`, or `stein`, the clock at which the scale is read. Defaults to 1 |
| `--flicker` | with `greenhall` or `jones_tryon`, also fit flicker FM and retain both flicker FM and flicker PM as [Markov states](../explanation/clock_model.md#Flicker-states). By default, flicker FM is omitted and flicker PM counts as reading noise |
| `--fitted-models` | with `--synth` and `greenhall`, `jones_tryon`, or `stein`, fit each clock model from the simulated readings rather than reusing the generating models |

Each column is parsed using the common record options, and a clock enters
the scale only at epochs where it has a reading (samples inserted by
`--fill-gaps` are discarded, so `--fill-gaps` is needed only when reading a
frequency file with gaps). With `--synth`, four clocks are simulated by
default unless `--clocks` or `--clock-model` specifies otherwise.

`greenhall`, `jones_tryon`, and `stein` require at least three clocks and a
model for each clock. For files, [`clock_models`](@ref) fits those models
while excluding samples touched by missing readings; simulated clocks use
their generating models unless `--fitted-models` is given (with `--flicker`
controlling flicker handling in the fit). At least 16 samples are required.

The CSV output has one row per clock:

```text
clock,weight,weight_mean,error_rms
```

`weight` is the final sample weight, while `weight_mean` and `error_rms` are
the mean weight and prediction-error RMS over the second half of the record.
Because `jones_tryon` produces no weights, `weight` and `weight_mean` are
empty in CSV and `null` in JSON.

```@example cliref
sigmatau_json("timescale --synth 1024 --series 2 --format json"; only = "timescale") # hide
```

`adev.scale` is the Allan deviation of the scale against the reference,
`adev.clocks` that of each clock against the scale, and `adev.readings` that
of each clock as read against the reference (whereas `adev.clocks` removes
each clock's own contribution to the scale). `series` holds the scale and
clock weights at the retained epochs.

With `--flicker`, a `flicker` object reports the number of Markov states per
clock in `fm` and `pm`. For `greenhall`, `jones_tryon`, and `stein`, `models`
lists each clock's model and `fitted` indicates whether it was fitted; if a
fit leaves a clock with neither white FM nor flicker FM (unresolved by the
record), the scale assigns it nearly all weight and prints a notice on
standard error ([Fitted models](ensemble.md#Fitted-models)).

## `hat`

| Option | Meaning |
|:---|:---|
| `--column LIST` | columns of the clocks (two or more) read against one common reference, as in `timescale` |
| `--pairs` | interpret three columns as direct differences A−B, B−C, and C−A rather than clocks against one reference |
| `--no-reference` | exclude the reference from the separation (for three or more clocks) |
| `--covariance` | compute the Groslambert covariance instead of the N-cornered hat |
| `--klts` | compute the Groslambert covariance with KLTS confidence intervals, for three clocks |
| `--devs LIST` | deviations from `adev`, `mdev`, `hdev`, `mhdev`, `pdev`, `tdev`, and `htdev`. Defaults to `adev` |
| `--grid GRID`, `--m LIST` | averaging factors, as in `analyze` |
| `--confidence P` | confidence level of the intervals. Defaults to 0.683 |

A comparison between two clocks yields only their combined noise, whereas
`hat` separates three or more clocks from pairwise deviations
([Three clocks and the three-cornered hat](../tutorials/03_three_cornered_hat.md)).
Each column is parsed with the common record options, and because the
reference cancels in column differences, it counts as an additional clock
named `reference` (so two columns form a three-cornered hat, unless one
column is all zeros and acts as the reference). Passing `--no-reference`
separates the clock differences alone without attributing noise to the
reference; with `--synth`, three or more clocks are simulated against a
noiseless reference that counts as no clock.

| Method | Estimate |
|:---|:---|
| the hat, by default | [`ncornered_hat`](@ref) applied to pairwise deviations for each estimator in `--devs` |
| `--covariance` | [`groslambert`](@ref): Allan deviation from the covariance of difference records, excluding independent measurement noise (such as counter noise) in `--pairs` mode, and matching the hat on `adev` for common-reference clocks |
| `--klts` | `--covariance` with the confidence interval of [Lantz et al. (2019)](@cite lantz-2019-klts) for three clocks, reported even when the point estimate is negative (with lower bound 0 when data do not exclude zero clock noise) |

A clock's variance estimate can become negative when the clock is much more
stable than the others, when clocks are correlated, or when few terms are
averaged. When negative, the clock is unresolved at that averaging time, so
`dev` is empty in CSV and `null` in JSON; note that standard hat and
`--covariance` intervals are too narrow near zero variance
([`groslambert`](@ref)). At least 16 samples are required: the hat and
`--covariance` omit terms touched by missing samples, whereas `--klts`
requires gap-free records.

The CSV output has one row per clock, deviation, and averaging time:

```text
clock,deviation,tau,dev,ci_lower,ci_upper,edf,neff
```

```@example cliref
sigmatau_json("hat --synth 1024 --clocks 3 --m 1,8 --format json"; only = "hat") # hide
```

`layout` is `"reference"` or (with `--pairs`) `"pairs"`, `clocks` lists the
clock names, and `pairs` lists every pair by index in `clocks`. Each entry
of `results` represents one deviation, with `clocks` holding the separated
clock results and `pairs` holding the pairwise results in `analyze` format.

## `model`

`model` runs no simulation and reads no file; it writes JSON containing the
modified Allan, Allan, and modified Hadamard deviations computed by
[`powerlaw_sigma`](@ref) for each `--clock-model` at the octave averaging
times of a `--synth N` record. Apart from `--synth` and `--clock-model`, it
accepts only `--tau0` (default 1 s), `--out`, and `--quiet`:

```@example cliref
sigmatau_json("model --synth 64 --clock-model 1e-22:1e-24:1e-30:0"; only = "model") # hide
```

When random-run FM is present (`Q3 > 0`), `mdev` and `adev` are `null`,
because only the Hadamard deviations converge on that noise process.

## `phasenoise`

`phasenoise` reads a spectral table rather than a time-series record, with
Fourier frequency in Hz in the first column and spectral density in the
second, and integrates the deviations via [`spectrum_sigma`](@ref).
`--header`, `--delim`, and `--column` parse the table just as they parse a
record, while `--format`, `--out`, and `--quiet` behave as in other
commands.

| Option | Meaning |
|:---|:---|
| `--carrier HZ` | carrier frequency in Hz, required for ``ℒ(f)`` and ``S_φ(f)`` |
| `--density S` | spectral density stored in the table: `L` (the default, ``ℒ(f)`` in dBc/Hz), `Sphi` (``S_φ(f)`` in rad²/Hz), `Sx` (``S_x(f)`` in s²/Hz), or `Sy` (``S_y(f)`` in 1/Hz) |
| `--devs LIST` | deviations from `adev`, `mdev`, `tdev`, `hdev`, and `mhdev`. Defaults to all except `tdev` |
| `--tau LIST` | averaging times in seconds. Defaults to 1, 2, and 5 per decade from ``1/f_h`` to ``0.1/f_1`` for a table spanning ``f_1`` to ``f_h`` |
| `--band A:B` | restrict integration to frequencies between `A` and `B` hertz within the table |

```@example cliref
sigmatau("phasenoise ocxo.txt --carrier 10e6 --devs adev,mdev --tau 0.001,0.01,0.1") # hide
```

`dev` is the integrated deviation inside the band, while `below` and `above`
give the fractional variance that extrapolating the lowest and highest
decade slopes below and above the band would add (empty in CSV and `null` in
JSON where the integral diverges). Because this table ends flat (white PM)
and the Allan deviation of white PM depends on measurement bandwidth, the
reported values correspond to the table's 100 kHz bandwidth unless `--band`
narrows it; `tdev` equals `mdev` times ``τ/\sqrt{3}``.

With `--format json`, the response includes a `spectrum` object (`quantity`,
`carrier`, point count `n`, integration `band`, and the parsed table `f` and
`value`) and a `results` array containing `deviation`, `tau`, `dev`,
`below`, and `above` for each estimator.

## `report`

`report` accepts the record options and the main `analyze` options along
with `--out`, writing a self-contained HTML file. The report includes the
record and preparation summary, analysis settings, interactive plots of
fractional-frequency and time deviations with confidence bands, result
tables for each deviation, and the exact CLI invocation that produced it.

## `live`

| Option | Meaning |
|:---|:---|
| `--phase`, `--freq`, `--hz` | reading units: phase in seconds (the default), fractional frequency, or frequencies in hertz |
| `--nominal HZ` | nominal frequency for `--hz`. Defaults to the first reading, rounded to four significant figures |
| `--tau0 SECONDS` | interval between readings. Defaults to 1 s |
| `--devs LIST` | deviations from `adev`, `mdev`, `hdev`, and `mhdev`. Defaults to all four |
| `--grid GRID`, `--m LIST` | averaging factors, as in `analyze` |
| `--query CMD` | query string sent before each reading. Defaults to `READ?` for `tcp://` sources and none for paths |
| `--every N` | emit one JSON line every `N` readings. Defaults to 1 |
| `--count N` | stop after `N` readings instead of running until the source closes |
| `--fast` | run the simulator without sleeping one sample interval per reading |
| `--seed S` | seed of the simulator. Defaults to 42 |

`SOURCE` is `sim`, `tcp://HOST:PORT`, or a filesystem path
([Live measurement](../guide/cli.md#Live-measurement)). Each emitted line
is one JSON object:

```@example cliref
sigmatau_json("live sim --count 4 --every 4 --fast --m 1,2 --devs adev") # hide
```

`readings` lists the readings since the previous line, `n` gives the total
count so far, and `dev` is `null` at averaging times that do not yet have
two terms. The final line sets `"done": true`, and without `--count`, a
default grid extends up to 32 768 sample intervals.

## Exit codes

| Code | Meaning |
|:---|:---|
| 0 | success |
| 1 | usage: unknown command or option, unusable value, or missing file argument |
| 2 | input: missing or unreadable file, missing column, or unreachable source |
| 3 | analysis: record too short, or gaps present where an analysis disallows them |
| 4 | output: failure writing the file specified by `--out` |

Errors print a single line beginning with `sigmatau:` to standard error.
Misspelled commands and options suggest the closest match (for example,
`sigmatau: unknown command analize; did you mean analyze?`), and a downstream
reader closing a pipe early (as in `sigmatau analyze clock.dat | head`) is
not treated as an error.
