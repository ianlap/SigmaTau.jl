# Getting started

This tutorial goes from a raw sample array to a stability plot and a saved result in the Julia REPL. Install `SigmaTau` along with `Plots` (for plotting):

```julia-repl
pkg> add SigmaTau Plots
```

## A record

Every stability analysis begins by wrapping the samples and their sample interval ``τ_0`` (in seconds) in a data record. Phase samples (in seconds) belong in a [`PhaseData`](@ref) record, while fractional-frequency samples belong in a [`FrequencyData`](@ref) record. For this example, generate 4,096 simulated samples of white frequency noise (WFM):

```@example start
using SigmaTau, Random

y = 1e-12 .* randn(Xoshiro(1), 4096)   # fractional frequency
f = FrequencyData(y, 1.0)              # sampled every second
```

Estimators require one of these record types rather than a bare vector, because the sample interval ``τ_0`` is needed to map averaging factors to physical averaging times. See [Conventions](explanation/conventions.md) for the exact definitions of phase, fractional frequency, and related quantities.

## A deviation

Call [`adev`](@ref) to compute the overlapping Allan deviation:

```@example start
r = adev(f)
```

Each row in the output corresponds to one averaging time ``τ = mτ_0``. When the second argument is omitted, the averaging factors ``m`` default to octave spacing up to the maximum supported by the record length. Alternatively, pass a named grid or an explicit vector of factors:

```@example start
adev(f, Decade)                 # m = 1, 10, 100, 1000
adev(f, [1, 3, 10, 30, 100])    # these factors
nothing # hide
```

The returned [`StabilityResult`](@ref) stores vectors with one entry per averaging time:

```@example start
r.tau[1], r.dev[1], r.noise_type[1], r.ci[1]
```

Here, `noise_type` holds the identified power-law noise (WFM in this case) and `ci` holds the corresponding 68.3% confidence interval. Override the confidence level or fix the assumed noise type directly in the function call, or pass `ci=false` to skip both calculations:

```@example start
adev(f, [1, 10, 100]; confidence = 0.95, noise = :WFM)
```

See [Noise identification](explanation/noise_identification.md) and [Confidence intervals](explanation/confidence.md) for details on how these values are computed and when they apply.

All other time-domain estimators follow the same calling convention, including [`mdev`](@ref), [`hdev`](@ref), [`totdev`](@ref), and the rest of the [estimator reference](reference/estimators.md). Consult [Choosing an estimator](guide/choosing.md) to match an estimator to the measurement requirements.

## Several deviations

To evaluate multiple estimators on the same record in one call, pass a tuple of estimator names to [`stability`](@ref). It returns a [`StabilitySuite`](@ref) indexed by estimator symbol:

```@example start
suite = stability(f; devs = (:adev, :mdev, :hdev, :totdev))
suite[:mdev].dev[1:3]
```

## A plot

Loading `Plots` enables the built-in plotting recipes. Passing a `StabilityResult` or `StabilitySuite` to `plot` draws the deviation curves with confidence intervals on log-log axes:

```@example start
using Plots
plot(suite)
```

Because the simulated signal contains pure WFM noise, all four curves roll off with a slope of ``τ^{-1/2}`` ([Power-law noise](explanation/noise.md)). See [Plotting and tables](guide/plotting.md) for additional plot types, including shaded confidence bands, multi-clock comparisons, spectra, and dynamic stability.

## Saving

Use [`save`](@ref) to export a record, a result, or a suite as plain delimited text for other tools, and [`load`](@ref) to read it back into Julia:

```@example start
file = joinpath(mktempdir(), "adev.tsv")
save(file, r)
load(file).dev == r.dev
```

## Loading a data file

For measured clock records, use [`read_phase`](@ref) or [`read_frequency`](@ref) for delimited text columns, and [`read_data`](@ref) for instrument or third-party file formats:

```julia
p = read_phase("clock.txt")                       # time and phase columns
p = read_phase("clock.txt"; value_col = 3, scaling = 1e-9)   # nanoseconds
p = read_data("clock.tim")                        # a TimeLab file
```

See [Reading and saving data](tutorials/02_reading_your_data.md) for a walkthrough of supported formats, and check [Gaps, outliers and drift](guide/preparing.md) for preprocessing steps required before computing deviations on measured records.

## Next

- [A drifting clock and the Hadamard family](tutorials/01_drifting_clock_hadamard.md): see how linear frequency drift biases the Allan deviation and why Hadamard estimators solve the problem.
- [Choosing an estimator](guide/choosing.md): select the right estimator for the measurement goal.
- [The Explorer](explorer/index.md): run the same analysis interactively without writing code.
