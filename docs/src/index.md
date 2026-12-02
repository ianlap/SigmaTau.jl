# SigmaTau.jl

SigmaTau.jl measures clock and oscillator stability from phase or fractional-frequency records. It computes Allan and Hadamard deviations (standard, modified, time, and total forms), Thêo1, ThêoH, and the parabolic deviation (`pdev`). At each averaging time τ, it identifies the dominant power-law noise type and computes χ² confidence intervals, since uncertainty bounds depend on the underlying noise slope.

Beyond time-domain deviations, the package includes frequency and phase-noise spectra, MTIE with telecom masks, and multi-clock estimators. It also provides record preprocessing, Kalman clock modeling, steering loops, and multi-clock time scales.

```@example home
using SigmaTau, Random

# 8192 phase samples at 1 s: white FM of 1e-12 at 1 s, and random-walk FM
p = noise_gen(PhaseData, 8192, 1.0; sigma1 = Dict(0 => 1e-12, -2 => 3e-14),
              rng = Xoshiro(3))
adev(p)
```

## What it computes

| | Functions |
|:---|:---|
| Allan family | [`adev`](@ref), [`mdev`](@ref), [`tdev`](@ref) |
| Hadamard family | [`hdev`](@ref), [`mhdev`](@ref), [`htdev`](@ref) |
| Total estimators | [`totdev`](@ref), [`mtotdev`](@ref), [`ttotdev`](@ref), [`htotdev`](@ref), [`mhtotdev`](@ref) |
| Thêo and parabolic | [`theo1`](@ref), [`theoh`](@ref), [`pdev`](@ref) |
| Time interval error | [`mtie`](@ref), [`tierms`](@ref), [`mask_check`](@ref) |
| Dynamic and live stability | [`dadev`](@ref), [`dhdev`](@ref), [`StreamingStability`](@ref), [`LiveStability`](@ref) |
| Several clocks | [`ncornered_hat`](@ref), [`groslambert`](@ref), [`cross_adev`](@ref) |
| Spectra | [`psd_y`](@ref), [`psd_x`](@ref), [`ssb_phase_noise`](@ref), [`integrated_jitter`](@ref), [`spectrum_sigma`](@ref), [`cross_psd_y`](@ref) |
| Noise | [`identify_noise`](@ref), [`powerlaw_fit`](@ref), [`noise_gen`](@ref) |
| Preparing a record | [`read_data`](@ref), [`fillgaps`](@ref), [`remove_outliers`](@ref), [`detrend`](@ref), [`drift_fit`](@ref) |
| Clock model and Kalman filter | [`noise_fit`](@ref), [`clock_model`](@ref), [`kalman_filter`](@ref), [`holdover`](@ref) |
| Steering | [`steering_gains`](@ref), [`lqg_gains`](@ref), [`steer`](@ref) |
| Time scales | [`timescale`](@ref), [`simulate_ensemble`](@ref) |

Every estimator requires a [`PhaseData`](@ref) or [`FrequencyData`](@ref) record, so the sample interval stays paired with the data. See the [Reference](reference/estimators.md) for every function signature and keyword option.

## Ways to use it

| Interface | Best for | Start with |
|:---|:---|:---|
| Julia | scripts, notebooks, and batch work | [Getting started](getting_started.md) |
| Explorer | inspecting files and plots interactively without code | [The Explorer](explorer/index.md) |
| CLI | shell scripts and pipelines with CSV or JSON output | [CLI guide](guide/cli.md) |
| Python | calling SigmaTau functions directly from Python | [Python](guide/python.md) |

All four interfaces run the same underlying numerical algorithms and produce consistent results. Python invokes the Julia functions directly, while the standalone CLI binary (which the Explorer uses as its backend) is verified against the Julia implementation to a relative tolerance of ``10^{-12}``.

## Install

Install the latest registered release from the Julia package prompt (requires Julia 1.11 or later):

```julia-repl
pkg> add SigmaTau
```

To track the current development branch from GitHub instead, run `pkg> add https://github.com/ianlap/SigmaTau.jl`. `Plots` is an optional dependency; loading `Plots` enables the built-in plotting recipes.

For environments without a Julia installation, each GitHub release provides standalone binaries for the [Explorer](explorer/install.md) and the [CLI](guide/cli.md#Install). Those pages provide installation instructions as well as steps to run or build each tool from the repository.

## This documentation

- **Tutorials** work through complete analyses from start to finish, covering a first stability result, a drifting clock, loading data files, comparing three clocks, and building a clock ensemble.
- **How-to guides** answer focused practical questions, such as selecting an estimator, preparing a raw record, plotting results, and running the CLI or Python interfaces.
- **Explorer** documents the graphical desktop and web application.
- **Background** explains the underlying theory and validation, including data conventions, power-law noise identification, confidence intervals, bias factors, and benchmark comparisons.
- **Reference** documents every exported Julia function and type.

## Sources

The estimator definitions follow the NIST handbook of frequency stability analysis ([Riley, 2008](@cite riley-2008-sp1065)), referred to as SP1065 throughout, and [IEEE Std 1139-2022](@cite ieee1139-2022-definitions). Confidence intervals use the equivalent degrees of freedom from [Greenhall and Riley (2003)](@cite greenhall-2003-edf-stability). Specific sections and equations are cited on each documentation page, and the [Bibliography](bibliography.md) lists all references.

When SigmaTau.jl differs from or extends a published reference, the difference and its rationale are documented on the relevant page. See [Validation](explanation/validation.md) for verification results and [Related software](explanation/related.md) for details on the external tools used in cross-checks.

## Citing and license

SigmaTau.jl is released under the MIT license. To cite the package, use the metadata in [`CITATION.cff`](https://github.com/ianlap/SigmaTau.jl/blob/main/CITATION.cff).
