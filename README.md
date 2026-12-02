# SigmaTau.jl

[![CI](https://github.com/ianlap/SigmaTau.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ianlap/SigmaTau.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Docs: stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://ianlap.github.io/SigmaTau.jl/stable/)
[![Docs: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://ianlap.github.io/SigmaTau.jl/dev/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

SigmaTau.jl measures clock and oscillator stability from phase or fractional-frequency records. It computes Allan and Hadamard deviations (standard, modified, time, and total forms), Thêo1, ThêoH, and the parabolic deviation (`pdev`). At each averaging time τ, it identifies the dominant power-law noise type and computes χ² confidence intervals, since uncertainty bounds depend on the underlying noise slope.

Beyond time-domain deviations, the package includes frequency and phase-noise spectra, MTIE with telecom masks, and multi-clock estimators. It also provides record preprocessing, Kalman clock modeling, steering loops, and multi-clock time scales.

```julia
using SigmaTau, Random

# 8192 phase samples at 1 s: white FM of 1e-12 at 1 s, and random-walk FM
p = noise_gen(PhaseData, 8192, 1.0; sigma1 = Dict(0 => 1e-12, -2 => 3e-14),
              rng = Xoshiro(3))
adev(p)
```

```text
StabilityResult(:adev, 12 pts, τ∈[1, 2048] s, with CI)
   tau        dev  neff      ci_lo      ci_hi    edf  noise
     1  9.998e-13  8190  9.911e-13  1.009e-12   6410  WFM
     2  7.044e-13  8188   6.97e-13   7.12e-13   4437  WFM
     4  5.061e-13  8184  4.991e-13  5.134e-13   2518  WFM
     8  3.723e-13  8176  3.654e-13  3.796e-13   1373  WFM
    16    2.8e-13  8160  2.729e-13  2.877e-13    722  WFM
    32  2.292e-13  8128  2.203e-13  2.392e-13  298.2  FFM
    64  2.395e-13  8064  2.253e-13  2.568e-13  117.1  RWFM
   128  2.995e-13  7936  2.751e-13  3.318e-13  57.78  RWFM
   256  4.454e-13  7680  3.962e-13  5.191e-13  28.12  RWFM
   512  7.095e-13  7168  6.043e-13  8.996e-13   13.3  RWFM
  1024  1.049e-12  6144  8.423e-13  1.561e-12  5.896  RWFM
  2048  1.477e-12  4096  1.097e-12  3.299e-12  2.235  RWFM
```

Each row corresponds to one averaging time τ and reports the deviation, the effective number of terms averaged (`neff`), the 68.3% confidence interval (`ci_lo`, `ci_hi`), the equivalent degrees of freedom (`edf`), and the identified noise type. For measured records, load a file with `read_data` instead of generating simulated noise:

```julia
p = read_data("clock.csv")          # tabular text or an instrument file
suite = stability(p; devs = (:adev, :mdev, :hdev))

using Plots
plot(suite)                         # the curves with their intervals
```

## Install

Install the latest registered release from the Julia package prompt (requires Julia 1.11 or later):

```julia-repl
pkg> add SigmaTau
```

To track the current development branch from GitHub instead, run `pkg> add https://github.com/ianlap/SigmaTau.jl`. `Plots` is an optional dependency; loading `Plots` enables the built-in plotting recipes.

For environments without a Julia installation, each [GitHub release](https://github.com/ianlap/SigmaTau.jl/releases) provides standalone binaries for macOS and Linux: the Explorer desktop application and the `sigmatau` CLI binary.

## What it computes

| | Functions |
|:---|:---|
| Allan family | `adev`, `mdev`, `tdev` |
| Hadamard family | `hdev`, `mhdev`, `htdev` |
| Total estimators | `totdev`, `mtotdev`, `ttotdev`, `htotdev`, `mhtotdev` |
| Thêo and parabolic | `theo1`, `theoh`, `pdev` |
| Time interval error | `mtie`, `tierms`, `mask_check` |
| Dynamic and live stability | `dadev`, `dhdev`, `StreamingStability`, `LiveStability` |
| Several clocks | `ncornered_hat`, `groslambert`, `cross_adev` |
| Spectra | `psd_y`, `psd_x`, `ssb_phase_noise`, `integrated_jitter`, `spectrum_sigma`, `cross_psd_y` |
| Noise | `identify_noise`, `powerlaw_fit`, `noise_gen` |
| Preparing a record | `read_data`, `fillgaps`, `remove_outliers`, `detrend`, `drift_fit` |
| Clock model and Kalman filter | `noise_fit`, `clock_model`, `kalman_filter`, `holdover` |
| Steering | `steering_gains`, `lqg_gains`, `steer` |
| Time scales | `timescale`, `simulate_ensemble` |

Every estimator requires a `PhaseData` or `FrequencyData` record, so the sample interval stays paired with the data. Pass averaging factors either as an explicit vector or as a named grid such as `Octave` or `Decade`. See the [reference](https://ianlap.github.io/SigmaTau.jl/dev/reference/estimators/) for every function signature and keyword option.

## Ways to use it

| Interface | Best for | Start with |
|:---|:---|:---|
| Julia | scripts, notebooks, and batch work | [Getting started](https://ianlap.github.io/SigmaTau.jl/dev/getting_started/) |
| Explorer | inspecting files and plots interactively without code | [The Explorer](https://ianlap.github.io/SigmaTau.jl/dev/explorer/) |
| CLI | shell scripts and pipelines with CSV or JSON output | [CLI guide](https://ianlap.github.io/SigmaTau.jl/dev/guide/cli/) |
| Python | calling SigmaTau functions directly from Python | [Python](https://ianlap.github.io/SigmaTau.jl/dev/guide/python/) |

All four interfaces run the same underlying numerical algorithms and produce consistent results. Python invokes the Julia functions directly, while the standalone CLI binary (which the Explorer uses as its backend) is verified against the Julia implementation to a relative tolerance of 10⁻¹².

### Explorer

The Explorer loads data files, summarizes record diagnostics, and plots deviations, spectra, and dynamic stability for one or more clocks. From a local checkout of the repository, launch the web interface with:

```bash
python3 app/web/serve.py --open          # http://127.0.0.1:9385
```

![The Stability page of the Explorer](docs/src/assets/explorer/stability.png)

See [`app/web/README.md`](app/web/README.md) for details on the web pages and tests, and [`app/desktop/README.md`](app/desktop/README.md) for the desktop application.

### CLI

`sigmatau` packages the library into a single compiled binary that requires no Julia installation and starts in tens of milliseconds, making it practical for shell scripts and automated pipelines:

```bash
sigmatau check clock.dat                                # samples, gaps, outliers, drift
sigmatau analyze clock.dat --devs adev,mdev,tdev        # a table; CSV in a pipe
sigmatau analyze clock.dat --format json --out result.json
sigmatau report clock.dat --out clock.html              # one HTML file
```

Run `sigmatau help` to inspect additional subcommands for spectra, dynamic stability, drift models, holdover tests, two-channel measurements, time scales, model-predicted deviations, and live instrument readings. Build instructions are in [`cli/README.md`](cli/README.md).

### Python

The `sigmatau` Python wrapper exposes the same function names and parameters by calling into Julia directly (see [`python/README.md`](python/README.md) for installation and setup):

```python
import sigmatau as st

p = st.read_data("clock.csv")
r = st.adev(p)
r.tau, r.dev, r.ci_lower, r.ci_upper, r.noise_type
```

## Validation

The test suite cross-checks deviations, equivalent degrees of freedom, confidence intervals, spectra, and drift fits against `allantools`, `AllanDeviations.jl`, `scipy`, and Stable32 reference files across power-law noise types from white PM to random-run FM. It also reproduces the published test values from NIST SP1065 and verifies each estimator against a direct evaluation of its defining sum.

See [Validation](https://ianlap.github.io/SigmaTau.jl/dev/explanation/validation/) for the methodology and the [cross-check report](https://ianlap.github.io/SigmaTau.jl/dev/explanation/crosscheck/) for every comparison and tolerance. When SigmaTau.jl differs from or extends a published reference, the difference and its rationale are documented on the corresponding page. [Related software](https://ianlap.github.io/SigmaTau.jl/dev/explanation/related/) summarizes how the external tools compare.

## Speed

The [`bench/`](bench/README.md) suite benchmarks the core estimator kernels against `allantools` and `AllanDeviations.jl` on identical sample records. On a 25,000-sample record using 12 threads (measured on SigmaTau.jl v0.5.0), the standalone kernels for ADEV, MDEV, HDEV, and TDEV ran 12 to 27 times faster than `allantools`, TOTDEV ran 71 times faster, and MTOTDEV and HTOTDEV ran roughly 4,000 times faster (26 ms compared to 108 s).

By default, SigmaTau.jl also performs noise identification and computes confidence intervals, whereas `allantools` computes only the deviation. Including that extra work reduced the speedup on those first five estimators to a factor of 2 to 10 in v0.5.0, and because noise identification performs additional computation in newer releases, the default call for those five estimators now takes about twice as long. The benchmark page gives the hardware details, methodology, and full timing tables.

## Documentation

The [documentation](https://ianlap.github.io/SigmaTau.jl/dev/) includes tutorials, how-to guides, the Explorer manual, background explanations of the underlying methods, and an API reference for every exported function. Good starting points include:

- [Getting started](https://ianlap.github.io/SigmaTau.jl/dev/getting_started/): go from raw samples to a stability plot.
- [Choosing an estimator](https://ianlap.github.io/SigmaTau.jl/dev/guide/choosing/): match the measurement question to the right statistic.
- [Coming from Stable32](https://ianlap.github.io/SigmaTau.jl/dev/guide/from_stable32/) and [Coming from allantools](https://ianlap.github.io/SigmaTau.jl/dev/guide/from_allantools/): map familiar workflows and conventions to SigmaTau.jl.

## Contributing

[`CONTRIBUTING.md`](CONTRIBUTING.md) outlines the requirements for contributions and explains how to run the test suite and build the documentation locally. Run the package tests with:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

## Citing and license

To cite SigmaTau.jl, use the metadata in [`CITATION.cff`](CITATION.cff) (shown under *Cite this repository* on GitHub). The estimator definitions follow the NIST handbook of frequency stability analysis (SP1065) and IEEE Std 1139-2022, while the confidence intervals use the equivalent degrees of freedom from Greenhall and Riley (2003). See the [bibliography](https://ianlap.github.io/SigmaTau.jl/dev/bibliography/) for the full list of references.

SigmaTau.jl is released under the [MIT license](LICENSE).
