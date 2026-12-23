# Spectra and noise models

## Spectra

``S_y(f)``, the spectrum of the fractional frequency, is a one-sided Welch
estimate. ``S_x(f)`` of the time fluctuations and the phase noise ``ℒ(f)``
of a carrier are derived from it, through the response of the first
difference that takes phase to frequency. Each is returned as a
[`SpectralResult`](@ref). [Conventions](../explanation/conventions.md#Spectra)
gives their units and the relations between them, and
[Plotting and tables](../guide/plotting.md#Spectra) shows how to plot them.

```@docs
psd_y
psd_x
ssb_phase_noise
integrated_jitter
```

### Welch normalization

The estimate is the one-sided PSD of fractional frequency
([IEEE Std 1139-2022, Eq. (A.8)](@cite ieee1139-2022-definitions)).
The record is cut into ``K`` overlapping segments of ``L`` samples. Each
segment has its mean removed and is multiplied by the taper ``w``, and the
squared magnitudes of the segments' discrete Fourier transforms ``Y^{(j)}``
are averaged:

```math
\hat S_y(f_k) = \frac{2τ_0}{K \sum_{i=1}^{L} w_i^2} \sum_{j=1}^{K} \left| Y^{(j)}_k \right|^2,
\qquad f_k = \frac{k}{Lτ_0}, \quad k = 0, \ldots, \lfloor L/2 \rfloor .
```

The factor 2 folds the negative frequencies into the one-sided density. It
is left out at ``f = 0`` and, for even ``L``, at the Nyquist frequency
``1/(2τ_0)``. With this scaling the density summed over the bins, times the
bin width ``1/(Lτ_0)``, approximates the variance of ``y``.

The mean removed from a segment is the one weighted by the taper,
``\sum_i w_i y_i / \sum_i w_i``. The estimate is then zero at ``f = 0``,
and a frequency offset leaves no trace in it. Segments and scaling are
those of `scipy.signal.welch` with `scaling="density"`, whose
`detrend="constant"` removes the plain mean instead. With the Hann and
Hamming tapers the two estimates differ at ``f = 0`` and in the first bin,
``1/(Lτ_0)``, and are equal from the second bin on, where the validation
suite compares them.

!!! note "Lowest bins, tapers and drift"
    The taper spreads each frequency over its neighbors, and the first bin
    shares the main lobe of the taper with the mean that was removed. In
    simulation with the Hann taper it reads between 0.56 times the spectrum,
    on flicker FM, and 1.08 times, on white PM, at any segment length, and
    should be disregarded. From the second bin on, the expected value of the
    Hann estimate is the spectrum itself on flicker PM and white FM. It is
    8 % high at the second bin and 4 % at the third on white PM, 11 % and
    4 % on flicker FM, and on random-walk FM 48 %, 15 %, and 7 % high at the
    second to fourth bins and within 2 % from the eighth.

    The side lobes of the Hamming and rectangular tapers fall slowly, and
    they carry the top of a PM spectrum down into the lowest bins, the more
    so the longer the segment. With ``L = 1024`` on white PM the Hamming
    estimate is 28 % high at the second bin and 7 % at the fourth, and the
    rectangular one is high by 20 % or more up to the 16th bin. The
    rectangular taper is also a factor of 2 high at every bin on
    random-walk FM.

    Linear frequency drift is not removed automatically, so it raises the
    lowest bins. Remove it first with [`detrend`](@ref), using
    `method=:quadratic` for a phase record or `:linear` for a frequency
    record.

## Deviation of a measured spectrum

[`spectrum_sigma`](@ref) converts a table of ``ℒ(f)``, ``S_φ(f)``,
``S_x(f)``, or ``S_y(f)`` to the Allan, modified Allan, Hadamard, or
modified Hadamard deviation by integrating over the band of the table.
[Power-law noise](../explanation/noise.md#A-measured-spectrum) provides
a worked example and explains the effect of measurement bandwidth.
Converting back from a time-domain deviation to a spectrum is possible
only through the [power-law model](#Power-law-model) described below.

```@docs
spectrum_sigma
```

## Power-law model

The model ``S_y(f) = \sum_α h_α f^α`` links the spectra and the
deviations. [`powerlaw_fit`](@ref) fits the ``h_α`` to the deviation of a
record or to a spectrum, and [`powerlaw_sigma`](@ref) and
[`powerlaw_psd`](@ref) give the deviation and the spectra of a model.
[Power-law noise](../explanation/noise.md) has the conversions.

The input spectrum can be a discrete table of points, such as phase-noise
specifications from a datasheet:

```@example spectra
using SigmaTau

# ℒ(f) in dBc/Hz of a 10 MHz oscillator, at offsets from 1 Hz to 10 kHz
f = powerlaw_fit([1, 10, 100, 1e3, 1e4], [-100, -130, -150, -158, -160];
                 quantity = :L, f_carrier = 10e6)
```

The Allan deviation that this model gives at 1 ms, 10 ms and 0.1 s, in a
record sampled every millisecond:

```@example spectra
powerlaw_sigma(f, [0.001, 0.01, 0.1]; tau0 = 1e-3)
```

Because the table provides no data below 1 Hz, which governs stability at
averaging times of 1 s and longer, [`powerlaw_sigma`](@ref) is evaluated
only across the averaging times supported by the table's frequency band. By
contrast, [`spectrum_sigma`](@ref) integrates the table directly without
fitting a model and bounds the potential contribution from out-of-band
noise.

```@docs
powerlaw_fit
PowerLawFit
powerlaw_sigma
powerlaw_psd
```

## A model built by hand

[`noise_fit`](@ref) builds the model one noise type at a time. Each
component has the slope of its noise type and is fitted over a chosen
range of the ``τ`` grid to the residual left by the other components. Use
it when the active noise types and their ``τ`` ranges are known, or when
[`powerlaw_fit`](@ref) assigns a component to a local bump in the curve.

```@example spectra
using Random

# white PM, white FM and random-walk FM
p = noise_gen(PhaseData, 8192, 1.0; rng = Xoshiro(5),
              sigma1 = Dict(2 => 2e-12, 0 => 1e-12, -2 => 3e-14))
m = noise_fit(mhdev(p))
add_component!(m, :WPM, 1:2)       # white PM, fitted at the first two τ
add_component!(m, :WFM, 5:8)
```

[`noise_residual`](@ref) returns the variance that the model leaves at
each ``τ``, and [`undo!`](@ref) takes the last component back.

```@docs
noise_fit
NoiseFit
add_component!
undo!
noise_residual
```

## Clock model

[`clock_model`](@ref) turns a power-law model into the
[`ClockModel`](@ref) on which the [Kalman filter](kalman.md) and the
[time scales](ensemble.md) run. White, random-walk, and random-run FM drive
the phase, the frequency, and the drift, and PM noise becomes the variance
of a reading. Flicker FM and flicker PM each become a set of Markov
states. With `flicker = false`, flicker states are omitted, so the model
leaves out flicker FM noise and captures less total noise than the fit.
[The clock model](../explanation/clock_model.md) derives this state-space
mapping and quantifies the impact of the flicker states.

```@example spectra
clock_model(m)
```

```@docs
ClockModel
clock_model
state_transition
process_noise
```

## Cross-spectra

[`cross_psd_y`](@ref) and [`cross_psd_x`](@ref) average the cross-spectrum
of two simultaneous records that share a device and nothing else, so that
the noise of the two channels averages toward zero.
[Two-channel measurements](../guide/cross.md) explains when this method
applies and which noise sources it cannot cancel. [`cross_adev`](@ref) is
its counterpart in the time domain.

```@docs
cross_psd_y
cross_psd_x
CrossSpectralResult
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> h = Dict(:WFM => 2e-24, :RWFM => 1e-30);

julia> print(round.(powerlaw_sigma(h, [1.0, 100.0, 1e4]; tau0=1.0); sigdigits=4))
[1.0e-12, 1.032e-13, 2.567e-13]

julia> L = powerlaw_psd(Dict(:WFM => 2e-24), [1.0, 10.0, 100.0]; quantity=:L, f_carrier=10e6);

julia> print(round.(L; digits=2))
[-100.0, -120.0, -140.0]
```

```jldoctest
julia> using SigmaTau

julia> y = FrequencyData([sinpi(k / 4) for k in 0:1023], 1.0);

julia> s = psd_y(y);

julia> (s.nperseg, s.noverlap, length(s.freq))
(256, 128, 129)

julia> sum(s.psd) * (s.freq[2] - s.freq[1]) ≈ 0.5
true

julia> s.freq[argmax(s.psd)]
0.125
```

```jldoctest
julia> using SigmaTau

julia> j = integrated_jitter([1e3, 1e4, 1e5], [-100.0, -110.0, -120.0]; f_carrier=10e6);

julia> r4(v) = round(v; sigdigits=4);

julia> r4(j.phase), r4(j.time * 1e12), r4(j.residual_fm)
(0.0009597, 15.27, 31.62)

julia> r = spectrum_sigma([0.01, 1e5], [-40.0, -180.0], [0.01, 1.0, 100.0]; f_carrier=10e6);

julia> print(round.(r.dev; sigdigits=4))
[9.999e-11, 1.0e-11, 3.799e-13]

julia> print(round.(r.below; sigdigits=2))
[1.3e-11, 1.3e-5, 5.9]
```

```jldoctest
julia> using SigmaTau

julia> m = ClockModel(; tau0 = 1.0, q1 = 1e-24, q3 = 1e-40);

julia> state_transition(m, 10.0)
3×3 Matrix{Float64}:
 1.0  10.0  50.0
 0.0   1.0  10.0
 0.0   0.0   1.0

julia> h = Dict(2 => 8π^2 * 1e-22, 0 => 2e-24, -2 => 1e-30 / 2π^2);

julia> m = clock_model(h; tau0 = 1.0);

julia> (m.R, m.q1, m.q2) .≈ (1e-22, 1e-24, 1e-30)
(true, true, true)
```
