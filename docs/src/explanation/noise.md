# Power-law noise

The random part of a clock's instability is modeled as a sum of power laws
in the spectrum of its fractional frequency
([SP1065 §3.2](@cite riley-2008-sp1065);
[IEEE Std 1139-2022, Annex B](@cite ieee1139-2022-definitions)):

```math
S_y(f) = \sum_α h_α f^α .
```

Each term corresponds to a noise type with a characteristic slope on a
log-log stability plot. That slope identifies the noise type, which
determines every confidence interval and bias factor in the package.

## The noise types

| Label | Noise | ``α`` | ADEV, HDEV | MDEV, MHDEV | TDEV, HTDEV |
|:---|:---|---:|:---|:---|:---|
| `:WPM` | white PM | 2 | ``τ^{-1}`` | ``τ^{-3/2}`` | ``τ^{-1/2}`` |
| `:FPM` | flicker PM | 1 | ``τ^{-1}``, nearly | ``τ^{-1}`` | ``τ^{0}`` |
| `:WFM` | white FM | 0 | ``τ^{-1/2}`` | ``τ^{-1/2}`` | ``τ^{1/2}`` |
| `:FFM` | flicker FM | −1 | ``τ^{0}`` | ``τ^{0}`` | ``τ^{1}`` |
| `:RWFM` | random-walk FM | −2 | ``τ^{1/2}`` | ``τ^{1/2}`` | ``τ^{3/2}`` |
| `:FWFM` | flicker-walk FM | −3 | ``τ^{1}``, HDEV only | ``τ^{1}``, MHDEV only | ``τ^{2}``, HTDEV only |
| `:RRFM` | random-run FM | −4 | ``τ^{3/2}``, HDEV only | ``τ^{3/2}``, MHDEV only | ``τ^{5/2}``, HTDEV only |

The columns give the slope of each deviation on log-log axes. Under the
Allan deviation, both phase noises follow ``τ^{-1}`` (flicker PM with a
logarithmic factor), whereas the modified deviations separate them
([SP1065 §5.1](@cite riley-2008-sp1065)).

The Allan variances do not converge for the last two rows because their
second difference leaves ``α = -3`` and ``α = -4`` divergent; the third
difference of the Hadamard family converges for both
([SP1065 §3.4](@cite riley-2008-sp1065)). The total and Thêo estimators
follow the slope of the deviation they extend.

A linear frequency drift ``D``, in fractional frequency per second, is not
noise. Its phase ``Dt^2/2`` has the second difference ``Dτ^2``, which adds
``D^2τ^2/2`` to the Allan variance: the deviation rises as ``τ^{1}`` at
long averaging times ([SP1065 §5.2](@cite riley-2008-sp1065)). The third
difference is zero, and the drift adds nothing to the Hadamard family.

```@example noise
using SigmaTau, Plots, Random

names = ["white PM", "flicker PM", "white FM", "flicker FM", "random-walk FM"]
plt = plot(layout = (1, 2), size = (760, 330), legend = :bottomleft)
for (k, α) in enumerate(2:-1:-2)
    p = noise_gen(PhaseData, 16384, 1.0; sigma1 = Dict(α => 1e-12), rng = Xoshiro(α + 3))
    plot!(plt, adev(p; ci = false); subplot = 1, label = names[k], title = "ADEV")
    plot!(plt, mdev(p; ci = false); subplot = 2, label = "", title = "MDEV")
end
plt
```

Each record has ``σ_y(τ_0) = 10^{-12}``. White PM and flicker PM overlap on
the left plot (`ADEV`) and separate on the right plot (`MDEV`).

## From a spectrum to a deviation

A term ``h_α f^α`` contributes a known variance to each estimator. For the
Allan variance ([SP1065 §7.1, Eq. (67)](@cite riley-2008-sp1065);
[IEEE Std 1139-2022, Table B.2](@cite ieee1139-2022-definitions)):

| Noise | ``σ_y^2(τ)`` |
|:---|:---|
| white PM | ``3 f_h h_2 / (4π^2 τ^2)`` |
| flicker PM | ``[1.038 + 3\ln(2π f_h τ)]\, h_1 / (4π^2 τ^2)`` |
| white FM | ``h_0 / (2τ)`` |
| flicker FM | ``2\ln 2 \; h_{-1}`` |
| random-walk FM | ``(2π^2/3)\, h_{-2}\, τ`` |

The two PM terms depend on the measurement bandwidth ``f_h``.

These formulas describe a continuous signal observed through a sharp low-pass
filter. A discrete record is a sampled signal whose spectrum folds at the
Nyquist frequency ``1/(2τ_0)``, so the discrete and continuous variances
differ at the shortest averaging times. [`powerlaw_sigma`](@ref) integrates
the sampled-record spectrum through the transfer function of the estimator
for ADEV, MDEV, HDEV, and MHDEV, making it exact from ``τ_0``.

In variance at ``τ_0``, the sampled record lies 44 % above the continuous
form on flicker FM and 50 % above on random-walk FM, with both agreeing
within 1 % from ``16τ_0`` onward. On flicker PM it is 19 % above at
``τ_0`` and 4 % above at ``64τ_0``. The white PM and white FM formulas
hold at every ``τ``.

```@example noise
h = Dict(:WFM => 2e-24, :RWFM => 1e-30)        # S_y(f) = 2e-24 + 1e-30 f⁻²
round.(powerlaw_sigma(h, [1.0, 100.0, 1e4]; tau0 = 1.0); sigdigits = 4)
```

[`powerlaw_psd`](@ref) gives the same model as ``S_y(f)``, ``S_x(f)``,
``S_φ(f)``, or ``ℒ(f)``, and [`powerlaw_fit`](@ref) goes the other way,
from a measured deviation or spectrum to the ``h_α``.

!!! note "Hadamard conversions"
    Table B.2 of IEEE Std 1139-2022 also has a column for the Hadamard
    variance. Its entries are two thirds of what the variance of the
    standard's own Eq. (A.31) gives, for example ``h_0/(3τ)`` on white FM
    where the definition gives ``h_0/(2τ)``. The package follows the
    definition, as [SP1065 §5.2.8](@cite riley-2008-sp1065) does.

!!! note "The flicker PM term in print"
    Eq. (67) of SP1065 prints the flicker PM term over ``2π^2τ^2``. The
    integral gives ``4π^2τ^2``, as in the table above and in Table B.2 of
    the IEEE standard.

### Sampled-record transfer functions

The model is taken as the spectrum of a sampled record,
``h_α (\sin(πfτ_0)/(πτ_0))^α`` up to the Nyquist frequency
``f_h = 1/(2τ_0)``. That is the spectrum [`noise_gen`](@ref) produces, and
it is ``h_α f^α`` well below ``f_h``. It is integrated through the transfer
function of the estimator at ``τ = mτ_0``:

```math
σ^2(τ) = \int_0^{f_h} S_y(f)\,\lvert H_m(f) \rvert^2\,df .
```

| `deviation` | ``\lvert H_m(f) \rvert^2``, with ``θ = πfτ_0`` |
|:------------|:-------------------------------------------------|
| `:adev`     | ``2\sin^4(mθ)/(m^2\sin^2θ)``                     |
| `:mdev`     | ``2\sin^6(mθ)/(m^4\sin^4θ)``                     |
| `:hdev`     | ``(8/3)\sin^6(mθ)/(m^2\sin^2θ)``                 |
| `:mhdev`    | ``(8/3)\sin^8(mθ)/(m^4\sin^4θ)``                 |

## A measured spectrum

A spectrum that is not a sum of power laws, such as the ``ℒ(f)`` curve of
a phase-noise analyzer, is converted by the integral that the forms above
come from ([SP1065 §7, Eqs. (63) to (66)](@cite riley-2008-sp1065)):

```math
σ^2(τ) = \int_{f_1}^{f_h} S_y(f)\,\lvert H_τ(f) \rvert^2\,df .
```

``\lvert H_τ(f) \rvert^2`` is the transfer function of the estimator.
With ``u = πfτ`` it is ``2\sin^4 u/u^2`` for the Allan variance and
``(8/3)\sin^6 u/u^2`` for the Hadamard variance.

The modified variances have ``2\sin^6 u/u^4`` and ``(8/3)\sin^8 u/u^4`` in
the limit of a sample interval far below ``τ``. [`spectrum_sigma`](@ref)
evaluates the integral over the points of a table, with the spectrum between
neighboring points modeled as a power law:

```@example noise
f = [1, 10, 100, 1e3, 1e4, 1e5]              # offset from a 10 MHz carrier, Hz
L = [-100, -130, -150, -160, -165, -165]     # ℒ(f), dBc/Hz
s = spectrum_sigma(f, L, [1e-3, 1e-2, 1e-1]; f_carrier = 10e6)
round.(s.dev; sigdigits = 4)
```

Because the table contains no data below 1 Hz or above 100 kHz, the
result is the Allan deviation of the noise within that band. Two result
fields estimate the contribution outside the band by extending the spectrum
along the slope of its outermost decade and reporting the extra variance as
a fraction of the in-band variance:

```@example noise
round.(s.below; sigdigits = 2), s.above
```

At 0.1 s, the noise below 1 Hz would add 6 % in variance, and below that
the table does not extend low enough to resolve the lower tail. The `above`
field is infinite at every ``τ``, because the spectrum ends flat (white PM)
and the Allan deviation of white PM grows without bound with bandwidth
``f_h``, as the table in the previous section shows.

The result therefore applies specifically to a measurement whose bandwidth
is 100 kHz. Use the `band` keyword to select another bandwidth inside the
table, or use a modified deviation, which converges:

```@example noise
m = spectrum_sigma(f, L, [1e-3, 1e-2, 1e-1]; f_carrier = 10e6, deviation = :mdev)
round.(m.above; sigdigits = 2)
```

On one power law ``h_α f^α`` over all frequencies the integral is
``K\,h_α\,τ^{-α-1}``, with these values of ``K``:

| Noise | MDEV | HDEV | MHDEV |
|:---|:---|:---|:---|
| white PM | ``3/(8π^2)`` | ``f_h`` | ``5/(12π^2)`` |
| flicker PM | ``(24\ln 2 - 9\ln 3)/(8π^2)`` | ``f_h`` | ``(6\ln 2 - 3\ln 3)/π^2`` |
| white FM | ``1/4`` | ``1/2`` | ``2/9`` |
| flicker FM | ``(27\ln 3 - 32\ln 2)/8`` | ``(8\ln 2 - 3\ln 3)/2`` | ``(27\ln 3 - 40\ln 2)/3`` |
| random-walk FM | ``11π^2/20`` | ``π^2/3`` | ``2π^2/9`` |
| flicker-walk FM | | ``π^2(27\ln 3 - 32\ln 2)/6`` | ``π^2(832\ln 2 - 486\ln 3)/45`` |
| random-run FM | | ``11π^4/15`` | ``604π^4/945`` |

``f_h`` marks the two cases that depend on the bandwidth, and an empty
cell indicates an integral that does not converge. The MDEV column is the
limit of the ratios to the Allan variance in
[Sullivan et al. (1990)](@cite sullivan-1990-tn1337), §A.6, Table 2. The
test suite holds [`spectrum_sigma`](@ref) to every entry, and to the
Allan forms of the last section, within ``10^{-10}``.

These are the deviations of a continuous signal. A sampled record with
the same spectrum up to ``f_h = 1/(2τ_0)`` has a modified variance up to
3 times the limit at ``τ_0``, at most 2.4 % above it at ``8τ_0``, and
0.7 % above at ``16τ_0``. In simulation with white PM, white FM, and
flicker FM combined in 40 records of ``2^{17}`` samples, the four
deviations from `spectrum_sigma` on the Welch spectrum (with the
below-band continuation added) agree with the record deviations within 1 %
from ``8τ_0`` to ``512τ_0``.

!!! note "The Hadamard transfer function in print"
    Table 15 of SP1065 prints the transfer function of the Hadamard
    variance as ``2^4 \sin^6 u/u^2``. That is six times the function
    above, which is the one of the variance of
    [SP1065 §5.2.8](@cite riley-2008-sp1065) with its factor 1/6.

## From a deviation to a spectrum

The way back has no general form. Because two different spectra can have
the same Allan variance at every ``τ``
([Greenhall 1998](@cite greenhall-1998-spectral-ambiguity)), a curve
``σ_y(τ)`` does not uniquely determine ``S_y(f)``.

The conversion is therefore made through a model: [`powerlaw_fit`](@ref)
fits the ``h_α`` to a measured deviation, and [`powerlaw_psd`](@ref) gives
their ``S_y(f)``, ``S_x(f)``, ``S_φ(f)``, or ``ℒ(f)``. It returns the
spectrum of the fitted power laws without narrowband features, such as a
spur or a servo bump, that the deviation averages over.

```@example noise
fit = powerlaw_fit(adev(noise_gen(PhaseData, 8192, 1.0; rng = Xoshiro(3),
                                  sigma1 = Dict(:WFM => 1e-12, :RWFM => 3e-14))))
round.(powerlaw_psd(fit, [1e-3, 1e-2, 0.1]; quantity = :L, f_carrier = 10e6);
       digits = 1)
```

## Simulated noise

[`noise_gen`](@ref) draws each component as white Gaussian noise through the
fractional differencing filter ``(1 - z^{-1})^{α/2}`` of
[Kasdin and Walter (1992)](@cite kasdin-1992-discrete-simulation). A
component asked for by its coefficient ``h_α`` has the spectrum

```math
S_y(f) = h_α \left(\frac{\sin πfτ_0}{πτ_0}\right)^{α},
```

which is ``h_α f^α`` well below the Nyquist frequency. For ``α ≤ -1`` the
process is not stationary and the spectrum is that of its differences. The
test suite averages the Welch spectrum of 40 records for each ``α`` from 2
to −4 and holds its mean ratio to this formula, across the band, within
3 %.

A component can also be asked for by its Allan deviation at ``τ_0``, which
is how most examples in this documentation are built:

```@example noise
p = noise_gen(PhaseData, 4096, 1.0; sigma1 = Dict(:WFM => 1e-12, :RWFM => 3e-14),
              rng = Xoshiro(1))
adev(p, [1, 16, 256])
```

## Fitting a model to a record

Two functions decompose a measured curve into power laws.
[`powerlaw_fit`](@ref) returns the calibrated ``h_α`` by nonnegative least
squares from a deviation or from a spectrum, and
[`noise_id_nnls`](@ref) names the noise types present. [`noise_fit`](@ref)
builds the same model manually, one noise type over one range of ``τ`` at a
time, for records where an automated fit performs poorly.

```@example noise
f = powerlaw_fit(p; alphas = [0, -2])
```

### Fitting a deviation curve

The deviation of `data`, a `PhaseData` or `FrequencyData` record that may
have gaps, is computed without bias correction on the octave grid, or at
`m_values`. Each component enters with the variance it has in that
estimator on a record sampled at ``τ_0`` (see [`powerlaw_sigma`](@ref)).
That response is exact from ``m = 1``, so every point is fitted, and it
separates white PM from flicker PM even under ADEV, where both fall close
to ``τ^{-2}``.

A point is weighted by ``ν/(2σ^4)``, the inverse variance of a
``χ^2``-distributed estimate, with ``σ^2`` from the model and the EDF ``ν``
from the point's dominant component and its number of terms. An averaging
time at which gaps cost terms therefore counts for less.

### Fitting a spectrum

The spectrum is a result of [`psd_y`](@ref), [`psd_x`](@ref), or
[`ssb_phase_noise`](@ref), or raw points `f`, `S` such as the phase-noise
table of a data sheet. A Welch estimate is fitted with the spectrum of a
sampled record, ``h_α (\sin(πfτ_0)/(πτ_0))^α``, whereas raw points are
fitted with ``h_α f^α``. Every point has the same fractional weight, and a
point at ``f = 0`` is left out.

!!! note "Reading the result"
    A coefficient cannot be negative, so a component absent from the record
    comes out small and positive at the expense of its neighbors. In
    simulation (white PM, white FM, and random-walk FM, 65 536 samples) the
    components present were recovered about 2 % low with a scatter of 2 to
    3 %, except ``h_{-2}``, which rests on the few longest averaging times
    and scattered by 20 %. Compare `fit` with `y` before trusting a small
    coefficient.
