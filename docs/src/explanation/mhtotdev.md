# MHTOTDEV bias and EDF

The modified Hadamard total deviation, [`mhtotdev`](@ref), is the total
form of the modified Hadamard deviation constructed in this package.
[Vernotte and Howe (2000)](@cite vernotte-2000-total-structure) outline a
total form of the same third-difference variance, removing a linear trend
from each subsequence and a quadratic from the whole record, without
giving a bias factor or EDF.

Since no published table covers the estimator defined here, its bias
factor and EDF are derived on this page directly from the
definition. The computation of the bias is in
[`tools/mhtot_models.jl`](https://github.com/ianlap/SigmaTau.jl/blob/main/tools/mhtot_models.jl),
uses no random numbers, and runs in about five minutes.

## The statistic

For each window of ``4m`` phase samples the estimator

1. removes the least-squares quadratic of the window,
2. extends the window at both ends by even reflection, to ``12m`` samples,
3. averages the squared third difference of ``m``-sample phase means over
   the ``8m + 1`` positions of the extension.

The variance is the mean over the ``N - 4m + 1`` windows, divided by
``6τ^2``.

The third difference annihilates any phase polynomial of degree 2, and the
quadratic removed in step 1 is that polynomial. The estimate is therefore
insensitive to frequency offset and linear frequency drift, and it
converges for every noise type down to random-run FM, matching the Hadamard
and modified Hadamard deviations. Its parent estimator, used for
comparison, is the modified Hadamard variance (the square of
[`mhdev`](@ref)) at the same averaging factor.

## Method

Each step is linear in the phase. The statistic of one window is a
quadratic form in its samples, and that of the record is
``x^\mathsf{T}\bar{Q}x``, with ``\bar{Q}`` the mean of the window forms.
For Gaussian noise whose phase has covariance ``Σ``,

```math
E = \operatorname{tr}(\bar{Q}Σ), \qquad
ν = \frac{2E^2}{\mathrm{Var}}
  = \frac{\operatorname{tr}(\bar{Q}Σ)^2}{\operatorname{tr}\big((\bar{Q}Σ)^2\big)} ,
```

with the EDF as defined by
[Greenhall and Riley (2003), Eq. (1)](@cite greenhall-2003-edf-stability).
Because ``\bar{Q}`` annihilates quadratics, any valid covariance of the
samples gives the same value, for every noise type down to random-run FM.
The tool takes ``Σ = F F^\mathsf{T}``, where ``F`` is the response to white
noise: the identity for white PM, the half-order filter of
[Kasdin and Walter (1992)](@cite kasdin-1992-discrete-simulation) for
flicker PM, and one cumulative sum for each step of 2 down in ``α``.

The tool builds its matrices directly from the definition and does not call
the package. In the reverse direction, the test suite extracts the
quadratic form from the package kernel and verifies the models against its
exact moments. Applied to the modified Hadamard variance itself, the same
computation reproduces the EDF of the Greenhall and Riley algorithm within
0.3 % on the four noise types with even ``α``, and within 0.7 % on the
flicker types, where the algorithm assumes the other flicker model.

## Bias

The bias factor ``B = E[\text{MHTOTVAR}]/E[\text{MHVAR}]`` depends on the
averaging factor and on the noise type. It does not depend on the record
length or on ``τ/T``.

| Noise | ``m = 2`` | 3 | 4 | 8 | 16 | 64 | 256 | used from ``m = 16`` |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| White PM | 0.9000 | 0.8584 | 0.9013 | 0.9011 | 0.9007 | 0.9002 | 0.9000 | 0.9000 |
| Flicker PM | 0.8475 | 0.8233 | 0.8340 | 0.8269 | 0.8239 | 0.8221 | 0.8218 | 0.8218 |
| White FM | 0.8281 | 0.8059 | 0.8064 | 0.7972 | 0.7938 | 0.7921 | 0.7917 | 0.7917 |
| Flicker FM | 0.8052 | 0.7948 | 0.7927 | 0.7869 | 0.7846 | 0.7831 | 0.7828 | 0.7828 |
| Random-walk FM | 0.8009 | 0.7964 | 0.7946 | 0.7903 | 0.7883 | 0.7870 | 0.7867 | 0.7867 |
| Flicker-walk FM | 0.8025 | 0.8063 | 0.8057 | 0.8028 | 0.8011 | 0.7999 | 0.7996 | 0.7996 |
| Random-run FM | 0.8145 | 0.8239 | 0.8243 | 0.8223 | 0.8209 | 0.8199 | 0.8196 | 0.8196 |

The estimator reads low on every noise type by 10 to 22 % in variance
because the quadratic removed from each window removes part of the
window's variance. [`bias_correction`](@ref) returns the exact value at
each ``m`` from 2 to 15 and the constant from the last column starting at
``m = 16``, where the two differ by less than 0.3 %.

White PM dips at odd ``m``, reaching 0.858 at ``m = 3``. The flicker rows
are the mean of the two flicker models from
[Total estimators on PM noise](total_pm.md), which lie within 1.3 % of the
mean at ``m = 2``.

At ``m = 1`` the window has four samples, and the quadratic leaves one
degree of freedom. The variance is then 124/225 of the modified Hadamard
variance term for term, on any record.

## EDF

The estimate is the mean of one quadratic form over ``M = N - 4m + 1``
windows, so its EDF is a sum over the lag between windows
([EDF of the total estimators and Thêo1](@ref)). With ``p = M/m`` it is, for
long windows,

```math
ν = \frac{p}{a_0 - a_1/p}, \qquad p ≥ 4 ,
```

| Noise | ``a_0`` | ``a_1`` |
|:---|---:|---:|
| White PM | 0.6412 | 0.6614 |
| Flicker PM | 0.9647 | 0.9330 |
| White FM | 1.0792 | 0.9869 |
| Flicker FM | 1.1295 | 0.9754 |
| Random-walk FM | 1.1629 | 0.9453 |
| Flicker-walk FM | 1.2136 | 0.8925 |
| Random-run FM | 1.5295 | 0.8625 |

Below ``p = 4``, where all windows overlap, the EDF falls more slowly
than this form, toward the value for a single window. A polynomial in
``(M - 1/M)/4m`` describes this part.

At ``τ = T/4``, the longest averaging time, only one window remains, so the
modified Hadamard variance has one degree of freedom. The modified Hadamard
total variance has 4.0 on white PM, 2.7 on flicker PM, 2.2 on white FM, 1.9
on flicker FM, 1.6 on random-walk FM, 1.4 on flicker-walk FM, and 1.2 on
random-run FM.

At ``m = 1``, the EDF is that of [`mhdev`](@ref).

## Degrees of freedom gained

The exact EDF of the modified Hadamard total variance over that of the
modified Hadamard variance at the same ``τ``, for a record of 1024 points:

| Noise | ``m = 16`` | ``T/16`` | ``T/8`` | ``T/4`` |
|:---|---:|---:|---:|---:|
| White PM | 1.38 | 1.41 | 1.50 | 4.0 |
| Flicker PM | 1.19 | 1.21 | 1.27 | 2.7 |
| White FM | 1.10 | 1.12 | 1.17 | 2.2 |
| Flicker FM | 1.05 | 1.06 | 1.10 | 1.9 |
| Random-walk FM | 1.01 | 1.02 | 1.06 | 1.6 |
| Flicker-walk FM | 0.99 | 1.00 | 1.03 | 1.4 |
| Random-run FM | 0.98 | 0.98 | 1.00 | 1.2 |

The extension gains the most degrees of freedom on PM noise and in the
last octave. On random-walk FM and redder noise below ``T/8``, it
provides no precision gain. In that regime, the advantage of the estimator
is its insensitivity to drift within each window.

## Accuracy in simulation

In simulation (1024 points, 2000 records per noise type) with the noise
type stated, the corrected variance averages within 2 % of the modified
Hadamard variance up to ``τ = T/8`` and within 4 % at ``T/4``, on all
seven noise types, and the 68.3 % interval holds the true value in 66 to
75 % of records ([Bias correction](bias.md),
[Confidence intervals](confidence.md)).
