# Holdover

The Holdover page evaluates on the recorded data how far a clock drifts in time error once its reference is lost. A least-squares line fitted across a training stretch of phase estimates the clock's frequency, the clock is projected forward from the end of that stretch at that frequency, and the holdover error after time ``τ`` is the measured phase minus the predicted phase. Sliding the training stretch across the record one sample at a time generates many trials for each holdover time, matching [`holdover`](@ref) ([Holdover](../reference/holdover.md)).

[![The Holdover page](../assets/explorer/holdover.png)](../assets/explorer/holdover.png)

## Settings

The settings sit in a toolbar above the plot.

| Setting | Effect |
|:--------|:-------|
| **Train on** | Sets the training stretch to **1/8**, **1/4**, or **1/2** of the record, or to **2τ** (twice each holdover time; **3τ** when **+ drift** is selected). The side card shows the resulting duration |
| **Fit** or **Kalman** | Selects either a least-squares polynomial fit or a Kalman filter ([below](@ref explorer-holdover-kalman)) as the predictor |
| **Frequency** or **+ drift** | Chooses whether the predictor learns frequency alone (a line) or both frequency and frequency drift (a parabola) |
| **From last reading** | When on, projections start from the final phase reading of the training stretch; when off, they start from the fitted value there, which averages down white PM but introduces fit residual offset under random-walk FM |
| **Limit** | Sets a time error threshold in seconds (such as `1e-6`) to compute time within limit; leave empty for no limit |
| **Trials** | Selects **68.3 %**, **90 %**, **95 %**, or **99 %** as the fraction of trials bounded by the dashed quantile curve |

The evaluated holdover times are octave multiples of the sample interval up to the training stretch duration and no longer than half the remaining record after the stretch. With **2τ** or **3τ**, holdover times extend as far as leaves half the record available for trials.

The Holdover page computes automatically when opened or whenever the record, Data page preparation, analysis range, or holdover settings change, so no **Run** is needed and Stability page estimators do not apply. The record must have at least 16 samples. Individual trials are skipped when missing samples occupy more than half of the training stretch, or when the start or comparison reading is missing.

## The plot

The plot displays time error against holdover time on logarithmic axes.

| Curve | Shows |
|:------|:------|
| **RMS** | The root mean square error across all valid trials |
| **95 % of trials** (or chosen share) | The empirical quantile bounding the selected percentage of trials |
| **Worst trial** | The largest absolute error observed in any trial |
| **Predicted RMS (noise model)** | The RMS holdover error predicted by a power-law noise model fitted to the record's MHDEV, matching **Fit** on the [Stability](stability.md#The-noise-model) page (a manually built model there is not used) |
| **√6·TDEV** (or **√20·HTDEV** with **+ drift**) | The RMS error of predicting the next ``τ``-averaged phase from the preceding two ``τ``-averages with a line (or three with a parabola), representing what TDEV and HTDEV measure |

When a **Limit** is entered, a horizontal line marks the threshold and a dotted vertical line marks the holdover time where the dashed quantile curve crosses it.

The side card beside the plot summarizes the training stretch duration, the measured time within limit, and the time within limit predicted by the noise model. Below those values, it lists each noise type's share of the predicted error variance at the longest holdover time, the ratio of measured RMS to the reference curve at three holdover times, and a full table of RMS, chosen trial quantile, worst trial, and trial count at every τ. If the limit is already exceeded at the shortest τ, the card reports **under** that time; if never reached, it reports **longer than** the longest τ.

## Reading it

- Because successive training stretches overlap, the trials are not statistically independent. Therefore, the worst trial reflects only the worst stretch observed in this record rather than a strict upper bound.
- A longer training stretch averages down white FM more effectively, while also giving random-walk FM more time to shift the clock frequency. Consequently, holdover error typically passes through a minimum as training duration increases; testing **1/8**, **1/4**, and **1/2** shows which side of that minimum the record falls on.
- An unmodeled linear frequency drift ``D`` adds ``Dτ(τ + T)/2`` to every trial for a training stretch of length ``T``. Using **+ drift** removes that bias, at a noise cost that depends on the clock's spectrum: in simulations without drift, a parabolic fit produced 1.0 to 9 times the linear-fit RMS on white FM and 1.0 to 5 times on flicker FM (growing larger as the stretch became shorter relative to τ), whereas on random-walk FM it reduced RMS by 8 to 24 % when the stretch was at least four times τ.
- With **2τ** (or **3τ**), the holdover test is the single-reading, least-squares counterpart to the ``τ``-average prediction measured by the thin reference curve. Both match at the sample interval, and in simulations dominated by FM noise the RMS runs 1.2 to 1.4 times above the reference curve; under white PM they diverge because TDEV averages readings while the holdover test evaluates single readings.
- Because the predicted curve models stochastic noise only, a measured RMS rising above it at long holdover times indicates frequency drift or slow noise components absent from the fitted model.

## [The Kalman filter as the predictor](@id explorer-holdover-kalman)

Selecting **Kalman** replaces the polynomial fit with a [Kalman filter](../reference/kalman.md). The filter runs forward once across the record, and from each sample after the initial training stretch its state estimate is propagated forward by ``τ`` without measurement updates and compared against the recorded phase. Because the filter's [clock model](../explanation/clock_model.md) is fitted solely to the initial training stretch, noise parameters are not learned from the later readings used to score predictions. The model retains any flicker FM and flicker PM found by the fit as [Markov states](../explanation/clock_model.md#Flicker-states), and the training stretch must contain at least 65 samples.

In **Kalman** mode, **Train on** uses a fixed fraction of the record (**2τ** and **3τ** are disabled), **From last reading** is disabled because the filter propagates from its own state estimate, and holdover times extend up to half the record remaining after the training stretch. Selecting **+ drift** adds a frequency drift state to the Kalman model.

The gray curve is labeled **Claimed by the filter** and shows the standard deviation computed by the filter's own error covariance. It switches from dash-dotted to dotted past the longest averaging time included in the initial model fit (between 1/8 and 1/4 of the training stretch), marking where the covariance prediction extrapolates beyond the fit range. The side card reports the ratio of measured RMS to this claimed standard deviation at the shortest and longest τ, along with the fitted model parameters: reading noise `R`, white FM `q₁`, random-walk FM `q₂`, and any fitted flicker FM `h₋₁` or flicker PM `h₁`.

- When the fitted clock model represents the clock accurately, the RMS-to-claim ratio remains near 1; values above 1 indicate higher actual clock noise at that holdover time than the model captured.
- Estimates at the longest holdover times carry the largest uncertainty because few independent trials span that duration and the filter's covariance relies on slow-noise parameters estimated from one stretch. Across 2000 simulated 8192-sample records using a 1/4 training stretch, four out of five records had ratios at the sample interval between 0.97 and 1.04 on white FM, flicker FM, and white-plus-random-walk FM (crossing over at 390 s); at 2048 s, the ratio spanned 0.3 to 1.3 on white FM, 0.4 to 1.4 on flicker FM, and 0.5 to 8 on combined white and random-walk FM.
- Because noise levels are fitted from a single stretch, the fit can attribute variance to noise types not present in the true process: in those same simulations, 41 % of pure white FM models included non-zero flicker FM and 23 % included random-walk FM.

## Several clocks

With several clocks loaded, each clock appears in its own color with a solid **RMS** curve and a dashed quantile curve for the chosen share of trials. The worst-trial, noise-model, and reference curves are omitted to keep the plot readable. The side card lists each clock's time within limit and its RMS error at the longest holdover time; any clock whose test cannot run (for example, due to an empty training stretch) is listed with the reason above the plot and omitted from the card.
