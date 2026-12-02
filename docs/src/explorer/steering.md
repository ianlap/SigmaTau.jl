# Steering

The Steering page replays a closed-loop frequency steering controller on the recorded data. Because the record captures the clock running free against its reference, the replay shows how a steering loop would have disciplined it. A [Kalman filter](../reference/kalman.md) estimates the clock's phase and frequency from the readings, and each steer shifts the clock frequency by a gain times each state estimate, matching [`steer`](@ref) ([Steering](../reference/steering.md)).

[![The Steering page](../assets/explorer/steering.png)](../assets/explorer/steering.png)

## Settings

The loop settings sit in the toolbar above the plot, while the plot view buttons (**σ(τ)** or **Record**) and the **τ grid** control sit in the plot card header.

| Setting | Effect |
|:--------|:-------|
| **Time constant** or **Cost** | Selects loop gain design: **Time constant** places the poles for a critically damped loop at the chosen time constant, whereas **Cost** computes LQG gains minimizing a weighted sum of phase², frequency², and steer² |
| **T** | Sets the loop time constant in seconds (under **Time constant**). When empty, it defaults to 1/128 of the record duration, shown in gray |
| **Integral** | Adds a third gain on the running sum of estimated phase (under **Time constant**) |
| **phase²**, **frequency²**, **steer²** | Sets the LQG cost weights (under **Cost**; phase² and steer² must be positive). Increasing **steer²** produces a slower loop with smaller frequency corrections |
| **Steer every** | Applies a steer at every sample or once every 2 to 64 samples, with gains scaled for that interval |
| **Model from** | Sets the initial stretch (**1/8**, **1/4**, or **1/2** of the record) used to fit the filter's clock model; hovering shows its duration |
| **Drift** | Includes a frequency drift state in the clock model so the loop steers drift out ahead |
| **σ(τ)** or **Record** | Switches between the Allan deviation plot and the steered phase time-series plot ([below](@ref explorer-steering-plot)) |
| **τ grid** | Selects the averaging time grid for **σ(τ)**, shared with the [Stability](panel.md#Options) page |

The [clock model](../explanation/clock_model.md) is fitted solely to the initial stretch and keeps any flicker FM and flicker PM found by the fit, matching the [Kalman filter](@ref explorer-holdover-kalman) on the Holdover page. Although the steering loop runs across the entire record, all statistics are evaluated from the end of that initial stretch onward so the loop is not scored on the readings used to build its model.

The Steering page computes automatically when opened or whenever the record, Data page preparation, analysis range, or steering settings change, so no **Run** is needed. Only the **τ grid** setting is shared with the Stability page. Because the initial model fit requires at least 65 samples and the evaluated loop needs at least 16 samples afterward, the record requires at least 520 samples at **1/8**, 260 samples at **1/4**, or 130 samples at **1/2**.

## [The plot](@id explorer-steering-plot)

In **σ(τ)** view, the plot displays the Allan deviation against averaging time on logarithmic axes.

| Curve | Shows |
|:------|:------|
| **Free-running** | The Allan deviation of the unsteered record |
| **Steered** | The Allan deviation of the steered phase |
| **Predicted (clock model)** | The Allan deviation of the settled loop predicted from the clock model, corresponding to [`SteeringPrediction`](@ref) from `steer(model, gains; readings=true)` (drawn when steering at every sample) |

A dotted vertical line marks the longest time constant of the closed-loop poles.

In **Record** view, the plot shows the steered phase across the full record on the left axis and the active frequency correction on the right axis, with a dotted vertical line marking the end of the initial model-fitting stretch.

The side card lists the phase gain, frequency gain, and integral gain (if enabled), the loop time constants derived from its poles, and the steering interval. When the poles form a complex pair, **Rings with period** reports the oscillation period of the overshoot. Below those values, the card displays the RMS steered phase and RMS steers (each followed in parentheses by the clock-model prediction), the fitted clock model parameters, and a table comparing the three Allan deviations at each τ.

## Reading it

- Well below the loop time constant, the steered clock follows the free-running curve; well above the time constant, the steered deviation falls as ``1/τ`` because the loop holds the phase locked to the reference.
- A shorter time constant holds the phase tighter at the cost of larger frequency steers. For example, on the Explorer's default simulated record, time constants of 32 s, 128 s, and 512 s yield steered phase RMS values of 7 ps, 21 ps, and 91 ps, with RMS steers of 4.9, 1.5, and 0.65 parts in 10¹⁵.
- If the steered curve rises above the predicted curve, the clock exhibited more noise during the steered interval than the model fitted to the initial stretch captured.
- Choosing **Cost** gains with zero weight on **frequency²** produces a lightly damped loop that rings slightly, with the oscillation period shown in the side card.
- Unmodeled frequency drift leaves a steady-state phase offset in the steered output. Enabling **Drift** removes that offset, whereas enabling **Integral** drives the filter's estimated phase to zero rather than the true phase ([Steering](../reference/steering.md#The-integral-gain)).

## Several clocks

With several clocks loaded, each clock is drawn in its own color. In **σ(τ)** view, solid lines show steered deviations and dashed lines show free-running deviations, while the model prediction is omitted. In **Record** view, the plot shows the steered phase of each clock, and the side card lists the RMS steered phase and RMS steers for every clock. Any clock whose replay cannot be computed is listed with the reason above the plot and omitted from the card.
