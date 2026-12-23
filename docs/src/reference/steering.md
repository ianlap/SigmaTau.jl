# Steering

A steered clock tracks its reference through small frequency adjustments
computed from state estimates. Tight steering holds the phase close to the
reference while transferring reference and measurement noise into the clock,
whereas loose steering preserves the clock's short-term stability while
allowing larger phase excursions.

[`steering_gains`](@ref) computes gains from a target time constant or
closed-loop poles, [`lqg_gains`](@ref) computes gains from a quadratic cost,
and [`steering_poles`](@ref) inspects the poles and time constants of any gain
set. [`steer`](@ref) either replays a measured phase record through the loop
or predicts steady-state performance from a [`ClockModel`](@ref).

```@example steering
using SigmaTau, Random

# the clock against its reference: white FM of 1e-11 at 1 s and random-walk
# FM, read with 0.1 ns of white PM
m = ClockModel(; tau0 = 1.0, R = 1e-20, q1 = 1e-22, q2 = 1e-26)
p, _ = simulate_clock(m, 65_536; rng = Xoshiro(1))
# a loop that settles in 300 s, with a steer each second
g = steering_gains(300.0, 1.0)
```

## The loop

The loop state consists of the clock's phase ``p`` and frequency ``f`` relative
to its reference, estimated by the [Kalman filter](kalman.md). After each
reading, the clock frequency is shifted by ``u = -G\hat x`` with gains
``G = (g_P, g_D)``, and that adjustment persists over the steer interval ``τ``:

```math
x_{k+1} = Φ\,x_k + B\,u_k + w_k, \qquad
Φ = \begin{pmatrix} 1 & τ \\ 0 & 1 \end{pmatrix}, \qquad
B = \begin{pmatrix} τ \\ 1 \end{pmatrix},
```

and the filter, which accounts for each steer, predicts
``\hat x^-_{k+1} = (Φ - BG)\,\hat x_k``
([Koppang and Leland (1999), Eqs. (1)–(3)](@cite koppang-1999-lqg-masers);
[Matsakis (2019), Eqs. (A.11)–(A.18)](@cite matsakis-2019-steering)). Here,
``g_P`` has units of 1/s (the frequency steer per second of phase error), and
``g_D`` is dimensionless (the fraction of the frequency error removed by one
steer).

This persistent frequency adjustment corresponds to the second of the three
actuators compared in
[Farina et al. (2010), Eqs. (28)–(38)](@cite farina-2010-steering-control),
and Eqs. (42)–(45) of that paper convert these steers to other actuators such
as a phase microstepper. For a loop whose control sets the total frequency
offset directly (such as an oscillator tuning voltage), the corresponding
frequency gain is ``g_D - 1``
([Novick et al. (2023), §I](@cite novick-2023-gpsdc-control)).

## Gains from a time constant

The closed-loop poles are the eigenvalues of ``Φ - BG``, which are the roots
of ``z^2 + (τ g_P + g_D - 2)\,z + (1 - g_D)``
([Matsakis (2019), Eqs. (3.8)–(3.9)](@cite matsakis-2019-steering)). A pole at
``z`` decays as ``e^{-t/T}`` with ``|z| = e^{-τ/T}``. Pole placement selects
the target poles and solves for the gains.

With a time constant `T`, both poles sit together at ``r = e^{-τ/T}``, making
the loop critically damped so a disturbance decays as ``e^{-t/T}`` without
ringing. The resulting gains match
[Matsakis (2019), Eqs. (3.10)–(3.11)](@cite matsakis-2019-steering),

```math
g_P = (1 - r)^2/τ, \qquad g_D = 1 - r^2 .
```

```@example steering
s = steering_poles(g)
s.stable, round.(s.time_constants)
```

Passing a vector of `poles` places them explicitly instead: two poles yield
phase and frequency gains, and three poles add an integral gain. Defining
``w_i = 1 - z_i`` for each pole ``z_i``, the two-pole gains are
``τ g_P = w_1 w_2`` and ``g_D = w_1 + w_2 - w_1 w_2``, and the three-pole gains
are

```math
τ g_I = w_1 w_2 w_3, \qquad τ g_P = e_2 - 2 w_1 w_2 w_3, \qquad
g_D = e_1 - e_2 + w_1 w_2 w_3 ,
```

where ``e_1 = \sum w_i`` and ``e_2 = \sum_{i<j} w_i w_j`` (derived from the
characteristic polynomial given under [`steering_poles`](@ref)). Gains obtained
by other means can also be passed directly into [`SteeringGains`](@ref):

```@example steering
# a pair of poles, with a steer each minute
steering_gains([0.9 + 0.1im, 0.9 - 0.1im], 60.0)
```

A two-gain loop is stable when ``g_P > 0``, ``g_D > 0``, and
``τ g_P + 2 g_D < 4``
([Matsakis (2019), Eq. (3.17) and the text after Eq. (3.18)](@cite matsakis-2019-steering)).

### The integral gain

A third gain ``g_I`` acts on the running sum of phase estimates, including the
current estimate ([Matsakis (2020), Eq. (3.1)](@cite matsakis-2020-pid)). The
closed-loop poles are then the roots of

```math
(z - 1)^3 + τ g_I\,z^2 + τ g_P\,z\,(z - 1) + g_D\,(z - 1)^2 = 0 ,
```

given in Eqs. (3.10) and (4.15) of that paper; at ``g_I = 0``, this factors
into ``z - 1`` times the two-pole quadratic above. Placing all three poles at
``r = e^{-τ/T}`` via `steering_gains(T, τ; integral = true)` gives the gains
of [Matsakis (2020), Eqs. (3.15)–(3.17)](@cite matsakis-2020-pid),

```math
g_I = (1 - r)^3/τ, \qquad g_P = (1 - 3r^2 + 2r^3)/τ, \qquad g_D = 1 - r^3 .
```

The integral gain compensates for unmodeled effects, primarily frequency drift,
at the cost of increased variance: without model mismatch, the RMS phase,
frequency, and steer values are minimized at ``g_I = 0``
([Matsakis (2020), §§II–III](@cite matsakis-2020-pid)). Note that ``g_I``
drives the mean of the estimated phase to zero rather than correcting filter
bias; under an unmodeled frequency drift, the filter lags the true clock and
the steered phase retains that lag.

## Gains from a cost

Pole placement fixes the transient response to a disturbance and leaves the
resulting variances to follow. The linear quadratic Gaussian (LQG) design
([Koppang and Leland (1999), §III](@cite koppang-1999-lqg-masers);
[Farina et al. (2010), §III-C-2](@cite farina-2010-steering-control)) takes the
inverse approach: [`lqg_gains`](@ref) computes gains that minimize the sum over
all steers of the quadratic cost

```math
W_p\,p^2 + W_f\,f^2 + W_u\,u^2 ,
```

where ``p`` and ``f`` are the clock's phase and frequency against the reference
and ``u`` is the steer. The resulting gains are
``G = (B^T K B + W_u)^{-1} B^T K Φ``, where ``K`` solves the discrete
algebraic Riccati equation

```math
K = Φ^T K Φ + W_Q - Φ^T K B\,(B^T K B + W_u)^{-1} B^T K Φ, \qquad
W_Q = \begin{pmatrix} W_p & 0 \\ 0 & W_f \end{pmatrix},
```

using the transition ``Φ`` and control matrix ``B`` for the steer interval ``τ``.

```@example steering
gc = lqg_gains(1.0; phase = 1.0, steer = 1e10)
```

```@example steering
round.(steering_poles(gc).time_constants)
```

Because only the ratios ``W_p τ^2/W_u`` and ``W_f/W_u`` enter the Riccati
equation, the LQG gains do not depend on the clock or measurement noise levels
([Matsakis (2019), §1](@cite matsakis-2019-steering)); the weights specify what
excursions are penalized, and [`steer`](@ref) on a [`ClockModel`](@ref)
evaluates the resulting variances. A small steer weight approaches
``g_P = 1/τ`` and ``g_D = 1`` (removing the full estimated error in one step),
whereas a heavier steer weight produces a slower loop.

This design contains no integral gain, because the quadratic cost is
minimized without one ([Matsakis (2020), §III](@cite matsakis-2020-pid)).
[`lqg_gains`](@ref) reproduces all three benchmark designs printed in
[Koppang and Leland (1999), §IV](@cite koppang-1999-lqg-masers), with every gain
matching within 3 parts in ``10^4`` of the published values.

## Replaying a record

`steer(data, model, g)` replays a free-running phase record against its
reference and returns the resulting closed-loop record:

```@example steering
r = steer(p, m, g)
```

`r.steered` holds the steered [`PhaseData`](@ref) record for stability
analysis, `r.steers` stores the frequency steer applied at each sample, and
`r.correction` records the cumulative frequency correction in force.

The Kalman filter runs once over the free-running record. Because the filter
knows every steer exactly, its estimate of the steered clock equals its
estimate of the free-running clock plus the accumulated correction, so
evaluating alternative gains adds negligible cost. The filter updates at every
sample, while steers may occur less often at `g.interval` using gains
computed for that interval
([Gödel et al. (2019), §3.1](@cite goedel-2019-steering-comparison)).

```@example steering
using Plots

ms = 2 .^ (0:14)
plot(adev(p, ms); label = "free-running", color = :gray)
plot!(adev(r.steered, ms); label = "steered, T = 300 s")
plot!(ms, steer(m, g; tau = ms, readings = true).adev; label = "predicted",
      linestyle = :dash, color = :black, legend = :bottomleft)
```

At averaging times well below ``T``, the Allan deviation of the steered record
follows the free-running clock; well above ``T``, it falls as ``1/τ`` because
the loop locks the clock to the reference.

`sigmatau steer` runs this replay from the [CLI](cli.md), fitting the clock
model solely to the initial stretch of the record and collecting results from
the end of that stretch onward.

## Predicted steady state

When passed a [`ClockModel`](@ref) instead of a record, `steer` computes the
steady-state RMS time error, RMS frequency error, RMS steer size, and Allan
deviation of the steered clock against its reference:

```@example steering
steer(m, g)
```

This calculation evaluates the trade-off for a given time constant before
replaying any data:

```@example steering
T = [30, 300, 3000]
q = [steer(m, steering_gains(t, 1.0)) for t in T]
# T (s), the RMS time error (s) and the RMS steer
[T  [x.phase for x in q]  [x.steers for x in q]]
```

Because steering is deterministic, the Kalman gain ``K`` and estimation error
covariance ``P`` match those of the free-running clock. The state estimate
obeys ``\hat x_{k+1} = (Φ - BG)\,\hat x_k + K ν_{k+1}`` driven by white
innovations ``ν``, so its covariance solves a Lyapunov equation, and the
covariance of the clock itself equals that solution plus ``P``
([Matsakis (2019), §2 and Appendix B](@cite matsakis-2019-steering);
[Matsakis (2020), §II](@cite matsakis-2020-pid)).

The Allan deviation comes from the covariance of the phase at two lags. In
simulation across 40 records of 100 000 samples of the clock above steered at
``T`` = 30 s with two gains and with three, the RMS phase, frequency, and
steer values and the Allan deviations at 1, 16, and 256 s agreed within 0.4 %
of the prediction in the mean and within 6 % in every record.

By default, the prediction describes the clock itself without measurement
noise and assumes a steer at every sample. For a longer steer interval, replay
a simulated record from [`simulate_clock`](@ref).

Because a replayed record consists of noisy readings
``z_k = h^\mathsf{T} x_k + v_k``, passing `readings = true` returns `phase` and
`adev` with reading noise included for direct comparison:

```@example steering
τ = [1, 16, 256, 4096]
predicted = steer(m, g; tau = τ, readings = true).adev
[τ  predicted  adev(r.steered, τ; ci = false).dev]    # τ (s), predicted, replayed
```

Although the reading noise ``v`` of variance ``R`` is not in the clock at the
instant of measurement, it enters the clock on subsequent steps through the
steers. At lag ``j``, the joint state of the estimate and estimation error has
covariance ``M^j b_v R`` with that reading noise, where ``M`` is the transition
matrix of the joint state and ``b_v`` maps one reading into it. Defining
``C_j`` as the lag-``j`` covariance of ``h^\mathsf{T} x``, ``c`` as the row
extracting ``h^\mathsf{T} x`` from the joint state, and
``ρ_j = c^\mathsf{T} M^j b_v R``,

```math
σ_y^2(jτ) = \frac{3C_0 - 4C_j + C_{2j} + 3R - 4ρ_j + ρ_{2j}}{(jτ)^2} .
```

Across 40 simulated records for each of five clock-and-loop configurations
(white PM with white and random-walk FM under two gains, three gains, and LQG
gains; white PM far above the clock; and flicker PM plus flicker FM states),
the median steered Allan deviation from 1 to 256 samples remained within 1 %
of this formula. Omitting the reading-noise terms understated the one-sample
Allan deviation by a factor of 3 to 17.

## Flicker and drift states

Published steering loops act only on phase and frequency states; this package
adds two extensions for models with flicker FM or frequency drift states.

When flicker FM Markov states are present, the frequency gain acts on the
total frequency estimate (the frequency state plus all Markov states). Across
five simulated 300 000-sample records of a clock with white FM of ``10^{-11}``
at 1 s, a flicker floor of ``3 × 10^{-13}``, and 0.1 ns of white PM steered
every second, including the Markov states reduced the phase RMS by factors of
1.10, 1.65, and 2.39 at ``T`` = 30, 300, and 3000 s compared to acting on the
frequency state alone, for RMS steers 1.08, 1.6, and 2.7 times larger.

When a drift state ``d`` is present, it is cancelled ahead of the feedback
loop: the steer includes ``-τ\hat d``, and the frequency gain acts on
``\hat f - τ\hat d/2``. Phase and this adjusted frequency then obey the
two-state loop equations above exactly, so a steady frequency drift leaves no
standing phase offset regardless of whether an integral gain is used.

```@docs
SteeringGains
steering_gains
lqg_gains
steering_poles
steer
SteeringResult
SteeringPrediction
```

## Checked examples

These examples are run by `doctest = true`, so the numbers are checked on every docs build.

```jldoctest
julia> using SigmaTau

julia> g = steering_gains(3600.0, 60.0)    # settle in an hour, steer each minute
SteeringGains(phase=4.553e-06 /s, frequency=0.03278, every 60 s)

julia> round.(steering_poles(g).time_constants)
2-element Vector{Float64}:
 3600.0
 3600.0

julia> lqg_gains(3600.0; phase = 1e-3, frequency = 1e-3, steer = 1e5)
SteeringGains(phase=6.503e-05 /s, frequency=0.5771, every 3600 s)

julia> p = steering_poles(SteeringGains(0.02, 0.3, 0, 2.0));

julia> p.stable, round.(p.time_constants; digits = 3)
(true, [11.215, 11.215])
```
