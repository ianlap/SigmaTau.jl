# Clock frequency steering: pole-placement/LQG gains (Matsakis 2019–2020), replay, and Lyapunov analysis.

"""
Steering loop gains applied every `interval` in s: `u = -(phase * p̂ + frequency * ŷ + integral * Σp̂)`.
"""
struct SteeringGains
    "Phase gain `g_P` in `1/s`."
    phase::Float64
    "Frequency gain `g_D` (dimensionless)."
    frequency::Float64
    "Integral gain `g_I` in `1/s` (`0` for a 2-gain PD loop)."
    integral::Float64
    "Steering interval in seconds."
    interval::Float64
    function SteeringGains(phase, frequency, integral, interval)
        interval > 0 || throw(ArgumentError("SteeringGains: interval must be positive, got $interval"))
        return new(phase, frequency, integral, interval)
    end
end

Base.show(io::IO, g::SteeringGains) =
    print(io, "SteeringGains(phase=", _show4g(g.phase), " /s, frequency=", _show4g(g.frequency),
          g.integral == 0 ? "" : ", integral=" * _show4g(g.integral) * " /s", ", every ", _show4g(g.interval), " s)")

"""
    steering_gains(T, interval; integral=false) -> SteeringGains
    steering_gains(poles, interval) -> SteeringGains

Pole-placement steering gains: critically damped with time constant `T` in s, or arbitrary z-plane `poles`.

- `integral=false`: place 3 poles (PID loop) instead of 2 (PD loop).
"""
function steering_gains(T::Real, interval::Real; integral::Bool=false)
    T > 0 && interval > 0 || throw(ArgumentError(
        "steering_gains: T and interval must be positive, got $T and $interval"))
    return _gains_from(fill(complex(-expm1(-interval / T)), integral ? 3 : 2), interval)
end

function steering_gains(poles::AbstractVector{<:Number}, interval::Real)
    length(poles) in (2, 3) || throw(ArgumentError(
        "steering_gains: two poles for phase and frequency gains, three with an integral gain; got $(length(poles))"))
    return _gains_from(ComplexF64[1 - z for z in poles], interval)
end

function _gains_from(w::Vector{ComplexF64}, interval::Real)
    w3 = length(w) == 3 ? w[3] : zero(ComplexF64)
    e1 = w[1] + w[2] + w3
    e2 = w[1] * w[2] + (w[1] + w[2]) * w3
    e3 = w[1] * w[2] * w3
    g = (e2 - 2 * e3, e1 - e2 + e3, e3)
    all(x -> abs(imag(x)) <= 1e-9 * max(abs(x), abs(e1)), g) || throw(ArgumentError(
        "steering_gains: complex poles must come in conjugate pairs"))
    return SteeringGains(real(g[1]) / interval, real(g[2]), real(g[3]) / interval, interval)
end

"""
    lqg_gains(interval; phase, frequency=0, steer) -> SteeringGains

LQG steering gains minimizing `Σ (phase * p² + frequency * f² + steer * u²)` (Koppang & Leland 1999).

- `phase`: positive weight on phase error squared.
- `frequency=0`: nonnegative weight on frequency error squared.
- `steer`: positive weight on frequency steer squared.
"""
function lqg_gains(interval::Real; phase::Real, frequency::Real=0, steer::Real)
    interval > 0 && phase > 0 && frequency >= 0 && steer > 0 || throw(ArgumentError(
        "lqg_gains: interval, phase and steer must be positive and frequency not negative"))
    Phi = Matrix{Float64}(I, 2, 2)
    Phi[1, 2] = 1.0
    b = [1.0, 1.0]
    WQ = Matrix(Diagonal([phase * interval^2 / steer, frequency / steer]))
    K = _riccati(Phi, b * b', WQ)
    g = (Phi' * K * b) ./ (dot(b, K, b) + 1)
    return SteeringGains(g[1] / interval, g[2], 0.0, interval)
end

"""
    steering_poles(g::SteeringGains) -> NamedTuple

Closed-loop poles, decay `time_constants` in s, ringing `frequencies` in Hz, and `stable` flag.
"""
function steering_poles(g::SteeringGains)
    tau = g.interval
    P, D, J = tau * g.phase, g.frequency, tau * g.integral
    n = J == 0 ? 2 : 3
    C = zeros(ComplexF64, n, n)
    for i in 2:n
        C[i, i - 1] = 1
    end
    if n == 2
        C[1, 2], C[2, 2] = -P, P + D
    else
        C[1, 3], C[2, 3], C[3, 3] = J, -(2J + P), J + P + D
    end
    w = Vector{ComplexF64}(eigvals(C; sortby=nothing))
    logz = [log1p(-2real(x) + abs2(x)) / 2 for x in w] # log|1 - w|
    return (poles=1 .- w, time_constants=-tau ./ logz,
            frequencies=[abs(angle(1 - x)) / (2π * tau) for x in w], stable=all(<(0), logz))
end

function _steering_rows(m::ClockModel, tau::Float64)
    n, np = _nstates(m), _npoly(m)
    y, ahead = zeros(n), zeros(n)
    y[2] = 1.0
    y[np+1:np+_band_len(m.fm_band)] .= 1.0
    if m.drift
        y[3] = -tau / 2
        ahead[3] = tau # feedforward drift cancellation
    end
    return y, ahead
end

"""
Replay output of [`steer`](@ref): `steered` `PhaseData`, applied `steers`, cumulative
`correction`, and Kalman `phase`/`frequency` estimates.
"""
struct SteeringResult
    "Steering loop gains."
    gains::SteeringGains
    "Steered phase record (readings plus cumulative steering phase) in seconds."
    steered::PhaseData{Float64}
    "Frequency steer applied at each sample."
    steers::Vector{Float64}
    "Cumulative frequency correction in force at each sample."
    correction::Vector{Float64}
    "Kalman estimate of steered phase in seconds."
    phase::Vector{Float64}
    "Kalman estimate of steered frequency."
    frequency::Vector{Float64}
end

Base.show(io::IO, r::SteeringResult) =
    print(io, "SteeringResult(", length(r.steers), " samples, ", r.gains, ")")

"""
    steer(data::PhaseData, m::ClockModel, g::SteeringGains) -> SteeringResult

Replay `data` through a Kalman-estimated steering loop (`g.interval` must be an integer
multiple of `m.tau0`; `NaN` gaps are predicted across by the filter).
"""
function steer(data::PhaseData, m::ClockModel, g::SteeringGains)
    tau0 = m.tau0
    n = round(Int, g.interval / tau0)
    n >= 1 && isapprox(n * tau0, g.interval; rtol=1e-9) || throw(ArgumentError(
        "steer: the gains' interval of $(g.interval) s is not a whole multiple of tau0 = $tau0 s"))
    X = _kalman_states(data, m)
    y, ahead = _steering_rows(m, g.interval)
    N, ns = size(X)
    cum_phase, cum_freq, steers = zeros(N), zeros(N), zeros(N)
    phase_est, freq_est = zeros(N), zeros(N)
    int_phase = 0.0
    @inbounds for k in 1:N
        if k > 1
            cum_freq[k] = cum_freq[k - 1] + steers[k - 1]
            cum_phase[k] = cum_phase[k - 1] + tau0 * cum_freq[k]
        end
        phase_est[k] = X[k, 1] + cum_phase[k]
        fy = 0.0
        for j in 1:ns
            fy += y[j] * X[k, j]
        end
        freq_est[k] = fy + cum_freq[k]
        k % n == 0 || continue
        int_phase += phase_est[k]
        fa = 0.0
        for j in 1:ns
            fa += ahead[j] * X[k, j]
        end
        steers[k] = -(g.phase * phase_est[k] + g.frequency * freq_est[k] + g.integral * int_phase + fa)
    end
    steered = PhaseData(Float64.(data.x) .+ cum_phase, tau0; source=data.source, start=data.start)
    return SteeringResult(g, steered, steers, cum_freq, phase_est, freq_est)
end

steer(::FrequencyData, ::ClockModel, ::SteeringGains) = _needs_phase("steer")

"""
Steady-state steering prediction from `steer(model, g)`: RMS `phase` in s, `frequency`,
`steers`, and `adev` at `tau` in s.
"""
struct SteeringPrediction
    "Steering loop gains."
    gains::SteeringGains
    "RMS steered phase error in seconds."
    phase::Float64
    "RMS steered frequency error (excluding white FM)."
    frequency::Float64
    "RMS frequency steer."
    steers::Float64
    "Averaging times `τ` in seconds."
    tau::Vector{Float64}
    "Steered clock ADEV at `tau`."
    adev::Vector{Float64}
end

Base.show(io::IO, p::SteeringPrediction) =
    print(io, "SteeringPrediction(phase ", _show4g(p.phase), " s, frequency ", _show4g(p.frequency),
          ", steers ", _show4g(p.steers), " rms; ", p.gains, ")")

function _lyapunov(M::Matrix{Float64}, W::Matrix{Float64}) # doubling solver for Σ = M Σ M' + W
    Sigma, A = copy(W), copy(M)
    for _ in 1:128
        delta = A * Sigma * A'
        Sigma .+= delta
        all(abs(delta[i]) <= eps() * abs(Sigma[i]) for i in eachindex(delta)) && break
        A = A * A
    end
    return (Sigma + Sigma') ./ 2
end

function _steps(M::Matrix{Float64}, W0::Matrix{Float64}, j::Int) # (M^j - I, Σ_{i<j} M^i W0 M^i') by doubling
    D1 = M - I
    D, W = D1, copy(W0)
    nbits = Sys.WORD_SIZE - leading_zeros(j)
    for b in nbits-2:-1:0
        A = I + D
        W = W + A * W * A'
        D = D * D + 2D
        if (j >> b) & 1 == 1
            A = I + D
            W = W + A * W0 * A'
            D = D * D1 + D + D1
        end
    end
    return D, W
end

function _riccati(A::Matrix{Float64}, G::Matrix{Float64}, H::Matrix{Float64}) # doubling solver for DARE
    for _ in 1:128
        W = inv(I + G * H)
        AW = A * W
        H_next = H + A' * H * (W * A)
        G = G + AW * G * A'
        A = AW * A
        done = maximum(abs, H_next - H) <= 4eps() * maximum(abs, H_next)
        H = (H_next + H_next') ./ 2
        done && break
    end
    return H
end

function _steady_filter(m::ClockModel)
    tau = m.tau0
    Phi, Q, h, R = state_transition(m, tau), process_noise(m, tau), _reading_row(m), _reading_var(m)
    n = length(h)
    sigma = sqrt(R + Q[1, 1])
    sigma > 0 || throw(ArgumentError("steer: the model has no noise"))
    d = fill(sigma / tau, n)
    d[1] = sigma
    d[n-_band_len(m.pm_band)+1:n] .= sigma
    P = _riccati(Matrix(((Phi .* d') ./ d)'), (h .* d) * (h .* d)' ./ max(R, 1e-12 * Q[1, 1]),
                 Q ./ (d * d')) .* (d * d')
    S = dot(h, P, h) + R
    K = P * h ./ S
    m.q2 == 0 && (K[2] = 0.0)
    return (Phi=Phi, Q=Q, h=h, R=R, P=P, K=K, S=S)
end

"""
    steer(m::ClockModel, g::SteeringGains; tau=nothing, readings=false) -> SteeringPrediction

Analytical steady-state performance of steering loop `g` on `m` (for `g.interval == m.tau0`, `q3 == 0`).

- `tau=nothing`: averaging times in s (default octave grid up to 32× longest time constant).
- `readings=false`: include measurement noise `R` in predicted phase RMS and ADEV.
"""
function steer(m::ClockModel, g::SteeringGains; tau::Union{AbstractVector{<:Real},Nothing}=nothing,
               readings::Bool=false)
    tau0 = m.tau0
    isapprox(g.interval, tau0; rtol=1e-9) || throw(ArgumentError(
        "steer: the steady state is worked out for a steer at every sample; " *
        "the gains' interval is $(g.interval) s and tau0 is $tau0 s"))
    m.q3 == 0 || throw(ArgumentError("steer: random-run FM (q3 > 0) has no steady state"))
    poles = steering_poles(g)
    poles.stable || throw(ArgumentError("steer: these gains are unstable; there is no steady state"))
    m.drift && (m = ClockModel(tau0, m.R, m.q1, m.q2, 0.0, false, m.flicker_fm, m.fm_band, m.flicker_pm, m.pm_band))
    (; Phi, Q, h, R, P, K) = _steady_filter(m)
    n = length(h)
    y, _ = _steering_rows(m, tau0)
    gx = g.frequency .* y
    gx[1] += g.phase
    o = g.integral == 0 ? 0 : 1 # augmented state ζ = ([Σp̂], x̂, e)
    xs, es = o+1:o+n, o+n+1:o+2n
    M, B = zeros(o + 2n, o + 2n), zeros(o + 2n, n + 1)
    b = Phi[:, 2]
    M[xs, xs] = Phi .- b * gx'
    M[xs, es] = K * (h' * Phi)
    M[es, es] = (I - K * h') * Phi
    B[xs, 1:n], B[xs, n + 1] = K * h', K
    B[es, 1:n], B[es, n + 1] = I - K * h', -K
    if o == 1
        M[xs, 1] = -g.integral .* b
        M[1, :] = M[o + 1, :]
        M[1, 1] += 1
        B[1, :] = B[o + 1, :]
    end
    Nmat = zeros(n + 1, n + 1)
    Nmat[1:n, 1:n], Nmat[n + 1, n + 1] = Q, R
    W0 = B * Nmat * B'
    Sigma = _lyapunov(M, W0)
    cp, cy, cu = zeros(o + 2n), zeros(o + 2n), zeros(o + 2n)
    if readings
        cp[xs], cp[es] = h, h
    else
        cp[o + 1] = cp[o + n + 1] = 1.0
    end
    Rz = readings ? R : 0.0
    bv = B[:, n + 1] .* Rz
    cy[xs], cy[es] = y, y
    cu[xs] = -gx
    o == 1 && (cu[1] = -g.integral)
    ms = if tau === nothing
        _grid(Octave, ceil(Int, 32 * maximum(poles.time_constants) / tau0))
    else
        map(tau) do t
            k = round(Int, t / tau0)
            k >= 1 && isapprox(k * tau0, t; rtol=1e-9) && return k
            throw(ArgumentError("steer: tau = $t is not a whole multiple of tau0 = $tau0"))
        end
    end
    sigma_y = Vector{Float64}(undef, length(ms))
    prev_j = 0
    D = Matrix{Float64}(undef, 0, 0)
    Wj = Matrix{Float64}(undef, 0, 0)
    for (idx, j) in enumerate(ms)
        if prev_j > 0 && j == 2 * prev_j
            A = I + D
            Wj = Wj + A * Wj * A'
            D = D * D + 2D
        else
            D, Wj = _steps(M, W0, j)
        end
        prev_j = j
        Dcp = D' * cp
        r1, r2 = D' * Dcp, Dcp .- cp
        v = (dot(r1, Sigma, r1) + dot(r2, Wj, r2) + dot(cp, Wj, cp)) / 2 + 3Rz + dot(Dcp, (D - 2I) * bv)
        sigma_y[idx] = sqrt(max(v, 0.0)) / (j * tau0)
    end
    return SteeringPrediction(g, sqrt(dot(cp, Sigma, cp) + Rz), sqrt(dot(cy, Sigma, cy)),
                              sqrt(dot(cu, Sigma, cu)), ms .* tau0, sigma_y)
end
