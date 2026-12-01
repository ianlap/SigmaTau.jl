# Clock state-space model (phase, frequency, optional drift, and decade-spaced Markov flicker states).

const _PM_HANDOVER_MAX = 2^16 # max lag m for PM-to-FM handover bisection

"""
    ClockModel(; tau0, R=0, q1=0, q2=0, q3=0, drift=q3>0, flicker_fm=0,
               flicker_pm=0, tau_max=1e6*tau0, fm_band=nothing, pm_band=nothing) -> ClockModel

State-space clock model sampled at `tau0` in s with white PM, white/RW/RR FM, optional drift,
and decade-spaced Markov flicker states.

- `tau0`: sample interval in s (required, `> 0`).
- `R=0`: white PM reading variance in `s²`.
- `q1=0`, `q2=0`, `q3=0`: white (`s`), random-walk (`1/s`), and random-run (`1/s³`) FM diffusions.
- `drift=q3>0`: include a frequency drift state.
- `flicker_fm=0`, `flicker_pm=0`: flicker FM (`h_{-1}`) and flicker PM (`h_1`) levels.
- `tau_max=1e6*tau0`: upper horizon in s for automatic Markov flicker bands.
- `fm_band=nothing`, `pm_band=nothing`: explicit `(lo, hi)` Markov time-constant bands in s.
"""
struct ClockModel
    "Sample interval `τ₀` in seconds."
    tau0::Float64
    "White PM reading variance in `s²`."
    R::Float64
    "White FM diffusion (`h_0 / 2`) in seconds."
    q1::Float64
    "Random-walk FM diffusion (`2π² h_{-2}`) in `1/s`."
    q2::Float64
    "Random-run FM diffusion (`8π⁴ h_{-4}`) in `1/s³`."
    q3::Float64
    "Whether the state includes frequency drift."
    drift::Bool
    "Flicker FM level `h_{-1}`."
    flicker_fm::Float64
    "Markov flicker FM time-constant band `(lo, hi)` in seconds (`(0, 0)` = none)."
    fm_band::NTuple{2,Float64}
    "Flicker PM level `h_1` in `s²`."
    flicker_pm::Float64
    "Markov flicker PM time-constant band `(lo, hi)` in seconds (`(0, 0)` = none)."
    pm_band::NTuple{2,Float64}
    function ClockModel(tau0, R, q1, q2, q3, drift, flicker_fm=0.0, fm_band=(0.0, 0.0),
                        flicker_pm=0.0, pm_band=(0.0, 0.0))
        tau0 > 0 || throw(ArgumentError("ClockModel: tau0 must be positive, got $tau0"))
        min(R, q1, q2, q3, flicker_fm, flicker_pm) >= 0 || throw(ArgumentError("ClockModel: noise levels must be ≥ 0"))
        drift || q3 == 0 || throw(ArgumentError("ClockModel: q3 > 0 needs drift = true"))
        for (h, b) in ((flicker_fm, fm_band), (flicker_pm, pm_band))
            b == (0, 0) || (h > 0 && tau0 <= b[1] <= b[2] < Inf) || throw(ArgumentError(
                "ClockModel: a band runs from at least tau0 upward and needs its flicker level, got $b"))
        end
        return new(tau0, R, q1, q2, q3, drift, flicker_fm, fm_band, flicker_pm, pm_band)
    end
end

function ClockModel(; tau0::Real, R::Real=0.0, q1::Real=0.0, q2::Real=0.0, q3::Real=0.0, drift::Bool=q3 > 0,
                    flicker_fm::Real=0.0, flicker_pm::Real=0.0, tau_max::Real=1e6 * tau0,
                    fm_band::Union{Nothing,NTuple{2,Real}}=nothing, pm_band::Union{Nothing,NTuple{2,Real}}=nothing)
    fm, pm = _flicker_bands(Float64(tau0), Float64(R), Float64(q1), Float64(q2),
                            Float64(flicker_fm), Float64(flicker_pm), Float64(tau_max))
    return ClockModel(Float64(tau0), Float64(R), Float64(q1), Float64(q2), Float64(q3), drift,
                      Float64(flicker_fm), fm_band === nothing ? fm : Float64.(fm_band),
                      Float64(flicker_pm), pm_band === nothing ? pm : Float64.(pm_band))
end

function _flicker_bands(tau0::Float64, R::Float64, q1::Float64, q2::Float64,
                        h_fm::Float64, h_pm::Float64, tau_max::Float64)
    fm_lo = fm_hi = pm_lo = pm_hi = 0.0
    0 < tau0 <= tau_max < Inf || return (0.0, 0.0), (0.0, 0.0)
    for j in 0:floor(Int, 8 * log10(tau_max / tau0) + 1e-9)
        tau = tau0 * 10.0^(j / 8)
        white = 3R / tau^2 + q1 / tau + q2 * tau / 3
        fm = 2log(2) * h_fm
        pm = h_pm * (1.038 + 3log(π * tau / tau0)) / (4π^2 * tau^2)
        if fm > 0 && 3fm >= white + pm # flicker holds >= 1/4 of total AVAR
            fm_lo == 0 && (fm_lo = tau)
            fm_hi = tau
        end
        if pm > 0 && 3pm >= white + fm
            pm_lo == 0 && (pm_lo = tau)
            pm_hi = tau
        end
    end
    return (fm_lo, fm_hi), (pm_lo, pm_hi)
end

_band_len(b::NTuple{2,Float64}) = b[1] > 0 ? length(0:ceil(Int, log10(b[2] / b[1]) - 1e-9)) : 0
_band_taus(b::NTuple{2,Float64}) =
    b[1] > 0 ? Float64[b[1] * 10.0^j for j in 0:_band_len(b)-1] : Float64[]
_fm_taus(m::ClockModel) = _band_taus(m.fm_band)
_pm_taus(m::ClockModel) = _band_taus(m.pm_band)
_fm_var(m::ClockModel) = m.flicker_fm * log(10)
_pm_var(m::ClockModel) = m.flicker_pm * log(10) / (4π^2)

function _markov_g(x::Float64) # 2x - 3 + 4e^-x - e^-2x, Taylor series for small x
    x > 0.05 && return 2x - 3 + 4exp(-x) - exp(-2x)
    t = 31 / 1260 + x * (-1 / 160 + x * 127 / 90720)
    return x^3 * (2 / 3 + x * (-1 / 2 + x * (7 / 30 + x * (-1 / 12 + x * t))))
end

function _fm_q1(m::ClockModel) # white FM compensating flicker FM omitted by Markov states at tau0
    m.flicker_fm > 0 || return 0.0
    sigma2, acc = _fm_var(m), 0.0
    b0 = m.fm_band[1]
    if b0 > 0
        for j in 0:_band_len(m.fm_band)-1
            T = b0 * 10.0^j
            acc += sigma2 * _markov_g(m.tau0 / T) / (m.tau0 / T)^2
        end
    end
    return m.tau0 * (2m.flicker_fm - acc)
end

function _pm_R(m::ClockModel) # white PM compensating flicker PM omitted by Markov states at tau0
    m.flicker_pm > 0 || return 0.0
    sigma2, acc = _pm_var(m), 0.0
    b0 = m.pm_band[1]
    if b0 > 0
        for j in 0:_band_len(m.pm_band)-1
            T = b0 * 10.0^j
            a = exp(-m.tau0 / T)
            acc += sigma2 * (1 - a) * (3 - a)
        end
    end
    return max(m.flicker_pm * _powerlaw_var(:adev, 1, 1, m.tau0) * m.tau0^2 - acc, 0.0) / 3
end

_reading_var(m::ClockModel) = m.R + _pm_R(m)

function _noiseless(m::ClockModel)
    _reading_var(m) == 0 || return false
    q1 = m.q1 + _fm_q1(m)
    q1 == 0 && m.q2 == 0 && m.q3 == 0 && m.flicker_fm == 0 && m.flicker_pm == 0 && return true
    delta = m.tau0
    q1 * delta + m.q2 * delta^3 / 3 + m.q3 * delta^5 / 20 == 0 || return false
    m.q2 * delta^2 / 2 + m.q3 * delta^4 / 8 == 0 || return false
    m.q2 * delta + m.q3 * delta^3 / 3 == 0 || return false
    m.drift && (m.q3 * delta^3 / 6 != 0 || m.q3 * delta^2 / 2 != 0 || m.q3 * delta != 0) && return false
    sigma2 = _fm_var(m)
    if m.fm_band[1] > 0 && sigma2 != 0
        for j in 0:_band_len(m.fm_band)-1
            T = m.fm_band[1] * 10.0^j
            (T^2 * _markov_g(delta / T) != 0 || T * expm1(-delta / T)^2 != 0 || expm1(-2delta / T) != 0) &&
                return false
        end
    end
    pm2 = _pm_var(m)
    if m.pm_band[1] > 0 && pm2 != 0
        for j in 0:_band_len(m.pm_band)-1
            T = m.pm_band[1] * 10.0^j
            expm1(-2delta / T) != 0 && return false
        end
    end
    return true
end

_npoly(m::ClockModel) = m.drift ? 3 : 2
_nstates(m::ClockModel) = _npoly(m) + _band_len(m.fm_band) + _band_len(m.pm_band)

function _reading_row(m::ClockModel)
    h = zeros(_nstates(m))
    h[1] = 1.0
    h[end-_band_len(m.pm_band)+1:end] .= 1.0
    return h
end

_with(m::ClockModel; R=m.R, q1=m.q1, q2=m.q2) =
    ClockModel(m.tau0, R, q1, q2, m.q3, m.drift, m.flicker_fm, m.fm_band, m.flicker_pm, m.pm_band)

function Base.show(io::IO, m::ClockModel)
    print(io, "ClockModel(; tau0 = ", m.tau0)
    for (name, v) in (("R", m.R), ("q1", m.q1), ("q2", m.q2), ("q3", m.q3),
                      ("flicker_fm", m.flicker_fm), ("flicker_pm", m.flicker_pm))
        v > 0 && print(io, ", ", name, " = ", v)
    end
    m.drift && m.q3 == 0 && print(io, ", drift = true")
    m.flicker_fm > 0 && print(io, ", fm_band = ", m.fm_band)
    m.flicker_pm > 0 && print(io, ", pm_band = ", m.pm_band)
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", m::ClockModel)
    print(io, _nstates(m), "-state ClockModel, τ₀ = ", m.tau0, " s")
    @printf(io, "\n  R  %.4g s²\n  q1 %.4g s\n  q2 %.4g 1/s", m.R, m.q1, m.q2)
    m.drift && @printf(io, "\n  q3 %.4g 1/s³", m.q3)
    for (name, h, taus) in (("FM", m.flicker_fm, _fm_taus(m)), ("PM", m.flicker_pm, _pm_taus(m)))
        h > 0 || continue
        @printf(io, "\n  flicker %s %.4g, ", name, h)
        isempty(taus) ? print(io, "no states") :
            @printf(io, "%d Markov states, %.4g to %.4g s", length(taus), first(taus), last(taus))
    end
end

"""
    clock_model(fit::PowerLawFit; tau0=fit.tau0, tau_max=..., kw...) -> ClockModel
    clock_model(fit::NoiseFit; tau0=fit.result.tau0, tau_max=..., kw...) -> ClockModel
    clock_model(h::AbstractDict; tau0, drift=nothing, flicker=true, kw...) -> ClockModel

Construct a [`ClockModel`](@ref) from a `PowerLawFit`, `NoiseFit`, or `Dict` of `h_α` coefficients.

- `tau0`: sample interval in s (inferred from `fit` when omitted).
- `tau_max`: upper horizon in s for Markov flicker bands.
- `drift=nothing`: include a drift state (default `q3 > 0`).
- `flicker=true`: keep Markov flicker states (`false` drops flicker FM and folds flicker PM into `R`).
"""
function clock_model(fit::PowerLawFit; tau0::Real=fit.tau0, tau_max::Real=_fit_tau_max(fit), kw...)
    isfinite(fit.tau0) || throw(ArgumentError(
        "clock_model: the fit has no sample interval; use clock_model(Dict(zip(fit.alphas, fit.h)); tau0)"))
    return clock_model(_powerlaw_h(fit); tau0=_fit_tau0(fit.tau0, tau0), tau_max, kw...)
end

_fit_tau_max(fit::PowerLawFit) = fit.source in POWERLAW_DEVIATIONS ? maximum(fit.x) : 1 / (2 * minimum(fit.x))
_fit_tau0(t0::Float64, tau0::Real) = isapprox(tau0, t0; rtol=1e-9) ? t0 : throw(ArgumentError(
    "clock_model: the fit was made at tau0 = $t0 s, not $tau0 s; leave tau0 out, or fit the record at that interval"))

function clock_model(h::AbstractDict; tau0::Real, drift::Union{Bool,Nothing}=nothing, flicker::Bool=true, kw...)
    hd = _powerlaw_h(h)
    h_alpha(alpha) = get(hd, alpha, 0.0)
    q3 = 8π^4 * h_alpha(-4)
    flicker || h_alpha(-1) <= 0 || h_alpha(0) > 0 || h_alpha(-2) > 0 || q3 > 0 || throw(ArgumentError(
        "clock_model: flicker = false leaves out the flicker FM, the only frequency noise of this fit, " *
        "and the model would have a frozen frequency; fit with alphas = [2, 0, -2] or keep flicker = true"))
    return ClockModel(; tau0, R=flicker ? h_alpha(2) / (8π^2 * tau0) : _reading_noise(hd, Float64(tau0)),
                      q1=h_alpha(0) / 2, q2=2π^2 * h_alpha(-2), q3, drift=drift === nothing ? q3 > 0 : drift,
                      flicker_fm=flicker ? h_alpha(-1) : 0.0, flicker_pm=flicker ? h_alpha(1) : 0.0, kw...)
end

function _model_var(dev::Symbol, hd::Dict{Int,Float64}, alphas::NTuple{N,Int}, m::Int, tau0::Float64) where {N}
    var_sum = 0.0
    for alpha in alphas
        h = get(hd, alpha, 0.0)
        h > 0 && (var_sum += h * _powerlaw_var(dev, alpha, m, tau0))
    end
    return var_sum
end

function _pm_handover(hd::Dict{Int,Float64}, tau0::Float64)
    dev = (get(hd, -3, 0.0) > 0 || get(hd, -4, 0.0) > 0) ? :hdev : :adev
    leads(m) = _model_var(dev, hd, (2, 1), m, tau0) > _model_var(dev, hd, (0, -1, -2, -3, -4), m, tau0)
    leads(1) || return 1
    lo, hi = 1, _PM_HANDOVER_MAX
    leads(hi) && return hi
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        leads(mid) ? (lo = mid) : (hi = mid)
    end
    return lo
end

function _reading_noise(hd::Dict{Int,Float64}, tau0::Float64)
    get(hd, 1, 0.0) > 0 || return get(hd, 2, 0.0) / (8π^2 * tau0)
    m = _pm_handover(hd, tau0)
    return _model_var(:adev, hd, (2, 1), m, tau0) * (m * tau0)^2 / 3
end

_powerlaw_tau0(m::ClockModel) = m.tau0

function _powerlaw_h(m::ClockModel)
    h = Dict(2 => 8π^2 * m.tau0 * m.R, 0 => 2m.q1, -2 => m.q2 / (2π^2))
    m.q3 > 0 && (h[-4] = m.q3 / (8π^4))
    m.flicker_fm > 0 && (h[-1] = m.flicker_fm)
    m.flicker_pm > 0 && (h[1] = m.flicker_pm)
    return h
end

"""
    state_transition(m::ClockModel, delta) -> Matrix{Float64}

State transition matrix `Φ(δ)` of shape `(n, n)` propagating `ClockModel` over step `delta` in s.
"""
function state_transition(m::ClockModel, delta::Real)
    np, n = _npoly(m), _nstates(m)
    Phi = Matrix{Float64}(I, n, n)
    Phi[1, 2] = delta
    if m.drift
        Phi[1, 3] = delta^2 / 2
        Phi[2, 3] = delta
    end
    n_fm = _band_len(m.fm_band)
    for j in 0:n_fm-1
        T = m.fm_band[1] * 10.0^j
        Phi[1, np + j + 1] = -T * expm1(-delta / T)
        Phi[np + j + 1, np + j + 1] = exp(-delta / T)
    end
    nf = np + n_fm
    for j in 0:_band_len(m.pm_band)-1
        T = m.pm_band[1] * 10.0^j
        Phi[nf + j + 1, nf + j + 1] = exp(-delta / T)
    end
    return Phi
end

"""
    process_noise(m::ClockModel, delta) -> Matrix{Float64}

Process noise covariance `Q(δ)` of shape `(n, n)` accumulated by `ClockModel` over step `delta` in s.
"""
function process_noise(m::ClockModel, delta::Real)
    (; q2, q3) = m
    q1 = m.q1 + _fm_q1(m)  # Match the sampled flicker level at τ₀.
    np, n = _npoly(m), _nstates(m)
    q11 = q1 * delta + q2 * delta^3 / 3 + q3 * delta^5 / 20
    q12 = q2 * delta^2 / 2 + q3 * delta^4 / 8
    q22 = q2 * delta + q3 * delta^3 / 3
    Q = zeros(n, n)
    Q[1, 1], Q[1, 2], Q[2, 1], Q[2, 2] = q11, q12, q12, q22
    if m.drift
        Q[1, 3] = Q[3, 1] = q3 * delta^3 / 6
        Q[2, 3] = Q[3, 2] = q3 * delta^2 / 2
        Q[3, 3] = q3 * delta
    end
    sigma2 = _fm_var(m)
    n_fm = _band_len(m.fm_band)
    for j in 0:n_fm-1
        T = m.fm_band[1] * 10.0^j
        Q[1, 1] += sigma2 * T^2 * _markov_g(delta / T)
        Q[1, np + j + 1] = Q[np + j + 1, 1] = sigma2 * T * expm1(-delta / T)^2
        Q[np + j + 1, np + j + 1] = -sigma2 * expm1(-2delta / T)
    end
    nf = np + n_fm
    pm2 = _pm_var(m)
    for j in 0:_band_len(m.pm_band)-1
        T = m.pm_band[1] * 10.0^j
        Q[nf + j + 1, nf + j + 1] = -pm2 * expm1(-2delta / T)
    end
    return Q
end
