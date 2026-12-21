# Frequency drift fitting (:linear, :quadratic, :log, :diffusion) and drift removal (SP1065 §5.21–5.22).

const DRIFT_MODELS = (:linear, :quadratic, :log, :diffusion)
const DRIFT_METHODS = (:frequency_fit, :phase_fit, :bisection, :second_difference, :four_point)

"""
Fitted frequency drift model `y(t)` with parameter standard errors, end-of-record `rate` in `1/day`,
and residuals. Models: `:linear`, `:quadratic`, `:log`, `:diffusion`.
"""
struct DriftFit
    "Drift model (`:linear`, `:quadratic`, `:log`, or `:diffusion`)."
    model::Symbol
    "Estimator in `DRIFT_METHODS`."
    method::Symbol
    "Fitted model parameters."
    coef::Vector{Float64}
    "Parameter standard errors (`NaN` if the method provides none)."
    stderr::Vector{Float64}
    "Drift rate `dy/dt` at the end of the record in `1/day`."
    rate::Float64
    "Standard error of `rate` in `1/day`."
    rate_stderr::Float64
    "Sample times in seconds."
    t::Vector{Float64}
    "Fractional frequency samples."
    y::Vector{Float64}
    "Fitted model evaluated at `t`."
    fit::Vector{Float64}
    "RMS residual over finite samples."
    rms::Float64
end

"""
    drift_fit(data; model=:linear, method=:frequency_fit) -> DriftFit

Fit a frequency drift model to `PhaseData` or `FrequencyData`.

- `model=:linear`: `:linear`, `:quadratic`, `:log`, or `:diffusion`.
- `method=:frequency_fit`: linear estimator (`:frequency_fit`, `:phase_fit`, `:bisection`,
  `:second_difference`, or `:four_point`).
"""
drift_fit(data::FrequencyData; model::Symbol=:linear, method::Symbol=:frequency_fit) =
    _drift_fit(Float64[], _f64(data.y), data.tau0, model, method)

drift_fit(data::PhaseData; model::Symbol=:linear, method::Symbol=:frequency_fit) =
    _drift_fit(_f64(data.x), _f64(FrequencyData(data).y), data.tau0, model, method)

function _drift_fit(x::Vector{Float64}, y::Vector{Float64}, tau0::Float64, model::Symbol, method::Symbol)
    model in DRIFT_MODELS ||
        throw(ArgumentError("drift_fit: model must be one of $(join(DRIFT_MODELS, ", ")), got :$model"))
    method in DRIFT_METHODS ||
        throw(ArgumentError("drift_fit: method must be one of $(join(DRIFT_METHODS, ", ")), got :$method"))
    method === :frequency_fit || model === :linear ||
        throw(ArgumentError("drift_fit: method :$method estimates a linear drift; model :$model takes :frequency_fit"))
    t = collect(0:length(y)-1) .* tau0
    ok = isfinite.(y)
    nok = count(ok)
    p = model === :linear ? 2 : 3
    nok > p || throw(ArgumentError("drift_fit: need more than $p measured samples, got $nok"))
    coef, se, rate_se =
        method === :frequency_fit     ? _drift_frequency_fit(model, t, y, ok) :
        method === :phase_fit         ? _drift_phase_fit(_drift_phase(x, y, tau0, method), tau0) :
        method === :bisection         ? _drift_bisection(t, y, ok) :
        method === :second_difference ? _drift_second_difference(t, y, ok, tau0) :
                                        _drift_four_point(_drift_phase(x, y, tau0, method), t, y, tau0)
    fit = _drift_eval(model, coef, t)
    rss = sum(abs2, (y[i] - fit[i] for i in eachindex(y) if ok[i]))
    return DriftFit(model, method, coef, se, _drift_rate(model, coef, t[end]) * 86400.0, rate_se * 86400.0,
                    t, y, fit, sqrt(rss / nok))
end

function _drift_frequency_fit(model::Symbol, t::Vector{Float64}, y::Vector{Float64}, ok::BitVector)
    p = model === :linear ? 2 : 3
    coef = model === :log ? _drift_log(t, y, ok) :
           model === :diffusion ? _drift_diffusion(t, y, ok) : _drift_poly(t, y, ok, p)
    (model === :log || model === :diffusion) && (coef = _gauss_newton(model, coef, t, y, ok))
    cov = _drift_cov(model, coef, t, y, ok)
    g = _drift_rate_grad(model, coef, t[end])
    rate_var = sum(g[i] * cov[i, j] * g[j] for i in 1:p, j in 1:p)
    return coef, [sqrt(max(cov[i, i], 0.0)) for i in 1:p], sqrt(max(rate_var, 0.0))
end

function _drift_cov(model::Symbol, coef::Vector{Float64}, t::Vector{Float64}, y::Vector{Float64}, ok::BitVector)
    fit = _drift_eval(model, coef, t)
    rss = sum(abs2, (y[i] - fit[i] for i in eachindex(y) if ok[i]))
    return (rss / (count(ok) - length(coef))) .* _inv_normal(_drift_jac(model, coef, t), ok)
end

function _drift_phase(x::Vector{Float64}, y::Vector{Float64}, tau0::Float64, method::Symbol)
    isempty(x) || return x
    all(isfinite, y) || throw(ArgumentError(
        "drift_fit: method :$method on a frequency record needs one without gaps; fill them with fillgaps first"))
    return _freq_to_phase(FrequencyData(y, tau0)).x
end

function _drift_phase_fit(x::Vector{Float64}, tau0::Float64)
    t = collect(0:length(x)-1) .* tau0
    ok = isfinite.(x)
    nok = count(ok)
    nok > 3 || throw(ArgumentError("drift_fit: method :phase_fit needs more than 3 measured phase samples, got $nok"))
    c = _drift_poly(t, x, ok, 3)
    cov = _drift_cov(:quadratic, c, t, x, ok)
    var_a = cov[2, 2] + 2tau0 * cov[2, 3] + tau0^2 * cov[3, 3]
    se = 2sqrt(max(cov[3, 3], 0.0))
    return [c[2] + c[3] * tau0, 2c[3]], [sqrt(max(var_a, 0.0)), se], se # SP1065 §5.22 discrete freq y(0) = x'(0) + ½τ₀x''(0)
end

function _range_mean(t::Vector{Float64}, y::Vector{Float64}, ok::BitVector, r::UnitRange{Int})
    n, sy, st = 0, 0.0, 0.0
    @inbounds for i in r
        ok[i] || continue
        n += 1
        sy += y[i]
        st += t[i]
    end
    return sy / n, st / n
end

function _drift_bisection(t::Vector{Float64}, y::Vector{Float64}, ok::BitVector)
    M = length(y)
    h = M ÷ 2
    y1, t1 = _range_mean(t, y, ok, 1:h)
    y2, t2 = _range_mean(t, y, ok, M-h+1:M)
    isfinite(y1) && isfinite(y2) ||
        throw(ArgumentError("drift_fit: method :bisection needs measured samples in both halves of the record"))
    b = (y2 - y1) / (t2 - t1)
    return [y1 - b * t1, b], [NaN, NaN], NaN
end

function _drift_second_difference(t::Vector{Float64}, y::Vector{Float64}, ok::BitVector, tau0::Float64)
    n, d = 0, 0.0
    @inbounds for i in 1:length(y)-1
        ok[i] && ok[i + 1] || continue
        n += 1
        d += y[i + 1] - y[i]
    end
    n > 0 || throw(ArgumentError("drift_fit: method :second_difference needs two measured samples in a row"))
    d /= n
    ss = 0.0
    @inbounds for i in 1:length(y)-1
        ok[i] && ok[i + 1] && (ss += abs2(y[i + 1] - y[i] - d))
    end
    se = n > 1 ? sqrt(ss / ((n - 1) * n)) / tau0 : NaN
    b = d / tau0
    i1 = findfirst(ok)::Int
    return [y[i1] - b * t[i1], b], [NaN, se], se
end

function _drift_four_point(x::Vector{Float64}, t::Vector{Float64}, y::Vector{Float64}, tau0::Float64)
    all(isfinite, x) || throw(ArgumentError(
        "drift_fit: method :four_point needs a record without gaps; fill them with fillgaps first"))
    N = length(x)
    n1 = max(1, round(Int, N / 10))
    r = n1 / N
    z = _detrend_core!(copy(x), :endpoint) # remove endpoint line to avoid sum cancellation
    b = 6 / (float(N)^3 * tau0^2 * r * (1 - r)) * (sum(z) - sum(view(z, n1+1:N-n1)) / (1 - 2r)) # SP1065 §5.21 decile 4-pt estimator
    return [sum(y) / length(y) - b * sum(t) / length(t), b], [NaN, NaN], NaN
end

"""
    detrend(data, f::DriftFit) -> typeof(data)

Remove the fitted frequency model of `f::DriftFit` from `PhaseData` or `FrequencyData`.
"""
function detrend(fd::FrequencyData, f::DriftFit)
    _check_fit(f, length(fd.y), fd.tau0)
    return FrequencyData(_f64(fd.y) .- f.fit, fd.tau0; source=fd.source, start=fd.start)
end

function detrend(pd::PhaseData, f::DriftFit)
    _check_fit(f, length(pd.x) - 1, pd.tau0)
    x = Vector{Float64}(pd.x)
    acc = 0.0
    @inbounds for i in eachindex(f.fit)
        acc += f.fit[i]
        x[i + 1] -= acc * pd.tau0
    end
    return PhaseData(x, pd.tau0; source=pd.source, start=pd.start)
end

function _check_fit(f::DriftFit, M::Int, tau0::Float64)
    length(f.fit) == M && (M < 2 || f.t[2] == tau0) ||
        throw(ArgumentError("detrend: the fit is of another record (its length or sample interval differs)"))
    return nothing
end

function _drift_eval(model::Symbol, c::Vector{Float64}, t::Vector{Float64})
    model === :linear    && return c[1] .+ c[2] .* t
    model === :quadratic && return c[1] .+ c[2] .* t .+ c[3] .* t .^ 2
    model === :log       && return c[1] .* log1p.(c[2] .* t) .+ c[3]
    return c[1] .+ c[2] .* sqrt.(t .+ c[3])
end

function _drift_rate(model::Symbol, c::Vector{Float64}, t::Float64)
    model === :linear    && return c[2]
    model === :quadratic && return c[2] + 2c[3] * t
    model === :log       && return c[1] * c[2] / (1 + c[2] * t)
    return c[2] / (2sqrt(t + c[3]))
end

function _drift_jac(model::Symbol, c::Vector{Float64}, t::Vector{Float64})
    ones_col = ones(length(t))
    model === :linear    && return hcat(ones_col, t)
    model === :quadratic && return hcat(ones_col, t, t .^ 2)
    model === :log       && return hcat(log1p.(c[2] .* t), c[1] .* t ./ (1 .+ c[2] .* t), ones_col)
    return hcat(ones_col, sqrt.(t .+ c[3]), c[2] ./ (2 .* sqrt.(t .+ c[3])))
end

function _gauss_newton(model::Symbol, c::Vector{Float64}, t, y, ok)
    rss(p) = sum(abs2(y[i] - f) for (i, f) in enumerate(_drift_eval(model, p, t)) if ok[i])
    best = rss(c)
    for _ in 1:8
        step, _ = _lsq(_drift_jac(model, c, t), y .- _drift_eval(model, c, t), ok)
        trial = c .+ step
        (model === :log ? trial[2] > 0 : trial[3] > -t[1]) || break
        v = rss(trial)
        v <= best * (1 + 1e-12) || break
        c, best = trial, min(v, best)
        maximum(abs.(step) ./ max.(abs.(c), floatmin())) < 1e-13 && break
    end
    return c
end

function _drift_rate_grad(model::Symbol, c::Vector{Float64}, t::Float64)
    model === :linear    && return [0.0, 1.0]
    model === :quadratic && return [0.0, 1.0, 2t]
    if model === :log
        u = 1 + c[2] * t
        return [c[2] / u, c[1] / u^2, 0.0]
    end
    s = sqrt(t + c[3])
    return [0.0, 1 / (2s), -c[2] / (4s^3)]
end

function _inv_normal(J::Matrix{Float64}, ok::BitVector)
    G = _gram(J, ok)
    sc = _col_scale(G)
    Ainv = _normal_inv(G, sc)
    return [Ainv[j, k] / (sc[j] * sc[k]) for j in axes(Ainv, 1), k in axes(Ainv, 2)]
end

function _drift_poly(t, y, ok, p)
    T = max(t[end], 1.0)
    u = t ./ T # normalized time for numerical conditioning
    X = p == 2 ? hcat(ones(length(t)), u) : hcat(ones(length(t)), u, u .^ 2)
    beta, _ = _lsq(X, y, ok)
    return p == 2 ? [beta[1], beta[2] / T] : [beta[1], beta[2] / T, beta[3] / T^2]
end

function _profile_min(rss::Function, lo::Float64, hi::Float64) # coarse grid + golden-section search
    grid = range(lo, hi; length=81)
    k = argmin([rss(g) for g in grid])
    a, b = grid[max(k - 1, 1)], grid[min(k + 1, length(grid))]
    phi = (sqrt(5) - 1) / 2
    c, d = b - phi * (b - a), a + phi * (b - a)
    fc, fd = rss(c), rss(d)
    for _ in 1:80
        if fc < fd
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = rss(c)
        else
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = rss(d)
        end
    end
    return (a + b) / 2
end

function _drift_log(t, y, ok) # profile likelihood over b in y = a ln(1 + b t) + c
    T, ones_col = max(t[end], 1.0), ones(length(t))
    rss(lb) = last(_lsq(hcat(log1p.((10.0^lb / T) .* t), ones_col), y, ok))
    b = 10.0^_profile_min(rss, -3.0, 4.0) / T
    a, c = first(_lsq(hcat(log1p.(b .* t), ones_col), y, ok))
    return [a, b, c]
end

function _drift_diffusion(t, y, ok)
    T, ones_col = max(t[end], 1.0), ones(length(t))
    rss(lc) = last(_lsq(hcat(ones_col, sqrt.(t .+ 10.0^lc * T)), y, ok))
    c = 10.0^_profile_min(rss, -4.0, 3.0) * T
    a, b = first(_lsq(hcat(ones_col, sqrt.(t .+ c)), y, ok))
    return [a, b, c]
end

_show_pm(s::Float64) = isnan(s) ? "" : " ± " * _show4g(s)

Base.show(io::IO, f::DriftFit) =
    print(io, "DriftFit(:", f.model, ", :", f.method, ", rate=", _show4g(f.rate), _show_pm(f.rate_stderr), " /day)")

function Base.show(io::IO, ::MIME"text/plain", f::DriftFit)
    names = f.model === :linear ? ("a", "b") : ("a", "b", "c")
    print(io, "DriftFit: ", f.model, " model by ", f.method, ", ", count(isfinite, f.y),
          " samples, rms residual ", _show4g(f.rms))
    for (name, c, s) in zip(names, f.coef, f.stderr)
        print(io, "\n  ", name, " = ", _show4g(c), _show_pm(s))
    end
    print(io, "\n  drift at end = ", _show4g(f.rate), _show_pm(f.rate_stderr), " per day")
end
