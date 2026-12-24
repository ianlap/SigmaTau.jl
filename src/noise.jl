# Power-law noise identification (lag-1 ACF + B1/R(n)), synthesis (Kasdin-Walter), and NNLS decomposition.

const NEFF_RELIABLE = 30  # min decimated points for lag-1 ACF test
const B1_MIN_POINTS = 6   # min averaged points for B1 test
const NNLS_M_MIN = 4      # min m for default NNLS grid

_lag1_reading(r1, d) = 2 - 2 * (d + r1 / (1 + r1)) # Riley & Greenhall (2004) lag-1 ACF reading
const _LAG1_FFM   = _lag1_reading((9log(3) - 16log(2)) / (8log(2)), 2)
const _LAG1_RWFM  = _lag1_reading(1 / 4, 2)
const _LAG1_RWFM3 = _lag1_reading(-1 / 3, 3)
const _LAG1_FWFM  = _lag1_reading((128log(2) - 81log(3)) / (27log(3) - 32log(2)), 3)
const _LAG1_RRFM  = _lag1_reading(13 / 33, 3)

const _NOISE_SYMBOLS = (:RRFM, :FWFM, :RWFM, :FFM, :WFM, :FPM, :WPM) # α = -4..2
const _NOISE_ALPHA = Dict(:WPM => 2, :FPM => 1, :WFM => 0, :FFM => -1, :RWFM => -2, :FWFM => -3, :RRFM => -4,
                          :WHPM => 2, :FLPM => 1, :WHFM => 0, :FLFM => -1) # includes legacy aliases

_noise_alpha(α::Integer) = Int(α)
_noise_alpha(s::Symbol) = haskey(_NOISE_ALPHA, s) ? _NOISE_ALPHA[s] :
    throw(ArgumentError("unknown noise type :$s; use an integer α or one of " * join(reverse(_NOISE_SYMBOLS), ", ")))
_noise_alpha(k) = throw(ArgumentError("a noise type is an integer α or a Symbol such as :WFM, got $(typeof(k))"))
_noise_symbol(α::Integer) = -4 <= α <= 2 ? _NOISE_SYMBOLS[α + 5] : :unknown
_noise_symbol(s::Symbol) = _noise_symbol(_noise_alpha(s))

"""
    identify_noise(data, m_values=Octave; dmin=0, dmax=2, remove_drift=true,
                   b1_length=:averaged, b1=true) -> Vector{Symbol}

Dominant power-law noise label at each `m` (`:WPM`..`:RWFM`, plus `:FWFM`/`:RRFM` for `dmax=3`),
using lag-1 ACF (Riley & Greenhall 2004) for `N ÷ m >= 30` and `B1`/`R(n)` below.

- `dmin=0`, `dmax=2`: minimum and maximum differencing order (`dmax=3` enables Hadamard noises).
- `remove_drift=true`: remove quadratic phase drift before differencing.
- `b1_length=:averaged`: sample count convention for the `B1` test (`:averaged` or `:record`).
- `b1=true`: enable the `B1`/`R(n)` fallback when decimated points are below 30.
"""
function identify_noise(x::Vector{Float64}, m_values::Vector{Int}; dmin::Int=0, dmax::Int=2,
                        remove_drift::Bool=true, b1_length::Symbol=:averaged, b1::Bool=true)
    _check_m(:identify_noise, m_values)
    b1_length in (:record, :averaged) ||
        throw(ArgumentError("b1_length must be :record or :averaged, got :$b1_length"))
    isempty(x) && return fill(:WFM, length(m_values))
    alphas, ok = _allfinite(x) ?
        _noise_alphas(_preprocess(x), m_values, dmin, dmax, remove_drift, b1_length, b1) :
        _gap_noise_alphas(x, false, m_values, dmin, dmax, remove_drift, b1_length, b1)
    return _fill_noise_symbols(alphas, ok, m_values)
end

identify_noise(data::PhaseData, m_values::AbstractVector{<:Integer}; kwargs...) =
    identify_noise(Vector{Float64}(data.x), collect(Int, m_values); kwargs...)
function identify_noise(data::FrequencyData, m_values::AbstractVector{<:Integer};
                        dmin::Int=0, dmax::Int=2, remove_drift::Bool=true,
                        b1_length::Symbol=:averaged, b1::Bool=true)
    ms = collect(Int, m_values)
    _check_m(:identify_noise, ms)
    b1_length in (:record, :averaged) ||
        throw(ArgumentError("b1_length must be :record or :averaged, got :$b1_length"))
    _allfinite(data.y) && return identify_noise(_freq_to_phase(data).x, ms;
        dmin=dmin, dmax=dmax, remove_drift=remove_drift, b1_length=b1_length, b1=b1)
    alphas, ok = _gap_noise_alphas(_f64(data.y), true, ms, dmin, dmax, remove_drift, b1_length, b1)
    return _fill_noise_symbols(alphas, ok, ms)
end

function _adev_at(x::Vector{Float64}, m::Int)
    N = length(x)
    M = N - 2m
    (m < 1 || M < 1) && return NaN
    s = 0.0
    @inbounds @simd for i in 1:M
        d = x[i + 2m] - 2.0 * x[i + m] + x[i]
        s += d * d
    end
    return sqrt(s / (2.0 * Float64(m)^2 * M))
end

function _hvar_at(x::Vector{Float64}, m::Int)
    N = length(x)
    M = N - 3m
    (m < 1 || M < 1) && return NaN
    s = 0.0
    @inbounds @simd for i in 1:M
        d = x[i + 3m] - 3.0 * x[i + 2m] + 3.0 * x[i + m] - x[i]
        s += d * d
    end
    return s / (6.0 * Float64(m)^2 * M)
end

function _var_y_ov(x::Vector{Float64}, m::Int)
    L = length(x) - m
    (m < 1 || L < 2) && return NaN
    inv_m = 1.0 / m
    s = 0.0
    @inbounds @simd for j in 1:L
        s += (x[j + m] - x[j]) * inv_m
    end
    mu = s / L
    ss = 0.0
    @inbounds @simd for j in 1:L
        d = (x[j + m] - x[j]) * inv_m - mu
        ss += d * d
    end
    return ss / (L - 1)
end

function _mdev_at(cs::Vector{Float64}, m::Int)
    N = length(cs) - 1
    M = N - 3m + 1
    (m < 1 || M < 1) && return NaN
    s = 0.0
    @inbounds @simd for j in 1:M
        d = cs[j + 3m] - 3.0 * cs[j + 2m] + 3.0 * cs[j + m] - cs[j]
        s += d * d
    end
    return sqrt(s / (2.0 * Float64(m)^4 * M))
end

_rn_adev_mdev_at(x_rn::Vector{Float64}, cs_rn::Vector{Float64}, m_eval::Int) =
    (_mdev_at(cs_rn, m_eval), _adev_at(x_rn, m_eval))

function _rn_cached!(cache::Dict{Int,Tuple{Float64,Float64}},
                     x_rn::Vector{Float64}, cs_rn::Vector{Float64}, m_eval::Int)
    haskey(cache, m_eval) && return cache[m_eval]
    val = _rn_adev_mdev_at(x_rn, cs_rn, m_eval)
    cache[m_eval] = val
    return val
end

"""
Per-`m` integer noise slopes `(alphas, ok)`: lag-1 ACF for `N ÷ m >= 30`, anchored `B1`/`R(n)` below
(`few` anchors at `N ÷ 30` and uses `R(n)` to retain PM).
"""
function _noise_alphas(x_clean::Vector{Float64}, m_values::Vector{Int}, dmin::Int, dmax::Int,
                       remove_drift::Bool, b1_length::Symbol, b1::Bool)
    N = length(x_clean)
    alphas, ok = Vector{Int}(undef, length(m_values)), falses(length(m_values))
    x_rn = Float64[]
    cs_rn = Float64[]
    rn_cache = Dict{Int,Tuple{Float64,Float64}}()
    anchor_set = false
    anchor = 0
    last_mr, last_b1_alpha = 0, NaN
    for (k, m) in enumerate(m_values)
        N_eff = N ÷ m
        alpha = NaN
        lag1 = N_eff >= NEFF_RELIABLE
        few = !lag1 && b1_length === :averaged && N >= NEFF_RELIABLE
        mr = lag1 || b1_length !== :averaged ? m : clamp(N ÷ B1_MIN_POINTS, 1, m)
        if lag1 && m == 1
            isempty(x_rn) && (x_rn = remove_drift ? _noise_detrend(x_clean) : x_clean)
            alpha = _noise_id_lag1acf(x_rn, 1, dmin, dmax; detrend=false)[1]
        elseif lag1
            alpha = _noise_id_lag1acf(x_clean, m, dmin, dmax; detrend=remove_drift)[1]
        elseif b1 || !few
            if mr == last_mr
                alpha = last_b1_alpha
            else
                alpha = Float64(_noise_id_b1rn(x_clean, mr; detrend=remove_drift, b1_length=b1_length)[1])
                last_mr, last_b1_alpha = mr, alpha
            end
        end
        if few
            if !anchor_set
                a, o = _noise_alphas(x_clean, [N ÷ NEFF_RELIABLE], dmin, dmax, remove_drift, b1_length, b1)
                anchor = o[1] ? a[1] : 2
                anchor_set = true
            end
            b1 || (alpha = Float64(anchor))
            pm = NaN
            if anchor >= 1 && m >= 16
                mw = N_eff >= B1_MIN_POINTS ? m : min(m, N ÷ 4)
                isempty(x_rn) && (x_rn = remove_drift ? _noise_detrend(x_clean) : x_clean)
                isempty(cs_rn) && (cs_rn = _prefix_sums_detrended(x_rn))
                md, ad = _rn_cached!(rn_cache, x_rn, cs_rn, mw)
                if !isnan(md)
                    white = !_rn_flicker(md, ad, mw)
                    (N_eff >= B1_MIN_POINTS ? _rn_pm(md, ad, mw) : white) && (pm = white ? 2.0 : 1.0)
                end
            elseif anchor >= 1 && alpha >= 0.5
                pm = alpha
            end
            alpha = isnan(pm) ? min(alpha, 0.0) : pm
        elseif alpha >= 0.5 && mr >= 4
            isempty(x_rn) && (x_rn = remove_drift ? _noise_detrend(x_clean) : x_clean)
            isempty(cs_rn) && (cs_rn = _prefix_sums_detrended(x_rn))
            md, ad = _rn_cached!(rn_cache, x_rn, cs_rn, mr)
            if mr >= 16 && _rn_fm(md, ad, mr)
                alpha = 0.0
            elseif lag1 && alpha >= 1.5 && _rn_flicker(md, ad, mr)
                alpha = 1.0
            end
        end
        isnan(alpha) && continue
        alphas[k] = few ? Int(alpha) : _lag1_label(alpha, m, dmax >= 3 ? -4 : -2)
        ok[k] = true
    end
    return alphas, ok
end

function _lag1_label(alpha::Real, m::Int, amin::Int)
    m == 1 && return round(Int, clamp(alpha, amin, 2))
    amin <= -4 && alpha < (_LAG1_FWFM + _LAG1_RRFM) / 2 && return -4
    amin <= -3 && alpha < (_LAG1_RWFM3 + _LAG1_FWFM) / 2 && return -3
    alpha < (_LAG1_FFM + _LAG1_RWFM) / 2 && return -2
    alpha < _LAG1_FFM / 2 && return -1
    return round(Int, clamp(alpha, 0.0, 2.0))
end

function _fill_noise_symbols(alphas::Vector{Int}, ok::AbstractVector{Bool}, m_values::AbstractVector{<:Integer})
    n = length(alphas)
    noises = Vector{Symbol}(undef, n)
    any(ok) || return fill!(noises, :WFM)
    for k in 1:n
        j = k
        if !ok[k]
            best = Inf
            for i in 1:n
                ok[i] || continue
                dist = abs(log(m_values[i] / m_values[k]))
                if dist < best || (dist == best && m_values[i] < m_values[j])
                    best, j = dist, i
                end
            end
        end
        noises[k] = _NOISE_SYMBOLS[alphas[j] + 5]
    end
    return noises
end

function _preprocess(x::Vector{Float64})
    mu = mean(x)
    s = std(x; mean=mu)
    (s == 0 || s <= eps() * maximum(abs, x)) && return x
    thr, nkeep = 5.0 * s, 0
    @inbounds @simd for v in x
        nkeep += abs(v - mu) < thr ? 1 : 0
    end
    nkeep == length(x) && return x
    out, j = Vector{Float64}(undef, nkeep), 1
    @inbounds for v in x
        if abs(v - mu) < thr
            out[j] = v
            j += 1
        end
    end
    return out
end

function _noise_detrend!(r::Vector{Float64}) # in-place closed-form centered quadratic detrend with 1 refinement pass
    N = length(r)
    (N < 3 || !_allfinite(r)) && return _remove_quadratic(r)
    n = Float64(N)
    mu = (N - 1) / 2
    S2 = n * (n^2 - 1) / 12
    S4 = n * (n^2 - 1) * (3n^2 - 7) / 240
    det = N * S4 - S2^2
    for _ in 1:2
        a = b = c = 0.0
        @inbounds @simd for i in 1:N
            t = (i - 1) - mu
            a += r[i]
            b += t * r[i]
            c += t * t * r[i]
        end
        c0, c1, c2 = (S4 * a - S2 * c) / det, b / S2, (N * c - S2 * a) / det
        @inbounds @simd for i in 1:N
            t = (i - 1) - mu
            r[i] -= c0 + (c1 + c2 * t) * t
        end
    end
    return r
end

function _noise_detrend(x::Vector{Float64}) # closed-form centered quadratic detrend with 1 refinement pass
    (length(x) < 3 || !_allfinite(x)) && return _remove_quadratic(x)
    return _noise_detrend!(copy(x))
end

function _noise_id_lag1acf(x::Vector{Float64}, m::Int, dmin::Int=0, dmax::Int=2; detrend::Bool=true)
    xd = m > 1 ? (detrend ? _noise_detrend!(x[1:m:end]) : x[1:m:end]) :
                 (detrend ? _noise_detrend(x) : x)
    length(xd) < 5 && return (NaN, 0, 0, NaN)
    d = 0
    while true
        r1 = _lag1_acf(xd)
        rho = r1 / (1 + r1)
        if d >= dmin && (rho < 0.25 || d >= dmax)
            alpha = 2 - 2 * (rho + d)
            return isnan(alpha) ? (NaN, 0, d, rho) : (alpha, round(Int, alpha), d, rho)
        end
        xd = diff(xd)
        d += 1
        length(xd) < 5 && return (NaN, 0, d, NaN)
    end
end

function _lag1_acf(x::Vector{Float64})
    N = length(x)
    N < 2 && return NaN
    s = raw = 0.0
    @inbounds @simd for v in x
        s += v
        raw += v * v
    end
    mu = s / N
    ssx = num = 0.0
    @inbounds @simd for i in 1:N-1
        di = x[i] - mu
        ssx += di * di
        num += di * (x[i + 1] - mu)
    end
    d_last = x[N] - mu
    ssx += d_last * d_last
    (ssx == 0.0 || (raw > 0 && ssx <= eps(Float64) * raw)) && return NaN
    return num / ssx
end

function _noise_id_b1rn(x::Vector{Float64}, m::Int; detrend::Bool=true, b1_length::Symbol=:averaged)
    xr = detrend ? _noise_detrend(x) : x
    mus, alphas = (1, 0, -1, -2), (-2, -1, 0, 2)
    N = length(xr)
    r = (N - 1) / Float64(m)
    if detrend && b1_length === :averaged && N > 3m && r >= 5.0
        hv = _hvar_at(xr, m)
        vy = _var_y_ov(xr, m)
        (isnan(hv) || hv <= 0 || isnan(vy)) && return (NaN, -2, NaN)
        B1 = vy / hv
        b1s = (_b1_hadamard_theory(r, 1), _b1_hadamard_theory(r, 0),
               _b1_hadamard_theory(r, -1), _b1_hadamard_theory(r, -2))
        ad_rn = NaN
    else
        xd = xr[1:m:end]
        avar = _adev_at(xd, 1)^2 / Float64(m)^2
        n_avg = length(xd) - 1
        n_avg < 1 && return (NaN, -2, NaN)
        Nav = b1_length === :averaged ? n_avg : N - 1
        (Nav < 2 || isnan(avar) || avar <= 0) && return (NaN, -2, NaN)
        y_bar = Vector{Float64}(undef, n_avg)
        @inbounds for j in 1:n_avg
            y_bar[j] = (xd[j + 1] - xd[j]) / m
        end
        B1 = var(y_bar) / avar
        b1s = (_b1_theory(Nav, 1), _b1_theory(Nav, 0), _b1_theory(Nav, -1), _b1_theory(Nav, -2))
        ad_rn = sqrt(avar)
    end
    mu_best, alpha_int = mus[end], alphas[end]
    for i in 1:(length(mus) - 1)
        if B1 > sqrt(b1s[i] * b1s[i + 1])
            mu_best = mus[i]
            alpha_int = alphas[i]
            break
        end
    end
    if mu_best == -2
        isnan(ad_rn) && (ad_rn = _adev_at(xr, m))
        alpha_int = _rn_flicker(_mdev_at(_prefix_sums_detrended(xr), m), ad_rn, m) ? 1 : 2
    end
    return (alpha_int, mu_best, B1)
end

_rn_flicker(md::Float64, ad::Float64, m::Int) =
    !(isnan(md) || !(ad > 0)) && (md / ad)^2 > sqrt(_rn_theory(m, 0) * _rn_theory(m, -1))
_rn_fm(md::Float64, ad::Float64, m::Int) = ad > 0 && (md / ad)^2 > sqrt(_rn_theory(m, -1) / 2)
_rn_pm(md::Float64, ad::Float64, m::Int) = ad > 0 && (md / ad)^2 < (1 / m + 0.5) / 2

function _b1_theory(N::Int, mu::Int) # SP1065 §5.7 Eq. (48)
    mu ==  2 && return N * (N + 1) / 6
    mu ==  1 && return N / 2
    mu ==  0 && return N * log(N) / (2 * (N - 1) * log(2))
    mu == -1 && return 1.0
    mu == -2 && return (N^2 - 1) / (1.5 * N * (N - 1))
    return (N * (1 - N^mu)) / (2 * (N - 1) * (1 - 2^mu))
end

function _b1_hadamard_theory(r::Float64, mu::Int) # fit to E[var_ov(y_det)] / E[hvar_ov] for r = (N-1)/m >= 5, within 5 %
    mu ==  1 && return 0.4220 * r - 1.5447 + 1.4323 / r
    mu ==  0 && return 0.9438 * log(r) - 0.8030 - 0.0493 / r
    mu == -1 && return 1.0 - 1.6943 / r - 1.6451 / r^2
    return 0.60
end

function _rn_theory(af::Int, b::Int) # SP1065 §5.10 Eq. (51)
    b ==  0 && return 1.0 / af
    b == -1 && return (3 * log(256 / 27) / (8π^2)) / ((1.038 + 3 * log(π * af)) / (4π^2))
    return 1.0
end

function _gen_powerlaw_y(alpha::Real, N::Int; rng=nothing) # Kasdin & Walter (1992) (1 - z^-1)^(α/2)
    w = rng === nothing ? randn(N) : randn(rng, N)
    h = Vector{Float64}(undef, N)
    h[1] = 1.0
    @inbounds for k in 1:N-1
        h[k + 1] = h[k] * (k - 1 - alpha / 2) / k
    end
    y = real.(ifft(fft(vcat(w, zeros(N))) .* fft(vcat(h, zeros(N)))))[1:N]
    return y .- (sum(y) / N)
end

_measure_sigma1(y::Vector{Float64}, tau0::Float64) = _adev_core(cumsum(y) .* tau0, [1], tau0)[1]
_by_alpha(d::AbstractDict) = sort!(collect(d); by=kv -> (_noise_alpha(kv[1]), string(kv[1])))

function _noise_gen_y(N::Int, tau0::Float64, sigma1::AbstractDict, h::AbstractDict; rng=nothing)
    !isempty(sigma1) && !isempty(h) && throw(ArgumentError("noise_gen: pass either `sigma1` or `h`, not both"))
    isempty(sigma1) && isempty(h) && throw(ArgumentError("noise_gen: noise mixture is empty; pass `sigma1` or `h`"))
    N >= 4 || throw(ArgumentError("noise_gen: N must be ≥ 4 (got $N)"))
    tau0 > 0 || throw(ArgumentError("noise_gen: tau0 must be > 0 (got $tau0)"))
    check(α, v, what) = begin
        -4 <= α <= 2 || throw(ArgumentError("noise_gen: α must be ∈ {-4,…,2}, got $α"))
        v >= 0 || throw(ArgumentError("noise_gen: $what values must be ≥ 0, got $v for α=$α"))
    end
    y_total = zeros(Float64, N)
    if !isempty(sigma1)
        for (key, s) in _by_alpha(sigma1)
            α = _noise_alpha(key)
            check(α, s, "σ")
            s == 0 && continue
            y_raw = _gen_powerlaw_y(α, N; rng=rng)
            s_raw = _measure_sigma1(y_raw, tau0)
            s_raw > 0 && (y_total .+= y_raw .* (Float64(s) / s_raw))
        end
    else
        for (key, hα) in _by_alpha(h)
            α = _noise_alpha(key)
            check(α, hα, "h")
            hα == 0 && continue
            y_raw = _gen_powerlaw_y(α, N; rng=rng)
            y_total .+= y_raw .* sqrt(Float64(hα) / (2 * tau0 * (2π * tau0)^α))
        end
    end
    return y_total
end

"""
    noise_gen(::Type{PhaseData}, N, tau0; sigma1=Dict(), h=Dict(), rng=nothing) -> PhaseData
    noise_gen(::Type{FrequencyData}, N, tau0; sigma1=Dict(), h=Dict(), rng=nothing) -> FrequencyData

Synthesize power-law clock noise `S_y(f) = Σ h_α f^α` (`α ∈ -4..2`) via Kasdin-Walter filtering.

- `sigma1=Dict()`: exact `σ_y(tau0)` per component, keyed by `α` or noise `Symbol`.
- `h=Dict()`: PSD coefficients `h_α`, keyed by `α` or noise `Symbol` (pass `sigma1` or `h`, not both).
- `rng=nothing`: optional random number generator.
"""
function noise_gen(::Type{PhaseData}, N::Int, tau0::Real;
                   sigma1::AbstractDict=Dict{Int,Float64}(), h::AbstractDict=Dict{Int,Float64}(), rng=nothing)
    t0 = Float64(tau0)
    return PhaseData(cumsum(_noise_gen_y(N, t0, sigma1, h; rng=rng)) .* t0, t0)
end

function noise_gen(::Type{FrequencyData}, N::Int, tau0::Real;
                   sigma1::AbstractDict=Dict{Int,Float64}(), h::AbstractDict=Dict{Int,Float64}(), rng=nothing)
    t0 = Float64(tau0)
    return FrequencyData(_noise_gen_y(N, t0, sigma1, h; rng=rng), t0)
end

function _nnls_exact(A::AbstractMatrix{<:Real}, b::AbstractVector{<:Real}) # exact active-set enumeration (n <= 20)
    n = size(A, 2)
    n <= 20 || throw(ArgumentError("_nnls_exact: $n columns exceeds the exhaustive-enumeration cap of 20"))
    size(A, 1) == length(b) || throw(DimensionMismatch(
        "_nnls_exact: A has $(size(A, 1)) rows but b has $(length(b)) entries"))
    Af, bf = Matrix{Float64}(A), Vector{Float64}(b)
    best_a, best_r = zeros(n), sum(abs2, bf)
    for mask in 1:((1 << n) - 1)
        S = [j for j in 1:n if (mask >> (j - 1)) & 1 == 1]
        AS = Af[:, S]
        aS = try
            AS \ bf
        catch
            continue
        end
        (all(isfinite, aS) && all(>=(0.0), aS)) || continue
        r = sum(abs2, AS * aS .- bf)
        if r < best_r
            best_r = r
            fill!(best_a, 0.0)
            best_a[S] = aS
        end
    end
    return best_a, best_r
end

function _nnls_family(dev::Symbol)
    (dev === :mdev || dev === :mhdev || dev === :mhtotdev) && return :modified
    dev === :hdev && return :unmodified
    throw(ArgumentError("noise_id_nnls: unsupported deviation $dev; expected :mdev, :mhdev, :hdev or :mhtotdev"))
end

_nnls_diff_order(dev::Symbol) = dev === :mdev ? 2 : 3
_nnls_mu(family::Symbol, alpha::Int) = family === :modified ? -alpha - 1.0 : (alpha >= 1 ? -2.0 : -alpha - 1.0)

function _nnls_default_alphas(dev::Symbol)
    fam = _nnls_family(dev)
    _nnls_diff_order(dev) == 2 && return fam === :modified ? [2, 1, 0, -1, -2] : [2, 0, -1, -2]
    return fam === :modified ? [2, 1, 0, -1, -2, -3, -4] : [2, 0, -1, -2, -3, -4]
end

function _nnls_deviation(dev::Symbol, data::PhaseData, ms::Vector{Int})
    dev === :mdev     && return mdev(data, ms; ci=false)
    dev === :mhdev    && return mhdev(data, ms; ci=false)
    dev === :hdev     && return hdev(data, ms; ci=false)
    dev === :mhtotdev && return mhtotdev(data, ms; ci=false, correct_bias=false)
    throw(ArgumentError("noise_id_nnls: unsupported deviation $dev"))
end

function _nnls_weighted(K::Matrix{Float64}, v::Vector{Float64}, w::Vector{Float64})
    sw = sqrt.(w)
    A = sw .* K
    d = [sqrt(sum(abs2, @view A[:, j])) for j in axes(A, 2)]
    all(dj -> isfinite(dj) && dj > 0, d) || throw(ArgumentError("degenerate power-law basis column"))
    a, rss = _nnls_exact(A ./ d', sw .* v)
    return a ./ d, rss
end

function _nnls_edf_weights(dev::Symbol, K::Matrix{Float64}, v::Vector{Float64},
                           αs::Vector{Int}, ms::Vector{Int}, taus::Vector{Float64},
                           Ns::Vector{Int}, t0::Float64)
    a0, _ = _nnls_weighted(K, v, 1.0 ./ v .^ 2)
    w = Vector{Float64}(undef, length(v))
    for k in eachindex(v)
        best_j, best_val = 1, K[k, 1] * a0[1]
        for j in 2:length(a0)
            val = K[k, j] * a0[j]
            if val > best_val
                best_j, best_val = j, val
            end
        end
        ν = _calc_edf_at(dev, αs[best_j], ms[k], taus[k], Ns[k], (Ns[k] - 1) * t0)
        w[k] = (isfinite(ν) && ν > 0 ? ν / 2 : 1.0) / v[k]^2
    end
    return w
end

"""
    noise_id_nnls(data, m_values=Int[]; deviation=:mhdev, alphas=..., weights=:edf) -> NamedTuple

Nonnegative least-squares decomposition of `σ²(τ) ≈ Σ a_i (τ/τ₀)^μ(α_i)`.
Returns `(deviation, tau, var, fit, alphas, noise_types, amplitudes, contributions, dominant, residual, weights)`.

- `deviation=:mhdev`: deviation family (`:mdev`, `:mhdev`, `:hdev`, or `:mhtotdev`).
- `alphas`: integer power-law exponents `α` (default all convergent exponents for `deviation`).
- `weights=:edf`: `:edf` (χ² variance weights), `:relative` (`1/σ⁴`), or an explicit positive vector.
"""
function noise_id_nnls(data::PhaseData, m_values::AbstractVector{<:Integer}=Int[];
                       deviation::Symbol=:mhdev,
                       alphas::AbstractVector{<:Integer}=_nnls_default_alphas(deviation),
                       weights::Union{Symbol,AbstractVector{<:Real}}=:edf)
    x, t0 = _f64(data.x), data.tau0
    ms = isempty(m_values) ? filter(>=(NNLS_M_MIN), _default_m_values(length(x), deviation)) : collect(Int, m_values)
    isempty(ms) && throw(ArgumentError(
        "noise_id_nnls: record of $(length(x)) samples is too short for the default " *
        "m ≥ $NNLS_M_MIN grid; pass `m_values` explicitly"))
    fam = _nnls_family(deviation)
    αs = Int.(collect(alphas))
    isempty(αs) && throw(ArgumentError("noise_id_nnls: `alphas` is empty"))
    αmin = _nnls_diff_order(deviation) == 2 ? -2 : -4
    for α in αs
        α <= 2 || throw(ArgumentError("noise_id_nnls: α = $α exceeds the α = 2 ceiling"))
        α >= αmin || throw(ArgumentError(
            "noise_id_nnls: $deviation does not converge at α = $α — its " *
            "$(_nnls_diff_order(deviation))-difference kernel requires α ≥ $αmin. " *
            "Use a Hadamard-family estimator (:hdev, :mhdev, :mhtotdev) for α < -2."))
    end
    μs = [_nnls_mu(fam, α) for α in αs]
    length(unique(μs)) == length(μs) || throw(ArgumentError(
        "noise_id_nnls: the requested basis is degenerate for $deviation — α = $αs map to " *
        "response exponents μ = $μs. The unmodified family cannot separate WPM (α=2) from FPM (α=1); " *
        "drop one of them."))
    res = _nnls_deviation(deviation, PhaseData(x, t0), ms)
    keep = findall(k -> isfinite(res.dev[k]) && res.dev[k] > 0, eachindex(res.dev))
    length(keep) >= length(αs) || throw(ArgumentError(
        "noise_id_nnls: only $(length(keep)) usable τ points for a $(length(αs))-column basis; " *
        "shorten `alphas` or lengthen the record"))
    taus, v = res.tau[keep], res.dev[keep] .^ 2
    K = [(taus[k] / t0)^μs[j] for k in eachindex(taus), j in eachindex(μs)]
    w = if weights isa AbstractVector
        length(weights) == length(keep) || throw(DimensionMismatch(
            "noise_id_nnls: `weights` has $(length(weights)) entries, expected $(length(keep))"))
        Float64.(collect(weights))
    elseif weights === :relative
        1.0 ./ v .^ 2
    elseif weights === :edf
        Ns = [_gap_equivalent_n(deviation, ms[k], res.neff[k]) for k in keep]
        _nnls_edf_weights(deviation, K, v, αs, ms[keep], taus, Ns, t0)
    else
        throw(ArgumentError("noise_id_nnls: unknown weights $weights; expected :edf, :relative or a vector"))
    end
    all(wk -> isfinite(wk) && wk > 0, w) || throw(ArgumentError("noise_id_nnls: weights must be finite and positive"))
    a, rss = _nnls_weighted(K, v, w)
    contrib = K .* a'
    dom = [_noise_symbol(αs[argmax(@view contrib[k, :])]) for k in eachindex(taus)]
    return (; deviation, tau=taus, var=v, fit=vec(sum(contrib; dims=2)),
            alphas=αs, noise_types=_noise_symbol.(αs), amplitudes=a,
            contributions=contrib, dominant=dom, residual=rss, weights=w)
end

noise_id_nnls(data::FrequencyData, m_values::AbstractVector{<:Integer}=Int[]; kwargs...) =
    noise_id_nnls(_freq_to_phase(data), m_values; kwargs...)
