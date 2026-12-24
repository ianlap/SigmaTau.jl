# TimescaleResult type, shared ensemble helpers, and timescale() entry point.

"""
Output of [`timescale`](@ref): each clock's phase `x` in s, frequency `y`, `weights`,
prediction `error` in s, and estimated phase `xhat` in s.
"""
struct TimescaleResult
    "Timescale algorithm (`:ewfa`, `:at1`, `:at2`, `:greenhall`, `:jones_tryon`, or `:stein`)."
    algorithm::Symbol
    "Input multi-clock comparisons."
    comparisons::ClockComparisons
    "Sample times in seconds."
    t::Vector{Float64}
    "Clock minus timescale phase `(N, K)` in seconds."
    x::Matrix{Float64}
    "Clock fractional frequency relative to the timescale `(N, K)`."
    y::Matrix{Float64}
    "Clock weights `(N, K)` (`NaN` for `:jones_tryon`)."
    weights::Matrix{Float64}
    "One-step prediction errors `(N, K)` in seconds."
    error::Matrix{Float64}
    "Estimated clock phase relative to the timescale `(N, K)` in seconds."
    xhat::Matrix{Float64}
end

function Base.show(io::IO, ::MIME"text/plain", r::TimescaleResult)
    n, k = size(r.x)
    print(io, uppercase(String(r.algorithm)), " timescale from ", k, " clocks, ", n, " samples")
    @printf(io, "\n  final weights %s", join((@sprintf("%.3f", w) for w in r.weights[end, :]), ", "))
end

"""
    timescale_phase(r::TimescaleResult) -> PhaseData{Float64}

Reference minus timescale phase `x_i - z_i` in s (`NaN` where no clock is read).
"""
function timescale_phase(r::TimescaleResult)
    c, x = r.comparisons.x, r.x
    N, k = size(c)
    u = Vector{Float64}(undef, N)
    @inbounds for n in 1:N
        val = NaN
        for i in 1:k
            if isfinite(c[n, i]) && isfinite(x[n, i])
                val = x[n, i] - c[n, i]
                break
            end
        end
        u[n] = val
    end
    return PhaseData(u, r.comparisons.tau0; source=uppercase(String(r.algorithm)))
end

"""
    implicit_mean(r::TimescaleResult, truth) -> PhaseData{Float64}

Implicit ensemble mean `Σ a_i (truth_i - xhat_i)` in s for a `:greenhall` timescale
against simulated `truth` `(N, 3, K)`.
"""
function implicit_mean(r::TimescaleResult, truth::AbstractArray{<:Real,3})
    r.algorithm === :greenhall ||
        throw(ArgumentError("implicit_mean: the implicit mean belongs to :greenhall, not :$(r.algorithm)"))
    size(truth, 1) == size(r.weights, 1) && size(truth, 3) == size(r.weights, 2) ||
        throw(ArgumentError(
            "implicit_mean: truth is $(size(truth)), the scale has $(size(r.weights, 1)) samples and " *
            "$(size(r.weights, 2)) clocks"))
    m = Vector{Float64}(undef, size(r.weights, 1))
    @inbounds for n in axes(r.weights, 1)
        s = 0.0
        for i in axes(r.weights, 2)
            w = r.weights[n, i]
            w == 0.0 && continue # avoid 0 * NaN for unstarted clocks
            s += w * (truth[n, 1, i] - r.xhat[n, i])
        end
        m[n] = s
    end
    return PhaseData(m, r.comparisons.tau0; source="IEM")
end

function _middle!(s::AbstractVector{Float64})
    sort!(s) # manual median for juliac --trim
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

_middle(v::Vector{Float64}) = _middle!(copy(v))

function _cap_weights!(w::Vector{Float64}, wmax::Float64, capped::Vector{Bool})
    fill!(capped, false)
    k = length(w)
    while true
        excess = 0.0
        n_over = 0
        @inbounds for i in 1:k
            if w[i] > wmax
                excess += w[i]
                n_over += 1
                w[i] = wmax
                capped[i] = true
            end
        end
        n_over == 0 && return w
        excess -= wmax * n_over # redistribute excess weight proportionally to uncapped active clocks
        fsum = 0.0
        has_free = false
        @inbounds for i in 1:k
            if !capped[i] && w[i] > 0.0
                fsum += w[i]
                has_free = true
            end
        end
        has_free || return w
        @inbounds for i in 1:k
            if !capped[i] && w[i] > 0.0
                w[i] += (excess * w[i]) / fsum
            end
        end
    end
end

_cap_weights!(w::Vector{Float64}, wmax::Float64) = _cap_weights!(w, wmax, Vector{Bool}(undef, length(w)))

"""
    timescale(cc::ClockComparisons; algorithm=:at1, tau_min=nothing, memory=20*86400.0,
              init_sigma=nothing, bias=:exact, wmax=1.0, outlier=Inf, models=nothing, pivot=1,
              steps=false, step_threshold=5.0, lmax=nothing, step_inflate=4.0) -> TimescaleResult

Form a causal ensemble timescale from multi-clock phase comparisons `cc`.

- `algorithm=:at1`: `:ewfa`, `:at1`, `:at2`, `:greenhall`, `:jones_tryon`, or `:stein`.
- `tau_min=nothing`: per-clock white-to-RWFM crossover in s for AT1/AT2 (estimated causally online when `nothing`; pass it for daily readings with minima of a few days).
- `memory=20*86400.0`: exponential averaging time in s for AT1/AT2 variance estimates (never silently shortened; warms up causally until `memory` is reached).
- `init_sigma=nothing`: optional starting ADEV or HDEV per clock at the reading interval (sets `ε_i^2 = τ^2 σ_y^2(τ)`); if at most one starting clock is `NaN`, it starts at the median known variance until N-cornered hat seeding replaces it at reading 12 (with two or more `NaN`, equal weights run until reading 12); late clocks with a value join after their second reading.
- `bias=:exact`: prediction-error bias compensation (`:exact` unbiased `(1 - w_i)` scaling, or `:paper` for Weiss & Weissert Eq. 6).
- `wmax=1.0`: maximum weight allowed for any single clock (`1/K <= wmax <= 1`).
- `outlier=Inf`: σ-threshold for AT1/AT2 outlier exclusion.
- `models=nothing`: per-clock `ClockModel` vector (required for Kalman scales).
- `pivot=1`: 1-based pivot clock index for Kalman scales.
- `steps=false`: `:at2` frequency-step detection (`false`, `:best`, or `:real`).
- `step_threshold=5.0`, `lmax=nothing`, `step_inflate=4.0`: step-detector threshold, max lag, and variance inflation.
"""
function timescale(cc::ClockComparisons; algorithm::Symbol=:at1,
                   tau_min::Union{Nothing,Real,AbstractVector{<:Real}}=nothing,
                   memory::Real=20 * 86400.0,
                   init_sigma::Union{Nothing,AbstractVector{<:Real}}=nothing,
                   bias::Symbol=:exact, wmax::Real=1.0,
                   outlier::Real=Inf, models::Union{Nothing,AbstractVector{ClockModel}}=nothing,
                   pivot::Integer=1, steps::Union{Bool,Symbol}=false, step_threshold::Real=5.0,
                   lmax::Union{Nothing,Integer}=nothing, step_inflate::Real=4.0)
    algorithm in (:ewfa, :at1, :at2, :greenhall, :jones_tryon, :stein) ||
        throw(ArgumentError(
            "timescale: algorithm must be :ewfa, :at1, :at2, :greenhall, :jones_tryon or :stein, got :$algorithm"))
    bias in (:paper, :exact) || throw(ArgumentError("timescale: bias must be :paper or :exact, got :$bias"))
    mode = steps === true ? :best : steps === false ? :none : steps
    mode in (:none, :best, :real) || throw(ArgumentError("timescale: steps must be false, :best or :real, got :$steps"))
    mode !== :none && algorithm !== :at2 && throw(ArgumentError("timescale: steps needs algorithm :at2"))
    kalman = algorithm in (:stein, :greenhall, :jones_tryon)
    kalman || models === nothing ||
        throw(ArgumentError("timescale: :$algorithm takes no models; they are for :greenhall, :jones_tryon and :stein"))
    at1 = algorithm === :at1 || algorithm === :at2
    init_sigma === nothing || at1 ||
        throw(ArgumentError("timescale: init_sigma is for :at1 and :at2, not :$algorithm"))
    tau_min === nothing || all(>(0), tau_min) ||
        throw(ArgumentError("timescale: tau_min must be positive, got $tau_min"))
    tau_min === nothing || all(>=(cc.tau0), tau_min) ||
        throw(ArgumentError("timescale: tau_min must be at least tau0 ($(cc.tau0)), got $tau_min"))
    memory >= 0 || throw(ArgumentError("timescale: memory must be ≥ 0, got $memory"))
    step_threshold > 0 || throw(ArgumentError("timescale: step_threshold must be positive, got $step_threshold"))
    N, k = size(cc.x)
    N >= 3 || throw(ArgumentError("timescale: needs three or more samples"))
    if init_sigma !== nothing
        length(init_sigma) == k ||
            throw(ArgumentError("timescale: $(length(init_sigma)) init_sigma values for $k clocks"))
        for s in init_sigma
            sf = Float64(s)
            (isnan(sf) || (isfinite(sf) && sf > 0)) ||
                throw(ArgumentError("timescale: init_sigma values must be positive or NaN, got $s"))
        end
    end
    n1 = findfirst(n -> any(isfinite, view(cc.x, n, :)), 1:N)
    n1 === nothing && throw(ArgumentError("timescale: no clock has a reading"))
    if n1 > 1 # prepend NaN/0 rows before first reading
        r = timescale(ClockComparisons(cc.x[n1:N, :], cc.tau0; names=cc.names, reference=cc.reference);
                      algorithm, tau_min, memory, init_sigma, bias, wmax, outlier, models, pivot,
                      steps, step_threshold, lmax, step_inflate)
        lead(A, v) = vcat(fill(v, n1 - 1, k), A)
        return TimescaleResult(algorithm, cc, collect((0:N-1) .* cc.tau0), lead(r.x, NaN), lead(r.y, NaN),
                               lead(r.weights, algorithm === :jones_tryon ? NaN : 0.0),
                               lead(r.error, NaN), lead(r.xhat, NaN))
    end
    if kalman
        models === nothing && throw(ArgumentError("timescale: :$algorithm needs models, one ClockModel per clock"))
        1 <= pivot <= k || throw(ArgumentError("timescale: pivot $pivot is not one of the $k clocks"))
        count(_noiseless, models) <= 1 || throw(ArgumentError(
            "timescale: two or more clock models have no noise, so the filter cannot weigh their readings"))
        algorithm === :stein && return _stein(cc, models, Int(pivot), Float64(wmax))
        return _reduced_kalman(cc, models, Int(pivot), algorithm)
    end
    k * wmax >= 1 || throw(ArgumentError("timescale: wmax below 1/$k leaves weights that cannot sum to 1"))
    tau_min_vec = tau_min === nothing ? nothing :
                  tau_min isa Real ? fill(Float64(tau_min), k) : Float64.(tau_min)
    init_sig_vec = init_sigma === nothing ? nothing : Float64.(init_sigma)
    lmax_int = lmax === nothing ? nothing : Int(lmax)
    return _at_timescale(cc, algorithm, tau_min_vec, Float64(memory), init_sig_vec, bias, Float64(wmax),
                         Float64(outlier), mode, Float64(step_threshold), lmax_int, Float64(step_inflate))
end
