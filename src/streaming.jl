# O(1)-per-sample streaming accumulators for ADEV, MDEV, HDEV, and MHDEV (Dobrogowski & Kasznia 2007).

const _STREAMING_LAG = Dict{Symbol,Int}(:adev => 2, :mdev => 3, :hdev => 3, :mhdev => 4) # lag depth in units of m

"""
    StreamingStability(dev::Symbol, tau0::Real, m_values::AbstractVector{<:Integer})

O(1)-per-sample streaming accumulator for `:adev`, `:mdev`, `:hdev`, or `:mhdev` at sample interval
`tau0` in s and averaging factors `m_values`. Feed finite phase samples via `push!` or `append!`
and read the exact running [`StabilityResult`](@ref) via [`snapshot`](@ref).
"""
mutable struct StreamingStability
    "Estimator name (`:adev`, `:mdev`, `:hdev`, or `:mhdev`)."
    const dev::Symbol
    "Sample interval in s."
    const tau0::Float64
    "Averaging factors `m`."
    const m_values::Vector{Int}
    "Ring buffer of length `cap`; sample `t` lives at `mod1(t, cap)`."
    const buf::Vector{Float64}
    "Ring buffer capacity."
    const cap::Int
    "Per-`m` running sum: `Σ d²` (`:adev`/`:hdev`) or `Σ S_i(m)²` (`:mdev`/`:mhdev`)."
    const sumsq::Vector{Float64}
    "Per-`m` sliding inner sum `S_i(m)` (modified family only)."
    const inner::Vector{Float64}
    "Total samples pushed so far."
    count::Int

    function StreamingStability(dev::Symbol, tau0::Real, m_values::AbstractVector{<:Integer})
        haskey(_STREAMING_LAG, dev) || throw(ArgumentError(
            "StreamingStability: dev must be one of :adev, :mdev, :hdev, :mhdev " *
            "(totals and Thêo re-read the whole record and cannot stream), got :$dev"))
        tau0 > 0 || throw(ArgumentError("StreamingStability: tau0 must be positive, got $tau0"))
        isempty(m_values) && throw(ArgumentError("StreamingStability: m_values must be non-empty"))
        all(>=(1), m_values) || throw(ArgumentError(
            "StreamingStability: every m must be ≥ 1, got $(minimum(m_values))"))
        ms = Vector{Int}(m_values)
        cap = _STREAMING_LAG[dev] * maximum(ms) + 1
        return new(dev, Float64(tau0), ms, zeros(Float64, cap), cap,
                   zeros(Float64, length(ms)), zeros(Float64, length(ms)), 0)
    end
end

@inline _ring_get(buf::Vector{Float64}, cap::Int, idx::Int) = @inbounds buf[mod1(idx, cap)]

"""
    push!(acc::StreamingStability, x_next::Real) -> StreamingStability

Push one finite phase sample `x_next` in s into `acc` and update every averaging factor.
"""
function Base.push!(acc::StreamingStability, x_next::Real)
    isfinite(x_next) || throw(ArgumentError("StreamingStability: samples must be finite, got $x_next"))
    t = acc.count + 1
    buf, cap = acc.buf, acc.cap
    @inbounds buf[mod1(t, cap)] = Float64(x_next)
    acc.count = t
    ms, sumsq, dev = acc.m_values, acc.sumsq, acc.dev
    if dev === :adev
        for (k, m) in enumerate(ms)
            t >= 2m + 1 || continue
            d = _ring_get(buf, cap, t) - 2.0 * _ring_get(buf, cap, t - m) + _ring_get(buf, cap, t - 2m)
            @inbounds sumsq[k] += d * d
        end
    elseif dev === :hdev
        for (k, m) in enumerate(ms)
            t >= 3m + 1 || continue
            d = _ring_get(buf, cap, t) - 3.0 * _ring_get(buf, cap, t - m) +
                3.0 * _ring_get(buf, cap, t - 2m) - _ring_get(buf, cap, t - 3m)
            @inbounds sumsq[k] += d * d
        end
    elseif dev === :mdev
        inner = acc.inner
        for (k, m) in enumerate(ms)
            if t > 3m
                if (t - 3m) % cap == 0 # periodic exact rebuild prevents roundoff drift
                    s = 0.0
                    @inbounds for j in 0:m-1
                        s += _ring_get(buf, cap, t - j) - 2.0 * _ring_get(buf, cap, t - j - m) +
                             _ring_get(buf, cap, t - j - 2m)
                    end
                    @inbounds inner[k] = s
                else
                    @inbounds inner[k] += _ring_get(buf, cap, t) - 3.0 * _ring_get(buf, cap, t - m) +
                                          3.0 * _ring_get(buf, cap, t - 2m) - _ring_get(buf, cap, t - 3m)
                end
                @inbounds sumsq[k] += inner[k]^2
            elseif t >= 2m + 1
                @inbounds inner[k] += _ring_get(buf, cap, t) - 2.0 * _ring_get(buf, cap, t - m) +
                                      _ring_get(buf, cap, t - 2m)
                t == 3m && (@inbounds sumsq[k] += inner[k]^2)
            end
        end
    else # :mhdev
        inner = acc.inner
        for (k, m) in enumerate(ms)
            if t > 4m
                if (t - 4m) % cap == 0 # periodic exact rebuild prevents roundoff drift
                    s = 0.0
                    @inbounds for j in 0:m-1
                        s += _ring_get(buf, cap, t - j) - 3.0 * _ring_get(buf, cap, t - j - m) +
                             3.0 * _ring_get(buf, cap, t - j - 2m) - _ring_get(buf, cap, t - j - 3m)
                    end
                    @inbounds inner[k] = s
                else
                    @inbounds inner[k] += _ring_get(buf, cap, t) - 4.0 * _ring_get(buf, cap, t - m) +
                                          6.0 * _ring_get(buf, cap, t - 2m) - 4.0 * _ring_get(buf, cap, t - 3m) +
                                          _ring_get(buf, cap, t - 4m)
                end
                @inbounds sumsq[k] += inner[k]^2
            elseif t >= 3m + 1
                @inbounds inner[k] += _ring_get(buf, cap, t) - 3.0 * _ring_get(buf, cap, t - m) +
                                      3.0 * _ring_get(buf, cap, t - 2m) - _ring_get(buf, cap, t - 3m)
                t == 4m && (@inbounds sumsq[k] += inner[k]^2)
            end
        end
    end
    return acc
end

"""
    append!(acc::StreamingStability, xs::AbstractVector{<:Real}) -> StreamingStability

Push finite phase samples `xs` in s into `acc` in order.
"""
function Base.append!(acc::StreamingStability, xs::AbstractVector{<:Real})
    for v in xs
        push!(acc, v)
    end
    return acc
end

"""
    snapshot(acc::StreamingStability) -> StabilityResult
    snapshot(live::LiveStability) -> Vector{StabilityResult}

Current stability estimate over all samples received so far (`dev` is `NaN` with fewer than two
terms; carries no noise type, EDF, or confidence interval).
"""
function snapshot(acc::StreamingStability)
    ms, t, tau0, dev = acc.m_values, acc.count, acc.tau0, acc.dev
    devs = Vector{Float64}(undef, length(ms))
    neff = Vector{Int}(undef, length(ms))
    for (k, m) in enumerate(ms)
        if dev === :adev
            n = t - 2m
            scale = 2.0 * n * Float64(m)^2 * tau0^2
        elseif dev === :hdev
            n = t - 3m
            scale = 6.0 * n * Float64(m)^2 * tau0^2
        elseif dev === :mdev
            n = t - 3m + 1
            scale = 2.0 * n * Float64(m)^4 * tau0^2
        else # :mhdev
            n = t - 4m + 1
            scale = 6.0 * n * Float64(m)^4 * tau0^2
        end
        ok = n >= 2
        devs[k] = ok ? sqrt(acc.sumsq[k] / scale) : NaN
        neff[k] = ok ? n : 0
    end
    return StabilityResult(dev, ms .* tau0, devs, Symbol[], _CIBound[], Float64[], neff, tau0, t, NaN)
end

"""
    nsamples(acc::StreamingStability) -> Int
    nsamples(live::LiveStability) -> Int

Number of samples or readings received by the accumulator.
"""
nsamples(acc::StreamingStability) = acc.count

Base.show(io::IO, acc::StreamingStability) =
    print(io, "StreamingStability(:", acc.dev, ", ", length(acc.m_values),
          " m-values, τ₀=", _show4g(acc.tau0), " s, ", acc.count, " samples)")
