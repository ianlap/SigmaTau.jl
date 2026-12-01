# O(1)-per-sample streaming accumulators for ADEV, MDEV, HDEV, and MHDEV (Dobrogowski & Kasznia 2007).

const _STREAMING_LAG = Dict{Symbol,Int}(:adev => 2, :mdev => 3, :hdev => 3, :mhdev => 4) # lag depth in units of m

"""
Streaming accumulator for `:adev`, `:mdev`, `:hdev`, or `:mhdev` at `tau0` [s] and `m_values`.
Feed finite phase samples via `push!`/`append!`; read exact running `StabilityResult` via [`snapshot`](@ref).
"""
mutable struct StreamingStability
    const dev::Symbol            # :adev, :mdev, :hdev, or :mhdev
    const tau0::Float64          # sample interval [s]
    const m_values::Vector{Int}  # averaging factors m
    const buf::Vector{Float64}   # ring buffer of length cap; sample t at mod1(t, cap)
    const cap::Int               # ring buffer capacity
    const sumsq::Vector{Float64} # running Σ d² or Σ S_i(m)² per m
    const inner::Vector{Float64} # sliding inner sum S_i(m) (modified family)
    count::Int                   # samples pushed so far

    function StreamingStability(dev::Symbol, tau0::Real, m_values::AbstractVector{<:Integer})
        haskey(_STREAMING_LAG, dev) || throw(ArgumentError(
            "StreamingStability: dev must be one of :adev, :mdev, :hdev, :mhdev " *
            "(totals and Thêo re-read the whole record and cannot stream), got :$dev"))
        tau0 > 0 || throw(ArgumentError("StreamingStability: tau0 must be positive, got $tau0"))
        isempty(m_values) && throw(ArgumentError("StreamingStability: m_values must be non-empty"))
        all(>=(1), m_values) || throw(ArgumentError("StreamingStability: every m must be ≥ 1, got $(minimum(m_values))"))
        ms = Vector{Int}(m_values)
        cap = _STREAMING_LAG[dev] * maximum(ms) + 1
        return new(dev, Float64(tau0), ms, zeros(Float64, cap), cap,
                   zeros(Float64, length(ms)), zeros(Float64, length(ms)), 0)
    end
end

@inline _ring_get(buf::Vector{Float64}, cap::Int, idx::Int) = @inbounds buf[mod1(idx, cap)]

"""
Push one finite phase sample `x_next` [s] into `acc::StreamingStability` -> `acc`.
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
                @inbounds inner[k] += _ring_get(buf, cap, t) - 3.0 * _ring_get(buf, cap, t - m) +
                                      3.0 * _ring_get(buf, cap, t - 2m) - _ring_get(buf, cap, t - 3m)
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
                @inbounds inner[k] += _ring_get(buf, cap, t) - 4.0 * _ring_get(buf, cap, t - m) +
                                      6.0 * _ring_get(buf, cap, t - 2m) - 4.0 * _ring_get(buf, cap, t - 3m) +
                                      _ring_get(buf, cap, t - 4m)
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
Push a vector of finite phase samples `xs` [s] into `acc::StreamingStability` in order -> `acc`.
"""
function Base.append!(acc::StreamingStability, xs::AbstractVector{<:Real})
    for v in xs
        push!(acc, v)
    end
    return acc
end

"""
Current stability estimate from `StreamingStability` (`StabilityResult`) or `LiveStability` (`Vector{StabilityResult}`); no CI/EDF.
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
Number of samples received by a `StreamingStability` or `LiveStability` accumulator.
"""
nsamples(acc::StreamingStability) = acc.count

Base.show(io::IO, acc::StreamingStability) =
    print(io, "StreamingStability(:", acc.dev, ", ", length(acc.m_values),
          " m-values, τ₀=", _show4g(acc.tau0), " s, ", acc.count, " samples)")
