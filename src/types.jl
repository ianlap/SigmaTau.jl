# Timing data records (PhaseData, FrequencyData) and analysis result types.

const _CIBound = @NamedTuple{lo::Float64, hi::Float64} # element type of StabilityResult.ci

"""
Supertype of [`PhaseData`](@ref) and [`FrequencyData`](@ref).
"""
abstract type AbstractTimingData end

"""
    PhaseData(x, tau0=1.0; source="user", start=NaN) -> PhaseData

Uniformly sampled phase record `x(t)` in s at interval `tau0` in s (`length(x) >= 2`).
`NaN` marks missing samples.

- `source="user"`: origin label or file path.
- `start=NaN`: first-sample UTC epoch in seconds since 2000-01-01T00:00Z (`NaN` if unknown).
"""
struct PhaseData{T<:AbstractFloat} <: AbstractTimingData
    "Phase samples in seconds (`NaN` marks missing samples)."
    x::Vector{T}
    "Sample interval `τ₀` in seconds."
    tau0::Float64
    "Origin label or file path."
    source::String
    "First-sample UTC epoch in seconds since 2000-01-01T00:00Z (`NaN` if unknown)."
    start::Float64
    function PhaseData(x::Vector{T}, tau0::Real = 1.0;
                       source::AbstractString = "user", start::Real = NaN) where {T<:AbstractFloat}
        tau0 > 0 || throw(ArgumentError("PhaseData: tau0 must be positive, got $tau0"))
        length(x) >= 2 || throw(ArgumentError("PhaseData: need at least 2 phase samples, got $(length(x))"))
        return new{T}(x, Float64(tau0), String(source), Float64(start))
    end
end

PhaseData(x::AbstractVector{<:Real}, tau0::Real = 1.0; source::AbstractString = "user", start::Real = NaN) =
    PhaseData(Vector{float(eltype(x))}(x), tau0; source=source, start=start)

"""
    FrequencyData(y, tau0=1.0; source="user", start=NaN) -> FrequencyData

Uniformly sampled fractional frequency `y(t) = (ν - ν₀)/ν₀` at interval `tau0` in s (`length(y) >= 2`).
Each sample is the average over `tau0` with no dead time; `NaN` marks missing samples.

- `source="user"`: origin label or file path.
- `start=NaN`: first-sample UTC epoch in seconds since 2000-01-01T00:00Z (`NaN` if unknown).
"""
struct FrequencyData{T<:AbstractFloat} <: AbstractTimingData
    "Fractional frequency samples (`NaN` marks missing samples)."
    y::Vector{T}
    "Sample interval `τ₀` in seconds."
    tau0::Float64
    "Origin label or file path."
    source::String
    "First-sample UTC epoch in seconds since 2000-01-01T00:00Z (`NaN` if unknown)."
    start::Float64
    function FrequencyData(y::Vector{T}, tau0::Real = 1.0;
                           source::AbstractString = "user", start::Real = NaN) where {T<:AbstractFloat}
        tau0 > 0 || throw(ArgumentError("FrequencyData: tau0 must be positive, got $tau0"))
        length(y) >= 2 || throw(ArgumentError("FrequencyData: need at least 2 frequency samples, got $(length(y))"))
        return new{T}(y, Float64(tau0), String(source), Float64(start))
    end
end

FrequencyData(y::AbstractVector{<:Real}, tau0::Real = 1.0; source::AbstractString = "user", start::Real = NaN) =
    FrequencyData(Vector{float(eltype(y))}(y), tau0; source=source, start=start)

"""
    length(data::AbstractTimingData) -> Int

Number of samples in a `PhaseData` or `FrequencyData` record.
"""
Base.length(p::PhaseData) = length(p.x)
Base.length(f::FrequencyData) = length(f.y)

_nphase(p::PhaseData) = length(p.x)
_nphase(f::FrequencyData) = length(f.y) + 1 # N frequency samples integrate to N+1 phase samples

"""
    start_time(data::AbstractTimingData) -> Union{DateTime, Nothing}

UTC `DateTime` of the first sample (millisecond precision), or `nothing` if unknown.
"""
start_time(d::AbstractTimingData) =
    isnan(d.start) ? nothing : Dates.DateTime(2000) + Dates.Millisecond(round(Int64, d.start * 1000))

function _pad(v::Int64, n::Int)
    t = string(v)
    while length(t) < n
        t = "0" * t # manual pad for juliac --trim compatibility
    end
    return t
end

function _iso_text(sec::Float64)
    whole = floor(Int64, sec)
    ns = round(Int64, (sec - whole) * 1e9)
    if ns == 1_000_000_000
        whole += 1
        ns = 0
    end
    day, s = fldmod(whole, 86400)
    date = Dates.Date(2000, 1, 1) + Dates.Day(day)
    t = _pad(Int64(Dates.year(date)), 4) * "-" * _pad(Int64(Dates.month(date)), 2) * "-" *
        _pad(Int64(Dates.day(date)), 2) * "T" * _pad(s ÷ 3600, 2) * ":" *
        _pad(s % 3600 ÷ 60, 2) * ":" * _pad(s % 60, 2)
    ns == 0 && return t * "Z"
    return t * "." * rstrip(_pad(ns, 9), '0') * "Z"
end

function Base.show(io::IO, p::PhaseData)
    print(io, "PhaseData{", eltype(p.x), "}(", length(p.x), " samples, τ₀=", _show4g(p.tau0), " s")
    p.source == "user" || print(io, ", source=", repr(p.source))
    isnan(p.start) || print(io, ", start=", _iso_text(p.start))
    print(io, ")")
end

function Base.show(io::IO, f::FrequencyData)
    print(io, "FrequencyData{", eltype(f.y), "}(", length(f.y), " samples, τ₀=", _show4g(f.tau0), " s")
    f.source == "user" || print(io, ", source=", repr(f.source))
    isnan(f.start) || print(io, ", start=", _iso_text(f.start))
    print(io, ")")
end

"""
Stability estimator output: `tau` in s, `dev`, `neff`, and optional `noise_type`, `ci`, `edf`.
`ci` and `edf` are empty when `ci=false` (or for `mtie`/`tierms`).
"""
struct StabilityResult
    "Estimator name (e.g. `:adev`)."
    deviation_type::Symbol
    "Averaging times `τ` in seconds."
    tau::Vector{Float64}
    "Deviation at each `τ` (dimensionless or seconds)."
    dev::Vector{Float64}
    "Identified or stated noise type (`:WPM`..`:RRFM`, or `Symbol(\"\")` on `NaN`)."
    noise_type::Vector{Symbol}
    "Two-sided `(lo, hi)` confidence bounds."
    ci::Vector{_CIBound}
    "Equivalent degrees of freedom at each `τ`."
    edf::Vector{Float64}
    "Number of averaged terms at each `τ`."
    neff::Vector{Int}
    "Sample interval `τ₀` in seconds (`NaN` if unknown)."
    tau0::Float64
    "Phase sample count (`0` if unknown)."
    n::Int
    "Confidence level (`NaN` when `ci` is empty)."
    confidence::Float64
end

StabilityResult(deviation_type::Symbol, tau, dev, noise_type, ci, edf, neff) =
    StabilityResult(deviation_type, tau, dev, noise_type, ci, edf, neff, NaN, 0, NaN)

_zip_ci(lo::Vector{Float64}, hi::Vector{Float64}) = _CIBound[(lo=a, hi=b) for (a, b) in zip(lo, hi)]
_scale_ci(ci::Vector{_CIBound}, f::Vector{Float64}) = _CIBound[(lo=c.lo * s, hi=c.hi * s) for (c, s) in zip(ci, f)]

"""
    ci_lower(r::StabilityResult) -> Vector{Float64}

Lower confidence limits of `r` (empty if no CI).
"""
ci_lower(r::StabilityResult) = getfield.(r.ci, :lo)

"""
    ci_upper(r::StabilityResult) -> Vector{Float64}

Upper confidence limits of `r` (empty if no CI).
"""
ci_upper(r::StabilityResult) = getfield.(r.ci, :hi)

_show4g(x::Real) = @sprintf("%.4g", x)
_table_rows(n::Int) = n <= 12 ? collect(1:n) : vcat(1:6, n-4:n) # first 6 + last 5 when n > 12

function Base.show(io::IO, r::StabilityResult)
    n = length(r.tau)
    ci = isempty(r.edf) ? "no CI" : "with CI"
    n == 0 && return print(io, "StabilityResult(:", r.deviation_type, ", 0 pts, ", ci, ")")
    print(io, "StabilityResult(:", r.deviation_type, ", ", n, " pts, τ∈[",
          _show4g(r.tau[1]), ", ", _show4g(r.tau[end]), "] s, ", ci, ")")
end

function _print_table(io::IO, header::Vector{String}, n::Int, shown::Vector{Int}, cells; left::Int=0)
    rows = map(cells, shown)
    widths = map(length, header)
    for row in rows, j in eachindex(widths)
        widths[j] = max(widths[j], length(row[j]))
    end
    pad(s, j) = j == left ? s : lpad(s, widths[j])
    line(row) = print(io, "\n  ", join((pad(row[j], j) for j in eachindex(header)), "  "))
    line(header)
    for (k, row) in enumerate(rows)
        k > 1 && shown[k] > shown[k-1] + 1 && print(io, "\n  ⋮  ", n - length(shown), " more rows")
        line(row)
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::StabilityResult)
    show(io, r)
    n = length(r.tau)
    n == 0 && return
    has_ci = !isempty(r.edf)
    header = has_ci ? ["tau", "dev", "neff", "ci_lo", "ci_hi", "edf", "noise"] : ["tau", "dev", "neff"]
    cells(i) = has_ci ?
        [_show4g(r.tau[i]), _show4g(r.dev[i]), string(r.neff[i]),
         _show4g(r.ci[i].lo), _show4g(r.ci[i].hi), _show4g(r.edf[i]),
         isempty(r.noise_type) ? "" : string(r.noise_type[i])] :
        [_show4g(r.tau[i]), _show4g(r.dev[i]), string(r.neff[i])]
    _print_table(io, header, n, _table_rows(n), cells; left=has_ci ? length(header) : 0)
    return
end

"""
Collection of `StabilityResult`s from [`stability`](@ref), indexable by `Symbol` or position.
"""
struct StabilitySuite
    "Ordered estimator results."
    results::Vector{StabilityResult}
    "Input record kind (`:phase` or `:frequency`)."
    data_kind::Symbol
    "Sample interval `τ₀` in seconds."
    tau0::Float64
    "Phase sample count."
    n::Int
    "Confidence level (`NaN` when `ci=false`)."
    confidence::Float64
    "`TauMode` name or `:explicit`."
    tau_mode::Symbol
end

Base.length(s::StabilitySuite) = length(s.results)
Base.iterate(s::StabilitySuite, state...) = iterate(s.results, state...)
Base.eltype(::Type{StabilitySuite}) = StabilityResult
Base.keys(s::StabilitySuite) = Symbol[r.deviation_type for r in s.results]
Base.haskey(s::StabilitySuite, k::Symbol) = any(r -> r.deviation_type === k, s.results)
Base.pairs(s::StabilitySuite) = (r.deviation_type => r for r in s.results)
Base.getindex(s::StabilitySuite, i::Integer) = s.results[i]

function Base.getindex(s::StabilitySuite, k::Symbol)
    idx = findfirst(r -> r.deviation_type === k, s.results)
    idx === nothing && throw(KeyError(k))
    return s.results[idx]
end

function Base.show(io::IO, s::StabilitySuite)
    devs = join(("$d" for d in keys(s)), ", ")
    ci = isnan(s.confidence) ? "no CI" : "CI@$(s.confidence)"
    print(io, "StabilitySuite(", length(s), " devs [", devs, "], ",
          s.data_kind, ", N=", s.n, ", τ₀=", _show4g(s.tau0), " s, ", ci, ")")
end

function Base.show(io::IO, ::MIME"text/plain", s::StabilitySuite)
    ci = isnan(s.confidence) ? "no CI" : "CI @ $(s.confidence)"
    print(io, "StabilitySuite: ", length(s), " deviation(s), ", s.data_kind,
          " data, N=", s.n, ", τ₀=", _show4g(s.tau0), " s, m=", s.tau_mode, ", ", ci)
    taus = sort!(unique!(reduce(vcat, (r.tau for r in s.results); init=Float64[])))
    isempty(taus) && return
    header = vcat("tau", String[string(r.deviation_type) for r in s.results])
    function value(r, t)
        i = findfirst(==(t), r.tau)
        return i === nothing ? "-" : _show4g(r.dev[i])
    end
    cells(i) = vcat(_show4g(taus[i]), String[value(r, taus[i]) for r in s.results])
    _print_table(io, header, length(taus), _table_rows(length(taus)), cells)
end

"""
One-sided Welch PSD estimate from `psd_y`, `psd_x`, or `ssb_phase_noise`.
`freq` in Hz, `psd` in `units` (`:per_Hz`, `:s2_per_Hz`, or `:dBc_per_Hz`).
"""
struct SpectralResult
    "Spectral quantity (`:Sy`, `:Sx`, or `:L`)."
    spectral_type::Symbol
    "Fourier frequencies in Hz."
    freq::Vector{Float64}
    "Spectral density in `units`."
    psd::Vector{Float64}
    "Density units (`:per_Hz`, `:s2_per_Hz`, or `:dBc_per_Hz`)."
    units::Symbol
    "Welch segment length in samples."
    nperseg::Int
    "Segment overlap in samples."
    noverlap::Int
    "Window taper (`:hann`, `:hamming`, or `:rectangular`)."
    taper::Symbol
end

function Base.show(io::IO, r::SpectralResult)
    n = length(r.freq)
    rng = n == 0 ? "" : ", f∈[$(r.freq[1]), $(r.freq[end])] Hz"
    print(io, "SpectralResult(:", r.spectral_type, ", ", n, " bins", rng,
          ", ", r.units, ", nperseg=", r.nperseg, ")")
end

"""
Sliding-window stability map `dev` `(length(t), length(tau))` from `dadev` or `dhdev`.
`t` and `tau` are in s; `NaN` where the window is too short.
"""
struct DynamicStabilityResult
    "Estimator name (`:dadev` or `:dhdev`)."
    deviation_type::Symbol
    "Window center times in seconds."
    t::Vector{Float64}
    "Averaging times `τ` in seconds."
    tau::Vector{Float64}
    "Stability map of shape `(length(t), length(tau))`."
    dev::Matrix{Float64}
    "Window length in samples."
    window::Int
    "Sample interval `τ₀` in seconds."
    tau0::Float64
end

function Base.show(io::IO, r::DynamicStabilityResult)
    nt, nτ = size(r.dev)
    print(io, "DynamicStabilityResult(:", r.deviation_type, ", ", nt, "×", nτ, " map")
    nt > 0 && print(io, ", t∈[", _show4g(r.t[1]), ", ", _show4g(r.t[end]), "] s")
    nτ > 0 && print(io, ", τ∈[", _show4g(r.tau[1]), ", ", _show4g(r.tau[end]), "] s")
    print(io, ", window=", r.window, ")")
end
