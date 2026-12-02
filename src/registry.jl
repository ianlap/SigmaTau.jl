# Estimator registry, shared FrequencyData/TauMode dispatch, and by-name wrappers.

const _ESTIMATORS = (
    (name=:adev, label="ADEV", family=:allan, axis=:sigma_y, correct_bias=false,
     description="Overlapping Allan deviation, the standard"),
    (name=:mdev, label="MDEV", family=:allan, axis=:sigma_y, correct_bias=false,
     description="Modified Allan deviation; separates white and flicker PM"),
    (name=:hdev, label="HDEV", family=:allan, axis=:sigma_y, correct_bias=false,
     description="Overlapping Hadamard deviation; ignores linear frequency drift"),
    (name=:mhdev, label="MHDEV", family=:allan, axis=:sigma_y, correct_bias=false,
     description="Modified Hadamard deviation"),
    (name=:pdev, label="PDEV", family=:allan, axis=:sigma_y, correct_bias=false,
     description="Parabolic deviation, for averaging (Ω) counters"),
    (name=:totdev, label="TOTDEV", family=:total, axis=:sigma_y, correct_bias=true,
     description="Total Allan deviation; tighter intervals at long τ"),
    (name=:mtotdev, label="MTOTDEV", family=:total, axis=:sigma_y, correct_bias=true,
     description="Total modified Allan deviation"),
    (name=:htotdev, label="HTOTDEV", family=:total, axis=:sigma_y, correct_bias=true,
     description="Total Hadamard deviation"),
    (name=:mhtotdev, label="MHTOTDEV", family=:total, axis=:sigma_y, correct_bias=true,
     description="Total modified Hadamard deviation"),
    (name=:theo1, label="Thêo1", family=:theo, axis=:sigma_y, correct_bias=true,
     description="Thêo1, τ up to 3/4 of the record"),
    (name=:theoh, label="ThêoH", family=:theo, axis=:sigma_y, correct_bias=false,
     description="ThêoH: ADEV at short τ joined to bias-corrected Thêo1"),
    (name=:tdev, label="TDEV", family=:time, axis=:sigma_x, correct_bias=false,
     description="Time deviation, σ_x in seconds"),
    (name=:htdev, label="HTDEV", family=:time, axis=:sigma_x, correct_bias=false,
     description="Hadamard time deviation"),
    (name=:ttotdev, label="TTOTDEV", family=:time, axis=:sigma_x, correct_bias=true,
     description="Total time deviation"),
    (name=:mtie, label="MTIE", family=:time, axis=:sigma_x, correct_bias=false,
     description="Maximum time interval error"),
    (name=:tierms, label="TIE rms", family=:time, axis=:sigma_x, correct_bias=false,
     description="RMS time interval error"),
)
const _ESTIMATOR_NAMES = map(e -> e.name, _ESTIMATORS)

function _estimator_label(name::Symbol)
    for e in _ESTIMATORS
        e.name === name && return e.label
    end
    return uppercase(String(name))
end

_one_m_error(f::Symbol, m::Integer) =
    ArgumentError("$f: the averaging factors are a vector; pass [$m] for the one factor")
_grid_kernel(f::Symbol, kwargs) = get(kwargs, :overlapping, true) ? f : f === :adev ? :mdev : f === :hdev ? :mhdev : f

for f in (_ESTIMATOR_NAMES..., :dadev, :dhdev)
    if f === :adev
        @eval adev(data::FrequencyData, m_values::Vector{Int}; dead_time::Real=0, kwargs...) =
            dead_time != 0  ? _dead_time_adev(data, m_values, Float64(dead_time); kwargs...) :
            _has_gaps(data) ? _gap_result(:adev, _gap_record(data), m_values; kwargs...) :
                              _adev_gapfree(_freq_to_phase(data), m_values; kwargs...)
    elseif f in (:mdev, :tdev, :hdev, :mhdev, :htdev, :mtie, :tierms)
        gf = Symbol("_", f, "_gapfree")
        @eval $f(data::FrequencyData, m_values::Vector{Int}; kwargs...) = _has_gaps(data) ?
            _gap_result($(QuoteNode(f)), _gap_record(data), m_values; kwargs...) :
            $gf(_freq_to_phase(data), m_values; kwargs...)
    else
        @eval $f(data::FrequencyData, m_values::Vector{Int}; kwargs...) = $f(_freq_to_phase(data), m_values; kwargs...)
    end
    @eval $f(data::AbstractTimingData, m_values::AbstractVector{<:Integer}; kwargs...) =
        $f(data, collect(Int, m_values); kwargs...)
    @eval $f(::AbstractTimingData, m::Integer; kwargs...) = throw(_one_m_error($(QuoteNode(f)), m))
end

for f in _ESTIMATOR_NAMES
    @eval $f(data::AbstractTimingData, taus::TauMode=Octave; kwargs...) =
        $f(data, tau_values(taus, _nphase(data), _grid_kernel($(QuoteNode(f)), kwargs)); kwargs...)
end

"""
    estimators() -> Vector{NamedTuple}

Metadata table of the 1D stability estimators supported by [`deviation`](@ref) and [`stability`](@ref),
with fields `name`, `label`, `family`, `axis`, `correct_bias`, and `description`.
"""
estimators() = collect(_ESTIMATORS)

_dynamic_error(name::Symbol) = ArgumentError("$name is a dynamic deviation; call $name(data; window, step) instead")
_unknown_error(name::Symbol) = ArgumentError("unknown deviation :$name; see estimators() for the names")

function _resolve_m(name::Symbol, m::TauMode, N::Int)
    name in (:dadev, :dhdev) && throw(_dynamic_error(name))
    name in _ESTIMATOR_NAMES || throw(_unknown_error(name))
    return tau_values(m, N, name)
end

"""
    deviation(name, data, m=Octave; ci=true, confidence=DEFAULT_CONFIDENCE, correct_bias=true,
              remove_drift=true, noise=:auto, dead_time=0) -> StabilityResult

Run the estimator `name` (`Symbol` or `AbstractString` from [`estimators`](@ref)) on `PhaseData` or
`FrequencyData` over a [`TauMode`](@ref) grid or integer vector of averaging factors `m`.

- `ci=true`: compute confidence intervals (`:mtie` and `:tierms` report none).
- `confidence=DEFAULT_CONFIDENCE`: confidence level for intervals.
- `correct_bias=true`: bias correction for total estimators and `:theo1`.
- `remove_drift=true`: linear drift removal for the Hadamard family.
- `noise=:auto`: noise type for EDF and confidence intervals.
- `dead_time=0`: dead time in s (applies to `:adev` only; non-zero throws for others).
"""
deviation(name::Symbol, data::AbstractTimingData, m::TauMode=Octave; kwargs...) =
    deviation(name, data, _resolve_m(name, m, _nphase(data)); kwargs...)
deviation(name::Symbol, data::AbstractTimingData, m::AbstractVector{<:Integer}; kwargs...) =
    _deviation(name, data, collect(Int, m); kwargs...)
deviation(name::AbstractString, data::AbstractTimingData, m...; kwargs...) =
    deviation(Symbol(name), data, m...; kwargs...)
deviation(name::Symbol, ::AbstractTimingData, m::Integer; kwargs...) = throw(_one_m_error(name, m))

function _deviation(name::Symbol, data::AbstractTimingData, ms::Vector{Int};
                    ci::Bool=true, confidence::Real=DEFAULT_CONFIDENCE,
                    correct_bias::Union{Bool,Symbol}=true, remove_drift::Bool=true,
                    noise::_NoiseChoice=:auto, dead_time::Real=0)
    c, b = Float64(confidence), correct_bias
    name === :adev && return adev(data, ms; ci=ci, confidence=c, noise=noise, dead_time=Float64(dead_time))
    dead_time == 0 || throw(ArgumentError(
        "dead_time applies to adev alone: the bias functions are those of the two-sample variance"))
    name === :mdev     && return mdev(data, ms; ci=ci, confidence=c, noise=noise)
    name === :tdev     && return tdev(data, ms; ci=ci, confidence=c, noise=noise)
    name === :hdev     && return hdev(data, ms; ci=ci, confidence=c, remove_drift=remove_drift, noise=noise)
    name === :mhdev    && return mhdev(data, ms; ci=ci, confidence=c, remove_drift=remove_drift, noise=noise)
    name === :htdev    && return htdev(data, ms; ci=ci, confidence=c, remove_drift=remove_drift, noise=noise)
    name === :totdev   && return totdev(data, ms; ci=ci, confidence=c, correct_bias=b, noise=noise)
    name === :mtotdev  && return mtotdev(data, ms; ci=ci, confidence=c, correct_bias=b, noise=noise)
    name === :ttotdev  && return ttotdev(data, ms; ci=ci, confidence=c, correct_bias=b, noise=noise)
    name === :htotdev  && return htotdev(data, ms; ci=ci, confidence=c, correct_bias=b,
                                         remove_drift=remove_drift, noise=noise)
    name === :mhtotdev && return mhtotdev(data, ms; ci=ci, confidence=c, correct_bias=b,
                                          remove_drift=remove_drift, noise=noise)
    name === :theo1    && return theo1(data, ms; ci=ci, confidence=c, correct_bias=b, noise=noise)
    name === :theoh    && return theoh(data, ms; ci=ci, confidence=c, noise=noise)
    name === :pdev     && return pdev(data, ms; ci=ci, confidence=c, noise=noise)
    name === :mtie     && return mtie(data, ms; ci=ci, confidence=c)
    name === :tierms   && return tierms(data, ms; ci=ci, confidence=c)
    name in (:dadev, :dhdev) && throw(_dynamic_error(name))
    throw(_unknown_error(name))
end

"""
    tau_mode(s) -> TauMode

Parse a [`TauMode`](@ref) name (`AbstractString` or `Symbol`), ignoring case and `-`, `_`, or space
separators (`"all"` or `"alltaus"` gives `AllTaus`).
"""
function tau_mode(s::AbstractString)
    k = replace(lowercase(strip(s)), "-" => "", "_" => "", " " => "")
    k == "octave"        && return Octave
    k == "halfoctave"    && return HalfOctave
    k == "quarteroctave" && return QuarterOctave
    k == "decade"        && return Decade
    k == "halfdecade"    && return HalfDecade
    (k == "all" || k == "alltaus") && return AllTaus
    throw(ArgumentError("unknown τ grid \"$s\"; use octave, half-octave, " *
                        "quarter-octave, decade, half-decade or all"))
end

tau_mode(s::Symbol) = tau_mode(String(s))

"""
    summarize(data::PhaseData) -> NamedTuple
    summarize(data::FrequencyData) -> NamedTuple

Quick record summary returning `(n, tau0, span, gaps, outliers, drift_per_day)`, with `tau0` and
`span` in s, `outliers` from [`find_outliers`](@ref) at `nsigma=5`, and `drift_per_day` as the
least-squares fractional-frequency slope per day (`NaN` with fewer than 3 finite frequency samples).
"""
function summarize(data::PhaseData)
    x = data.x
    n = length(x)
    y = Float64[(Float64(x[i + 1]) - Float64(x[i])) / data.tau0 for i in 1:n-1]
    return _summary(n, data.tau0, count(isnan, x), find_outliers(data; nsigma=5), y)
end

summarize(data::FrequencyData) = _summary(
    length(data.y), data.tau0, count(isnan, data.y), find_outliers(data; nsigma=5), Vector{Float64}(data.y))

function _summary(n::Int, tau0::Float64, gaps::Int, outliers::Vector{Int}, y::Vector{Float64})
    sum_t = sum_y = sum_ty = sum_tt = 0.0
    k = 0
    @inbounds for i in eachindex(y)
        isfinite(y[i]) || continue
        t = (i - 1) * tau0
        sum_t += t
        sum_y += y[i]
        sum_ty += t * y[i]
        sum_tt += t * t
        k += 1
    end
    drift = k > 2 ? (k * sum_ty - sum_t * sum_y) / (k * sum_tt - sum_t * sum_t) * 86400.0 : NaN
    return (n=n, tau0=tau0, span=n * tau0, gaps=gaps, outliers=outliers, drift_per_day=drift)
end
