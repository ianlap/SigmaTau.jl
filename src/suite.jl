# Multi-estimator stability suite runner.

"""
    DEFAULT_DEVIATIONS

Default estimators run by [`stability`](@ref): `(:adev, :mdev, :hdev, :mhdev)`.
"""
const DEFAULT_DEVIATIONS = (:adev, :mdev, :hdev, :mhdev)

_suite_keyword_error(k::Symbol) = ArgumentError(k === :m_values ?
    "stability: the averaging factors are the keyword m, a TauMode or an integer vector" :
    "stability: no keyword $k; it takes devs, m, ci, confidence, correct_bias, remove_drift and noise, " *
    "and the other keywords of an estimator go to that estimator's own function")

function _stability(data, N::Int, kind::Symbol, tau0::Float64;
                    devs=DEFAULT_DEVIATIONS, m=Octave, ci::Bool=true,
                    confidence::Real=DEFAULT_CONFIDENCE, correct_bias::Union{Bool,Symbol}=true,
                    remove_drift::Bool=true, noise::_NoiseChoice=:auto, kw...)
    isempty(kw) || throw(_suite_keyword_error(first(keys(kw))))
    results = StabilityResult[]
    for sym in (devs isa Union{Symbol,AbstractString} ? (devs,) : devs)
        name = Symbol(sym)
        ms = m isa TauMode ? _resolve_m(name, m, N) : collect(Int, m)
        push!(results, deviation(name, data, ms; ci, confidence, correct_bias, remove_drift, noise))
    end
    mode_sym = m isa TauMode ? Symbol(string(m)) : :explicit
    return StabilitySuite(results, kind, tau0, N, ci ? Float64(confidence) : NaN, mode_sym)
end

"""
    stability(data::PhaseData; devs=DEFAULT_DEVIATIONS, m=Octave, ci=true,
              confidence=DEFAULT_CONFIDENCE, correct_bias=true, remove_drift=true,
              noise=:auto) -> StabilitySuite
    stability(data::FrequencyData; kwargs...) -> StabilitySuite

Run multiple estimators on `data` through [`deviation`](@ref) and return a [`StabilitySuite`](@ref).

- `devs=DEFAULT_DEVIATIONS`: estimators to run (`Symbol`, `AbstractString`, or collection from [`estimators`](@ref)).
- `m=Octave`: [`TauMode`](@ref) grid (cut per estimator) or explicit integer vector of averaging factors.
- `ci=true`: compute confidence intervals.
- `confidence=DEFAULT_CONFIDENCE`: confidence level for intervals.
- `correct_bias=true`: bias correction for total estimators and `:theo1`.
- `remove_drift=true`: linear drift removal for the Hadamard family.
- `noise=:auto`: noise type for EDF and confidence intervals.
"""
stability(data::PhaseData; kwargs...) = _stability(data, length(data.x), :phase, data.tau0; kwargs...)
stability(data::FrequencyData; kwargs...) = _stability(data, length(data.y) + 1, :frequency, data.tau0; kwargs...)
