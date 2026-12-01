# `stability`: a suite of deviations in one call.
"""
    DEFAULT_DEVIATIONS

The estimators [`stability`](@ref) runs when `devs` is not given: `:adev`,
`:mdev`, `:hdev` and `:mhdev`. All four are fractional-frequency
deviations, so the default suite shares one ordinate. The time deviations,
in seconds, are run on request.
"""
const DEFAULT_DEVIATIONS = (:adev, :mdev, :hdev, :mhdev)

function _stability(data, N::Int, kind::Symbol, tau0::Float64;
                    devs = DEFAULT_DEVIATIONS, m = Octave,
                    ci::Bool = true, confidence::Real = DEFAULT_CONFIDENCE,
                    correct_bias::Union{Bool,Symbol} = true, remove_drift::Bool = true,
                    noise::_NoiseChoice = :auto, kw...)
    isempty(kw) || throw(_suite_keyword_error(first(keys(kw))))
    results = StabilityResult[]
    for sym in (devs isa Union{Symbol,AbstractString} ? (devs,) : devs)
        name = Symbol(sym)
        ms = m isa TauMode ? _resolve_m(name, m, N) : collect(Int, m)
        push!(results, deviation(name, data, ms; ci, confidence, correct_bias, remove_drift, noise))
    end
    tau_mode = m isa TauMode ? Symbol(string(m)) : :explicit
    return StabilitySuite(results, kind, tau0, N, ci ? Float64(confidence) : NaN, tau_mode)
end

_suite_keyword_error(k::Symbol) = ArgumentError(k === :m_values ?
    "stability: the averaging factors are the keyword m, a TauMode or an integer vector" :
    "stability: no keyword $k; it takes devs, m, ci, confidence, correct_bias, remove_drift and noise, " *
    "and the other keywords of an estimator go to that estimator's own function")

"""
    stability(data; devs=DEFAULT_DEVIATIONS, m=Octave, ci=true,
              confidence=DEFAULT_CONFIDENCE, correct_bias=true, remove_drift=true,
              noise=:auto) → StabilitySuite

Run the named estimators on one phase or frequency record and return a
[`StabilitySuite`](@ref) indexed by estimator name. `devs` takes one
name or a collection of names from [`estimators`](@ref).

Use a [`TauMode`](@ref) grid to let each estimator choose its valid
averaging factors. An explicit integer vector is passed as given.
Thêo1 requires even factors and reports ``τ = 0.75mτ_0``, so prefer a grid
for a mixed suite. `ci`, `confidence` and `noise` follow [`adev`](@ref).
`correct_bias` applies to the total estimators and Thêo1, and `remove_drift`
applies to the Hadamard family.

# Examples

```jldoctest
julia> using SigmaTau

julia> pd = PhaseData(collect(1.0:64.0), 1.0);

julia> suite = stability(pd; devs=(:adev, :hdev), m=Octave, ci=false);

julia> keys(suite)
2-element Vector{Symbol}:
 :adev
 :hdev

julia> suite[:adev].deviation_type
:adev
```
"""
stability(data::PhaseData; kwargs...) =
    _stability(data, length(data.x), :phase, data.tau0; kwargs...)

stability(data::FrequencyData; kwargs...) =
    _stability(data, length(data.y) + 1, :frequency, data.tau0; kwargs...)   # N + 1 phase points
