# Interactive component-by-component power-law fitting on a StabilityResult.

const _NOISEFIT_RESPONSE = Dict(:adev => :adev, :totdev => :adev, :mdev => :mdev,
                                :mtotdev => :mdev, :hdev => :hdev, :htotdev => :hdev,
                                :mhdev => :mhdev, :mhtotdev => :mhdev)

"""
Interactive power-law model built incrementally via [`noise_fit`](@ref), [`add_component!`](@ref),
and [`undo!`](@ref). Accepted by [`powerlaw_sigma`](@ref), [`powerlaw_psd`](@ref), and [`clock_model`](@ref).
"""
struct NoiseFit
    "Measured `StabilityResult` being fitted."
    result::StabilityResult
    "Underlying transfer-function family (`:adev`, `:mdev`, `:hdev`, or `:mhdev`)."
    response::Symbol
    "Fitted `(alpha, h, range)` components in order added."
    components::Vector{@NamedTuple{alpha::Int, h::Float64, range::UnitRange{Int}}}
end

function Base.show(io::IO, ::MIME"text/plain", f::NoiseFit)
    print(io, "NoiseFit to ", f.result.deviation_type, " (", length(f.components), " components)")
    for c in f.components
        @printf(io, "\n  h%-3s %-5s %.4g  τ %.3g–%.3g s", string(c.alpha), _noise_symbol(c.alpha),
                c.h, f.result.tau[first(c.range)], f.result.tau[last(c.range)])
    end
end

"""
    noise_fit(r::StabilityResult) -> NoiseFit

Start an empty interactive power-law fit on an ADEV/MDEV/HDEV/MHDEV (or total) `StabilityResult`.
"""
function noise_fit(r::StabilityResult)
    resp = get(_NOISEFIT_RESPONSE, r.deviation_type, :none)
    resp === :none && throw(ArgumentError(
        "noise_fit: needs an ADEV, MDEV, HDEV or MHDEV result or a total form, got :$(r.deviation_type)"))
    isfinite(r.tau0) && r.tau0 > 0 || throw(ArgumentError("noise_fit: the result has no sample interval"))
    return NoiseFit(r, resp, @NamedTuple{alpha::Int, h::Float64, range::UnitRange{Int}}[])
end

_noisefit_unit(f::NoiseFit, alpha::Int, k::Int) =
    _powerlaw_var(f.response, alpha, round(Int, f.result.tau[k] / f.result.tau0), f.result.tau0)

"""
    noise_residual(f::NoiseFit) -> Vector{Float64}

Measured `σ²(τ)` minus the sum of all fitted components in `f`.
"""
noise_residual(f::NoiseFit) =
    [f.result.dev[k]^2 - sum((c.h * _noisefit_unit(f, c.alpha, k) for c in f.components); init=0.0)
     for k in eachindex(f.result.tau)]

function _fit_level(f::NoiseFit, alpha::Int, range::UnitRange{Int}, skip::Int)
    r = f.result
    num = den = 0.0
    for k in range
        res = r.dev[k]^2
        for (j, c) in enumerate(f.components)
            j == skip || (res -= c.h * _noisefit_unit(f, c.alpha, k))
        end
        res > 0 && isfinite(res) || continue
        w = isempty(r.ci) ? 1.0 : 1 / log(r.ci[k].hi / r.ci[k].lo)^2
        isfinite(w) || continue
        num += w * log(res / _noisefit_unit(f, alpha, k))
        den += w
    end
    return den > 0 ? exp(num / den) : NaN
end

function _refit!(f::NoiseFit)
    isempty(f.components) && return f
    r = f.result
    U = [_noisefit_unit(f, c.alpha, k) for k in eachindex(r.tau), c in f.components]
    for _ in 1:200
        change = 0.0
        for (j, c) in enumerate(f.components)
            num = den = 0.0
            for k in c.range
                res = r.dev[k]^2
                for i in eachindex(f.components)
                    i == j || (res -= f.components[i].h * U[k, i])
                end
                res > 0 && isfinite(res) || continue
                w = isempty(r.ci) ? 1.0 : 1 / log(r.ci[k].hi / r.ci[k].lo)^2
                isfinite(w) || continue
                num += w * log(res / U[k, j])
                den += w
            end
            h = den > 0 ? exp(num / den) : NaN
            isnan(h) && continue
            change = max(change, abs(log(h / c.h)))
            f.components[j] = (alpha=c.alpha, h=h, range=c.range)
        end
        change < 1e-10 && break
    end
    return f
end

"""
    add_component!(f::NoiseFit, noise, range) -> NoiseFit

Add power-law component `noise` (integer `α` or `Symbol`) fitted on τ indices `range`
and jointly refit all components.
"""
function add_component!(f::NoiseFit, noise, range::AbstractUnitRange{<:Integer})
    alpha = _noise_alpha(noise)
    alpha_min = (f.response === :adev || f.response === :mdev) ? -2 : -4
    alpha_min <= alpha <= 2 || throw(ArgumentError("add_component!: α = $alpha does not converge in $(f.response)"))
    any(c -> c.alpha == alpha, f.components) && throw(ArgumentError(
        "add_component!: α = $alpha is already in the model"))
    checkbounds(f.result.tau, range)
    rng = UnitRange{Int}(range)
    h = _fit_level(f, alpha, rng, 0)
    isnan(h) && throw(ArgumentError("add_component!: no τ in the chosen range has a positive residual"))
    push!(f.components, (alpha=alpha, h=h, range=rng))
    return _refit!(f)
end

"""
    undo!(f::NoiseFit) -> NoiseFit

Remove the most recently added component from `f` and refit remaining components.
"""
function undo!(f::NoiseFit)
    isempty(f.components) && throw(ArgumentError("undo!: the fit has no components"))
    pop!(f.components)
    return _refit!(f)
end

_powerlaw_tau0(f::NoiseFit) = f.result.tau0
_powerlaw_h(f::NoiseFit) = Dict(c.alpha => c.h for c in f.components)

function clock_model(f::NoiseFit; tau0::Real=f.result.tau0, tau_max::Real=maximum(f.result.tau), kw...)
    isempty(f.components) && throw(ArgumentError(
        "clock_model: the noise fit has no components yet; add some with add_component!, " *
        "or fit the record whole with powerlaw_fit"))
    return clock_model(_powerlaw_h(f); tau0=_fit_tau0(f.result.tau0, tau0), tau_max, kw...)
end
