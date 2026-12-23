# Public stability deviation estimators (PhaseData -> StabilityResult / DynamicStabilityResult).

const _NoiseChoice = Union{Symbol,AbstractVector{Symbol},PowerLawFit} # accepted values for `noise=`

function _result(data::PhaseData, confidence::Real, dev_type::Symbol, tau, dev, noise, ci, edf, neff)
    if any(isnan, dev)
        none = isnan.(dev)
        edf = isempty(edf) ? edf : ifelse.(none, NaN, edf)
        noise = isempty(noise) ? noise : ifelse.(none, Symbol(""), noise)
    end
    return StabilityResult(dev_type, tau, dev, noise, ci, edf, neff, data.tau0, length(data.x),
                           isempty(ci) ? NaN : Float64(confidence))
end

_check_m(est::Symbol, m_values::Vector{Int}) = all(>=(1), m_values) ||
    throw(ArgumentError("$est: averaging factors must be ≥ 1, got $(minimum(m_values))"))

function _hadamard_noise(x::Vector{Float64}, m_values::Vector{Int}, remove_drift::Bool; detrended::Bool=false)
    remove_drift || return identify_noise(x, m_values, dmin=0, dmax=3, remove_drift=false) # match caller's drift setting
    _check_m(:identify_noise, m_values)
    xd = detrended ? x : _noise_detrend(x)
    x_clean = _preprocess(xd)
    inner_detrend = !(x_clean === xd && all(==(1), m_values))
    alphas, ok = _noise_alphas(x_clean, m_values, 0, 3, inner_detrend, :averaged, false)
    return _fill_noise_symbols(alphas, ok, m_values)
end

_kernel_amin(kernel::Symbol) = kernel === :adev || kernel === :mdev ? -2 : -4

function _stated_noise(n::Symbol, kernel::Symbol)
    haskey(_NOISE_ALPHA, n) || throw(ArgumentError(
        "noise must be :auto, a noise type (:WPM, :FPM, :WFM, :FFM, :RWFM, :FWFM, :RRFM), " *
        "a vector of them or a PowerLawFit; got :$n"))
    return _NOISE_SYMBOLS[max(_NOISE_ALPHA[n], _kernel_amin(kernel)) + 5]
end

_stated_noises(noise::Symbol, kernel::Symbol, taus, tau0::Float64) =
    fill(_stated_noise(noise, kernel), length(taus))

function _stated_noises(noise::AbstractVector{Symbol}, kernel::Symbol, taus, tau0::Float64)
    length(noise) == length(taus) || throw(ArgumentError(
        "noise has $(length(noise)) entries for $(length(taus)) averaging factors"))
    return Symbol[_stated_noise(n, kernel) for n in noise]
end

function _stated_noises(fit::PowerLawFit, kernel::Symbol, taus, tau0::Float64)
    amin = _kernel_amin(kernel)
    noises = Vector{Symbol}(undef, length(taus))
    for (i, tau) in enumerate(taus)
        m = max(1, round(Int, tau / tau0))
        best, vbest = 0, -Inf
        for (alpha, h) in zip(fit.alphas, fit.h)
            k = alpha >= amin ? kernel : kernel === :adev ? :hdev : :mhdev
            v = h * _powerlaw_var(k, alpha, m, tau0)
            v > vbest && ((best, vbest) = (alpha, v))
        end
        noises[i] = _NOISE_SYMBOLS[max(best, amin) + 5]
    end
    return noises
end

_nonoverlapped_edf(d::Int, noises::Vector{Symbol}, m_values::Vector{Int}, N::Int) =
    Float64[_calc_edf_core(_alpha_from_noise(n), d, m, m, 1, N) for (n, m) in zip(noises, m_values)]

function _nonoverlapped_counts(d::Int, N::Int, m_values::Vector{Int})
    counts = Vector{Int}(undef, length(m_values))
    for (k, m) in enumerate(m_values)
        n = N - d * m >= 1 ? (N - d * m - 1) ÷ m + 1 : 0
        counts[k] = n >= 2 ? n : 0
    end
    return counts
end

function _gapfree(est::Symbol, data::PhaseData, m_values::Vector{Int})
    _check_m(est, m_values)
    _has_gaps(data) && throw(ArgumentError(
        "$est: the record has NaN gaps, which this estimator cannot skip; fill them with fillgaps first"))
    return _f64(data.x)
end

_unbias_divisor(B::AbstractVector{<:Real}) = [b > 0 ? sqrt(b) : NaN for b in B]

function _bias_mode(correct_bias::Union{Bool,Symbol}, stable32::Symbol)
    correct_bias === true       && return :exact
    correct_bias === false      && return :none
    correct_bias === :published && return :published
    correct_bias === :stable32  && return stable32
    throw(ArgumentError("correct_bias must be true, false, :published or :stable32; got :$correct_bias"))
end

_unbias(raw, mode::Symbol, noises, var_type::Symbol, m_values, N::Int) = mode === :none ? raw :
    raw ./ _unbias_divisor(bias_correction(noises, var_type, m_values, N; published=mode === :published))

function _adev_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, overlapping::Bool=true,
                       noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE, dead_time::Real=0,
                       pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    dead_time == 0 || throw(ArgumentError("adev: dead_time applies to frequency data; phase samples have no dead time"))
    _check_m(:adev, m_values)
    x = _f64(data.x)
    devs = _adev_core(x, m_values, data.tau0; overlapping=overlapping)
    taus = m_values .* data.tau0
    neff = overlapping ? _neff_counts(:adev, length(x), m_values) : _nonoverlapped_counts(2, length(x), m_values)
    ci || return _result(data, confidence, :adev, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = pre_noises !== nothing ? pre_noises :
             noise === :auto        ? identify_noise(x, m_values, dmin=0, dmax=2) :
                                      _stated_noises(noise, :adev, taus, data.tau0)
    edfs = overlapping ? calculate_edf(:adev, devs, noises, m_values, taus, length(x), (length(x) - 1) * data.tau0) :
                         _nonoverlapped_edf(2, noises, m_values, length(x))
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :adev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    adev(data, m=Octave; ci=true, overlapping=true, noise=:auto,
         confidence=DEFAULT_CONFIDENCE, dead_time=0) -> StabilityResult

Overlapping (or non-overlapped) Allan deviation `σ_y(τ)` (skips `NaN` gaps when `overlapping=true`).

- `ci=true`: compute EDF and χ² confidence bounds.
- `overlapping=true`: use overlapping stride (`false` uses non-overlapped stride, gap-free only).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
- `dead_time=0`: dead time in s between `FrequencyData` readings (requires gap-free data and explicit `noise=`).
"""
function adev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, overlapping::Bool=true,
              noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE, dead_time::Real=0)
    dead_time == 0 || throw(ArgumentError("adev: dead_time applies to frequency data; phase samples have no dead time"))
    _has_gaps(data) && return _gap_result(:adev, _gap_record(data), m_values;
                                          ci=ci, overlapping=overlapping, noise=noise, confidence=confidence)
    return _adev_gapfree(data, m_values; ci=ci, overlapping=overlapping, noise=noise, confidence=confidence)
end

function _mdev_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, noise::_NoiseChoice=:auto,
                       confidence::Float64=DEFAULT_CONFIDENCE, pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    _check_m(:mdev, m_values)
    x = _f64(data.x)
    devs = _mdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    neff = _neff_counts(:mdev, length(x), m_values)
    ci || return _result(data, confidence, :mdev, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = pre_noises !== nothing ? pre_noises :
             noise === :auto        ? identify_noise(x, m_values, dmin=0, dmax=2) :
                                      _stated_noises(noise, :mdev, taus, data.tau0)
    edfs = calculate_edf(:mdev, devs, noises, m_values, taus, length(x), (length(x) - 1) * data.tau0)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :mdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    mdev(data, m=Octave; ci=true, noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Modified Allan deviation `Mod σ_y(τ)` ([Allan and Barnes (1981)](@cite allan-1981-modified));
separates WPM and FPM and skips `NaN` gaps.

- `ci=true`: compute EDF and χ² confidence bounds.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function mdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, noise::_NoiseChoice=:auto,
              confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:mdev, _gap_record(data), m_values;
                                          ci=ci, noise=noise, confidence=confidence)
    return _mdev_gapfree(data, m_values; ci=ci, noise=noise, confidence=confidence)
end

function _tdev_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, noise::_NoiseChoice=:auto,
                       confidence::Float64=DEFAULT_CONFIDENCE, pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    res = _mdev_gapfree(data, m_values; ci=ci, noise=noise, confidence=confidence, pre_noises=pre_noises)
    factor = res.tau ./ sqrt(3.0)
    ci || return _result(data, confidence, :tdev, res.tau, res.dev .* factor, Symbol[], _CIBound[], Float64[], res.neff)
    return _result(data, confidence, :tdev, res.tau, res.dev .* factor, res.noise_type,
                   _scale_ci(res.ci, factor), res.edf, res.neff)
end

"""
    tdev(data, m=Octave; ci=true, noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Time deviation `σ_x(τ) = (τ / √3) * Mod σ_y(τ)` in s (skips `NaN` gaps).

- `ci=true`: compute EDF and χ² confidence bounds.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function tdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, noise::_NoiseChoice=:auto,
              confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:tdev, _gap_record(data), m_values;
                                          ci=ci, noise=noise, confidence=confidence)
    return _tdev_gapfree(data, m_values; ci=ci, noise=noise, confidence=confidence)
end

function _hdev_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, remove_drift::Bool=true,
                       overlapping::Bool=true, noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                       pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    _check_m(:hdev, m_values)
    x = _f64(data.x)
    devs = _hdev_core(x, m_values, data.tau0; overlapping=overlapping)
    taus = m_values .* data.tau0
    T = (length(x) - 1) * data.tau0
    neff = overlapping ? _neff_counts(:hdev, length(x), m_values) : _nonoverlapped_counts(3, length(x), m_values)
    ci || return _result(data, confidence, :hdev, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = pre_noises !== nothing ? pre_noises :
             noise === :auto        ? _hadamard_noise(x, m_values, remove_drift) :
                                      _stated_noises(noise, :hdev, taus, data.tau0)
    edfs = overlapping ? calculate_edf(:hdev, devs, noises, m_values, taus, length(x), T) :
                         _nonoverlapped_edf(3, noises, m_values, length(x))
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :hdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    hdev(data, m=Octave; ci=true, remove_drift=true, overlapping=true,
         noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Overlapping (or non-overlapped) Hadamard deviation `Hσ_y(τ)`; rejects linear frequency drift
and converges down to RRFM (`α = -4`). Skips `NaN` gaps when `overlapping=true`.

- `ci=true`: compute EDF and χ² confidence bounds.
- `remove_drift=true`: remove quadratic phase drift before noise identification (`false` matches Stable32).
- `overlapping=true`: use overlapping stride (`false` requires gap-free data).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RRFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function hdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, remove_drift::Bool=true,
              overlapping::Bool=true, noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:hdev, _gap_record(data), m_values;
                                          ci=ci, remove_drift=remove_drift, overlapping=overlapping,
                                          noise=noise, confidence=confidence)
    return _hdev_gapfree(data, m_values; ci=ci, remove_drift=remove_drift, overlapping=overlapping,
                         noise=noise, confidence=confidence)
end

function _mhdev_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, remove_drift::Bool=true,
                        noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                        pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    _check_m(:mhdev, m_values)
    x = _f64(data.x)
    devs = _mhdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    T = (length(x) - 1) * data.tau0
    neff = _neff_counts(:mhdev, length(x), m_values)
    ci || return _result(data, confidence, :mhdev, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = pre_noises !== nothing ? pre_noises :
             noise === :auto        ? _hadamard_noise(x, m_values, remove_drift) :
                                      _stated_noises(noise, :mhdev, taus, data.tau0)
    edfs = calculate_edf(:mhdev, devs, noises, m_values, taus, length(x), T)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :mhdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    mhdev(data, m=Octave; ci=true, remove_drift=true, noise=:auto,
          confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Modified Hadamard deviation `Mod σ_H(τ)` (drift-insensitive, separates WPM/FPM; skips `NaN` gaps).

- `ci=true`: compute EDF and χ² confidence bounds.
- `remove_drift=true`: remove quadratic phase drift before noise identification.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RRFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function mhdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, remove_drift::Bool=true,
               noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:mhdev, _gap_record(data), m_values;
                                          ci=ci, remove_drift=remove_drift, noise=noise, confidence=confidence)
    return _mhdev_gapfree(data, m_values; ci=ci, remove_drift=remove_drift, noise=noise, confidence=confidence)
end

function _htdev_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, remove_drift::Bool=true,
                        noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                        pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    res = _mhdev_gapfree(data, m_values; ci=ci, remove_drift=remove_drift,
                         noise=noise, confidence=confidence, pre_noises=pre_noises)
    factor = res.tau ./ sqrt(10.0 / 3.0)
    ci || return _result(data, confidence, :htdev, res.tau, res.dev .* factor,
                         Symbol[], _CIBound[], Float64[], res.neff)
    return _result(data, confidence, :htdev, res.tau, res.dev .* factor, res.noise_type,
                   _scale_ci(res.ci, factor), res.edf, res.neff)
end

"""
    htdev(data, m=Octave; ci=true, remove_drift=true, noise=:auto,
          confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Hadamard time deviation `σ_{x,H}(τ) = (τ / √(10/3)) * Mod σ_H(τ)` in s (drift-insensitive; skips `NaN` gaps).

- `ci=true`: compute EDF and χ² confidence bounds.
- `remove_drift=true`: remove quadratic phase drift before noise identification.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RRFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function htdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, remove_drift::Bool=true,
               noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:htdev, _gap_record(data), m_values;
                                          ci=ci, remove_drift=remove_drift, noise=noise, confidence=confidence)
    return _htdev_gapfree(data, m_values; ci=ci, remove_drift=remove_drift, noise=noise, confidence=confidence)
end

function _totdev_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                         correct_bias::Union{Bool,Symbol}=true, noise::_NoiseChoice=:auto,
                         confidence::Float64=DEFAULT_CONFIDENCE, pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    raw_devs = _totdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    T = (length(x) - 1) * data.tau0
    neff = _neff_counts(:totdev, length(x), m_values)
    mode = _bias_mode(correct_bias, :published)
    need_noise = mode !== :none || ci
    noises = !need_noise           ? Symbol[] :
             pre_noises !== nothing ? pre_noises :
             noise === :auto       ? identify_noise(x, m_values, dmin=0, dmax=2) :
                                     _stated_noises(noise, :adev, taus, data.tau0)
    devs = _unbias(raw_devs, mode, noises, :totvar, m_values, length(x))
    ci || return _result(data, confidence, :totdev, taus, devs, noises, _CIBound[], Float64[], neff)
    edfs = calculate_edf(:totdev, devs, noises, m_values, taus, length(x), T)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :totdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    totdev(data, m=Octave; ci=true, correct_bias=true, noise=:auto,
           confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Total deviation (TOTDEV) on gap-free data.

- `ci=true`: compute EDF and χ² confidence bounds.
- `correct_bias=true`: divide by `sqrt(B)` (`true`, `false`, `:published`, or `:stable32`).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function totdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, correct_bias::Union{Bool,Symbol}=true,
                noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:totdev, data, m_values)
    return _totdev_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias, noise=noise, confidence=confidence)
end

function _mtotdev_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                          correct_bias::Union{Bool,Symbol}=true, noise::_NoiseChoice=:auto,
                          confidence::Float64=DEFAULT_CONFIDENCE, pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    raw_devs = _mtotdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    T = (length(x) - 1) * data.tau0
    neff = _neff_counts(:mtotdev, length(x), m_values)
    mode = _bias_mode(correct_bias, :none)
    need_noise = mode !== :none || ci
    noises = !need_noise           ? Symbol[] :
             pre_noises !== nothing ? pre_noises :
             noise === :auto       ? identify_noise(x, m_values, dmin=0, dmax=2) :
                                     _stated_noises(noise, :mdev, taus, data.tau0)
    devs = _unbias(raw_devs, mode, noises, :mtot, m_values, length(x))
    ci || return _result(data, confidence, :mtotdev, taus, devs, noises, _CIBound[], Float64[], neff)
    edfs = calculate_edf(:mtotdev, devs, noises, m_values, taus, length(x), T)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :mtotdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    mtotdev(data, m=Octave; ci=true, correct_bias=true, noise=:auto,
            confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Modified total deviation (MTOTDEV) on gap-free data
([Howe and Vernotte (1999), Eqs. (5) and (7)](@cite howe-1999-modtotvar)).

- `ci=true`: compute EDF and χ² confidence bounds.
- `correct_bias=true`: divide by `sqrt(B)` (`true`, `false`, `:published`; `:stable32` applies no correction).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function mtotdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, correct_bias::Union{Bool,Symbol}=true,
                 noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:mtotdev, data, m_values)
    return _mtotdev_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias, noise=noise, confidence=confidence)
end

function _htotdev_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                          correct_bias::Union{Bool,Symbol}=true, remove_drift::Bool=true,
                          noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                          pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    raw_devs = _htotdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    T = (length(x) - 1) * data.tau0
    neff = _neff_counts(:htotdev, length(x), m_values)
    mode = _bias_mode(correct_bias, :published)
    need_noise = mode !== :none || ci
    noises = !need_noise           ? Symbol[] :
             pre_noises !== nothing ? pre_noises :
             noise === :auto       ? _hadamard_noise(x, m_values, remove_drift) :
                                     _stated_noises(noise, :hdev, taus, data.tau0)
    devs = _unbias(raw_devs, mode, noises, :htot, m_values, length(x))
    ci || return _result(data, confidence, :htotdev, taus, devs, noises, _CIBound[], Float64[], neff)
    edfs = calculate_edf(:htotdev, devs, noises, m_values, taus, length(x), T)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :htotdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    htotdev(data, m=Octave; ci=true, correct_bias=true, remove_drift=true,
            noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Hadamard total deviation (HTOTDEV) on gap-free data (drift-insensitive).

- `ci=true`: compute EDF and χ² confidence bounds.
- `correct_bias=true`: divide by `sqrt(B)` (`true`, `false`, `:published`, or `:stable32`).
- `remove_drift=true`: remove quadratic phase drift before noise identification.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RRFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function htotdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, correct_bias::Union{Bool,Symbol}=true,
                 remove_drift::Bool=true, noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:htotdev, data, m_values)
    return _htotdev_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias,
                            remove_drift=remove_drift, noise=noise, confidence=confidence)
end

function _ttotdev_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                          correct_bias::Union{Bool,Symbol}=true, noise::_NoiseChoice=:auto,
                          confidence::Float64=DEFAULT_CONFIDENCE, pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    res = _mtotdev_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias,
                           noise=noise, confidence=confidence, pre_noises=pre_noises)
    factor = res.tau ./ sqrt(3.0)
    ci || return _result(data, confidence, :ttotdev, res.tau, res.dev .* factor,
                         res.noise_type, _CIBound[], Float64[], res.neff)
    return _result(data, confidence, :ttotdev, res.tau, res.dev .* factor, res.noise_type,
                   _scale_ci(res.ci, factor), res.edf, res.neff)
end

"""
    ttotdev(data, m=Octave; ci=true, correct_bias=true, noise=:auto,
            confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Time total deviation `σ_{x,total}(τ) = (τ / √3) * MTOTDEV(τ)` in s on gap-free data.

- `ci=true`: compute EDF and χ² confidence bounds.
- `correct_bias=true`: bias-correction mode passed to [`mtotdev`](@ref).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function ttotdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, correct_bias::Union{Bool,Symbol}=true,
                 noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:ttotdev, data, m_values)
    return _ttotdev_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias, noise=noise, confidence=confidence)
end

function _mhtotdev_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                           correct_bias::Union{Bool,Symbol}=true, remove_drift::Bool=true,
                           noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                           pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    remove_drift && (x = _remove_quadratic(x))
    raw_devs = _mhtotdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    T = (length(x) - 1) * data.tau0
    neff = _neff_counts(:mhtotdev, length(x), m_values)
    mode = _bias_mode(correct_bias, :exact)
    need_noise = mode !== :none || ci
    noises = !need_noise           ? Symbol[] :
             pre_noises !== nothing ? pre_noises :
             noise === :auto       ? _hadamard_noise(x, m_values, remove_drift; detrended=remove_drift) :
                                     _stated_noises(noise, :mhdev, taus, data.tau0)
    devs = _unbias(raw_devs, mode, noises, :mhtot, m_values, length(x))
    ci || return _result(data, confidence, :mhtotdev, taus, devs, noises, _CIBound[], Float64[], neff)
    edfs = calculate_edf(:mhtotdev, devs, noises, m_values, taus, length(x), T)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :mhtotdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    mhtotdev(data, m=Octave; ci=true, correct_bias=true, remove_drift=true,
             noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Modified Hadamard total deviation (MHTOTDEV) on gap-free data (drift-insensitive).

- `ci=true`: compute EDF and χ² confidence bounds.
- `correct_bias=true`: divide by `sqrt(B)` (`true` uses the exact table; also `false`, `:published`, `:stable32`).
- `remove_drift=true`: remove quadratic phase drift before computing and identifying noise.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RRFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function mhtotdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, correct_bias::Union{Bool,Symbol}=true,
                  remove_drift::Bool=true, noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:mhtotdev, data, m_values)
    return _mhtotdev_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias,
                             remove_drift=remove_drift, noise=noise, confidence=confidence)
end

function _mtie_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true,
                       confidence::Float64=DEFAULT_CONFIDENCE)
    _check_m(:mtie, m_values)
    devs = _mtie_core(_f64(data.x), m_values, data.tau0)
    return _result(data, confidence, :mtie, m_values .* data.tau0, devs, Symbol[], _CIBound[], Float64[],
                   _neff_counts(:mtie, length(data.x), m_values))
end

"""
    mtie(data, m=Octave; ci=true, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Maximum time interval error `MTIE(m*τ₀)` in s: peak-to-peak phase excursion in sliding `m+1`-sample windows.

- `ci=true`, `confidence=DEFAULT_CONFIDENCE`: accepted for interface uniformity and ignored (MTIE has no CI).
"""
function mtie(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:mtie, _gap_record(data), m_values; ci=ci, confidence=confidence)
    return _mtie_gapfree(data, m_values; ci=ci, confidence=confidence)
end

function _tierms_gapfree(data::PhaseData, m_values::Vector{Int}; ci::Bool=true,
                         confidence::Float64=DEFAULT_CONFIDENCE)
    _check_m(:tierms, m_values)
    devs = _tierms_core(_f64(data.x), m_values, data.tau0)
    return _result(data, confidence, :tierms, m_values .* data.tau0, devs, Symbol[], _CIBound[], Float64[],
                   _neff_counts(:tierms, length(data.x), m_values))
end

"""
    tierms(data, m=Octave; ci=true, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

RMS time interval error `TIE_rms(m*τ₀) = rms(x[i+m] - x[i])` in s (skips `NaN` gaps).

- `ci=true`, `confidence=DEFAULT_CONFIDENCE`: accepted for interface uniformity and ignored (TIE_rms has no CI).
"""
function tierms(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, confidence::Float64=DEFAULT_CONFIDENCE)
    _has_gaps(data) && return _gap_result(:tierms, _gap_record(data), m_values; ci=ci, confidence=confidence)
    return _tierms_gapfree(data, m_values; ci=ci, confidence=confidence)
end

function _pdev_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                       noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                       pre_noises::Union{Vector{Symbol},Nothing}=nothing)
    devs = _pdev_core(x, m_values, data.tau0)
    taus = m_values .* data.tau0
    neff = _neff_counts(:pdev, length(x), m_values)
    ci || return _result(data, confidence, :pdev, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = pre_noises !== nothing ? pre_noises :
             noise === :auto        ? identify_noise(x, m_values, dmin=0, dmax=2) :
                                      _stated_noises(noise, :mdev, taus, data.tau0)
    edfs = calculate_edf(:pdev, devs, noises, m_values, taus, length(x), (length(x) - 1) * data.tau0)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :pdev, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    pdev(data, m=Octave; ci=true, noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Parabolic deviation (PDEV), the Ω-counter variance
([Vernotte et al. (2016), Eq. (15)](@cite vernotte-2016-pvar)); equals ADEV at `m = 1`, requires gap-free data.

- `ci=true`: compute EDF and χ² confidence bounds.
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function pdev(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, noise::_NoiseChoice=:auto,
              confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:pdev, data, m_values)
    return _pdev_gapfree(data, x, m_values; ci=ci, noise=noise, confidence=confidence)
end

function _theo1_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                        correct_bias::Union{Bool,Symbol}=true, noise::_NoiseChoice=:auto,
                        confidence::Float64=DEFAULT_CONFIDENCE, pre_noises::Union{Vector{Symbol},Nothing}=nothing,
                        pre_xr::Union{Vector{Float64},Nothing}=nothing, pre_raw::Union{Vector{Float64},Nothing}=nothing,
                        pre_ratio::Union{Float64,Nothing}=nothing)
    N = length(x)
    xr = pre_xr === nothing ? _theo1_shifted(x) : pre_xr
    raw_devs = pre_raw === nothing ? _theo1_core_shifted(xr, m_values, data.tau0) : pre_raw
    taus = 0.75 .* m_values .* data.tau0
    T = (N - 1) * data.tau0
    neff = _neff_counts(:theo1, N, m_values)
    mode = _bias_mode(correct_bias, :stable32)
    devs = if mode === :none
        raw_devs
    elseif mode === :stable32
        raw_devs .* sqrt(_stable32_theobr_ratio(x, data.tau0))
    elseif pre_ratio !== nothing
        raw_devs .* sqrt(pre_ratio)
    else
        known = Dict{Int,Float64}()
        sizehint!(known, length(m_values))
        @inbounds for k in eachindex(m_values)
            known[m_values[k]] = raw_devs[k]
        end
        raw_devs .* sqrt(_theobr_ratio(x, data.tau0; howe=mode === :published, xr=xr, known=known))
    end
    ci || return _result(data, confidence, :theo1, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = pre_noises !== nothing ? pre_noises :
             noise === :auto        ? identify_noise(x, m_values, dmin=0, dmax=2) :
                                      _stated_noises(noise, :adev, taus, data.tau0)
    edfs = mode === :none ? calculate_edf(:theo1, devs, noises, m_values, taus, N, T) :
                            _theobr_edfs(noises, m_values, N; howe=mode === :published)
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :theo1, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    theo1(data, m=Octave; ci=true, correct_bias=true, noise=:auto,
          confidence=DEFAULT_CONFIDENCE) -> StabilityResult

Thêo1 / ThêoBR deviation at even `m ∈ [2, N-1]` (effective `τ = 0.75 * m * τ₀`) on gap-free data.

- `ci=true`: compute EDF and χ² confidence bounds (`NaN` for bias-removed ThêoBR on `:WPM`/`:FPM`, where one scalar ratio leaves an `m`-dependent bias).
- `correct_bias=true`: `true` (SP1065 ThêoBR), `:published` (Howe T/10), `:stable32`, or `false` (raw Thêo1).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function theo1(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, correct_bias::Union{Bool,Symbol}=true,
               noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:theo1, data, m_values)
    return _theo1_gapfree(data, x, m_values; ci=ci, correct_bias=correct_bias, noise=noise, confidence=confidence)
end

function _theoh_split(m_values::Vector{Int}, N::Int)
    adev_idx, theo_idx = Int[], Int[]
    for (j, m) in enumerate(m_values)
        push!(_theoh_is_adev(m, N) ? adev_idx : theo_idx, j)
    end
    adev_ms = m_values[adev_idx]
    theo_ms = Int[_theoh_theo_m(m) for m in m_values[theo_idx]]
    return adev_idx, theo_idx, adev_ms, theo_ms
end

function _theoh_gapfree(data::PhaseData, x::Vector{Float64}, m_values::Vector{Int}; ci::Bool=true,
                        noise::_NoiseChoice=:auto, confidence::Float64=DEFAULT_CONFIDENCE,
                        pre_adev_noises::Union{Vector{Symbol},Nothing}=nothing,
                        pre_theo_noises::Union{Vector{Symbol},Nothing}=nothing,
                        pre_xr::Union{Vector{Float64},Nothing}=nothing,
                        pre_raw_theo::Union{Vector{Float64},Nothing}=nothing,
                        pre_ratio::Union{Float64,Nothing}=nothing)
    N, tau0 = length(x), data.tau0
    T, n_pts = (N - 1) * tau0, length(m_values)
    adev_idx, theo_idx, adev_ms, theo_ms = _theoh_split(m_values, N)
    taus = Float64[m * tau0 for m in m_values]
    devs = fill(NaN, n_pts)
    adev_devs = _adev_core(x, adev_ms, tau0)
    devs[adev_idx] = adev_devs
    theo_devs = if isempty(theo_idx)
        Float64[]
    else
        xr = pre_xr === nothing ? _theo1_shifted(x) : pre_xr
        raw_theo = pre_raw_theo === nothing ? _theo1_core_shifted(xr, theo_ms, tau0) : pre_raw_theo
        ratio = if pre_ratio !== nothing
            pre_ratio
        else
            known = Dict{Int,Float64}()
            sizehint!(known, length(theo_ms))
            @inbounds for k in eachindex(theo_ms)
                known[theo_ms[k]] = raw_theo[k]
            end
            _theobr_ratio(x, tau0; xr=xr, known=known)
        end
        raw_theo .* sqrt(ratio)
    end
    devs[theo_idx] = theo_devs
    taus[theo_idx] = 0.75 .* theo_ms .* tau0
    neff = _neff_counts(:theoh, N, m_values)
    ci || return _result(data, confidence, :theoh, taus, devs, Symbol[], _CIBound[], Float64[], neff)
    noises = noise === :auto ? fill(:WFM, n_pts) : _stated_noises(noise, :adev, taus, tau0)
    edfs = fill(NaN, n_pts)
    if noise === :auto
        need_a = !isempty(adev_idx) && pre_adev_noises === nothing
        need_t = !isempty(theo_idx) && pre_theo_noises === nothing
        x_clean = (need_a || need_t) ? _preprocess(x) : x
        if !isempty(adev_idx)
            noises[adev_idx] = if pre_adev_noises !== nothing
                pre_adev_noises
            else
                alphas_a, ok_a = _noise_alphas(x_clean, adev_ms, 0, 2, true, :averaged, true)
                _fill_noise_symbols(alphas_a, ok_a, adev_ms)
            end
        end
        if !isempty(theo_idx)
            noises[theo_idx] = if pre_theo_noises !== nothing
                pre_theo_noises
            else
                alphas_t, ok_t = _noise_alphas(x_clean, theo_ms, 0, 2, true, :averaged, true)
                _fill_noise_symbols(alphas_t, ok_t, theo_ms)
            end
        end
    end
    !isempty(adev_idx) && (edfs[adev_idx] = calculate_edf(:adev, adev_devs, noises[adev_idx], adev_ms,
                                                          taus[adev_idx], N, T))
    !isempty(theo_idx) && (edfs[theo_idx] = _theobr_edfs(noises[theo_idx], theo_ms, N))
    lower, upper = confidence_intervals(devs, edfs, confidence)
    return _result(data, confidence, :theoh, taus, devs, noises, _zip_ci(lower, upper), edfs, neff)
end

"""
    theoh(data, m=Octave; ci=true, noise=:auto, confidence=DEFAULT_CONFIDENCE) -> StabilityResult

ThêoH hybrid deviation on gap-free data: ADEV for `m*τ₀ <= 0.2*T`, ThêoBR above.

- `ci=true`: compute EDF and χ² confidence bounds (`NaN` on the ThêoBR segment when `:WPM`/`:FPM`).
- `noise=:auto`: noise type (`:auto`, `:WPM`..`:RWFM`, vector per `m`, or `PowerLawFit`).
- `confidence=DEFAULT_CONFIDENCE`: two-sided confidence level in `(0, 1)`.
"""
function theoh(data::PhaseData, m_values::Vector{Int}; ci::Bool=true, noise::_NoiseChoice=:auto,
               confidence::Float64=DEFAULT_CONFIDENCE)
    x = _gapfree(:theoh, data, m_values)
    return _theoh_gapfree(data, x, m_values; ci=ci, noise=noise, confidence=confidence)
end

function _dynamic_dev(core::F, dev_sym::Symbol, data::PhaseData, m_values::Vector{Int};
                      window::Int, step::Int, min_window::Int) where {F}
    x = _gapfree(dev_sym, data, m_values)
    N = length(x)
    window <= N || throw(ArgumentError("$dev_sym: window=$window exceeds the record length N=$N"))
    window >= min_window || throw(ArgumentError(
        "$dev_sym: window=$window is too short to support any averaging factor (need ≥ $min_window samples)"))
    step >= 1 || throw(ArgumentError("$dev_sym: step must be ≥ 1, got $step"))
    starts = 1:step:(N - window + 1)
    taus = m_values .* data.tau0
    centers = Float64[(s - 1 + (window - 1) / 2) * data.tau0 for s in starts]
    dev = Matrix{Float64}(undef, length(starts), length(m_values))
    if core === _adev_core || core === _hdev_core
        diff_order = core === _adev_core ? 2 : 3
        norm = diff_order == 2 ? 2.0 : 6.0
        tau0_sq = data.tau0^2
        @inbounds for (k, m) in enumerate(m_values)
            n = window - diff_order * m
            if n < 2
                for i in eachindex(starts)
                    dev[i, k] = NaN
                end
                continue
            end
            denom = norm * n * Float64(m)^2 * tau0_sq
            if diff_order == 2
                for (i, s) in enumerate(starts)
                    acc = 0.0
                    @simd for j in s:(s + n - 1)
                        d2 = x[j + 2m] - 2x[j + m] + x[j]
                        acc += d2 * d2
                    end
                    dev[i, k] = sqrt(acc / denom)
                end
            else
                for (i, s) in enumerate(starts)
                    acc = 0.0
                    @simd for j in s:(s + n - 1)
                        d3 = x[j + 3m] - 3.0 * x[j + 2m] + 3.0 * x[j + m] - x[j]
                        acc += d3 * d3
                    end
                    dev[i, k] = sqrt(acc / denom)
                end
            end
        end
    else
        buf = Vector{Float64}(undef, window)
        for (i, s) in enumerate(starts)
            copyto!(buf, 1, x, s, window)
            dev[i, :] = core(buf, m_values, data.tau0)
        end
    end
    return DynamicStabilityResult(dev_sym, centers, taus, dev, window, data.tau0)
end

"""
    dadev(data, m=Octave; window=_default_window(length(data)), step=window÷2) -> DynamicStabilityResult

Dynamic Allan deviation `σ_y(t, τ)` on sliding windows of gap-free data
([McKelvy et al. (2026)](@cite mckelvy-2026-telemetry-stability)); no CI is reported
(confidence surfaces of [Galleani (2011)](@cite galleani-2011-davar-confidence) are not implemented).

- `window`: window length in samples (default largest power of two `<= N ÷ 8`, at least 16).
- `step=window÷2`: stride between consecutive windows in samples.
"""
dadev(data::PhaseData, m_values::Vector{Int};
      window::Int=_default_window(length(data.x)), step::Int=window ÷ 2) =
    _dynamic_dev(_adev_core, :dadev, data, m_values; window=window, step=step, min_window=4) # N_w - 2m >= 2 at m=1

"""
    dhdev(data, m=Octave; window=_default_window(length(data)), step=window÷2) -> DynamicStabilityResult

Dynamic Hadamard deviation `Hσ_y(t, τ)` on sliding windows of gap-free data (drift-insensitive).

- `window`: window length in samples (default largest power of two `<= N ÷ 8`, at least 16).
- `step=window÷2`: stride between consecutive windows in samples.
"""
dhdev(data::PhaseData, m_values::Vector{Int};
      window::Int=_default_window(length(data.x)), step::Int=window ÷ 2) =
    _dynamic_dev(_hdev_core, :dhdev, data, m_values; window=window, step=step, min_window=5) # N_w - 3m >= 2 at m=1

dadev(data::AbstractTimingData, taus::TauMode=Octave; window::Int=_default_window(length(data)), kwargs...) =
    dadev(data, tau_values(taus, window, :adev); window=window, kwargs...)
dhdev(data::AbstractTimingData, taus::TauMode=Octave; window::Int=_default_window(length(data)), kwargs...) =
    dhdev(data, tau_values(taus, window, :hdev); window=window, kwargs...)

function _default_window(N::Int)
    w = 16
    while 2w <= N ÷ 8
        w *= 2
    end
    return min(w, N)
end

identify_noise(data::AbstractTimingData, taus::TauMode; kwargs...) =
    identify_noise(data, tau_values(taus, length(data), :adev); kwargs...)
identify_noise(data::AbstractTimingData; kwargs...) = identify_noise(data, Octave; kwargs...)
