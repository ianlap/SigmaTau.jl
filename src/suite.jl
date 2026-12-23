# Multi-estimator stability suite runner.

"""
    DEFAULT_DEVIATIONS

Default estimators run by [`stability`](@ref): `(:adev, :mdev, :hdev, :mhdev)`.
"""
const DEFAULT_DEVIATIONS = (:adev, :mdev, :hdev, :mhdev)
const _GAP_TOLERANT_DEVS = (:adev, :mdev, :tdev, :hdev, :mhdev, :htdev, :mtie, :tierms)

_suite_keyword_error(k::Symbol) = ArgumentError(k === :m_values ?
    "stability: the averaging factors are the keyword m, a TauMode or an integer vector" :
    "stability: no keyword $k; it takes devs, m, ci, confidence, correct_bias, remove_drift and noise, " *
    "and the other keywords of an estimator go to that estimator's own function")

function _union_ms(lists::Vector{Vector{Int}})
    total = 0
    for v in lists
        total += length(v)
    end
    all_ms = Vector{Int}(undef, total)
    pos = 1
    for v in lists
        copyto!(all_ms, pos, v, 1, length(v))
        pos += length(v)
    end
    sort!(all_ms)
    return unique!(all_ms)
end

function _map_noise_symbols(all_ms::Vector{Int}, all_alphas::Vector{Int},
                            all_ok::BitVector, ms::Vector{Int})
    n = length(ms)
    sub_alphas = Vector{Int}(undef, n)
    sub_ok = falses(n)
    @inbounds for k in 1:n
        idx = searchsortedfirst(all_ms, ms[k])
        sub_alphas[k] = all_alphas[idx]
        sub_ok[k] = all_ok[idx]
    end
    return _fill_noise_symbols(sub_alphas, sub_ok, ms)
end

function _suite_derived_parents(names::Vector{Symbol}, ms_list::Vector{Vector{Int}})
    n_est = length(names)
    parent = zeros(Int, n_est)
    mdev_i = findfirst(==(:mdev), names)
    mhdev_i = findfirst(==(:mhdev), names)
    mtot_i = findfirst(==(:mtotdev), names)
    for i in 1:n_est
        name = names[i]
        if name === :tdev && mdev_i !== nothing && ms_list[i] == ms_list[mdev_i]
            parent[i] = mdev_i
        elseif name === :htdev && mhdev_i !== nothing && ms_list[i] == ms_list[mhdev_i]
            parent[i] = mhdev_i
        elseif name === :ttotdev && mtot_i !== nothing && ms_list[i] == ms_list[mtot_i]
            parent[i] = mtot_i
        end
    end
    return parent
end

function _derive_scaled_result(name::Symbol, base::StabilityResult, factor_denom::Float64,
                               confidence::Float64, ci::Bool)
    factor = base.tau ./ sqrt(factor_denom)
    devs = base.dev .* factor
    ci || return StabilityResult(name, base.tau, devs, base.noise_type, _CIBound[], Float64[],
                                 base.neff, base.tau0, base.n, NaN)
    return StabilityResult(name, base.tau, devs, base.noise_type, _scale_ci(base.ci, factor),
                           base.edf, base.neff, base.tau0, base.n, confidence)
end

function _suite_apply_derived!(results::Vector{StabilityResult}, names::Vector{Symbol},
                               parent::Vector{Int}, c::Float64, ci::Bool)
    for i in eachindex(results)
        p = parent[i]
        p == 0 && continue
        denom = names[i] === :htdev ? 10.0 / 3.0 : 3.0 # τ/√3 for TDEV/TTOTDEV, τ/√(10/3) for HTDEV
        results[i] = _derive_scaled_result(names[i], results[p], denom, c, ci)
    end
    return results
end

function _suite_shared_theo(x::Vector{Float64}, tau0::Float64, names::Vector{Symbol},
                            ms_list::Vector{Vector{Int}}, correct_bias::Union{Bool,Symbol})
    theo1_i = findfirst(==(:theo1), names)
    theoh_i = findfirst(==(:theoh), names)
    if !(correct_bias === true && theo1_i !== nothing && theoh_i !== nothing)
        return false, 0, 0, Float64[], Float64[], Float64[], NaN
    end
    N = length(x)
    _, theo_idx_h, _, theo_ms_h = _theoh_split(ms_list[theoh_i], N)
    shared_xr = _theo1_shifted(x)
    shared_raw_theo1 = _theo1_core_shifted(shared_xr, ms_list[theo1_i], tau0)
    shared_raw_theoh = isempty(theo_idx_h) ? Float64[] : _theo1_core_shifted(shared_xr, theo_ms_h, tau0)
    known = Dict{Int,Float64}() # reuse raw Thêo1/ThêoH values inside _theobr_ratio
    sizehint!(known, length(ms_list[theo1_i]) + length(theo_ms_h))
    @inbounds for k in eachindex(ms_list[theo1_i])
        known[ms_list[theo1_i][k]] = shared_raw_theo1[k]
    end
    @inbounds for k in eachindex(theo_ms_h)
        known[theo_ms_h[k]] = shared_raw_theoh[k]
    end
    shared_ratio = _theobr_ratio(x, tau0; howe=false, xr=shared_xr, known=known)
    return true, theo1_i, theoh_i, shared_xr, shared_raw_theo1, shared_raw_theoh, shared_ratio
end

function _suite_precompute_noises_gapfree(x::Vector{Float64}, names::Vector{Symbol}, ms_list::Vector{Vector{Int}},
                                          parent::Vector{Int}, N::Int, remove_drift::Bool)
    n_est = length(names)
    has_pre = falses(n_est)
    pre_noises = Vector{Symbol}[Symbol[] for _ in 1:n_est]
    has_theoh_a = falses(n_est)
    has_theoh_t = falses(n_est)
    pre_theoh_a = Vector{Symbol}[Symbol[] for _ in 1:n_est]
    pre_theoh_t = Vector{Symbol}[Symbol[] for _ in 1:n_est]
    group_a_lists = Vector{Int}[] # Allan family shares dmax = 2 noise ID
    group_a_idx = Int[]
    group_a_kind = Int[]
    group_h_lists = Vector{Int}[] # Hadamard family shares dmax = 3 noise ID
    group_h_idx = Int[]
    for i in 1:n_est
        parent[i] == 0 || continue
        name = names[i]
        if name in (:adev, :mdev, :tdev, :totdev, :mtotdev, :ttotdev, :pdev, :theo1)
            push!(group_a_lists, ms_list[i])
            push!(group_a_idx, i)
            push!(group_a_kind, 0)
        elseif name === :theoh
            adev_idx, theo_idx, adev_ms, theo_ms = _theoh_split(ms_list[i], N)
            if !isempty(adev_idx)
                push!(group_a_lists, adev_ms)
                push!(group_a_idx, i)
                push!(group_a_kind, 1)
            end
            if !isempty(theo_idx)
                push!(group_a_lists, theo_ms)
                push!(group_a_idx, i)
                push!(group_a_kind, 2)
            end
        elseif name in (:hdev, :mhdev, :htdev, :htotdev) || (name === :mhtotdev && !remove_drift)
            push!(group_h_lists, ms_list[i])
            push!(group_h_idx, i)
        end
    end
    if length(group_a_lists) >= 2
        all_ms_a = _union_ms(group_a_lists)
        alphas_a, ok_a = _noise_alphas(_preprocess(x), all_ms_a, 0, 2, true, :averaged, true)
        for j in eachindex(group_a_idx)
            i = group_a_idx[j]
            kind_j = group_a_kind[j]
            mapped = _map_noise_symbols(all_ms_a, alphas_a, ok_a, group_a_lists[j])
            if kind_j == 0
                pre_noises[i] = mapped
                has_pre[i] = true
            elseif kind_j == 1
                pre_theoh_a[i] = mapped
                has_theoh_a[i] = true
            else
                pre_theoh_t[i] = mapped
                has_theoh_t[i] = true
            end
        end
    end
    if length(group_h_lists) >= 2
        all_ms_h = _union_ms(group_h_lists)
        x_clean_h = remove_drift ? _preprocess(_noise_detrend(x)) : _preprocess(x)
        alphas_h, ok_h = _noise_alphas(x_clean_h, all_ms_h, 0, 3, true, :averaged, !remove_drift)
        for j in eachindex(group_h_idx)
            i = group_h_idx[j]
            pre_noises[i] = _map_noise_symbols(all_ms_h, alphas_h, ok_h, group_h_lists[j])
            has_pre[i] = true
        end
    end
    return has_pre, pre_noises, has_theoh_a, has_theoh_t, pre_theoh_a, pre_theoh_t
end

function _stability_gapfree(pd::PhaseData{Float64}, names::Vector{Symbol}, ms_list::Vector{Vector{Int}},
                            ci::Bool, c::Float64, correct_bias::Union{Bool,Symbol},
                            remove_drift::Bool, noise::_NoiseChoice)
    n_est = length(names)
    x = pd.x
    N = length(x)
    for i in 1:n_est
        _check_m(names[i], ms_list[i])
    end
    parent = _suite_derived_parents(names, ms_list)
    results = Vector{StabilityResult}(undef, n_est)
    has_shared, theo1_i, theoh_i, shared_xr, shared_raw_theo1, shared_raw_theoh, shared_ratio =
        _suite_shared_theo(x, pd.tau0, names, ms_list, correct_bias)
    if ci && noise === :auto
        has_pre, pre_noises, has_theoh_a, has_theoh_t, pre_theoh_a, pre_theoh_t =
            _suite_precompute_noises_gapfree(x, names, ms_list, parent, N, remove_drift)
    else
        has_pre = falses(n_est)
        pre_noises = Vector{Symbol}[Symbol[] for _ in 1:n_est]
        has_theoh_a = falses(n_est)
        has_theoh_t = falses(n_est)
        pre_theoh_a = Vector{Symbol}[Symbol[] for _ in 1:n_est]
        pre_theoh_t = Vector{Symbol}[Symbol[] for _ in 1:n_est]
    end
    for i in 1:n_est
        parent[i] == 0 || continue
        name = names[i]
        ms = ms_list[i]
        pn = has_pre[i] ? pre_noises[i] : nothing
        results[i] = if name === :adev
            _adev_gapfree(pd, ms; ci=ci, confidence=c, noise=noise, pre_noises=pn)
        elseif name === :mdev
            _mdev_gapfree(pd, ms; ci=ci, confidence=c, noise=noise, pre_noises=pn)
        elseif name === :tdev
            _tdev_gapfree(pd, ms; ci=ci, confidence=c, noise=noise, pre_noises=pn)
        elseif name === :hdev
            _hdev_gapfree(pd, ms; ci=ci, confidence=c, remove_drift=remove_drift, noise=noise, pre_noises=pn)
        elseif name === :mhdev
            _mhdev_gapfree(pd, ms; ci=ci, confidence=c, remove_drift=remove_drift, noise=noise, pre_noises=pn)
        elseif name === :htdev
            _htdev_gapfree(pd, ms; ci=ci, confidence=c, remove_drift=remove_drift, noise=noise, pre_noises=pn)
        elseif name === :totdev
            _totdev_gapfree(pd, x, ms; ci=ci, confidence=c, correct_bias=correct_bias, noise=noise, pre_noises=pn)
        elseif name === :mtotdev
            _mtotdev_gapfree(pd, x, ms; ci=ci, confidence=c, correct_bias=correct_bias, noise=noise, pre_noises=pn)
        elseif name === :ttotdev
            _ttotdev_gapfree(pd, x, ms; ci=ci, confidence=c, correct_bias=correct_bias, noise=noise, pre_noises=pn)
        elseif name === :htotdev
            _htotdev_gapfree(pd, x, ms; ci=ci, confidence=c, correct_bias=correct_bias,
                             remove_drift=remove_drift, noise=noise, pre_noises=pn)
        elseif name === :mhtotdev
            _mhtotdev_gapfree(pd, x, ms; ci=ci, confidence=c, correct_bias=correct_bias,
                              remove_drift=remove_drift, noise=noise, pre_noises=pn)
        elseif name === :theo1
            use_shared = has_shared && i == theo1_i
            _theo1_gapfree(pd, x, ms; ci=ci, confidence=c, correct_bias=correct_bias, noise=noise,
                           pre_noises=pn, pre_xr=use_shared ? shared_xr : nothing,
                           pre_raw=use_shared ? shared_raw_theo1 : nothing,
                           pre_ratio=use_shared ? shared_ratio : nothing)
        elseif name === :theoh
            use_shared = has_shared && i == theoh_i
            pa = has_theoh_a[i] ? pre_theoh_a[i] : nothing
            pt = has_theoh_t[i] ? pre_theoh_t[i] : nothing
            _theoh_gapfree(pd, x, ms; ci=ci, confidence=c, noise=noise,
                           pre_adev_noises=pa, pre_theo_noises=pt,
                           pre_xr=use_shared ? shared_xr : nothing,
                           pre_raw_theo=use_shared ? shared_raw_theoh : nothing,
                           pre_ratio=use_shared ? shared_ratio : nothing)
        elseif name === :pdev
            _pdev_gapfree(pd, x, ms; ci=ci, confidence=c, noise=noise, pre_noises=pn)
        elseif name === :mtie
            _mtie_gapfree(pd, ms; ci=ci, confidence=c)
        else
            _tierms_gapfree(pd, ms; ci=ci, confidence=c)
        end
    end
    return _suite_apply_derived!(results, names, parent, c, ci)
end

function _stability_gapped(data, names::Vector{Symbol}, ms_list::Vector{Vector{Int}},
                           ci::Bool, c::Float64, remove_drift::Bool, noise::_NoiseChoice)
    n_est = length(names)
    for i in 1:n_est
        _check_m(names[i], ms_list[i])
        names[i] in _GAP_TOLERANT_DEVS || throw(ArgumentError(
            "$(names[i]): the record has NaN gaps, which this estimator cannot skip; fill them with fillgaps first"))
    end
    g = _gap_record(data)
    parent = _suite_derived_parents(names, ms_list)
    results = Vector{StabilityResult}(undef, n_est)
    has_pre = falses(n_est)
    pre_noises = Vector{Vector{Symbol}}(undef, n_est)
    for i in 1:n_est
        pre_noises[i] = Symbol[]
    end
    if ci && noise === :auto
        group_a_lists = Vector{Int}[]
        group_a_idx = Int[]
        group_h_lists = Vector{Int}[]
        group_h_idx = Int[]
        for i in 1:n_est
            parent[i] == 0 || continue
            name = names[i]
            if name in (:adev, :mdev, :tdev)
                push!(group_a_lists, ms_list[i])
                push!(group_a_idx, i)
            elseif name in (:hdev, :mhdev, :htdev)
                push!(group_h_lists, ms_list[i])
                push!(group_h_idx, i)
            end
        end
        if length(group_a_lists) >= 2
            all_ms_a = _union_ms(group_a_lists)
            alphas_a, ok_a = g.bad[end] == 0 ?
                _noise_alphas(_preprocess(g.x), all_ms_a, 0, 2, true, :averaged, true) :
                _gap_noise_alphas(g.raw, g.edges, all_ms_a, 0, 2, true, :averaged, true)
            for j in eachindex(group_a_idx)
                i = group_a_idx[j]
                pre_noises[i] = _map_noise_symbols(all_ms_a, alphas_a, ok_a, group_a_lists[j])
                has_pre[i] = true
            end
        end
        if length(group_h_lists) >= 2
            all_ms_h = _union_ms(group_h_lists)
            alphas_h, ok_h = if g.bad[end] == 0
                x_clean_h = remove_drift ? _preprocess(_noise_detrend(g.x)) : _preprocess(g.x)
                _noise_alphas(x_clean_h, all_ms_h, 0, 3, true, :averaged, !remove_drift)
            else
                _gap_noise_alphas(g.raw, g.edges, all_ms_h, 0, 3, remove_drift, :averaged, !remove_drift)
            end
            for j in eachindex(group_h_idx)
                i = group_h_idx[j]
                pre_noises[i] = _map_noise_symbols(all_ms_h, alphas_h, ok_h, group_h_lists[j])
                has_pre[i] = true
            end
        end
    end
    for i in 1:n_est
        parent[i] == 0 || continue
        pn = has_pre[i] ? pre_noises[i] : nothing
        results[i] = _gap_result(names[i], g, ms_list[i]; ci=ci, remove_drift=remove_drift,
                                 noise=noise, confidence=c, pre_noises=pn)
    end
    return _suite_apply_derived!(results, names, parent, c, ci)
end

function _stability(data, N::Int, kind::Symbol, tau0::Float64;
                    devs=DEFAULT_DEVIATIONS, m=Octave, ci::Bool=true,
                    confidence::Real=DEFAULT_CONFIDENCE, correct_bias::Union{Bool,Symbol}=true,
                    remove_drift::Bool=true, noise::_NoiseChoice=:auto, kw...)
    isempty(kw) || throw(_suite_keyword_error(first(keys(kw))))
    names = Symbol[]
    for sym in (devs isa Union{Symbol,AbstractString} ? (devs,) : devs)
        push!(names, Symbol(sym))
    end
    mode_sym = m isa TauMode ? Symbol(string(m)) : :explicit
    c = Float64(confidence)
    isempty(names) && return StabilitySuite(StabilityResult[], kind, tau0, N, ci ? c : NaN, mode_sym)
    ms_explicit = m isa TauMode ? Int[] : collect(Int, m)
    ms_list = Vector{Vector{Int}}(undef, length(names))
    for i in eachindex(names)
        name = names[i]
        if m isa TauMode
            ms_list[i] = _resolve_m(name, m, N)
        else
            name in (:dadev, :dhdev) && throw(_dynamic_error(name))
            name in _ESTIMATOR_NAMES || throw(_unknown_error(name))
            ms_list[i] = ms_explicit
        end
    end
    results = if !_has_gaps(data)
        pd = data isa FrequencyData ? _freq_to_phase(data) :
             data isa PhaseData{Float64} ? data :
             PhaseData(Vector{Float64}(data.x), data.tau0; source=data.source, start=data.start)
        _stability_gapfree(pd, names, ms_list, ci, c, correct_bias, remove_drift, noise)
    else
        _stability_gapped(data, names, ms_list, ci, c, remove_drift, noise)
    end
    return StabilitySuite(results, kind, tau0, N, ci ? c : NaN, mode_sym)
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
