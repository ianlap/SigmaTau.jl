# Multi-clock stability separation: N-cornered hat and Groslambert covariance with χ²/KLTS CIs.

const _HAT_DEVIATIONS = (:adev, :mdev, :hdev, :mhdev, :pdev, :tdev, :htdev) # additive-variance estimators

"""
Per-clock `StabilityResult` vector returned by [`ncornered_hat`](@ref) or [`groslambert`](@ref),
indexable by `Int` or clock name.
"""
struct HatResult <: AbstractVector{StabilityResult}
    "Clock names."
    names::Vector{String}
    "Per-clock `StabilityResult`s on a shared `τ` grid."
    clocks::Vector{StabilityResult}
    "Separation method (`:hat` or `:groslambert`)."
    method::Symbol
    function HatResult(names::AbstractVector{<:AbstractString}, clocks::Vector{StabilityResult}, method::Symbol)
        length(names) == length(clocks) || throw(ArgumentError(
            "$(length(names)) clock names for $(length(clocks)) clocks"))
        return new(String.(names), clocks, method)
    end
end

Base.size(h::HatResult) = size(h.clocks)
Base.getindex(h::HatResult, i::Int) = h.clocks[i]
function Base.getindex(h::HatResult, name::AbstractString)
    i = findfirst(==(name), h.names)
    i === nothing && throw(KeyError(name))
    return h.clocks[i]
end

_hat_title(h::HatResult) =
    string(isempty(h.clocks) ? "" : uppercase(string(h.clocks[1].deviation_type)), " of ",
           length(h.clocks), " clocks, ", h.method === :hat ? "N-cornered hat" : "Groslambert covariance")

Base.show(io::IO, h::HatResult) = print(io, "HatResult(", _hat_title(h), ": ", join(h.names, ", "), ")")

function Base.show(io::IO, ::MIME"text/plain", h::HatResult)
    print(io, _hat_title(h))
    isempty(h.clocks) && return
    tau = h.clocks[1].tau
    n = length(tau)
    _print_table(io, ["tau"; h.names], n, _table_rows(n),
                 i -> [_show4g(tau[i]); [_show4g(r.dev[i]) for r in h.clocks]])
end

function _nch_pair(pairwise::AbstractMatrix{StabilityResult}, i::Int, j::Int)
    isassigned(pairwise, i, j) && return pairwise[i, j]
    isassigned(pairwise, j, i) && return pairwise[j, i]
    throw(ArgumentError(
        "ncornered_hat: no pairwise result for clocks ($i, $j); fill pairwise[$i, $j] (or its transpose)"))
end

"""
    ncornered_hat(pairwise; names=...) -> HatResult
    ncornered_hat(r_ab, r_bc, r_ca; names=["A", "B", "C"]) -> HatResult
    ncornered_hat(cc::ClockComparisons, m=Octave; deviation=:adev,
                  reference=true, confidence=DEFAULT_CONFIDENCE) -> HatResult

N-cornered hat separation (`N >= 3` clocks); `dev` is `NaN` where separated variance is non-positive.

- `names`: clock names (default `["clock 1", ...]` or `["A", "B", "C"]`).
- `deviation=:adev`: additive-variance estimator for `ClockComparisons`.
- `reference=true`: include the common reference of `cc` as an additional clock.
- `confidence=DEFAULT_CONFIDENCE`: confidence level in `(0, 1)` (CIs require `edf >= 1`).
"""
function ncornered_hat(pairwise::AbstractMatrix{StabilityResult};
                       names::AbstractVector{<:AbstractString}=["clock $i" for i in axes(pairwise, 1)])
    n_clocks, n_cols = size(pairwise)
    n_clocks == n_cols || throw(ArgumentError(
        "ncornered_hat: pairwise matrix must be square, got $(n_clocks)×$(n_cols)"))
    n_clocks >= 3 || throw(ArgumentError(
        "ncornered_hat: need at least 3 clocks for a cornered hat, got $n_clocks"))
    ref = _nch_pair(pairwise, 1, 2)
    n_tau = length(ref.tau)
    pairs = [(i, j) for i in 1:(n_clocks - 1) for j in (i + 1):n_clocks]
    s2 = zeros(length(pairs), n_tau)
    nu = fill(NaN, length(pairs), n_tau)
    neff_min = fill(typemax(Int), n_tau)
    for (p, (i, j)) in enumerate(pairs)
        r = _nch_pair(pairwise, i, j)
        r.deviation_type === ref.deviation_type || throw(ArgumentError(
            "ncornered_hat: pairwise ($i, $j) is :$(r.deviation_type) but (1, 2) is " *
            ":$(ref.deviation_type); all pairs must share one deviation type"))
        r.tau == ref.tau || throw(ArgumentError(
            "ncornered_hat: pairwise ($i, $j) was computed on a different τ grid; all pairs must share one grid"))
        s2[p, :] .= r.dev .^ 2
        length(r.edf) == n_tau && (nu[p, :] .= r.edf)
        neff_min .= min.(neff_min, r.neff)
    end
    w(i, (j, k)) = ((i == j || i == k) - 1 / (n_clocks - 1)) / (n_clocks - 2)
    var = [sum(w(i, pairs[p]) * s2[p, k] for p in eachindex(pairs)) for i in 1:n_clocks, k in 1:n_tau]
    with_ci = !any(isnan, nu)
    nbrs = [[(q, only(intersect(pairs[p], pairs[q]))) for q in eachindex(pairs)
             if q != p && !isempty(intersect(pairs[p], pairs[q]))] for p in eachindex(pairs)]
    confidence = isnan(ref.confidence) ? DEFAULT_CONFIDENCE : ref.confidence
    results = Vector{StabilityResult}(undef, n_clocks)
    for i in 1:n_clocks
        dev = [v > 0 ? sqrt(v) : NaN for v in var[i, :]]
        edf = with_ci ? [_nch_edf(i, k, pairs, nbrs, s2, nu, var, w) for k in 1:n_tau] : Float64[]
        results[i] = StabilityResult(ref.deviation_type, copy(ref.tau), dev, Symbol[],
                                     with_ci ? _sep_chi2_ci(dev, edf, confidence) : _CIBound[], edf,
                                     copy(neff_min), ref.tau0, ref.n, with_ci ? confidence : NaN)
    end
    return HatResult(names, results, :hat)
end

function _nch_edf(i, k, pairs, nbrs, s2, nu, var, w)
    v = var[i, k]
    v > 0 || return NaN
    total = 0.0
    for p in eachindex(pairs)
        wp = w(i, pairs[p])
        total += wp^2 * 2 * s2[p, k]^2 / nu[p, k]
        for (q, c) in nbrs[p]
            s2_shared = max(var[c, k], 0.0)
            total += wp * w(i, pairs[q]) * 2 * s2_shared^2 / sqrt(nu[p, k] * nu[q, k])
        end
    end
    return 2 * v^2 / total
end

function ncornered_hat(r_ab::StabilityResult, r_bc::StabilityResult, r_ca::StabilityResult;
                       names::AbstractVector{<:AbstractString}=["A", "B", "C"])
    pairwise = Matrix{StabilityResult}(undef, 3, 3)
    pairwise[1, 2], pairwise[2, 3], pairwise[1, 3] = r_ab, r_bc, r_ca
    return ncornered_hat(pairwise; names)
end

function _hat_records(cc::ClockComparisons, reference::Bool, name::String)
    k = size(cc.x, 2)
    n = k + (reference && !any(iszero, eachcol(cc.x))) # add reference as clock n unless already present as zero col
    n >= 3 || throw(ArgumentError("$name: need at least 3 clocks, got $k without the reference"))
    records = Matrix{PhaseData{Float64}}(undef, n, n)
    for i in 1:n, j in (i + 1):n
        records[i, j] = j > k ? cc[i] : cc[i, j]
    end
    return records
end

_hat_names(cc::ClockComparisons, records) =
    size(records, 1) > length(cc.names) ? [cc.names; isempty(cc.reference) ? "reference" : cc.reference] : cc.names

function ncornered_hat(cc::ClockComparisons, m_values::Vector{Int}; deviation::Symbol=:adev,
                       reference::Bool=true, confidence::Real=DEFAULT_CONFIDENCE)
    deviation in _HAT_DEVIATIONS || throw(ArgumentError(
        "ncornered_hat: deviation must be one of $(join(_HAT_DEVIATIONS, ", ")), got :$deviation"))
    records = _hat_records(cc, reference, "ncornered_hat")
    pairwise = Matrix{StabilityResult}(undef, size(records))
    conf = Float64(confidence)
    for i in axes(records, 1), j in (i + 1):size(records, 2)
        pairwise[i, j] = SigmaTau.deviation(deviation, records[i, j], m_values; confidence=conf)
    end
    return ncornered_hat(pairwise; names=_hat_names(cc, records))
end

ncornered_hat(cc::ClockComparisons, taus::TauMode=Octave; deviation::Symbol=:adev, kw...) =
    ncornered_hat(cc, tau_values(taus, size(cc.x, 1), deviation); deviation, kw...)

"""
    groslambert(pairwise, m=Octave; confidence=DEFAULT_CONFIDENCE, interval=:chi2,
                weighted=false, names=...) -> HatResult
    groslambert(x_ab, x_bc, x_ca, m=Octave; names=["A", "B", "C"], kw...) -> HatResult
    groslambert(cc::ClockComparisons, m=Octave; reference=true, kw...) -> HatResult

Groslambert covariance ADEV separation (`N >= 3` clocks); skips `NaN` gaps in `PhaseData` when `interval=:chi2`.

- `confidence=DEFAULT_CONFIDENCE`: confidence level in `(0, 1)`.
- `interval=:chi2`: `:chi2` (χ² bounds) or `:klts` (3-clock KLTS bounds, gap-free only).
- `weighted=false`: inverse-variance weighting across clock couples (`N >= 4`).
- `names`: clock names (default `["clock 1", ...]` or `["A", "B", "C"]`).
- `reference=true`: include the common reference of `cc` as an additional clock.
"""
function groslambert(pairwise::AbstractMatrix{<:AbstractTimingData}, m_values::Vector{Int};
                     confidence::Real=DEFAULT_CONFIDENCE, interval::Symbol=:chi2, weighted::Bool=false,
                     names::AbstractVector{<:AbstractString}=["clock $i" for i in axes(pairwise, 1)])
    n_clocks = size(pairwise, 1)
    size(pairwise, 2) == n_clocks || throw(ArgumentError("groslambert: pairwise matrix must be square"))
    n_clocks >= 3 || throw(ArgumentError("groslambert: need at least 3 clocks, got $n_clocks"))
    interval in (:chi2, :klts) || throw(ArgumentError("groslambert: interval must be :chi2 or :klts, got :$interval"))
    interval === :klts && n_clocks != 3 &&
        throw(ArgumentError("groslambert: interval = :klts is defined for 3 clocks, got $n_clocks"))
    x = Matrix{Vector{Float64}}(undef, n_clocks, n_clocks)
    ref = nothing
    for i in 1:n_clocks, j in 1:n_clocks
        i == j && continue
        d = isassigned(pairwise, i, j) ? pairwise[i, j] :
            isassigned(pairwise, j, i) ? pairwise[j, i] :
            throw(ArgumentError("groslambert: no record for clocks ($i, $j)"))
        ref === nothing && (ref = d)
        _cross_pair(ref, d; gaps=d isa PhaseData && interval === :chi2)
        xi = _f64(_as_phase(d).x)
        x[i, j] = isassigned(pairwise, i, j) ? xi : -xi
    end
    tau0, N = Float64(ref.tau0), length(x[1, 2])
    all(m -> 1 <= m && 2m < N, m_values) ||
        throw(ArgumentError("groslambert: every m must satisfy 1 ≤ m < N/2 (N = $N)"))
    K = length(m_values)
    s2 = Matrix{Vector{Float64}}(undef, n_clocks, n_clocks)
    nu = Matrix{Vector{Float64}}(undef, n_clocks, n_clocks)
    own = Matrix{Vector{Int}}(undef, n_clocks, n_clocks)
    for i in 1:n_clocks, j in (i + 1):n_clocks
        r = adev(PhaseData(x[i, j], tau0), m_values)
        s2[i, j] = s2[j, i] = r.dev .^ 2
        nu[i, j] = nu[j, i] = r.edf
        own[i, j] = own[j, i] = r.neff
    end
    conf = Float64(confidence)
    klts = interval === :klts ? _gl_klts(x, s2, nu, m_values, tau0, conf) : nothing
    results = Vector{StabilityResult}(undef, n_clocks)
    for i in 1:n_clocks
        others = [j for j in 1:n_clocks if j != i]
        couples = [(j, k) for j in others for k in others if j < k]
        covar, terms, weights = zeros(K), zeros(Int, K), ones(length(couples), K)
        for (q, m) in enumerate(m_values)
            if weighted
                b = argmax(p -> m_values[p] < m ? m_values[p] : -(p != q), 1:K) # weights from next shorter τ
                w = [1 / (s2[i, j][b] * s2[i, k][b]) for (j, k) in couples]
                wmax = maximum(filter(isfinite, w); init=0.0)
                weights[:, q] = [isfinite(v) ? v : 0.0 for v in w ./ wmax]
            end
            prod_sum = zeros(N - 2m)
            weight_sum = 0.0
            for (c, (j, k)) in enumerate(couples), (t, v) in enumerate(_second_diff_products(x[i, j], x[i, k], m)[1])
                isnan(v) && continue
                prod_sum[t] += weights[c, q] * v
                weight_sum += weights[c, q]
                terms[q] += 1
            end
            covar[q] = sum(prod_sum) / (weight_sum * 2 * (m * tau0)^2)
            terms[q] ÷= length(couples)
        end
        nu_i = [j == i ? Float64[] : nu[i, j] .* (terms ./ own[i, j]) for j in 1:n_clocks]
        edf = [_gl_edf(i, q, couples, weights[:, q], covar[q], s2, nu_i) for q in 1:K]
        dev = [v > 0 ? sqrt(v) : NaN for v in covar]
        ci = klts === nothing ? _sep_chi2_ci(dev, edf, conf) : klts[i]
        results[i] = StabilityResult(:adev, m_values .* tau0, dev, Symbol[], ci, edf, terms, tau0, N, conf)
    end
    return HatResult(names, results, :groslambert)
end

function _gl_edf(i, q, couples, weights, v, s2, nu)
    v > 0 || return NaN
    e(j, l) = j == l ? s2[i, j][q] : v
    total = 0.0
    for (c, (j, k)) in enumerate(couples), (d, (l, n)) in enumerate(couples)
        cov = e(j, l) * e(k, n) + e(j, n) * e(k, l)
        total += weights[c] * weights[d] * cov / sqrt(sqrt(nu[j][q] * nu[k][q] * nu[l][q] * nu[n][q]))
    end
    return 2 * v^2 * sum(weights)^2 / total
end

function _sep_chi2_ci(dev, edf, confidence)
    lo, hi = confidence_intervals(dev, edf, confidence)
    for q in eachindex(edf)
        edf[q] >= 1 || (lo[q] = hi[q] = NaN) # χ² interval degenerates below 1 EDF
    end
    return _zip_ci(lo, hi)
end

_gl_pair(j) = ((1, 2), (2, 3), (3, 1))[j]

function _gl_klts(x, s2, nu, m_values, tau0, confidence)
    rec = (x[1, 2], x[2, 3], x[3, 1])
    closure = rec[1] .+ rec[2] .+ rec[3]
    probs = ((1 - confidence) / 2, (1 + confidence) / 2)
    ci = [Vector{_CIBound}(undef, length(m_values)) for _ in 1:3]
    for (q, m) in enumerate(m_values)
        w = 2 * (m * tau0)^2 * (length(closure) - 2m)
        S = [j == k ? s2[_gl_pair(j)...][q] : sum(_second_diff_products(rec[j], rec[k], m)[1]) / w
             for j in 1:3, k in 1:3]
        vN = sum(_second_diff_products(closure, closure, m)[1]) / w / 3
        n_eff = cbrt(nu[1, 2][q] * nu[2, 3][q] * nu[1, 3][q])
        if !(isfinite(n_eff) && all(isfinite, S))
            for i in 1:3
                ci[i][q] = (lo=NaN, hi=NaN)
            end
            continue
        end
        Sk = vN <= 1e-9 * sum(S[k, k] for k in 1:3) / 3 ? S[1:2, 1:2] : S
        qs, zero_lower = _klts(Sk, vN, n_eff, probs)
        for i in 1:3
            ci[i][q] = (lo=zero_lower[i] ? 0.0 : sqrt(qs[i, 1]), hi=sqrt(qs[i, 2]))
        end
    end
    return ci
end

groslambert(pairwise::AbstractMatrix{<:AbstractTimingData}, taus::TauMode; kw...) =
    groslambert(pairwise, tau_values(taus, _gl_n(pairwise), :adev); kw...)
groslambert(pairwise::AbstractMatrix{<:AbstractTimingData}; kw...) =
    groslambert(pairwise, _default_m_values(_gl_n(pairwise), :adev); kw...)

function _gl_n(pairwise)
    for I in CartesianIndices(pairwise)
        I[1] != I[2] && isassigned(pairwise, I) && return length(_as_phase(pairwise[I]).x)
    end
    throw(ArgumentError("groslambert: the pairwise matrix is empty"))
end

function groslambert(x_ab::AbstractTimingData, x_bc::AbstractTimingData, x_ca::AbstractTimingData,
                     args...; names::AbstractVector{<:AbstractString}=["A", "B", "C"], kw...)
    pairwise = Matrix{AbstractTimingData}(undef, 3, 3)
    pairwise[1, 2], pairwise[2, 3], pairwise[3, 1] = x_ab, x_bc, x_ca
    return groslambert(pairwise, args...; names, kw...)
end

function groslambert(cc::ClockComparisons, args...; reference::Bool=true, kw...)
    records = _hat_records(cc, reference, "groslambert")
    return groslambert(records, args...; names=_hat_names(cc, records), kw...)
end
