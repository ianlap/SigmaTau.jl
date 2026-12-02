# MAD-based outlier detection and gap-filled removal (SP1065 §10.11).

const _MAD_SCALE = 0.6745 # Φ⁻¹(0.75), scales MAD to normal σ

function _median_sorted(s::Vector{Float64})
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
end

function _mad_outliers(v::AbstractVector{<:Real}, nsigma::Real)
    n = count(!isnan, v)
    n == 0 && return Int[]
    finite = Vector{Float64}(undef, n)
    k = 0
    @inbounds for x in v
        isnan(x) && continue
        k += 1
        finite[k] = Float64(x)
    end
    sort!(finite)
    med = _median_sorted(finite)
    @inbounds @simd for i in eachindex(finite)
        finite[i] = abs(finite[i] - med)
    end
    sort!(finite)
    mad = _median_sorted(finite)
    mad > 0 || return Int[]
    thresh = nsigma * mad / _MAD_SCALE
    out = Int[]
    @inbounds for i in eachindex(v)
        abs(v[i] - med) > thresh && push!(out, i)
    end
    return out
end

"""
    find_outliers(data; nsigma=5) -> Vector{Int}

Indices where `|y - median(y)| > nsigma * MAD / 0.6745` (`NaN`-safe; empty when MAD is 0).
On `PhaseData`, tests first differences and flags sample `i + 1` where the jump lands.

- `nsigma=5`: MAD threshold multiplier (`> 0`).
"""
function find_outliers(data::FrequencyData; nsigma::Real=5)
    nsigma > 0 || throw(ArgumentError("find_outliers: nsigma must be positive, got $nsigma"))
    return _mad_outliers(data.y, nsigma)
end

function find_outliers(data::PhaseData; nsigma::Real=5)
    nsigma > 0 || throw(ArgumentError("find_outliers: nsigma must be positive, got $nsigma"))
    return _mad_outliers(diff(data.x), nsigma) .+ 1
end

"""
    remove_outliers(data; nsigma=5) -> typeof(data)

Copy of `data` with MAD outliers replaced via [`fillgaps`](@ref); original `NaN` gaps are preserved.
`PhaseData` is cleaned in frequency space and re-integrated to remove phase steps cleanly.

- `nsigma=5`: MAD threshold multiplier (`> 0`).
"""
function _remove_outliers_at(data::FrequencyData, idx::Vector{Int})
    isempty(idx) && return data
    y = Vector{Float64}(data.y)
    y[idx] .= NaN
    out = fillgaps(FrequencyData(y, data.tau0; source=data.source, start=data.start))
    out.y[isnan.(data.y)] .= NaN
    return out
end

function remove_outliers(data::PhaseData; nsigma::Real=5)
    idx = find_outliers(data; nsigma=nsigma)
    isempty(idx) && return data
    gaps = isnan.(data.x)
    has_gaps = any(gaps)
    pd = has_gaps ? fillgaps(data) : data
    x, T, t0 = pd.x, eltype(pd.x), pd.tau0
    y = Vector{T}(undef, length(x) - 1)
    @inbounds @simd for i in eachindex(y)
        y[i] = (x[i + 1] - x[i]) / t0
    end
    fd_in = FrequencyData(y, t0; source=pd.source)
    fd = has_gaps ? remove_outliers(fd_in; nsigma=nsigma) : _remove_outliers_at(fd_in, idx .- 1)
    out = Vector{T}(undef, length(x))
    out[1] = x[1]
    @inbounds for i in 1:length(x) - 1
        out[i + 1] = out[i] + fd.y[i] * t0
    end
    has_gaps && (out[gaps] .= NaN)
    return PhaseData(out, t0; source=pd.source, start=pd.start)
end

function remove_outliers(data::FrequencyData; nsigma::Real=5)
    idx = find_outliers(data; nsigma=nsigma)
    return _remove_outliers_at(data, idx)
end
