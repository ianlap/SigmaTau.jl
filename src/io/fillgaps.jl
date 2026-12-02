# Gap imputation by mirrored reflection with low-pass edge matching (Howe & Schlossberger 2022).

const _FILL_MIN_WIN = 64 # minimum edge window for low-pass level matching [samples]

@inline function _rfft_exec!(out::Vector{ComplexF64}, pf, inp::Vector{Float64})
    length(inp) == pf.sz[1] && length(out) == pf.osz[1] || throw(DimensionMismatch("rfft plan size mismatch"))
    FFTW.unsafe_execute!(pf, inp, out)
    return out
end

@inline function _irfft_exec!(out::Vector{Float64}, pb, inp::Vector{ComplexF64})
    base = pb.p
    length(inp) == base.sz[1] && length(out) == base.osz[1] || throw(DimensionMismatch("irfft plan size mismatch"))
    FFTW.unsafe_execute!(base, inp, out)
    s = pb.scale
    @inbounds @simd for i in eachindex(out)
        out[i] *= s
    end
    return out
end

struct _HowePlan{Pf,Pb}
    pf::Pf                   # forward rfft plan for length 3n
    pb::Pb                   # inverse irfft plan for length 3n
    buf::Vector{Float64}     # 3n mirrored real workspace
    spec::Vector{ComplexF64} # 3n ÷ 2 + 1 frequency-domain workspace
end

function _make_howe_plan(n::Int)
    L = 3n
    buf = Vector{Float64}(undef, L)
    pf = plan_rfft(buf)
    spec = Vector{ComplexF64}(undef, L ÷ 2 + 1)
    pb = plan_irfft(spec, L)
    return _HowePlan(pf, pb, buf, spec)
end

function _howe_filter(x::AbstractVector{<:Real}, span::Int, plan::_HowePlan)
    Base.require_one_based_indexing(x)
    n = length(x)
    n == 0 && return Float64[]
    L = 3n # mirror-pad both sides, apply exp(-span*|k|/L), return middle third
    buf, spec = plan.buf, plan.spec
    length(buf) >= L || throw(DimensionMismatch("howe buffer too short"))
    @inbounds @simd for i in 1:n
        v = Float64(x[i])
        buf[n - i + 1] = v
        buf[n + i] = v
        buf[3n - i + 1] = v
    end
    _rfft_exec!(spec, plan.pf, buf)
    @inbounds for k in 0:(L ÷ 2)
        spec[k + 1] *= exp(-span * k / L)
    end
    _irfft_exec!(buf, plan.pb, spec)
    return buf[n+1:2n]
end

function _howe_filter(x::AbstractVector{<:Real}, span::Int, cache::Dict{Int,P}) where {P<:_HowePlan}
    n = length(x)
    n == 0 && return Float64[]
    plan = get(cache, n, nothing)
    if plan === nothing
        plan = _make_howe_plan(n)
        cache[n] = plan
    end
    return _howe_filter(x, span, plan)
end

function _howe_filter(x::AbstractVector{<:Real}, span::Int)
    Base.require_one_based_indexing(x)
    n = length(x)
    n == 0 && return Float64[]
    L = 3n # mirror-pad both sides, apply exp(-span*|k|/L), return middle third
    buf = Vector{Float64}(undef, L)
    @inbounds @simd for i in 1:n
        v = Float64(x[i])
        buf[n - i + 1] = v
        buf[n + i] = v
        buf[3n - i + 1] = v
    end
    spec = rfft(buf)
    @inbounds for k in 0:(L ÷ 2)
        spec[k + 1] *= exp(-span * k / L)
    end
    return irfft(spec, L)[n+1:2n]
end

function _run_beside(x::Vector{Float64}, i::Int, dir::Int, n::Int)
    k = 0
    while k < n && 1 <= i + dir * k <= length(x) && !isnan(x[i + dir * k])
        k += 1
    end
    return k
end

function _edge_filtered(x::Vector{Float64}, i::Int, dir::Int, w::Int, span::Int,
                        cache::Dict{Int,P}) where {P<:_HowePlan}
    j = i + dir * (_run_beside(x, i, dir, w) - 1)
    f = _howe_filter(view(x, min(i, j):max(i, j)), span, cache)
    return dir < 0 ? f[end] : f[1]
end

function _identify_gaps(x::AbstractVector{<:Real})
    Base.require_one_based_indexing(x)
    gaps = Tuple{Int,Int}[]
    n, i = length(x), 1
    @inbounds while i <= n
        if !isnan(x[i])
            i += 1
            continue
        end
        j = i
        while j <= n && isnan(x[j])
            j += 1
        end
        push!(gaps, (i, j - 1))
        i = j
    end
    return gaps
end

function _fill_singletons!(x::Vector{Float64}, gaps::Vector{Tuple{Int,Int}})
    keep = trues(length(gaps))
    n = length(x)
    @inbounds for (k, g) in pairs(gaps)
        g[1] == g[2] || continue
        i = g[1]
        x[i] = i == 1 ? x[2] : i == n ? x[n - 1] : 0.5 * (x[i - 1] + x[i + 1])
        keep[k] = false
    end
    deleteat!(gaps, .!keep)
    return gaps
end

function _reflect!(x::Vector{Float64}, a::Int, b::Int, span::Int, free::Bool,
                   cache::Dict{Int,P}) where {P<:_HowePlan} # Howe & Schlossberger (2022) §III
    n = b - a + 1
    h = n ÷ 2
    before, after = _run_beside(x, a - 1, -1, n), _run_beside(x, b + 1, 1, n)
    fill_vec = if before == n
        -x[a-1:-1:a-n]
    elseif after == n
        -x[b+n:-1:b+1]
    elseif 0 < h <= min(before, after)
        left, right = -x[a-1:-1:a-h], -x[b+h:-1:b+1]
        right .+= _howe_filter(left, span, cache)[end] - _howe_filter(right, span, cache)[1]
        isodd(n) ? [left; (left[end] + right[1]) / 2; right] : [left; right]
    else
        return false
    end
    filtered = _howe_filter(fill_vec, span, cache)
    w = max(n, _FILL_MIN_WIN, span)
    start_off = a > 1         ? _edge_filtered(x, a - 1, -1, w, span, cache) - filtered[1]   : NaN
    end_off   = b < length(x) ? _edge_filtered(x, b + 1,  1, w, span, cache) - filtered[end] : NaN
    if free && !isnan(start_off) && !isnan(end_off) # phase integrated from frequency: shift right side to join
        @views x[b+1:end] .+= start_off - end_off
        end_off = start_off
    end
    isnan(start_off) && (start_off = end_off)
    isnan(end_off)   && (end_off = start_off)
    x[a:b] .= fill_vec .+ range(start_off, stop=end_off, length=n)
    return true
end

function _sweep!(x::Vector{Float64}, span::Int, free::Bool, cache::Dict{Int,P}) where {P<:_HowePlan}
    gaps = _identify_gaps(x)
    first_gap, longest, run_start = 0, 0, 1
    for (k, (a, b)) in pairs(gaps)
        a - run_start > longest && ((first_gap, longest) = (k, a - run_start))
        run_start = b + 1
    end
    first_gap == 0 && return 0
    filled = 0
    for k in first_gap:length(gaps)
        filled += _reflect!(x, gaps[k][1], gaps[k][2], span, free, cache)
    end
    return filled
end

function _howe_fill(x::Vector{Float64}, span::Int; free::Bool=false)
    xv = copy(x)
    p0 = _make_howe_plan(1)
    cache = Dict{Int,typeof(p0)}(1 => p0)
    while any(isnan, xv)
        filled = _sweep!(xv, span, free, cache)
        if any(isnan, xv)
            reverse!(xv)
            filled += _sweep!(xv, span, free, cache)
            reverse!(xv)
        end
        filled == 0 && error("fillgaps: gap topology cannot be filled (data record too short relative to gap span)")
    end
    return xv
end

function _measured_trend(v::Vector{Float64}, deg::Int)
    ok = isfinite.(v)
    count(ok) <= deg && return zeros(length(v))
    c = _index_polyfit(v, ok, deg)
    mid = (length(v) - 1) / 2
    return [c[1] + c[2] * (i - 1 - mid) + c[3] * (i - 1 - mid)^2 for i in eachindex(v)]
end

function _level_span(v::Vector{Float64})
    n = count(isfinite, v)
    n < 4 && return 1, false
    ms = [2^k for k in 0:max(0, floor(Int, log2(n / 10)))]
    r = adev(FrequencyData(v, 1.0), ms; ci=false)
    ok = findall(i -> r.neff[i] >= 8 * ms[i], eachindex(ms))
    isempty(ok) && return 1, false
    d = view(r.dev, ok)
    lo = minimum(d)
    k = findlast(<=(1.1 * lo), d) # longest octave within 10% of minimum ADEV
    return ms[ok[k]], k < length(d) || (length(d) > 1 && lo > d[1] / sqrt(2)) # (span, is_red)
end

function _phase_from_steps!(x::Vector{Float64}, y::Vector{Float64})
    for (g1, g2) in _identify_gaps(x)
        if g1 == 1
            for i in g2:-1:1
                x[i] = x[i + 1] - y[i]
            end
            continue
        end
        if g2 < length(x) # parabolic adjustment so filled steps sum to measured phase change
            n = g2 - g1 + 2
            e = x[g2 + 1] - x[g1 - 1] - sum(view(y, g1-1:g2))
            for j in 1:n
                y[g1 - 2 + j] += e * (j - 0.5) * (n - j + 0.5) * 12 / (n * (2n^2 + 1))
            end
        end
        for i in g1:g2
            x[i] = x[i - 1] + y[i - 1]
        end
    end
    return x
end

function _fillgaps(v::AbstractVector{<:Real}, phase::Bool, form::Symbol)
    form in (:auto, :phase, :frequency) ||
        throw(ArgumentError("fillgaps: form must be :auto, :phase or :frequency, got :$form"))
    out = Vector{Float64}(v)
    _fill_singletons!(out, _identify_gaps(out))
    gap = isnan.(out)
    any(gap) || return out
    if form === :phase && phase
        line = _measured_trend(out, 2)
        x0 = out .- line
        out[gap] = (_howe_fill(x0, first(_level_span(x0))) .+ line)[gap]
        return out
    end
    y = phase ? diff(out) : out
    line = _measured_trend(y, 1)
    y0 = y .- line
    span, red = form === :phase ? (0, false) : _level_span(y0)
    if form === :frequency || (form === :auto && red)
        yf = _howe_fill(y0, span) .+ line
        phase ? _phase_from_steps!(out, yf) : (out[gap] = yf[gap])
    elseif phase
        line2 = _measured_trend(out, 2)
        x0 = out .- line2
        out[gap] = (_howe_fill(x0, first(_level_span(x0))) .+ line2)[gap]
    else
        x0 = fill(NaN, length(y0) + 1) # integrate each contiguous run from 0
        @inbounds for k in eachindex(y0)
            isnan(y0[k]) && continue
            isnan(x0[k]) && (x0[k] = 0.0)
            x0[k + 1] = x0[k] + y0[k]
        end
        out[gap] = (diff(_howe_fill(x0, first(_level_span(x0)); free=true)) .+ line)[gap]
    end
    return out
end

"""
    fillgaps(data; form=:auto) -> typeof(data)

Fill `NaN` gaps by mirrored reflection with low-pass edge matching
([Howe and Schlossberger (2022), Sec. III](@cite howe-2022-gap-imputation)), preserving measured samples.
Throws `ErrorException` if the gap topology cannot be filled.

- `form=:auto`: `:auto`, `:phase`, or `:frequency` domain for reflection.
"""
fillgaps(pd::PhaseData; form::Symbol=:auto) =
    PhaseData(_fillgaps(pd.x, true, form), pd.tau0; source=pd.source, start=pd.start)

fillgaps(fd::FrequencyData; form::Symbol=:auto) =
    FrequencyData(_fillgaps(fd.y, false, form), fd.tau0; source=fd.source, start=fd.start)
