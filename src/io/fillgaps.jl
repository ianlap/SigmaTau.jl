# Gap filling by reflection with filtered joins (Howe and Schlossberger, 2022).

# The low-pass filter of Howe and Schlossberger (2022), Eq. (3), with the
# script's constant. `x` is padded with its mirror image on both sides, its
# spectrum is multiplied by exp(−span·|k|/L) over the L bins of the padded
# block, and the middle third is returned. It averages over about `span`
# samples; the script's constant is 16.
function _howe_filter(x::AbstractVector{<:Real}, span::Int)
    n = length(x)
    n == 0 && return Float64[]
    L = 3n
    F = fft(Float64[x[i <= n ? n - i + 1 : i <= 2n ? i - n : L - i + 1] for i in 1:L])
    @inbounds for k in 0:L-1
        F[k + 1] *= exp(-span * min(k, L - k) / L)
    end
    return real.(ifft(F))[n+1:2n]
end

# The length, up to `n`, of the run of samples that starts at `i`, beside a
# gap, and reaches away from it (`dir` -1 leftward, +1 rightward).
function _run_beside(x::Vector{Float64}, i::Int, dir::Int, n::Int)
    k = 0
    while k < n && 1 <= i + dir * k <= length(x) && !isnan(x[i + dir * k])
        k += 1
    end
    return k
end

# The filtered value at `i`, the end of a run of samples, from up to `w`
# samples of that run reaching away from the gap (`dir` -1 leftward, +1 rightward).
function _edge_filtered(x::Vector{Float64}, i::Int, dir::Int, w::Int, span::Int)
    j = i + dir * (_run_beside(x, i, dir, w) - 1)
    f = _howe_filter(view(x, min(i, j):max(i, j)), span)
    return dir < 0 ? f[end] : f[1]
end

"""
    _identify_gaps(x::AbstractVector{<:Real}) → Vector{Tuple{Int,Int}}

Return a list of `(start, stop)` 1-based inclusive index ranges marking the
contiguous `NaN` runs in `x`. Empty if `x` has no gaps.
"""
function _identify_gaps(x::AbstractVector{<:Real})
    gaps = Tuple{Int,Int}[]
    n = length(x)
    i = 1
    while i <= n
        if isnan(x[i])
            j = i
            while j <= n && isnan(x[j])
                j += 1
            end
            push!(gaps, (i, j - 1))
            i = j
        else
            i += 1
        end
    end
    return gaps
end

"""
    _fill_singletons!(x::Vector{Float64}, gaps::Vector{Tuple{Int,Int}})

Fill the gaps of one sample in `x` with the mean of the two neighbors, or
with the one neighbor at an end of the record, and remove them from `gaps`.
Returns `gaps`.
"""
function _fill_singletons!(x::Vector{Float64}, gaps::Vector{Tuple{Int,Int}})
    keep_mask = trues(length(gaps))
    n = length(x)
    @inbounds for (k, g) in pairs(gaps)
        g[1] == g[2] || continue
        idx = g[1]
        if idx == 1
            x[idx] = x[2]
        elseif idx == n
            x[idx] = x[n - 1]
        else
            x[idx] = 0.5 * (x[idx - 1] + x[idx + 1])
        end
        keep_mask[k] = false
    end
    deleteat!(gaps, .!keep_mask)
    return gaps
end

# Step 5 of the procedure for the gap `a:b`, and whether it could be filled:
# its n samples are the n before it reversed and inverted, those after it
# where the run before is shorter than n, and half from each side where
# both are. The filter averages over `span` samples. With `free` the level
# after the gap is unknown (the phase of a frequency record): the fill joins
# the data before it and the data after it are moved to meet the fill.
function _reflect!(x::Vector{Float64}, a::Int, b::Int, span::Int, free::Bool)
    n = b - a + 1
    h = n ÷ 2
    before, after = _run_beside(x, a - 1, -1, n), _run_beside(x, b + 1, 1, n)
    fillvec = if before == n
        -x[a-1:-1:a-n]
    elseif after == n
        -x[b+n:-1:b+1]
    elseif 0 < h <= min(before, after)
        left, right = -x[a-1:-1:a-h], -x[b+h:-1:b+1]
        right .+= _howe_filter(left, span)[end] - _howe_filter(right, span)[1]
        isodd(n) ? [left; (left[end] + right[1]) / 2; right] : [left; right]
    else
        return false
    end

    # The line that brings the filtered fill to the filtered data beside the
    # gap, read from a window of at least 64 samples. A gap at either end of
    # the record has data on one side only and is shifted to join that side.
    filtered = _howe_filter(fillvec, span)
    w = max(n, 64, span)
    start_off = a > 1         ? _edge_filtered(x, a - 1, -1, w, span) - filtered[1]   : NaN
    end_off   = b < length(x) ? _edge_filtered(x, b + 1, 1, w, span) - filtered[end] : NaN
    if free && !isnan(start_off) && !isnan(end_off)
        @views x[b+1:end] .+= start_off - end_off
        end_off = start_off
    end
    isnan(start_off) && (start_off = end_off)
    isnan(end_off)   && (end_off = start_off)
    x[a:b] .= fillvec .+ range(start_off, stop=end_off, length=n)
    return true
end

# Steps 2 and 3 of the procedure: the gap after the longest run of samples,
# then each gap in turn to the end of the record. A gap that cannot be
# filled yet is passed over. Returns the number filled.
function _sweep!(x::Vector{Float64}, span::Int, free::Bool)
    gaps = _identify_gaps(x)
    first_gap, longest, run_start = 0, 0, 1
    for (k, (a, b)) in pairs(gaps)
        a - run_start > longest && ((first_gap, longest) = (k, a - run_start))
        run_start = b + 1
    end
    filled = 0
    first_gap == 0 && return filled
    for k in first_gap:length(gaps)
        filled += _reflect!(x, gaps[k][1], gaps[k][2], span, free)
    end
    return filled
end

# The reflection fill of every gap (run of NaN) of `x`, with the filter span
# and the `free` of `_reflect!`. Step 4 of the procedure reverses the record
# and sweeps again, which fills the gaps before the longest run from the
# data after them, and the two sweeps repeat while gaps remain. Gaps of one
# sample are filled before it (see `_fillgaps`). Throws when the gaps cannot
# be filled, as when both ends of the record are missing and no run between
# them is long enough to reflect.
function _howe_fill(x::Vector{Float64}, span::Int; free::Bool=false)
    xv = copy(x)
    while any(isnan, xv)
        filled = _sweep!(xv, span, free)
        reverse!(xv)
        filled += _sweep!(xv, span, free)
        reverse!(xv)
        filled == 0 &&
            error("fillgaps: gap topology cannot be filled (data record too short relative to gap span)")
    end
    return xv
end

# The least-squares polynomial of `degree` 1 or 2 through the measured
# samples of `v`: the trend a fill is made around. A frequency offset is a
# line in phase and a constant in frequency; a frequency drift a parabola and
# a line.
function _measured_trend(v::Vector{Float64}, degree::Int)
    ok = isfinite.(v)
    count(ok) <= degree && return zeros(length(v))
    c = _index_polyfit(v, ok, degree)
    mid = (length(v) - 1) / 2
    return [c[1] + c[2] * (i - 1 - mid) + c[3] * (i - 1 - mid)^2 for i in eachindex(v)]
end

# The span, an octave of samples, to average the level of `v` over when it
# is carried across a gap, and whether `v` is redder than white at its
# shortest spans or beyond them (its running sum is then too smooth to fill;
# see `fillgaps`). Both are read from the two-sample deviation of `v` at the
# octaves m that at least 8m terms measure past the gaps. The error of one
# block mean as a prediction of the next is that deviation at the block
# length, so the span is the longest octave whose deviation is within 10 % of
# the lowest. The series is red when the deviation has turned up again by the
# last octave, or has nowhere fallen to 1/√2 of its first value, the fall of
# white noise in one octave.
function _level_span(v::Vector{Float64})
    n = count(isfinite, v)
    n < 4 && return 1, false
    ms = [2^k for k in 0:max(0, floor(Int, log2(n / 10)))]
    r = adev(FrequencyData(v, 1.0), ms; ci=false)
    ok = findall(i -> r.neff[i] >= 8 * ms[i], eachindex(ms))
    isempty(ok) && return 1, false
    d = view(r.dev, ok)
    lowest = minimum(d)
    k = findlast(<=(1.1 * lowest), d)
    return ms[ok[k]], k < length(d) || (length(d) > 1 && lowest > d[1] / sqrt(2))
end

# The missing phases of `x` from the filled first differences `y`
# (y[k] = x[k+1] − x[k]). Between two measured phases the differences are
# first corrected to sum to the measured change, by a parabola that is
# largest mid-gap and fades to the joins.
function _phase_from_steps!(x::Vector{Float64}, y::Vector{Float64})
    for (g1, g2) in _identify_gaps(x)
        if g1 == 1
            for i in g2:-1:1
                x[i] = x[i + 1] - y[i]
            end
            continue
        end
        if g2 < length(x)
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

# `v` (phase when `phase`, else frequency) with its gaps filled; the measured
# samples are returned as they came.
function _fillgaps(v::AbstractVector{<:Real}, phase::Bool, form::Symbol)
    form in (:auto, :phase, :frequency) ||
        throw(ArgumentError("fillgaps: form must be :auto, :phase or :frequency, got :$form"))
    out = Vector{Float64}(v)
    _fill_singletons!(out, _identify_gaps(out))
    gap = isnan.(out)
    any(gap) || return out
    y = phase ? diff(out) : out
    line = _measured_trend(y, 1)
    y0 = y .- line
    span, red = _level_span(y0)
    if form === :frequency || (form === :auto && red)
        yf = _howe_fill(y0, span) .+ line
        phase ? _phase_from_steps!(out, yf) : (out[gap] = yf[gap])
    elseif phase
        line = _measured_trend(out, 2)
        x0 = out .- line
        out[gap] = (_howe_fill(x0, first(_level_span(x0))) .+ line)[gap]
    else
        # Each run of frequency samples integrates to phase on its own level,
        # 0 at its start.
        x0 = fill(NaN, length(y0) + 1)
        for k in eachindex(y0)
            isnan(y0[k]) && continue
            isnan(x0[k]) && (x0[k] = 0.0)
            x0[k + 1] = x0[k] + y0[k]
        end
        out[gap] = (diff(_howe_fill(x0, first(_level_span(x0)); free=true)) .+ line)[gap]
    end
    return out
end

"""
    fillgaps(data; form=:auto) → PhaseData or FrequencyData

Fill missing samples by reflection and return a copy of the record.
Measured samples and record metadata are preserved. Throws an
`ErrorException` when the remaining gaps are too long to fill.

Use `form=:phase`, `:frequency` or `:auto` to choose the series to fill.
When filling phase data as frequency, the filled differences are adjusted
to preserve the measured phase on both sides. The phase change across a
gap in frequency data is unknown.

Use filling for analyses that require a complete record. See [Gap filling](@ref)
for the algorithm and its limits.

# Examples

```jldoctest
julia> using SigmaTau

julia> x = PhaseData([0.0, 1.0, NaN, 3.0, 4.0], 1.0);

julia> print(fillgaps(x).x)
[0.0, 1.0, 2.0, 3.0, 4.0]
```
"""
fillgaps(pd::PhaseData; form::Symbol=:auto) =
    PhaseData(_fillgaps(pd.x, true, form), pd.tau0; source=pd.source, start=pd.start)

fillgaps(fd::FrequencyData; form::Symbol=:auto) =
    FrequencyData(_fillgaps(fd.y, false, form), fd.tau0; source=fd.source, start=fd.start)
