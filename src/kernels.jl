# Low-level stability deviation kernels (Vector{Float64} -> Vector{Float64}) and window counts.

const _W_D2 = (-1.0, 3.0, -3.0, 1.0)      # (w_0..w_3) for E[j+p*m]: 2nd-diff box stencil on reflected cumsum E
const _W_D3 = (1.0, -4.0, 6.0, -4.0, 1.0) # (w_0..w_4) for E[j+p*m]: 3rd-diff box stencil on reflected cumsum E
const _THEO1_TILE = 2048                   # cache tile in i for Thêo1 double sum
const _THEO1_DBLK = 128                    # δ block size per thread for Thêo1
const _THEOBR_DENSE = 16                   # exact leading Thêo1 ladder points
const _THEOBR_SAMPLES = 32                 # evenly spaced Thêo1 ladder samples

function _adev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64; overlapping::Bool=true)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    for (k, m) in enumerate(m_values)
        idx = 1:(overlapping ? 1 : m):(N - 2m)
        n = length(idx)
        if n < 2
            devs[k] = NaN
            continue
        end
        s = 0.0
        if overlapping || m == 1 # unit range required for @simd on Julia >= 1.12
            @inbounds @simd for i in 1:(N - 2m)
                d2 = x[i + 2m] - 2x[i + m] + x[i]
                s += d2 * d2
            end
        else
            @inbounds @simd for i in idx
                d2 = x[i + 2m] - 2x[i + m] + x[i]
                s += d2 * d2
            end
        end
        devs[k] = sqrt(s / (2.0 * n * Float64(m)^2 * tau0^2))
    end
    return devs
end

function _prefix_sums_detrended(x::Vector{Float64}) # prefix sums after removing LSQ line (prevents cancellation)
    N = length(x)
    sx = sxi = 0.0
    @inbounds @simd for i in 1:N
        sx += x[i]
        sxi += x[i] * i
    end
    mean_i = (N + 1) / 2
    slope = N > 1 ? (sxi - mean_i * sx) / ((N^2 - 1) / 12 * N) : 0.0
    icpt = sx / N - slope * mean_i
    cs = Vector{Float64}(undef, N + 1)
    cs[1], acc = 0.0, 0.0
    @inbounds for i in 1:N
        acc += x[i] - (icpt + slope * i)
        cs[i + 1] = acc
    end
    return cs
end

function _mdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    cs = _prefix_sums_detrended(x)
    for (k, m) in enumerate(m_values)
        Ne = N - 3m + 1
        if Ne < 2
            devs[k] = NaN
            continue
        end
        s = 0.0
        @inbounds @simd for i in 1:Ne
            d = cs[i + 3m] - 3cs[i + 2m] + 3cs[i + m] - cs[i]
            s += d * d
        end
        devs[k] = sqrt(s / (2.0 * Ne * Float64(m)^4 * tau0^2))
    end
    return devs
end

_tdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64) =
    (m_values .* tau0) .* _mdev_core(x, m_values, tau0) ./ sqrt(3.0)

function _hdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64; overlapping::Bool=true)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    for (k, m) in enumerate(m_values)
        idx = 1:(overlapping ? 1 : m):(N - 3m)
        n = length(idx)
        if n < 2
            devs[k] = NaN
            continue
        end
        s = 0.0
        if overlapping || m == 1
            @inbounds @simd for i in 1:(N - 3m)
                d3 = x[i + 3m] - 3.0 * x[i + 2m] + 3.0 * x[i + m] - x[i]
                s += d3 * d3
            end
        else
            @inbounds @simd for i in idx
                d3 = x[i + 3m] - 3.0 * x[i + 2m] + 3.0 * x[i + m] - x[i]
                s += d3 * d3
            end
        end
        devs[k] = sqrt(s / (6.0 * n * Float64(m)^2 * tau0^2))
    end
    return devs
end

function _mhdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    cs = _prefix_sums_detrended(x)
    for (k, m) in enumerate(m_values)
        Ne = N - 4m + 1
        if Ne < 2
            devs[k] = NaN
            continue
        end
        s = 0.0
        @inbounds @simd for i in 1:Ne
            d = cs[i + 4m] - 4.0 * cs[i + 3m] + 6.0 * cs[i + 2m] - 4.0 * cs[i + m] + cs[i]
            s += d * d
        end
        devs[k] = sqrt(s / (6.0 * Ne * Float64(m)^4 * tau0^2))
    end
    return devs
end

function _totdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    N <= 2 && return fill!(devs, NaN)
    x1, xN = x[1], x[N]
    Threads.@threads :dynamic for k in eachindex(m_values)
        m = m_values[k]
        if m > N - 1
            devs[k] = NaN
            continue
        end
        D = 0.0
        left_end = min(N - 1, m)
        @inbounds for n in 2:left_end # left reflected tail
            lo = n - m >= 1 ? x[n - m] : 2.0 * x1 - x[2 - (n - m)]
            hi = n + m <= N ? x[n + m] : 2.0 * xN - x[2N - (n + m)]
            d2 = hi - 2.0 * x[n] + lo
            D += d2 * d2
        end
        mid_lo, mid_hi = max(2, m + 1), min(N - 1, N - m)
        if mid_lo <= mid_hi # interior stencil (vectorizes)
            @inbounds @simd for n in mid_lo:mid_hi
                d2 = x[n + m] - 2.0 * x[n] + x[n - m]
                D += d2 * d2
            end
        end
        @inbounds for n in max(left_end + 1, N - m + 1):N-1 # right reflected tail
            lo = n - m >= 1 ? x[n - m] : 2.0 * x1 - x[2 - (n - m)]
            hi = n + m <= N ? x[n + m] : 2.0 * xN - x[2N - (n + m)]
            d2 = hi - 2.0 * x[n] + lo
            D += d2 * d2
        end
        devs[k] = sqrt(D / (2.0 * (N - 2) * Float64(m)^2 * tau0^2))
    end
    return devs
end

function _minus_line(v::Vector{Float64})
    n = length(v)
    n < 2 && return copy(v)
    c = (n + 1) / 2.0
    sy = sty = 0.0
    @inbounds @simd for i in 1:n
        sy += v[i]
        sty += (i - c) * v[i]
    end
    a, b = sy / n, sty / (n * (Float64(n)^2 - 1) / 12.0)
    out = Vector{Float64}(undef, n)
    @inbounds @simd for i in 1:n
        out[i] = v[i] - (a + b * (i - c))
    end
    return out
end

function _prefix_dd(v::Vector{Float64}) # TwoSum double-double prefix sums
    n = length(v)
    hi, lo = Vector{Float64}(undef, n + 1), Vector{Float64}(undef, n + 1)
    hi[1] = lo[1] = s = c = 0.0
    @inbounds for i in 1:n
        a = v[i]
        t = s + a
        bp = t - s
        c += (s - (t - bp)) + (a - bp)
        s = t
        hi[i + 1], lo[i + 1] = s, c
    end
    return hi, lo
end

"""
Fill `Vb[1:L+1]` and reversed `Vr[1:L+1]` with detrended cumsum of `o+1:o+L` (removing `c * (k - mid)` and mean).
"""
@inline function _fill_window_cumsum!(Vb::Vector{Float64}, Vr::Vector{Float64},
                                      hi::Vector{Float64}, lo::Vector{Float64},
                                      o::Int, L::Int, c::Float64, mid::Float64)
    @inbounds begin
        h0, l0, Lf = hi[o + 1], lo[o + 1], Float64(L)
        mu = (((hi[o + 1 + L] - h0) + (lo[o + 1 + L] - l0)) - c * (0.5 * Lf * (Lf - 1.0) - mid * Lf)) / Lf
    end
    @inbounds @simd for k in 0:L
        kf = Float64(k)
        val = ((hi[o + 1 + k] - h0) + (lo[o + 1 + k] - l0)) - (c * (0.5 * kf * (kf - 1.0) - mid * kf) + mu * kf)
        Vb[k + 1] = val
        Vr[L - k + 1] = val
    end
    return Vb
end

@inline function _fill_window_cumsum!(Vb::Vector{Float64}, Vr::Vector{Float64}, xs::Vector{Float64},
                                      o::Int, L::Int, c::Float64, mid::Float64)
    @inbounds begin
        x0, Lf = xs[o + 1], Float64(L)
        mu = ((xs[o + 1 + L] - x0) - c * (0.5 * Lf * (Lf - 1.0) - mid * Lf)) / Lf
    end
    @inbounds @simd for k in 0:L
        kf = Float64(k)
        val = (xs[o + 1 + k] - x0) - (c * (0.5 * kf * (kf - 1.0) - mid * kf) + mu * kf)
        Vb[k + 1] = val
        Vr[L - k + 1] = val
    end
    return Vb
end

struct _BoxRun{K}
    ja::Int
    jb::Int
    scale::Float64
    vl_coeff::Float64
    c::NTuple{K,Float64}
    use_vr::NTuple{K,Bool}
    off::NTuple{K,Int}
end

@inline _extension_piece(q::Int, L::Int) = q <= L ? 1 : (q <= 2L ? 2 : 3)

@inline function _extension_coeff(piece::Int, w::Float64, p::Int, m::Int, L::Int)
    piece == 1 && return (w, -w, true, p * m)
    piece == 2 && return (w, w, false, p * m - L)
    return (3.0 * w, -w, true, p * m - 2L)
end

@inline function _make_box_run(w::NTuple{K,Float64}, L::Int, m::Int, lo::Int, hi::Int, scale::Float64) where {K}
    t = ntuple(p -> _extension_coeff(_extension_piece(hi - 1 + (p - 1) * m, L), w[p], p - 1, m, L), Val(K))
    vl_coeff = 0.0
    for p in 1:K
        vl_coeff += t[p][1]
    end
    return _BoxRun{K}(lo, hi, scale, vl_coeff,
                      ntuple(p -> t[p][2], Val(K)),
                      ntuple(p -> t[p][3], Val(K)),
                      ntuple(p -> t[p][4], Val(K)))
end

function _append_box_runs!(plan::Vector{_BoxRun{K}}, w::NTuple{K,Float64},
                          L::Int, m::Int, ja::Int, jb::Int, scale::Float64) where {K}
    lo = ja
    while lo <= jb
        hi = jb
        for p in 0:K-1, seam in (L, 2L)
            jc = seam + 2 - p * m # first start j with q = seam + 1
            (jc > lo && jc <= hi) && (hi = jc - 1)
        end
        push!(plan, _make_box_run(w, L, m, lo, hi, scale))
        lo = hi + 1
    end
    return plan
end

function _append_mirrored_runs!(plan::Vector{_BoxRun{K}}, w::NTuple{K,Float64},
                                L::Int, m::Int, ja::Int, jb::Int) where {K}
    n = jb - ja + 1
    n <= 0 && return plan
    h = n ÷ 2
    _append_box_runs!(plan, w, L, m, ja, ja + h - 1, 2.0)
    isodd(n) && _append_box_runs!(plan, w, L, m, ja + h, ja + h, 1.0)
    return plan
end

function _eval_box_plan(plan::Vector{_BoxRun{4}}, Vb::Vector{Float64}, Vr::Vector{Float64}, L::Int)
    VL = @inbounds Vb[L + 1]
    total = 0.0
    @inbounds for seg in plan
        cst = seg.vl_coeff * VL
        a1 = seg.use_vr[1] ? Vr : Vb
        a2 = seg.use_vr[2] ? Vr : Vb
        a3 = seg.use_vr[3] ? Vr : Vb
        a4 = seg.use_vr[4] ? Vr : Vb
        c1, c2, c3, c4 = seg.c
        o1, o2, o3, o4 = seg.off
        s = 0.0
        @simd for j in seg.ja:seg.jb
            d = cst + c1 * a1[j + o1] + c2 * a2[j + o2] + c3 * a3[j + o3] + c4 * a4[j + o4]
            s += d * d
        end
        total += seg.scale * s
    end
    return total
end

function _eval_box_plan(plan::Vector{_BoxRun{5}}, Vb::Vector{Float64}, Vr::Vector{Float64}, L::Int)
    VL = @inbounds Vb[L + 1]
    total = 0.0
    @inbounds for seg in plan
        cst = seg.vl_coeff * VL
        a1 = seg.use_vr[1] ? Vr : Vb
        a2 = seg.use_vr[2] ? Vr : Vb
        a3 = seg.use_vr[3] ? Vr : Vb
        a4 = seg.use_vr[4] ? Vr : Vb
        a5 = seg.use_vr[5] ? Vr : Vb
        c1, c2, c3, c4, c5 = seg.c
        o1, o2, o3, o4, o5 = seg.off
        s = 0.0
        @simd for j in seg.ja:seg.jb
            d = cst + c1 * a1[j + o1] + c2 * a2[j + o2] + c3 * a3[j + o3] + c4 * a4[j + o4] + c5 * a5[j + o5]
            s += d * d
        end
        total += seg.scale * s
    end
    return total
end

function _eval_box_plan(plan::Vector{_BoxRun{K}}, Vb::Vector{Float64}, Vr::Vector{Float64}, L::Int) where {K}
    VL = @inbounds Vb[L + 1]
    total = 0.0
    @inbounds for seg in plan
        cst = seg.vl_coeff * VL
        a = ntuple(p -> seg.use_vr[p] ? Vr : Vb, Val(K))
        c = seg.c
        o = seg.off
        s = 0.0
        @simd for j in seg.ja:seg.jb
            d = cst
            for p in 1:K
                d += c[p] * a[p][j + o[p]]
            end
            s += d * d
        end
        total += seg.scale * s
    end
    return total
end

@inline function _extension_term(piece::Int, VL::Float64, L::Int, p::Int, m::Int, w::Float64)
    piece == 1 && return (w * VL, -w, true, p * m)         # (const, coeff, use_Vr, offset)
    piece == 2 && return (w * VL,  w, false, p * m - L)
    return (3.0 * w * VL, -w, true, p * m - 2L)
end

function _sumsq_box_run(w::NTuple{K,Float64}, Vb::Vector{Float64}, Vr::Vector{Float64},
                        L::Int, m::Int, ja::Int, jb::Int) where {K}
    ja > jb && return 0.0
    VL = Vb[L + 1]
    t = ntuple(p -> _extension_term(_extension_piece(jb - 1 + (p - 1) * m, L), VL, L, p - 1, m, w[p]), Val(K))
    cst = 0.0
    for p in 1:K
        cst += t[p][1]
    end
    a = ntuple(p -> t[p][3] ? Vr : Vb, Val(K))
    c = ntuple(p -> t[p][2], Val(K))
    o = ntuple(p -> t[p][4], Val(K))
    s = 0.0
    @inbounds @simd for j in ja:jb
        d = cst
        for p in 1:K
            d += c[p] * a[p][j + o[p]]
        end
        s += d * d
    end
    return s
end

"""
Sum squared weighted box-cumsum stencils `w` over `j ∈ ja:jb`, splitting at reflection seams `L` and `2L`.
"""
function _sumsq_boxes(w::NTuple{K,Float64}, Vb::Vector{Float64}, Vr::Vector{Float64},
                      L::Int, m::Int, ja::Int, jb::Int) where {K}
    s, lo = 0.0, ja
    while lo <= jb
        hi = jb
        for p in 0:K-1, seam in (L, 2L)
            jc = seam + 2 - p * m # first start j with q = seam + 1
            (jc > lo && jc <= hi) && (hi = jc - 1)
        end
        s += _sumsq_box_run(w, Vb, Vr, L, m, lo, hi)
        lo = hi + 1
    end
    return s
end

"""
Palindromic mirror shortcut for `_sumsq_boxes`: evaluates the first half of `ja:jb` and doubles it.
"""
function _sumsq_boxes_mirrored(w::NTuple{K,Float64}, Vb::Vector{Float64}, Vr::Vector{Float64},
                               L::Int, m::Int, ja::Int, jb::Int) where {K}
    n = jb - ja + 1
    n <= 0 && return 0.0
    h = n ÷ 2
    s = 2.0 * _sumsq_boxes(w, Vb, Vr, L, m, ja, ja + h - 1)
    isodd(n) && (s += _sumsq_boxes(w, Vb, Vr, L, m, ja + h, ja + h))
    return s
end

function _sum_over_windows(window_sum::F, nwin::Int, Lmax::Int) where {F}
    nwin <= 0 && return 0.0
    nchunks = max(1, min(Threads.nthreads(), nwin))
    if nchunks == 1 || nwin * Lmax < 8192
        return window_sum(1, nwin, Vector{Float64}(undef, Lmax + 1), Vector{Float64}(undef, Lmax + 1))
    end
    chunk_size = cld(nwin, nchunks)
    chunk_sums = zeros(nchunks)
    Threads.@threads :dynamic for c in 1:nchunks
        n_lo, n_hi = (c - 1) * chunk_size + 1, min(c * chunk_size, nwin)
        local Vb = Vector{Float64}(undef, Lmax + 1)
        local Vr = Vector{Float64}(undef, Lmax + 1)
        chunk_sums[c] = n_lo <= n_hi ? window_sum(n_lo, n_hi, Vb, Vr) : 0.0
    end
    return sum(chunk_sums)
end

"""
Raw (bias-uncorrected) Modified Total Deviation kernel `MTOTDEV(m*τ₀)` (`x (N,) -> devs (K,)` [dimensionless]).
Returns `NaN` for `m < 1` or `N < 3m`.
"""
function _mtotdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    hi, lo = _prefix_dd(_minus_line(x))
    for k in eachindex(m_values)
        m = m_values[k]
        nsubs = N - 3m + 1
        if m < 1 || nsubs < 1
            devs[k] = NaN
            continue
        end
        L = 3m
        kh = L ÷ 2
        inv_span = 1.0 / (Float64(kh) * (L - kh))
        plan = _BoxRun{4}[]
        _append_mirrored_runs!(plan, _W_D2, L, m, 1, 3m + 1)
        _append_mirrored_runs!(plan, _W_D2, L, m, 3m + 2, 6m)
        outer = _sum_over_windows(nsubs, L) do n_lo, n_hi, Vb, Vr
            acc = 0.0
            for n in n_lo:n_hi
                o = n - 1
                c = @inbounds begin
                    s1 = (hi[o + 1 + kh] - hi[o + 1]) + (lo[o + 1 + kh] - lo[o + 1])
                    s2 = (hi[o + 1 + L] - hi[o + 1 + L - kh]) + (lo[o + 1 + L] - lo[o + 1 + L - kh])
                    (s2 - s1) * inv_span
                end
                _fill_window_cumsum!(Vb, Vr, hi, lo, o, L, c, 0.0)
                acc += _eval_box_plan(plan, Vb, Vr, L)
            end
            acc
        end
        outer /= (Float64(m)^2 * 6.0 * m)
        devs[k] = sqrt(outer / (2.0 * Float64(m)^2 * tau0^2 * nsubs))
    end
    return devs
end

"""
Raw (bias-uncorrected) Hadamard Total Deviation kernel `HTOTDEV(m*τ₀)` (`x (N,) -> devs (K,)` [dimensionless]).
Uses HDEV at `m == 1`; returns `NaN` for `m < 1` or `N - 1 < 3m`.
"""
function _htotdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N, Ny = length(x), length(x) - 1
    devs = Vector{Float64}(undef, length(m_values))
    xs = _minus_line(x) # Σ y = Δx/τ0 directly
    xs ./= tau0
    for k in eachindex(m_values)
        m = m_values[k]
        if m == 1
            L1 = N - 3
            if L1 <= 0
                devs[k] = NaN
                continue
            end
            s = 0.0
            @inbounds @simd for i in 1:L1
                d3 = x[i + 3] - 3.0 * x[i + 2] + 3.0 * x[i + 1] - x[i]
                s += d3 * d3
            end
            devs[k] = sqrt(s / (6.0 * L1 * tau0^2))
            continue
        end
        n_iter = Ny - 3m + 1
        if m < 1 || n_iter < 1
            devs[k] = NaN
            continue
        end
        L = 3m
        hi_half, lo_start = L ÷ 2, cld(L, 2) + 1
        nlo = L - lo_start + 1
        denom, mid = (isodd(L) ? 0.5 * (L - 1) + 1.0 : 0.5 * L), Float64(L ÷ 2)
        plan = _BoxRun{4}[]
        _append_mirrored_runs!(plan, _W_D2, L, m, 1, 3m + 1)
        _append_mirrored_runs!(plan, _W_D2, L, m, 3m + 2, 6m)
        total = _sum_over_windows(n_iter, L) do n_lo, n_hi, Vb, Vr
            acc = 0.0
            for n in n_lo:n_hi
                i = n - 1
                m1 = @inbounds (xs[i + 1 + hi_half] - xs[i + 1]) / hi_half
                m2 = @inbounds (xs[i + 1 + L] - xs[i + lo_start]) / nlo
                _fill_window_cumsum!(Vb, Vr, xs, i, L, (m2 - m1) / denom, mid)
                acc += _eval_box_plan(plan, Vb, Vr, L)
            end
            acc
        end
        total /= (Float64(m)^2 * 6.0 * m)
        devs[k] = sqrt(total / (6.0 * n_iter))
    end
    return devs
end

function _quad_basis(L::Int)
    tbar = (L - 1) / 2.0
    p1 = Float64[(j - 1) - tbar for j in 1:L]
    s11 = sum(abs2, p1)
    p2 = Float64[p1[j]^2 - s11 / L for j in 1:L]
    s22 = sum(abs2, p2)
    P1, P2 = zeros(L + 1), zeros(L + 1)
    for j in 1:L
        P1[j + 1] = P1[j] + p1[j]
        P2[j + 1] = P2[j] + p2[j]
    end
    return p1, p2, P1, P2, s11, s22
end

"""
Fill `Vb[1:L+1]` and reversed `Vr[1:L+1]` with the cumsum of window `o+1:o+L` after removing its quadratic LSQ fit.
"""
@inline function _fill_window_cumsum_quad!(Vb::Vector{Float64}, Vr::Vector{Float64},
                                           hi::Vector{Float64}, lo::Vector{Float64},
                                           r::Vector{Float64}, o::Int, L::Int,
                                           p1::Vector{Float64}, p2::Vector{Float64},
                                           P1::Vector{Float64}, P2::Vector{Float64},
                                           s11::Float64, s22::Float64)
    s1 = s2 = 0.0
    @inbounds @simd for j in 1:L
        w = r[o + j]
        s1 += w * p1[j]
        s2 += w * p2[j]
    end
    @inbounds begin
        h0, l0 = hi[o + 1], lo[o + 1]
        a0, a1, a2 = ((hi[o + 1 + L] - h0) + (lo[o + 1 + L] - l0)) / L, s1 / s11, s2 / s22
    end
    @inbounds @simd for k in 0:L
        val = ((hi[o + 1 + k] - h0) + (lo[o + 1 + k] - l0)) - (a0 * Float64(k) + a1 * P1[k + 1] + a2 * P2[k + 1])
        Vb[k + 1] = val
        Vr[L - k + 1] = val
    end
    return Vb
end

"""
Raw (bias-uncorrected) Modified Hadamard Total Deviation kernel `MHTOTDEV(m*τ₀)` (`x (N,) -> devs (K,)`).
Returns `NaN` for `m < 1` or `N < 4m`.
"""
function _mhtotdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    r = _minus_line(x)
    hi, lo = _prefix_dd(r)
    for k in eachindex(m_values)
        m = m_values[k]
        nsubs = N - 4m + 1
        if m < 1 || nsubs < 1
            devs[k] = NaN
            continue
        end
        L, n_avg = 4m, 8m + 1
        p1, p2, P1, P2, s11, s22 = _quad_basis(L)
        plan = _BoxRun{5}[]
        _append_mirrored_runs!(plan, _W_D3, L, m, 1, 4m + 1)
        _append_mirrored_runs!(plan, _W_D3, L, m, 4m + 2, 8m)
        _append_box_runs!(plan, _W_D3, L, m, 8m + 1, 8m + 1, 1.0)
        total = _sum_over_windows(nsubs, L) do n_lo, n_hi, Vb, Vr
            acc = 0.0
            for n in n_lo:n_hi
                _fill_window_cumsum_quad!(Vb, Vr, hi, lo, r, n - 1, L, p1, p2, P1, P2, s11, s22)
                acc += _eval_box_plan(plan, Vb, Vr, L)
            end
            acc
        end
        total /= (n_avg * 6.0 * Float64(m)^2)
        devs[k] = sqrt(total / (nsubs * Float64(m)^2 * tau0^2))
    end
    return devs
end

function _mtie_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    max_dq, min_dq = Vector{Int}(undef, N), Vector{Int}(undef, N) # monotonic index deques, O(N) per m
    for (k, m) in enumerate(m_values)
        if N - m <= 0
            devs[k] = NaN
            continue
        end
        win = m + 1
        max_h, max_t, min_h, min_t, best = 1, 0, 1, 0, 0.0
        @inbounds for j in 1:N
            while max_t >= max_h && max_dq[max_h] <= j - win
                max_h += 1
            end
            while min_t >= min_h && min_dq[min_h] <= j - win
                min_h += 1
            end
            xj = x[j]
            while max_t >= max_h && x[max_dq[max_t]] <= xj
                max_t -= 1
            end
            max_t += 1
            max_dq[max_t] = j
            while min_t >= min_h && x[min_dq[min_t]] >= xj
                min_t -= 1
            end
            min_t += 1
            min_dq[min_t] = j
            if j >= win
                d = x[max_dq[max_h]] - x[min_dq[min_h]]
                d > best && (best = d)
            end
        end
        devs[k] = best
    end
    return devs
end

function _tierms_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    for (k, m) in enumerate(m_values)
        L = N - m
        if L <= 0 || m < 1
            devs[k] = NaN
            continue
        end
        s = 0.0
        @inbounds @simd for i in 1:L
            d = x[i + m] - x[i]
            s += d * d
        end
        devs[k] = sqrt(s / L)
    end
    return devs
end

"""
Parabolic deviation kernel `PDEV(m*τ₀)` (`x (N,) -> devs (K,)` [dimensionless]) via rolling Ω-counter sums.
Equals ADEV at `m == 1`; returns `NaN` when `N - 2m < 2`.
"""
function _pdev_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    N = length(x)
    devs = Vector{Float64}(undef, length(m_values))
    for (k, m) in enumerate(m_values)
        if m < 1
            devs[k] = NaN
            continue
        end
        if m == 1
            L1 = N - 2
            if L1 < 2
                devs[k] = NaN
                continue
            end
            s = 0.0
            @inbounds @simd for i in 1:L1
                d2 = x[i + 2] - 2x[i + 1] + x[i]
                s += d2 * d2
            end
            devs[k] = sqrt(s / (2.0 * L1 * tau0^2))
            continue
        end
        M = N - 2m
        if M < 2
            devs[k] = NaN
            continue
        end
        half, A, B = (m - 1) / 2.0, 0.0, 0.0
        @inbounds @simd for kk in 0:(m - 1)
            y = x[1 + kk] - x[1 + kk + m]
            A += y
            B += kk * y
        end
        refresh = max(4096, m) # periodic exact rebuild bounds rolling roundoff
        next_ref, Msum = refresh, 0.0
        @inbounds for i in 1:M
            asum = half * A - B
            Msum += asum * asum
            i < M || break
            if i == next_ref
                A = B = 0.0
                inext = i + 1
                @simd for kk in 0:(m - 1)
                    y = x[inext + kk] - x[inext + kk + m]
                    A += y
                    B += kk * y
                end
                next_ref += refresh
            else
                y_old, y_new, old_A = x[i] - x[i + m], x[i + m] - x[i + 2m], A
                A += y_new - y_old
                B += (m - 1) * y_new - old_A + y_old
            end
        end
        devs[k] = sqrt(72.0 * Msum / (M * Float64(m)^6 * tau0^2))
    end
    return devs
end

_theo1_shifted(x::Vector{Float64}) = isempty(x) ? Float64[] : x .- x[1]

function _theo1_core_shifted(xr::Vector{Float64}, m_values::Vector{Int}, tau0::Float64)
    devs = Vector{Float64}(undef, length(m_values))
    if length(m_values) <= 1 || Threads.nthreads() == 1
        for k in eachindex(m_values)
            devs[k] = _theo1_dev_at(xr, m_values[k], tau0)
        end
        return devs
    end
    Threads.@threads :dynamic for k in eachindex(m_values)
        devs[k] = _theo1_dev_at(xr, m_values[k], tau0)
    end
    return devs
end

_theo1_core(x::Vector{Float64}, m_values::Vector{Int}, tau0::Float64) =
    _theo1_core_shifted(_theo1_shifted(x), m_values, tau0)

function _theo1_dev_at(x::Vector{Float64}, m::Int, tau0::Float64)
    N = length(x)
    (m < 2 || isodd(m) || m > N - 1) && return NaN
    half, L = m ÷ 2, N - m
    A = Vector{Float64}(undef, L)
    @inbounds @simd for i in 1:L
        A[i] = x[i] + x[i + m]
    end
    s = zeros(half)
    nblks = cld(half, _THEO1_DBLK)
    if nblks > 1 && Threads.nthreads() > 1 && half * L >= 16384
        Threads.@threads :dynamic for blk in 1:nblks
            _theo1_block!(s, A, x, half, L, (blk - 1) * _THEO1_DBLK, min(blk * _THEO1_DBLK, half) - 1)
        end
    else
        _theo1_block!(s, A, x, half, L, 0, half - 1)
    end
    total = 0.0
    @inbounds @simd for d in 0:half-1
        total += s[d + 1] / (half - d)
    end
    return sqrt(total / (0.75 * L * (m * tau0)^2))
end

function _theo1_block!(s, A, x, half, L, d_lo, d_hi)
    @inbounds for t0 in 1:_THEO1_TILE:L
        t1 = min(t0 + _THEO1_TILE - 1, L)
        d = d_lo
        while d + 1 <= d_hi
            s0 = s1 = 0.0
            @simd for i in t0:t1
                c = i + half
                d0 = A[i] - (x[c - d] + x[c + d])
                d1 = A[i] - (x[c - d - 1] + x[c + d + 1])
                s0 += d0 * d0
                s1 += d1 * d1
            end
            s[d + 1] += s0
            s[d + 2] += s1
            d += 2
        end
        if d <= d_hi
            s0 = 0.0
            @simd for i in t0:t1
                c = i + half
                d0 = A[i] - (x[c - d] + x[c + d])
                s0 += d0 * d0
            end
            s[d + 1] += s0
        end
    end
    return s
end

function _avar_var_at(x::Vector{Float64}, m::Int, tau0::Float64) # allows L >= 1 for ThêoBR ladder
    L = length(x) - 2m
    (m < 1 || L < 1) && return NaN
    s = 0.0
    @inbounds @simd for i in 1:L
        d2 = x[i + 2m] - 2.0 * x[i + m] + x[i]
        s += d2 * d2
    end
    return s / (2.0 * L * (m * tau0)^2)
end

"""
ThêoBR bias-removal ratio `mean(AVAR(9+3i) / Thêo1²(12+4i))` over `i = 0..n` -> `Float64` (`NaN` if `N < 19`).
"""
function _theobr_ratio(x::Vector{Float64}, tau0::Float64; exact::Bool=false, howe::Bool=false,
                       xr::Union{Vector{Float64},Nothing}=nothing,
                       known::Union{Dict{Int,Float64},Nothing}=nothing)
    N = length(x)
    N < 19 && return NaN
    n = max(N ÷ (howe ? 30 : 6) - 3, 0)
    idx = exact || n + 1 <= _THEOBR_DENSE + _THEOBR_SAMPLES ? collect(0:n) :
          sort!(unique!(vcat(collect(0:_THEOBR_DENSE-1), round.(Int, range(0, n; length=_THEOBR_SAMPLES)))))
    xr_vec = xr === nothing ? _theo1_shifted(x) : xr
    ladder_ms = Int[12 + 4i for i in idx]
    tvars = Vector{Float64}(undef, length(ladder_ms))
    miss_idx = Int[]
    miss_ms = Int[]
    for (k, m) in enumerate(ladder_ms)
        if known !== nothing && haskey(known, m)
            d = known[m]
            tvars[k] = d * d
        else
            push!(miss_idx, k)
            push!(miss_ms, m)
        end
    end
    if !isempty(miss_ms)
        miss_devs = _theo1_core_shifted(xr_vec, miss_ms, tau0)
        @inbounds for j in eachindex(miss_idx)
            d = miss_devs[j]
            tvars[miss_idx[j]] = d * d
        end
    end
    ok = Bool[isfinite(t) && t > 0 for t in tvars]
    avars = Vector{Float64}(undef, n + 1)
    if n == 0 || Threads.nthreads() == 1 || (n + 1) * N < 16384
        for i in 0:n
            avars[i + 1] = _avar_var_at(x, 9 + 3i, tau0)
        end
    else
        Threads.@threads :dynamic for i in 0:n
            avars[i + 1] = _avar_var_at(x, 9 + 3i, tau0)
        end
    end
    total, cnt, j = 0.0, 0, 1
    @inbounds for i in 0:n
        while j < length(idx) && idx[j + 1] <= i
            j += 1
        end
        tvar = if idx[j] == i
            ok[j] ? tvars[j] : NaN
        elseif j < length(idx) && ok[j] && ok[j + 1]
            l0, l1 = log(12.0 + 4idx[j]), log(12.0 + 4idx[j + 1])
            exp(log(tvars[j]) + (log(tvars[j + 1]) - log(tvars[j])) * (log(12.0 + 4i) - l0) / (l1 - l0))
        else
            NaN
        end
        av = avars[i + 1]
        if isfinite(av) && isfinite(tvar) && tvar > 0
            total += av / tvar
            cnt += 1
        end
    end
    return cnt == 0 ? NaN : total / cnt
end

function _stable32_theobr_ratio(x::Vector{Float64}, tau0::Float64)
    b = cld(length(x), 3000)
    return _theobr_ratio(x[1:b:end], b * tau0; exact=true) + 0.00055 * (b - 1)
end

_theoh_is_adev(m::Int, N::Int) = m <= 0.2 * (N - 1) # SP1065 §5.2.16 crossover at 0.2T
_theoh_theo_m(m::Int) = 2 * max(1, round(Int, m / 1.5)) # nearest even factor to 4m/3

_neff_counts(dev_sym::Symbol, N::Int, m_values::Vector{Int}) = Int[_neff_count(dev_sym, N, m) for m in m_values]

"""
Number of terms summed by estimator `dev_sym` at averaging factor `m` on an `N`-sample phase record (`0` if invalid).
"""
function _neff_count(dev_sym::Symbol, N::Int, m::Int)
    if dev_sym === :adev || dev_sym === :pdev
        dev_sym === :pdev && m < 1 && return 0
        L = N - 2m # SP1065 §5.2.4 overlapping ADEV / Vernotte et al. (2016) PDEV
        return L >= 2 ? L : 0
    elseif dev_sym === :mdev
        L = N - 3m + 1 # SP1065 §5.2.5 MDEV
        return L >= 2 ? L : 0
    elseif dev_sym === :hdev
        L = N - 3m # SP1065 §5.2.8 overlapping HDEV
        return L >= 2 ? L : 0
    elseif dev_sym === :mhdev
        L = N - 4m + 1 # SP1065 §5.2.9 MHDEV
        return L >= 2 ? L : 0
    elseif dev_sym === :totdev
        return N > 2 && m <= N - 1 ? N - 2 : 0 # SP1065 §5.2.11 TOTDEV (reflected extension)
    elseif dev_sym === :mtotdev
        L = N - 3m + 1 # Howe & Peppler (2001) MTOTDEV
        return L >= 1 ? L : 0
    elseif dev_sym === :htotdev
        m == 1 && return max(N - 3, 0) # reduces to HDEV at m=1
        L = (N - 1) - 3m + 1 # Howe et al. (2005) HTOTDEV (frequency-domain subsequences)
        return L >= 1 ? L : 0
    elseif dev_sym === :mhtotdev
        L = N - 4m + 1 # 4m-sample subsequences
        return (m >= 1 && L >= 1) ? L : 0
    elseif dev_sym === :mtie || dev_sym === :tierms
        dev_sym === :tierms && m < 1 && return 0
        return max(N - m, 0) # sliding (m+1)-sample windows
    elseif dev_sym === :theo1
        return (m < 2 || isodd(m) || m > N - 1) ? 0 : N - m # SP1065 §5.2.14 Thêo1 (even m)
    elseif dev_sym === :theoh
        if _theoh_is_adev(m, N) # SP1065 §5.2.16 ADEV branch (τ <= 0.2T)
            L = N - 2m
            return L >= 2 ? L : 0
        end
        mt = _theoh_theo_m(m) # ThêoBR branch (τ > 0.2T)
        return (2 <= mt <= N - 1) ? N - mt : 0
    end
    throw(ArgumentError("_neff_count: unknown deviation :$dev_sym"))
end
