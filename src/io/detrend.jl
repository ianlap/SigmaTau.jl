# Polynomial/mean/endpoint detrending and normal-equation least squares for timing records.

const _DETREND_MODES = (:none, :mean, :endpoint, :linear, :quadratic)
const _DETREND_MODES_STR = string(_DETREND_MODES) # precomputed for juliac --trim

function _gram(X::Matrix{Float64}, ok::BitVector)
    p = size(X, 2)
    s11 = s12 = s13 = s22 = s23 = s33 = 0.0
    @inbounds for i in eachindex(ok)
        ok[i] || continue
        a, b, c = X[i, 1], X[i, 2], p == 3 ? X[i, 3] : 0.0
        s11 += a * a
        s12 += a * b
        s13 += a * c
        s22 += b * b
        s23 += b * c
        s33 += c * c
    end
    return reshape([s11, s12, s13, s12, s22, s23, s13, s23, s33], 3, 3)[1:p, 1:p]
end

function _gram_rhs(X::Matrix{Float64}, r::Vector{Float64}, ok::BitVector)
    p = size(X, 2)
    s1 = s2 = s3 = 0.0
    @inbounds for i in eachindex(ok)
        ok[i] || continue
        s1 += X[i, 1] * r[i]
        s2 += X[i, 2] * r[i]
        p == 3 && (s3 += X[i, 3] * r[i])
    end
    return p == 3 ? [s1, s2, s3] : [s1, s2]
end

_col_scale(G::Matrix{Float64}) = [max(sqrt(G[j, j]), floatmin()) for j in axes(G, 1)]

function _sym_inv(A::Matrix{Float64})
    if size(A, 1) == 2
        a, b, d = A[1, 1], A[1, 2], A[2, 2]
        return reshape([d, -b, -b, a], 2, 2) ./ (a * d - b^2) # cofactor inverse, no hvcat
    end
    a, b, c, d, e, f = A[1, 1], A[1, 2], A[1, 3], A[2, 2], A[2, 3], A[3, 3]
    C11 = d * f - e^2
    C12 = c * e - b * f
    C13 = b * e - c * d
    C22 = a * f - c^2
    C23 = b * c - a * e
    C33 = a * d - b^2
    return reshape([C11, C12, C13, C12, C22, C23, C13, C23, C33], 3, 3) ./ (a * C11 + b * C12 + c * C13)
end

_normal_inv(G::Matrix{Float64}, sc::Vector{Float64}) =
    _sym_inv([G[j, k] / (sc[j] * sc[k]) for j in axes(G, 1), k in axes(G, 2)])

function _lsq(X::Matrix{Float64}, y::Vector{Float64}, ok::BitVector)
    p = size(X, 2)
    G = _gram(X, ok)
    sc = _col_scale(G)
    Ainv = _normal_inv(G, sc)
    beta = zeros(p)
    r = copy(y)
    for _ in 1:2 # iterative refinement recovers digits lost in normal equations
        b = _gram_rhs(X, r, ok) ./ sc
        step = [sum(Ainv[j, k] * b[k] for k in 1:p) for j in 1:p]
        beta .+= step
        w1, w2, w3 = step[1], step[2], p == 3 ? step[3] : 0.0
        c1, c2, c3 = sc[1], sc[2], p == 3 ? sc[3] : 1.0
        if p == 3
            @inbounds @simd for i in eachindex(r)
                r[i] -= X[i, 1] * w1 / c1 + X[i, 2] * w2 / c2 + X[i, 3] * w3 / c3
            end
        else
            @inbounds @simd for i in eachindex(r)
                r[i] -= X[i, 1] * w1 / c1 + X[i, 2] * w2 / c2
            end
        end
    end
    rss = 0.0
    @inbounds for i in eachindex(r)
        ok[i] && (rss += abs2(r[i]))
    end
    return beta ./ sc, rss
end

function _index_polyfit_coeffs(x::Vector{Float64}, ok::BitVector, degree::Int)
    N = length(x)
    mu = (N - 1) / 2 # centered index so c[2] is midpoint slope
    s11 = s12 = s22 = s23 = s33 = 0.0
    @inbounds for i in 1:N
        ok[i] || continue
        t = (i - 1) - mu
        t2 = t * t
        s11 += 1.0
        s12 += t
        s22 += t2
        if degree == 2
            s23 += t * t2
            s33 += t2 * t2
        end
    end
    p = degree + 1
    G = degree == 1 ? reshape([s11, s12, s12, s22], 2, 2) :
                      reshape([s11, s12, s22, s12, s22, s23, s22, s23, s33], 3, 3)
    sc = _col_scale(G)
    Ainv = _normal_inv(G, sc)
    sc1, sc2, sc3 = sc[1], sc[2], p == 3 ? sc[3] : 1.0
    beta1 = beta2 = beta3 = 0.0
    c1 = c2 = c3 = 0.0
    for pass in 1:2 # iterative refinement recovers digits lost in normal equations
        r1 = r2 = r3 = 0.0
        @inbounds for i in 1:N
            ok[i] || continue
            t = (i - 1) - mu
            ri = pass == 1 ? x[i] : x[i] - (c1 + (c2 + c3 * t) * t)
            r1 += ri
            r2 += t * ri
            degree == 2 && (r3 += (t * t) * ri)
        end
        b1, b2, b3 = r1 / sc1, r2 / sc2, p == 3 ? r3 / sc3 : 0.0
        if p == 2
            beta1 += Ainv[1, 1] * b1 + Ainv[1, 2] * b2
            beta2 += Ainv[2, 1] * b1 + Ainv[2, 2] * b2
        else
            beta1 += Ainv[1, 1] * b1 + Ainv[1, 2] * b2 + Ainv[1, 3] * b3
            beta2 += Ainv[2, 1] * b1 + Ainv[2, 2] * b2 + Ainv[2, 3] * b3
            beta3 += Ainv[3, 1] * b1 + Ainv[3, 2] * b2 + Ainv[3, 3] * b3
        end
        c1, c2, c3 = beta1 / sc1, beta2 / sc2, beta3 / sc3
    end
    return c1, c2, c3
end

function _index_polyfit(x::Vector{Float64}, ok::BitVector, degree::Int)
    c1, c2, c3 = _index_polyfit_coeffs(x, ok, degree)
    return [c1, c2, c3]
end

function _detrend_core!(x::Vector{Float64}, mode::Symbol)
    mode === :none && return x
    mode in _DETREND_MODES ||
        throw(ArgumentError("detrend: unknown method $mode (expected one of $_DETREND_MODES_STR)"))
    length(x) <= 1 && return x
    ok = isfinite.(x)
    nok = count(ok)
    if mode === :mean
        nok == 0 && return x
        s = 0.0
        @inbounds @simd for i in eachindex(x)
            ok[i] && (s += x[i])
        end
        x .-= s / nok
        return x
    elseif mode === :endpoint
        nok < 2 && return x
        i1, i2 = findfirst(ok), findlast(ok)
        x1, slope = x[i1], (x[i2] - x[i1]) / (i2 - i1)
        @inbounds @simd for i in eachindex(x)
            x[i] -= x1 + slope * (i - i1)
        end
        return x
    end
    deg = mode === :linear ? 1 : 2
    nok > deg || return x
    c1, c2, c3 = _index_polyfit_coeffs(x, ok, deg)
    mu = (length(x) - 1) / 2
    @inbounds @simd for i in eachindex(x)
        t = (i - 1) - mu
        x[i] -= c1 + (c2 + c3 * t) * t
    end
    return x
end

_remove_quadratic(x::Vector{Float64}) = _detrend_core!(copy(x), :quadratic)

"""
    detrend(data; method=:linear) -> typeof(data)

Remove a trend from `PhaseData` or `FrequencyData`; `NaN` samples are excluded from the fit and preserved.

- `method=:linear`: `:none`, `:mean`, `:endpoint`, `:linear`, or `:quadratic`.
"""
detrend(pd::PhaseData; method::Symbol=:linear) =
    PhaseData(_detrend_core!(Vector{Float64}(pd.x), method), pd.tau0; source=pd.source, start=pd.start)

detrend(fd::FrequencyData; method::Symbol=:linear) =
    FrequencyData(_detrend_core!(Vector{Float64}(fd.y), method), fd.tau0; source=fd.source, start=fd.start)
