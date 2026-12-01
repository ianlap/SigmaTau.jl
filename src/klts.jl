# KLTS Bayesian posterior quantiles for 3-clock Groslambert covariance (Lantz et al. 2019).

const _KLTS_PRIOR = (1e-5, 1e3) # log-uniform prior bounds relative to [min, max] |estimate|

"""
Wishart log-likelihood of 3-clock variances `(a, b, c)` given sample covariance `S` (2×2 or 3×3),
instrument noise `vN`, and EDF `nu`.
"""
function _klts_loglik(a, b, c, vN, S, nu)
    if size(S, 1) == 2 # noiseless 2x2 reduced covariance
        s11, s22, s12 = a + b + vN, b + c + vN, -b
        d = s11 * s22 - s12^2
        d > 0 || return -Inf
        return -nu / 2 * (log(d) + (s22 * S[1, 1] + s11 * S[2, 2] - 2s12 * S[1, 2]) / d)
    end
    s11, s22, s33, s12, s23, s13 = a + b + vN, b + c + vN, c + a + vN, -b, -c, -a
    a11 = s22 * s33 - s23^2
    a22 = s11 * s33 - s13^2
    a33 = s11 * s22 - s12^2
    a12 = s13 * s23 - s12 * s33
    a13 = s12 * s23 - s13 * s22
    a23 = s12 * s13 - s11 * s23
    d = s11 * a11 + s12 * a12 + s13 * a13
    d > 0 || return -Inf
    tr = a11 * S[1, 1] + a22 * S[2, 2] + a33 * S[3, 3] + 2 * (a12 * S[1, 2] + a13 * S[1, 3] + a23 * S[2, 3])
    return -nu / 2 * (log(d) + tr / d)
end

@inline function _klts_rescale!(m1::Vector{Float64}, m2::Vector{Float64}, m3::Vector{Float64},
                                n::Int, k::Int, scale::Float64)
    @inbounds @simd for idx in 1:n
        m1[idx] *= scale
        m2[idx] *= scale
    end
    @inbounds @simd for idx in 1:k
        m3[idx] *= scale
    end
end

function _klts_marginals_2x2!(m1::Vector{Float64}, m2::Vector{Float64}, m3::Vector{Float64},
                              e1::Vector{Float64}, e2::Vector{Float64}, e3::Vector{Float64},
                              n::Int, vN::Float64, S::AbstractMatrix{Float64}, nu::Float64)
    fill!(view(m1, 1:n), 0.0)
    fill!(view(m2, 1:n), 0.0)
    fill!(view(m3, 1:n), 0.0)
    S11, S22, S12 = S[1, 1], S[2, 2], S[1, 2]
    half_nu = -0.5 * nu
    Lmax = -Inf
    @inbounds for k in 1:n
        c = e3[k]
        for j in 1:n
            b = e2[j]
            bvN = b + vN
            s22 = bvN + c
            s12_sq = b * b
            c_num = s22 * S11 + 2 * b * S12 # -2 * s12 * S12 with s12 = -b
            row_sum = 0.0
            for i in 1:n
                s11 = e1[i] + bvN
                d = s11 * s22 - s12_sq
                d > 0 || continue
                ll = half_nu * (log(d) + (c_num + s11 * S22) / d)
                isfinite(ll) || continue
                if ll > Lmax
                    if Lmax > -Inf
                        scale = exp(Lmax - ll)
                        _klts_rescale!(m1, m2, m3, n, k, scale)
                        row_sum *= scale
                    end
                    Lmax = ll
                end
                w = exp(ll - Lmax)
                m1[i] += w
                row_sum += w
            end
            m2[j] += row_sum
            m3[k] += row_sum
        end
    end
end

function _klts_marginals_3x3!(m1::Vector{Float64}, m2::Vector{Float64}, m3::Vector{Float64},
                              e1::Vector{Float64}, e2::Vector{Float64}, e3::Vector{Float64},
                              n::Int, vN::Float64, S::AbstractMatrix{Float64}, nu::Float64)
    fill!(view(m1, 1:n), 0.0)
    fill!(view(m2, 1:n), 0.0)
    fill!(view(m3, 1:n), 0.0)
    S11, S22, S33 = S[1, 1], S[2, 2], S[3, 3]
    S12, S13, S23 = S[1, 2], S[1, 3], S[2, 3]
    half_nu = -0.5 * nu
    Lmax = -Inf
    @inbounds for k in 1:n
        c = e3[k]
        cvN = c + vN
        s23 = -c
        s23_sq = c * c
        for j in 1:n
            b = e2[j]
            bvN = b + vN
            s22 = bvN + c
            s12 = -b
            s12_sq = b * b
            s12_s23 = b * c
            row_sum = 0.0
            for i in 1:n
                a = e1[i]
                s11 = a + bvN
                s33 = a + cvN
                s13 = -a
                a11 = s22 * s33 - s23_sq
                a22 = s11 * s33 - a * a
                a33 = s11 * s22 - s12_sq
                a12 = s13 * s23 - s12 * s33
                a13 = s12_s23 - s13 * s22
                a23 = s12 * s13 - s11 * s23
                d = s11 * a11 + s12 * a12 + s13 * a13
                d > 0 || continue
                tr = a11 * S11 + a22 * S22 + a33 * S33 + 2 * (a12 * S12 + a13 * S13 + a23 * S23)
                ll = half_nu * (log(d) + tr / d)
                isfinite(ll) || continue
                if ll > Lmax
                    if Lmax > -Inf
                        scale = exp(Lmax - ll)
                        _klts_rescale!(m1, m2, m3, n, k, scale)
                        row_sum *= scale
                    end
                    Lmax = ll
                end
                w = exp(ll - Lmax)
                m1[i] += w
                row_sum += w
            end
            m2[j] += row_sum
            m3[k] += row_sum
        end
    end
end

"""
Marginal posterior quantiles at `probs` for the 3 clock variances via 6-pass adaptive grid integration
of `_klts_loglik` -> `(3, length(probs))`.
"""
function _klts(S::AbstractMatrix{Float64}, vN::Float64, nu::Float64, probs)
    is_2x2 = size(S, 1) == 2
    est = is_2x2 ? abs.((S[1, 1] + S[1, 2], S[1, 2], S[2, 2] + S[1, 2])) : abs.((S[1, 3], S[1, 2], S[2, 3]))
    pos = filter(>(0), collect(est))
    lo, hi = log(_KLTS_PRIOR[1] * minimum(pos)), log(_KLTS_PRIOR[2] * maximum(pos))
    box = fill((lo, hi), 3)
    u = [range(b[1], b[2]; length=40) for b in box]
    m1, m2, m3 = Vector{Float64}(undef, 128), Vector{Float64}(undef, 128), Vector{Float64}(undef, 128)
    e1, e2, e3 = Vector{Float64}(undef, 128), Vector{Float64}(undef, 128), Vector{Float64}(undef, 128)
    marg = (view(m1, 1:40), view(m2, 1:40), view(m3, 1:40))
    for pass in 1:6 # 5 zoom passes on 40^3 grid, final pass on 128^3
        n = pass == 6 ? 128 : 40
        u .= [range(b[1], b[2]; length=n) for b in box]
        @inbounds for idx in 1:n
            e1[idx] = exp(u[1][idx])
            e2[idx] = exp(u[2][idx])
            e3[idx] = exp(u[3][idx])
        end
        if is_2x2
            _klts_marginals_2x2!(m1, m2, m3, e1, e2, e3, n, vN, S, nu)
        else
            _klts_marginals_3x3!(m1, m2, m3, e1, e2, e3, n, vN, S, nu)
        end
        marg = (view(m1, 1:n), view(m2, 1:n), view(m3, 1:n))
        pass == 6 && break
        for d in 1:3
            c, h = _trapz_cdf(marg[d]), step(u[d])
            i1 = something(findfirst(>(1e-10), c), 1)
            i2 = something(findfirst(>=(1 - 1e-10), c), n)
            box[d] = (max(lo, u[d][i1] - 2h), min(hi, u[d][i2] + 2h))
        end
    end
    q, zero_lower = Matrix{Float64}(undef, 3, length(probs)), falses(3)
    for d in 1:3
        c = _trapz_cdf(marg[d])
        q[d, :] .= [exp(_cdf_inverse(c, u[d], p)) for p in probs]
        zero_lower[d] = _cdf_at(c, u[d], lo + log(10)) > 0.00135 # >0.135% mass in lowest decade -> lower bound = 0
    end
    return q, zero_lower
end

function _trapz_cdf(m::AbstractVector{Float64})
    n = length(m)
    c = Vector{Float64}(undef, n)
    c[1] = 0.0
    s = 0.0
    @inbounds for i in 1:(n - 1)
        s += 0.5 * (m[i] + m[i + 1])
        c[i + 1] = s
    end
    @inbounds for i in 2:n
        c[i] /= s
    end
    return c
end

function _cdf_at(c, u, x)
    x <= u[1] && return 0.0
    x >= u[end] && return 1.0
    i = searchsortedlast(u, x)
    return c[i] + (x - u[i]) / (u[i + 1] - u[i]) * (c[i + 1] - c[i])
end

function _cdf_inverse(c, u, p)
    i = findfirst(>=(p), c)
    i === nothing && return u[end]
    i == 1 && return u[1]
    return u[i - 1] + (p - c[i - 1]) / (c[i] - c[i - 1]) * (u[i] - u[i - 1])
end
