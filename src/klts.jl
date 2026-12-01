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

"""
Marginal posterior quantiles at `probs` for the 3 clock variances via 6-pass adaptive grid integration
of `_klts_loglik` -> `(3, length(probs))`.
"""
function _klts(S::AbstractMatrix{Float64}, vN::Float64, nu::Float64, probs)
    est = size(S, 1) == 3 ? abs.((S[1, 3], S[1, 2], S[2, 3])) :
          abs.((S[1, 1] + S[1, 2], S[1, 2], S[2, 2] + S[1, 2]))
    pos = filter(>(0), collect(est))
    lo, hi = log(_KLTS_PRIOR[1] * minimum(pos)), log(_KLTS_PRIOR[2] * maximum(pos))
    box = fill((lo, hi), 3)
    u = [range(b[1], b[2]; length=40) for b in box]
    marg = Vector{Vector{Float64}}(undef, 3)
    for pass in 1:6 # 5 zoom passes on 40^3 grid, final pass on 128^3
        n = pass == 6 ? 128 : 40
        u .= [range(b[1], b[2]; length=n) for b in box]
        e = [exp.(ui) for ui in u]
        L = [_klts_loglik(e[1][i], e[2][j], e[3][k], vN, S, nu) for i in 1:n, j in 1:n, k in 1:n]
        L .= exp.(L .- maximum(L))
        marg .= [vec(sum(L; dims=(2, 3))), vec(sum(L; dims=(1, 3))), vec(sum(L; dims=(1, 2)))]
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

function _trapz_cdf(m)
    c = [0.0; cumsum((m[1:end-1] .+ m[2:end]) ./ 2)]
    return c ./ c[end]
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
