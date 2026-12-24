# Equivalent degrees of freedom (Greenhall-Riley 2003, total/Thêo/PVAR), bias factors, and χ² CIs.

const _GR_JMAX = 100 # basic-sum length cap in Greenhall & Riley (2003) §3.6

const _GR_TABLE1 = ( # modified (F=1): (a0, a1) by α = 2..-4, d = 1..3
    ((2/3, 1/3),     (7/9, 1/2),     (22/25, 2/3)),
    ((0.840, 0.345), (0.997, 0.616), (1.141, 0.843)),
    ((1.079, 0.368), (1.033, 0.607), (1.184, 0.848)),
    ((NaN, NaN),     (1.048, 0.534), (1.180, 0.816)),
    ((NaN, NaN),     (1.302, 0.535), (1.175, 0.777)),
    ((NaN, NaN),     (NaN, NaN),     (1.194, 0.703)),
    ((NaN, NaN),     (NaN, NaN),     (1.489, 0.702)),
)
const _GR_TABLE2 = ( # unmodified (F=m): (a0, a1) by α = 2..-4, d = 1..3
    ((3/2, 1/2),     (35/18, 1.0),   (231/100, 3/2)),
    ((78.6, 25.2),   (790.0, 410.0), (9950.0, 6520.0)),
    ((2/3, 1/6),     (2/3, 1/3),     (7/9, 1/2)),
    ((NaN, NaN),     (0.852, 0.375), (0.997, 0.617)),
    ((NaN, NaN),     (1.079, 0.368), (1.033, 0.607)),
    ((NaN, NaN),     (NaN, NaN),     (1.053, 0.553)),
    ((NaN, NaN),     (NaN, NaN),     (1.302, 0.535)),
)
const _GR_TABLE3 = ((6.0, 4.0), (15.23, 12.0), (47.8, 40.0)) # unmodified α=1: (b0, b1) by d=1..3

const _THEOBR_U = (0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75) # τ/T grid for ThêoBR ρ
const _THEOBR_SCATTER = ( # (n0, c, rho) for α = 0,-1,-2 under T/2 and T/10 ladders
    half = (n0=55.0, c=(0.30, 0.28, 0.26),
            rho=((0.0, 0.0, 0.05, 0.15, 0.27, 0.51, 0.71, 0.77, 0.74, 0.52),
                 (0.0, 0.0, 0.0, 0.09, 0.22, 0.50, 0.73, 0.84, 0.84, 0.70),
                 (0.0, 0.08, 0.17, 0.28, 0.39, 0.61, 0.78, 0.87, 0.89, 0.79))),
    tenth = (n0=225.0, c=(0.105, 0.088, 0.074),
             rho=((0.0, 0.39, 0.89, 0.86, 0.72, 0.54, 0.46, 0.36, 0.26, 0.11),
                  (0.0, 0.33, 0.86, 0.91, 0.80, 0.58, 0.44, 0.34, 0.24, 0.13),
                  (0.0, 0.49, 0.85, 0.93, 0.90, 0.77, 0.66, 0.58, 0.52, 0.44))))

const _MTOT_NBIAS = (-0.005, -0.149, -0.229, -0.283, -0.321) # E[mtot]/E[mvar] - 1 for α=2..-2 (τ>=16τ0)
const _MTOT_B_SMALL = ( # exact E[mtot]/E[mvar] at m=2..15, α=2..-2
    (0.9979, 0.9375, 0.9960, 0.9726, 0.9956, 0.9828, 0.9955, 0.9871, 0.9954, 0.9894, 0.9954, 0.9908, 0.9953, 0.9917),
    (0.8772, 0.8435, 0.8612, 0.8520, 0.8566, 0.8525, 0.8546, 0.8524, 0.8536, 0.8522, 0.8529, 0.8520, 0.8525, 0.8518),
    (0.8144, 0.7811, 0.7837, 0.7765, 0.7766, 0.7739, 0.7740, 0.7727, 0.7727, 0.7720, 0.7721, 0.7716, 0.7717, 0.7713),
    (0.7354, 0.7216, 0.7219, 0.7192, 0.7192, 0.7182, 0.7183, 0.7178, 0.7179, 0.7176, 0.7176, 0.7174, 0.7175, 0.7174),
    (0.6866, 0.6814, 0.6812, 0.6800, 0.6799, 0.6794, 0.6794, 0.6791, 0.6792, 0.6790, 0.6790, 0.6789, 0.6790, 0.6789),
)
const _MHTOT_B = (0.9000, 0.8218, 0.7917, 0.7828, 0.7867, 0.7996, 0.8196) # E[mhtot]/E[mhvar] α=2..-4 (m>=16)
const _MHTOT_B_SMALL = ( # exact E[mhtot]/E[mhvar] at m=2..15, α=2..-4
    (0.9000, 0.8584, 0.9013, 0.8857, 0.9012, 0.8931, 0.9011, 0.8961, 0.9009, 0.8976, 0.9008, 0.8984, 0.9007, 0.8989),
    (0.8475, 0.8233, 0.8340, 0.8275, 0.8292, 0.8266, 0.8269, 0.8256, 0.8256, 0.8249, 0.8248, 0.8243, 0.8243, 0.8239),
    (0.8281, 0.8059, 0.8064, 0.8013, 0.7999, 0.7980, 0.7972, 0.7962, 0.7957, 0.7952, 0.7948, 0.7945, 0.7943, 0.7940),
    (0.8052, 0.7948, 0.7927, 0.7900, 0.7887, 0.7876, 0.7869, 0.7864, 0.7859, 0.7856, 0.7853, 0.7851, 0.7849, 0.7847),
    (0.8009, 0.7964, 0.7946, 0.7928, 0.7917, 0.7909, 0.7903, 0.7898, 0.7895, 0.7892, 0.7890, 0.7888, 0.7886, 0.7885),
    (0.8025, 0.8063, 0.8057, 0.8046, 0.8039, 0.8033, 0.8028, 0.8024, 0.8021, 0.8019, 0.8017, 0.8015, 0.8014, 0.8013),
    (0.8145, 0.8239, 0.8243, 0.8237, 0.8232, 0.8227, 0.8223, 0.8220, 0.8218, 0.8216, 0.8214, 0.8213, 0.8211, 0.8210),
)
const _MHTOT_WPM_EDF_SMALL = (
    0.654, 0.746, 0.878, 0.889, 0.941, 0.941, 0.968,
    0.966, 0.982, 0.980, 0.991, 0.989, 0.997, 0.995,
)
const _HTOT_WFM_EDF_SMALL = ( # exact / Howe(2005) WFM EDF at m = 2..15
    0.688, 0.778, 0.916, 0.916, 0.970, 0.961, 0.989,
    0.980, 0.997, 0.988, 0.999, 0.992, 1.000, 0.993,
)

_alpha_from_noise(noise::Symbol) = get(_NOISE_ALPHA, noise, 0)
_gr_table(t, alpha, d) = t[3 - alpha][d]
_mtot_bias(row::Int, m::Int) = m < 16 ? _MTOT_B_SMALL[row][m - 1] : 1 + _MTOT_NBIAS[row]

"""
    calculate_edf(method, devs, noises, m_values, taus, N, T) -> Vector{Float64}

Equivalent degrees of freedom `ν` at each `(m, tau)` for `method` (`:adev`, `:mdev`, `:hdev`,
`:mhdev`, `:totdev`, `:mtotdev`, `:htotdev`, `:mhtotdev`, `:theo1`, `:theobr`, `:pdev`).
Takes equal-length `devs`, `noises`, `m_values`, `taus`, phase count `N`, and span `T` in s.
Returns `NaN` where no sound EDF exists (divergent noises, or `:theobr` on white/flicker PM).
"""
function calculate_edf(method::Symbol, devs::Vector{Float64}, noises::Vector{Symbol},
                       m_values::Vector{Int}, taus::Vector{Float64}, N::Int, T::Float64)
    _check_m(:calculate_edf, m_values)
    if !(length(devs) == length(noises) == length(m_values) == length(taus))
        throw(ArgumentError(
            "calculate_edf: devs, noises, m_values and taus must have one entry each, got " *
            "$(length(devs)), $(length(noises)), $(length(m_values)) and $(length(taus))"))
    end
    edfs = Vector{Float64}(undef, length(devs))
    for k in eachindex(devs)
        edfs[k] = _calc_edf_at(method, _alpha_from_noise(noises[k]), m_values[k], taus[k], N, T)
    end
    return edfs
end

function _calc_edf_at(method::Symbol, alpha::Int, m::Int, tau::Float64, N::Int, T::Float64)
    if method === :adev
        return _calc_edf_core(alpha, 2, m, m, m, N)
    elseif method === :mdev
        return _calc_edf_core(alpha, 2, m, 1, m, N)
    elseif method === :hdev
        return _calc_edf_core(alpha, 3, m, m, m, N)
    elseif method === :mhdev
        return _calc_edf_core(alpha, 3, m, 1, m, N)
    elseif method === :totdev
        m == 1 && return _calc_edf_core(alpha, 2, 1, 1, 1, N)
        alpha >= 1 && return _totvar_pm_edf(alpha, m, N)
        alpha == 0 && 2 <= m <= 7 && return _totvar_wfm_edf_small(m, N) # exact below Greenhall et al. (1999) τ >= 8τ₀ floor
        b, c = _coeff_totvar(alpha)
        return b * (T / tau) - c
    elseif method === :mtotdev
        m < 16 && return _calc_edf_core(alpha, 2, m, 1, m, N) # below m=16 MTOTDEV reduces to MDEV (Howe & Peppler 2001)
        b0, b1 = _coeff_htot(alpha - 2)
        return (T / tau) / (b0 + b1 * (tau / T))
    elseif method === :htotdev
        m == 1 && return _calc_edf_core(alpha, 3, 1, 1, 1, N)
        alpha >= 1 && return _htot_pm_edf(alpha, m, N)
        b0, b1 = _coeff_htot(alpha)
        v = (T / tau) / (b0 + b1 * (tau / T))
        return alpha == 0 && m < 16 ? v * _HTOT_WFM_EDF_SMALL[m - 1] : v
    elseif method === :mhtotdev
        m == 1 && return _calc_edf_core(alpha, 3, 1, 1, 1, N)
        b, c, d, e = _coeff_mhtot(alpha)
        s = tau / T
        v = b / s - c + d * s + e * s^3
        return alpha == 2 && m < 16 ? v * _MHTOT_WPM_EDF_SMALL[m - 1] : v
    elseif method === :theo1
        return _theo1_edf(alpha, m, N)
    elseif method === :theobr
        return _theobr_edf(alpha, m, N)
    elseif method === :pdev
        return _pvar_edf(alpha, m, N)
    end
    return NaN
end

function _calc_edf_core(alpha::Int, d::Int, m::Int, F::Int, S::Int, N::Int)
    alpha + 2d <= 1 && return NaN
    L = m / F + m * d
    N < L && return NaN
    M = 1 + floor(Int, S * (N - L) / m)
    J, r, Jm = min(M, (d + 1) * S), M / S, _GR_JMAX # Greenhall & Riley (2003) §3.6; J_MAX caps direct sum
    if F == 1 # Greenhall & Riley (2003) §3.6 Case 1: modified
        J <= Jm && return 1 / _gr_inv_edf(alpha, d, J, M, Float64(S), 1.0)
        if r >= d + 1
            a0, a1 = _gr_table(_GR_TABLE1, alpha, d)
            return 1 / ((a0 - a1 / r) / r)
        end
        return 1 / _gr_inv_edf(alpha, d, Jm, Jm, Jm / r, 1.0)
    end
    F == m || return 1 / _gr_inv_edf(alpha, d, J, M, Float64(S), Float64(F))
    if alpha <= 0 # Greenhall & Riley (2003) §3.6 Case 2: unmodified, α <= 0
        J <= Jm && return 1 / _gr_inv_edf(alpha, d, J, M, Float64(S), m * (d + 1) <= Jm ? Float64(m) : Inf)
        if r >= d + 1
            a0, a1 = _gr_table(_GR_TABLE2, alpha, d)
            return 1 / ((a0 - a1 / r) / r)
        end
        return 1 / _gr_inv_edf(alpha, d, Jm, Jm, Jm / r, Inf)
    elseif alpha == 1 # case 3: unmodified, flicker PM
        J <= Jm && return 1 / _gr_inv_edf(alpha, d, J, M, Float64(S), Float64(m))
        b0, b1 = _GR_TABLE3[d]
        if r >= d + 1
            a0, a1 = _gr_table(_GR_TABLE2, alpha, d)
            return 1 / ((a0 - a1 / r) / ((b0 + b1 * log(m))^2 * r))
        end
        mp = Jm / r
        return 1 / (_gr_basic_sum(alpha, d, Jm, Jm, mp, mp) / ((b0 + b1 * log(m))^2 * Jm))
    end
    if ceil(r) > d # case 4: unmodified, white PM
        a0 = binomial(4d, 2d) / binomial(2d, d)^2
        return 1 / ((a0 - (d / 2) / r) / M)
    end
    return 1 / _gr_inv_edf(alpha, d, J, M, Float64(S), Float64(m))
end

function _gr_inv_edf(alpha::Int, d::Int, J::Int, M::Int, S::Float64, F::Float64)
    sz0 = _compute_sz(0.0, F, alpha, d)
    return _gr_basic_sum(alpha, d, J, M, S, F, sz0) / (sz0 * sz0 * M)
end

function _gr_basic_sum(alpha::Int, d::Int, J::Int, M::Int, S::Float64, F::Float64,
                       sz0::Float64=_compute_sz(0.0, F, alpha, d))
    bsum, inv_M = sz0 * sz0, 1.0 / M
    for j in 1:(J - 1)
        szj = _compute_sz(j / S, F, alpha, d)
        bsum += 2.0 * (1.0 - j * inv_M) * szj * szj
    end
    szJ = _compute_sz(J / S, F, alpha, d)
    return bsum + (1.0 - J * inv_M) * szJ * szJ
end

@inline function _compute_sw(t::Float64, alpha::Int)
    ta = abs(t)
    alpha ==  2 && return -ta
    alpha ==  1 && return t == 0 ? 0.0 : t * t * log(ta)
    alpha ==  0 && return ta * ta * ta
    alpha == -1 && return t == 0 ? 0.0 : -(t * t) * (t * t) * log(ta)
    alpha == -2 && return -(ta * ta * ta * ta * ta)
    alpha == -3 && return t == 0 ? 0.0 : (t * t) * (t * t) * (t * t) * log(ta)
    alpha == -4 && return (ta * ta * ta * ta) * (ta * ta * ta)
    return NaN
end

@inline function _compute_sx(t::Float64, F::Float64, alpha::Int)
    isinf(F) && return _compute_sw(t, alpha + 2)
    inv_F = 1.0 / F
    return F * F * (2.0 * _compute_sw(t, alpha) - _compute_sw(t - inv_F, alpha) - _compute_sw(t + inv_F, alpha))
end

@inline function _compute_sz(t::Float64, F::Float64, alpha::Int, d::Int)
    if d == 1
        return 2.0 * _compute_sx(t, F, alpha) - _compute_sx(t - 1.0, F, alpha) - _compute_sx(t + 1.0, F, alpha)
    elseif d == 2
        return 6.0 * _compute_sx(t, F, alpha) - 4.0 * _compute_sx(t - 1.0, F, alpha) -
               4.0 * _compute_sx(t + 1.0, F, alpha) + _compute_sx(t - 2.0, F, alpha) + _compute_sx(t + 2.0, F, alpha)
    elseif d == 3
        return 20.0 * _compute_sx(t, F, alpha) - 15.0 * _compute_sx(t - 1.0, F, alpha) -
               15.0 * _compute_sx(t + 1.0, F, alpha) + 6.0 * _compute_sx(t - 2.0, F, alpha) +
               6.0 * _compute_sx(t + 2.0, F, alpha) - _compute_sx(t - 3.0, F, alpha) - _compute_sx(t + 3.0, F, alpha)
    end
    return NaN
end

function _coeff_totvar(alpha::Int) # SP1065 Table 7
    alpha ==  0 && return (1.50, 0.00)
    alpha == -1 && return (1.17, 0.22)
    alpha == -2 && return (0.93, 0.36)
    return (NaN, NaN)
end

function _coeff_htot(alpha::Int) # Howe et al. (2005) Table I
    alpha ==  0 && return (0.559, 1.004)
    alpha == -1 && return (0.868, 1.140)
    alpha == -2 && return (0.938, 1.696)
    alpha == -3 && return (0.974, 2.554)
    alpha == -4 && return (1.276, 3.149)
    return (NaN, NaN)
end

function _coeff_mhtot(alpha::Int) # exact EDF fit: b/s - c + d*s + e*s^3
    alpha ==  2 && return (1.5949, 6.535, 20.18, -52.1)
    alpha ==  1 && return (1.0656, 4.223, 10.19,   7.8)
    alpha ==  0 && return (0.9420, 3.506,  6.50,  23.3)
    alpha == -1 && return (0.8938, 3.124,  3.94,  31.2)
    alpha == -2 && return (0.8596, 2.676,  0.43,  48.8)
    alpha == -3 && return (0.8129, 2.115, -4.27,  83.8)
    alpha == -4 && return (0.6508, 1.991, -2.63,  78.3)
    return (NaN, NaN, NaN, NaN)
end

function _pvar_A(alpha::Int) # Vernotte et al. (2021) Eq. (18)
    alpha ==  2 && return 23.0
    alpha ==  1 && return 27.0
    alpha ==  0 && return 27.0
    alpha == -1 && return 28.0
    alpha == -2 && return 34.0
    return NaN
end

function _pvar_edf(alpha::Int, m::Int, N::Int)
    m <= 0 && return NaN
    m == 1 && return _calc_edf_core(alpha, 2, 1, 1, 1, N)
    A = _pvar_A(alpha)
    isnan(A) && return NaN
    function edf16(mm)
        M = N - 2mm
        M < 1 && return NaN
        r = mm / M
        den = A * r - 12.0 * r * r
        return den > 0 ? 35.0 / den : NaN
    end
    m1 = round(Int, 1.11 * N / 4)
    m <= m1 && return edf16(m)
    m2 = round(Int, 0.901 * N / 2)
    (m1 < 2 || m2 <= m1) && return edf16(m)
    nu1 = edf16(m1)
    isfinite(nu1) || return NaN
    a = (nu1 - 1.0) / (log(m1) - log(m2))
    return max(a * log(m) + (1.0 - a * log(m2)), 1.0)
end

_theo1_edf(alpha::Int, m::Int, N::Int) = m < 2 ? NaN : max(_theo1_edf_sp1065(alpha, 0.75 * m, Float64(N)), 1.0)

function _theo1_edf_sp1065(alpha::Int, r::Float64, Nf::Float64) # SP1065 §5.2.15 Table 3
    alpha ==  2 && return (0.86 * (Nf + 1.0) * (Nf - 4.0 * r / 3.0) / (Nf - r)) * (r / (r + 1.14))
    alpha ==  1 && return ((4.798 * Nf^2 - 6.374 * Nf * r + 12.387 * r) / (sqrt(r + 36.6) * (Nf - r))) * (r / (r + 0.3))
    alpha ==  0 && return ((4.1 * Nf + 0.8) / r - (3.1 * Nf + 6.5) / Nf) * (r^1.5 / (r^1.5 + 5.2))
    alpha == -1 && return ((2.0 * Nf^2 - 1.3 * Nf * r - 3.5 * r) / (Nf * r)) * (r^3 / (r^3 + 2.3))
    alpha == -2 && return ((4.4 * Nf - 2.0) / (2.9 * r)) *
                          (((4.4 * Nf - 1.0)^2 - 8.6 * r * (4.4 * Nf - 1.0) + 33.64 * r^2) / (4.4 * Nf - 3.0)^2) # 4(2.9r)^2; SP1065 prints 11.4r^2
    return NaN
end

function _theobr_edf(alpha::Int, m::Int, N::Int; howe::Bool=false)
    -2 <= alpha <= 0 || return NaN # scalar ThêoBR is biased across m on PM; no sound CI exists
    ν = _theo1_edf(alpha, m, N)
    s = howe ? _THEOBR_SCATTER.tenth : _THEOBR_SCATTER.half
    u = min(0.75 * m / N, _THEOBR_U[end])
    j = 1
    while j < length(_THEOBR_U) - 1 && _THEOBR_U[j + 1] <= u
        j += 1
    end
    ρs = s.rho[1 - alpha]
    ρ = ρs[j] + (ρs[j + 1] - ρs[j]) * (u - _THEOBR_U[j]) / (_THEOBR_U[j + 1] - _THEOBR_U[j])
    sR, sT = log1p(s.c[1 - alpha]^2 * (1 + (s.n0 / N)^1.5)), log1p(2 / ν)
    return 2 / expm1(sR + sT + 2ρ * sqrt(sR * sT))
end

_theobr_edfs(noises::Vector{Symbol}, m_values::Vector{Int}, N::Int; howe::Bool=false) =
    Float64[_theobr_edf(_alpha_from_noise(nz), m, N; howe=howe) for (nz, m) in zip(noises, m_values)]

function _fpm_avar_g(m::Int)
    L = log(m)
    return m / (0.789 + 0.276L + 0.204L^2)
end

function _totvar_wfm_edf_small(m::Int, N::Int) # exact tr(G)²/tr(G²) on WFM for N >= 2m+1, m = 2..7
    N <= 2 && return NaN
    mf, span = Float64(m), Float64(N - 1)
    isodd(m) || return 6.0 * mf * span / (4.0 * mf * mf + 5.0)
    den = mf * (4.0 * mf * mf + 5.0) * span - 12.0
    return den > 0 ? 6.0 * (mf * span - 1.0)^2 / den : NaN
end

function _totvar_pm_edf(alpha::Int, m::Int, N::Int)
    B2 = _total_bias(:totvar, alpha, m, N)^2
    alpha == 2 && return 72.0 * N^2 * B2 / (140N + 225m + 64.0 * m^2)
    return B2 / (_fpm_avar_g(m) / N + 0.93 * (m / N)^2)
end

function _htot_pm_edf(alpha::Int, m::Int, N::Int)
    g, c, s0, a, b = alpha == 2 ? (2.45, 2.0, 0.125, 1.0, 0.03) : (_fpm_avar_g(m), 2.5, 0.16, 0.6, 0.04)
    s = m / (N - 1)
    return _total_bias(:htot, alpha, m, N)^2 * (N / g) * (1 - a * exp(-(N - 3m) / (b * N))) / (1 + c * min(s, s0))
end

function _total_bias(var_type::Symbol, alpha::Int, m::Int, N::Int, published::Bool=false)
    if published
        var_type in (:totvar, :htot) && alpha >= 1 && return 1.0
        var_type in (:mtot, :htot) && m > 1 && (m = max(m, 16))
    end
    s = m / (N - 1)
    if var_type === :totvar
        alpha ==  2 && return 1 + (8 / 3) * (m ÷ 2) / (N - 2)
        alpha ==  1 && return 1 + (0.593 + 0.068 * log(m)) * s
        alpha == -1 && return 1 - s / (3 * log(2))
        alpha == -2 && return 1 - 0.75 * s
    elseif var_type === :mtot
        m == 1 && return 0.5
        alpha >= -2 && return _mtot_bias(3 - alpha, m)
    elseif var_type === :htot
        m == 1 && return 1.0
        alpha == 2 && return isodd(m) ? 1.3697 - 0.8198 / m : 1.3838 - 0.2759 / m
        alpha == 1 && return (5.148 + 1.440 * log(m)) / (4.75 + log(m)) - (isodd(m) ? 0.396 : 0.114) / m
        return _mtot_bias(1 - alpha, m)
    elseif var_type === :mhtot
        return m == 1 ? 124 / 225 : m < 16 ? _MHTOT_B_SMALL[3 - alpha][m - 1] : _MHTOT_B[3 - alpha]
    end
    return 1.0
end

"""
    bias_correction(noises, var_type, m_values, N; published=false) -> Vector{Float64}

Variance bias factor `B = E[total]/E[parent]` for `var_type` in `:totvar`, `:mtot`, `:htot`, `:mhtot`.
Divide total deviations by `sqrt(B)`.

- `published=false`: include PM and small-`m` extensions; `published=true` restricts to published tables only.
"""
function bias_correction(noises::Vector{Symbol}, var_type::Symbol, m_values::Vector{Int}, N::Int;
                         published::Bool=false)
    _check_m(:bias_correction, m_values)
    if length(noises) != length(m_values)
        throw(ArgumentError(
            "bias_correction: noises and m_values must have one entry each, " *
            "got $(length(noises)) and $(length(m_values))"))
    end
    return [_total_bias(var_type, _alpha_from_noise(noises[k]), m_values[k], N, published) for k in eachindex(noises)]
end

"""
    confidence_intervals(devs, edfs, confidence) -> Tuple{Vector{Float64}, Vector{Float64}}

Two-sided χ² confidence limits `(lo, hi) = σ * sqrt(ν / χ²_{(1±p)/2}(ν))` at level `confidence`.
Returns `NaN` where `dev` is non-finite or `ν <= 0`.
"""
function confidence_intervals(devs::Vector{Float64}, edfs::Vector{Float64}, confidence::Float64)
    0 < confidence < 1 || throw(ArgumentError("confidence must be between 0 and 1, got $confidence"))
    a = (1 - confidence) / 2
    lo, hi = fill(NaN, length(devs)), fill(NaN, length(devs))
    for k in eachindex(devs)
        d, ν = devs[k], edfs[k]
        isfinite(d) && isfinite(ν) && ν > 0 || continue
        dist = Chisq(ν)
        lo[k] = d * sqrt(ν / quantile(dist, 1 - a))
        hi[k] = d * sqrt(ν / quantile(dist, a))
    end
    return lo, hi
end
