# EDF of MTOTDEV, HTOTDEV, MHTOTDEV and Thêo1 from the lag between windows (method of Greenhall & Riley 2003, Eq. (6)).

const _DIRECT_WIDTH = (white=130, flicker=49) # longest window [samples] summed lag by lag (under a millisecond)
const _FLICKER_LAGS = 4 # lags summed for flicker noises [windows]; the rest moves the EDF by less than 0.03 %

# Fits of tools/window_edf.jl for longer windows of W*m samples, by α = 2, 1, ... With p = M/m:
# 1/EDF = (a0 - a1/p)/p for p >= W, and c0 + c1*v + ... + c6*v^6 at v = (M - 1/M)/(W*m) for p < W.
const _MTOT_EDF = ( # ((a0, a1), (c0, ..., c6)); also HTOTDEV, with α two higher
    ((0.54629, 0.453205), (0.29191, -0.461834, 0.2292, 2.4565, -6.54452, 6.28599, -2.12623)),
    ((0.818724, 0.634732), (0.410131, -0.124879, -1.89891, 7.41783, -12.4921, 9.89127, -3.00178)),
    ((0.914929, 0.664996), (0.489576, -0.0122861, -2.09055, 5.42981, -6.74285, 4.24124, -1.08408)),
    ((0.975993, 0.640822), (0.596217, 0.0151828, -1.90188, 2.55302, -0.332332, -1.34069, 0.664924)),
    ((1.23754, 0.626509), (0.761366, 0.0111028, -1.44921, 0.682553, 1.90858, -2.367, 0.795551)),
)
const _MHTOT_EDF = (
    ((0.641198, 0.661379), (0.251457, -0.354892, 0.320199, 1.39429, -4.52465, 4.69043, -1.65851)),
    ((0.96468, 0.932979), (0.375414, -0.161938, -1.64129, 7.33684, -13.2986, 10.9856, -3.41392)),
    ((1.07916, 0.986903), (0.447868, -0.0206808, -3.10285, 11.12, -17.7368, 13.3697, -3.86957)),
    ((1.12952, 0.975412), (0.520223, 0.0608562, -4.2046, 13.2372, -18.7793, 12.7198, -3.33227)),
    ((1.16285, 0.945333), (0.607611, 0.125482, -5.05621, 13.8566, -16.9705, 9.85229, -2.18309)),
    ((1.21359, 0.89254), (0.717899, 0.115975, -4.72123, 10.2854, -9.2851, 3.35344, -0.218153)),
    ((1.52954, 0.862464), (0.849386, 0.049529, -2.80963, 3.44591, 0.0267945, -2.27106, 1.03776)),
)
const _THEO1_EDF = ( # α = 0, -1, -2: ((a0, a1), (c0, ..., c5)) and the 1/m terms of (a0, a1, c0, c1)
    ((0.171686, 0.053834), (0.49981, -1.21509, 1.69231, -1.42699, 0.800974, -0.232951),
     (0.465016, 0.137103, 0.835087, -0.579663)),
    ((0.394276, 0.101946), (0.826872, -0.12069, -3.36602, 6.58328, -5.06803, 1.43788),
     (0.0323508, -0.00721575, 0.0303886, 0.015694)),
    ((0.583889, 0.113766), (0.955827, 0.0178802, -1.84929, 2.19659, -0.981275, 0.130284),
     (-0.0749187, -0.0312644, -0.0341953, -0.014695)),
)
# Thêo1 on flicker PM and HTOTDEV on PM do not average the phase: M/EDF depends on m as well (basis functions below).
const _THEO1_FPM_HEAD = (-437.241, 134.788, -36.4778, -12.8622, -2533.35, 2768.1, -1978.7, -400.161, -68.4618, -916.166)
const _THEO1_FPM_TAIL = (389.668, 154.841, -216.197, -100.666)
const _HTOT_WPM_HEAD = (0.0342771, 0.256665, 1.16369, -0.41197, 0.0225069, 0.374361, -0.00175994, 2.71326e-5, 0.000445891, 0.0496751)
const _HTOT_WPM_TAIL = (1.2749, 1.40154, 0.657243, 0.357498, 0.304033)
const _HTOT_FPM_HEAD = (5.94808, 8.92379, -17.596, 4.70257, 0.483908, 0.164362, 10.7828,
                        -0.0482493, -0.1123, -1.91952, 0.125394, 0.790696, -0.427904, 0.173384)
const _HTOT_FPM_TAIL = (2.84222, 2.66641, -0.0742037, -0.365306, -1.98676, 0.0748833)

"""
EDF of the mean over `M` windows of `method` (`:mtotdev`, `:htotdev`, `:mhtotdev`, `:theo1`) at averaging factor `m`.
Phase is white PM or sampled flicker PM, summed for the redder noises. Returns `NaN` for a divergent noise,
no window, or Thêo1 at odd `m`.
"""
function _window_edf(method::Symbol, alpha::Int, m::Int, M::Int)
    method === :htotdev && alpha <= 0 && return _window_edf(:mtotdev, alpha + 2, m, M) # same operation, on frequency
    (M < 1 || m < 1 || alpha > 2 || alpha < (method === :mhtotdev ? -4 : -2)) && return NaN
    method === :theo1 && isodd(m) && return NaN
    method === :theo1 && alpha == 2 && return _theo1_wpm_edf(m, M)
    if _window_width(method, m) <= (iseven(alpha) ? _DIRECT_WIDTH.white : _DIRECT_WIDTH.flicker)
        return _lag_sum_edf(method, alpha, m, M)
    end
    method === :theo1 && return _theo1_long_edf(alpha, m, M)
    method === :htotdev && return _htot_pm_long_edf(alpha, m, M)
    W = method === :mtotdev ? 3 : 4
    (a0, a1), c = method === :mtotdev ? _MTOT_EDF[3-alpha] : _MHTOT_EDF[3-alpha]
    p = M / m
    return p >= W ? p / (a0 - a1 / p) : 1 / evalpoly((M - 1 / M) / (W * m), c)
end

_window_width(method::Symbol, m::Int) =
    method === :theo1 ? m + 1 : method === :mtotdev ? 3m : method === :htotdev ? 3m + 1 : 4m

function _theo1_long_edf(alpha::Int, m::Int, M::Int)
    p = M / m
    if alpha == 1
        L, y = log(m), log(p)
        t = 7.8518 + 4.2544L + 4.1767L^2 # expected sum of one window
        p >= 1 && return M * t^2 / sum(_THEO1_FPM_TAIL .* (m, -m / p, L^2, -L^2 / p))
        return M * t^2 / sum(_THEO1_FPM_HEAD .* (1.0, 1 / M, L^2, log(M) * L^2, M, M * p, M * y, M * y^2, M * y^3, M * p * y))
    end
    (a0, a1), c, (b0, b1, d0, d1) = _THEO1_EDF[1-alpha]
    p >= 1 && return p / (a0 + b0 / m - (a1 + b1 / m) / p)
    v = (M - 1 / M) / m
    return 1 / (evalpoly(v, c) + (d0 + d1 * v) / m)
end

"""
Exact EDF of Thêo1 on white PM. The form of one window, `Σ_k v_k v_k'/k` with `v_k = e_0 - e_k - e_(m-k) + e_m` and
`k = 1..m/2`, has only a border, a diagonal and an antidiagonal, so each lag is a few terms and harmonic numbers.
"""
function _theo1_wpm_edf(m::Int, M::Int)
    h = m ÷ 2
    H = zeros(h + 1) # H[k+1] = 1 + 1/2 + ... + 1/k
    squares = 0.0
    for k in 1:h
        H[k+1] = H[k] + 1 / k
        k < h && (squares += 1 / k^2)
    end
    Hh = H[h+1]
    total = M * (4Hh^2 + 12squares + 32 / h^2)
    for j in 1:min(M - 1, m)
        r = Hh^2 # corner against corner, j = m
        if j < m
            i = min(j, m - j)
            r = 2Hh * (i == h ? 4 / h : 1 / i) + 2 * (i == h ? 2 / h : 1 / i)^2 # corner on diagonal, border on border
            if j < h
                r -= 4 / j * (4j == m ? 2 / h : 1 / min(2j, m - 2j)) # border on antidiagonal
                r += 2 * (H[h-j+1] - Hh + H[j+1]) / j + 6 / (h * (h - j)) # diagonal on diagonal, same half
                r += 2 * (H[h] - H[h-j+1]) / (m - j) # and across the middle
            else
                r += 2 * H[m-j] / (m - j)
            end
        end
        total += 2 * Float64(M - j) * r
    end
    return (M * (4Hh + 2 / h))^2 / total
end

function _htot_pm_long_edf(alpha::Int, m::Int, M::Int)
    p, L, odd = M / m, log(m), Float64(isodd(m)) # odd m: the half means of a window meet at two samples, not one
    u, q = p / 3, 1 - 1 / M
    k = max(0.0, 1 - 1.5 / p) # windows 1.5m apart share the sample where the half means meet
    if alpha == 2
        p >= 3 && return M / sum(_HTOT_WPM_TAIL .* (1.0, -1 / p, 1 / m, -1 / (m * p), odd / m))
        return M / sum(_HTOT_WPM_HEAD .* (1.0, 1 / m, u, u^2, u^3, u / m, k, odd, odd * q, odd / m))
    end
    t = L + 0.6647 # proportional to the expected mean square of one window
    p >= 3 && return M * t^2 / sum(_HTOT_FPM_TAIL .* (m, -m / p, L^2, -L^2 / p, 1.0, odd * L^2))
    return M * t^2 / sum(_HTOT_FPM_HEAD .* (m * u, m * u^2, m * u^3, m * u^4, m * u * log(u), m * u * log(u)^2,
                                            m * u^2 * log(u), 1.0, q, u, (u * L)^2, k * L, k * L^2, odd * q))
end

"""
EDF by the exact sum over lags: with `G = L'L` the quadratic form of one window and `c` the autocovariance of the
underlying white or flicker PM process, `r_j = Σ G[p,q] G[p',q'] c[j+p'-p] c[j+q'-q]` and
`EDF = (M tr(Gc))² / (M r_0 + 2 Σ_{j<M} (M-j) r_j)`.
"""
function _lag_sum_edf(method::Symbol, alpha::Int, m::Int, M::Int)
    G = _window_form(method, alpha, m)
    w = size(G, 1)
    trace, total = 0.0, 0.0
    if iseven(alpha) # white process: lags beyond the window vanish
        for q in 1:w
            trace += G[q, q]
        end
        for j in 0:min(M, w)-1
            r = 0.0
            for q in 1:w-j
                @inbounds @simd for p in 1:w-j
                    r += G[p, q] * G[p+j, q+j]
                end
            end
            total += (j == 0 ? 1 : 2) * Float64(M - j) * r
        end
        return (M * trace)^2 / total
    end
    J = min(M, _FLICKER_LAGS * w) - 1
    c = Float64[_flicker_pm_gacv(abs(k)) for k in 1-w:J+w-1]
    for q in 1:w, p in 1:w
        trace += G[p, q] * c[w+p-q]
    end
    K = zeros(2w - 1, 2w - 1) # K[w+a, w+b] = Σ G[p,q] G[p+a,q+b], so that r_j = Σ K[w+a, w+b] c[j+a] c[j+b]
    for a in 0:w-1, b in -a:a
        s = 0.0
        for q in max(1, 1 - b):min(w, w - b)
            @inbounds @simd for p in 1:w-a
                s += G[p, q] * G[p+a, q+b]
            end
        end
        K[w+a, w+b] = K[w+b, w+a] = K[w-a, w-b] = K[w-b, w-a] = s
    end
    for j in 0:J
        r = 0.0
        for b in 1:2w-1
            s = 0.0
            @inbounds @simd for a in 1:2w-1
                s += K[a, b] * c[j+a]
            end
            r += s * c[j+b]
        end
        total += (j == 0 ? 1 : 2) * Float64(M - j) * r
    end
    return (M * trace)^2 / total
end

function _flicker_pm_gacv(k::Int) # -Δ²[t² ln|t|](k), the model of tools/total_pm_models.jl
    k == 0 && return 0.0
    t = Float64(k)
    return 2t^2 * log(t) - (t + 1)^2 * log(t + 1) - (k == 1 ? 0.0 : (t - 1)^2 * log(t - 1))
end

function _window_form(method::Symbol, alpha::Int, m::Int) # one window as a form in the white or flicker PM process
    A = method === :theo1 ? _theo1_terms(m) : _total_terms(method, m)
    n, w = size(A)
    for _ in 1:(2 - alpha) ÷ 2, q in w-1:-1:1, k in 1:n # phase = repeated sum of the process
        A[k, q] += A[k, q+1]
    end
    G = Matrix{Float64}(undef, w, w)
    for q in 1:w, p in 1:q
        s = 0.0
        @inbounds @simd for k in 1:n
            s += A[k, p] * A[k, q]
        end
        G[p, q] = G[q, p] = s
    end
    return G
end

function _theo1_terms(m::Int) # squared terms (rows) as weights on the m + 1 phase samples of a window
    h = m ÷ 2
    A = zeros(h, m + 1)
    for k in 1:h
        c = 1 / sqrt(k)
        A[k, 1] += c
        A[k, k+1] -= c
        A[k, m+1-k] -= c
        A[k, m+1] += c
    end
    return A
end

function _total_terms(method::Symbol, m::Int) # detrend, mirror at both ends, difference m-sample sums
    if method === :htotdev # frequency weights to phase weights
        Y = _total_terms(:mtotdev, m)
        A = zeros(size(Y, 1), 3m + 1)
        for q in axes(Y, 2), k in axes(Y, 1)
            A[k, q] -= Y[k, q]
            A[k, q+1] += Y[k, q]
        end
        return A
    end
    quadratic = method === :mhtotdev
    w = quadratic ? 4m : 3m
    h, mid = w ÷ 2, (w + 1) / 2
    s2 = w * (w^2 - 1) / 12
    s4 = sum(((j - mid)^2 - s2 / w)^2 for j in 1:w)
    A = zeros(quadratic ? 8m + 1 : 6m, w)
    P = zeros(3w + 1)
    for q in 1:w # response to a unit sample at q
        v = q - mid
        mean = quadratic ? 1 / w : 0.0
        slope = quadratic ? v / s2 : (q <= h ? -1.0 : q > w - h ? 1.0 : 0.0) / (h * (w - h))
        curve = quadratic ? (v^2 - s2 / w) / s4 : 0.0
        for k in 1:3w
            j = k <= w ? w + 1 - k : k <= 2w ? k - w : 3w + 1 - k
            z = j - mid
            P[k+1] = P[k] + (j == q) - mean - slope * z - curve * (z^2 - s2 / w)
        end
        for k in axes(A, 1)
            A[k, q] = quadratic ? P[k+4m] - 4P[k+3m] + 6P[k+2m] - 4P[k+m] + P[k] :
                                  P[k+3m] - 3P[k+2m] + 3P[k+m] - P[k]
        end
    end
    return A
end
