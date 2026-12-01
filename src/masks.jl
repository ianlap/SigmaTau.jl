# ITU-T wander masks for MTIE and TDEV (G.811/811.1/812/813/823/8262/8262.1/8272/8272.1).

const _MaskPiece = NTuple{6,Float64} # (lo, hi, a, b, p, c): limit = a + b*τ^p + c*τ [ns] on (lo, hi]

_pieces(rows::Tuple...) = _MaskPiece[(Float64(r[1]), Float64(r[2]), Float64(r[3]), Float64(r[4]),
                                      Float64(r[5]), Float64(r[6])) for r in rows]
_under(x) = prevfloat(Float64(x)) # open/closed endpoint adjustment

struct _Mask
    title::String            # ITU-T mask display title
    source::String           # ITU-T recommendation citation
    mtie::Vector{_MaskPiece} # piecewise MTIE limit segments
    tdev::Vector{_MaskPiece} # piecewise TDEV limit segments
end

const _G811_MTIE = _pieces((0.1, 1000, 25, 0, 0, 0.275), (1000, Inf, 290, 0, 0, 0.01))
const _EC1_MTIE  = _pieces((0.1, 1, 40, 0, 0, 0), (1, 100, 0, 40, 0.1, 0), (100, 1000, 0, 25.25, 0.2, 0))
const _EC1_TDEV  = _pieces((0.1, 25, 3.2, 0, 0, 0), (25, 100, 0, 0.64, 0.5, 0), (100, 1000, 6.4, 0, 0, 0))
const _EC2_MTIE  = _pieces((0.1, 1, 20, 0, 0, 0), (1, 10, 0, 20, 0.48, 0), (10, 1000, 60, 0, 0, 0))
const _EC2_TDEV  = _pieces((0.1, 2.5, 0, 3.2, -0.5, 0), (2.5, 40, 2, 0, 0, 0),
                           (40, 1000, 0, 0.32, 0.5, 0), (1000, 10_000, 10, 0, 0, 0))

_g823_mtie(t1, m1, c, t2) = _pieces((0.1, t1, m1, 0, 0, 0), (t1, t2, 0, 0, 0, c),
                                    (t2, 2000, 2000, 0, 0, 0), (2000, Inf, 0, 433, 0.2, 0.01))
_g823_tdev(t1, d1) = _pieces((0.1, t1, d1, 0, 0, 0), (t1, 100, 0, 0, 0, 0.7), (100, 1e6, 58, 1.2, 0.5, 0.0003))
_prtc_mtie(t, ceiling) = _pieces((0.1, t, 25, 0, 0, 0.275), (t, Inf, ceiling, 0, 0, 0))
_eprc_mtie(tail::Tuple...) = _pieces((0.1, 1, 4, 0, 0, 0), (1, 100, 3.89, 0, 0, 0.11114), tail...)

const _MASK_TABLE = Pair{Symbol,_Mask}[
    :G811 => _Mask("ITU-T G.811 primary reference clock", "G.811 (09/1997) with Amd. 1 (04/2016), clause 6.1",
        _G811_MTIE,
        _pieces((0.1, 100, 3, 0, 0, 0), (100, 1000, 0, 0, 0, 0.03), (1000, _under(10_000), 30, 0, 0, 0))),
    :G811_1 => _Mask("ITU-T G.811.1 enhanced primary reference clock", "G.811.1 (08/2017), Tables 1 and 2",
        _eprc_mtie((100, 1000, 15, 0, 0, 0.0375e-3), (1000, Inf, 14.0375, 0, 0, 1e-3)),
        _pieces((0.1, 10_000, 1, 0, 0, 0))),
    :G812_I => _Mask("ITU-T G.812 node clock, type I", "G.812 (06/2004), Tables 3 and 6",
        _pieces((0.1, 9, 24, 0, 0, 0), (9, 400, 0, 8, 0.5, 0), (400, 10_000, 160, 0, 0, 0)),
        _pieces((0.1, 25, 3, 0, 0, 0), (25, 100, 0, 0, 0, 0.12), (100, 10_000, 12, 0, 0, 0))),
    :G812_II_III => _Mask("ITU-T G.812 node clock, types II and III", "G.812 (06/2004), Tables 4 and 7",
        _pieces((0.1, 1, 40, 0, 0, 0), (1, 10, 0, 40, 0.4, 0), (10, Inf, 100, 0, 0, 0)),
        _pieces((0.1, 2.5, 0, 3.2, -0.5, 0), (2.5, 40, 2, 0, 0, 0),
                (40, 1000, 0, 0.32, 0.5, 0), (1000, Inf, 10, 0, 0, 0))),
    :G813_opt1 => _Mask("ITU-T G.813 SDH equipment clock, option 1", "G.813 (03/2003), Tables 1 and 3",
        _EC1_MTIE, _EC1_TDEV),
    :G813_opt2 => _Mask("ITU-T G.813 SDH equipment clock, option 2", "G.813 (03/2003), Tables 4 and 5",
        _EC2_MTIE, _EC2_TDEV),
    :G8262_opt1 => _Mask("ITU-T G.8262 synchronous Ethernet equipment clock, option 1",
        "G.8262 (10/2024), Tables 1 and 3", _EC1_MTIE, _EC1_TDEV),
    :G8262_opt2 => _Mask("ITU-T G.8262 synchronous Ethernet equipment clock, option 2",
        "G.8262 (10/2024), Tables 4 and 5", _EC2_MTIE, _EC2_TDEV),
    :G8262_1 => _Mask("ITU-T G.8262.1 enhanced synchronous equipment clock", "G.8262.1 (11/2025), Tables 1 and 3",
        _pieces((_under(0.1), 1, 0, 10, 0.155, 0), (1, 100, 0, 10, 0.1, 0), (100, 1000, 0, 6.3, 0.2, 0)),
        _pieces((_under(0.1), 25, 0.64, 0, 0, 0), (25, 100, 0, 0.128, 0.5, 0), (100, 1000, 1.28, 0, 0, 0))),
    :G8272_PRTC_A => _Mask("ITU-T G.8272 primary reference time clock, PRTC-A", "G.8272 (07/2025), Tables 1 and 3",
        _prtc_mtie(273, 100),
        _pieces((0.1, 100, 3, 0, 0, 0), (100, 1000, 0, 0, 0, 0.03), (1000, _under(10_000), 30, 0, 0, 0))),
    :G8272_PRTC_B => _Mask("ITU-T G.8272 primary reference time clock, PRTC-B", "G.8272 (07/2025), Tables 2 and 4",
        _prtc_mtie(54.5, 40),
        _pieces((0.1, 100, 1, 0, 0, 0), (100, 500, 0, 0, 0, 0.01), (500, _under(100_000), 5, 0, 0, 0))),
    :G8272_1 => _Mask("ITU-T G.8272.1 enhanced primary reference time clock",
        "G.8272.1 (01/2024) with Amd. 1 (07/2025), Tables 1 and 2",
        _eprc_mtie((100, 400_000, 15, 0, 0, 0.0375e-3), (400_000, Inf, 30, 0, 0, 0)),
        _pieces((0.1, 30_000, 1, 0, 0, 0), (30_000, 300_000, 0, 0, 0, 3.33333e-5),
                (300_000, _under(1e6), 10, 0, 0, 0))),
    :G823_PRC => _Mask("ITU-T G.823 network limit at PRC interfaces", "G.823 (03/2000), Tables 6 and 7", _G811_MTIE,
        _pieces((0.1, 100, 3, 0, 0, 0), (100, 1000, 0, 0, 0, 0.03),
                (1000, 10_000, 30, 0, 0, 0), (10_000, 1e6, 27, 0, 0, 0.0003))),
    :G823_SSU => _Mask("ITU-T G.823 network limit at SSU interfaces", "G.823 (03/2000), Tables 8 and 9",
        _g823_mtie(2.5, 25, 10, 200), _g823_tdev(4.3, 3)),
    :G823_SEC => _Mask("ITU-T G.823 network limit at SEC interfaces", "G.823 (03/2000), Tables 10 and 11",
        _g823_mtie(2.5, 250, 100, 20), _g823_tdev(17.14, 12)),
    :G823_PDH => _Mask("ITU-T G.823 network limit at PDH synchronization interfaces",
        "G.823 (03/2000), Tables 12 and 13",
        _g823_mtie(7.3, 732, 100, 20), _g823_tdev(48, 34)),
]
const _MASKS = Dict(_MASK_TABLE)

"""
    TELECOM_MASKS

Tuple of ITU-T MTIE/TDEV wander mask symbols supported by [`telecom_mask`](@ref) and [`mask_check`](@ref).
"""
const TELECOM_MASKS = Tuple(first.(_MASK_TABLE))

function _mask_pieces(mask::Symbol, stat::Symbol)
    m = get(_MASKS, mask, nothing)
    m === nothing && throw(ArgumentError("unknown telecom mask :" * String(mask) *
                                         "; use one of " * join(map(String, TELECOM_MASKS), ", ")))
    stat === :mtie && return m.mtie
    stat === :tdev && return m.tdev
    throw(ArgumentError("telecom masks limit :mtie and :tdev, not :" * String(stat)))
end

function _mask_limit(pieces::Vector{_MaskPiece}, tau::Float64)
    for (lo, hi, a, b, p, c) in pieces
        lo < tau <= hi && return (a + b * tau^p + c * tau) * 1e-9
    end
    return NaN
end

"""
    telecom_mask(mask::Symbol, stat::Symbol, tau::Real) -> Float64
    telecom_mask(mask::Symbol, stat::Symbol, tau::AbstractVector{<:Real}) -> Vector{Float64}

Limit of ITU-T `mask` (one of [`TELECOM_MASKS`](@ref)) for `stat` (`:mtie` or `:tdev`) at observation
interval `tau` in s; returns the limit in s, or `NaN` outside the mask range.
"""
telecom_mask(mask::Symbol, stat::Symbol, tau::Real) = _mask_limit(_mask_pieces(mask, stat), Float64(tau))

function telecom_mask(mask::Symbol, stat::Symbol, tau::AbstractVector{<:Real})
    pieces = _mask_pieces(mask, stat)
    return Float64[_mask_limit(pieces, Float64(t)) for t in tau]
end

"""
    mask_check(r::StabilityResult, mask::Symbol) -> NamedTuple

Compare an `:mtie` or `:tdev` `StabilityResult` against ITU-T `mask` (one of [`TELECOM_MASKS`](@ref)),
returning `(mask, tau, limit, pass, margin)`. Points outside the mask range or non-finite are skipped;
if none remain, `margin` is `NaN` and `pass` is `false`.
"""
function mask_check(r::StabilityResult, mask::Symbol)
    r.deviation_type in (:mtie, :tdev) ||
        throw(ArgumentError("mask_check: telecom masks limit MTIE and TDEV, not :" * String(r.deviation_type)))
    limit = telecom_mask(mask, r.deviation_type, r.tau)
    margin = NaN
    for i in eachindex(limit)
        (isfinite(limit[i]) && isfinite(r.dev[i])) || continue
        q = r.dev[i] > 0 ? limit[i] / r.dev[i] : Inf
        margin = isnan(margin) ? q : min(margin, q)
    end
    return (mask=mask, tau=r.tau, limit=limit, pass=margin >= 1, margin=margin)
end
