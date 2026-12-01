"""The Python↔Julia boundary: eager, copying conversions in both directions.

Down-conversion (Julia → Python) copies every array into a fresh NumPy array so
results never hold views into Julia-owned memory; up-conversion (Python →
Julia) goes through ``juliacall.convert`` against cached Julia type objects
because SigmaTau's kernels dispatch on concrete ``Vector`` types (a raw
``PyArray`` is an ``AbstractVector``, not a ``Vector``).
"""

from __future__ import annotations

import math
import operator
from collections.abc import Mapping
from typing import Any

import juliacall
import numpy as np

from ._julia import (
    Char,
    DictIntF64,
    VecF64,
    VecInt,
    VecResult,
    VecStr,
    _make_result,
    _to_syms,
    jl,
)
from .grids import _JL_TAUMODE, TauMode
from .types import (
    CrossSpectralResult,
    CrossStabilityResult,
    DriftFit,
    DynamicStabilityResult,
    FrequencyData,
    HatResult,
    PhaseData,
    PowerLawFit,
    SpectralResult,
    StabilityResult,
    StabilitySuite,
)

# ── Python → Julia ─────────────────────────────────────────────────────


def to_jl_f64(a: object) -> Any:
    """Sample/float vector → ``Vector{Float64}`` (copy)."""
    return juliacall.convert(VecF64, np.ascontiguousarray(a, dtype=np.float64))


def to_jl_char(c: str) -> Any:
    """One-character string → ``Char``. The value stays wrapped, because a ``Char``
    that a Julia call returns reaches Python as a ``str``."""
    if not isinstance(c, str) or len(c) != 1:
        raise ValueError(f"expected one character, got {c!r}")
    return juliacall.convert(Char, c)


def as_int(value: object, name: str) -> int:
    """``value`` as an ``int``. A float is refused, whole or not, as Julia and
    NumPy refuse one where they count: ``int()`` would drop its fraction."""
    try:
        return operator.index(value)
    except TypeError:
        raise TypeError(f"{name} must be an integer, got {value!r}") from None


def to_jl_ints(ms: object, name: str = "each value") -> Any:
    """Integer sequence → ``Vector{Int}``."""
    return juliacall.convert(VecInt, [as_int(m, name) for m in ms])


def to_jl_syms(ss: object) -> Any:
    """String sequence → ``Vector{Symbol}``."""
    return _to_syms(juliacall.convert(VecStr, [str(s) for s in ss]))


_NOISE_ALPHA = {"WPM": 2, "FPM": 1, "WFM": 0, "FFM": -1, "RWFM": -2, "FWFM": -3, "RRFM": -4}
# The older names, accepted on input.
_OLD_NOISE_ALPHA = {"WHPM": 2, "FLPM": 1, "WHFM": 0, "FLFM": -1}


def noise_alpha(key: object) -> int:
    """The exponent α that ``key`` stands for: the integer itself, or a noise type."""
    if not isinstance(key, str):
        return as_int(key, "a power-law exponent α")
    alpha = _NOISE_ALPHA.get(key, _OLD_NOISE_ALPHA.get(key))
    if alpha is None:
        raise ValueError(
            f"unknown noise type {key!r}; use an integer α or one of {', '.join(_NOISE_ALPHA)}"
        )
    return alpha


def to_jl_dict_int_f64(d: Mapping) -> Any:
    """``{α: value}`` mapping → ``Dict{Int,Float64}``; keys are the integer α or a noise type."""
    if not isinstance(d, Mapping):
        raise TypeError(
            f"expected a mapping from α or a noise type to its level, got {type(d).__name__}"
        )
    return juliacall.convert(DictIntF64, {noise_alpha(k): float(v) for k, v in d.items()})


def powerlaw_to_jl(h: PowerLawFit | dict) -> Any:
    """Power-law model (a ``PowerLawFit`` or an ``{α: h_α}`` mapping) → ``Dict{Int,Float64}``."""
    if isinstance(h, PowerLawFit):
        return to_jl_dict_int_f64(dict(zip(h.alphas.tolist(), h.h.tolist(), strict=True)))
    return to_jl_dict_int_f64(h)


def powerlawfit_to_jl(f: PowerLawFit) -> Any:
    """A ``PowerLawFit`` as Julia's own type."""
    return jl.PowerLawFit(
        to_jl_ints(f.alphas),
        to_jl_f64(f.h),
        jl.Symbol(f.source),
        float(f.tau0),
        to_jl_f64(f.x),
        to_jl_f64(f.y),
        to_jl_f64(f.fit),
    )


def resolve_m(m: TauMode | object) -> Any:
    """The ``m`` argument as Julia takes it: a ``TauMode`` instance or a ``Vector{Int}``.

    A ``TauMode`` passes through as Julia's own, so that Julia builds the grid:
    ``dadev`` and ``dhdev`` build it for the window and not for the record.
    Averaging factors are checked here, because the kernels assume m ≥ 1.
    """
    if isinstance(m, TauMode):
        return _JL_TAUMODE[m]
    ms = [as_int(k, "an averaging factor (a count of samples, τ/τ₀)") for k in m]
    if any(k < 1 for k in ms):
        raise ValueError(f"averaging factors must be ≥ 1, got {min(ms)}")
    return to_jl_ints(ms)


def reject_frequency_record(data: Any, name: str) -> None:
    """Report a phase-only operation by name when given a frequency record."""
    if isinstance(data, FrequencyData):
        raise TypeError(f"{name}: the record must be PhaseData, as `data.to_phase()` gives")


def to_jl_data(data: PhaseData | FrequencyData) -> Any:
    """Python data record → Julia ``PhaseData``/``FrequencyData``."""
    start = float("nan") if data.start is None else float(data.start)
    if isinstance(data, PhaseData):
        return jl.PhaseData(to_jl_f64(data.x), data.tau0, source=data.source, start=start)
    if isinstance(data, FrequencyData):
        return jl.FrequencyData(to_jl_f64(data.y), data.tau0, source=data.source, start=start)
    raise TypeError(f"expected PhaseData or FrequencyData, got {type(data).__name__}")


def result_to_jl(r: StabilityResult) -> Any:
    """Python ``StabilityResult`` → Julia (for ``save`` and ``ncornered_hat``)."""
    return _make_result(
        r.deviation_type,
        to_jl_f64(r.tau),
        to_jl_f64(r.dev),
        to_jl_syms(r.noise_type),
        to_jl_f64(r.ci_lower),
        to_jl_f64(r.ci_upper),
        to_jl_f64(r.edf),
        to_jl_ints(r.neff),
        float(r.tau0),
        int(r.n),
        float("nan") if r.confidence is None else float(r.confidence),
    )


def suite_to_jl(s: StabilitySuite) -> Any:
    """Python ``StabilitySuite`` → Julia (for ``save``)."""
    results = juliacall.convert(VecResult, [result_to_jl(r) for r in s.results])
    confidence = float("nan") if s.confidence is None else float(s.confidence)
    return jl.StabilitySuite(
        results,
        jl.Symbol(s.data_kind),
        float(s.tau0),
        int(s.n),
        confidence,
        jl.Symbol(s.tau_mode),
    )


# ── Julia → Python ─────────────────────────────────────────────────────

# juliacall reads a trailing `_b` as `!`, so fields named `*_b` need getfield.
_field = jl.seval("(r, s) -> getfield(r, Symbol(s))")


def np_f64(v: Any) -> np.ndarray:
    return np.array(v, dtype=np.float64)


def np_int(v: Any) -> np.ndarray:
    return np.array(v, dtype=np.int64)


def np_syms(v: Any) -> np.ndarray:
    """``Vector{Symbol}`` → object array of plain strings (e.g. ``"WFM"``)."""
    return np.array([str(s) for s in v], dtype=object)


def data_from_jl(d: Any) -> PhaseData | FrequencyData:
    """Julia data record → Python (read_phase/detrend/fillgaps round-trips)."""
    start = None if math.isnan(float(d.start)) else float(d.start)
    if jl.isa(d, jl.PhaseData):
        return PhaseData(np_f64(d.x), float(d.tau0), source=str(d.source), start=start)
    return FrequencyData(np_f64(d.y), float(d.tau0), source=str(d.source), start=start)


def _confidence(c: Any) -> float | None:
    c = float(c)
    return None if np.isnan(c) else c


def result_from_jl(r: Any) -> StabilityResult:
    return StabilityResult(
        deviation_type=str(r.deviation_type),
        tau=np_f64(r.tau),
        dev=np_f64(r.dev),
        noise_type=np_syms(r.noise_type),
        ci_lower=np_f64(jl.ci_lower(r)),
        ci_upper=np_f64(jl.ci_upper(r)),
        edf=np_f64(r.edf),
        neff=np_int(r.neff),
        tau0=float(r.tau0),
        n=int(r.n),
        confidence=_confidence(r.confidence),
    )


def hat_from_jl(h: Any) -> HatResult:
    return HatResult(
        clocks=tuple(result_from_jl(r) for r in h.clocks),
        names=tuple(str(n) for n in h.names),
        method=str(h.method),
    )


def suite_from_jl(s: Any) -> StabilitySuite:
    return StabilitySuite(
        results=tuple(result_from_jl(r) for r in s.results),
        data_kind=str(s.data_kind),
        tau0=float(s.tau0),
        n=int(s.n),
        confidence=_confidence(s.confidence),
        tau_mode=str(s.tau_mode),
    )


def spectral_from_jl(r: Any) -> SpectralResult:
    return SpectralResult(
        spectral_type=str(r.spectral_type),
        freq=np_f64(r.freq),
        psd=np_f64(r.psd),
        units=str(r.units),
        nperseg=int(r.nperseg),
        noverlap=int(r.noverlap),
        taper=str(r.taper),
    )


def dynamic_from_jl(r: Any) -> DynamicStabilityResult:
    return DynamicStabilityResult(
        deviation_type=str(r.deviation_type),
        t=np_f64(r.t),
        tau=np_f64(r.tau),
        dev=np.array(r.dev, dtype=np.float64),
        window=int(r.window),
        tau0=float(r.tau0),
    )


def driftfit_from_jl(f: Any) -> DriftFit:
    return DriftFit(
        model=str(f.model),
        method=str(f.method),
        coef=np_f64(f.coef),
        stderr=np_f64(f.stderr),
        rate=float(f.rate),
        rate_stderr=float(f.rate_stderr),
        t=np_f64(f.t),
        y=np_f64(f.y),
        fit=np_f64(f.fit),
        rms=float(f.rms),
    )


def driftfit_to_jl(f: DriftFit) -> Any:
    """Python ``DriftFit`` → Julia (for ``detrend``)."""
    return jl.DriftFit(
        jl.Symbol(f.model),
        jl.Symbol(f.method),
        to_jl_f64(f.coef),
        to_jl_f64(f.stderr),
        float(f.rate),
        float(f.rate_stderr),
        to_jl_f64(f.t),
        to_jl_f64(f.y),
        to_jl_f64(f.fit),
        float(f.rms),
    )


def powerlaw_from_jl(f: Any) -> PowerLawFit:
    return PowerLawFit(
        alphas=np_int(f.alphas),
        h=np_f64(f.h),
        source=str(f.source),
        tau0=float(f.tau0),
        x=np_f64(f.x),
        y=np_f64(f.y),
        fit=np_f64(f.fit),
    )


def cross_spectral_from_jl(r: Any) -> CrossSpectralResult:
    return CrossSpectralResult(
        spectral_type=str(r.spectral_type),
        freq=np_f64(r.freq),
        psd=np_f64(r.psd),
        floor=np_f64(r.floor),
        psd_a=np_f64(r.psd_a),
        psd_b=np_f64(_field(r, "psd_b")),
        nseg=int(r.nseg),
        nperseg=int(r.nperseg),
        noverlap=int(r.noverlap),
        taper=str(r.taper),
    )


def cross_stability_from_jl(r: Any) -> CrossStabilityResult:
    return CrossStabilityResult(
        tau=np_f64(r.tau),
        covar=np_f64(r.covar),
        dev=np_f64(r.dev),
        uncertainty=np_f64(r.uncertainty),
        dev_a=np_f64(r.dev_a),
        dev_b=np_f64(_field(r, "dev_b")),
        neff=np_int(r.neff),
        tau0=float(r.tau0),
        n=int(r.n),
    )
