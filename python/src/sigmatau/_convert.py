"""Eager copying conversions across the Python <-> Julia boundary."""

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

_NOISE_ALPHA = {"WPM": 2, "FPM": 1, "WFM": 0, "FFM": -1, "RWFM": -2, "FWFM": -3, "RRFM": -4}
_OLD_NOISE_ALPHA = {"WHPM": 2, "FLPM": 1, "WHFM": 0, "FLFM": -1}  # legacy aliases
_field = jl.seval("(r, s) -> getfield(r, Symbol(s))")  # juliacall reads trailing `_b` as `!`


def to_jl_f64(arr: object) -> Any:
    return juliacall.convert(VecF64, np.ascontiguousarray(arr, dtype=np.float64))


def to_jl_char(ch: str) -> Any:
    if not isinstance(ch, str) or len(ch) != 1:
        raise ValueError(f"expected one character, got {ch!r}")
    return juliacall.convert(Char, ch)


def as_int(value: object, name: str) -> int:
    try:
        return operator.index(value)
    except TypeError:
        raise TypeError(f"{name} must be an integer, got {value!r}") from None


def to_jl_ints(ms: object, name: str = "each value") -> Any:
    return juliacall.convert(VecInt, [as_int(m, name) for m in ms])


def to_jl_syms(names: object) -> Any:
    return _to_syms(juliacall.convert(VecStr, [str(s) for s in names]))


def noise_alpha(key: object) -> int:
    if not isinstance(key, str):
        return as_int(key, "a power-law exponent α")
    alpha = _NOISE_ALPHA.get(key, _OLD_NOISE_ALPHA.get(key))
    if alpha is None:
        raise ValueError(
            f"unknown noise type {key!r}; use an integer α or one of {', '.join(_NOISE_ALPHA)}"
        )
    return alpha


def to_jl_dict_int_f64(mapping: Mapping) -> Any:
    if not isinstance(mapping, Mapping):
        raise TypeError(
            f"expected a mapping from α or a noise type to its level, got {type(mapping).__name__}"
        )
    return juliacall.convert(DictIntF64, {noise_alpha(k): float(v) for k, v in mapping.items()})


def powerlaw_to_jl(h: PowerLawFit | dict) -> Any:
    if isinstance(h, PowerLawFit):
        return to_jl_dict_int_f64(dict(zip(h.alphas.tolist(), h.h.tolist(), strict=True)))
    return to_jl_dict_int_f64(h)


def powerlawfit_to_jl(fit: PowerLawFit) -> Any:
    return jl.PowerLawFit(
        to_jl_ints(fit.alphas),
        to_jl_f64(fit.h),
        jl.Symbol(fit.source),
        float(fit.tau0),
        to_jl_f64(fit.x),
        to_jl_f64(fit.y),
        to_jl_f64(fit.fit),
    )


def resolve_m(m: TauMode | object) -> Any:
    """Convert `TauMode` or integer sequence `m` (>= 1) to Julia `TauMode` or `Vector{Int}`."""
    if isinstance(m, TauMode):
        return _JL_TAUMODE[m]
    ms = [as_int(k, "an averaging factor (a count of samples, τ/τ₀)") for k in m]
    if any(k < 1 for k in ms):
        raise ValueError(f"averaging factors must be ≥ 1, got {min(ms)}")
    return to_jl_ints(ms)


def reject_frequency_record(data: Any, name: str) -> None:
    if isinstance(data, FrequencyData):
        raise TypeError(f"{name}: the record must be PhaseData, as `data.to_phase()` gives")


def to_jl_data(data: PhaseData | FrequencyData) -> Any:
    start = float("nan") if data.start is None else float(data.start)
    if isinstance(data, PhaseData):
        return jl.PhaseData(to_jl_f64(data.x), data.tau0, source=data.source, start=start)
    if isinstance(data, FrequencyData):
        return jl.FrequencyData(to_jl_f64(data.y), data.tau0, source=data.source, start=start)
    raise TypeError(f"expected PhaseData or FrequencyData, got {type(data).__name__}")


def result_to_jl(res: StabilityResult) -> Any:
    return _make_result(
        res.deviation_type,
        to_jl_f64(res.tau),
        to_jl_f64(res.dev),
        to_jl_syms(res.noise_type),
        to_jl_f64(res.ci_lower),
        to_jl_f64(res.ci_upper),
        to_jl_f64(res.edf),
        to_jl_ints(res.neff),
        float(res.tau0),
        int(res.n),
        float("nan") if res.confidence is None else float(res.confidence),
    )


def suite_to_jl(suite: StabilitySuite) -> Any:
    results = juliacall.convert(VecResult, [result_to_jl(r) for r in suite.results])
    confidence = float("nan") if suite.confidence is None else float(suite.confidence)
    return jl.StabilitySuite(
        results,
        jl.Symbol(suite.data_kind),
        float(suite.tau0),
        int(suite.n),
        confidence,
        jl.Symbol(suite.tau_mode),
    )


def np_f64(vec: Any) -> np.ndarray:
    return np.array(vec, dtype=np.float64)


def np_int(vec: Any) -> np.ndarray:
    return np.array(vec, dtype=np.int64)


def np_syms(vec: Any) -> np.ndarray:
    return np.array([str(s) for s in vec], dtype=object)


def data_from_jl(rec: Any) -> PhaseData | FrequencyData:
    start = None if math.isnan(float(rec.start)) else float(rec.start)
    if jl.isa(rec, jl.PhaseData):
        return PhaseData(np_f64(rec.x), float(rec.tau0), source=str(rec.source), start=start)
    return FrequencyData(np_f64(rec.y), float(rec.tau0), source=str(rec.source), start=start)


def _confidence(conf: Any) -> float | None:
    val = float(conf)
    return None if np.isnan(val) else val


def result_from_jl(res: Any) -> StabilityResult:
    return StabilityResult(
        deviation_type=str(res.deviation_type),
        tau=np_f64(res.tau),
        dev=np_f64(res.dev),
        noise_type=np_syms(res.noise_type),
        ci_lower=np_f64(jl.ci_lower(res)),
        ci_upper=np_f64(jl.ci_upper(res)),
        edf=np_f64(res.edf),
        neff=np_int(res.neff),
        tau0=float(res.tau0),
        n=int(res.n),
        confidence=_confidence(res.confidence),
    )


def hat_from_jl(hat: Any) -> HatResult:
    return HatResult(
        clocks=tuple(result_from_jl(r) for r in hat.clocks),
        names=tuple(str(n) for n in hat.names),
        method=str(hat.method),
    )


def suite_from_jl(suite: Any) -> StabilitySuite:
    return StabilitySuite(
        results=tuple(result_from_jl(r) for r in suite.results),
        data_kind=str(suite.data_kind),
        tau0=float(suite.tau0),
        n=int(suite.n),
        confidence=_confidence(suite.confidence),
        tau_mode=str(suite.tau_mode),
    )


def spectral_from_jl(res: Any) -> SpectralResult:
    return SpectralResult(
        spectral_type=str(res.spectral_type),
        freq=np_f64(res.freq),
        psd=np_f64(res.psd),
        units=str(res.units),
        nperseg=int(res.nperseg),
        noverlap=int(res.noverlap),
        taper=str(res.taper),
    )


def dynamic_from_jl(res: Any) -> DynamicStabilityResult:
    return DynamicStabilityResult(
        deviation_type=str(res.deviation_type),
        t=np_f64(res.t),
        tau=np_f64(res.tau),
        dev=np.array(res.dev, dtype=np.float64),
        window=int(res.window),
        tau0=float(res.tau0),
    )


def driftfit_from_jl(fit: Any) -> DriftFit:
    return DriftFit(
        model=str(fit.model),
        method=str(fit.method),
        coef=np_f64(fit.coef),
        stderr=np_f64(fit.stderr),
        rate=float(fit.rate),
        rate_stderr=float(fit.rate_stderr),
        t=np_f64(fit.t),
        y=np_f64(fit.y),
        fit=np_f64(fit.fit),
        rms=float(fit.rms),
    )


def driftfit_to_jl(fit: DriftFit) -> Any:
    return jl.DriftFit(
        jl.Symbol(fit.model),
        jl.Symbol(fit.method),
        to_jl_f64(fit.coef),
        to_jl_f64(fit.stderr),
        float(fit.rate),
        float(fit.rate_stderr),
        to_jl_f64(fit.t),
        to_jl_f64(fit.y),
        to_jl_f64(fit.fit),
        float(fit.rms),
    )


def powerlaw_from_jl(fit: Any) -> PowerLawFit:
    return PowerLawFit(
        alphas=np_int(fit.alphas),
        h=np_f64(fit.h),
        source=str(fit.source),
        tau0=float(fit.tau0),
        x=np_f64(fit.x),
        y=np_f64(fit.y),
        fit=np_f64(fit.fit),
    )


def cross_spectral_from_jl(res: Any) -> CrossSpectralResult:
    return CrossSpectralResult(
        spectral_type=str(res.spectral_type),
        freq=np_f64(res.freq),
        psd=np_f64(res.psd),
        floor=np_f64(res.floor),
        psd_a=np_f64(res.psd_a),
        psd_b=np_f64(_field(res, "psd_b")),
        nseg=int(res.nseg),
        nperseg=int(res.nperseg),
        noverlap=int(res.noverlap),
        taper=str(res.taper),
    )


def cross_stability_from_jl(res: Any) -> CrossStabilityResult:
    return CrossStabilityResult(
        tau=np_f64(res.tau),
        covar=np_f64(res.covar),
        dev=np_f64(res.dev),
        uncertainty=np_f64(res.uncertainty),
        dev_a=np_f64(res.dev_a),
        dev_b=np_f64(_field(res, "dev_b")),
        neff=np_int(res.neff),
        tau0=float(res.tau0),
        n=int(res.n),
    )
