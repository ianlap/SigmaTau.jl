"""Power-law noise model `S_y(f) = sum(h_alpha * f^alpha)` fitting and evaluation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np

from ._clock_model import ClockModel, NoiseFit, _noise_model_to_jl
from ._convert import (
    np_f64,
    powerlaw_from_jl,
    resolve_m,
    result_to_jl,
    to_jl_data,
    to_jl_f64,
    to_jl_ints,
)
from ._julia import _map_errors, jl
from .types import FrequencyData, PhaseData, PowerLawFit, SpectralResult, StabilityResult

_jl_spectral = jl.seval(
    "(t, f, p, u, np, no, w) -> SpectralResult(Symbol(t), f, p, Symbol(u), np, no, Symbol(w))"
)


def _spectral_to_jl(spec: SpectralResult):
    return _jl_spectral(
        spec.spectral_type,
        to_jl_f64(spec.freq),
        to_jl_f64(spec.psd),
        spec.units,
        int(spec.nperseg),
        int(spec.noverlap),
        spec.taper,
    )


@_map_errors
def powerlaw_fit(
    data: PhaseData | FrequencyData | StabilityResult | SpectralResult | Sequence[float],
    second: Sequence[int] | Sequence[float] | None = None,
    *,
    deviation: str = "mhdev",
    quantity: str = "Sy",
    alphas: Sequence[int] = (2, 1, 0, -1, -2),
    f_carrier: float | None = None,
) -> PowerLawFit:
    """NNLS fit of `S_y(f) = sum(h_alpha * f^alpha)` to a record, `StabilityResult`,
    `SpectralResult`, or `(f, S)` points.
    """
    kwargs = {"alphas": to_jl_ints(alphas)}
    if isinstance(data, (PhaseData, FrequencyData)):
        args = (to_jl_data(data),) if second is None else (to_jl_data(data), resolve_m(second))
        return powerlaw_from_jl(
            jl.powerlaw_fit(*args, deviation=jl.Symbol(str(deviation)), **kwargs)
        )
    if isinstance(data, StabilityResult):
        return powerlaw_from_jl(jl.powerlaw_fit(result_to_jl(data), **kwargs))
    if f_carrier is not None:
        kwargs["f_carrier"] = float(f_carrier)
    if isinstance(data, SpectralResult):
        return powerlaw_from_jl(jl.powerlaw_fit(_spectral_to_jl(data), **kwargs))
    if second is None:
        raise TypeError("powerlaw_fit: pass a record, a result, or frequencies and values")
    return powerlaw_from_jl(
        jl.powerlaw_fit(
            to_jl_f64(data), to_jl_f64(second), quantity=jl.Symbol(str(quantity)), **kwargs
        )
    )


@_map_errors
def powerlaw_sigma(
    h: PowerLawFit | NoiseFit | ClockModel | Mapping[int | str, float],
    tau: Sequence[float] | float,
    *,
    deviation: str = "adev",
    tau0: float | None = None,
) -> np.ndarray | float:
    """Exact sampled-process `sigma(tau)` for `deviation` ∈ `"adev"`, `"mdev"`, `"hdev"`, `"mhdev"`
    at `tau` [s].
    `tau0` is inferred from `PowerLawFit`/`NoiseFit`/`ClockModel` and required for a raw mapping.
    """
    kwargs = {"deviation": jl.Symbol(str(deviation))}
    if tau0 is None and isinstance(h, PowerLawFit):
        tau0 = h.tau0
    if tau0 is not None:
        kwargs["tau0"] = float(tau0)
    elif not isinstance(h, (NoiseFit, ClockModel)):
        raise ValueError("powerlaw_sigma: pass `tau0`, the sample interval in seconds")
    taus = to_jl_f64(np.atleast_1d(tau))
    sigma = np_f64(jl.powerlaw_sigma(_noise_model_to_jl(h), taus, **kwargs))
    return float(sigma[0]) if np.ndim(tau) == 0 else sigma


@_map_errors
def powerlaw_psd(
    h: PowerLawFit | NoiseFit | ClockModel | Mapping[int | str, float],
    f: Sequence[float],
    *,
    quantity: str = "Sy",
    f_carrier: float | None = None,
) -> np.ndarray:
    """Evaluate power-law model `h` at frequencies `f` [Hz] as `quantity` (`"Sy"`, `"Sx"`, `"Sphi"`,
    `"L"`).
    `"Sphi"` and `"L"` require `f_carrier` [Hz].
    """
    kwargs = {"quantity": jl.Symbol(str(quantity))}
    if f_carrier is not None:
        kwargs["f_carrier"] = float(f_carrier)
    return np_f64(jl.powerlaw_psd(_noise_model_to_jl(h), to_jl_f64(f), **kwargs))


__all__ = ["powerlaw_fit", "powerlaw_sigma", "powerlaw_psd"]
