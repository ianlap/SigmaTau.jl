"""One-sided Welch PSD estimators (`psd_y`, `psd_x`, `ssb_phase_noise`), jitter, and
spectrum-to-sigma.
"""

from __future__ import annotations

from collections.abc import Sequence

from ._convert import as_int, np_f64, spectral_from_jl, to_jl_data, to_jl_f64
from ._julia import _map_errors, jl
from .types import FrequencyData, PhaseData, SpectralResult


def _welch_kwargs(nperseg: int | None, noverlap: int | None, taper: str) -> dict:
    kwargs = {"taper": jl.Symbol(str(taper))}
    if nperseg is not None:
        kwargs["nperseg"] = as_int(nperseg, "nperseg")
    if noverlap is not None:
        kwargs["noverlap"] = as_int(noverlap, "noverlap")
    return kwargs


@_map_errors
def psd_y(
    data: PhaseData | FrequencyData,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    taper: str = "hann",
) -> SpectralResult:
    """One-sided Welch PSD of fractional frequency `S_y(f)` [1/Hz] (any `NaN` gap makes the spectrum
    `NaN`).
    """
    return spectral_from_jl(jl.psd_y(to_jl_data(data), **_welch_kwargs(nperseg, noverlap, taper)))


@_map_errors
def psd_x(
    data: PhaseData | FrequencyData,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    taper: str = "hann",
) -> SpectralResult:
    """One-sided Welch PSD of time fluctuations `S_x(f)` [s^2/Hz] (`NaN` at DC; gap-free)."""
    return spectral_from_jl(jl.psd_x(to_jl_data(data), **_welch_kwargs(nperseg, noverlap, taper)))


@_map_errors
def ssb_phase_noise(
    data: PhaseData | FrequencyData,
    *,
    f_carrier: float,
    nperseg: int | None = None,
    noverlap: int | None = None,
    taper: str = "hann",
) -> SpectralResult:
    """Single-sideband phase noise `L(f)` [dBc/Hz] at carrier `f_carrier` [Hz] (DC bin omitted)."""
    kwargs = _welch_kwargs(nperseg, noverlap, taper)
    kwargs["f_carrier"] = float(f_carrier)
    return spectral_from_jl(jl.ssb_phase_noise(to_jl_data(data), **kwargs))


@_map_errors
def integrated_jitter(
    spectrum: SpectralResult | Sequence[float],
    S: Sequence[float] | None = None,
    *,
    f_carrier: float,
    quantity: str = "L",
    band: tuple[float, float] | None = None,
) -> dict:
    """Integrate phase spectrum over `band` [Hz] -> dict(`phase` [rad], `time` [s], `residual_fm`
    [Hz]).
    """
    kwargs = {"f_carrier": float(f_carrier)}
    if band is not None:
        kwargs["band"] = to_jl_f64(band)
    if isinstance(spectrum, SpectralResult):
        jl_spec = jl.SpectralResult(
            jl.Symbol(spectrum.spectral_type),
            to_jl_f64(spectrum.freq),
            to_jl_f64(spectrum.psd),
            jl.Symbol(spectrum.units),
            int(spectrum.nperseg),
            int(spectrum.noverlap),
            jl.Symbol(spectrum.taper),
        )
        res = jl.integrated_jitter(jl_spec, **kwargs)
    else:
        kwargs["quantity"] = jl.Symbol(str(quantity))
        res = jl.integrated_jitter(to_jl_f64(spectrum), to_jl_f64(S), **kwargs)
    return {
        "phase": float(res.phase),
        "time": float(res.time),
        "residual_fm": float(res.residual_fm),
    }


@_map_errors
def spectrum_sigma(
    f: Sequence[float],
    S: Sequence[float],
    tau: Sequence[float],
    *,
    quantity: str = "L",
    f_carrier: float | None = None,
    deviation: str = "adev",
    band: tuple[float, float] | None = None,
) -> dict:
    """Convert tabulated spectrum `(f, S)` to `deviation` at `tau` [s] -> dict(`dev`, `below`,
    `above`, `band`).
    `quantity` ∈ `"L"`, `"Sphi"`, `"Sx"`, `"Sy"` (`"L"`/`"Sphi"` require `f_carrier` [Hz]).
    """
    kwargs = {"quantity": jl.Symbol(str(quantity)), "deviation": jl.Symbol(str(deviation))}
    if f_carrier is not None:
        kwargs["f_carrier"] = float(f_carrier)
    if band is not None:
        kwargs["band"] = to_jl_f64(band)
    res = jl.spectrum_sigma(to_jl_f64(f), to_jl_f64(S), to_jl_f64(tau), **kwargs)
    return {
        "dev": np_f64(res.dev),
        "below": np_f64(res.below),
        "above": np_f64(res.above),
        "band": tuple(float(v) for v in res.band),
    }


__all__ = ["psd_y", "psd_x", "ssb_phase_noise", "integrated_jitter", "spectrum_sigma"]
