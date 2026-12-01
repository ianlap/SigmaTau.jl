"""Two-channel cross-spectrum and cross Allan variance estimators."""

from __future__ import annotations

from collections.abc import Sequence

from ._convert import cross_spectral_from_jl, cross_stability_from_jl, resolve_m, to_jl_data
from ._julia import _map_errors, jl
from .grids import Octave, TauMode
from .spectral import _welch_kwargs
from .types import CrossSpectralResult, CrossStabilityResult, FrequencyData, PhaseData


@_map_errors
def cross_psd_y(
    a: PhaseData | FrequencyData,
    b: PhaseData | FrequencyData,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    taper: str = "hann",
) -> CrossSpectralResult:
    """Real part of Welch fractional-frequency cross-PSD `Re(S_y,ab(f))` [1/Hz] (gap-free, equal
    length/tau0).
    """
    return cross_spectral_from_jl(
        jl.cross_psd_y(to_jl_data(a), to_jl_data(b), **_welch_kwargs(nperseg, noverlap, taper))
    )


@_map_errors
def cross_psd_x(
    a: PhaseData | FrequencyData,
    b: PhaseData | FrequencyData,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    taper: str = "hann",
) -> CrossSpectralResult:
    """Real part of Welch phase cross-PSD `Re(S_x,ab(f))` [s^2/Hz] (`NaN` at DC; gap-free, equal
    length/tau0).
    """
    return cross_spectral_from_jl(
        jl.cross_psd_x(to_jl_data(a), to_jl_data(b), **_welch_kwargs(nperseg, noverlap, taper))
    )


@_map_errors
def cross_adev(
    a: PhaseData | FrequencyData,
    b: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
) -> CrossStabilityResult:
    """Cross Allan variance (Groslambert covariance) of simultaneous records `a`, `b` (gap-free) ->
    `CrossStabilityResult`.
    """
    return cross_stability_from_jl(jl.cross_adev(to_jl_data(a), to_jl_data(b), resolve_m(m)))


__all__ = ["cross_psd_y", "cross_psd_x", "cross_adev"]
