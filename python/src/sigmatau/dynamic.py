"""Dynamic Allan and Hadamard deviations on sliding windows (`dadev`, `dhdev`)."""

from __future__ import annotations

from collections.abc import Sequence

from ._convert import as_int, dynamic_from_jl, resolve_m, to_jl_data
from ._julia import _map_errors, jl
from .grids import Octave, TauMode
from .types import DynamicStabilityResult, FrequencyData, PhaseData


@_map_errors
def _run(jlfn, data, m, *, window, step) -> DynamicStabilityResult:
    kwargs = {}
    if window is not None:
        kwargs["window"] = as_int(window, "window")
    if step is not None:
        kwargs["step"] = as_int(step, "step")
    return dynamic_from_jl(jlfn(to_jl_data(data), resolve_m(m), **kwargs))


def dadev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    window: int | None = None,
    step: int | None = None,
) -> DynamicStabilityResult:
    """Dynamic Allan deviation `sigma_y(t, tau)` on sliding windows of `window` samples (stride
    `step`).
    Requires gap-free `data`; `TauMode` resolves against `window`.
    """
    return _run(jl.dadev, data, m, window=window, step=step)


def dhdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    window: int | None = None,
    step: int | None = None,
) -> DynamicStabilityResult:
    """Dynamic Hadamard deviation `Hsigma_y(t, tau)` on sliding windows (drift-insensitive,
    gap-free).
    """
    return _run(jl.dhdev, data, m, window=window, step=step)


__all__ = ["dadev", "dhdev"]
