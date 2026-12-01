"""ITU-T wander masks (`TELECOM_MASKS`, `telecom_mask`, `mask_check`)."""

from __future__ import annotations

from collections.abc import Sequence
from typing import NamedTuple

import numpy as np

from ._convert import np_f64, result_to_jl, to_jl_f64
from ._julia import _map_errors, jl
from .types import StabilityResult

TELECOM_MASKS = tuple(str(m) for m in jl.TELECOM_MASKS)


class MaskCheck(NamedTuple):
    """Comparison of an MTIE/TDEV `StabilityResult` against an ITU-T wander mask."""

    mask: str         # mask name in TELECOM_MASKS
    tau: np.ndarray   # observation intervals [s]
    limit: np.ndarray  # mask limit [s] (NaN outside mask range)
    passed: bool      # True if all finite in-range points <= limit
    margin: float     # min(limit / dev); > 1 passes, NaN if no points in range


@_map_errors
def telecom_mask(mask: str, stat: str, tau: float | Sequence[float]) -> float | np.ndarray:
    """Limit [s] of `mask` (`TELECOM_MASKS`) for `stat` (`"mtie"` or `"tdev"`) at `tau` [s] (`NaN`
    out of range).
    """
    if np.ndim(tau) == 0:
        return float(jl.telecom_mask(jl.Symbol(mask), jl.Symbol(stat), float(tau)))
    return np_f64(jl.telecom_mask(jl.Symbol(mask), jl.Symbol(stat), to_jl_f64(tau)))


@_map_errors
def mask_check(r: StabilityResult, mask: str) -> MaskCheck:
    """Check an MTIE or TDEV `StabilityResult` against ITU-T `mask` -> `MaskCheck`."""
    chk = jl.mask_check(result_to_jl(r), jl.Symbol(mask))
    passed = bool(getattr(chk, "pass"))  # `pass` is a Python keyword
    return MaskCheck(str(chk.mask), np_f64(chk.tau), np_f64(chk.limit), passed, float(chk.margin))


__all__ = ["TELECOM_MASKS", "MaskCheck", "telecom_mask", "mask_check"]
