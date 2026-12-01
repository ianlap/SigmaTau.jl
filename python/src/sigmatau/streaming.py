"""O(1)-per-sample streaming stability accumulators (`StreamingStability`)."""

from __future__ import annotations

from collections.abc import Sequence

from ._convert import result_from_jl, to_jl_f64, to_jl_ints
from ._julia import _map_errors, jl
from .types import StabilityResult

_push = jl.seval("push!")
_append = jl.seval("append!")


class StreamingStability:
    """Online accumulator for `"adev"`, `"mdev"`, `"hdev"`, or `"mhdev"` at `tau0` [s] and
    `m_values`.
    `push`/`extend` take finite phase samples [s] (`ValueError` otherwise; `extend` keeps those
    before the bad one); `snapshot` returns the running `StabilityResult`.
    """

    @_map_errors
    def __init__(self, dev: str, tau0: float, m_values: Sequence[int]) -> None:
        self._jl = jl.StreamingStability(
            jl.Symbol(str(dev)), float(tau0), to_jl_ints(m_values, "an averaging factor")
        )

    @_map_errors
    def push(self, x: float) -> StreamingStability:
        """Append one finite phase sample `x` [s] and return `self`."""
        _push(self._jl, float(x))
        return self

    @_map_errors
    def extend(self, xs: Sequence[float]) -> StreamingStability:
        """Append finite phase samples `xs` [s] and return `self`."""
        _append(self._jl, to_jl_f64(xs))
        return self

    @_map_errors
    def snapshot(self) -> StabilityResult:
        """Current `StabilityResult` (without CI/EDF/noise type) for pushed samples."""
        return result_from_jl(jl.snapshot(self._jl))

    def __len__(self) -> int:
        return int(jl.nsamples(self._jl))

    def __repr__(self) -> str:
        return str(jl.repr(self._jl))


__all__ = ["StreamingStability"]
