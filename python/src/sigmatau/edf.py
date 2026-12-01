"""Equivalent degrees of freedom, χ² confidence intervals, and total/dead-time bias functions."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from ._convert import as_int, np_f64, to_jl_f64, to_jl_ints, to_jl_syms
from ._julia import _map_errors, jl


@_map_errors
def calculate_edf(
    method: str,
    devs: Sequence[float],
    noises: Sequence[str],
    m_values: Sequence[int],
    taus: Sequence[float],
    n: int,
    t: float,
) -> np.ndarray:
    """Equivalent degrees of freedom `nu` for estimator `method` on an `n`-sample record of duration
    `t` [s].
    """
    return np_f64(
        jl.calculate_edf(
            jl.Symbol(str(method)),
            to_jl_f64(devs),
            to_jl_syms(noises),
            to_jl_ints(m_values, "an averaging factor"),
            to_jl_f64(taus),
            as_int(n, "n"),
            float(t),
        )
    )


@_map_errors
def confidence_intervals(
    devs: Sequence[float],
    edfs: Sequence[float],
    confidence: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Two-sided χ² confidence bounds `(lower, upper)` at level `confidence` (`NaN` where `dev`
    non-finite or `edf <= 0`).
    """
    res = jl.confidence_intervals(to_jl_f64(devs), to_jl_f64(edfs), float(confidence))
    return np_f64(jl.getindex(res, 1)), np_f64(jl.getindex(res, 2))


@_map_errors
def bias_correction(
    noises: Sequence[str],
    var_type: str,
    m_values: Sequence[int],
    n: int,
    *,
    published: bool = False,
) -> np.ndarray:
    """Variance bias factor `B = E[total] / E[parent]` for `var_type` (`"totvar"`, `"mtot"`,
    `"htot"`, `"mhtot"`).
    """
    return np_f64(
        jl.bias_correction(
            to_jl_syms(noises),
            jl.Symbol(str(var_type)),
            to_jl_ints(m_values, "an averaging factor"),
            as_int(n, "n"),
            published=bool(published),
        )
    )


def _mu(mu: float | str):
    return jl.Symbol(mu) if isinstance(mu, str) else float(mu)


def _count(n: float) -> int | float:
    return float(n) if isinstance(n, (float, np.floating)) else as_int(n, "n")


@_map_errors
def bias_b1(n: float, r: float, mu: float | str) -> float:
    """Barnes bias function `B1(n, r, mu)`: expected `n`-sample variance / 2-sample variance (`n >=
    2` or `inf`).
    """
    return float(jl.bias_b1(_count(n), float(r), _mu(mu)))


@_map_errors
def bias_b2(r: float, mu: float | str) -> float:
    """Barnes bias function `B2(r, mu)`: dead-time 2-sample variance / zero-dead-time AVAR (`r =
    T/tau >= 0`).
    """
    return float(jl.bias_b2(float(r), _mu(mu)))


@_map_errors
def bias_b3(n: int, m: int, r: float, mu: float | str) -> float:
    """Barnes-Allan bias function `B3(n, m, r, mu)`: distributed vs. lumped dead time over `m`
    readings.
    """
    return float(jl.bias_b3(as_int(n, "n"), as_int(m, "m"), float(r), _mu(mu)))


__all__ = [
    "calculate_edf",
    "confidence_intervals",
    "bias_correction",
    "bias_b1",
    "bias_b2",
    "bias_b3",
]
