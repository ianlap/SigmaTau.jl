"""Power-law noise identification (`identify_noise`, `noise_id_nnls`) and synthesis (`noise_gen`).
"""

from __future__ import annotations

import operator
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from ._convert import (
    as_int,
    data_from_jl,
    np_f64,
    np_syms,
    resolve_m,
    to_jl_data,
    to_jl_dict_int_f64,
    to_jl_f64,
    to_jl_ints,
)
from ._julia import _map_errors, jl
from .grids import TauMode
from .types import FrequencyData, PhaseData

_xoshiro = jl.seval("Random.Xoshiro")


def _seeded(seed: object) -> Any:
    if isinstance(seed, bool) or not hasattr(seed, "__index__"):
        raise TypeError("rng: pass an integer seed or None; sigmatau draws from Julia's RNG")
    return _xoshiro(operator.index(seed))


@_map_errors
def identify_noise(
    x: PhaseData | FrequencyData | Sequence[float],
    m_values: TauMode | Sequence[int],
    *,
    dmin: int = 0,
    dmax: int = 2,
    remove_drift: bool = True,
    b1_length: str = "averaged",
    b1: bool = True,
) -> np.ndarray:
    """Dominant power-law noise label at each `m` (`"WPM"`..`"RWFM"`, plus `"FWFM"`/`"RRFM"` for
    `dmax=3`).
    Uses lag-1 ACF for `N // m >= 30` and `B1`/`R(n)` below.
    """
    return np_syms(
        jl.identify_noise(
            to_jl_data(x) if isinstance(x, (PhaseData, FrequencyData)) else to_jl_f64(x),
            resolve_m(m_values),
            dmin=as_int(dmin, "dmin"),
            dmax=as_int(dmax, "dmax"),
            remove_drift=bool(remove_drift),
            b1_length=jl.Symbol(str(b1_length)),
            b1=bool(b1),
        )
    )


@_map_errors
def noise_id_nnls(
    data: PhaseData | FrequencyData,
    m_values: Sequence[int] | None = None,
    *,
    deviation: str = "mhdev",
    alphas: Sequence[int] | None = None,
    weights: str | Sequence[float] = "edf",
) -> dict:
    """NNLS decomposition of `sigma^2(tau) ~ sum(a_i * (tau/tau0)^mu(alpha_i))` over `deviation` ∈
    `"mdev"`, `"mhdev"`, `"hdev"`, `"mhtotdev"`.
    Returns dict(`deviation`, `tau`, `var`, `fit`, `alphas`, `noise_types`, `amplitudes`,
    `contributions`, `dominant`, `residual`, `weights`).
    """
    kwargs = {
        "deviation": jl.Symbol(str(deviation)),
        "weights": jl.Symbol(weights) if isinstance(weights, str) else to_jl_f64(weights),
    }
    if alphas is not None:
        kwargs["alphas"] = to_jl_ints(alphas, "an exponent α")
    args = (to_jl_data(data),)
    if m_values is not None:
        args += (to_jl_ints(m_values, "an averaging factor"),)
    res = jl.noise_id_nnls(*args, **kwargs)
    return {
        "deviation": str(res.deviation),
        "tau": np_f64(res.tau),
        "var": np_f64(res.var),
        "fit": np_f64(res.fit),
        "alphas": np.array(res.alphas, dtype=np.int64),
        "noise_types": np_syms(res.noise_types),
        "amplitudes": np_f64(res.amplitudes),
        "contributions": np.array(res.contributions, dtype=np.float64),
        "dominant": np_syms(res.dominant),
        "residual": float(res.residual),
        "weights": np_f64(res.weights),
    }


@_map_errors
def noise_gen(
    kind: type,
    n: int,
    tau0: float = 1.0,
    *,
    sigma1: Mapping[int | str, float] | None = None,
    h: Mapping[int | str, float] | None = None,
    rng: int | None = None,
) -> PhaseData | FrequencyData:
    """Synthesize `n` power-law clock noise samples at `tau0` [s] via Kasdin-Walter filtering ->
    `PhaseData | FrequencyData`.
    Pass either `sigma1` (exact `sigma_y(tau0)`) or `h` (PSD coefficients), keyed by `alpha` or
    noise label.
    """
    if kind is PhaseData:
        jl_kind = jl.PhaseData
    elif kind is FrequencyData:
        jl_kind = jl.FrequencyData
    else:
        raise TypeError(f"noise_gen: kind must be PhaseData or FrequencyData, got {kind!r}")

    kwargs = {}
    if sigma1 is not None:
        kwargs["sigma1"] = to_jl_dict_int_f64(sigma1)
    if h is not None:
        kwargs["h"] = to_jl_dict_int_f64(h)
    if rng is not None:
        kwargs["rng"] = _seeded(rng)
    return data_from_jl(jl.noise_gen(jl_kind, as_int(n, "n"), float(tau0), **kwargs))


__all__ = ["identify_noise", "noise_id_nnls", "noise_gen"]
