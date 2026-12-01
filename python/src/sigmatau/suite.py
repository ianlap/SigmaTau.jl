"""Multi-estimator suites (`stability`) and multi-clock separation (`ncornered_hat`, `groslambert`).
"""

from __future__ import annotations

from collections.abc import Sequence

from ._convert import (
    hat_from_jl,
    resolve_m,
    result_to_jl,
    suite_from_jl,
    to_jl_data,
    to_jl_syms,
)
from ._julia import VecStr, _map_errors, jl
from .deviations import DEFAULT_CONFIDENCE, _bias, _noise
from .grids import Octave, TauMode
from .types import (
    FrequencyData,
    HatResult,
    PhaseData,
    PowerLawFit,
    StabilityResult,
    StabilitySuite,
)

DEFAULT_DEVIATIONS = tuple(str(s) for s in jl.DEFAULT_DEVIATIONS)

_new_result_matrix = jl.seval("n -> Matrix{StabilityResult}(undef, n, n)")
_new_data_matrix = jl.seval("n -> Matrix{AbstractTimingData}(undef, n, n)")
_assign_result = jl.seval("(M, r, i, j) -> (M[i, j] = r; nothing)")


def _names(names):
    return {} if names is None else {"names": VecStr([str(n) for n in names])}


def _fill_matrix(new, convert, matrix, name):
    n = len(matrix)
    jl_matrix = new(n)
    for i, row in enumerate(matrix):
        if len(row) != n:
            raise ValueError(
                f"{name}: pairwise matrix must be square, got a {n}-row matrix "
                f"with a length-{len(row)} row"
            )
        for j, entry in enumerate(row):
            if entry is not None:
                _assign_result(jl_matrix, convert(entry), i + 1, j + 1)
    return jl_matrix


@_map_errors
def stability(
    data: PhaseData | FrequencyData,
    *,
    devs: str | Sequence[str] = DEFAULT_DEVIATIONS,
    m: TauMode | Sequence[int] = Octave,
    ci: bool = True,
    confidence: float = DEFAULT_CONFIDENCE,
    correct_bias: bool | str = True,
    remove_drift: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
) -> StabilitySuite:
    """Run multiple static estimators `devs` on `data` over `m` -> `StabilitySuite`."""
    return suite_from_jl(
        jl.stability(
            to_jl_data(data),
            devs=to_jl_syms([devs] if isinstance(devs, str) else devs),
            m=resolve_m(m),
            ci=bool(ci),
            confidence=float(confidence),
            correct_bias=_bias(correct_bias),
            remove_drift=bool(remove_drift),
            noise=_noise(noise),
        )
    )


@_map_errors
def ncornered_hat(
    *results: StabilityResult | Sequence[Sequence[StabilityResult | None]],
    names: Sequence[str] | None = None,
) -> HatResult:
    """N-cornered hat (`N >= 3`) from `(r_ab, r_bc, r_ca)` or a square pairwise matrix ->
    `HatResult`.
    Negative variance estimates become `NaN` in `dev`.
    """
    kwargs = _names(names)
    if len(results) == 3:
        return hat_from_jl(jl.ncornered_hat(*(result_to_jl(r) for r in results), **kwargs))
    if len(results) == 1:
        jl_matrix = _fill_matrix(_new_result_matrix, result_to_jl, results[0], "ncornered_hat")
        return hat_from_jl(jl.ncornered_hat(jl_matrix, **kwargs))
    raise TypeError(
        "ncornered_hat: pass three pairwise results (r_ab, r_bc, r_ca) "
        "or one square matrix of results"
    )


@_map_errors
def groslambert(
    *records: PhaseData | FrequencyData | Sequence[Sequence[PhaseData | FrequencyData | None]],
    m: TauMode | Sequence[int] = Octave,
    confidence: float = DEFAULT_CONFIDENCE,
    interval: str = "chi2",
    weighted: bool = False,
    names: Sequence[str] | None = None,
) -> HatResult:
    """Groslambert covariance ADEV for `N >= 3` clocks from `(x_ab, x_bc, x_ca)` or a square matrix
    -> `HatResult`.
    `interval` ∈ `"chi2"`, `"klts"` (3 clocks); `weighted=True` uses inverse-variance weights for `N
    >= 4`.
    """
    kwargs = {
        "confidence": float(confidence),
        "interval": jl.Symbol(interval),
        "weighted": bool(weighted),
        **_names(names),
    }
    if len(records) == 3:
        separated = jl.groslambert(*(to_jl_data(r) for r in records), resolve_m(m), **kwargs)
        return hat_from_jl(separated)
    if len(records) == 1:
        jl_matrix = _fill_matrix(_new_data_matrix, to_jl_data, records[0], "groslambert")
        return hat_from_jl(jl.groslambert(jl_matrix, resolve_m(m), **kwargs))
    raise TypeError(
        "groslambert: pass three difference records (x_ab, x_bc, x_ca) "
        "or one square matrix of records"
    )


__all__ = ["stability", "DEFAULT_DEVIATIONS", "ncornered_hat", "groslambert"]
