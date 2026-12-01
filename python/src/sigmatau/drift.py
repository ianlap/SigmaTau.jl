"""Frequency drift models (`DRIFT_MODELS`) and estimators (`DRIFT_METHODS`)."""

from __future__ import annotations

from ._convert import driftfit_from_jl, to_jl_data
from ._julia import _map_errors, jl
from .types import DriftFit, FrequencyData, PhaseData

DRIFT_MODELS = tuple(str(m) for m in jl.seval("SigmaTau.DRIFT_MODELS"))
DRIFT_METHODS = tuple(str(m) for m in jl.seval("SigmaTau.DRIFT_METHODS"))


@_map_errors
def drift_fit(
    data: PhaseData | FrequencyData, *, model: str = "linear", method: str = "frequency_fit"
) -> DriftFit:
    """Fit frequency drift `model` (`"linear"`, `"quadratic"`, `"log"`, `"diffusion"`) ->
    `DriftFit`.
    Linear `method` ∈ `"frequency_fit"`, `"phase_fit"`, `"bisection"`, `"second_difference"`,
    `"four_point"`.
    """
    return driftfit_from_jl(
        jl.drift_fit(to_jl_data(data), model=jl.Symbol(str(model)), method=jl.Symbol(str(method)))
    )


__all__ = ["drift_fit", "DRIFT_MODELS", "DRIFT_METHODS"]
