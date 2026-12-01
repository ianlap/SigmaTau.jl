"""Empirical and analytical clock holdover time-error estimation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from ._clock_model import ClockModel, NoiseFit, _noise_model_to_jl
from ._convert import as_int, np_f64, np_int, reject_frequency_record, to_jl_data, to_jl_f64
from ._julia import _map_errors, jl
from .types import PhaseData, PowerLawFit


@dataclass(frozen=True)
class HoldoverResult:
    """Empirical holdover error statistics [s] per holdover time `tau` [s]."""

    tau: np.ndarray      # holdover times [s]
    rms: np.ndarray      # RMS time error [s]
    quantile: np.ndarray  # |error| quantile at `confidence` [s]
    worst: np.ndarray    # max |error| [s]
    mean: np.ndarray     # mean signed error [s]
    n: np.ndarray        # trial count per tau
    claimed: np.ndarray  # Kalman predicted RMS error [s] (empty for LSQ)
    train: float         # fixed training window [s], NaN if grow > 0
    grow: int            # training window multiple of tau (0 if fixed)
    drift: bool          # parabola fit
    anchor: bool         # anchor at last training sample
    confidence: float    # quantile level
    limit: float         # error limit [s], NaN if none
    time_to_limit: float  # holdover time [s] where quantile reaches limit


@dataclass(frozen=True)
class HoldoverPrediction:
    """Analytical power-law holdover prediction: `sigma` [s], `quantile` [s], and variance `budget`
    [s^2].
    """

    tau: np.ndarray      # holdover times [s]
    sigma: np.ndarray    # predicted error std [s]
    quantile: np.ndarray  # Gaussian |error| quantile [s]
    alphas: np.ndarray   # noise exponents alpha, descending
    budget: np.ndarray   # variance budget (n_tau, n_alpha) [s^2]
    train: float         # fixed training window [s], NaN if grow > 0
    grow: int            # training window multiple of tau (0 if fixed)
    drift: bool          # parabola fit
    anchor: bool         # anchor at last training sample
    confidence: float    # quantile level
    limit: float         # error limit [s], NaN if none
    time_to_limit: float  # holdover time [s] where quantile reaches limit


@_map_errors
def holdover(
    data: PhaseData | PowerLawFit | NoiseFit | ClockModel | Mapping[int | str, float],
    model: ClockModel | None = None,
    *,
    train: float | None = None,
    grow: int | None = None,
    tau: Sequence[float] | None = None,
    tau0: float | None = None,
    drift: bool = False,
    anchor: bool = True,
    limit: float | None = None,
    confidence: float = 0.95,
) -> HoldoverResult | HoldoverPrediction:
    """Empirical holdover on `PhaseData` (sliding LSQ or Kalman with `model`) -> `HoldoverResult`,
    or analytical prediction from a `PowerLawFit`/`NoiseFit`/`ClockModel`/mapping ->
    `HoldoverPrediction`.
    """
    reject_frequency_record(data, "holdover")
    kw: dict[str, Any] = {"confidence": float(confidence)}
    if model is None:
        kw |= {"drift": bool(drift), "anchor": bool(anchor)}
    elif grow is not None or drift or not anchor:
        raise ValueError("holdover: `grow`, `drift` and `anchor` do not apply with a ClockModel")
    if train is not None:
        kw["train"] = float(train)
    if grow is not None:
        kw["grow"] = as_int(grow, "grow")
    if tau is not None:
        kw["tau"] = to_jl_f64(tau)
    if limit is not None:
        kw["limit"] = float(limit)

    if isinstance(data, PhaseData):
        record = to_jl_data(data)
        res = jl.holdover(record, **kw) if model is None else jl.holdover(record, model._jl(), **kw)
        return HoldoverResult(
            tau=np_f64(res.tau),
            rms=np_f64(res.rms),
            quantile=np_f64(res.quantile),
            worst=np_f64(res.worst),
            mean=np_f64(res.mean),
            n=np_int(res.n),
            claimed=np_f64(res.claimed),
            train=float(res.train),
            grow=int(res.grow),
            drift=bool(res.drift),
            anchor=bool(res.anchor),
            confidence=float(res.confidence),
            limit=float(res.limit),
            time_to_limit=float(res.time_to_limit),
        )

    if train is None and grow is None:
        raise ValueError("holdover: a noise model needs `train`, the stretch in seconds, or `grow`")
    if tau0 is None:
        tau0 = getattr(data, "tau0", None)
    if tau0 is not None:
        kw["tau0"] = float(tau0)
    res = jl.holdover(_noise_model_to_jl(data), **kw)
    return HoldoverPrediction(
        tau=np_f64(res.tau),
        sigma=np_f64(res.sigma),
        quantile=np_f64(res.quantile),
        alphas=np_int(res.alphas),
        budget=np_f64(res.budget),
        train=float(res.train),
        grow=int(res.grow),
        drift=bool(res.drift),
        anchor=bool(res.anchor),
        confidence=float(res.confidence),
        limit=float(res.limit),
        time_to_limit=float(res.time_to_limit),
    )
