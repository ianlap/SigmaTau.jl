"""Measure holdover on phase records or predict it from noise models."""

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
    """Time-error statistics from :func:`holdover`, one value per ``tau`` (s).

    ``rms``, ``worst`` (largest magnitude), ``mean`` and ``quantile`` are in
    seconds. ``n`` counts trials. ``quantile`` is the absolute error that a
    fraction ``confidence`` of the trials stay within. ``claimed`` is the
    Kalman filter's standard deviation in seconds and is empty for a fit.

    ``train`` is the training duration in seconds. With a stretch that grows
    with ``tau``, ``train`` is NaN and ``grow`` is the stretch-to-τ ratio.
    Otherwise ``grow`` is zero. ``limit`` and ``time_to_limit`` are NaN when
    no limit was supplied.
    """

    tau: np.ndarray
    rms: np.ndarray
    quantile: np.ndarray
    worst: np.ndarray
    mean: np.ndarray
    n: np.ndarray
    claimed: np.ndarray
    train: float
    grow: int
    drift: bool
    anchor: bool
    confidence: float
    limit: float
    time_to_limit: float


@dataclass(frozen=True)
class HoldoverPrediction:
    """Time error predicted from a noise model, one value per ``tau`` (s).

    ``sigma`` and ``quantile`` are the standard deviation and absolute error
    quantile in seconds. ``budget`` has one row per ``tau`` and one column per
    exponent in ``alphas``. Each row sums to ``sigma**2`` in s². Common fields
    have the same meaning as in :class:`HoldoverResult`.
    """

    tau: np.ndarray
    sigma: np.ndarray
    quantile: np.ndarray
    alphas: np.ndarray
    budget: np.ndarray
    train: float
    grow: int
    drift: bool
    anchor: bool
    confidence: float
    limit: float
    time_to_limit: float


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
    """Measure or predict a clock's time error in seconds after it loses its reference.

    ``holdover(record)`` returns a ``HoldoverResult`` from a sliding fit on
    phase data. Use ``drift=True`` for a parabola and ``anchor=False`` to
    start from the fitted value. NaN readings are gaps.

    ``holdover(record, model)`` uses a ``ClockModel`` as the Kalman predictor
    and adds its predicted standard deviation in ``claimed``. Use ``train``
    and ``tau`` with this form, leaving ``drift`` and ``anchor`` at their defaults.

    ``holdover(noise_model, ...)`` returns a ``HoldoverPrediction`` with
    ``sigma`` and a variance budget by noise type. Pass a ``PowerLawFit``,
    ``NoiseFit``, ``ClockModel``, or a mapping of h_α by exponent or noise type.
    A mapping requires ``tau0``. Supply ``train`` or both ``grow`` and ``tau``.

    ``train`` and the increasing holdover times in ``tau`` are whole multiples
    of the sample interval, in seconds. A record defaults to a quarter of its
    length for training, and ``tau`` defaults to octave spacing. In the fit
    and noise-model forms, ``grow=k`` sets training to k times each holdover
    time. With ``limit`` in seconds, ``time_to_limit`` is when the absolute
    error quantile at ``confidence`` reaches it.

    See the `holdover guide`_ for the methods and worked examples.

    .. _holdover guide: https://ianlap.github.io/SigmaTau.jl/dev/reference/holdover/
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
        if model is None:
            result = jl.holdover(record, **kw)
        else:
            result = jl.holdover(record, model._jl(), **kw)
        return HoldoverResult(
            tau=np_f64(result.tau),
            rms=np_f64(result.rms),
            quantile=np_f64(result.quantile),
            worst=np_f64(result.worst),
            mean=np_f64(result.mean),
            n=np_int(result.n),
            claimed=np_f64(result.claimed),
            train=float(result.train),
            grow=int(result.grow),
            drift=bool(result.drift),
            anchor=bool(result.anchor),
            confidence=float(result.confidence),
            limit=float(result.limit),
            time_to_limit=float(result.time_to_limit),
        )

    if train is None and grow is None:
        raise ValueError("holdover: a noise model needs `train`, the stretch in seconds, or `grow`")
    if tau0 is None:
        tau0 = getattr(data, "tau0", None)
    if tau0 is not None:
        kw["tau0"] = float(tau0)
    result = jl.holdover(_noise_model_to_jl(data), **kw)
    return HoldoverPrediction(
        tau=np_f64(result.tau),
        sigma=np_f64(result.sigma),
        quantile=np_f64(result.quantile),
        alphas=np_int(result.alphas),
        budget=np_f64(result.budget),
        train=float(result.train),
        grow=int(result.grow),
        drift=bool(result.drift),
        anchor=bool(result.anchor),
        confidence=float(result.confidence),
        limit=float(result.limit),
        time_to_limit=float(result.time_to_limit),
    )
