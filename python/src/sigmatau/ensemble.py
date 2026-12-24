"""Kalman filtering/smoothing, clock steering, ensemble simulation, and timescale algorithms."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import juliacall
import numpy as np

from ._clock_model import (
    ClockModel,
    NoiseFit,
    _model_from_jl,
    clock_model,
    noise_fit,
    process_noise,
    state_transition,
)
from ._convert import (
    as_int,
    data_from_jl,
    np_f64,
    reject_frequency_record,
    to_jl_data,
    to_jl_f64,
    to_jl_ints,
)
from ._holdover import HoldoverPrediction, HoldoverResult, holdover
from ._julia import VecStr, _map_errors, jl
from .noise import _seeded
from .types import PhaseData

_MatF64 = jl.seval("Matrix{Float64}")
_VecModel = jl.seval("Vector{ClockModel}")
_VecF64 = jl.seval("Vector{Float64}")
_VecC64 = jl.seval("Vector{ComplexF64}")


def _rng(seed: int | None) -> dict:
    return {} if seed is None else {"rng": _seeded(seed)}


def _clock(idx: object, n: int, name: str) -> int:
    idx_int = as_int(idx, name)
    if not 0 <= idx_int < n:
        raise ValueError(f"{name} must be the index of a clock, 0 to {n - 1}, got {idx_int}")
    return idx_int


@dataclass(frozen=True)
class KalmanResult:
    """Kalman filter or RTS smoother output: states `x` `(N, n)`, covariances `P` `(n, n, N)`, and
    innovations.
    """

    model: ClockModel       # clock state-space model
    t: np.ndarray           # sample times [s]
    x: np.ndarray           # state estimates (N, n)
    P: np.ndarray           # state covariances (n, n, N)
    innovation: np.ndarray  # reading - prediction [s] (NaN at gaps)
    innovation_var: np.ndarray # innovation variance [s^2] (NaN at gaps)
    smoothed: bool          # True if RTS-smoothed
    _jl: Any = field(repr=False, compare=False)


def _kalman_from_jl(res: Any) -> KalmanResult:
    return KalmanResult(
        _model_from_jl(res.model),
        np_f64(res.t),
        np_f64(res.x),
        np_f64(res.P),
        np_f64(res.innovation),
        np_f64(res.innovation_var),
        bool(res.smoothed),
        res,
    )


@_map_errors
def kalman_filter(
    data: PhaseData, m: ClockModel, *, x0: Sequence[float] | None = None, P0: Any = None
) -> KalmanResult:
    """Forward Kalman filter on `data` with `m` (predicts across `NaN` gaps) -> `KalmanResult`."""
    reject_frequency_record(data, "kalman_filter")
    kw = {}
    if x0 is not None:
        kw["x0"] = to_jl_f64(x0)
    if P0 is not None:
        kw["P0"] = juliacall.convert(_MatF64, np.ascontiguousarray(P0, dtype=np.float64))
    return _kalman_from_jl(jl.kalman_filter(to_jl_data(data), m._jl(), **kw))


@_map_errors
def kalman_smooth(kf: KalmanResult) -> KalmanResult:
    """Rauch-Tung-Striebel backward smoother over filtered `kf` -> `KalmanResult`."""
    return _kalman_from_jl(jl.kalman_smooth(kf._jl))


@_map_errors
def holdover_error(kf: KalmanResult, tau: Sequence[float]) -> np.ndarray:
    """Predicted free-running phase-error std [s] at horizons `tau` [s] past the end of `kf`
    (excludes reading noise).
    """
    return np_f64(jl.holdover_error(kf._jl, to_jl_f64(tau)))


@_map_errors
def innovation_check(kf: KalmanResult, *, confidence: float = 0.95) -> dict:
    """Normalized innovation squared (NIS) and lag-1 ACF check on filtered `kf` -> dict(`nis`,
    `nis_bounds`, `acf`, `acf_bound`, `ok`).
    """
    chk = jl.innovation_check(kf._jl, confidence=float(confidence))
    return {
        "nis": float(chk.nis),
        "nis_bounds": tuple(float(b) for b in chk.nis_bounds),
        "acf": float(chk.acf),
        "acf_bound": float(chk.acf_bound),
        "ok": bool(chk.ok),
    }


@_map_errors
def prediction_error(
    kf: KalmanResult, data: PhaseData, horizons: Sequence[int], *, burnin: int = 0
) -> np.ndarray:
    """RMS reading prediction error [s] of filtered `kf` on `data` at sample `horizons` past
    `burnin`.
    """
    reject_frequency_record(data, "prediction_error")
    return np_f64(
        jl.prediction_error(
            kf._jl,
            to_jl_data(data),
            to_jl_ints(horizons, "a horizon"),
            burnin=as_int(burnin, "burnin"),
        )
    )


@_map_errors
def tune_q(
    data: PhaseData,
    m: ClockModel,
    *,
    burnin: int | None = None,
    maxiter: int = 300,
) -> dict:
    """Retune `(q1, q2)` of `m` on `data` via Nelder-Mead innovation NLL -> dict(`model`, `cost`,
    `converged`, `evaluations`).
    """
    reject_frequency_record(data, "tune_q")
    kw = {} if burnin is None else {"burnin": as_int(burnin, "burnin")}
    res = jl.tune_q(to_jl_data(data), m._jl(), maxiter=as_int(maxiter, "maxiter"), **kw)
    return {
        "model": _model_from_jl(res.model),
        "cost": float(res.cost),
        "converged": bool(res.converged),
        "evaluations": int(res.evaluations),
    }


@_map_errors
def simulate_clock(
    m: ClockModel, n: int, *, rng: int | None = None
) -> tuple[PhaseData, np.ndarray]:
    """Simulate `n` samples from `m` -> `(PhaseData, true_states (n, n_states))`."""
    rec, states = jl.simulate_clock(m._jl(), as_int(n, "n"), **_rng(rng))
    return data_from_jl(rec), np_f64(states)


@dataclass(frozen=True)
class SteeringGains:
    """Steering-loop feedback gains applied every `interval` [s]: `u = -(phase*p + frequency*y +
    integral*sum(p))`.
    """

    phase: float     # proportional phase gain [1/s]
    frequency: float # frequency gain [dimensionless]
    integral: float  # integral phase gain [1/s]
    interval: float  # time between steers [s]

    def _jl(self) -> Any:
        return jl.SteeringGains(
            float(self.phase), float(self.frequency), float(self.integral), float(self.interval)
        )


def _gains_from_jl(gains: Any) -> SteeringGains:
    return SteeringGains(
        float(gains.phase), float(gains.frequency), float(gains.integral), float(gains.interval)
    )


@_map_errors
def steering_gains(
    T: float | Sequence[complex], interval: float, *, integral: bool = False
) -> SteeringGains:
    """Pole-placement `SteeringGains` for time constant `T` [s] (critically damped) or explicit
    z-plane poles.
    """
    if np.ndim(T) == 0:
        return _gains_from_jl(jl.steering_gains(float(T), float(interval), integral=bool(integral)))
    poles = juliacall.convert(_VecC64, [complex(z) for z in T])
    return _gains_from_jl(jl.steering_gains(poles, float(interval)))


@_map_errors
def lqg_gains(
    interval: float, *, phase: float, frequency: float = 0.0, steer: float
) -> SteeringGains:
    """LQG `SteeringGains` minimizing `phase*p^2 + frequency*f^2 + steer*u^2` (Koppang & Leland
    1999).
    """
    return _gains_from_jl(
        jl.lqg_gains(
            float(interval), phase=float(phase), frequency=float(frequency), steer=float(steer)
        )
    )


@_map_errors
def steering_poles(g: SteeringGains) -> dict:
    """Closed-loop poles of `g` -> dict(`poles`, `time_constants` [s], `frequencies` [Hz],
    `stable`).
    """
    res = jl.steering_poles(g._jl())
    return {
        "poles": np.array(res.poles, dtype=np.complex128),
        "time_constants": np_f64(res.time_constants),
        "frequencies": np_f64(res.frequencies),
        "stable": bool(res.stable),
    }


@dataclass(frozen=True)
class SteeringResult:
    """Replay output of `steer(data, model, gains)`: steered record, applied steers, and Kalman
    estimates.
    """

    gains: SteeringGains   # steering loop gains
    steered: PhaseData     # readings + cumulative steering phase [s]
    steers: np.ndarray     # frequency steer at each sample
    correction: np.ndarray # cumulative frequency correction
    phase: np.ndarray      # Kalman steered phase estimate [s]
    frequency: np.ndarray  # Kalman steered frequency estimate


@dataclass(frozen=True)
class SteeringPrediction:
    """Analytical steady-state steering prediction from `steer(model, gains)`."""

    gains: SteeringGains # steering loop gains
    phase: float         # RMS steered phase error [s]
    frequency: float     # RMS steered frequency error
    steers: float        # RMS frequency steer
    tau: np.ndarray      # averaging times [s]
    adev: np.ndarray     # steered clock ADEV at tau


@_map_errors
def steer(
    data: PhaseData | ClockModel,
    model: ClockModel | SteeringGains,
    gains: SteeringGains | None = None,
    *,
    tau: Sequence[float] | None = None,
    readings: bool = False,
) -> SteeringResult | SteeringPrediction:
    """Replay `steer(data, model, gains)` -> `SteeringResult`, or steady-state `steer(model, gains)`
    -> `SteeringPrediction`.
    """
    if isinstance(data, ClockModel):
        if gains is not None or not isinstance(model, SteeringGains):
            raise TypeError("steer: pass (data, model, gains) or (model, gains)")
        kw = {} if tau is None else {"tau": to_jl_f64(tau)}
        res = jl.steer(data._jl(), model._jl(), readings=bool(readings), **kw)
        return SteeringPrediction(
            model,
            float(res.phase),
            float(res.frequency),
            float(res.steers),
            np_f64(res.tau),
            np_f64(res.adev),
        )
    if gains is None or tau is not None or readings:
        raise TypeError("steer: pass (data, model, gains) or (model, gains, tau=...)")
    reject_frequency_record(data, "steer")
    res = jl.steer(to_jl_data(data), model._jl(), gains._jl())
    return SteeringResult(
        gains,
        data_from_jl(res.steered),
        np_f64(res.steers),
        np_f64(res.correction),
        np_f64(res.phase),
        np_f64(res.frequency),
    )


@dataclass(frozen=True)
class ClockComparisons:
    """Simultaneous phase readings `x` `(N, K)` [s] of `K >= 2` clocks against a common reference
    (`NaN` = gap).
    `cc[i]` gives clock `i` as `PhaseData`; `cc[i, j]` gives `clock i - clock j` (0-based).
    """

    x: np.ndarray               # (N, K) clock - reference phase [s]
    tau0: float                 # sample interval [s]
    names: tuple[str, ...] = () # unique clock names
    reference: str = ""         # reference clock label

    def __post_init__(self):
        x = np.array(self.x, dtype=np.float64)
        if x.ndim != 2:
            raise ValueError("ClockComparisons: x must be a samples × clocks matrix")
        if x.shape[1] < 2:
            raise ValueError("ClockComparisons: needs two or more clocks")
        if not self.tau0 > 0:
            raise ValueError(f"ClockComparisons: tau0 must be positive, got {self.tau0}")
        names = tuple(self.names) or tuple(f"clock {i + 1}" for i in range(x.shape[1]))
        if len(names) != x.shape[1]:
            raise ValueError("ClockComparisons: one name per clock")
        if len(set(names)) != len(names):
            raise ValueError("ClockComparisons: clock names must differ")
        object.__setattr__(self, "x", x)
        object.__setattr__(self, "names", names)

    @classmethod
    def from_records(
        cls, records: Sequence[PhaseData], *, names: Sequence[str] = (), reference: str = ""
    ) -> ClockComparisons:
        """Build `ClockComparisons` from equal-length `PhaseData` records sharing `tau0`."""
        recs = list(records)
        if not recs:
            raise ValueError("ClockComparisons: no records")
        tau0 = recs[0].tau0
        if not all(np.isclose(r.tau0, tau0, rtol=1e-9, atol=0.0) for r in recs):
            raise ValueError("ClockComparisons: the records must share one τ₀")
        if len({len(r.x) for r in recs}) != 1:
            raise ValueError("ClockComparisons: the records must have the same length")
        return cls(np.column_stack([r.x for r in recs]), tau0, tuple(names), reference)

    def _jl(self) -> Any:
        return jl.ClockComparisons(
            juliacall.convert(_MatF64, np.ascontiguousarray(self.x)),
            float(self.tau0),
            names=juliacall.convert(VecStr, list(self.names)),
            reference=self.reference,
        )

    def __getitem__(self, ij: int | tuple[int, int]) -> PhaseData:
        if isinstance(ij, tuple):
            i, j = ij
            return PhaseData(
                self.x[:, i] - self.x[:, j], self.tau0, source=f"{self.names[i]} − {self.names[j]}"
            )
        return PhaseData(self.x[:, ij], self.tau0, source=self.names[ij])


def _comparisons_from_jl(comp: Any) -> ClockComparisons:
    return ClockComparisons(
        np_f64(comp.x), float(comp.tau0), tuple(str(s) for s in comp.names), str(comp.reference)
    )


@_map_errors
def simulate_ensemble(
    models: Sequence[ClockModel], n: int, *, reference: int | None = 0, rng: int | None = None
) -> tuple[ClockComparisons, np.ndarray]:
    """Simulate `n` samples of clocks following `models` -> `(ClockComparisons, truth (n, 3, K))`.
    `reference` is a 0-based clock index or `None` for an ideal external reference.
    """
    ms = juliacall.convert(_VecModel, [m._jl() for m in models])
    ref = 0 if reference is None else 1 + _clock(reference, len(ms), "simulate_ensemble: reference")
    cc, truth = jl.simulate_ensemble(ms, as_int(n, "n"), reference=ref, **_rng(rng))
    return _comparisons_from_jl(cc), np_f64(truth)


@_map_errors
def clock_models(
    cc: ClockComparisons, *, alphas: Sequence[int] | None = None, flicker: bool = False
) -> list[ClockModel]:
    """Fit one `ClockModel` per clock from `cc` (`K >= 3`) via Groslambert covariance + power-law
    fit.
    """
    kw: dict[str, Any] = {} if alphas is None else {"alphas": to_jl_ints(alphas, "an exponent α")}
    if flicker:
        kw["flicker"] = True
    return [_model_from_jl(m) for m in jl.clock_models(cc._jl(), **kw)]


@dataclass(frozen=True)
class TimescaleResult:
    """Output of `timescale`: per-clock phase `x` [s], frequency `y`, `weights`, prediction `error`
    [s], and `xhat` [s].
    """

    algorithm: str                # timescale algorithm name
    comparisons: ClockComparisons # input comparisons
    t: np.ndarray                 # sample times [s]
    x: np.ndarray                 # (N, K) clock - scale phase [s]
    y: np.ndarray                 # (N, K) clock - scale frequency
    weights: np.ndarray           # (N, K) clock weights (NaN for jones_tryon)
    error: np.ndarray             # (N, K) prediction error [s]
    xhat: np.ndarray              # (N, K) filtered clock - scale phase [s]

    def __repr__(self) -> str:
        n, k = self.x.shape
        return f"TimescaleResult({self.algorithm}, {k} clocks, {n} samples)"


@_map_errors
def timescale(
    cc: ClockComparisons,
    *,
    algorithm: str = "at1",
    tau_min: float | Sequence[float] | None = None,
    memory: float | None = None,
    init_sigma: Sequence[float] | None = None,
    bias: str = "exact",
    wmax: float = 1.0,
    outlier: float | None = None,
    models: Sequence[ClockModel] | None = None,
    pivot: int = 0,
    steps: bool | str = False,
    step_threshold: float = 5.0,
    lmax: int | None = None,
    step_inflate: float = 4.0,
) -> TimescaleResult:
    """Form a clock ensemble timescale (`"ewfa"`, `"at1"`, `"at2"`, `"greenhall"`, `"jones_tryon"`,
    `"stein"`) -> `TimescaleResult`.
    Kalman scales take `models` and 0-based `pivot`; `"at2"` supports `steps` ∈
    `False`/`True`/`"best"`/`"real"`. For `"at1"`/`"at2"`, `init_sigma` supplies starting
    ADEV/HDEV values at the reading interval.
    """
    kw = {
        "algorithm": jl.Symbol(str(algorithm)),
        "bias": jl.Symbol(str(bias)),
        "wmax": float(wmax),
        "step_threshold": float(step_threshold),
        "step_inflate": float(step_inflate),
    }
    if lmax is not None:
        kw["lmax"] = as_int(lmax, "lmax")
    if models is not None:
        kw["pivot"] = 1 + _clock(pivot, cc.x.shape[1], "timescale: pivot")
        kw["models"] = juliacall.convert(_VecModel, [m._jl() for m in models])
    if tau_min is not None:
        kw["tau_min"] = (
            float(tau_min)
            if np.isscalar(tau_min)
            else juliacall.convert(_VecF64, [float(t) for t in tau_min])
        )
    if init_sigma is not None:
        kw["init_sigma"] = juliacall.convert(_VecF64, [float(s) for s in init_sigma])
    for name, value in (("memory", memory), ("outlier", outlier)):
        if value is not None:
            kw[name] = float(value)
    if steps:
        kw["steps"] = jl.Symbol("best" if steps is True else str(steps))
    res = jl.timescale(cc._jl(), **kw)
    return TimescaleResult(
        str(res.algorithm), cc, np_f64(res.t), np_f64(res.x), np_f64(res.y),
        np_f64(res.weights), np_f64(res.error), np_f64(res.xhat),
    )


def timescale_phase(r: TimescaleResult) -> PhaseData:
    """Reference minus timescale phase [s] as `PhaseData` (`NaN` where no clock was read)."""
    comp = r.comparisons.x
    ok = np.isfinite(comp)
    first = ok.argmax(axis=1)
    rows = np.arange(comp.shape[0])
    phase = np.where(ok.any(axis=1), r.x[rows, first] - comp[rows, first], np.nan)
    return PhaseData(phase, r.comparisons.tau0, source=r.algorithm.upper())


def implicit_mean(r: TimescaleResult, truth: np.ndarray) -> PhaseData:
    """Implicit ensemble mean `sum(w_i * (truth_i - xhat_i))` [s] for a `"greenhall"` scale ->
    `PhaseData`.
    """
    if r.algorithm != "greenhall":
        raise ValueError(
            f"implicit_mean: the implicit mean belongs to greenhall, not {r.algorithm}"
        )
    truth = np.asarray(truth, dtype=np.float64)
    if truth.ndim != 3 or (truth.shape[0], truth.shape[2]) != r.weights.shape:
        raise ValueError(
            f"implicit_mean: truth is {truth.shape}, the scale has {r.weights.shape[0]} samples "
            f"and {r.weights.shape[1]} clocks"
        )
    mean = (r.weights * (truth[:, 0, :] - r.xhat)).sum(axis=1)
    return PhaseData(mean, r.comparisons.tau0, source="IEM")


__all__ = [
    "ClockModel",
    "clock_model",
    "state_transition",
    "process_noise",
    "NoiseFit",
    "noise_fit",
    "KalmanResult",
    "kalman_filter",
    "kalman_smooth",
    "holdover_error",
    "HoldoverResult",
    "HoldoverPrediction",
    "holdover",
    "SteeringGains",
    "steering_gains",
    "lqg_gains",
    "steering_poles",
    "SteeringResult",
    "SteeringPrediction",
    "steer",
    "innovation_check",
    "prediction_error",
    "tune_q",
    "simulate_clock",
    "ClockComparisons",
    "simulate_ensemble",
    "clock_models",
    "TimescaleResult",
    "timescale",
    "timescale_phase",
    "implicit_mean",
]
