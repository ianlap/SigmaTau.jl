"""Clock state-space models (`ClockModel`) and interactive power-law fits (`NoiseFit`)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import InitVar, dataclass
from typing import Any

import numpy as np

from ._convert import as_int, noise_alpha, np_f64, powerlaw_to_jl, powerlawfit_to_jl, result_to_jl
from ._julia import _map_errors, jl
from .types import PowerLawFit, StabilityResult

_band = jl.seval("b -> b === nothing ? nothing : (Float64(b[1]), Float64(b[2]))")
# Avoids Python range conversion when forwarding to Julia.
_add = jl.seval("(f, noise, a, b) -> SigmaTau.add_component!(f, noise, a:b)")
_component = jl.seval("c -> (c.alpha, c.h, first(c.range), last(c.range))")


@dataclass(frozen=True)
class ClockModel:
    """Discrete-time clock state-space model sampled at `tau0` [s] with optional drift and Markov
    flicker states.
    `R` [s^2], `q1` [s], `q2` [1/s], `q3` [1/s^3], `flicker_fm` (`h_-1`), `flicker_pm` (`h_1`
    [s^2]).
    """

    tau0: float                              # sample interval [s]
    R: float = 0.0                           # white PM reading variance [s^2]
    q1: float = 0.0                          # white FM diffusion [s]
    q2: float = 0.0                          # random-walk FM diffusion [1/s]
    q3: float = 0.0                          # random-run FM diffusion [1/s^3]
    drift: bool | None = None                # include frequency-drift state (default q3 > 0)
    flicker_fm: float = 0.0                  # flicker FM level h_-1
    flicker_pm: float = 0.0                  # flicker PM level h_1 [s^2]
    fm_band: tuple[float, float] | None = None # flicker FM band [s]; (0, 0) omits states
    pm_band: tuple[float, float] | None = None # flicker PM band [s]; (0, 0) omits states
    tau_max: InitVar[float | None] = None

    @_map_errors
    def __post_init__(self, tau_max: float | None):
        if self.drift is None:
            object.__setattr__(self, "drift", self.q3 > 0)
        kw = {} if tau_max is None else {"tau_max": float(tau_max)}
        model = jl.ClockModel(
            tau0=float(self.tau0),
            R=float(self.R),
            q1=float(self.q1),
            q2=float(self.q2),
            q3=float(self.q3),
            drift=bool(self.drift),
            flicker_fm=float(self.flicker_fm),
            flicker_pm=float(self.flicker_pm),
            fm_band=_band(self.fm_band),
            pm_band=_band(self.pm_band),
            **kw,
        )
        object.__setattr__(self, "fm_band", tuple(model.fm_band))
        object.__setattr__(self, "pm_band", tuple(model.pm_band))

    def _jl(self) -> Any:
        return jl.ClockModel(
            float(self.tau0),
            float(self.R),
            float(self.q1),
            float(self.q2),
            float(self.q3),
            bool(self.drift),
            float(self.flicker_fm),
            _band(self.fm_band),
            float(self.flicker_pm),
            _band(self.pm_band),
        )


def _model_from_jl(model: Any) -> ClockModel:
    return ClockModel(
        float(model.tau0),
        float(model.R),
        float(model.q1),
        float(model.q2),
        float(model.q3),
        bool(model.drift),
        flicker_fm=float(model.flicker_fm),
        flicker_pm=float(model.flicker_pm),
        fm_band=tuple(model.fm_band),
        pm_band=tuple(model.pm_band),
    )


@_map_errors
def clock_model(
    fit: PowerLawFit | NoiseFit | Mapping[int | str, float],
    *,
    tau0: float | None = None,
    drift: bool | None = None,
    flicker: bool = True,
    tau_max: float | None = None,
    fm_band: tuple[float, float] | None = None,
    pm_band: tuple[float, float] | None = None,
) -> ClockModel:
    """Convert a `PowerLawFit`, `NoiseFit`, or `{alpha: h_alpha}` mapping into a `ClockModel`.
    `flicker=False` drops flicker FM and folds flicker PM into `R`; raw mappings require `tau0` [s].
    """
    kw: dict[str, Any] = {"flicker": bool(flicker)}
    if drift is not None:
        kw["drift"] = bool(drift)
    if tau_max is not None:
        kw["tau_max"] = float(tau_max)
    if fm_band is not None:
        kw["fm_band"] = _band(fm_band)
    if pm_band is not None:
        kw["pm_band"] = _band(pm_band)
    if tau0 is not None:
        kw["tau0"] = float(tau0)
    if isinstance(fit, NoiseFit):
        return _model_from_jl(jl.clock_model(fit._jl, **kw))
    if isinstance(fit, PowerLawFit) and np.isfinite(fit.tau0):
        # Omit tau_max so Julia infers it from the fitted result.
        return _model_from_jl(jl.clock_model(powerlawfit_to_jl(fit), **kw))
    if tau0 is None:
        raise ValueError("clock_model: pass `tau0`, the sample interval in seconds")
    return _model_from_jl(jl.clock_model(powerlaw_to_jl(fit), **kw))


@_map_errors
def state_transition(m: ClockModel, delta: float) -> np.ndarray:
    """State transition matrix `Phi(delta)` `(n, n)` for step `delta` [s]."""
    return np_f64(jl.state_transition(m._jl(), float(delta)))


@_map_errors
def process_noise(m: ClockModel, delta: float) -> np.ndarray:
    """Process noise covariance `Q(delta)` `(n, n)` accumulated over step `delta` [s]."""
    return np_f64(jl.process_noise(m._jl(), float(delta)))


class NoiseFit:
    """Interactive power-law model built incrementally via `noise_fit`, `add_component`, and `undo`.
    Accepted by `powerlaw_sigma`, `powerlaw_psd`, `clock_model`, and `holdover`.
    """

    def __init__(self, jl_fit: Any):
        self._jl = jl_fit

    @property
    def components(self) -> list[tuple[int, float, float, float]]:
        """Added components as `(alpha, h, tau_from, tau_to)` in insertion order."""
        tau = np_f64(self._jl.result.tau)
        out = []
        for comp in self._jl.components:
            alpha, h, i, j = _component(comp)
            out.append((int(alpha), float(h), float(tau[int(i) - 1]), float(tau[int(j) - 1])))
        return out

    @_map_errors
    def add_component(self, noise: int | str, tau_index: slice | Sequence[int]) -> NoiseFit:
        """Fit power-law `noise` over 0-based `tau_index` (slice or inclusive sequence) and refit
        all levels.
        """
        if isinstance(tau_index, slice):
            n = len(self._jl.result.tau)
            lo, hi, _ = tau_index.indices(n)
            first, last = lo, hi - 1
        else:
            first, last = as_int(tau_index[0], "tau_index"), as_int(tau_index[-1], "tau_index")
        _add(self._jl, noise_alpha(noise), first + 1, last + 1)
        return self

    @_map_errors
    def undo(self) -> NoiseFit:
        """Remove the last added component and refit the remaining ones."""
        jl.seval("SigmaTau.undo!")(self._jl)
        return self

    def residual(self) -> np.ndarray:
        """Measured `sigma^2(tau)` minus fitted model variance (may be negative where overshot)."""
        return np_f64(jl.noise_residual(self._jl))

    def __repr__(self) -> str:
        return f"NoiseFit({len(self.components)} components)"


@_map_errors
def noise_fit(r: StabilityResult) -> NoiseFit:
    """Start an interactive power-law fit on an ADEV/MDEV/HDEV/MHDEV (or total) `StabilityResult`.
    """
    return NoiseFit(jl.noise_fit(result_to_jl(r)))


def _noise_model_to_jl(h: Any) -> Any:
    if isinstance(h, ClockModel):
        return h._jl()
    if isinstance(h, NoiseFit):
        return h._jl
    return powerlaw_to_jl(h)
