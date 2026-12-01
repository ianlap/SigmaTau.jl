"""Clock models and interactive fits for power-law noise."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import InitVar, dataclass
from typing import Any

import numpy as np

from ._convert import as_int, noise_alpha, np_f64, powerlaw_to_jl, powerlawfit_to_jl, result_to_jl
from ._julia import _map_errors, jl
from .types import PowerLawFit, StabilityResult

_band = jl.seval("b -> b === nothing ? nothing : (Float64(b[1]), Float64(b[2]))")
_add = jl.seval(
    "(f, noise, a, b) -> SigmaTau.add_component!(f, noise, a:b)"
)  # a range would come back as a Python range
_component = jl.seval("c -> (c.alpha, c.h, first(c.range), last(c.range))")


@dataclass(frozen=True)
class ClockModel:
    """Phase and frequency state model for a clock sampled every ``tau0`` seconds.

    ``R`` is the white PM variance of a reading (s²). ``q1``, ``q2`` and
    ``q3`` are the white FM (s), random-walk FM (1/s) and random-run FM
    (1/s³) levels. Frequency drift is included by default when ``q3 > 0``.

    ``flicker_fm`` and ``flicker_pm`` are the power-law levels h₋₁ and h₁ (s² for h₁).
    ``fm_band`` and ``pm_band`` give their averaging-time ranges in seconds.
    Use ``(0, 0)`` to omit a band's states. By default the model chooses
    both bands up to ``tau_max`` (10⁶ times ``tau0`` if omitted).

    See the `clock model guide`_ for the equations and the band selection rule.

    .. _clock model guide: https://ianlap.github.io/SigmaTau.jl/dev/explanation/clock_model/
    """

    tau0: float
    R: float = 0.0
    q1: float = 0.0
    q2: float = 0.0
    q3: float = 0.0
    drift: bool | None = None
    flicker_fm: float = 0.0
    flicker_pm: float = 0.0
    fm_band: tuple[float, float] | None = None
    pm_band: tuple[float, float] | None = None
    tau_max: InitVar[float | None] = None

    @_map_errors
    def __post_init__(self, tau_max: float | None):
        if self.drift is None:
            object.__setattr__(self, "drift", self.q3 > 0)
        kw = {} if tau_max is None else {"tau_max": float(tau_max)}
        # Let Julia choose any omitted bands, then keep the resolved bands on the Python model.
        m = jl.ClockModel(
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
        object.__setattr__(self, "fm_band", tuple(m.fm_band))
        object.__setattr__(self, "pm_band", tuple(m.pm_band))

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


def _model_from_jl(m: Any) -> ClockModel:
    return ClockModel(
        float(m.tau0),
        float(m.R),
        float(m.q1),
        float(m.q2),
        float(m.q3),
        bool(m.drift),
        flicker_fm=float(m.flicker_fm),
        flicker_pm=float(m.flicker_pm),
        fm_band=tuple(m.fm_band),
        pm_band=tuple(m.pm_band),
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
    """Build a :class:`ClockModel` from a noise fit or h_α levels by exponent or noise name.

    Use the fit's ``tau0``, or supply it in seconds for a mapping or a fit
    without a sample interval. The model includes drift by default if h₋₄
    is positive. ``flicker=False`` drops flicker FM and folds flicker PM
    into ``R``, as needed for the ``"stein"`` time scale. The model omits
    flicker-walk FM (α = −3) in either case.

    ``fm_band``, ``pm_band`` and ``tau_max`` are in seconds. For a fit,
    ``tau_max`` defaults to the longest time represented in the fit. For a
    mapping it defaults to 10⁶ times ``tau0``.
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
        # Pass the full fit so Julia can infer tau_max from the largest τ or lowest f.
        return _model_from_jl(jl.clock_model(powerlawfit_to_jl(fit), **kw))
    if tau0 is None:
        raise ValueError("clock_model: pass `tau0`, the sample interval in seconds")
    return _model_from_jl(jl.clock_model(powerlaw_to_jl(fit), **kw))


@_map_errors
def state_transition(m: ClockModel, delta: float) -> np.ndarray:
    """The matrix Φ(δ) that carries the state of ``m`` over a step of ``delta``
    seconds. The Markov states follow the phase, frequency and drift, the
    frequency states first."""
    return np_f64(jl.state_transition(m._jl(), float(delta)))


@_map_errors
def process_noise(m: ClockModel, delta: float) -> np.ndarray:
    """Covariance Q(δ) of the noise that the state of ``m`` gathers over a step of
    ``delta`` seconds (Greenhall 2003, Eq. (5); Zucca and Tavella 2015, Eq. (3))."""
    return np_f64(jl.process_noise(m._jl(), float(delta)))


# ── Interactive noise fit ──────────────────────────────────────────────


class NoiseFit:
    """A power-law model built one component at a time on a measured σ(τ), by
    :func:`noise_fit`, ``add_component`` and ``undo``. ``powerlaw_sigma``,
    ``powerlaw_psd``, ``clock_model`` and ``holdover`` accept it as a model.

    ``components`` lists ``(alpha, h, tau_from, tau_to)`` in the order added:
    the exponent, the level h_α and the first and last τ, in seconds, that the
    component was fitted on.
    """

    def __init__(self, jl_fit: Any):
        self._jl = jl_fit

    @property
    def components(self) -> list[tuple[int, float, float, float]]:
        """The components so far, as ``(alpha, h, tau_from, tau_to)`` in the order added."""
        tau = np_f64(self._jl.result.tau)
        out = []
        for c in self._jl.components:
            a, h, i, j = _component(c)
            out.append((int(a), float(h), float(tau[int(i) - 1]), float(tau[int(j) - 1])))
        return out

    @_map_errors
    def add_component(self, noise: int | str, tau_index: slice | Sequence[int]) -> NoiseFit:
        """Add the power law ``noise``, an α or a name such as ``"WFM"``, fitted at
        the τ indices ``tau_index``, and refit the levels already there.

        ``tau_index`` counts from 0: a slice such as ``slice(0, 6)``, or a
        sequence whose first and last entries are the first and last index,
        both included. Points where the residual is not positive are skipped.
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
        """Remove the component added last and refit the rest."""
        jl.seval("SigmaTau.undo!")(self._jl)
        return self

    def residual(self) -> np.ndarray:
        """The measured σ²(τ) less the variance of every component so far. It can go
        negative where the model overshoots."""
        return np_f64(jl.noise_residual(self._jl))

    def __repr__(self) -> str:
        return f"NoiseFit({len(self.components)} components)"


@_map_errors
def noise_fit(r: StabilityResult) -> NoiseFit:
    """Start an interactive power-law fit on ``r``, an ADEV, MDEV, HDEV or MHDEV
    result or one of their total forms, which are fitted with the response of
    the parent. Add components with ``add_component`` and take the last one
    back with ``undo``.

    The level of a component is fitted over its own range of τ against what
    the other components leave. After each change every level is refitted
    until they settle, so the model does not depend on the order in which the
    components were added.
    """
    return NoiseFit(jl.noise_fit(result_to_jl(r)))


def _noise_model_to_jl(h: Any) -> Any:
    """A noise model for Julia: a ``ClockModel`` or a ``NoiseFit`` as Julia's own
    type, a ``PowerLawFit`` or a mapping as a ``Dict`` of h_α."""
    if isinstance(h, ClockModel):
        return h._jl()
    if isinstance(h, NoiseFit):
        return h._jl
    return powerlaw_to_jl(h)
