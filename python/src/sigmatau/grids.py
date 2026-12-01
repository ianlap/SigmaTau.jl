"""Averaging-factor grids (`TauMode` and `tau_values`)."""

from __future__ import annotations

import operator
from enum import Enum

from ._julia import _map_errors, jl


class TauMode(Enum):
    """Averaging-factor grid spacing: every integer (`AllTaus`) or ratios 2, sqrt(2), 2^(1/4), 10,
    sqrt(10) (`Octave` default, `HalfOctave`, `QuarterOctave`, `Decade`, `HalfDecade`); rounded
    to integers, deduplicated, and capped at the estimator's largest supported factor.
    """

    AllTaus = "AllTaus"
    Octave = "Octave"
    HalfOctave = "HalfOctave"
    QuarterOctave = "QuarterOctave"
    Decade = "Decade"
    HalfDecade = "HalfDecade"


AllTaus = TauMode.AllTaus
Octave = TauMode.Octave
HalfOctave = TauMode.HalfOctave
QuarterOctave = TauMode.QuarterOctave
Decade = TauMode.Decade
HalfDecade = TauMode.HalfDecade
_JL_TAUMODE = {mode: getattr(jl, mode.name) for mode in TauMode}


@_map_errors
def tau_values(mode: TauMode, n: int, kernel: str) -> list[int]:
    """Averaging factors `m` (`tau = m * tau0`) for `n` phase samples and estimator `kernel`.
    Rounds odd `m` up to even for `"theo1"`; `"theoh"` grid is in units of `tau0`.
    """
    ms = jl.tau_values(_JL_TAUMODE[mode], operator.index(n), jl.Symbol(str(kernel)))
    return [int(m) for m in ms]


__all__ = [
    "TauMode",
    "AllTaus",
    "Octave",
    "HalfOctave",
    "QuarterOctave",
    "Decade",
    "HalfDecade",
    "tau_values",
]
