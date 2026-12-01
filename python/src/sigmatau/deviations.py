"""Static stability deviation estimators and estimator registry."""

from __future__ import annotations

import inspect
import textwrap
from collections.abc import Sequence

from ._convert import powerlawfit_to_jl, resolve_m, result_from_jl, to_jl_data, to_jl_syms
from ._julia import _map_errors, jl
from .grids import Octave, TauMode
from .types import FrequencyData, PhaseData, PowerLawFit, StabilityResult

DEFAULT_CONFIDENCE = float(jl.DEFAULT_CONFIDENCE)

_SHARED = {
    "data": "The record, a ``PhaseData`` or a ``FrequencyData``.",
    "m": (
        "The averaging factors: a ``TauMode`` grid, ``Octave`` by default, or a "
        "sequence of integers."
    ),
    "ci": (
        "Identify the noise type at each τ and report the equivalent degrees of "
        "freedom (EDF) and a χ² confidence interval at ``confidence``. ``False`` "
        "computes the deviation alone."
    ),
    "correct_bias": (
        '``True`` removes the bias of the estimator. ``"published"`` keeps to the '
        'published definitions and tables, ``"stable32"`` does what Stable32 does '
        "for that estimator, and ``False`` returns the uncorrected value."
    ),
    "remove_drift": (
        "Identify the noise on the record less its frequency drift. ``False`` uses "
        "the record as given, as Stable32 does."
    ),
    "noise": (
        'The noise type that sets the EDF and the bias factor. ``"auto"`` identifies '
        'it at each τ. A name such as ``"WFM"`` states one type for every τ, a '
        "sequence one per averaging factor, and a ``PowerLawFit`` gives its "
        "strongest term at each τ."
    ),
}


def _estimator(fn):
    """Append shared parameter documentation to an estimator's docstring."""
    if fn.__doc__:
        entries = [
            f"``{name}``\n" + textwrap.indent(textwrap.fill(_SHARED[name], 75), "    ")
            for name in inspect.signature(fn).parameters
            if name in _SHARED
        ]
        fn.__doc__ = inspect.cleandoc(fn.__doc__) + "\n\n" + "\n".join(entries)
    return fn


def _noise(noise: str | Sequence[str] | PowerLawFit):
    if isinstance(noise, str):
        return jl.Symbol(noise)
    return powerlawfit_to_jl(noise) if isinstance(noise, PowerLawFit) else to_jl_syms(noise)


def _bias(correct_bias: bool | str):
    return jl.Symbol(correct_bias) if isinstance(correct_bias, str) else bool(correct_bias)


@_map_errors
def _run(jlfn, data, m, **kwargs) -> StabilityResult:
    return result_from_jl(jlfn(to_jl_data(data), resolve_m(m), **kwargs))


@_estimator
def adev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    overlapping: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
    dead_time: float = 0.0,
) -> StabilityResult:
    """Overlapping (or non-overlapped) Allan deviation `sigma_y(tau)` -> `StabilityResult`.

    Skips `NaN` gaps when `overlapping=True`; `dead_time` in s applies B2*B3
    correction on gap-free `FrequencyData` with an explicit `noise`.
    """
    return _run(
        jl.adev, data, m, ci=ci, overlapping=overlapping, noise=_noise(noise),
        confidence=float(confidence), dead_time=float(dead_time),
    )


@_estimator
def mdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Modified Allan deviation `Mod sigma_y(tau)` -> `StabilityResult`.

    Separates WPM and FPM; skips `NaN` gaps.
    """
    return _run(jl.mdev, data, m, ci=ci, noise=_noise(noise), confidence=float(confidence))


@_estimator
def tdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Time deviation `sigma_x(tau) = (tau / sqrt(3)) * Mod sigma_y(tau)` -> `StabilityResult`.

    Values in s; skips `NaN` gaps.
    """
    return _run(jl.tdev, data, m, ci=ci, noise=_noise(noise), confidence=float(confidence))


@_estimator
def hdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    remove_drift: bool = True,
    overlapping: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Overlapping (or non-overlapped) Hadamard deviation `Hsigma_y(tau)` -> `StabilityResult`.

    Insensitive to linear frequency drift; skips `NaN` gaps when `overlapping=True`.
    """
    return _run(
        jl.hdev, data, m, ci=ci, remove_drift=remove_drift, overlapping=overlapping,
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def mhdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    remove_drift: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Modified Hadamard deviation `Mod sigma_H(tau)` -> `StabilityResult`.

    Insensitive to linear frequency drift; skips `NaN` gaps.
    """
    return _run(
        jl.mhdev, data, m, ci=ci, remove_drift=remove_drift,
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def htdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    remove_drift: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Hadamard time deviation `(tau / sqrt(10/3)) * Mod sigma_H(tau)` -> `StabilityResult`.

    Values in s; insensitive to linear frequency drift; skips `NaN` gaps.
    """
    return _run(
        jl.htdev, data, m, ci=ci, remove_drift=remove_drift,
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def pdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Parabolic deviation (PDEV) -> `StabilityResult`.

    Equals ADEV at `m = 1`; requires gap-free data.
    """
    return _run(jl.pdev, data, m, ci=ci, noise=_noise(noise), confidence=float(confidence))


@_estimator
def theoh(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """ThêoH hybrid deviation -> `StabilityResult`.

    Uses ADEV for `tau <= 0.2 * T` and ThêoBR above; requires gap-free data.
    """
    return _run(jl.theoh, data, m, ci=ci, noise=_noise(noise), confidence=float(confidence))


def mtie(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Maximum time interval error `MTIE(m * tau0)` in s -> `StabilityResult`.

    Accepts `ci` and `confidence` and ignores them.
    """
    return _run(jl.mtie, data, m, ci=ci, confidence=float(confidence))


def tierms(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """RMS time interval error `TIE_rms(m * tau0)` in s -> `StabilityResult`.

    Accepts `ci` and `confidence` and ignores them.
    """
    return _run(jl.tierms, data, m, ci=ci, confidence=float(confidence))


@_estimator
def totdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    correct_bias: bool | str = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Total deviation (TOTDEV) -> `StabilityResult`.

    Requires gap-free data.
    """
    return _run(
        jl.totdev, data, m, ci=ci, correct_bias=_bias(correct_bias),
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def mtotdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    correct_bias: bool | str = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Modified total deviation (MTOTDEV) -> `StabilityResult`.

    Requires gap-free data; `"stable32"` applies no bias correction.
    """
    return _run(
        jl.mtotdev, data, m, ci=ci, correct_bias=_bias(correct_bias),
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def ttotdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    correct_bias: bool | str = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Time total deviation `(tau / sqrt(3)) * MTOTDEV(tau)` in s -> `StabilityResult`.

    Requires gap-free data.
    """
    return _run(
        jl.ttotdev, data, m, ci=ci, correct_bias=_bias(correct_bias),
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def htotdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    correct_bias: bool | str = True,
    remove_drift: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Hadamard total deviation (HTOTDEV) -> `StabilityResult`.

    Insensitive to linear frequency drift; requires gap-free data.
    """
    return _run(
        jl.htotdev, data, m, ci=ci, correct_bias=_bias(correct_bias),
        remove_drift=remove_drift, noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def theo1(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    correct_bias: bool | str = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Thêo1 / ThêoBR deviation at even `m` (`tau = 0.75 * m * tau0`) -> `StabilityResult`.

    Requires gap-free data.
    """
    return _run(
        jl.theo1, data, m, ci=ci, correct_bias=_bias(correct_bias),
        noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
def mhtotdev(
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    correct_bias: bool | str = True,
    remove_drift: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    confidence: float = DEFAULT_CONFIDENCE,
) -> StabilityResult:
    """Modified Hadamard total deviation (MHTOTDEV) -> `StabilityResult`.

    Insensitive to linear frequency drift; requires gap-free data; exact bias
    table by default.
    """
    return _run(
        jl.mhtotdev, data, m, ci=ci, correct_bias=_bias(correct_bias),
        remove_drift=remove_drift, noise=_noise(noise), confidence=float(confidence),
    )


@_estimator
@_map_errors
def deviation(
    name: str,
    data: PhaseData | FrequencyData,
    m: TauMode | Sequence[int] = Octave,
    *,
    ci: bool = True,
    confidence: float = DEFAULT_CONFIDENCE,
    correct_bias: bool | str = True,
    remove_drift: bool = True,
    noise: str | Sequence[str] | PowerLawFit = "auto",
    dead_time: float = 0.0,
) -> StabilityResult:
    """Dispatch by estimator `name` (any name in `estimators()`) -> `StabilityResult`."""
    return result_from_jl(
        jl.deviation(
            jl.Symbol(str(name)),
            to_jl_data(data),
            resolve_m(m),
            ci=bool(ci),
            confidence=float(confidence),
            correct_bias=_bias(correct_bias),
            remove_drift=bool(remove_drift),
            noise=_noise(noise),
            dead_time=float(dead_time),
        )
    )


def estimators() -> list[dict]:
    """Metadata dicts (`name`, `label`, `family`, `axis`, `correct_bias`, `description`)
    for all static estimators.
    """
    return [
        {
            "name": str(e.name),
            "label": str(e.label),
            "family": str(e.family),
            "axis": str(e.axis),
            "correct_bias": bool(e.correct_bias),
            "description": str(e.description),
        }
        for e in jl.estimators()
    ]


__all__ = [
    "DEFAULT_CONFIDENCE",
    "deviation",
    "estimators",
    "adev",
    "hdev",
    "htdev",
    "htotdev",
    "mdev",
    "mhdev",
    "mhtotdev",
    "mtie",
    "mtotdev",
    "pdev",
    "tdev",
    "theo1",
    "theoh",
    "tierms",
    "totdev",
    "ttotdev",
]
