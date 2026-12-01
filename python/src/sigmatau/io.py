"""File readers/writers, preprocessing (`detrend`, `fillgaps`, outliers), and sample statistics."""

from __future__ import annotations

import numpy as np

from ._convert import (
    as_int,
    data_from_jl,
    driftfit_to_jl,
    np_f64,
    np_int,
    result_from_jl,
    result_to_jl,
    suite_from_jl,
    suite_to_jl,
    to_jl_char,
    to_jl_data,
)
from ._julia import _map_errors, jl
from .types import DriftFit, FrequencyData, PhaseData, StabilityResult, StabilitySuite


def _read_kwargs(tau0, time_col, value_col, header, delim, scaling, detrend, fillgaps) -> dict:
    kwargs = {
        "time_col": as_int(time_col, "time_col"),
        "value_col": as_int(value_col, "value_col"),
        "header": as_int(header, "header"),
        "scaling": float(scaling),
        "detrend": jl.Symbol(str(detrend)),
        "fillgaps": bool(fillgaps),
    }
    if tau0 is not None:
        kwargs["tau0"] = float(tau0)
    if delim is not None:
        kwargs["delim"] = to_jl_char(delim)
    return kwargs


@_map_errors
def read_phase(
    path: str,
    *,
    tau0: float | None = None,
    time_col: int = 1,
    value_col: int = 2,
    header: int = 0,
    delim: str | None = None,
    scaling: float = 1.0,
    detrend: str = "none",
    fillgaps: bool = False,
) -> PhaseData:
    """Read numeric text columns from `path` -> `PhaseData` [s] (1-based `time_col`/`value_col`).
    Infers `tau0` from kwarg > header > time column; missing timestamps become `NaN` (or filled if
    `fillgaps=True`).
    """
    return data_from_jl(
        jl.read_phase(
            str(path),
            **_read_kwargs(tau0, time_col, value_col, header, delim, scaling, detrend, fillgaps),
        )
    )


@_map_errors
def read_frequency(
    path: str,
    *,
    tau0: float | None = None,
    time_col: int = 1,
    value_col: int = 2,
    header: int = 0,
    delim: str | None = None,
    scaling: float = 1.0,
    detrend: str = "none",
    fillgaps: bool = False,
) -> FrequencyData:
    """Read numeric text columns from `path` -> `FrequencyData` (same options as `read_phase`)."""
    return data_from_jl(
        jl.read_frequency(
            str(path),
            **_read_kwargs(tau0, time_col, value_col, header, delim, scaling, detrend, fillgaps),
        )
    )


@_map_errors
def read_data(
    path: str,
    *,
    format: str = "auto",
    tau0: float | None = None,
    column: int | str | None = None,
    nominal: float | None = None,
    kind: str = "auto",
    scaling: float = 1.0,
    delim: str | None = None,
    fillgaps: bool = False,
    keep_zeros: bool = False,
) -> PhaseData | FrequencyData:
    """Read a measurement file (`columns`, `stable32`, `timelab`, `counter`, `table`, `bipm_utc`,
    `rinex_clk`) -> `PhaseData | FrequencyData`.
    Auto-detects `format` and `kind` by default; `column` selects a column/clock by 1-based index or
    name.
    """
    kwargs = {
        "format": jl.Symbol(str(format)),
        "kind": jl.Symbol(str(kind)),
        "scaling": float(scaling),
        "fillgaps": bool(fillgaps),
        "keep_zeros": bool(keep_zeros),
    }
    if delim is not None:
        kwargs["delim"] = to_jl_char(delim)
    if tau0 is not None:
        kwargs["tau0"] = float(tau0)
    if column is not None:
        kwargs["column"] = column if isinstance(column, str) else as_int(column, "column")
    if nominal is not None:
        kwargs["nominal"] = float(nominal)
    return data_from_jl(jl.read_data(str(path), **kwargs))


@_map_errors
def detect_format(path: str, *, delim: str | None = None) -> str:
    """Detect measurement file format from extension and first 200 lines -> format name string."""
    kwargs = {} if delim is None else {"delim": to_jl_char(delim)}
    return str(jl.detect_format(str(path), **kwargs))


@_map_errors
def detrend(
    data: PhaseData | FrequencyData, fit: DriftFit | None = None, *, method: str = "linear"
) -> PhaseData | FrequencyData:
    """Remove trend (`"none"`, `"mean"`, `"endpoint"`, `"linear"`, `"quadratic"`) or a `DriftFit`
    from `data` (`NaN`-safe).
    """
    if fit is not None:
        return data_from_jl(jl.detrend(to_jl_data(data), driftfit_to_jl(fit)))
    return data_from_jl(jl.detrend(to_jl_data(data), method=jl.Symbol(str(method))))


@_map_errors
def fillgaps(data: PhaseData | FrequencyData, *, form: str = "auto") -> PhaseData | FrequencyData:
    """Fill `NaN` gaps by mirrored reflection (Howe & Schlossberger 2022), preserving measured
    samples.
    `form` ∈ `"auto"`, `"phase"`, `"frequency"`.
    """
    return data_from_jl(jl.fillgaps(to_jl_data(data), form=jl.Symbol(str(form))))


@_map_errors
def find_outliers(data: PhaseData | FrequencyData, *, n_sigma: float = 5.0) -> np.ndarray:
    """0-based indices where `|y - median(y)| > n_sigma * MAD / 0.6745` (`NaN`-safe; tests diffs on
    `PhaseData`).
    """
    return np_int(jl.find_outliers(to_jl_data(data), nsigma=float(n_sigma))) - 1


@_map_errors
def summarize(data: PhaseData | FrequencyData) -> dict:
    """Record summary dict: `n`, `tau0` [s], `span` [s], `gaps`, `outliers` (0-based),
    `drift_per_day`.
    """
    summary = jl.summarize(to_jl_data(data))
    return {
        "n": int(summary.n),
        "tau0": float(summary.tau0),
        "span": float(summary.span),
        "gaps": int(summary.gaps),
        "outliers": np_int(summary.outliers) - 1,
        "drift_per_day": float(summary.drift_per_day),
    }


@_map_errors
def sample_statistics(data: PhaseData | FrequencyData) -> dict:
    """Sample summary stats dict: `n`, `gaps`, `min`, `max`, `mean`, `median`, `std`, `std_y`,
    `adev`, `noise`.
    """
    stats = jl.sample_statistics(to_jl_data(data))
    keys = ("min", "max", "mean", "median", "std", "std_y", "adev")
    out = {k: float(getattr(stats, k)) for k in keys}
    return {"n": int(stats.n), "gaps": int(stats.gaps), **out, "noise": str(stats.noise)}


@_map_errors
def sample_histogram(data: PhaseData | FrequencyData, *, bins: int | None = None) -> dict:
    """Equal-width sample histogram (`bins=None` uses Scott's rule, <= 1000) -> dict(`edges`,
    `counts`, `n`, `mean`, `std`).
    """
    kw = {} if bins is None else {"bins": as_int(bins, "bins")}
    hist = jl.sample_histogram(to_jl_data(data), **kw)
    return {
        "edges": np_f64(hist.edges),
        "counts": np_int(hist.counts),
        "n": int(hist.n),
        "mean": float(hist.mean),
        "std": float(hist.std),
    }


@_map_errors
def acf(data: PhaseData | FrequencyData, *, m: int = 1, lags: int | None = None) -> dict:
    """Sample autocorrelation at averaging factor `m` (gap-free) -> dict(`lag`, `r`, `m`, `tau`,
    `n`, `alpha`, `noise`).
    """
    kw = {"m": as_int(m, "m")}
    if lags is not None:
        kw["lags"] = as_int(lags, "lags")
    res = jl.acf(to_jl_data(data), **kw)
    return {
        "lag": np_int(res.lag),
        "r": np_f64(res.r),
        "m": int(res.m),
        "tau": float(res.tau),
        "n": int(res.n),
        "alpha": float(res.alpha),
        "noise": str(res.noise),
    }


@_map_errors
def remove_outliers(
    data: PhaseData | FrequencyData, *, n_sigma: float = 5.0
) -> PhaseData | FrequencyData:
    """Replace MAD outliers at `n_sigma` via `fillgaps`, preserving original `NaN` gaps."""
    return data_from_jl(jl.remove_outliers(to_jl_data(data), nsigma=float(n_sigma)))


@_map_errors
def save(
    path: str,
    x: StabilityResult | StabilitySuite | PhaseData | FrequencyData,
    *,
    source_file: str = "",
) -> str:
    """Serialize a record, `StabilityResult`, or `StabilitySuite` to `path` -> `path`."""
    if isinstance(x, StabilitySuite):
        jl.save(str(path), suite_to_jl(x), source_file=str(source_file))
    elif isinstance(x, StabilityResult):
        jl.save(str(path), result_to_jl(x))
    elif isinstance(x, (PhaseData, FrequencyData)):
        jl.save(str(path), to_jl_data(x))
    else:
        raise TypeError(
            f"expected StabilityResult, StabilitySuite, PhaseData or FrequencyData, "
            f"got {type(x).__name__}"
        )
    return str(path)


@_map_errors
def load(path: str) -> StabilityResult | StabilitySuite | PhaseData | FrequencyData:
    """Read a record, `StabilityResult`, or `StabilitySuite` written by `save`."""
    obj = jl.load(str(path))
    if jl.isa(obj, jl.StabilitySuite):
        return suite_from_jl(obj)
    if jl.isa(obj, jl.StabilityResult):
        return result_from_jl(obj)
    return data_from_jl(obj)


__all__ = [
    "read_data",
    "detect_format",
    "read_phase",
    "read_frequency",
    "detrend",
    "fillgaps",
    "find_outliers",
    "remove_outliers",
    "summarize",
    "save",
    "load",
]
