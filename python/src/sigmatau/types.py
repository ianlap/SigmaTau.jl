"""Frozen dataclasses for clock records and analysis results (pure Python, no Julia import)."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from datetime import UTC, datetime, timedelta

import numpy as np

_EPOCH = datetime(2000, 1, 1, tzinfo=UTC)


def _as_samples(values: object, name: str) -> np.ndarray:
    arr = np.ascontiguousarray(values, dtype=np.float64)
    if arr.ndim != 1:
        raise ValueError(f"{name}: expected a 1-D sample vector, got {arr.ndim}-D")
    return arr


@dataclass(frozen=True)
class PhaseData:
    """Uniformly sampled phase `x(t)` [s] at interval `tau0` [s] (`N >= 2`; `NaN` marks gaps)."""

    x: np.ndarray            # phase samples [s]
    tau0: float = 1.0        # sample interval [s]
    source: str = "user"     # file path or "user"
    start: float | None = None  # seconds since 2000-01-01T00:00Z, or None

    def __post_init__(self) -> None:
        x = _as_samples(self.x, "PhaseData")
        if not self.tau0 > 0:
            raise ValueError(f"PhaseData: tau0 must be positive, got {self.tau0}")
        if x.size < 2:
            raise ValueError(f"PhaseData: need at least 2 phase samples, got {x.size}")
        object.__setattr__(self, "x", x)
        object.__setattr__(self, "tau0", float(self.tau0))

    def __repr__(self) -> str:
        src = "" if self.source == "user" else f", source={self.source!r}"
        return f"PhaseData(N={self.x.size}, tau0={self.tau0} s{src})"

    def to_frequency(self) -> FrequencyData:
        """First-difference to fractional frequency `y[k] = (x[k+1] - x[k]) / tau0` (`N - 1`
        samples).
        """
        return FrequencyData(np.diff(self.x) / self.tau0, self.tau0, self.source, self.start)


@dataclass(frozen=True)
class FrequencyData:
    """Uniformly sampled fractional frequency `y(t)` [dimensionless] at interval `tau0` [s] (`N >=
    2`).
    """

    y: np.ndarray              # fractional frequency samples
    tau0: float = 1.0          # sample interval [s]
    source: str = "user"       # file path or "user"
    start: float | None = None  # seconds since 2000-01-01T00:00Z, or None

    def __post_init__(self) -> None:
        y = _as_samples(self.y, "FrequencyData")
        if not self.tau0 > 0:
            raise ValueError(f"FrequencyData: tau0 must be positive, got {self.tau0}")
        if y.size < 2:
            raise ValueError(f"FrequencyData: need at least 2 frequency samples, got {y.size}")
        object.__setattr__(self, "y", y)
        object.__setattr__(self, "tau0", float(self.tau0))

    def __repr__(self) -> str:
        src = "" if self.source == "user" else f", source={self.source!r}"
        return f"FrequencyData(N={self.y.size}, tau0={self.tau0} s{src})"

    def to_phase(self) -> PhaseData:
        """Integrate to phase `x[k+1] = x[k] + tau0 * y[k]` (`N + 1` samples); raises `ValueError`
        on `NaN`.
        """
        if np.isnan(self.y).any():
            raise ValueError(
                "to_phase: a missing frequency sample leaves the phase after it unknown; "
                "fill the gaps first (fillgaps)"
            )
        x = np.concatenate(([0.0], np.cumsum(self.y))) * self.tau0
        return PhaseData(x, self.tau0, self.source, self.start)


def start_time(data: PhaseData | FrequencyData) -> datetime | None:
    """UTC timestamp of sample 0 (ms resolution), or `None` when `data.start` is unset."""
    if data.start is None:
        return None
    return _EPOCH + timedelta(milliseconds=round(data.start * 1000))


@dataclass(frozen=True)
class StabilityResult:
    """Stability deviation curve `dev(tau)` with optional χ² confidence bounds, EDF, and noise
    labels.
    """

    deviation_type: str             # estimator name (e.g. "adev", "mdev")
    tau: np.ndarray                 # averaging times [s]
    dev: np.ndarray                 # deviation values [dimensionless or s]
    noise_type: np.ndarray          # noise labels per tau (empty if unused)
    ci_lower: np.ndarray            # lower CI bounds (empty if ci=False)
    ci_upper: np.ndarray            # upper CI bounds (empty if ci=False)
    edf: np.ndarray                 # equivalent degrees of freedom (empty if ci=False)
    neff: np.ndarray                # terms averaged at each tau
    tau0: float = float("nan")      # sample interval [s]
    n: int = 0                      # phase sample count
    confidence: float | None = None  # CI level, or None

    def __repr__(self) -> str:
        n = self.tau.size
        ci = "no CI" if self.edf.size == 0 else "with CI"
        if n == 0:
            return f"StabilityResult({self.deviation_type}, 0 pts, {ci})"
        return (
            f"StabilityResult({self.deviation_type}, {n} pts, "
            f"τ∈[{self.tau[0]}, {self.tau[-1]}] s, {ci})"
        )


@dataclass(frozen=True)
class StabilitySuite:
    """Collection of `StabilityResult`s from `stability`, indexable by estimator name or position.
    """

    results: tuple[StabilityResult, ...]  # ordered estimator results
    data_kind: str                       # "phase" or "frequency"
    tau0: float                          # sample interval [s]
    n: int                               # phase sample count
    confidence: float | None             # CI level, or None
    tau_mode: str                        # TauMode name or "explicit"

    def __len__(self) -> int:
        return len(self.results)

    def __iter__(self) -> Iterator[StabilityResult]:
        return iter(self.results)

    def keys(self) -> tuple[str, ...]:
        """Estimator names in order."""
        return tuple(r.deviation_type for r in self.results)

    def __contains__(self, key: str) -> bool:
        return any(r.deviation_type == key for r in self.results)

    def __getitem__(self, key: int | str) -> StabilityResult:
        if isinstance(key, str):
            for res in self.results:
                if res.deviation_type == key:
                    return res
            raise KeyError(key)
        return self.results[key]

    def __repr__(self) -> str:
        devs = ", ".join(self.keys())
        ci = "no CI" if self.confidence is None else f"CI@{self.confidence}"
        return (
            f"StabilitySuite({len(self.results)} devs [{devs}], "
            f"{self.data_kind}, N={self.n}, τ₀={self.tau0} s, {ci})"
        )


@dataclass(frozen=True)
class HatResult:
    """Per-clock separated deviations from `ncornered_hat` or `groslambert`, indexable by name or
    position.
    """

    clocks: tuple[StabilityResult, ...]  # per-clock stability results
    names: tuple[str, ...]              # clock names
    method: str                         # "hat" or "groslambert"

    def __len__(self) -> int:
        return len(self.clocks)

    def __iter__(self) -> Iterator[StabilityResult]:
        return iter(self.clocks)

    def __getitem__(self, key: int | str) -> StabilityResult:
        if isinstance(key, str):
            if key not in self.names:
                raise KeyError(key)
            return self.clocks[self.names.index(key)]
        return self.clocks[key]

    def __repr__(self) -> str:
        return f"HatResult({self.method}, {len(self.clocks)} clocks: {', '.join(self.names)})"


@dataclass(frozen=True)
class SpectralResult:
    """One-sided Welch PSD estimate from `psd_y`, `psd_x`, or `ssb_phase_noise`."""

    spectral_type: str  # "Sy", "Sx", or "L"
    freq: np.ndarray   # Fourier frequencies [Hz]
    psd: np.ndarray    # spectral density in `units`
    units: str         # "per_Hz", "s2_per_Hz", or "dBc_per_Hz"
    nperseg: int       # Welch segment length [samples]
    noverlap: int      # segment overlap [samples]
    taper: str         # "hann", "hamming", or "rectangular"

    def __repr__(self) -> str:
        n = self.freq.size
        rng = "" if n == 0 else f", f∈[{self.freq[0]}, {self.freq[-1]}] Hz"
        return (
            f"SpectralResult({self.spectral_type}, {n} bins{rng}, "
            f"{self.units}, nperseg={self.nperseg})"
        )


@dataclass(frozen=True)
class DynamicStabilityResult:
    """Sliding-window stability map `dev[i, j]` at window centers `t` [s] and averaging times `tau`
    [s].
    """

    deviation_type: str  # "dadev" or "dhdev"
    t: np.ndarray       # window centers [s]
    tau: np.ndarray     # averaging times [s]
    dev: np.ndarray     # (n_windows, n_tau) deviations
    window: int         # window length [samples]
    tau0: float         # sample interval [s]

    def __repr__(self) -> str:
        nt, ntau = self.dev.shape
        t_rng = "" if nt == 0 else f", t∈[{self.t[0]}, {self.t[-1]}] s"
        tau_rng = "" if ntau == 0 else f", τ∈[{self.tau[0]}, {self.tau[-1]}] s"
        return (
            f"DynamicStabilityResult({self.deviation_type}, {nt}×{ntau} map"
            f"{t_rng}{tau_rng}, window={self.window})"
        )


@dataclass(frozen=True)
class DriftFit:
    """Fitted frequency drift model `y(t)` with parameter SEs, end-of-record `rate` [1/day], and
    residuals.
    """

    model: str          # "linear", "quadratic", "log", or "diffusion"
    method: str         # estimator name in DRIFT_METHODS
    coef: np.ndarray    # fitted parameters
    stderr: np.ndarray  # parameter SEs (NaN if unavailable)
    rate: float         # dy/dt at end of record [1/day]
    rate_stderr: float  # SE of rate [1/day]
    t: np.ndarray       # sample times [s]
    y: np.ndarray       # fractional frequency samples
    fit: np.ndarray     # fitted model at t
    rms: float          # RMS residual over finite samples

    def __repr__(self) -> str:
        return f"DriftFit({self.model}, {self.method}, {self.t.size} pts, rate={self.rate:.4g}/day)"


@dataclass(frozen=True)
class PowerLawFit:
    """NNLS power-law model `S_y(f) = sum(h_alpha * f^alpha)` [1/Hz] fitted to a deviation or
    spectrum.
    """

    alphas: np.ndarray  # exponents alpha, descending
    h: np.ndarray      # PSD coefficients h_alpha >= 0
    source: str        # fitted estimator or spectrum quantity
    tau0: float        # sample interval [s], NaN for tabulated spectra
    x: np.ndarray      # tau [s] or f [Hz]
    y: np.ndarray      # measured deviation or spectrum
    fit: np.ndarray    # model evaluated at x

    def __repr__(self) -> str:
        terms = ", ".join(f"h{a}={v:.3g}" for a, v in zip(self.alphas, self.h, strict=True))
        return f"PowerLawFit({self.source}, {self.x.size} pts, {terms})"


@dataclass(frozen=True)
class CrossSpectralResult:
    """Two-channel Welch cross-PSD: `psd = Re(S_ab)`, residual `floor = sqrt(S_aa * S_bb / K)`."""

    spectral_type: str  # "Sy" or "Sx"
    freq: np.ndarray   # Fourier frequencies [Hz]
    psd: np.ndarray    # real part of cross-PSD
    floor: np.ndarray  # uncorrelated residual floor
    psd_a: np.ndarray  # channel A auto-PSD
    psd_b: np.ndarray  # channel B auto-PSD
    nseg: int          # Welch segment count
    nperseg: int       # segment length [samples]
    noverlap: int      # segment overlap [samples]
    taper: str         # "hann", "hamming", or "rectangular"

    def __repr__(self) -> str:
        return (
            f"CrossSpectralResult({self.spectral_type}, {self.freq.size} bins, "
            f"{self.nseg} averages, nperseg={self.nperseg})"
        )


@dataclass(frozen=True)
class CrossStabilityResult:
    """Two-channel cross Allan variance (Groslambert covariance): signed `covar`, `dev =
    sqrt(covar)`.
    """

    tau: np.ndarray         # averaging times [s]
    covar: np.ndarray       # signed cross Allan variance
    dev: np.ndarray         # sqrt(covar) where positive, else NaN
    uncertainty: np.ndarray  # standard uncertainty of covar
    dev_a: np.ndarray       # channel A ADEV
    dev_b: np.ndarray       # channel B ADEV
    neff: np.ndarray        # second-difference pairs averaged
    tau0: float             # sample interval [s]
    n: int                  # phase samples per channel

    def __repr__(self) -> str:
        return f"CrossStabilityResult({self.tau.size} τ, {self.n} samples per channel)"


__all__ = [
    "PhaseData",
    "FrequencyData",
    "StabilityResult",
    "StabilitySuite",
    "SpectralResult",
    "DynamicStabilityResult",
    "DriftFit",
    "PowerLawFit",
    "CrossSpectralResult",
    "CrossStabilityResult",
]
