#!/usr/bin/env python3
"""Regenerate allantools / scipy reference CSVs for the validation cross-check suite."""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import allantools as at
import numpy as np
import scipy
import scipy.optimize
import scipy.signal

HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.normpath(os.path.join(HERE, "..", "..", "test", "fixtures", "validation"))
ALPHAS = [2, 1, 0, -1, -2, -3, -4]
# 1-based inclusive; mirrored in CrossCheck.jl
GAP_SPANS = [(101, 160), (777, 777), (1500, 1503), (3001, 3100)]
DRIFT_CASES = [
    ("linear", (1e-3, 2e-5, 0.0)),
    ("quadratic", (1e-3, 2e-5, 3e-9)),
    ("log", (0.05, 2e-3, 0.01)),
    ("diffusion", (0.01, 3e-3, 500.0)),
]
DEV_FNS = [
    ("adev", at.adev), ("oadev", at.oadev), ("mdev", at.mdev), ("tdev", at.tdev),
    ("hdev", at.hdev), ("ohdev", at.ohdev), ("totdev", at.totdev),
    ("mtotdev", at.mtotdev), ("htotdev", at.htotdev),
    ("tierms", at.tierms), ("mtie", at.mtie), ("pdev", at.pdev),
]
TOTAL_FAMILY = ("mtotdev", "htotdev")


def alpha_file(a: int) -> str:
    return f"alpha_p{a}.txt" if a > 0 else ("alpha_0.txt" if a == 0 else f"alpha_m{-a}.txt")


def read_phase(path: str, skip_header_end: bool = False) -> np.ndarray:
    vals = []
    started = not skip_header_end
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if not started:
                if s.startswith("# Header End"):
                    started = True
                continue
            if s.startswith("#"):
                continue
            vals.append(float(s.split()[-1]))
    return np.array(vals)


def datasets() -> list[tuple[str, np.ndarray]]:
    out = [(f"alpha_{a:+d}", read_phase(os.path.join(FIX, "noise", alpha_file(a)))) for a in ALPHAS]
    out.append(("phasedat", read_phase(os.path.join(FIX, "stable32_phasedat", "PHASE.DAT"))))
    stable32gen_path = os.path.join(FIX, "stable32gen.DAT")
    out.append(("stable32gen", read_phase(stable32gen_path, skip_header_end=True)))
    return out


def octave(n_max: int) -> list[int]:
    m, out = 1, []
    while m <= n_max:
        out.append(m)
        m *= 2
    return out


@contextlib.contextmanager
def quiet():
    with contextlib.redirect_stdout(io.StringIO()): # suppress allantools EDF prints
        yield


def fmt(v: float | None) -> str:
    return "nan" if (v is None or (isinstance(v, float) and math.isnan(v))) else f"{v:.17e}"


def _devs_for(item: tuple[str, np.ndarray]) -> list[list]:
    name, x = item
    N = len(x)
    out = []
    ms = sorted(set(octave(N // 2) + [3, 10, 100]))
    for est, fn in DEV_FNS:
        mlist = ms
        if est in TOTAL_FAMILY:
            if name == "stable32gen": # O(N*m) Python loops; covered by allantools_data_full.csv
                continue
            mlist = [m for m in ms if m <= 256 and 3 * m <= N]
        if est == "mtie":
            mlist = [m for m in ms if m <= 256]
        taus, devs, _, ns = fn(x, rate=1.0, data_type="phase", taus=[float(m) for m in mlist])
        for t, d, n in zip(taus, devs, ns):
            out.append([name, est, int(round(t)), fmt(float(t)), int(n), fmt(float(d))])
            if est == "mtotdev": # ttotdev = mtotdev * tau / sqrt(3)
                out.append([
                    name, "ttotdev", int(round(t)), fmt(float(t)), int(n),
                    fmt(float(d) * float(t) / math.sqrt(3.0)),
                ])
    tm = [m for m in [2, 4, 8, 10, 16, 32, 64, 100, 128, 256] if m < N]
    taus, devs, _, ns = at.theo1(x, rate=1.0, data_type="phase", taus=[float(m) for m in tm])
    for t, d, n in zip(taus, devs, ns):
        out.append([name, "theo1", int(round(t)), fmt(float(t)), int(n), fmt(float(d))])
    print("devs:", name, file=sys.stderr, flush=True)
    return out


def gen_devs(writer) -> None:
    writer.writerow(["dataset", "estimator", "m", "tau", "n", "dev"])
    with ProcessPoolExecutor() as pool:
        for rows in pool.map(_devs_for, datasets()):
            writer.writerows(rows)


def gen_edf(writer) -> None:
    writer.writerow(["family", "alpha", "d", "m", "N", "edf"])
    grid_m = [1, 2, 3, 4, 8, 10, 16, 32, 64, 100, 128, 256, 512]
    for N in [1001, 4096, 8192]:
        for m in grid_m:
            for a in ALPHAS:
                for d in (2, 3):
                    if a + 2 * d <= 1:
                        continue
                    for fam, ov, mod in (
                        ("overlapping", True, False),
                        ("modified", True, True),
                        ("nonoverlapping", False, False),
                    ):
                        L = m / (1 if mod else m) + m * d
                        if N < L + m:
                            continue
                        try:
                            with quiet():
                                e = at.edf_greenhall(
                                    alpha=a, d=d, m=m, N=N, overlapping=ov, modified=mod,
                                )
                        except (NotImplementedError, AssertionError):
                            e = float("nan")
                        writer.writerow([fam, a, d, m, N, fmt(float(e))])
                if a in (0, -1, -2):
                    writer.writerow(["totdev", a, 2, m, N, fmt(float(at.edf_totdev(N, m, a)))])
                if a in (2, 1, 0, -1, -2):
                    with quiet():
                        edf_val = fmt(float(at.edf_mtotdev(N, m, a)))
                        writer.writerow(["mtotdev", a, 2, m, N, edf_val])
                    writer.writerow(["simple", a, 2, m, N, fmt(float(at.edf_simple(N, m, a)))])


def gen_ci(writer) -> None:
    writer.writerow(["edf", "confidence", "lo_factor", "hi_factor"])
    one_sigma = getattr(at, "ONE_SIGMA_CI", 0.6826894921370859)
    for e in [1.0, 1.5, 2.0, 3.7, 5.0, 10.0, 33.3, 100.0, 1000.0, 12345.0]:
        for c in [0.683, one_sigma, 0.90, 0.95, 0.99]:
            lo, hi = at.confidence_interval(dev=1.0, edf=e, ci=c)
            writer.writerow([fmt(e), fmt(c), fmt(float(lo)), fmt(float(hi))])


def gen_noiseid(writer) -> None:
    writer.writerow(["dataset", "m", "dmax", "alpha_int", "alpha", "d", "rho"])
    for name, x in datasets():
        for m in octave(len(x) // 30):
            for dmax in (2, 3):
                try:
                    with quiet():
                        ai, af, d, rho = at.autocorr_noise_id(
                            x, m, data_type="phase", dmin=0, dmax=dmax,
                        )
                except NotImplementedError:
                    continue
                writer.writerow([name, m, dmax, int(ai), fmt(float(af)), int(d), fmt(float(rho))])


def gen_welch(writer) -> None:
    writer.writerow(["dataset", "kind", "nperseg", "f", "psd"])
    for name, x in datasets():
        y = np.diff(x)
        if 256 > len(y):
            continue
        f, p = scipy.signal.welch(
            y, fs=1.0, window="hann", nperseg=256, noverlap=128,
            detrend="constant", scaling="density", return_onesided=True,
        )
        for fi, pi in zip(f, p):
            writer.writerow([name, "Sy", 256, fmt(float(fi)), fmt(float(pi))])


def gen_dynamic(writer) -> None:
    writer.writerow(["dataset", "kind", "window", "start", "m", "dev"])
    for name, x in datasets():
        if not name.startswith("alpha_"):
            continue
        win, step = 1024, 512
        for start in range(0, len(x) - win + 1, step):
            seg = x[start:start + win]
            for kind, fn in (("dadev", at.oadev), ("dhdev", at.ohdev)):
                taus, devs, _, _ = fn(
                    seg, rate=1.0, data_type="phase", taus=[1.0, 2.0, 4.0, 16.0, 64.0, 256.0],
                )
                for t, d in zip(taus, devs):
                    writer.writerow([name, kind, win, start + 1, int(round(t)), fmt(float(d))])


def gen_gaps(writer) -> None:
    writer.writerow(["dataset", "m", "n", "dev"])
    for name, x in datasets():
        if name not in ("alpha_+2", "alpha_+0", "alpha_-2"):
            continue
        xg = x.copy()
        for lo, hi in GAP_SPANS:
            xg[lo - 1:hi] = np.nan
        taus, devs, _, ns = at.gradev(
            xg, rate=1.0, data_type="phase", taus=[float(m) for m in octave(len(xg) // 4)],
        )
        for t, d, n in zip(taus, devs, ns):
            writer.writerow([name, int(round(t)), int(n), fmt(float(d))])


def drift_model(name: str):
    return {
        "linear": lambda t, a, b: a + b * t,
        "quadratic": lambda t, a, b, c: a + b * t + c * t ** 2,
        "log": lambda t, a, b, c: a * np.log1p(b * t) + c,
        "diffusion": lambda t, a, b, c: a + b * np.sqrt(t + c),
    }[name]


def drift_jac(name: str):
    return {
        "linear": lambda t, a, b: np.column_stack([np.ones_like(t), t]),
        "quadratic": lambda t, a, b, c: np.column_stack([np.ones_like(t), t, t ** 2]),
        "log": lambda t, a, b, c: np.column_stack(
            [np.log1p(b * t), a * t / (1 + b * t), np.ones_like(t)],
        ),
        "diffusion": lambda t, a, b, c: np.column_stack(
            [np.ones_like(t), np.sqrt(t + c), b / (2 * np.sqrt(t + c))],
        ),
    }[name]


def gen_drift(writer) -> None:
    writer.writerow(["model", "inj_a", "inj_b", "inj_c", "param", "value", "stderr"])
    y0 = np.diff(read_phase(os.path.join(FIX, "noise", alpha_file(0))))
    t = np.arange(len(y0), dtype=float)
    for name, inj in DRIFT_CASES:
        fn, jac = drift_model(name), drift_jac(name)
        p0 = np.array(inj[:2] if name == "linear" else inj)
        y = y0 + fn(t, *p0)
        sol = scipy.optimize.least_squares(
            lambda p: fn(t, *p) - y, p0, jac=lambda p: jac(t, *p),
            method="lm", x_scale="jac", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=100000,
        )
        s2 = np.sum(sol.fun ** 2) / (len(y) - len(p0))
        cov = s2 * np.linalg.inv(sol.jac.T @ sol.jac)
        for k, (val, var) in enumerate(zip(sol.x, np.diag(cov))):
            writer.writerow([
                name, fmt(inj[0]), fmt(inj[1]), fmt(inj[2]),
                "abc"[k], fmt(float(val)), fmt(float(np.sqrt(var))),
            ])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=os.path.join(FIX, "allantools"))
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for fname, gen in (
        ("edf.csv", gen_edf), ("ci.csv", gen_ci), ("noiseid.csv", gen_noiseid),
        ("welch.csv", gen_welch), ("dynamic.csv", gen_dynamic), ("gaps.csv", gen_gaps),
        ("drift.csv", gen_drift), ("devs.csv", gen_devs),
    ):
        with open(os.path.join(args.out, fname), "w", newline="") as fh:
            gen(csv.writer(fh, lineterminator="\n"))
        print("wrote", fname, file=sys.stderr)
    with open(os.path.join(args.out, "VERSION"), "w") as fh:
        fh.write(
            f"allantools {at.__version__}\n"
            f"numpy {np.__version__}\n"
            f"scipy {scipy.__version__}\n"
        )


if __name__ == "__main__":
    main()
