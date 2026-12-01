#!/usr/bin/env python3
"""Benchmark allantools on the bench_sigmatau.jl record and print Markdown comparison tables."""

from __future__ import annotations

import argparse
import json
import math
import platform
import time
from pathlib import Path

import allantools
import numpy as np

OUT = Path(__file__).resolve().parent / "results"
KERNELS = {
    "adev": allantools.oadev, # SigmaTau adev is overlapping
    "mdev": allantools.mdev,
    "hdev": allantools.ohdev,
    "tdev": allantools.tdev,
    "totdev": allantools.totdev,
    "mtotdev": allantools.mtotdev,
    "htotdev": allantools.htotdev,
}


def read_last_column(path: Path) -> np.ndarray:
    vals = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s[0] in "#%":
                continue
            vals.append(float(s.split()[-1]))
    return np.array(vals)


def best_of(fn, x: np.ndarray, tau0: float, taus: np.ndarray, reps: int) -> float:
    best = float("inf")
    for _ in range(reps):
        t0 = time.perf_counter()
        fn(x, rate=1.0 / tau0, data_type="phase", taus=taus)
        best = min(best, time.perf_counter() - t0)
    return best


def fmt(t: float) -> tuple[str, float]:
    """Format duration `t` [s] to 3 sig figs -> `(text, rounded_seconds)`."""
    for unit, scale in (("µs", 1e-6), ("ms", 1e-3), ("s", 1.0)):
        v = t / scale
        if v < 1000 or unit == "s":
            break
    dec = max(0, 2 - math.floor(math.log10(v)))
    v = round(v, dec)
    if v >= 10 ** (3 - dec) and dec > 0: # rounding crossed a decade
        dec -= 1
    return f"{v:,.{dec}f} {unit}", v * scale


def speedup(a: float, s: float) -> str:
    r = a / s
    return f"{r:,.0f}×" if r >= 10 else f"{r:.1f}×"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("N", nargs="?", type=int, default=25_000)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--tau0", type=float, default=1.0)
    parser.add_argument("--tag", default="measured")
    parser.add_argument("--report-only", action="store_true")
    opt = parser.parse_args()

    key = opt.tag if opt.input else str(opt.N)
    sig = json.loads((OUT / f"sigmatau_{key}.json").read_text())
    assert math.isclose(opt.tau0, sig.get("tau0", 1.0)), "tau0 differs from SigmaTau's"
    taus = np.array(sig["m_values"], dtype=float) * opt.tau0

    if opt.report_only:
        saved = json.loads((OUT / f"allantools_{key}.json").read_text())
        for field in ("N", "tau0", "m_values"):
            assert saved.get(field) == sig.get(field), (
                f"saved allantools run has {field} = {saved.get(field)}, "
                f"SigmaTau run has {sig.get(field)}; re-time"
            )
        res = saved["seconds"]
    else:
        if opt.input:
            x = read_last_column(opt.input)
            ref = np.loadtxt(OUT / f"input_{key}.txt")
            assert np.array_equal(x, ref), "samples differ from those SigmaTau timed"
        else:
            x = np.loadtxt(OUT / f"input_{key}.txt")
        assert len(x) == sig["N"], f"N = {len(x)} but SigmaTau timed N = {sig['N']}"
        print(
            f"allantools {allantools.__version__}, numpy {np.__version__}, "
            f"Python {platform.python_version()}, N = {len(x)}, tau0 = {opt.tau0} s"
        )
        res, reps_used = {}, {}
        for name, fn in KERNELS.items():
            reps = 1 if opt.input or name in ("mtotdev", "htotdev") else 5
            t = best_of(fn, x, opt.tau0, taus, reps)
            res[name], reps_used[name] = t, reps
            print(f"  {name:<8s} {1e3 * t:12.3f} ms (min of {reps})", flush=True)
        (OUT / f"allantools_{key}.json").write_text(
            json.dumps(
                {
                    "library": f"allantools {allantools.__version__}",
                    "numpy": np.__version__,
                    "python": platform.python_version(),
                    "N": len(x),
                    "tau0": opt.tau0,
                    "m_values": sig["m_values"],
                    "reps": reps_used,
                    "seconds": res,
                },
                indent=2,
            )
            + "\n"
        )

    ad_path = OUT / f"allandeviations_{key}.json"
    ad = json.loads(ad_path.read_text())["seconds"] if ad_path.exists() else None

    print()
    if ad is None:
        print(f"| Kernel | SigmaTau ({sig['threads']} threads) | allantools | Speed-up |")
        print("|---|---:|---:|---:|")
    else:
        print(
            f"| Kernel | SigmaTau ({sig['threads']} threads) | allantools | Speed-up | "
            f"AllanDeviations.jl | Speed-up |"
        )
        print("|---|---:|---:|---:|---:|---:|")
    for name in KERNELS:
        (s_txt, s), (a_txt, a) = fmt(sig["seconds"][name]), fmt(res[name])
        row = f"| {name} | {s_txt} | {a_txt} | {speedup(a, s)} |"
        if ad is not None:
            if name in ad:
                j_txt, j = fmt(ad[name])
                row += f" {j_txt} | {speedup(j, s)} |"
            else:
                row += " — | — |"
        print(row)

    if "seconds_default_call" in sig:
        print()
        print(
            "| Kernel | SigmaTau kernel-only | SigmaTau default call | allantools | "
            "Speed-up (allantools ÷ default call) |"
        )
        print("|---|---:|---:|---:|---:|")
        for name in KERNELS:
            k_txt, _ = fmt(sig["seconds"][name])
            (d_txt, d), (a_txt, a) = fmt(sig["seconds_default_call"][name]), fmt(res[name])
            print(f"| {name} | {k_txt} | {d_txt} | {a_txt} | {speedup(a, d)} |")


if __name__ == "__main__":
    main()
