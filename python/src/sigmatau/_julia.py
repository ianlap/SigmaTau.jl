"""Embedded Julia runtime bootstrap for SigmaTau.jl via juliacall."""

from __future__ import annotations

import functools
import os
import sys
import warnings

if "juliacall" in sys.modules:
    warnings.warn(
        "juliacall was imported before sigmatau, so sigmatau could not "
        "configure it (PYTHON_JULIACALL_HANDLE_SIGNALS=yes, "
        "PYTHON_JULIACALL_THREADS=auto); Ctrl-C during a Julia call may crash "
        "the process, and the threaded kernels may run serial.",
        stacklevel=2,
    )
else:
    if os.environ.get("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes") != "yes":
        warnings.warn(
            "PYTHON_JULIACALL_HANDLE_SIGNALS="
            f"{os.environ['PYTHON_JULIACALL_HANDLE_SIGNALS']!r}; sigmatau "
            "expects 'yes': Ctrl-C during a Julia call may crash the process.",
            stacklevel=2,
        )
    os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")
    os.environ.setdefault("PYTHON_JULIACALL_THREADS", "auto")

import juliacall  # noqa: E402
from juliacall import JuliaError  # noqa: E402

jl = juliacall.newmodule("SigmaTauPy") # private namespace keeps SigmaTau exports out of Main
jl.seval("using SigmaTau")
jl.seval("import Random")

Char = jl.seval("Char")
VecF64 = jl.seval("Vector{Float64}")
VecInt = jl.seval("Vector{Int}")
VecStr = jl.seval("Vector{String}")
VecResult = jl.seval("Vector{StabilityResult}")
DictIntF64 = jl.seval("Dict{Int,Float64}")
_to_syms = jl.seval("v -> Symbol.(v)") # Vector{String} -> Vector{Symbol}

_make_result = jl.seval("""
    (dt, tau, dev, noise, lo, hi, edf, neff, tau0, n, confidence) -> StabilityResult(
        Symbol(dt), tau, dev, noise,
        [(lo = l, hi = h) for (l, h) in zip(lo, hi)], edf, neff, tau0, n, confidence)
""")

_err_info = jl.seval("""
    e -> e isa ArgumentError ? ("value", e.msg) :
         e isa DomainError   ? ("value", sprint(showerror, e)) :
         e isa KeyError      ? ("key",   sprint(showerror, e)) :
         e isa MethodError   ? ("type",  sprint(showerror, e)) :
         e isa SystemError   ? ("os",    sprint(showerror, e)) :
         e isa Base.IOError  ? ("os",    sprint(showerror, e)) :
                               ("other", "")
""")

_PY_ERR = {"value": ValueError, "key": KeyError, "type": TypeError, "os": OSError}


def _map_errors(fn):
    """Translate Julia exceptions to native Python types, preserving `exc.julia_error`."""

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except JuliaError as exc:
            kind, msg = _err_info(exc.exception)
            if kind == "other":
                raise
            err = _PY_ERR[kind](str(msg))
            err.julia_error = exc
            raise err from None

    return wrapper


def julia_version() -> str:
    """Version of the embedded Julia runtime."""
    return str(jl.seval("string(VERSION)"))


def sigmatau_jl_version() -> str:
    """Version of the underlying SigmaTau.jl package."""
    return str(jl.seval("string(pkgversion(SigmaTau))"))
