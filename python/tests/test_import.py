"""Public surface resolves and the version/introspection helpers work."""

from __future__ import annotations

import pytest

import sigmatau as st
from sigmatau import ensemble, julia_version, sigmatau_jl_version


@pytest.mark.parametrize("name", st.__all__, ids=st.__all__)
def test_public_name_resolves(name):
    assert getattr(st, name, None) is not None


def test_all_is_complete():
    # 120 public names, per the packaged contract.
    assert len(st.__all__) == 120


@pytest.mark.parametrize(
    "name",
    [
        "ClockModel",
        "HoldoverPrediction",
        "HoldoverResult",
        "NoiseFit",
        "clock_model",
        "holdover",
        "noise_fit",
        "process_noise",
        "state_transition",
    ],
)
def test_ensemble_exports_resolve_to_public_objects(name):
    assert getattr(ensemble, name) is getattr(st, name)


def test_version_matches_julia_package():
    # The wrapper's version moves in lockstep with SigmaTau.jl's.
    assert st.__version__ == sigmatau_jl_version()


def test_julia_version_nonempty():
    assert isinstance(julia_version(), str)
    assert julia_version()


def test_sigmatau_jl_version_nonempty():
    assert isinstance(sigmatau_jl_version(), str)
    assert sigmatau_jl_version()
