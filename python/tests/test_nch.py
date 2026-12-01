"""N-cornered-hat separation: three-argument form and equivalent matrix form."""

from __future__ import annotations

import numpy as np
import pytest

import sigmatau as st
from sigmatau import PhaseData

MS = [1, 2, 4]


@pytest.fixture(scope="module")
def pairwise():
    """Three independent clocks -> the three cyclic pairwise adev results."""
    clocks = [st.noise_gen(PhaseData, 512, 1.0, sigma1={0: 1e-12}, rng=s) for s in (1, 2, 3)]
    a, b, c = (clk.x for clk in clocks)
    r_ab = st.adev(PhaseData(a - b, 1.0), MS)
    r_bc = st.adev(PhaseData(b - c, 1.0), MS)
    r_ca = st.adev(PhaseData(c - a, 1.0), MS)
    return r_ab, r_bc, r_ca


@pytest.fixture(scope="module")
def hat(pairwise):
    return st.ncornered_hat(*pairwise)


def test_three_argument_form(hat):
    assert len(hat) == 3
    for clock in hat:
        assert clock.dev.size == len(MS)
        assert np.all(np.isfinite(clock.dev))


def test_matrix_form_matches_three_argument(pairwise, hat):
    r_ab, r_bc, r_ca = pairwise
    matrix = [[None, r_ab, None], [None, None, r_bc], [r_ca, None, None]]
    from_matrix = st.ncornered_hat(matrix)
    assert len(from_matrix) == 3
    for a, b in zip(hat, from_matrix, strict=True):
        np.testing.assert_array_equal(a.dev, b.dev)


def test_clock_names(pairwise, hat):
    assert hat.names == ("A", "B", "C")
    named = st.ncornered_hat(*pairwise, names=["a", "b", "c"])
    assert named.names == ("a", "b", "c") and named.method == "hat"
    assert named["b"] is named[1]
    with pytest.raises(KeyError):
        named["d"]
