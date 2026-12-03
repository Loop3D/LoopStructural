"""Splay rows of the native build (C-004, FR-012)."""

from __future__ import annotations

import logging

import numpy as np
import pytest
from loop_interpolation import _native

from tests.model_golden.compare import compare_engines

pytestmark = pytest.mark.usefixtures("native_build_on")

ATOL = 1e-9 * 1000.0


def _python_rows(case_model, monkeypatch) -> dict:
    """Return the equality rows of the Python build, copied before the solve."""
    seen = {}
    solve = _native.solve

    def spy(interpolator, *args, **kwargs):
        rows = getattr(interpolator, "_native_equality", {})
        for name, (nodes, values, _w) in rows.items():
            seen[name] = (np.array(nodes, float), np.array(values, float))
        return solve(interpolator, *args, **kwargs)

    monkeypatch.setattr(_native, "solve", spy)
    model = case_model("an_fault_splay", False)
    model["fault_b"].builder.builders[0].interpolator.solver = "native"
    model.update()
    return seen


def test_native_splay_rows_equal_python(case_model, monkeypatch):
    """Nodes and values of fault_a_equality are equal in both builds."""
    expected = _python_rows(case_model, monkeypatch)["fault_a_equality"]
    native = case_model("an_fault_splay", True)
    native.update()
    # The native build keeps the rows it solved with in _native_equality (write-back).
    rows = native["fault_b"].builder.builders[0].interpolator._native_equality["fault_a_equality"]
    np.testing.assert_allclose(np.asarray(rows[0], float), expected[0], rtol=0, atol=ATOL)
    np.testing.assert_allclose(np.asarray(rows[1], float), expected[1], rtol=0, atol=ATOL)


def test_splay_passes_re_solve():
    """The native build passes the re-solve tier for the splay case."""
    report = compare_engines(
        "python-build", "native-build", tier="re-solve", cases=["an_fault_splay"]
    )
    assert report.passed, report.summary()


def test_custom_splay_region_uses_python(case_model, caplog):
    """A custom splay region function gives the Python build, reason "splay region"."""
    model = case_model("an_fault_splay", True)
    fault_a = model["fault_a"]
    model["fault_b"].builder.add_splay(fault_a, splay_region=lambda xyz: np.ones(len(xyz), bool))
    with caplog.at_level(logging.INFO):
        model.update()
    assert any("splay region" in r.getMessage() for r in caplog.records)
