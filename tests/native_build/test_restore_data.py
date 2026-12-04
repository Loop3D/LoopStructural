"""Data restore of the native build equals the Python data (FR-002)."""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.usefixtures("native_build_on")

# 1e-9 of the box size s = 1000.
# Fault fields come from different solvers (cg and native), each within its own tolerance.
ATOL = 1e-3


def _data(model) -> dict:
    """Return a copy of ``interpolator.data`` for each foliation of the model."""
    out = {}
    for feature in model.features:
        builder = getattr(feature, "builder", None)
        interpolator = getattr(builder, "interpolator", None)
        if interpolator is None or not getattr(interpolator, "data", None):
            continue
        out[feature.name] = {k: np.array(v, dtype=float) for k, v in interpolator.data.items()}
    return out


@pytest.mark.parametrize("case_id", ["an_fault_throw", "an_fault_tip"])
def test_restored_data_equal(case_model, case_id):
    """Native restore gives the arrays of the Python build for each family."""
    python = case_model(case_id, False)
    python.update()
    native = case_model(case_id, True)
    native.update()
    expected, found = _data(python), _data(native)
    assert expected
    assert set(found) == set(expected)
    for name, families in expected.items():
        for family, array in families.items():
            assert family in found[name], (name, family)
            np.testing.assert_allclose(found[name][family], array, rtol=0, atol=ATOL)
