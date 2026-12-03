"""Native evaluation of the analytic cases (FR-002)."""

from __future__ import annotations

import numpy as np
import pytest

from tests.model_golden.compare import compare_engines
from tests.model_golden.engines import ENGINES

CASES = [
    "an_flat_layers",
    "an_dipping_plane",
    "an_fault_throw",
    "an_fault_tip",
    "an_erosional_unconformity",
]

# Remove this mark in T015, when the engines are registered.
needs_engines = pytest.mark.skipif(
    "native-model" not in ENGINES or "python-evaluation" not in ENGINES,
    reason="The engines of spec 009 are not registered",
)


@needs_engines
@pytest.mark.parametrize("case", CASES)
def test_same_field(native_on, case):
    """The native model and the Python path give the same field."""
    report = compare_engines("python-evaluation", "native-model", tier="same-field", cases=[case])
    assert report.passed, report.summary()


def _points(model):
    """Return points in the box, outside the box and NaN points."""
    box = model.bounding_box
    low, high = np.asarray(box.origin, float), np.asarray(box.maximum, float)
    inside = np.random.default_rng(1).uniform(low, high, (200, 3))
    outside = np.array([high + 100.0, low - 100.0, [low[0] - 5.0, high[1], high[2] + 5.0]])
    nan = np.array([[np.nan, low[1], low[2]], [low[0], np.nan, np.nan]])
    return np.vstack([inside, outside, nan])


def test_nan_and_outside_points_equal(native_on, analytic_model):
    """NaN points and points outside the box give the same result on and off."""
    model = analytic_model("fault_throw")
    points = _points(model)
    model._native_model_enabled = True
    on = model.evaluate_feature_value("strati", points)
    model._native_model_enabled = False
    off = model.evaluate_feature_value("strati", points)
    np.testing.assert_allclose(on, off, rtol=0, atol=1e-8 * 1000, equal_nan=True)
    assert np.array_equal(np.isnan(on), np.isnan(off))


def test_native_state_is_made(native_on, analytic_model):
    """One native call makes the native state."""
    model = analytic_model("flat_layers")
    model._native_model_enabled = True
    model.evaluate_feature_value("strati", _points(model))
    assert model._native is not None
