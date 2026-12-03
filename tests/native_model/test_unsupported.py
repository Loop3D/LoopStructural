"""Features that the native model does not hold, and their dependents (FR-004, FR-007)."""

from __future__ import annotations

import numpy as np

from LoopStructural import LoopStructuralConfig
from LoopStructural.modelling.features import LambdaGeologicalFeature


def _points(model, count: int = 100) -> np.ndarray:
    """Return random points in the bounding box of the model."""
    box = model.bounding_box
    return np.random.default_rng(3).uniform(box.origin, box.maximum, (count, 3))


def _assert_on_off_equal(model) -> None:
    """Check that every feature gives equal values with the setting on and off."""
    points = _points(model)
    size = float(
        np.max(np.asarray(model.bounding_box.maximum) - np.asarray(model.bounding_box.origin))
    )
    names = [f.name for f in model.features]
    on = {name: model.evaluate_feature_value(name, points) for name in names}
    LoopStructuralConfig.native_model = False
    off = {name: model.evaluate_feature_value(name, points) for name in names}
    for name in names:
        np.testing.assert_allclose(
            on[name], off[name], rtol=0, atol=1e-8 * size, equal_nan=True, err_msg=name
        )


def test_fold_is_not_native(native_on, analytic_model):
    """A folded feature has no native index. All values equal on and off."""
    model = analytic_model("fold")
    _assert_on_off_equal(model)
    LoopStructuralConfig.native_model = True
    model.evaluate_feature_value("s0", _points(model))
    assert model._native.features[id(model["s0"])].index is None
    _assert_on_off_equal(model)


def test_lambda_feature(native_on, analytic_model):
    """A model with a lambda feature evaluates with the setting on and off."""
    model = analytic_model("fault_throw")
    model._add_feature(LambdaGeologicalFeature(lambda xyz: xyz[:, 2], name="lambda_z"))
    _assert_on_off_equal(model)


def test_python_profile_fault(native_on, analytic_model):
    """A fault with a Python profile and its dependents go to Python."""
    model = analytic_model("fault_throw")
    fault = model["fault"]
    fault.faultfunction = lambda gx, gy, gz: gx * 0 + 1.0
    model.update()
    LoopStructuralConfig.native_model = True
    model.evaluate_feature_value("strati", _points(model))
    for entry in (model._native.faults[id(fault)], model._native.features[id(model["strati"])]):
        assert entry.index is None
        assert entry.reason
    _assert_on_off_equal(model)
