"""Public types and attributes with the native model on (FR-005)."""

from __future__ import annotations

import numpy as np

from LoopStructural.modelling.features import GeologicalFeature
from LoopStructural.modelling.features.fault._fault_segment import FaultSegment


def _points():
    """Return 1000 points in the model box."""
    return np.random.default_rng(0).uniform([0, 0, 0], [1000, 1000, 500], (1000, 3))


def test_feature_public_attributes(native_on, analytic_model):
    """The feature keeps its public types and attributes with the native model on."""
    model = analytic_model("fault_throw")
    strati = model["strati"]
    assert isinstance(strati, GeologicalFeature)
    assert strati.builder is not None
    assert strati.interpolator is not None
    assert isinstance(strati.faults, list)
    assert len(strati.faults) > 0
    assert isinstance(strati.faults[0], FaultSegment)
    assert isinstance(strati.regions, list)


def test_feature_evaluation_matches_model(native_on, analytic_model):
    """Feature value and gradient match the model evaluation, on and off."""
    model = analytic_model("fault_throw")
    strati = model["strati"]
    points = _points()

    model._native_model_enabled = True
    value_on = strati.evaluate_value(points)
    np.testing.assert_array_equal(value_on, model.evaluate_feature_value("strati", points))
    grad_on = strati.evaluate_gradient(points)

    model._native_model_enabled = False
    value_off = strati.evaluate_value(points)
    grad_off = strati.evaluate_gradient(points)

    np.testing.assert_allclose(value_on, value_off, rtol=0, atol=1e-8 * 1000, equal_nan=True)
    np.testing.assert_allclose(
        grad_on, grad_off, rtol=0, atol=1e-6 * np.nanmax(np.abs(grad_off)), equal_nan=True
    )


def test_model_ids_type_and_equal(native_on, analytic_model):
    """The model ids are integers and equal with the native model on and off."""
    model = analytic_model("fault_throw")
    points = _points()

    model._native_model_enabled = True
    ids_on = model.evaluate_model(points)
    model._native_model_enabled = False
    ids_off = model.evaluate_model(points)

    assert np.issubdtype(ids_on.dtype, np.integer)
    np.testing.assert_array_equal(ids_on, ids_off)
