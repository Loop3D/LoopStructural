"""Native model against the Python path with block and restored_through."""

from __future__ import annotations

import numpy as np
import pytest


def _both(model, call):
    """Return the result of call(model) with the native model on and off."""
    model._native_model_enabled = True
    on = call()
    assert model._native is not None
    model._native_model_enabled = False
    off = call()
    model._native_model_enabled = None
    return on, off


def _points(model, n=5000):
    low, high = np.asarray(model.bounding_box.origin, float), np.asarray(
        model.bounding_box.maximum, float
    )
    return np.random.default_rng(1).uniform(low, high, (n, 3)), float(np.max(high - low))


def _same(on, off, atol):
    np.testing.assert_allclose(on, off, rtol=0, atol=atol, equal_nan=True)
    assert np.array_equal(np.isnan(on), np.isnan(off))


@pytest.mark.parametrize("name", ["fault_throw", "fault_tip"])
@pytest.mark.parametrize("mode", ["none", 1, -1, 0, "restored"])
def test_block_and_restored_parity(native_on, analytic_model, name, mode):
    """Values and gradients agree for each block side and for restored_through."""
    model = analytic_model(name)
    points, size = _points(model)
    fault = model.faults[0]
    feature = model["strati"]
    kw = {}
    if mode == "restored":
        kw["restored_through"] = (fault,)
    elif mode != "none":
        kw["block"] = {fault.name: mode}
    on, off = _both(model, lambda: feature.evaluate_value(points, **kw))
    _same(on, off, 1e-8 * size)
    on, off = _both(model, lambda: feature.evaluate_gradient(points, **kw))
    _same(on, off, 1e-6 * np.nanmax(np.abs(off)))


@pytest.mark.parametrize("name", ["fault_throw", "fault_tip", "erosional_unconformity"])
def test_model_parity(native_on, analytic_model, name):
    """Ids, model gradient and feature gradients agree."""
    model = analytic_model(name)
    points, _ = _points(model)
    on, off = _both(model, lambda: model.evaluate_model(points))
    assert np.array_equal(on, off)
    on, off = _both(model, lambda: model.evaluate_model_gradient(points))
    _same(on, off, 1e-6 * np.nanmax(np.abs(off)))
    for f in model.features:
        on, off = _both(model, lambda name=f.name: model.evaluate_feature_gradient(name, points))
        _same(on, off, 1e-6 * np.nanmax(np.abs(off)))


def test_call_state_with_hole(native_on, analytic_model):
    """A hole in fault_list gives the Python path."""
    import dataclasses

    from LoopStructural.modelling.core._native_model import _call_state

    model = analytic_model("fault_throw")
    model.evaluate_feature_value("strati", _points(model)[0])
    state = dataclasses.replace(model._native, fault_list=[None])
    assert _call_state(state, {"x": 1}, ()) == (None, None)
