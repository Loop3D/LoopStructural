"""Tests for the revision bump points (D4, FR-006)."""

from __future__ import annotations

import numpy as np
import pytest
from loop_common._revision_counter import current_epoch

from LoopStructural.modelling.features import GeologicalFeature
from LoopStructural.modelling.features.fault._fault_function import CubicFunction

_MODELS: dict = {}


@pytest.fixture
def analytic_model(analytic_model):
    """Build each analytic model once for this file. Each test only reads the epoch."""

    def make(name: str):
        if name not in _MODELS:
            _MODELS[name] = analytic_model(name)
        return _MODELS[name]

    return make


def _stratigraphic(model):
    """Return the last feature of a model that is not a fault."""
    return [f for f in model.features if f not in model.faults][-1]


def _bumped(obj, change) -> None:
    """Run ``change`` and assert that the epoch and ``obj._revision`` grow."""
    epoch = current_epoch()
    revision = obj._revision
    change()
    assert current_epoch() > epoch
    assert obj._revision > revision


def test_class_default_revision():
    assert GeologicalFeature._revision == 0


@pytest.mark.parametrize(
    "name, value",
    [
        ("displacement", 2.0),
        ("steps", 3),
        ("faultfunction", "BaseFault3D"),
    ],
)
def test_fault_attribute(analytic_model, name, value):
    fault = analytic_model("fault_throw").faults[0]
    _bumped(fault, lambda: setattr(fault, name, value))


def test_feature_regions_append(analytic_model):
    feature = _stratigraphic(analytic_model("fault_throw"))
    _bumped(feature, lambda: feature.regions.append(lambda xyz: np.ones(len(xyz), dtype=bool)))


def test_feature_regions_assign(analytic_model):
    feature = _stratigraphic(analytic_model("fault_throw"))
    _bumped(feature, lambda: setattr(feature, "regions", []))
    assert isinstance(feature.regions, list)
    assert issubclass(type(feature.regions), list)


def test_feature_faults_enabled(analytic_model):
    feature = _stratigraphic(analytic_model("fault_throw"))
    _bumped(feature, lambda: setattr(feature, "faults_enabled", False))


def test_unconformity_value(analytic_model):
    model = analytic_model("erosional_unconformity")
    unconformity = next(f for f in model.features if type(f).__name__ == "UnconformityFeature")
    _bumped(unconformity, lambda: setattr(unconformity, "value", 1.0))


def test_builder_up_to_date(analytic_model):
    builder = _stratigraphic(analytic_model("fault_throw")).builder
    _bumped(builder, lambda: setattr(builder, "_up_to_date", False))


def test_builder_up_to_date_same_value(analytic_model):
    builder = _stratigraphic(analytic_model("fault_throw")).builder
    builder._up_to_date = True
    epoch = current_epoch()
    builder._up_to_date = True
    assert current_epoch() == epoch


def test_interpolator_up_to_date(analytic_model):
    interpolator = _stratigraphic(analytic_model("fault_throw")).builder.interpolator
    _bumped(interpolator, lambda: setattr(interpolator, "up_to_date", False))


def test_interpolator_c(analytic_model):
    interpolator = _stratigraphic(analytic_model("fault_throw")).builder.interpolator
    n = len(interpolator.c)
    _bumped(interpolator, lambda: setattr(interpolator, "c", np.zeros(n)))


def test_bounding_box_origin(analytic_model):
    box = analytic_model("fault_throw").bounding_box
    _bumped(box, lambda: setattr(box, "origin", box.origin + 1.0))


def test_bounding_box_nelements(analytic_model):
    box = analytic_model("fault_throw").bounding_box
    _bumped(box, lambda: setattr(box, "nelements", int(box.nelements) // 2))


def test_cubic_function_add_cstr():
    function = CubicFunction()
    _bumped(function, lambda: function.add_cstr(0, 0))
