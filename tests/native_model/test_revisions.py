"""Tests for the revision bump points (D4, FR-006)."""

from __future__ import annotations

import dill as pickle  # lambdas in the interpolator need dill
import numpy as np
import pytest
from loop_common._revision_counter import current_epoch

from LoopStructural.modelling.core import _native_model
from LoopStructural.modelling.core._change_tracking import _RevisionList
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


def test_second_call_does_not_sync(native_on, analytic_model, monkeypatch):
    """After a warm-up call, an evaluation neither syncs nor advances the epoch (FR-003)."""
    model = analytic_model("fault_throw")
    points = np.random.default_rng(0).uniform([0, 0, 0], [1000, 1000, 500], (3, 3))
    model["strati"].evaluate_value(points)
    model.evaluate_model(points)
    model["strati"].evaluate_gradient(points)
    epoch = current_epoch()
    calls = []
    monkeypatch.setattr(_native_model, "_sync", lambda *args: calls.append(args))
    model["strati"].evaluate_value(points)
    model.evaluate_model(points)
    model["strati"].evaluate_gradient(points)
    assert current_epoch() == epoch
    assert not calls


@pytest.mark.parametrize(
    "method, args",
    [
        ("append", (1,)),
        ("extend", ([1],)),
        ("insert", (0, 1)),
        ("remove", (0,)),
        ("pop", ()),
        ("clear", ()),
        ("__setitem__", (0, 5)),
        ("__delitem__", (0,)),
        ("__iadd__", ([1],)),
        ("sort", ()),
        ("reverse", ()),
    ],
)
def test_revision_list_bumps_owner(analytic_model, method, args):
    """Each method of ``_RevisionList`` that changes the list bumps its owner."""
    owner = _stratigraphic(analytic_model("fault_throw"))
    values = _RevisionList([0, 2], owner=owner)
    _bumped(owner, lambda: getattr(values, method)(*args))


def test_old_pickle_has_revision_zero(analytic_model):
    """A state without ``_revision`` loads with revision 0."""
    feature = _stratigraphic(analytic_model("fault_throw"))
    state = {k: v for k, v in feature.__dict__.items() if k != "_revision"}
    loaded = GeologicalFeature.__new__(type(feature))
    loaded.__setstate__(state)
    assert loaded._revision == 0
    assert pickle.loads(pickle.dumps(feature))._revision == feature._revision


def test_unbuilt_feature_raises(native_on, analytic_model, monkeypatch):
    """A feature whose build fails raises on the native path as on the Python path."""
    model = analytic_model("fault_throw")
    points = np.random.default_rng(0).uniform([0, 0, 0], [1000, 1000, 500], (3, 3))
    feature = model["strati"]
    feature.evaluate_value(points)

    def fail(*args, **kwargs):
        raise RuntimeError("build failed")

    monkeypatch.setattr(feature.builder, "build", fail)
    feature.builder._up_to_date = False
    with pytest.raises(RuntimeError, match="build failed"):
        feature.evaluate_value(points)
