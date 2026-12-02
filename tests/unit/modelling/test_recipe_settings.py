"""One changed setting for each of FR-001 to FR-007 (spec 012, T018, SC-004).

Each test writes a recipe from a small script model, changes one value in
the recipe dict, loads it and compares it with a second script that makes
the same change.
"""

import copy
import warnings

import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.datasets import load_noddy_single_fold
from LoopStructural.modelling.features import StructuralFrame
from LoopStructural.modelling.features.fault import CubicFunction, FaultDisplacement, Ones
from LoopStructural.utils import NegativeRegion, PositiveRegion
from tests.fault_evaluation.models import _rows

NELEMENTS = 500
BOX = 1000.0
TOLERANCE = 1e-8 * BOX
XYZ = np.random.default_rng(1).uniform(50.0, 950.0, (300, 3)) * [1, 1, -1]


def _model(faults=0, unconformities=0):
    model = GeologicalModel([0, 0, -BOX], [BOX, BOX, 0])
    model.data = _rows(faults, unconformities)
    return model


def _fold_model():
    """Noddy fold data with the feature names of the fold tests."""
    data, bounds = load_noddy_single_fold()
    data["feature_name"] = data["feature_name"].replace({"s1": "fold_frame", "s0": "folded_unit"})
    model = GeologicalModel(bounds[0], bounds[1])
    model.data = data
    return model


def _values(model):
    """Return the values of every feature, and the unit ids, at the test points."""
    xyz = XYZ if model.bounding_box.maximum[0] == BOX else _fold_points(model)
    result = []
    for feature in model.features:
        parts = [feature[i] for i in range(3)] if isinstance(feature, StructuralFrame) else [feature]
        result += [(feature.name, p.evaluate_value(xyz)) for p in parts]
    result.append(("units", model.evaluate_model(xyz).astype(float)))
    return result


def _fold_points(model):
    box = model.bounding_box
    rng = np.random.default_rng(2)
    return box.origin + rng.uniform(0.05, 0.95, (300, 3)) * (box.maximum - box.origin)


def _difference(a, b):
    """Largest difference of two models; a different NaN pattern is infinite."""
    worst = 0.0
    for (name_a, va), (name_b, vb) in zip(_values(a), _values(b)):
        assert name_a == name_b
        if not np.array_equal(np.isnan(va), np.isnan(vb)):
            return np.inf
        ok = ~np.isnan(va)
        if ok.any():
            worst = max(worst, float(np.max(np.abs(va[ok] - vb[ok]))))
    return worst


def _check(build, base, new, edit):
    """Change one value in the recipe and compare with a script that changes it."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        base_model = build(base)
        recipe = copy.deepcopy(base_model.to_recipe_dict())
        assert recipe["version"] == 2
        edit(recipe, new)
        loaded = GeologicalModel.from_recipe_dict(recipe)
        loaded.update(progressbar=False)
        expected = build(new)
        expected.update(progressbar=False)
        base_model.update(progressbar=False)
    # the same change must reach the loaded model ...
    tolerance = TOLERANCE if loaded.bounding_box.maximum[0] == BOX else 1e-8 * float(
        np.max(loaded.bounding_box.maximum - loaded.bounding_box.origin)
    )
    assert _difference(loaded, expected) <= tolerance
    # ... and the change must have an effect, so the test can fail
    assert _difference(base_model, expected) > tolerance


def _entry(recipe, name):
    return next(f for f in recipe["model"]["features"] if f["name"] == name)


# FR-001: a foliation setting


def test_foliation_regularisation():
    def build(value):
        model = _model(0, 0)
        model.create_and_add_foliation("group_0", nelements=NELEMENTS, regularisation=value)
        return model

    _check(
        build,
        0.5,
        20.0,
        lambda r, v: _entry(r, "group_0")["settings"].__setitem__("regularisation", v),
    )


# FR-002: fault displacement, steps and a displacement profile point


def _fault_model(displacement=300.0, steps=10, profile_y=None):
    model = _model(1, 0)
    fault = model.create_and_add_fault("fault_0", displacement, nelements=NELEMENTS)
    fault.steps = steps
    if profile_y is not None:
        cubic = CubicFunction()
        cubic.add_cstr(-1.0, 0.0)
        cubic.add_grad(-1.0, 0.5)
        cubic.add_cstr(0.0, profile_y)
        fault.faultfunction = FaultDisplacement(hw=Ones(), fw=cubic)
    model.create_and_add_foliation("group_0", nelements=NELEMENTS)
    return model


def test_fault_displacement():
    _check(
        lambda v: _fault_model(displacement=v),
        300.0,
        500.0,
        lambda r, v: _entry(r, "fault_0").__setitem__("displacement", v),
    )


def test_fault_steps():
    _check(
        # a large displacement makes the number of steps matter
        lambda v: _fault_model(displacement=900.0, steps=v),
        10,
        1,
        lambda r, v: _entry(r, "fault_0").__setitem__("steps", v),
    )


def test_fault_cubic_profile_point():
    def edit(recipe, value):
        rows = _entry(recipe, "fault_0")["profile"]["gx"]["negative"]["constraints"]
        rows[2]["y"] = value

    _check(lambda v: _fault_model(profile_y=v), 1.0, 0.2, edit)


# FR-003: the faults of a foliation are an explicit list


def test_foliation_faults_list():
    def build(names):
        model = _model(2, 0)
        faults = [model.create_and_add_fault(f"fault_{i}", 40.0, nelements=NELEMENTS) for i in (0, 1)]
        chosen = [f for f in faults if f.name in names]
        model.create_and_add_foliation("group_0", nelements=NELEMENTS, faults=chosen)
        return model

    _check(
        build,
        ["fault_0", "fault_1"],
        ["fault_1"],
        lambda r, v: _entry(r, "group_0").__setitem__("faults", list(v)),
    )


# FR-004: the value of an erosional and of an onlap unconformity


@pytest.mark.parametrize("kind, method", [("erosional", "add_unconformity"), ("onlap", "add_onlap_unconformity")])
def test_unconformity_value(kind, method):
    def build(value):
        model = _model(0, 1)
        group_0 = model.create_and_add_foliation("group_0", nelements=NELEMENTS)
        getattr(model, method)(group_0, value)
        model.create_and_add_foliation("group_1", nelements=NELEMENTS)
        return model

    def edit(recipe, value):
        (conformity,) = recipe["model"]["unconformities"]
        assert conformity["type"] == kind
        conformity["value"] = value
        # the features that it cuts name the same value
        for entry in recipe["model"]["features"]:
            for cut in entry.get("cut_by", []):
                if cut["feature"] == "group_0":
                    cut["value"] = value

    _check(build, 100.0, 50.0, edit)


# FR-005: fold settings of a folded foliation and of a fold block


# fit the profiles with the given wavelengths: no variogram estimate
FIT = {"axis_calculate_wavelength": False, "limb_calculate_wavelength": False}
FOLD_AXIS = [-6.51626577e-06, -5.00013645e-01, -8.66017526e-01]


def _folded_foliation(limb_wl):
    model = _fold_model()
    frame = model.create_and_add_fold_frame("fold_frame", nelements=1000)
    model.create_and_add_folded_foliation(
        "folded_unit", fold_frame=frame, nelements=1000,
        fold_axis=FOLD_AXIS, axis_wl=4000.0, **FIT, limb_wl=limb_wl,
    )
    return model


def _fold_block(limb_wl):
    model = _fold_model()
    frame = model.create_and_add_fold_frame("fold_frame", nelements=1000)
    model.create_and_add_foliation("folded_unit", nelements=1000)
    model.add_fold_to_feature("folded_unit", frame, fold_axis=FOLD_AXIS, axis_wl=4000.0, **FIT, limb_wl=limb_wl)
    return model


def test_folded_foliation_limb_wl():
    _check(
        _folded_foliation,
        4000.0,
        6000.0,
        lambda r, v: _entry(r, "folded_unit")["settings"].__setitem__("limb_wl", v),
    )


def test_fold_block_limb_wl():
    _check(
        _fold_block,
        4000.0,
        6000.0,
        lambda r, v: _entry(r, "folded_unit")["fold"]["settings"].__setitem__("limb_wl", v),
    )


# FR-006: a frame block of a foliation


def test_frame_block_buffer():
    def build(value):
        model = _model(0, 0)
        model.create_and_add_foliation("group_0", nelements=NELEMENTS)
        model.convert_feature_to_structural_frame("group_0", buffer=value)
        return model

    _check(
        build,
        0.1,
        0.6,
        lambda r, v: _entry(r, "group_0")["frame"]["settings"].__setitem__("buffer", v),
    )


# FR-007: a unit value and a region


def test_unit_max_value():
    def build(value):
        model = _model(0, 0)
        model.create_and_add_foliation("group_0", nelements=NELEMENTS)
        column = model.stratigraphic_column
        column.clear(basement=False)
        lower = column.add_unit("lower", thickness=50.0)
        column.add_unit("upper", thickness=50.0)
        column.group_mapping["Group_0"] = "group_0"
        lower.max_value = value
        return model

    def edit(recipe, value):
        elements = recipe["model"]["stratigraphic_column"]["elements"]
        next(e for e in elements if e["name"] == "lower")["max_value"] = value

    _check(build, 50.0, 70.0, edit)


@pytest.mark.parametrize("base, new", [("positive", "negative")])
def test_region_kind(base, new):
    classes = {"positive": PositiveRegion, "negative": NegativeRegion}

    def build(kind):
        model = _model(1, 0)
        fault = model.create_and_add_fault("fault_0", 40.0, nelements=NELEMENTS)
        group = model.create_and_add_foliation("group_0", nelements=NELEMENTS, faults=[])
        group.add_region(classes[kind](fault))
        return model

    def edit(recipe, kind):
        (region,) = _entry(recipe, "group_0")["regions"]
        region["kind"] = kind

    _check(build, base, new, edit)
