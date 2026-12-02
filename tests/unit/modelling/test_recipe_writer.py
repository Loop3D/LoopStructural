"""Tests for the recipe writer: kinds, fault parts and errors (spec 012, T010)."""

import numpy as np
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_schema import RecipeError, validate_recipe
from LoopStructural.modelling.core._recipe_writer import model_to_recipe
from LoopStructural.modelling.features import LambdaGeologicalFeature
from LoopStructural.modelling.features.fault import CubicFunction, FaultDisplacement, Ones
from tests.fault_evaluation.models import _rows

NELEMENTS = 500


def _model(faults=0, unconformities=0):
    model = GeologicalModel([0, 0, 0], [1000, 1000, 1000])
    model.data = _rows(faults, unconformities)
    return model


def _entry(recipe, name):
    return next(f for f in recipe["model"]["features"] if f["name"] == name)


def test_fault_displacement_profile_keeps_cubic_rows_in_order():
    model = _model(1, 0)
    fault = model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    cubic = CubicFunction()
    cubic.add_cstr(-1.0, 0.0)
    cubic.add_grad(-1.0, 0.5)
    cubic.add_cstr(0.0, 1.0)
    fault.faultfunction = FaultDisplacement(hw=Ones(), fw=cubic)
    recipe = model_to_recipe(model)
    validate_recipe(recipe)
    profile = _entry(recipe, "fault_0")["profile"]
    assert profile["type"] == "displacement"
    composite = profile["gx"]
    assert composite["type"] == "composite"
    assert composite["positive"]["type"] == "ones"
    assert composite["negative"]["constraints"][:3] == [
        {"type": "value", "x": -1.0, "y": 0.0},
        {"type": "gradient", "x": -1.0, "y": 0.5},
        {"type": "value", "x": 0.0, "y": 1.0},
    ]


def test_default_profile_is_base_fault():
    model = _model(1, 0)
    model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    recipe = model_to_recipe(model)
    validate_recipe(recipe)
    entry = _entry(recipe, "fault_0")
    assert entry["kind"] == "fault"
    assert entry["profile"] == {"type": "BaseFault"}


@pytest.mark.parametrize("positive, side", [(True, 1), (False, -1)])
def test_abut_side(positive, side):
    model = _model(2, 0)
    model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    fault_1 = model.create_and_add_fault("fault_1", 1.0, nelements=NELEMENTS)
    fault_1.add_abutting_fault(model["fault_0"], positive=positive)
    recipe = model_to_recipe(model)
    validate_recipe(recipe)
    assert _entry(recipe, "fault_1")["abuts"] == [{"fault": "fault_0", "side": side}]


def test_geometry_updates_are_kept():
    model = _model(1, 0)
    fault = model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    fault.builder.fault_minor_axis = 6.0
    recipe = model_to_recipe(model)
    validate_recipe(recipe)
    assert _entry(recipe, "fault_0")["geometry_updates"] == [{"fault_minor_axis": 6.0}]


def test_erosional_unconformity_gives_entry_and_cut_by():
    model = _model(0, 1)
    model.create_and_add_foliation("group_1", nelements=NELEMENTS)
    group_0 = model.create_and_add_foliation("group_0", nelements=NELEMENTS)
    model.add_unconformity(group_0, 100.0)
    recipe = model_to_recipe(model)
    validate_recipe(recipe)
    assert recipe["model"]["unconformities"] == [
        {"feature": "group_0", "value": 100.0, "type": "erosional"}
    ]
    assert _entry(recipe, "group_1")["cut_by"] == [
        {"feature": "group_0", "value": 100.0, "keep": "below"}
    ]


def test_lambda_feature_is_an_error_that_names_it():
    model = _model(0, 0)
    model._add_feature(LambdaGeologicalFeature(lambda xyz: xyz[:, 0], name="lambda_feature"))
    with pytest.raises(RecipeError, match="lambda_feature"):
        model_to_recipe(model)


def test_dtm_is_an_error():
    model = _model(0, 0)
    model.dtm = lambda xy: np.zeros(len(xy))
    with pytest.raises(RecipeError, match="dtm"):
        model_to_recipe(model)


def test_callable_creation_argument_is_an_error():
    model = _model(0, 0)
    model.create_and_add_foliation("group_0", nelements=NELEMENTS, solver=len)
    with pytest.raises(RecipeError, match="group_0.*solver|solver.*group_0"):
        model_to_recipe(model)


def test_splay_with_user_region_function_is_an_error():
    model = _model(2, 0)
    model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    fault_1 = model.create_and_add_fault("fault_1", 1.0, nelements=NELEMENTS)
    fault_1.splay["fault_0"] = lambda xyz: np.zeros(len(xyz), dtype=bool)
    with pytest.raises(RecipeError, match="fault_1"):
        model_to_recipe(model)


def test_unknown_plain_key_gives_one_warning_and_is_not_written():
    model = _model(0, 0)
    model.create_and_add_foliation("group_0", nelements=NELEMENTS, damp=True)
    with pytest.warns(UserWarning, match="group_0.*damp") as record:
        recipe = model_to_recipe(model)
    assert len([w for w in record if issubclass(w.category, UserWarning)]) == 1
    validate_recipe(recipe)
    assert "damp" not in _entry(recipe, "group_0")["settings"]


def test_folded_feature_keeps_creation_settings_of_original():
    from tests.unit.modelling.test_recipe_hooks import _fold_model

    model = _fold_model()
    frame = model.create_and_add_fold_frame("fold_frame", nelements=1234)
    model.create_and_add_foliation("folded_unit", nelements=1234)
    model.add_fold_to_feature("folded_unit", frame)
    entry = _entry(model_to_recipe(model), "folded_unit")
    assert entry["settings"]["nelements"] == 1234


def test_units_with_the_same_name_keep_their_own_value_range():
    model = _model()
    column = model.stratigraphic_column
    column.add_unit("a", thickness=2.0, id=0)
    column.add_unit("b", thickness=3.0, id=1)
    column.add_unconformity(name="u")
    column.add_unit("b", thickness=np.inf, id=2)
    column.add_unit("c", thickness=np.inf, id=3)
    elements = model_to_recipe(model)["model"]["stratigraphic_column"]["elements"]
    ranges = [(e["name"], e["min_value"], e["max_value"]) for e in elements if "min_value" in e]
    assert ranges[2] == ("b", 2.0, 5.0)
    assert ranges[3] == ("b", -np.inf, 0)
    assert ranges[4][1:] == (0, np.inf)
