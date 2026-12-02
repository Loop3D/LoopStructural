"""Tests for the recipe loader, the build order and the load errors (spec 012, T012)."""

import copy

import numpy as np
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_loader import build_order, model_from_recipe
from LoopStructural.modelling.core._recipe_schema import RecipeError, validate_recipe
from tests.fault_evaluation.models import _rows

SETTINGS = {"nelements": 500}


def _frame(rows):
    """Write a data frame as an inline data source."""
    return {"kind": "inline", "dataframe": rows.to_dict(orient="split")}


def _recipe(features, data=None):
    return {
        "schema": "LoopStructural.GeologicalModelRecipe",
        "version": 2,
        "model": {
            "bounding_box": {
                "origin": [0.0, 0.0, 0.0],
                "maximum": [1000.0, 1000.0, 1000.0],
                "nsteps": [10, 10, 10],
            },
            "stratigraphic_column": {"elements": [], "group_mapping": {}},
            "data_source": data,
            "position_tolerance": None,
            "features": features,
            "unconformities": [],
        },
    }


def _fault(name="fault_0"):
    return {"name": name, "kind": "fault", "displacement": 10.0, "settings": dict(SETTINGS)}


def _foliation(name="group_0", faults=()):
    return {"name": name, "kind": "foliation", "faults": list(faults), "settings": dict(SETTINGS)}


def _fault_recipe(order):
    entries = {"fault_0": _fault(), "group_0": _foliation(faults=["fault_0"])}
    return _recipe([entries[n] for n in order], _frame(_rows(1, 0)))


def _names(recipe):
    return [f["name"] for f in recipe["model"]["features"]]


def test_order_puts_the_fault_before_the_feature_it_cuts():
    recipe = _fault_recipe(["group_0", "fault_0"])
    assert build_order(validate_recipe(recipe)) == ["fault_0", "group_0"]


def test_valid_file_order_is_kept():
    recipe = _recipe([_fault("fault_1"), _fault("fault_0"), _foliation("group_0", ["fault_0"])])
    assert build_order(validate_recipe(recipe)) == ["fault_1", "fault_0", "group_0"]


def test_reversed_file_order_gives_the_same_model():
    xyz = np.random.default_rng(0).uniform(100, 900, (20, 3))
    values = []
    for order in (["fault_0", "group_0"], ["group_0", "fault_0"]):
        model = model_from_recipe(GeologicalModel, _fault_recipe(order))
        values.append(model["group_0"].evaluate_value(xyz))
    np.testing.assert_allclose(values[0], values[1])


def test_loaded_model_is_not_built():
    model = model_from_recipe(GeologicalModel, _fault_recipe(["fault_0", "group_0"]))
    # up_to_date is a method (always truthy) and calling it would build the model, so check the flag itself
    assert not model["group_0"].builder._up_to_date


def test_cycle_names_the_cycle():
    a = {**_foliation("a"), "cut_by": [{"feature": "b", "value": 0.0, "keep": "below"}]}
    b = {**_foliation("b"), "cut_by": [{"feature": "a", "value": 0.0, "keep": "below"}]}
    with pytest.raises(RecipeError, match="cycle of relations"):
        build_order(validate_recipe(_recipe([a, b])))


def test_unknown_fault_names_the_place():
    recipe = _recipe([_fault(), _foliation("group_0", ["fault_9"])])
    with pytest.raises(RecipeError) as error:
        build_order(validate_recipe(recipe))
    assert "model.features[1] (group_0).faults[0]" in str(error.value)


def test_newer_version_names_both_versions():
    recipe = _fault_recipe(["fault_0", "group_0"])
    recipe["version"] = 3
    with pytest.raises(RecipeError, match="3") as error:
        model_from_recipe(GeologicalModel, recipe)
    assert "2" in str(error.value)


def test_missing_reference_csv_names_the_path(tmp_path):
    recipe = _fault_recipe(["fault_0", "group_0"])
    recipe["model"]["data_source"] = {"kind": "reference", "path": "absent.csv"}
    with pytest.raises(FileNotFoundError, match="absent.csv"):
        model_from_recipe(GeologicalModel, recipe, base_path=tmp_path)


def test_relative_csv_reads_from_base_path(tmp_path):
    _rows(1, 0).to_csv(tmp_path / "data.csv", index=False)
    recipe = _fault_recipe(["fault_0", "group_0"])
    recipe["model"]["data_source"] = {"kind": "reference", "path": "data.csv"}
    model = model_from_recipe(GeologicalModel, recipe, base_path=tmp_path)
    assert model["group_0"] is not None


def test_feature_with_no_data_is_an_error():
    recipe = _recipe([_foliation("group_0")], _frame(_rows(1, 0)))
    with pytest.raises(RecipeError, match="no data for this feature") as error:
        model_from_recipe(GeologicalModel, _rename(recipe, "group_0", "group_7"))
    assert "group_7" in str(error.value)


def _rename(recipe, old, new):
    """Rename a feature so that the data has no rows for it."""
    recipe = copy.deepcopy(recipe)
    for entry in recipe["model"]["features"]:
        if entry["name"] == old:
            entry["name"] = new
    return recipe
