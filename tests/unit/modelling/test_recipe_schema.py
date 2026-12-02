"""Tests of the version 2 recipe schema: checks, error places, published file."""

import copy
import json
from pathlib import Path

import pytest

import LoopStructural.modelling.core as core
from LoopStructural.modelling.core._recipe_schema import (
    RecipeError,
    recipe_json_schema,
    validate_recipe,
)


def _recipe(*features):
    return {
        "schema": "LoopStructural.GeologicalModelRecipe",
        "version": 2,
        "model": {
            "bounding_box": {
                "origin": [0.0, 0.0, -1000.0],
                "maximum": [1000.0, 1000.0, 0.0],
                "nsteps": [50, 50, 25],
            },
            "stratigraphic_column": {"elements": [], "group_mapping": {}},
            "data_source": None,
            "position_tolerance": None,
            "features": list(features),
            "unconformities": [],
        },
    }


def _strati(**extra):
    entry = {
        "name": "strati",
        "kind": "foliation",
        "settings": {"nelements": 1000, "regularisation": 1},
    }
    entry.update(extra)
    return entry


def _fault(**extra):
    entry = {"name": "f", "kind": "fault", "displacement": 10.0}
    entry.update(extra)
    return entry


def test_minimal_recipe_is_valid_and_keeps_int():
    recipe = validate_recipe(_recipe(_strati()))
    settings = recipe.model.features[0].settings
    assert settings.regularisation == 1
    assert isinstance(settings.regularisation, int)
    assert isinstance(settings.nelements, int)


def test_unknown_settings_key_names_its_place():
    entry = _strati()
    entry["settings"]["regularisaton"] = 1
    with pytest.raises(RecipeError) as err:
        validate_recipe(_recipe(entry))
    assert "model.features[0] (strati).settings.regularisaton: unknown key" in str(err.value)


def test_missing_fault_displacement_names_its_place():
    entry = _fault()
    del entry["displacement"]
    with pytest.raises(RecipeError) as err:
        validate_recipe(_recipe(_strati(), entry))
    assert "model.features[1] (f).displacement: missing key" in str(err.value)


def test_published_schema_file_matches_function():
    path = Path(core.__file__).parent / "recipe_v2.schema.json"
    assert json.loads(path.read_text()) == recipe_json_schema()


def test_settings_definitions_are_closed():
    defs = recipe_json_schema()["$defs"]
    names = [n for n in defs if n.endswith("Settings")] + ["SolverKwargs", "FoldWeights"]
    for name in names:
        assert defs[name].get("additionalProperties") is False, name


def test_fold_and_frame_together_fail():
    entry = _strati(
        fold={"fold_frame": "ff", "settings": {}},
        frame={"settings": {}},
    )
    with pytest.raises(RecipeError):
        validate_recipe(copy.deepcopy(_recipe(entry)))
