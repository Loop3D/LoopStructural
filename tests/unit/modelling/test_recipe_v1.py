"""Version 1 recipe files must load as before (FR-012, SC-002)."""
import json
import pathlib
import warnings

import pandas as pd
import pytest

from LoopStructural import GeologicalModel

DATA = pathlib.Path(__file__).parent / "data" / "recipe_v1"


def _load(name, monkeypatch):
    # reference.json holds a relative path, so load from the data folder
    monkeypatch.chdir(DATA)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model = GeologicalModel.load_recipe(DATA / name)
    return model, json.loads((DATA / name).read_text()), caught


def _stored_frame(recipe):
    frame = recipe["model"]["data_source"]["dataframe"]
    return pd.DataFrame(frame["data"], index=frame["index"], columns=frame["columns"])


@pytest.mark.parametrize("name", ["inline.json", "features_and_faults.json", "fault.json"])
def test_v1_inline_file_loads_as_before(name, monkeypatch):
    model, recipe, _ = _load(name, monkeypatch)
    stored = recipe["model"]
    assert model.bounding_box.to_dict() == stored["bounding_box"]
    assert model.stratigraphic_column.to_dict() == stored["stratigraphic_column"]
    pd.testing.assert_frame_equal(model.data, _stored_frame(recipe), check_dtype=False)


def test_v1_reference_file_loads_as_before(monkeypatch):
    model, recipe, _ = _load("reference.json", monkeypatch)
    assert model.bounding_box.to_dict() == recipe["model"]["bounding_box"]
    expected = pd.read_csv(DATA / "reference.csv")
    pd.testing.assert_frame_equal(model.data, expected, check_dtype=False)
    assert model.features == []


def test_v1_features_and_faults_keep_fault_names(monkeypatch):
    model, recipe, _ = _load("features_and_faults.json", monkeypatch)
    assert [f.name for f in model.features] == [f["name"] for f in recipe["model"]["features"]]
    assert [f.name for f in model.features] == ["strati", "strati_2"]
    assert [f.name for f in model.features[0].faults] == ["strati_2"]


def test_v1_fault_file_loads_foliations_and_warns_once():
    # The stored file has kind "structural_frame". Make a true v1 "fault" entry in memory.
    recipe = json.loads((DATA / "fault.json").read_text())
    entry = next(f for f in recipe["model"]["features"] if f["name"] == "fault_0")
    entry["kind"] = "fault"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model = GeologicalModel.from_recipe_dict(recipe)
    assert [f.name for f in model.features] == [f["name"] for f in recipe["model"]["features"]]
    # the v1 loader makes foliation-like features for every entry
    assert all(type(f).__name__ == "GeologicalFeature" for f in model.features)
    version_warnings = [
        w for w in caught if issubclass(w.category, UserWarning) and "version 1" in str(w.message)
    ]
    assert len(version_warnings) == 1
