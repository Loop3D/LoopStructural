"""Tests for the solved-field file of a recipe (spec 012, T016, FR-015, SC-008)."""

import json
from unittest.mock import patch

import numpy as np
import pytest
from loop_interpolation import DiscreteInterpolator

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_schema import RecipeError
from LoopStructural.modelling.features.fold.fold_function._base_fold_rotation_angle import (
    BaseFoldRotationAngleProfile,
)
from tests.fault_evaluation.models import _rows

NELEMENTS = 500
BOX = 1000.0


def _built_model():
    """One fault, two groups and one erosional unconformity."""
    model = GeologicalModel([0, 0, 0], [BOX, BOX, BOX])
    model.data = _rows(1, 1)
    model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    group_0 = model.create_and_add_foliation("group_0", nelements=NELEMENTS)
    model.add_unconformity(group_0, 100.0)
    model.create_and_add_foliation("group_1", nelements=NELEMENTS)
    model.update()
    return model


@pytest.fixture(scope="module")
def built():
    return _built_model()


@pytest.fixture
def points():
    rng = np.random.default_rng(3)
    return rng.random((50, 3)) * BOX


def _unbuilt_model():
    model = GeologicalModel([0, 0, 0], [BOX, BOX, BOX])
    model.data = _rows(1, 1)
    model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    return model


def test_save_writes_a_field_file_with_metadata(built, tmp_path):
    built.save_recipe(tmp_path / "m.yaml", solved_fields=True)
    archive = np.load(tmp_path / "m.fields.npz")
    metadata = json.loads(str(archive["__metadata__"]))
    assert metadata["schema"] == "LoopStructural.SolvedFields"
    assert metadata["version"] == 1
    assert len(metadata["recipe_sha256"]) == 64


def test_load_runs_no_solve_and_gives_the_same_values(built, points, tmp_path):
    expected = built.evaluate_model(points)
    built.save_recipe(tmp_path / "m.yaml", solved_fields=True)
    with patch.object(DiscreteInterpolator, "solve_system", autospec=True) as solve, patch.object(
        BaseFoldRotationAngleProfile, "fit", autospec=True
    ) as fit:
        loaded = GeologicalModel.load_recipe(tmp_path / "m.yaml")
        values = loaded.evaluate_model(points)
    assert solve.call_count == 0
    assert fit.call_count == 0
    np.testing.assert_allclose(values, expected, atol=1e-8 * BOX, rtol=0)


def test_changed_recipe_file_raises_recipe_error(built, tmp_path):
    path = tmp_path / "m.yaml"
    built.save_recipe(path, solved_fields=True)
    text = path.read_text()
    # A valid value changes, so the recipe still validates and only the digest differs.
    assert "displacement: 1.0" in text
    path.write_text(text.replace("displacement: 1.0", "displacement: 2.0", 1))
    with pytest.raises(RecipeError, match="digest|changed"):
        GeologicalModel.load_recipe(path)


def test_save_of_a_model_that_is_not_built_raises_recipe_error(tmp_path):
    with pytest.raises(RecipeError, match="not built"):
        _unbuilt_model().save_recipe(tmp_path / "m.yaml", solved_fields=True)


def test_solved_fields_false_ignores_the_file(built, tmp_path):
    path = tmp_path / "m.yaml"
    built.save_recipe(path, solved_fields=True)
    (tmp_path / "m.fields.npz").write_bytes(b"not an archive")
    # The bad file is not read, so the load does not fail.
    GeologicalModel.load_recipe(path, solved_fields=False)
