"""Tests for the engine registry (spec 008 story 3)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_io import read_recipe_file
from tests.model_golden import engines


def _save_flat_recipe(directory: Path) -> Path:
    """Save a small flat-layer model as a recipe and return its path."""
    data = pd.DataFrame(
        {
            "X": [5.0, 5.0, 5.0, 5.0],
            "Y": [5.0, 2.0, 8.0, 5.0],
            "Z": [3.0, 3.0, 3.0, 5.0],
            "val": [0.0, 0.0, 0.0, 2.0],
            "feature_name": ["s"] * 4,
        }
    )
    model = GeologicalModel(np.zeros(3), np.full(3, 10.0))
    model.data = data
    model.create_and_add_foliation("s", nelements=1000)
    model.update()
    path = directory / "recipe.yaml"
    model.save_recipe(path)
    return path


def test_builtin_engines_exist() -> None:
    assert {"python", "python-cg", "python-native-solver"} <= set(engines.engine_names())
    for name in ("python", "python-cg", "python-native-solver"):
        assert engines.get_engine(name).name == name


def test_register_existing_name_raises() -> None:
    with pytest.raises(ValueError):
        engines.register_engine(engines.recipe_engine("python"))


def test_register_reference_name_raises() -> None:
    with pytest.raises(ValueError):
        engines.register_engine(engines.Engine("reference", lambda path, solved: None))


def test_get_unknown_engine_lists_names() -> None:
    with pytest.raises(KeyError) as info:
        engines.get_engine("x")
    assert "python" in str(info.value)


def test_python_cg_build_writes_solver_recipe(tmp_path) -> None:
    path = _save_flat_recipe(tmp_path)
    model = engines.get_engine("python-cg").build(path, False)
    assert isinstance(model, GeologicalModel)
    written = read_recipe_file(tmp_path / "recipe.python-cg.yaml")
    features = written["model"]["features"]
    assert features
    assert all(entry["settings"]["solver"] == "cg" for entry in features)


def test_solved_fields_without_fields_file_raises(tmp_path) -> None:
    path = _save_flat_recipe(tmp_path)
    with pytest.raises(FileNotFoundError):
        engines.get_engine("python").build(path, True)
