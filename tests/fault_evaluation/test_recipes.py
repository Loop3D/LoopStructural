"""Round trip of the 20 fault evaluation models as recipes (spec 012, SC-003)."""

from unittest.mock import patch

import pytest
from loop_interpolation import DiscreteInterpolator

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_io import dump_recipe_yaml
from LoopStructural.modelling.features.fold.fold_function._base_fold_rotation_angle import (
    BaseFoldRotationAngleProfile,
)
from tests.fault_evaluation.models import _build_recipe, model_names
from tests.integration.recipe_examples import compare_models

NAMES = [name for name in model_names() if name != "plugin"]


@pytest.mark.parametrize("name", NAMES)
def test_fault_model_recipe_round_trip(name, tmp_path):
    model = _build_recipe(name, solve=True)
    path = tmp_path / "r.yaml"
    model.save_recipe(path, solved_fields=True)

    # Scenario 1: load the solved fields. No solve and no fit may run.
    with patch.object(DiscreteInterpolator, "solve_system", autospec=True) as solve, patch.object(
        BaseFoldRotationAngleProfile, "fit", autospec=True
    ) as fit:
        loaded = GeologicalModel.load_recipe(path, solved_fields=True)
        compare_models(model, loaded)
    assert solve.call_count == 0
    assert fit.call_count == 0

    # Scenario 2: load without the fields and build again.
    rebuilt = GeologicalModel.load_recipe(path, solved_fields=False)
    rebuilt.update()
    compare_models(model, rebuilt)

    # Scenario 3: the loaded model writes the same text.
    assert dump_recipe_yaml(loaded.to_recipe_dict()) == dump_recipe_yaml(model.to_recipe_dict())
