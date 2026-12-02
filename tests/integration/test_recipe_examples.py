"""Round trip of every example model of spec 008 FR-001 (spec 012, SC-001)."""

from unittest.mock import patch

import pytest
from loop_interpolation import DiscreteInterpolator

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_io import dump_recipe_yaml
from LoopStructural.modelling.core._recipe_schema import RecipeError
from LoopStructural.modelling.features.fold.fold_function._base_fold_rotation_angle import (
    BaseFoldRotationAngleProfile,
)
from tests.integration.recipe_examples import (
    CASES,
    NO_SOLVED_FIELDS_CASES,
    NONDETERMINISTIC_CASES,
    compare_models,
)

pytestmark = pytest.mark.golden_slow


@pytest.mark.parametrize("name", list(CASES))
def test_example_round_trip(name, tmp_path):
    script_model = CASES[name]()
    path = tmp_path / "model.yaml"
    if name in NO_SOLVED_FIELDS_CASES:
        with pytest.raises(RecipeError, match="solved field"):
            script_model.save_recipe(path, solved_fields=True)
        script_model.save_recipe(path)
        loaded = GeologicalModel.load_recipe(path, solved_fields=False)
    else:
        script_model.save_recipe(path, solved_fields=True)

        # Scenario 1: load with the solved fields, no solve, same values.
        with patch.object(DiscreteInterpolator, "solve_system", autospec=True) as solve, patch.object(
            BaseFoldRotationAngleProfile, "fit", autospec=True
        ) as fit:
            loaded = GeologicalModel.load_recipe(path, solved_fields=True)
            compare_models(script_model, loaded)
        assert solve.call_count == 0
        assert fit.call_count == 0

    # Scenario 2: load without the solved fields and build again.
    if name not in NONDETERMINISTIC_CASES:
        rebuilt = GeologicalModel.load_recipe(path, solved_fields=False)
        rebuilt.update()
        compare_models(script_model, rebuilt)

    # Scenario 3: write the loaded model again, the text is equal.
    first = dump_recipe_yaml(script_model.to_recipe_dict())
    assert dump_recipe_yaml(loaded.to_recipe_dict()) == first
