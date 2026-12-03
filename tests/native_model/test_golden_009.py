"""Golden comparison of the native model against the Python path (SC-001)."""

from __future__ import annotations

import shutil

import numpy as np
import pytest

from LoopStructural.modelling.core._recipe_io import (
    read_recipe_file,
    save_solved_fields,
    solved_fields_path,
)
from tests.model_golden.cases import CASES_DIR, load_stage
from tests.model_golden.compare import compare_engines
from tests.model_golden.engines import get_engine

pytestmark = pytest.mark.golden_slow


def test_stage_009_same_field(native_on):
    """The native model and the Python path give the same field for stage 009."""
    cases = list(load_stage("009").cases)
    report = compare_engines("python-evaluation", "native-model", tier="same-field", cases=cases, stage="009")
    assert report.passed, report.summary()


# Cases that the surface_distance measure of spec 008 cannot compare (known limit).
MEASURE_LIMIT_CASES = [
    "ex_advanced_1_map_with_faults",
    "ex_basic_7_fault_parameters_b",
    "ex_basic_7_fault_parameters_d",
    "ex_fault_1_faulted_intrusion",
    "ex_fold_1_folded_foliation",
]


@pytest.mark.parametrize("case", MEASURE_LIMIT_CASES)
def test_measure_limit_cases_direct(native_on, tmp_path, case):
    """Values, gradients and ids are equal with the native model on and off."""
    recipe = tmp_path / "recipe.yaml"
    for name in ("recipe.yaml", "data.csv"):
        shutil.copy(CASES_DIR / case / name, tmp_path / name)
    model = get_engine("python").build(recipe, False)
    save_solved_fields(model, solved_fields_path(recipe), read_recipe_file(recipe))
    off = get_engine("python-evaluation").build(recipe, True)
    on = get_engine("native-model").build(recipe, True)
    low, high = np.asarray(off.bounding_box.origin, float), np.asarray(off.bounding_box.maximum, float)
    points = np.random.default_rng(1).uniform(low, high, (20000, 3))
    tol = 1e-8 * float(np.max(high - low))
    for name in [f.name for f in off.features]:
        a, b = off.evaluate_feature_value(name, points), on.evaluate_feature_value(name, points)
        np.testing.assert_allclose(b, a, rtol=0, atol=tol, equal_nan=True)
        assert np.array_equal(np.isnan(a), np.isnan(b))
        a, b = off.evaluate_feature_gradient(name, points), on.evaluate_feature_gradient(name, points)
        np.testing.assert_allclose(b, a, rtol=0, atol=1e-6 * np.nanmax(np.abs(a)), equal_nan=True)
        assert np.array_equal(np.isnan(a), np.isnan(b))
    assert np.array_equal(off.evaluate_model(points), on.evaluate_model(points))
    a, b = off.evaluate_model_gradient(points), on.evaluate_model_gradient(points)
    np.testing.assert_allclose(b, a, rtol=0, atol=1e-6 * np.nanmax(np.abs(a)), equal_nan=True)
    assert np.array_equal(np.isnan(a), np.isnan(b))
    assert on._native is not None
