"""Refolded fold (type 2 interference) with a separate direction and distance."""

import numpy as np
import pytest

from scripts.validation.refolded_folds import CASES, build, evaluate, make_data


@pytest.fixture(scope="module")
def errors():
    case = CASES["type 2"]
    data, axes = make_data(case, n1=60, n0=90, noise=3.0, seed=0)
    result = {}
    for method in ("mean axis", "direction, distance"):
        _, _, s1, s0 = build(case, data, axes, method, nelements=4000)
        result[method] = evaluate(case, s1, s0, n=500)
        result[method]["model"] = s1, s0
    return result


def test_direction_distance_finds_the_folded_fold_axis(errors):
    # one constant axis cannot follow the F1 axis around the F2 fold
    assert errors["mean axis"]["F1 axis median"] > 20
    assert errors["direction, distance"]["F1 axis median"] < 5
    assert errors["direction, distance"]["S0 of fold median"] < 8


def test_distance_agrees_with_the_traced_path(errors):
    s1, _ = errors["direction, distance"]["model"]
    p = np.random.default_rng(1).uniform([1, 1, 1], [9, 9, 5], (100, 3))
    path = s1[1].path_distance(p)
    assert np.isfinite(path).mean() > 0.9
    assert np.nanpercentile(np.abs(path - s1[1].evaluate_value(p)), 90) < 0.2
