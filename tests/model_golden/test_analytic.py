"""Tests of the analytic models of the golden-model suite."""

from __future__ import annotations

import itertools

import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from tests.model_golden import analytic
from tests.model_golden.compare import compare_engines

NAMES = [
    "flat_layers",
    "dipping_plane",
    "fault_throw",
    "fault_tip",
    "erosional_unconformity",
    "fold",
    "fault_splay",
]


@pytest.mark.parametrize("name", NAMES)
def test_analytic_checks(name):
    """Each analytic check is inside its tolerance."""
    model = analytic.make_model(name)
    model.update()
    for item in analytic.check(name, model):
        assert (
            item.error <= item.tolerance
        ), f"{name}: {item.name} error {item.error} tolerance {item.tolerance}"


@pytest.mark.parametrize("name", NAMES)
def test_analytic_reference(name):
    """The reference and python engines agree on each analytic case."""
    report = compare_engines("reference", "python", tier="re-solve", cases=["an_" + name])
    assert report.passed, report.summary()


def test_horizon_depth_linear_field():
    """A field with val = z has its value 100 at depth 100."""
    rows = [
        (x, y, z, z)
        for x, y in itertools.product([100, 500, 900], repeat=2)
        for z in (100, 250, 400)
    ]
    data = pd.DataFrame(rows, columns=["X", "Y", "Z", "val"])
    data["feature_name"] = "strati"
    model = GeologicalModel(analytic.BOX_ORIGIN, analytic.BOX_MAXIMUM)
    model.data = data
    model.create_and_add_foliation("strati")
    model.update()
    depth = analytic.horizon_depth(model, "strati", 100.0, 500.0, 500.0)
    assert abs(depth - 100.0) <= 1.0
