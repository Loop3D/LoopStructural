"""Settings that the native build does not support use the Python build (FR-007, SC-006)."""

from __future__ import annotations

import logging

import numpy as np
import pytest

from LoopStructural.modelling.features import LambdaGeologicalFeature
from LoopStructural.utils import PositiveRegion

pytestmark = pytest.mark.usefixtures("native_build_on")


def _grid(model, n: int = 10) -> np.ndarray:
    """Return a n x n x n grid of points in the bounding box."""
    box = model.bounding_box
    axes = [np.linspace(o, m, n) for o, m in zip(box.origin, box.maximum)]
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)


def _records(caplog, *words: str):
    """Return the log records whose message holds all of the words."""
    return [r for r in caplog.records if all(w in r.getMessage().lower() for w in words)]


def _region_model(case_model, native: bool):
    """Return an_fault_throw with a PositiveRegion of the fault on strati."""
    model = case_model("an_fault_throw", native)
    model["strati"].add_region(PositiveRegion(model["fault"]))
    return model


def _change(model) -> None:
    """Multiply the regularisation of strati by 1.1."""
    builder = model["strati"].builder
    builder.update_build_arguments(
        {"regularisation": builder.build_arguments["regularisation"] * 1.1}
    )


def test_region_logs_once(case_model, caplog):
    """A region on strati gives one log line. A later update adds none."""
    model = _region_model(case_model, True)
    with caplog.at_level(logging.INFO):
        model.update()
    assert len(_records(caplog, "strati", "region")) == 1
    caplog.clear()
    with caplog.at_level(logging.INFO):
        _change(model)
        model.update()
    assert not _records(caplog, "strati", "region")


def test_region_matches_python(case_model):
    """The Python fallback gives the same model as the Python build."""
    native = _region_model(case_model, True)
    native.update()
    python = _region_model(case_model, False)
    python.update()
    points = _grid(native)
    same = native.evaluate_model(points) == python.evaluate_model(points)
    assert same.mean() > 0.98


def test_lu_solver_logs_solver(case_model, caplog):
    """solver="lu" on strati uses the Python build and logs "solver"."""
    model = case_model("an_fault_throw", True)
    model["strati"].builder.update_build_arguments({"solver": "lu"})
    with caplog.at_level(logging.INFO):
        model.update()
    assert _records(caplog, "strati", "solver")


def test_lambda_feature(case_model):
    """A lambda feature is evaluated as before."""
    model = case_model("an_fault_throw", True)
    model.update()
    model._add_feature(LambdaGeologicalFeature(lambda xyz: xyz[:, 2], name="lambda_z"))
    model.update()
    points = _grid(model, 4)
    np.testing.assert_allclose(model.evaluate_feature_value("lambda_z", points), points[:, 2])
