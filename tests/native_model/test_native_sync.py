"""Regression test: a sync that advances the epoch checks every entry of the state."""

from __future__ import annotations

import numpy as np

from LoopStructural import LoopStructuralConfig
from LoopStructural.modelling.features.fault._fault_function import (
    Composite,
    FaultDisplacement,
    Ones,
    Zeros,
)
from tests.model_golden import analytic as an


def test_sync_without_features_keeps_old_entries_fresh(native_on, analytic_model):
    """model_ids (no feature in the sync) must not hide a change of ``strati``."""
    model = analytic_model("fault_throw", solver="lu")
    pts = model.bounding_box.regular_grid((6, 6, 6))
    model["strati"].evaluate_value(pts)  # strati is now in the state
    model["fault"].displacement *= 1.5
    model.update()
    model.evaluate_model(pts)  # syncs with no feature; advances the epoch
    on = model["strati"].evaluate_value(pts)
    LoopStructuralConfig.native_model = False  # the fixture restores the setting
    off = model["strati"].evaluate_value(pts)
    np.testing.assert_allclose(on, off, equal_nan=True, atol=1e-8)


def _two_fault_model():
    """Return a model with ``fault``, ``fault2`` and ``strati`` faulted by ``fault``."""
    rows = an._fault_rows(lambda y: True, an._THROW)
    rows += [
        dict(r, X=r["X"] - 250.0, feature_name="fault2")
        for r in rows
        if r["feature_name"] == "fault"
    ]
    model = an._new_model(rows)
    kwargs = dict(
        fault_normal_vector=an._FAULT_NORMAL,
        fault_slip_vector=(0.5, 0.0, -an._SIN60),
        major_axis=2000.0,
        minor_axis=1000.0,
        intermediate_axis=2000.0,
    )

    def function():
        return FaultDisplacement(gx=Composite(Ones(), Zeros()), gy=Ones(), gz=Ones(), scale=1.0)

    model.create_and_add_fault(
        "fault2", 80.0, fault_center=(250.0, 500.0, 250.0), faultfunction=function(), **kwargs
    )
    fault = model.create_and_add_fault(
        "fault", 100.0, fault_center=an._FAULT_CENTRE, faults=[], faultfunction=function(), **kwargs
    )
    model.create_and_add_foliation("strati", faults=[fault])
    model.update()
    return model


def test_cutter_added_after_native_copy(native_on):
    """A new cutter of a fault changes the restore order of its dependent features."""
    model = _two_fault_model()
    points = np.random.default_rng(0).uniform([0, 0, 0], [1000, 1000, 500], (500, 3))
    model["strati"].evaluate_value(points)  # the native copy is made
    model["fault"].builder.add_fault(model["fault2"])  # no update() call
    native = model["strati"].evaluate_value(points)
    LoopStructuralConfig.native_model = False  # the fixture restores the setting
    python = model["strati"].evaluate_value(points)
    np.testing.assert_allclose(native, python, rtol=0, atol=1e-6, equal_nan=True)
