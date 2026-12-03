"""Regression test: a sync that advances the epoch checks every entry of the state."""

from __future__ import annotations

import numpy as np

from LoopStructural import LoopStructuralConfig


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
