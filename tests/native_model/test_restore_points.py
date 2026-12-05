"""Restoring the data of a feature that is built in Python with the native snapshot (T025)."""

from __future__ import annotations

import numpy as np

from LoopStructural.modelling.features.fault import FaultSegment


def test_add_data_calls_native_restore(native_on, analytic_model, monkeypatch):
    """add_data_to_interpolator asks the native restore and (vectors stay in Python)."""
    from LoopStructural.modelling.core import _native_model

    model = analytic_model("fault_throw")
    model._native_model_enabled = True
    model.evaluate_feature_value("strati", np.array([model.bounding_box.origin]))
    builder = next(f for f in model.features if f.name == "strati").builder
    calls = []
    real = _native_model.restore_fault_list
    monkeypatch.setattr(
        _native_model, "restore_fault_list", lambda *a, **k: calls.append(1) or real(*a, **k)
    )

    builder.data_added = False
    builder.add_data_to_interpolator()
    assert calls


def test_builder_data_uses_native_restore(native_on, analytic_model, monkeypatch):
    """add_data_to_interpolator restores with the native model, as the Python path does."""
    model = analytic_model("fault_throw")
    model._native_model_enabled = True
    model.evaluate_feature_value("strati", np.array([model.bounding_box.origin]))  # the snapshot
    assert model._native is not None
    builder = next(f for f in model.features if f.name == "strati").builder
    assert builder.faults
    xyz = builder.data.loc[:, ["X", "Y", "Z"]].to_numpy(float)

    from LoopStructural.modelling.core import _native_model

    native = _native_model.restore_fault_list(model, builder.faults, xyz)
    assert native is not None

    def no_python(*a, **k):
        raise AssertionError("per-fault Python restore")

    monkeypatch.setattr(FaultSegment, "apply_to_points", no_python)
    got = _native_model.restore_fault_list(model, builder.faults, xyz)
    monkeypatch.undo()

    model._native_model_enabled = False
    from LoopStructural.utils._fault_block import restore_through

    expected = restore_through(xyz, builder.faults)
    box = float(
        np.max(np.asarray(model.bounding_box.maximum) - np.asarray(model.bounding_box.origin))
    )
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-9 * box)
    assert not np.allclose(xyz, expected)  # the faults move the data


def test_stale_snapshot_uses_python(native_on, analytic_model):
    """Without a snapshot the function answers None (Python path)."""
    from LoopStructural.modelling.core import _native_model

    model = analytic_model("fault_throw")
    model._native = None
    builder = next(f for f in model.features if f.name == "strati").builder
    assert _native_model.restore_fault_list(model, builder.faults, np.zeros((2, 3))) is None
