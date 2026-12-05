"""Restoring the data of a feature that is built in Python with the native snapshot (T025)."""

from __future__ import annotations

import numpy as np

from LoopStructural.modelling.features.fault import FaultSegment


def test_add_data_calls_native_restore(native_on, analytic_model, monkeypatch):
    """add_data_to_interpolator restores points and vectors with the native model, as Python does."""
    from LoopStructural.modelling.core import _native_model

    model = analytic_model("fault_throw")
    model._native_model_enabled = True
    model.evaluate_feature_value("strati", np.array([model.bounding_box.origin]))
    builder = next(f for f in model.features if f.name == "strati").builder
    calls, results = [], []
    for name in ("restore_fault_list", "restore_fault_step"):
        real = getattr(_native_model, name)

        def spy(*a, _real=real, **k):
            calls.append(1)
            results.append(_real(*a, **k))
            return results[-1]

        monkeypatch.setattr(_native_model, name, spy)

    builder.data_added = False
    builder.add_data_to_interpolator()
    assert calls and all(r is not None for r in results)
    native = builder.data.loc[:, builder.data.columns].copy()

    monkeypatch.undo()
    model._native_model_enabled = False
    builder.data_added = False
    builder.add_data_to_interpolator()
    np.testing.assert_allclose(
        native.select_dtypes("number").to_numpy(float),
        builder.data.loc[:, native.select_dtypes("number").columns].to_numpy(float),
        rtol=0,
        atol=1e-9 * float(np.max(model.bounding_box.maximum - model.bounding_box.origin)),
        equal_nan=True,
    )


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


def _chain_model(native_on):
    """Return a model with ``fault`` cut by ``fault2`` and a snapshot that holds both."""
    from LoopStructural.modelling.features.fault._fault_function import (
        Composite,
        FaultDisplacement,
        Ones,
        Zeros,
    )
    from tests.model_golden import analytic as an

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

    cutter = model.create_and_add_fault(
        "fault2", 80.0, fault_center=(250.0, 500.0, 250.0), faultfunction=function(), **kwargs
    )
    fault = model.create_and_add_fault(
        "fault",
        100.0,
        fault_center=an._FAULT_CENTRE,
        faults=[cutter],
        faultfunction=function(),
        **kwargs,
    )
    model.create_and_add_foliation("strati", faults=[fault])
    model.update()
    model._native_model_enabled = True
    model.evaluate_feature_value("strati", np.array([model.bounding_box.origin]))
    assert model._native is not None
    return model


def test_fault_step_equals_python(native_on):
    """move and rotate of each step of a chain equal apply_to_points / apply_to_vectors."""
    from LoopStructural.modelling.features.builders._geological_feature_builder import (
        _native_step,
    )
    from LoopStructural.utils._fault_block import cutters_first, with_cutters

    model = _chain_model(native_on)
    faults = model["strati"].builder.faults
    order = cutters_first(with_cutters(faults))
    assert len(order) == 2
    box = float(np.max(np.asarray(model.bounding_box.maximum) - model.bounding_box.origin))
    rng = np.random.default_rng(1)
    lo, hi = model.bounding_box.origin, model.bounding_box.maximum
    xyz = rng.uniform(lo, hi, (50, 3))
    xyz[3] = np.nan
    vec = rng.normal(size=(50, 3))
    vec[7] = np.nan
    both = np.hstack((xyz, vec))
    done = ()
    for f in order:
        move, rotate = _native_step(model, f, done)
        kwargs = {"restored_through": done} if done else {}
        np.testing.assert_allclose(
            move(xyz), f.apply_to_points(xyz, **kwargs), rtol=0, atol=1e-9 * box, equal_nan=True
        )
        np.testing.assert_allclose(
            rotate(both),
            f.apply_to_vectors(both, **kwargs),
            rtol=0,
            atol=1e-9 * box,
            equal_nan=True,
        )
        xyz = f.apply_to_points(xyz, **kwargs)
        both = np.hstack((xyz, vec))
        done = done + (f,)


def test_restore_fault_step_none_cases(native_on):
    """None if a cutter is not restored yet, and if the snapshot is stale."""
    from LoopStructural.modelling.core._native_model import restore_fault_step
    from LoopStructural.utils._fault_block import cutters_first, with_cutters

    model = _chain_model(native_on)
    cutter, fault = cutters_first(with_cutters(model["strati"].builder.faults))
    xyz = np.array([model.bounding_box.origin + 100.0])
    assert restore_fault_step(model, cutter, xyz, ()) is not None
    assert restore_fault_step(model, fault, xyz, (cutter,)) is not None
    assert restore_fault_step(model, fault, xyz, ()) is None  # cutter not in done
    model["fault2"].displacement *= 1.5  # a change: the epoch moves on, the snapshot is old
    assert restore_fault_step(model, cutter, xyz, ()) is None
