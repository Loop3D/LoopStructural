"""Failed builds keep the last complete state (FR-009)."""

from __future__ import annotations

import dataclasses
import logging

import numpy as np
import pytest

pytestmark = pytest.mark.usefixtures("native_build_on")


class _FailingNative:
    """Proxy of a NativeModel whose build_features raises."""

    def __init__(self, native):
        self._native = native

    def __getattr__(self, name):
        return getattr(self._native, name)

    def build_features(self, *args, **kwargs):
        """Raise RuntimeError, as a failed solve does."""
        raise RuntimeError("test failure")


def _grid(model, n: int = 10) -> np.ndarray:
    """Return a n x n x n grid of points in the bounding box."""
    box = model.bounding_box
    axes = [np.linspace(o, m, n) for o, m in zip(box.origin, box.maximum)]
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)


def test_failed_update_keeps_state(case_model):
    """A failed update keeps evaluate_model. The next update builds."""
    model = case_model("an_fault_throw", True)
    model.update()
    points = _grid(model)
    kept = model.evaluate_model(points)
    builder = model["strati"].builder
    builder.update_build_arguments(
        {"regularisation": builder.build_arguments["regularisation"] * 10}
    )
    state = model._native
    model._native = dataclasses.replace(state, native=_FailingNative(state.native))
    with pytest.raises(RuntimeError):
        model.update()
    np.testing.assert_array_equal(model.evaluate_model(points), kept)
    model._native = state
    model.update()
    assert model._native is not state


def test_no_data_error_type(case_model, caplog):
    """A feature with no data behaves as in the Python build (same exception type or none)."""
    errors, logs = [], []
    for native in (False, True):
        model = case_model("an_fault_throw", native)
        builder = model["strati"].builder
        builder.add_data_from_data_frame(builder.data.iloc[0:0], overwrite=True)
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            try:
                model.update()
                errors.append(None)
            except Exception as error:  # noqa: BLE001
                errors.append(type(error))
        # Both engines must handle the empty feature the same way (not vacuous).
        assert len(builder.data) == 0
        logs.append("Not enough constraints" in caplog.text)
    assert errors[0] is errors[1]
    assert logs == [True, True], logs


def test_not_converged_warning(case_model, caplog):
    """maxiter=1 logs a "did not converge" warning."""
    model = case_model("an_fault_throw", True)
    model["strati"].builder.update_build_arguments({"solver_kwargs": {"maxiter": 1}})
    with caplog.at_level(logging.WARNING):
        model.update()
    assert any("did not converge" in r.getMessage() for r in caplog.records)
