"""Evaluation and change in two threads (SC-006, FR-009, OP6).

A result that is read while another thread changes the model must be the
result of the old model or the result of the new model. It must not be a mix.
"""

from __future__ import annotations

import threading

import numpy as np
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core import _native_model
from tests.model_golden.analytic import make_model

ATOL = 1e-8 * 1000
RUNS = 100
TIMEOUT = 120.0


def _build(displacement_factor: float = 1.0) -> GeologicalModel:
    """Build the analytic fault model with the solver ``lu`` and a scaled displacement."""
    model = make_model("fault_throw")
    for feature in model.features:
        builder = getattr(feature, "builder", None)
        if builder is not None:
            builder.update_build_arguments({"solver": "lu"})
    model["fault"].displacement *= displacement_factor
    model.update()
    return model


@pytest.fixture(scope="module")
def models():
    """Build the model and the reference model with displacement x 1.5, one time."""
    return _build(), _build(1.5)


@pytest.fixture(scope="module")
def points(models) -> np.ndarray:
    """Return 200 points in the bounding box."""
    box = models[0].bounding_box
    rng = np.random.default_rng(0)
    return box.origin + rng.random((200, 3)) * (box.maximum - box.origin)


@pytest.fixture
def values(native_on, models, points):
    """Return the model and the old and new values of ``strati``."""
    model, reference = models
    old = model.evaluate_feature_value("strati", points)
    new = reference.evaluate_feature_value("strati", points)
    assert not np.allclose(old, new, atol=ATOL, equal_nan=True)
    return model, old, new


def _same(a: np.ndarray, b: np.ndarray) -> bool:
    return bool(np.allclose(a, b, atol=ATOL, equal_nan=True))


def _run(*targets) -> None:
    """Run the targets in threads and raise the first error."""
    errors = []

    def guard(target):
        def run():
            try:
                target()
            except BaseException as error:  # noqa: BLE001 - report it in the main thread
                errors.append(error)

        return run

    threads = [threading.Thread(target=guard(t), daemon=True) for t in targets]
    for t in threads:
        t.start()
    for t in threads:
        t.join(TIMEOUT)
    assert not any(t.is_alive() for t in threads), "a thread did not finish"
    if errors:
        raise errors[0]


def _evaluate_during_change(model, fault, points) -> np.ndarray:
    """Evaluate in one thread while another thread changes the displacement."""
    displacement = fault.displacement
    barrier = threading.Barrier(2)
    result = []

    def evaluate():
        barrier.wait(TIMEOUT)
        result.append(model.evaluate_feature_value("strati", points))

    def change():
        barrier.wait(TIMEOUT)
        fault.displacement = displacement * 1.5
        model.update()

    try:
        _run(evaluate, change)
    finally:
        fault.displacement = displacement
        model.update()
    return result[0]


def test_result_is_old_or_new_during_change(values, points):
    """Evaluation while another thread changes the model gives the old or the new result."""
    model, old, new = values
    for _ in range(RUNS):
        result = _evaluate_during_change(model, model["fault"], points)
        assert _same(result, old) or _same(result, new)
    assert _same(model.evaluate_feature_value("strati", points), old)


def test_running_evaluation_keeps_old_result(values, points, monkeypatch):
    """An evaluation that runs while the model changes gives the old result."""
    model, old, _ = values
    fault = model["fault"]
    displacement = fault.displacement
    original = _native_model._native_feature_values
    started, release = threading.Event(), threading.Event()
    result = []

    def waiting(*args, **kwargs):
        started.set()
        assert release.wait(TIMEOUT)
        return original(*args, **kwargs)

    monkeypatch.setattr(_native_model, "_native_feature_values", waiting)

    def evaluate():
        result.append(model.evaluate_feature_value("strati", points))

    def change():
        assert started.wait(TIMEOUT)
        try:
            fault.displacement = displacement * 1.5
            model.update()
        finally:
            release.set()

    try:
        _run(evaluate, change)
    finally:
        fault.displacement = displacement
        model.update()
    assert _same(result[0], old)


def test_two_evaluations_equal_serial_result(values, points):
    """Two threads that evaluate at the same time each give the serial result."""
    model, old, _ = values
    barrier = threading.Barrier(2)
    results = []

    def evaluate():
        barrier.wait(TIMEOUT)
        results.append(model.evaluate_feature_value("strati", points))

    _run(evaluate, evaluate)
    assert len(results) == 2
    assert all(_same(r, old) for r in results)
