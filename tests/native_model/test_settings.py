"""The switch of the native model (FR-008)."""

from __future__ import annotations

import logging

import loop_model_core
import numpy as np

from LoopStructural import LoopStructuralConfig

POINTS = np.array([[500.0, 500.0, 250.0], [100.0, 200.0, 300.0]])


def _evaluate(model):
    return model.evaluate_feature_value("strati", POINTS)


def test_setting_false(native_off, analytic_model):
    """The setting False keeps the Python path."""
    model = analytic_model("flat_layers")
    _evaluate(model)
    assert model._native is None


def test_environment_variable(native_on, analytic_model, monkeypatch):
    """The environment variable turns the native model off when the setting is None."""
    monkeypatch.setattr(LoopStructuralConfig, "native_model", None)
    monkeypatch.setenv("LOOPSTRUCTURAL_NATIVE_MODEL", "off")
    model = analytic_model("flat_layers")
    _evaluate(model)
    assert model._native is None


def test_model_override(native_on, analytic_model):
    """The per-model override has priority over the setting."""
    model = analytic_model("flat_layers")
    model._native_model_enabled = False
    _evaluate(model)
    assert model._native is None


def test_version_mismatch(native_on, analytic_model, monkeypatch, caplog):
    """A wrong native version gives one warning and the Python path."""
    from LoopStructural.modelling.core import _native_model

    monkeypatch.setattr(loop_model_core, "NATIVE_MODEL_VERSION", 99)
    monkeypatch.setattr(_native_model, "_version_warned", False, raising=False)
    model = analytic_model("flat_layers")
    with caplog.at_level(logging.WARNING):
        first = _evaluate(model)
        second = _evaluate(model)
    assert model._native is None
    np.testing.assert_array_equal(first, second)
    warnings = [r for r in caplog.records if "version" in r.getMessage().lower()]
    assert len(warnings) == 1
