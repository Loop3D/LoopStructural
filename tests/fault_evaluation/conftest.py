"""Fixtures for the fault evaluation tests."""

from __future__ import annotations

import os

import pytest

from LoopStructural import LoopStructuralConfig

PYTHON_PATH_MODULES = (
    "test_context",
    "test_gradient_context",
    "test_memory",
    "test_concurrency",
    "test_no_retention",
    "test_fault_frame_lookup",
)


@pytest.fixture(autouse=True)
def _python_path_for_internals(request, monkeypatch):
    """Turn off the native fault kernel for the internal path tests.

    Parameters
    ----------
    request : pytest.FixtureRequest
        The request of the test that uses this fixture.
    monkeypatch : pytest.MonkeyPatch
        Patches the configuration for the duration of the test.

    Notes
    -----
    These tests count or patch calls of the Python path
    (``FaultSegment.apply_to_points`` or the grid lookups). The native
    path does not make these calls. See spec 007 plan, Answers, T016.
    """
    # Only the modules in PYTHON_PATH_MODULES use the Python path.
    module_name = request.module.__name__.rsplit(".", 1)[-1]
    if module_name in PYTHON_PATH_MODULES:
        # The native path does not call apply_to_points. Use Python here.
        monkeypatch.setattr(LoopStructuralConfig, "native_faults", False)


@pytest.fixture(autouse=True)
def _native_model_for_native_path_tests(request, monkeypatch):
    """Turn the native model on for the tests of the native path, whatever the environment."""
    module_name = request.module.__name__.rsplit(".", 1)[-1]
    if module_name.startswith("test_native_"):
        monkeypatch.setattr(LoopStructuralConfig, "native_model", True)


@pytest.fixture(autouse=True)
def _keep_native_settings(monkeypatch):
    """Undo the global native settings that the benchmark runner (``run.py``) writes."""
    monkeypatch.setattr(LoopStructuralConfig, "native_faults", LoopStructuralConfig.native_faults)
    # Setting the variable first makes monkeypatch delete it again at the end of the test.
    if "LOOPSTRUCTURAL_NATIVE_FAULTS" not in os.environ:
        monkeypatch.setenv("LOOPSTRUCTURAL_NATIVE_FAULTS", "")
        monkeypatch.delenv("LOOPSTRUCTURAL_NATIVE_FAULTS")
    else:
        monkeypatch.setenv(
            "LOOPSTRUCTURAL_NATIVE_FAULTS", os.environ["LOOPSTRUCTURAL_NATIVE_FAULTS"]
        )
