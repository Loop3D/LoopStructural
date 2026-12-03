"""Fixtures for the native model tests."""

from __future__ import annotations

from collections.abc import Callable, Iterator

import pytest

from LoopStructural import GeologicalModel, LoopStructuralConfig
from tests.model_golden.analytic import make_model

_MISSING = object()


def _set_native_model(value: bool) -> Iterator[None]:
    """Set ``LoopStructuralConfig.native_model`` and restore it afterwards."""
    old = getattr(LoopStructuralConfig, "native_model", _MISSING)
    LoopStructuralConfig.native_model = value
    yield
    if old is _MISSING:
        del LoopStructuralConfig.native_model
    else:
        LoopStructuralConfig.native_model = old


@pytest.fixture(autouse=True)
def native_faults_default(monkeypatch: pytest.MonkeyPatch) -> None:
    """Use the default fault kernel setting.

    ``benchmarks.fault_evaluation.run`` sets the kernel off for the rest of the
    session. A test of the native model needs the kernel on.
    """
    monkeypatch.setattr(LoopStructuralConfig, "native_faults", None)
    monkeypatch.delenv("LOOPSTRUCTURAL_NATIVE_FAULTS", raising=False)


@pytest.fixture
def native_on() -> Iterator[None]:
    """Turn the native model on. Skip if the native class is missing."""
    loop_model_core = pytest.importorskip("loop_model_core")
    if not hasattr(loop_model_core, "NativeModel"):
        pytest.skip("loop_model_core has no NativeModel")
    yield from _set_native_model(True)


@pytest.fixture
def native_off() -> Iterator[None]:
    """Turn the native model off."""
    yield from _set_native_model(False)


@pytest.fixture
def analytic_model() -> Callable[..., GeologicalModel]:
    """Return a factory that builds an analytic model, with an optional solver."""

    def make(name: str, solver: str | None = None) -> GeologicalModel:
        model = make_model(name)
        if solver is not None:
            for feature in model.features:
                builder = getattr(feature, "builder", None)
                if builder is not None:
                    builder.update_build_arguments({"solver": solver})
        model.update()
        return model

    return make
