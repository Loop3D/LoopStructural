"""Native build of a model: golden cases, one call, build order (US1, FR-003)."""

from __future__ import annotations

import pytest

from tests.model_golden.compare import compare_engines

pytestmark = pytest.mark.usefixtures("native_build_on")

CASES = [
    "an_flat_layers",
    "an_dipping_plane",
    "an_fault_throw",
    "an_fault_tip",
    "an_erosional_unconformity",
]


@pytest.mark.parametrize("case_id", CASES)
def test_native_build_passes_re_solve(case_id):
    """The native build passes the re-solve tier against the Python build."""
    report = compare_engines("python-build", "native-build", tier="re-solve", cases=[case_id])
    assert report.passed, report.summary()


class _CountingNative:
    """Proxy of a NativeModel that counts build_features calls."""

    def __init__(self, native, calls):
        self._native = native
        self._calls = calls

    def __getattr__(self, name):
        return getattr(self._native, name)

    def build_features(self, *args, **kwargs):
        """Count the call and run the real build."""
        self._calls.append(args)
        return self._native.build_features(*args, **kwargs)


def test_one_build_call_and_fault_first(case_model, monkeypatch):
    """One build_features call builds the model. A fault is built before its foliation."""
    # Import here: the modules exist after the build task.
    from LoopStructural.modelling.core import _native_build, _native_model

    calls, order = [], []
    make = _native_model._make_native
    monkeypatch.setattr(
        _native_model, "_make_native", lambda *a, **k: _CountingNative(make(*a, **k), calls)
    )
    write_back = _native_build.write_back

    def spy(builder, report):
        order.append(report["name"])
        return write_back(builder, report)

    monkeypatch.setattr(_native_build, "write_back", spy)
    model = case_model("an_fault_throw", True)
    model.update()
    assert len(calls) == 1
    assert order
    fault = [n for n in order if "fault" in n]
    assert fault and order.index(fault[0]) < order.index("strati")
