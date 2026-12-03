"""Golden gate of the native build (SC-001)."""

import pytest

from tests.model_golden.compare import compare_engines

pytestmark = [pytest.mark.golden_slow, pytest.mark.usefixtures("native_build_on")]


def test_stage_010_re_solve():
    """The native build passes the re-solve tier for all cases of stage 010."""
    report = compare_engines("python-build", "native-build", tier="re-solve", stage="010")
    assert report.passed, report.summary()
