"""Update, warm start and builder edits of the native build (D13, FR-004, FR-005, FR-008)."""

import itertools

import pytest

from LoopStructural import GeologicalModel
from tests.model_golden import analytic
from tests.model_golden.measures import capture, compare_results

pytestmark = pytest.mark.usefixtures("native_build_on")


def _model() -> GeologicalModel:
    """Return the fault-throw model with a second foliation, not built."""
    rows = analytic._fault_rows(lambda y: True, analytic._THROW)
    pts = [(x, y, 400.0) for x, y in itertools.product(analytic._XY, analytic._XY)]
    rows += analytic._value_rows("upper", pts, [0.0] * len(pts))
    model = analytic._new_model(rows)
    profile = analytic.FaultDisplacement(
        gx=analytic.Composite(analytic.Ones(), analytic.Zeros()),
        gy=analytic.Ones(),
        gz=analytic.Ones(),
        scale=1.0,
    )
    fault = model.create_and_add_fault(
        "fault",
        100.0,
        fault_center=analytic._FAULT_CENTRE,
        fault_normal_vector=analytic._FAULT_NORMAL,
        fault_slip_vector=(0.5, 0.0, -analytic._SIN60),
        major_axis=2000.0,
        minor_axis=1000.0,
        intermediate_axis=2000.0,
        faultfunction=profile,
    )
    model.create_and_add_foliation("strati", faults=[fault])
    model.create_and_add_foliation("upper", faults=[fault])
    return model


@pytest.fixture
def built(monkeypatch):
    """Return the built model and the list of names that the write-back saw."""
    from LoopStructural.modelling.core import _native_build

    names = []
    original = _native_build.write_back

    def spy(builder, report):
        names.append(report["name"])
        return original(builder, report)

    monkeypatch.setattr(_native_build, "write_back", spy)
    model = _model()
    model.update()
    names.clear()
    return model, names


def _weight(model) -> float:
    return model["strati"].builder.build_arguments.get("regularisation", 1.0)


def test_update_builds_only_changed_feature_warm(built):
    model, names = built
    weight = _weight(model) * 1.1
    model["strati"].builder.update_build_arguments({"regularisation": weight})
    model.update()
    assert names == ["strati"]
    warm = model["strati"].interpolator.latest_native_report
    assert warm["warm_start"] is True

    # A new model built from the start with the new weight needs more iterations.
    fresh = _model()
    fresh["strati"].builder.update_build_arguments({"regularisation": weight})
    fresh.update()
    cold = fresh["strati"].interpolator.latest_native_report
    assert cold["warm_start"] is False
    assert warm["iterations"] < cold["iterations"]

    # The re-solve measures of the two models agree.
    records = compare_results("update", "re-solve", capture(fresh), capture(model), fresh, model)
    assert [r for r in records if r.status in ("fail", "error")] == []


def test_interpolator_weight_change_rebuilds(built):
    model, names = built
    model["upper"].interpolator.interpolation_weights["cpw"] *= 2.0
    model.update()
    assert "upper" in names
