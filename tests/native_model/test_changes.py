"""Change scenarios: change a built model, call ``update()``, then evaluate again.

The changed model must give the same results as a model that is built from
the start with the change (SC-005, FR-012, OP5).
"""

from __future__ import annotations

from typing import Callable

import numpy as np
import pytest
from loop_interpolation import DiscreteInterpolator

from LoopStructural import GeologicalModel, LoopStructuralConfig
from LoopStructural.modelling.features import UnconformityFeature
from LoopStructural.modelling.features.fault._fault_function import smooth_peak
from tests.model_golden.analytic import make_model
from tests.model_golden.measures import capture, compare_results

Change = Callable[[GeologicalModel], None]


def _fault_displacement(model: GeologicalModel) -> None:
    """Multiply the displacement of the fault by 1.5."""
    model["fault"].displacement *= 1.5


def _value_point(model: GeologicalModel) -> None:
    """Change one value point of ``strati``."""
    builder = model["strati"].builder
    data = builder.data.copy()
    row = data["val"].first_valid_index()
    data.loc[row, "val"] += 5.0
    builder.add_data_from_data_frame(data, overwrite=True)


def _regularisation(model: GeologicalModel) -> None:
    """Multiply the regularisation of ``strati`` by 10."""
    builder = model["strati"].builder
    builder.update_build_arguments(
        {"regularisation": builder.build_arguments["regularisation"] * 10}
    )


def _fault_profile(model: GeologicalModel) -> None:
    """Set the profile ``gz`` of the fault to ``smooth_peak``."""
    model["fault"].faultfunction.gz = smooth_peak


def _unconformity_value(model: GeologicalModel) -> None:
    """Add 10 to the value of the unconformity."""
    (unconformity,) = [f for f in model.features if isinstance(f, UnconformityFeature)]
    unconformity.value += 10.0


# name -> (analytic model, change)
CHANGES: dict[str, tuple[str, Change]] = {
    "fault_displacement": ("fault_throw", _fault_displacement),
    "value_point": ("flat_layers", _value_point),
    "regularisation": ("flat_layers", _regularisation),
    "fault_profile": ("fault_throw", _fault_profile),
    "unconformity_value": ("erosional_unconformity", _unconformity_value),
}


def _built_from_start(name: str, change: Change) -> GeologicalModel:
    """Return a model that has the change before its first build (solver ``lu``)."""
    model = make_model(name)
    for feature in model.features:
        builder = getattr(feature, "builder", None)
        if builder is not None:
            builder.update_build_arguments({"solver": "lu"})
    change(model)
    model.update()
    return model


def _compare(case: str, a: GeologicalModel, b: GeologicalModel) -> None:
    """Assert that all same-field records of the two models pass."""
    records = compare_results(case, "same-field", capture(a), capture(b), a, b)
    bad = [r for r in records if r.status != "pass"]
    assert not bad, bad


@pytest.mark.parametrize("change_name", list(CHANGES))
def test_change_equals_fresh_build(change_name, native_on, analytic_model):
    """A changed and updated model equals a model that is built with the change."""
    name, change = CHANGES[change_name]
    a = analytic_model(name, solver="lu")
    capture(a)  # evaluate before the change, so that the native model exists
    change(a)
    a.update()
    _compare(change_name, a, _built_from_start(name, change))


@pytest.mark.parametrize("change_name", list(CHANGES))
def test_change_native_on_equals_off(change_name, native_on, analytic_model):
    """After a change, the native model and the Python path give the same results."""
    name, change = CHANGES[change_name]
    a = analytic_model(name, solver="lu")
    capture(a)
    change(a)
    a.update()
    on = capture(a)
    LoopStructuralConfig.native_model = False  # the fixture restores the setting
    off = capture(a)
    records = compare_results(change_name, "same-field", on, off, a, a)
    bad = [r for r in records if r.status != "pass"]
    assert not bad, bad


def test_unconformity_change_solves_no_field(native_on, analytic_model, monkeypatch):
    """A change of an unconformity value does not solve a field again."""
    name, change = CHANGES["unconformity_value"]
    a = analytic_model(name, solver="lu")
    capture(a)
    solves = []
    original = DiscreteInterpolator.solve_system

    def counting(self, *args, **kwargs):
        solves.append(self)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(DiscreteInterpolator, "solve_system", counting)
    change(a)
    a.update()
    assert solves == []


def test_node_array_is_read_only(native_on, analytic_model):
    """A write into the node array after an evaluation raises ``ValueError`` (OP4)."""
    model = analytic_model("flat_layers", solver="lu")
    model.evaluate_feature_value("strati", np.array([[500.0, 500.0, 250.0]]))
    with pytest.raises(ValueError):
        model["strati"].interpolator.c[0] = 1.0
