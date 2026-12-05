"""Tests of grids, captured results, records and tiers (FR-003, FR-004)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from tests.model_golden import measures
from tests.model_golden.measures import (
    TIERS,
    CaseResult,
    capture,
    cell_centres,
    compare_results,
)


def _data(shift: float = 0.0) -> pd.DataFrame:
    """Return foliation data with ``val = z - shift`` on three planes."""
    xs = np.linspace(100, 900, 5)
    rows = [
        [x, y, z, z - shift, np.nan, np.nan, np.nan, "strati"]
        for z in (100.0, 200.0, 300.0)
        for x in xs
        for y in xs
    ]
    rows.append([500.0, 500.0, 250.0, np.nan, 0.0, 0.0, 1.0, "strati"])
    return pd.DataFrame(rows, columns=["X", "Y", "Z", "val", "nx", "ny", "nz", "feature_name"])


def _model(shift: float = 0.0) -> GeologicalModel:
    """Build a small model with one foliation."""
    model = GeologicalModel([0, 0, 0], [1000, 1000, 500])
    model.set_model_data(_data(shift))
    model.create_and_add_foliation("strati", nelements=2000)
    # Units give ids that change along z, at about z = 150 and z = 250.
    for name, thickness in (("a", 150.0), ("b", 100.0), ("c", 250.0)):
        model.stratigraphic_column.add_unit(name, thickness=thickness)
    model.stratigraphic_column.group_mapping["Group_0"] = "strati"
    model.update()
    return model


@pytest.fixture(scope="module")
def model_a() -> GeologicalModel:
    """Return the base model."""
    return _model()


@pytest.fixture(scope="module")
def result_a(model_a) -> CaseResult:
    """Return the captured base model."""
    return capture(model_a)


def test_cell_centres_order(model_a) -> None:
    """The 8 centres are in ``ij`` order with ``x`` slowest."""
    xyz = cell_centres(model_a, (2, 2, 2))
    expected = [[x, y, z] for x in (250, 750) for y in (250, 750) for z in (125, 375)]
    assert xyz.shape == (8, 3)
    np.testing.assert_allclose(xyz, expected)


def test_capture_shapes_and_surfaces(model_a, result_a) -> None:
    """Capture gives the grid, levels and bounded surfaces."""
    assert result_a.ids.shape == (100, 100, 50)
    assert result_a.box_size == pytest.approx(1000.0)
    assert result_a.levels["strati"]
    assert result_a.surfaces
    feature = model_a["strati"]
    for key, vertices in result_a.surfaces.items():
        assert vertices.shape[1] == 3
        assert 0 < len(vertices) <= 2000
        level = float(key.split("@")[1])
        err = np.abs(feature.evaluate_value(vertices) - level)
        assert np.nanmax(err) < 20.0


def test_shift_fails_surface_distance(model_a, result_a) -> None:
    """A shift of 5 gives a surface distance near 5 and status fail."""
    model_b = _model(shift=5.0)
    result_b = capture(model_b, levels=result_a.levels)
    records = compare_results("shift", "re-solve", result_a, result_b, model_a, model_b)
    dist = [r for r in records if r.measure == "surface_distance"]
    assert dist
    assert all(r.tier == "re-solve" for r in dist)
    assert max(r.difference for r in dist) == pytest.approx(5.0, abs=1.5)
    assert any(r.status == "fail" and r.tolerance == pytest.approx(1.0) for r in dist)


def test_same_field_all_pass(model_a, result_a) -> None:
    """The same model twice gives only pass records."""
    result_b = capture(model_a, levels=result_a.levels)
    records = compare_results("same", "same-field", result_a, result_b, model_a, model_a)
    assert records
    assert {r.status for r in records} == {"pass"}


def _with_ids(result: CaseResult, ids: np.ndarray) -> CaseResult:
    """Return a copy of a result with other ids."""
    return CaseResult(
        result.box_size,
        ids,
        result.nan,
        result.levels,
        result.surfaces,
        result.misfit,
        result.displacement,
    )


def _agreement(records):
    """Return the model-id record."""
    return next(r for r in records if r.measure == "model_id_agreement")


def test_id_boundary_rule(model_a, result_a) -> None:
    """A boundary id difference is excused in same-field. An interior one is not."""
    ids = result_a.ids
    changes = np.argwhere(ids[:, :, :-1] != ids[:, :, 1:])
    assert len(changes) > 0  # the ids must change along z
    edge = changes[0]
    boundary = ids.copy()
    boundary[tuple(edge)] = ids[edge[0], edge[1], edge[2] + 1]
    interior = ids.copy()
    interior[10, 10, 2] = interior[10, 10, 2] + 7  # far from any boundary
    assert (ids[9:12, 9:12, 1:4] == ids[10, 10, 2]).all()
    rec_b = _agreement(
        compare_results(
            "b", "same-field", result_a, _with_ids(result_a, boundary), model_a, model_a
        )
    )
    rec_i = _agreement(
        compare_results(
            "i", "same-field", result_a, _with_ids(result_a, interior), model_a, model_a
        )
    )
    assert rec_b.status == "pass"
    assert rec_i.status == "fail"


def test_save_load_round_trip(tmp_path, result_a) -> None:
    """Save then load gives equal arrays."""
    path = tmp_path / "reference.npz"
    result_a.save(path)
    back = CaseResult.load(path)
    assert back.box_size == result_a.box_size
    np.testing.assert_array_equal(back.ids, result_a.ids)
    assert back.levels == result_a.levels
    assert back.surfaces.keys() == result_a.surfaces.keys()
    for key in result_a.surfaces:
        np.testing.assert_array_equal(back.surfaces[key], result_a.surfaces[key])
    for key in result_a.nan:
        np.testing.assert_array_equal(back.nan[key], result_a.nan[key])
    for key in result_a.misfit:
        np.testing.assert_array_equal(back.misfit[key], result_a.misfit[key])


def test_resolve_orientation_floor() -> None:
    """The re-solve orientation floor is the angle of a slope of 1e-3."""
    assert TIERS["re-solve"].orientation_floor_deg == pytest.approx(0.0573, abs=1e-4)
    assert measures.TIERS["same-field"].excuse_id_boundaries is True


def test_misfit_without_data_is_nan() -> None:
    """A feature with no data gives a NaN misfit and does not fail."""

    class _NoData:
        def get_data(self):
            return None

    value, angle = measures._misfit(_NoData())
    assert np.isnan(value) and np.isnan(angle)


def test_distance_drops_nan_gradient_vertices() -> None:
    """A vertex with a NaN gradient is dropped; a zero gradient is still infinite."""

    class _Feature:
        def __init__(self, grad):
            self.grad = np.asarray(grad, dtype=float)

        def evaluate_value(self, xyz):
            return np.array([1.0, 3.0])

        def evaluate_gradient(self, xyz):
            return self.grad

    xyz = np.zeros((2, 3))
    nan_grad = [[0.0, 0.0, 1.0], [np.nan, np.nan, np.nan]]
    assert measures._distance(_Feature(nan_grad), xyz, 0.0, _Feature(nan_grad)) == 1.0
    zero_grad = [[0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]
    assert measures._distance(_Feature(zero_grad), xyz, 0.0) == np.inf
    assert measures._distance(_Feature([[np.nan] * 3] * 2), xyz, 0.0) == np.inf


def test_distance_all_nan_gradient_is_not_zero() -> None:
    """NaN gradients in one engine only are an infinite distance, not 0.0."""

    class _Feature:
        def __init__(self, grad):
            self.grad = np.asarray(grad, dtype=float)

        def evaluate_value(self, xyz):
            return np.array([1.0, 3.0])

        def evaluate_gradient(self, xyz):
            return self.grad

    xyz = np.zeros((2, 3))
    good = _Feature([[0.0, 0.0, 1.0]] * 2)
    broken = _Feature([[np.nan] * 3] * 2)
    assert measures._distance(good, xyz, 0.0, broken) == np.inf
    assert measures._distance(broken, xyz, 0.0, good) == np.inf
    assert measures._distance(broken, xyz, 0.0, broken) == np.inf
