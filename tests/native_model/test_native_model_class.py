"""The Python class ``NativeModel`` of ``loop_model_core`` (spec 009, D3).

The tests use only ``loop_model_core`` and specs that are built by hand.
"""

from __future__ import annotations

import numpy as np
import pytest

loop_model_core = pytest.importorskip("loop_model_core")

FREE = 2
NSTEPS = (6, 6, 6)
BLOCK = {
    "side_epsilon": 1e-9,
    "extension": "smooth",
    "exact": 1.0,
    "limit": 2.0,
    "step": 0.1,
}


def _grid(seed: int, scale: float = 1.0) -> dict:
    """Return a grid dict with smooth random values."""
    rng = np.random.default_rng(seed)
    axes = np.meshgrid(*[np.linspace(0, 1, n) for n in NSTEPS], indexing="ij")
    smooth = sum(np.sin((i + 1) * a + rng.uniform(0, 3)) for i, a in enumerate(axes))
    return {
        "origin": [0.0, 0.0, 0.0],
        "nsteps": list(NSTEPS),
        "step_vector": [20.0, 20.0, 20.0],
        "local_origin": None,
        "local_rotation": None,
        "values": (scale * smooth).ravel(),
    }


def _fault(seed: int) -> dict:
    """Return a fault dict with three frame grids."""
    one = {"kind": "ones"}
    return {
        "name": f"fault{seed}",
        "displacement": 5.0,
        "steps": 2,
        "frame": [_grid(seed), _grid(seed + 1), _grid(seed + 2)],
        "cutters": [],
        "regions": [[], [], []],
        "profile": {"scale": 50.0, "gx": one, "gy": one, "gz": one},
    }


def _feature(seed: int, faults: list, scale: float = 1.0) -> dict:
    """Return a feature dict."""
    return {
        "name": f"feature{seed}",
        "field": _grid(seed, scale),
        "faults": faults,
        "regions": [],
    }


def _spec() -> dict:
    """Return a model spec with one fault and one feature that uses it."""
    return {
        "version": 1,
        "block": BLOCK,
        "bounds": {"origin": [0.0, 0.0, 0.0], "maximum": [100.0, 100.0, 100.0]},
        "faults": [_fault(10)],
        "features": [_feature(20, [0])],
        "groups": [{"feature": 0, "units": [[-10.0, 0.0, 1], [0.0, 10.0, 2]]}],
    }


def _points(n: int = 100) -> np.ndarray:
    return np.random.default_rng(5).uniform(10.0, 90.0, (n, 3))


def test_version():
    assert loop_model_core.NATIVE_MODEL_VERSION == 2


def test_counts():
    model = loop_model_core.NativeModel(_spec())
    assert model.fault_count == 1
    assert model.feature_count == 1


def test_unknown_key_raises():
    spec = _spec()
    spec["bogus_key"] = 1
    with pytest.raises(ValueError, match="bogus_key"):
        loop_model_core.NativeModel(spec)


def test_wrong_version_raises():
    spec = _spec()
    spec["version"] = 2
    with pytest.raises(ValueError, match="version"):
        loop_model_core.NativeModel(spec)


def test_fault_index_above_count_raises():
    spec = _spec()
    spec["features"] = [_feature(20, [3])]
    with pytest.raises(ValueError, match="faults"):
        loop_model_core.NativeModel(spec)


def test_feature_values_equal_chain_then_grid():
    spec = _spec()
    model = loop_model_core.NativeModel(spec)
    chain = loop_model_core.FaultChain({"version": 1, "block": BLOCK, "faults": spec["faults"]})
    field = loop_model_core.GridField(spec["features"][0]["field"])
    points = _points()
    moved = chain.restore(
        points,
        np.array([0], dtype=np.int64),
        False,
        np.array([FREE], dtype=np.int8),
        np.array([False]),
        1,
    )
    expected = field.values(moved, 1)
    result = model.feature_values(0, points, 1)
    assert result.shape == (100,)
    np.testing.assert_allclose(result, expected, rtol=1e-12, atol=1e-12)


def test_updated_leaves_old_snapshot():
    old = loop_model_core.NativeModel(_spec())
    points = _points()
    before = old.feature_values(0, points, 1)
    new = old.updated({"features": {0: _feature(30, [0], scale=2.0)}})
    after = new.feature_values(0, points, 1)
    assert not np.allclose(before, after)
    np.testing.assert_array_equal(old.feature_values(0, points, 1), before)


def test_updated_appends_next_index():
    old = loop_model_core.NativeModel(_spec())
    new = old.updated({"features": {1: _feature(40, [])}})
    assert new.feature_count == 2
    assert old.feature_count == 1


def test_updated_wrong_append_index_raises():
    model = loop_model_core.NativeModel(_spec())
    with pytest.raises(ValueError):
        model.updated({"features": {2: _feature(40, [])}})


def test_model_ids_dtype():
    ids = loop_model_core.NativeModel(_spec()).model_ids(_points(), 1)
    assert ids.dtype == np.int64
    assert ids.shape == (100,)


def test_feature_gradients_shape():
    model = loop_model_core.NativeModel(_spec())
    gradients, count = model.feature_gradients(0, _points(), 1.0, 1)
    assert gradients.shape == (100, 3)
    assert isinstance(count, int)
