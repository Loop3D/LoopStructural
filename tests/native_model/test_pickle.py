"""Pickle of a model with the native state (FR-011)."""

from __future__ import annotations

import dill as pickle  # the library serialises models with dill (lambdas in the interpolator)

import numpy as np
import pytest

from LoopStructural import GeologicalModel

NEW_ATTRIBUTES = (
    "_native",
    "_native_lock",
    "_source_revisions",
    "_box_revision",
    "_native_model_enabled",
)


def _points(model):
    box = model.bounding_box
    return np.random.default_rng(2).uniform(box.origin, box.maximum, (100, 3))


@pytest.fixture
def built(native_on, analytic_model):
    """A built model that has been evaluated, its points and its values."""
    model = analytic_model("fault_throw")
    points = _points(model)
    return model, points, model.evaluate_feature_value("strati", points)


def test_pickle_round_trip(built):
    """The native state is not pickled and is made again."""
    model, points, expected = built
    assert model._native is not None
    loaded = pickle.loads(pickle.dumps(model))
    assert loaded._native is None
    np.testing.assert_allclose(
        loaded.evaluate_feature_value("strati", points), expected, atol=1e-8 * 1000
    )
    assert loaded._native is not None


def test_file_round_trip(built, tmp_path):
    """``to_file`` and ``from_file`` keep the results."""
    pytest.importorskip("dill")
    model, points, expected = built
    path = tmp_path / "model.pkl"
    model.to_file(path)
    loaded = GeologicalModel.from_file(path)
    assert loaded._native is None
    np.testing.assert_allclose(
        loaded.evaluate_feature_value("strati", points), expected, atol=1e-8 * 1000
    )


def test_old_pickle(built):
    """A pickle that has no new attributes loads."""
    model, points, expected = built
    for name in NEW_ATTRIBUTES:
        model.__dict__.pop(name, None)
    loaded = pickle.loads(pickle.dumps(model))
    assert loaded._native is None
    np.testing.assert_allclose(
        loaded.evaluate_feature_value("strati", points), expected, atol=1e-8 * 1000
    )
