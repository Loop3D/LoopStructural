"""The native caches take the new epoch when the token still matches (SC-002, FR-003)."""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("loop_model_core")

from loop_common._revision_counter import bump_owner

from LoopStructural import LoopStructuralConfig
from LoopStructural.modelling.features import _native_faults
from tests.fault_evaluation.golden import _coordinates
from tests.fault_evaluation.models import build_model, sample_points


class _Owner:
    """An unrelated object that has a revision."""


@pytest.fixture(scope="module")
def case():
    model = build_model("f1_u0")
    feature = next(f for f in _coordinates(model) if getattr(f, "faults", None))
    return feature, sample_points("f1_u0", 200, seed=1)


def test_epoch_is_stored_on_token_match(case, monkeypatch):
    """After an unrelated bump, the third call does not rebuild the spec or the field."""
    monkeypatch.setattr(LoopStructuralConfig, "native_faults", True)
    feature, points = case
    chain = _native_faults.chain_for(feature)
    field = _native_faults.field_for(feature)
    assert chain is not None and field is not None
    reference = feature.evaluate_value(points)
    for _ in range(2):
        bump_owner(_Owner())
        assert _native_faults.chain_for(feature)[0] is chain[0]
        assert _native_faults.field_for(feature) is field

    def fail(*args, **kwargs):
        raise AssertionError("rebuilt")

    monkeypatch.setattr(_native_faults, "_fault_spec", fail)
    monkeypatch.setattr(_native_faults, "_grid", fail)
    assert _native_faults.chain_for(feature)[0] is chain[0]
    assert _native_faults.field_for(feature) is field
    np.testing.assert_array_equal(feature.evaluate_value(points), reference)
