"""Tests for the hooks that record how a model was made (spec 012, T009)."""

from unittest.mock import patch

import numpy as np
import pandas as pd

from LoopStructural import GeologicalModel
from LoopStructural.datasets import load_noddy_single_fold
from LoopStructural.modelling.core._model_relationships import FeatureRelationshipManager
from LoopStructural.modelling.features.fold.fold_function._base_fold_rotation_angle import (
    BaseFoldRotationAngleProfile,
)
from tests.fault_evaluation.models import _RECIPES, _rows

NELEMENTS = 500


def _model(faults=0, unconformities=0):
    model = GeologicalModel([0, 0, 0], [1000, 1000, 1000])
    model.data = _rows(faults, unconformities)
    return model


def _fold_model(with_fault=False):
    """Noddy fold data, with an optional fault trace, as in the faulted_fold model."""
    data, bounds = load_noddy_single_fold()
    data["feature_name"] = data["feature_name"].replace(
        {"s1": "fold_frame", "s0": "folded_unit"}
    )
    if with_fault:
        x = float(_RECIPES["special"]["faulted_fold"]["fault_x"])
        rows = [
            {"X": x, "Y": y, "Z": 7500.0, "val": 0.0, "coord": 0, "feature_name": "fault_0"}
            for y in (1000.0, 3500.0, 6000.0)
        ]
        rows.append(
            {"X": x, "Y": 3500.0, "Z": 7500.0, "gx": 1.0, "gy": 0.0, "gz": 0.0,
             "coord": 0, "feature_name": "fault_0"}
        )
        data = pd.concat((data, pd.DataFrame(rows)), ignore_index=True, sort=False)
    model = GeologicalModel(bounds[0], bounds[1])
    model.data = data
    return model


def test_foliation_records_creation_arguments():
    model = _model(0, 0)
    model.create_and_add_foliation("group_0", nelements=NELEMENTS, cpw=2.0)
    recipe = model["group_0"]._recipe_parameters
    assert recipe["type"] == "foliation"
    assert recipe["params"]["cpw"] == 2.0


def test_domain_fault_records_its_type():
    model = _model(0, 0)
    xyz = np.array(np.meshgrid(*[np.linspace(0, 1000, 5)] * 3)).T.reshape(-1, 3)
    data = pd.DataFrame(xyz, columns=["X", "Y", "Z"])
    data["val"] = data["X"] - 500
    data["feature_name"] = "domain_surface"
    model.data = model.prepare_data(data)
    model.create_and_add_domain_fault("domain_surface", nelements=NELEMENTS)
    assert model["domain_surface"]._recipe_parameters["type"] == "domain_fault"


def test_fold_and_frame_conversion_record_their_source():
    model = _fold_model()
    frame = model.create_and_add_fold_frame("fold_frame", nelements=NELEMENTS)
    original = model.create_and_add_foliation("folded_unit", nelements=NELEMENTS)
    folded = model.add_fold_to_feature("folded_unit", frame)
    assert folded._recipe_source["op"] == "fold"
    assert folded._recipe_source["original"] is original
    assert original._recipe_parameters
    converted = model.convert_feature_to_structural_frame("folded_unit")
    assert converted._recipe_source["op"] == "frame"


def test_explicit_relations_switch_off_order_based_relations():
    model = _model(0, 1)
    group_0 = model.create_and_add_foliation("group_0", nelements=NELEMENTS)
    model.add_unconformity(group_0, 100.0)
    with FeatureRelationshipManager.explicit_relations(model):
        assert model._explicit_relations is True
        group_1 = model.create_and_add_foliation("group_1", nelements=NELEMENTS)
        assert list(group_1.regions) == []
    assert model._explicit_relations is False


def test_build_fold_frame_without_faults_adds_no_fault():
    model = _fold_model(with_fault=True)
    model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    frame = model.create_and_add_fold_frame("fold_frame", nelements=NELEMENTS, faults=[])
    assert not any(b.faults for b in frame.builder.builders)


def test_fault_geometry_updates_only_record_later_changes():
    model = _model(1, 0)
    fault = model.create_and_add_fault("fault_0", 1.0, nelements=NELEMENTS)
    assert fault.builder.geometry_updates == []
    fault.builder.fault_minor_axis = 6.0
    assert fault.builder.geometry_updates == [{"fault_minor_axis": 6.0}]


def test_limb_calculate_wavelength_reaches_fit():
    model = _fold_model()
    frame = model.create_and_add_fold_frame("fold_frame", nelements=NELEMENTS)
    with patch.object(BaseFoldRotationAngleProfile, "fit", autospec=True) as fit:
        folded = model.create_and_add_folded_foliation(
            "folded_unit",
            fold_frame=frame,
            nelements=NELEMENTS,
            limb_calculate_wavelength=False,
        )
        # the feature builds lazily, so fit runs on first evaluation
        folded.evaluate_value(model.bounding_box.regular_grid()[:5])
    assert any(
        (c.kwargs.get("params") or {}).get("calculate_wavelength") is False
        for c in fit.call_args_list
    )
