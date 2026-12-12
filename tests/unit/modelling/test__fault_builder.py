import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.geometry import BoundingBox
from LoopStructural.modelling.features.builders._fault_builder import FaultBuilder


def test_fault_builder_update_geometry(interpolatortype):
    # Create a FaultBuilder instance
    bounding_box = BoundingBox([0, 0, 0], [1, 1, 1])
    nelements = 1000
    model = None
    fault_bounding_box_buffer = 0.2
    fault_builder = FaultBuilder(
        interpolatortype, bounding_box, nelements, model, fault_bounding_box_buffer
    )

    # Update the geometry with some points
    points = np.array([[0.5, 0.5, 0.5], [0.6, 0.6, 0.6], [0.7, 0.7, 0.7]])
    fault_builder.update_geometry(points)

    # Check if the origin and maximum are updated correctly
    # Calculate buffer as 10% of the range
    buffer = 0.1 * (np.array([0.7, 0.7, 0.7]) - np.array([0.5, 0.5, 0.5]))
    expected_origin = np.array([0.5, 0.5, 0.5]) - buffer
    expected_maximum = np.array([0.7, 0.7, 0.7]) + buffer
    # rtol 1e-2 is 1% relative tolerance 
    assert np.allclose(fault_builder.origin, expected_origin,rtol=1e-2)
    assert np.allclose(fault_builder.maximum, expected_maximum, rtol=1e-2)


def test_fault_builder_create_data_from_geometry_with_normals(interpolatortype):
    # Create a FaultBuilder instance
    bounding_box = BoundingBox([0, 0, 0], [1, 1, 1])
    nelements = 1000
    model = GeologicalModel([0, 0, 0], [1, 1, 1])
    fault_bounding_box_buffer = 0.2
    fault_builder = FaultBuilder(
        interpolatortype, bounding_box, nelements, model, fault_bounding_box_buffer
    )

    # Create some test data
    fault_frame_data = pd.DataFrame(
        {
            "coord": [0.0, 0.0, 1.0, 2.0],
            "val": [0.0, 0.0, 1.0, 1.0],
            "gx": [np.nan, np.nan, np.nan, np.nan],
            "gy": [np.nan, np.nan, np.nan, np.nan],
            "gz": [np.nan, np.nan, np.nan, np.nan],
            "nx": [0.0, 0.0, 0.0, 1.0],
            "ny": [1.0, 1.0, 0.0, 0.0],
            "nz": [0.0, 0.0, 1.0, 0.0],
            "X": [0.1, 0.2, 0.3, 0.4],
            "Y": [0.5, 0.6, 0.7, 0.8],
            "Z": [0.9, 1.0, 1.1, 1.2],
        }
    )

    # Call the create_data_from_geometry method
    fault_builder.create_data_from_geometry(fault_frame_data)

    # Check if the fault attributes are updated correctly
    expected_fault_normal_vector = np.array([0, 1.0, 0])
    expected_fault_slip_vector = np.array([0.0, 0.0, 1.0])
    # expected_fault_centre = np.array([0.15, 0.6, 1.05])
    expected_fault_normal_vector /= np.linalg.norm(expected_fault_normal_vector)
    expected_fault_slip_vector /= np.linalg.norm(expected_fault_slip_vector)
    # expected_fault_minor_axis = 0.5
    # expected_fault_major_axis = 1.0
    # expected_fault_intermediate_axis = 1.0
    calculated_fault_normal_vector = fault_builder.fault_normal_vector
    calculated_fault_slip_vector = fault_builder.fault_slip_vector
    calculated_fault_normal_vector /= np.linalg.norm(calculated_fault_normal_vector)
    calculated_fault_slip_vector /= np.linalg.norm(calculated_fault_slip_vector)
    assert np.allclose(calculated_fault_normal_vector, expected_fault_normal_vector)
    assert np.allclose(calculated_fault_slip_vector, expected_fault_slip_vector)
    # assert np.allclose(fault_builder.fault_centre, expected_fault_centre)
    # assert np.isclose(fault_builder.fault_minor_axis, expected_fault_minor_axis)
    # assert np.isclose(fault_builder.fault_major_axis, expected_fault_major_axis)
    # assert np.isclose(fault_builder.fault_intermediate_axis, expected_fault_intermediate_axis)


def test_fault_builder_create_data_from_geometry_without_normals(interpolatortype):
    # Create a FaultBuilder instance
    bounding_box = BoundingBox([0, 0, 0], [1, 1, 1])
    nelements = 1000
    model = GeologicalModel([0, 0, 0], [1, 1, 1])
    fault_bounding_box_buffer = 0.2
    fault_builder = FaultBuilder(
        interpolatortype, bounding_box, nelements, model, fault_bounding_box_buffer
    )

    # Create some test data
    fault_frame_data = pd.DataFrame(
        {
            "coord": [0.0, 0.0, 1.0, 2.0],
            "val": [0.0, 0.0, 1.0, 1.0],
            "gx": [np.nan, np.nan, np.nan, np.nan],
            "gy": [np.nan, np.nan, np.nan, np.nan],
            "gz": [np.nan, np.nan, np.nan, np.nan],
            "X": [0.1, 0.2, 0.3, 0.4],
            "Y": [0.5, 0.6, 0.7, 0.8],
            "Z": [0.9, 1.0, 1.1, 1.2],
            "nx": [np.nan, np.nan, np.nan, np.nan],
            "ny": [np.nan, np.nan, np.nan, np.nan],
            "nz": [np.nan, np.nan, np.nan, np.nan],
        }
    )

    # Call the create_data_from_geometry method
    fault_builder.create_data_from_geometry(fault_frame_data)
    strike_vector = np.array([-.1,-.1,0])
    strike_vector /= np.linalg.norm(strike_vector)
    expected_fault_normal_vector = np.cross(strike_vector, np.array([0, 0, 1]))
    expected_fault_normal_vector /= np.linalg.norm(expected_fault_normal_vector)
    # Check if the fault attributes are updated correctly
    expected_fault_slip_vector = np.cross(expected_fault_normal_vector, [1.0, 0.0, 0.0])
    expected_fault_normal_vector /= np.linalg.norm(expected_fault_normal_vector)
    expected_fault_slip_vector /= np.linalg.norm(expected_fault_slip_vector)
    # expected_fault_minor_axis = 0.5
    # expected_fault_major_axis = 1.0
    # expected_fault_intermediate_axis = 1.0
    calculated_fault_normal_vector = fault_builder.fault_normal_vector
    calculated_fault_slip_vector = fault_builder.fault_slip_vector
    calculated_fault_normal_vector /= np.linalg.norm(calculated_fault_normal_vector)
    calculated_fault_slip_vector /= np.linalg.norm(calculated_fault_slip_vector)
    assert np.allclose(calculated_fault_normal_vector, expected_fault_normal_vector)
    assert np.allclose(calculated_fault_slip_vector, expected_fault_slip_vector)
    # assert np.allclose(fault_builder.fault_centre, expected_fault_centre)
    # assert np.isclose(fault_builder.fault_minor_axis, expected_fault_minor_axis)
    # assert np.isclose(fault_builder.fault_major_axis, expected_fault_major_axis)
    # assert np.isclose(fault_builder.fault_intermediate_axis, expected_fault_intermediate_axis)


# Run the tests
if __name__ == "__main__":
    pytest.main([__file__])


def test_add_splay_with_the_default_region_builds():
    from tests.fixtures.fault_models import add_fault

    model = GeologicalModel(np.zeros(3), np.ones(3))
    splay = add_fault(model, "splay", (0.5, 0.5, 0.5), 70, 100, 0.05, nelements=2000)
    main = add_fault(model, "main", (0.4, 0.5, 0.5), 60, 90, 0.1, nelements=2000)
    region = main.builder.add_splay(splay)
    main.builder.update()
    mask = region(np.random.default_rng(0).random((50, 3)))
    assert mask.dtype == bool and mask.shape == (50,)


def _fault_trace_dataframe():
    return pd.DataFrame(
        {
            "X": [5.0, 5.0],
            "Y": [2.0, 8.0],
            "Z": [5.0, 5.0],
            "feature_name": ["fault", "fault"],
            "val": [0.0, 0.0],
            "coord": [0, 0],
        }
    )


@pytest.mark.parametrize("interpolatortype", ["FDI", "PLI"])
@pytest.mark.parametrize(
    "attr,new_value",
    [
        ("fault_normal_vector", np.array([0.8, 0.6, 0.0])),
        ("fault_slip_vector", np.array([0.0, -0.6, -0.8])),
        ("fault_centre", np.array([5.5, 5.0, 5.0])),
        ("fault_major_axis", 12.0),
        ("fault_minor_axis", 5.0),
        ("fault_intermediate_axis", 11.0),
    ],
)
def test_property_change_keeps_zero_anisotropy(interpolatortype, attr, new_value):
    model = GeologicalModel([0, 0, 0], [10, 10, 10])
    data = _fault_trace_dataframe()
    fault = model.create_and_add_fault(
        "fault",
        1.0,
        data=data,
        interpolatortype=interpolatortype,
        nelements=500,
        fault_center=np.array([5.0, 5.0, 5.0]),
        fault_normal_vector=np.array([1.0, 0.0, 0.0]),
        fault_slip_vector=np.array([0.0, 0.0, -1.0]),
        major_axis=10.0,
        minor_axis=4.0,
        intermediate_axis=10.0,
        fault_trace_anisotropy=0.0,
        fault_dip_anisotropy=0.0,
    )
    builder = fault.builder
    assert "fault_trace_anisotropy" not in builder.builders[0]._orthogonal_features
    assert "fault_dip_anisotropy" not in builder.builders[0]._orthogonal_features

    setattr(builder, attr, new_value)
    builder.up_to_date()

    assert "fault_trace_anisotropy" not in builder.builders[0]._orthogonal_features
    assert "fault_dip_anisotropy" not in builder.builders[0]._orthogonal_features
    assert "fault_trace_anisotropy_orthogonal" not in builder.builders[0].interpolator.constraints
    assert "fault_dip_anisotropy_orthogonal" not in builder.builders[0].interpolator.constraints


@pytest.mark.parametrize(
    "trace_weight,dip_weight",
    [
        (0.35, 0.65),
        (0.4, 0.0),
        (0.0, 0.8),
    ],
)
def test_property_change_keeps_requested_anisotropy_weights(trace_weight, dip_weight):
    model = GeologicalModel([0, 0, 0], [10, 10, 10])
    data = _fault_trace_dataframe()
    fault = model.create_and_add_fault(
        "fault",
        1.0,
        data=data,
        interpolatortype="PLI",
        nelements=500,
        fault_center=np.array([5.0, 5.0, 5.0]),
        fault_normal_vector=np.array([1.0, 0.0, 0.0]),
        fault_slip_vector=np.array([0.0, 0.0, -1.0]),
        major_axis=10.0,
        minor_axis=4.0,
        intermediate_axis=10.0,
        fault_trace_anisotropy=trace_weight,
        fault_dip_anisotropy=dip_weight,
    )
    builder = fault.builder

    builder.fault_normal_vector = np.array([0.0, 1.0, 0.0])
    builder.up_to_date()

    orth = builder.builders[0]._orthogonal_features
    constraints = builder.builders[0].interpolator.constraints
    if trace_weight > 0:
        assert np.isclose(orth["fault_trace_anisotropy"][1], trace_weight)
        assert "fault_trace_anisotropy_orthogonal" in constraints
    else:
        assert "fault_trace_anisotropy" not in orth
        assert "fault_trace_anisotropy_orthogonal" not in constraints

    if dip_weight > 0:
        assert np.isclose(orth["fault_dip_anisotropy"][1], dip_weight)
        assert "fault_dip_anisotropy_orthogonal" in constraints
    else:
        assert "fault_dip_anisotropy" not in orth
        assert "fault_dip_anisotropy_orthogonal" not in constraints


def test_property_change_keeps_named_fault_construction_settings():
    model = GeologicalModel([0, 0, 0], [10, 10, 10])
    builder = FaultBuilder("PLI", model.bounding_box, 500, model=model, name="fault")
    raw = model.prepare_data(_fault_trace_dataframe(), include_feature_name=False)
    builder.create_data_from_geometry(
        raw,
        fault_center=np.array([5.0, 5.0, 5.0]),
        fault_normal_vector=np.array([1.0, 0.0, 0.0]),
        major_axis=10.0,
        minor_axis=4.0,
        intermediate_axis=10.0,
        w=2.5,
        points=True,
        force_mesh_geometry=True,
        fault_buffer=0.35,
        fault_trace_anisotropy=0.25,
        fault_dip=65.0,
        fault_dip_anisotropy=0.75,
        fault_pitch=60.0,
        plane_line_threshold=0.1,
    )

    builder.fault_normal_vector = np.array([0.0, 1.0, 0.0])

    coord0 = builder.builders[0].data
    edge_rows = coord0[coord0["val"].isin([-1.0, 1.0])]
    assert len(edge_rows) == 2
    assert np.allclose(edge_rows["w"].to_numpy(dtype=float), 2.5)
    assert np.isclose(builder.fault_dip, 65.0)
    assert np.isclose(builder.builders[0]._orthogonal_features["fault_trace_anisotropy"][1], 0.25)
    assert np.isclose(builder.builders[0]._orthogonal_features["fault_dip_anisotropy"][1], 0.75)
    # For normal [0, 1, 0], strike (down_dip x normal) is [1, 0, 0]; 60 deg pitch gives [0.5, 0, -sqrt(3)/2]
    np.testing.assert_allclose(
        builder.fault_slip_vector,
        np.array([0.5, 0.0, -np.sqrt(3.0) / 2.0]),
        rtol=0,
        atol=1e-12,
    )

    # Explicitly setting fault_slip_vector overrides the stored fault_pitch
    builder.fault_slip_vector = np.array([0.0, 0.0, -1.0])
    np.testing.assert_allclose(
        builder.fault_slip_vector,
        np.array([0.0, 0.0, -1.0]),
        rtol=0,
        atol=1e-12,
    )

    # Rebuilding with zero anisotropy clears previously registered anisotropy features
    builder._on_geometry_change(fault_trace_anisotropy=0.0, fault_dip_anisotropy=0.0)
    assert "fault_trace_anisotropy" not in builder.builders[0]._orthogonal_features
    assert "fault_dip_anisotropy" not in builder.builders[0]._orthogonal_features
