"""Example models for the recipe round-trip tests (spec 012, SC-001).

Each function builds one model of an example in ``examples/``. The code is
copied from the example. It has no plots and no viewer.
"""

import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.modelling.features import StructuralFrame
from LoopStructural.modelling.features._evaluation import evaluation_scope


def compare_models(a, b, rtol_box=1e-8):
    """Compare two models on a grid of 20 x 20 x 20 cell centres.

    Compare every feature value, each frame coordinate and ``evaluate_model``.
    The NaN positions must be equal. The largest difference must be at most
    ``rtol_box * max(maximum - origin)``.
    """
    origin = np.asarray(a.bounding_box.origin, dtype=float)
    maximum = np.asarray(a.bounding_box.maximum, dtype=float)
    tolerance = rtol_box * np.max(maximum - origin)
    axes = [origin[i] + (np.arange(20) + 0.5) * (maximum[i] - origin[i]) / 20 for i in range(3)]
    xyz = np.stack([g.ravel() for g in np.meshgrid(*axes, indexing="ij")], axis=1)

    def check(label, va, vb):
        va, vb = np.asarray(va, dtype=float), np.asarray(vb, dtype=float)
        assert va.shape == vb.shape, label
        assert np.array_equal(np.isnan(va), np.isnan(vb)), f"{label}: NaN positions differ"
        valid = ~np.isnan(va)
        diff = np.max(np.abs(va[valid] - vb[valid]), initial=0.0)
        assert diff <= tolerance, f"{label}: difference {diff} is more than {tolerance}"

    names_a = [f.name for f in a.features]
    assert names_a == [f.name for f in b.features]
    for fa, fb in zip(a.features, b.features):
        with evaluation_scope(a):
            check(fa.name, fa.evaluate_value(xyz), a.evaluate_feature_value(fa.name, xyz))
        check(
            fa.name, a.evaluate_feature_value(fa.name, xyz), b.evaluate_feature_value(fb.name, xyz)
        )
        if isinstance(fa, StructuralFrame):
            for i in range(3):
                with evaluation_scope(a):
                    va = fa[i].evaluate_value(xyz)
                with evaluation_scope(b):
                    vb = fb[i].evaluate_value(xyz)
                check(f"{fa.name}[{i}]", va, vb)
    check("evaluate_model", a.evaluate_model(xyz), b.evaluate_model(xyz))


# ---------------------------------------------------------------- 1_basic


def _claudius():
    from LoopStructural.datasets import load_claudius

    return load_claudius()


def basic_2_surface_modelling():
    data, bb = _claudius()
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    model.stratigraphic_column.clear(basement=False)
    vals = [0, 60, 250, 330, 600]
    for i in range(len(vals) - 1):
        model.stratigraphic_column.add_unit(f"unit_{i}", thickness=vals[i + 1] - vals[i], id=i)
    model.stratigraphic_column.group_mapping["Group_0"] = "strati"
    model.create_and_add_foliation(
        "strati", interpolatortype="FDI", nelements=int(10000.0), buffer=0.3, damp=True
    )
    model.update()
    return model


def _claudius_two_groups():
    data, bb = _claudius()
    data = data.reset_index()
    data.loc[:, "val"] *= -1
    data.loc[:, ["nx", "ny", "nz"]] *= -1
    data.loc[792, "feature_name"] = "strati2"
    data.loc[792, ["nx", "ny", "nz"]] = [0, 0, 1]
    data.loc[792, "val"] = 0
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    strati2 = model.create_and_add_foliation("strati2", interpolatortype="FDI", nelements=10000.0)
    model.add_unconformity(strati2, 1)
    model.create_and_add_foliation("strati", interpolatortype="FDI", nelements=10000.0)
    return model


def basic_4_multiple_groups():
    model = _claudius_two_groups()
    model.update()
    return model


def basic_5_using_stratigraphic_column():
    model = _claudius_two_groups()
    column = model.stratigraphic_column
    column.clear(basement=False)
    column.add_unit("unit2", thickness=60, id=1)
    column.add_unit("unit3", thickness=190, id=2)
    column.add_unit("unit4", thickness=80, id=3)
    column.add_unit("unit5", thickness=np.inf, id=4)
    column.add_unconformity(name="strati_unconformity")
    column.add_unit("unit1", thickness=9, id=0)
    column.group_mapping["Group_0"] = "strati2"
    column.group_mapping["Group_1"] = "strati"
    model.update()
    return model


_UNCONFORMITY_DATA = pd.DataFrame(
    [
        [100, 100, 150, 0.17, 0, 0.98, 0, "strati"],
        [100, 100, 170, 0, 0, 0.86, 0, "strati3"],
        [100, 100, 100, 0, 0, 1, 0, "strati2"],
        [100, 100, 50, 0, 0, 1, 0, "nconf"],
        [100, 100, 50, 0, 0, 1, 0, "strati4"],
        [700, 100, 190, 1, 0, 0, np.nan, "fault"],
    ],
    columns=["X", "Y", "Z", "nx", "ny", "nz", "val", "feature_name"],
)


def basic_6_unconformities_and_faults(
    displacement=50, minor_axis=300, major_axis=500, intermediate_axis=300, tight=False,
    series1=2.0,
):
    kw = _TIGHT if tight else {}
    model = GeologicalModel(np.zeros(3), np.array([1000, 1000, 200]))
    model.data = _UNCONFORMITY_DATA
    model.create_and_add_foliation("strati2", buffer=0.0, **kw)
    model.add_unconformity(model["strati2"], 0)
    model.create_and_add_fault(
        "fault",
        displacement,
        minor_axis=minor_axis,
        major_axis=major_axis,
        intermediate_axis=intermediate_axis,
        fault_center=[700, 500, 0],
        **kw,
    )
    model.create_and_add_foliation("strati", buffer=0.0, **kw)
    model.add_unconformity(model["strati"], 0)
    model.create_and_add_foliation("strati3", buffer=0.0, **kw)
    model.create_and_add_foliation("nconf", buffer=0.0, **kw)
    model.add_onlap_unconformity(model["nconf"], 0)
    model.create_and_add_foliation("strati4", **kw)
    column = model.stratigraphic_column
    column.add_unit("series1", thickness=series1, id=0, colour="red")
    column.add_unit("series2", thickness=3.0, id=1, colour="red")
    column.add_unit("series3", thickness=5.0, id=2, colour="red")
    column.add_unconformity(name="strati2_unconformity")
    column.add_unit("series2", thickness=np.inf, id=3, colour="blue")
    column.add_unit("series3", thickness=np.inf, id=4, colour="blue")
    column.add_unconformity(name="strati_unconformity")
    column.add_unit("series4", thickness=np.inf, id=5)
    column.group_mapping["Group_0"] = "strati4"
    column.group_mapping["Group_1"] = "strati"
    column.group_mapping["Group_2"] = "strati2"
    model.update()
    return model


def basic_7_fault_parameters_a():
    return basic_6_unconformities_and_faults(50)


def basic_7_fault_parameters_b():
    return basic_6_unconformities_and_faults(100)


def basic_7_fault_parameters_c():
    return basic_6_unconformities_and_faults(displacement=50, minor_axis=100)


def basic_7_fault_parameters_d():
    # thresholds 2.5/5.5/10.5 stay off the z-layers (step 4) of the gate grid
    return basic_6_unconformities_and_faults(
        displacement=50, minor_axis=500, tight=True, series1=2.5
    )


# ---------------------------------------------------------------- 2_fold


def _single_fold():
    from LoopStructural.datasets import load_noddy_single_fold

    return load_noddy_single_fold()


def fold_1_foliation():
    data, boundary_points = _single_fold()
    data = data.sort_values("random")
    model = GeologicalModel(boundary_points[0, :], boundary_points[1, :])
    model.data = data[:20]
    model.create_and_add_foliation(
        "s0", interpolatortype="PLI", nelements=5000, buffer=0.3, cgw=0.1
    )
    model.update()
    return model


def fold_1_folded_foliation():
    data, boundary_points = _single_fold()
    data = data.sort_values("random")
    mdata = pd.concat([data[:20], data[data["feature_name"] == "s1"]])
    model = GeologicalModel(boundary_points[0, :], boundary_points[1, :])
    model.data = mdata
    fold_frame = model.create_and_add_fold_frame(
        "s1", interpolatortype="PLI", nelements=10000, buffer=0.5
    )
    model.create_and_add_folded_foliation(
        "s0",
        fold_frame=fold_frame,
        nelements=10000,
        fold_axis=[-6.51626577e-06, -0.500013645, -0.866017526],
        limb_wl=12000,
        buffer=0.5,
    )
    model.update()
    return model


def fold_2_refolded_folds():
    from LoopStructural.datasets import load_laurent2016

    data, bb = load_laurent2016()
    newdata = pd.DataFrame(
        [[5923.504395, 4748.135254, 3588.621094, "s2", 1.0]],
        columns=["X", "Y", "Z", "feature_name", "val"],
    )
    data = pd.concat([data, newdata], sort=False)
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    s2 = model.create_and_add_fold_frame("s2", nelements=10000, buffer=0.5, solver="lu", damp=True)
    s1 = model.create_and_add_folded_fold_frame(
        "s1", fold_frame=s2, av_fold_axis=True, nelements=50000, buffer=0.3, limb_wl=4
    )
    model.create_and_add_folded_foliation(
        "s0", fold_frame=s1, av_fold_axis=True, nelements=50000, buffer=0.2
    )
    model.update()
    return model


def fold_3_p2_fold():
    data, bounds = _single_fold()
    model = GeologicalModel(bounds[0], bounds[1])
    model.set_model_data(pd.concat([data[:100], data[data["feature_name"] == "s1"]]))
    frame = model.create_and_add_fold_frame("s1", nelements=1000, buffer=0.2)
    model.create_and_add_folded_foliation(
        "s0",
        fold_frame=frame,
        interpolatortype="P2Fold",
        nelements=1000,
        buffer=0.0,
        fold_axis=[-6.51626577e-06, -0.500013645, -0.866017526],
        limb_wl=1,
        fold_weights={"sample_rule": "gauss4"},
        solver="cg",
        solver_kwargs={"maxiter": 20000, "rtol": 1e-08},
    )
    model.update()
    return model


# ---------------------------------------------------------------- 3_fault


# Tight solver tolerances for cases whose gap between engines is solver convergence (spec 010 T019).
_TIGHT = {"tol": 1e-10, "solver_kwargs": {"rtol": 1e-12}}


def fault_1_fault_only():
    from LoopStructural.datasets import load_intrusion

    data, bb = load_intrusion()
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    model.create_and_add_fault("fault", 500)
    model.update()
    return model


def fault_1_faulted_intrusion():
    from LoopStructural.datasets import load_intrusion

    data, bb = load_intrusion()
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    model.create_and_add_fault("fault", 400, nelements=2000, **_TIGHT)
    model.create_and_add_foliation("strati", **_TIGHT)
    model.update()
    return model


def fault_2_fault_network():
    pytest.importorskip("geopandas")
    from LoopStructural.datasets import load_fault_trace
    from LoopStructural.modelling import ProcessInputData
    from LoopStructural.utils import rng

    fault_trace = load_fault_trace()
    faults = []
    for i in range(len(fault_trace)):
        xs, ys = fault_trace.loc[i, :].geometry.xy
        for x, y in zip(xs, ys):
            faults.append([fault_trace.loc[i, "fault_name"], x, y, rng.random() * 0.4])
    df = pd.DataFrame(faults, columns=["fault_name", "X", "Y", "Z"])
    scale = np.min([df["X"].max() - df["X"].min(), df["Y"].max() - df["Y"].min()])
    df["X"] /= scale
    df["Y"] /= scale
    ori = []
    for f in df["fault_name"].unique():
        xyz = df.loc[df["fault_name"] == f, ["X", "Y", "Z"]]
        centre = xyz.mean().to_numpy().tolist()
        tangent = xyz.to_numpy()[0, :] - xyz.to_numpy()[-1, :]
        norm = tangent / np.linalg.norm(tangent)
        norm = norm.dot(np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]]))
        ori.append([f, *centre, *norm])
    ori = pd.DataFrame(ori, columns=["fault_name", "X", "Y", "Z", "gx", "gy", "gz"])
    z = np.max([df["X"].max(), df["Y"].max()]) - np.min([df["X"].min(), df["Y"].min()])
    z *= 0.2
    processor = ProcessInputData(
        fault_orientations=ori,
        fault_locations=df,
        origin=[df["X"].min() - z, df["Y"].min() - z, -z],
        maximum=[df["X"].max() + z, df["Y"].max() + z, z],
        fault_edges=[("fault_2", "fault_1")],
        fault_edge_properties=[{"angle": 40}],
    )
    model = GeologicalModel.from_processor(processor)
    model.update()
    return model


_DISPLACEMENT_DATA = pd.DataFrame(
    [
        [5, 5, 5, 0, 0.70710678, 0.0, 0.70710678, 0, "fault"],
        [5, 5, 5, 0, -0.70710678, 0.0, 0.70710678, 1, "fault"],
        [8, 5, 5, 0, 0, 0, 1, np.nan, "strati"],
    ],
    columns=["X", "Y", "Z", "val", "nx", "ny", "nz", "coord", "feature_name"],
)


def _small_fault(displacement, minor_axis, **fault_kwargs):
    model = GeologicalModel([0, 0, 0], [10, 10, 10])
    model.data = _DISPLACEMENT_DATA
    model.create_and_add_fault(
        "fault",
        displacement,
        nelements=1000,
        interpolator_type="PLI",
        buffer=0.5,
        major_axis=10,
        minor_axis=minor_axis,
        intermediate_axis=10,
        **fault_kwargs,
    )
    model.create_and_add_foliation(
        "strati", nelements=1000, interpolator_type="PLI", faults=[model["fault"]]
    )
    model.update()
    return model


def fault_3_default_displacement():
    return _small_fault(1, 3)


def fault_3_drag_displacement():
    from LoopStructural.modelling.features.fault._fault_function import (
        CubicFunction,
        FaultDisplacement,
        Ones,
    )

    fw = CubicFunction()
    fw.add_cstr(0, -1)
    fw.add_grad(0, 0)
    fw.add_cstr(-1, 0)
    fw.add_grad(-1, 0)
    fw.add_min(-1)
    drag_fault = FaultDisplacement(hw=Ones(), fw=fw)
    return _small_fault(-1, 6, faultfunction=drag_fault)


def fault_4_minor_axis_3():
    return _small_fault(10, 3)


def fault_4_minor_axis_6():
    # The example changes the minor axis of the builder and updates. A new
    # model with the final minor axis is the same model and has a recipe.
    return _small_fault(10, 6)


# ------------------------------------------------------------- 4_advanced


def _map_processor(with_faults, tight=False):
    from LoopStructural.datasets import load_geological_map_data
    from LoopStructural.modelling import ProcessInputData

    (
        contacts,
        orientations,
        thickness,
        order,
        bbox,
        fault_locations,
        fault_orientations,
        fault_properties,
        fault_edges,
    ) = load_geological_map_data()
    kwargs = dict(
        contacts=contacts,
        contact_orientations=orientations.rename({"formation": "name"}, axis=1),
        thicknesses=dict(zip(list(thickness["name"]), list(thickness["thickness"]))),
        stratigraphic_order=[("supergroup_0", list(order["unit name"]))],
        origin=bbox.loc["origin"].to_numpy(),
        maximum=bbox.loc["maximum"].to_numpy(),
    )
    if with_faults:
        kwargs.update(
            fault_edges=fault_edges,
            fault_orientations=fault_orientations,
            fault_locations=fault_locations,
            fault_properties=fault_properties,
        )
    processor = ProcessInputData(**kwargs)
    processor.foliation_properties["supergroup_0"] = {"regularisation": 1.0}
    if tight:
        processor.foliation_properties["supergroup_0"].update(_TIGHT)
        props = processor.fault_properties
        props["tol"] = _TIGHT["tol"]
        props["solver_kwargs"] = [_TIGHT["solver_kwargs"]] * len(props)
    return processor


def advanced_1_map_processor():
    model = GeologicalModel.from_processor(_map_processor(False))
    model.update()
    return model


def advanced_1_map_foliation():
    processor = _map_processor(False)
    model = GeologicalModel(processor.origin, processor.maximum)
    model.data = processor.data
    model.create_and_add_foliation("supergroup_0")
    model.update()
    return model


def advanced_1_map_with_faults():
    model = GeologicalModel.from_processor(_map_processor(True, tight=True))
    model.update()
    return model


def _local_weights(**kwargs):
    data, bb = _claudius()
    if kwargs.pop("weights", False):
        data["w"] = 1.0
        data.loc[data["Y"] > (bb[1, 1] - bb[0, 1]) * 0.2 + bb[0, 1], "w"] = 0.01
    model = GeologicalModel(bb[0, :], bb[1, :])
    model.data = data
    model.create_and_add_foliation("strati", **kwargs)
    model.update()
    return model


def advanced_3_local_weights_a():
    return _local_weights(
        nelements=10000, interpolatortype="FDI", cpw=1.0, npw=1.0, regularisation=1.0
    )


def advanced_3_local_weights_b():
    return _local_weights(interpolatortype="FDI", cpw=10.0, npw=1.0, regularisation=1.0, **_TIGHT)


def advanced_3_local_weights_c():
    return _local_weights(weights=True, cpw=1.0, npw=1, regularisation=1.0)


CASES = {
    f.__name__: f
    for f in [
        basic_2_surface_modelling,
        basic_4_multiple_groups,
        basic_5_using_stratigraphic_column,
        basic_6_unconformities_and_faults,
        basic_7_fault_parameters_a,
        basic_7_fault_parameters_b,
        basic_7_fault_parameters_c,
        basic_7_fault_parameters_d,
        fold_1_foliation,
        fold_1_folded_foliation,
        fold_2_refolded_folds,
        fold_3_p2_fold,
        fault_1_fault_only,
        fault_1_faulted_intrusion,
        fault_2_fault_network,
        fault_3_default_displacement,
        fault_3_drag_displacement,
        fault_4_minor_axis_3,
        fault_4_minor_axis_6,
        advanced_1_map_processor,
        advanced_1_map_foliation,
        advanced_1_map_with_faults,
        advanced_3_local_weights_a,
        advanced_3_local_weights_b,
        advanced_3_local_weights_c,
    ]
}

# A case is added here only with its measured difference between two builds.
# Such a case skips scenario 2 (the re-solve tier belongs to spec 008).
NONDETERMINISTIC_CASES = {}

# The support is not a structured support, so it has no solved-field file
# (plan D6): scenario 1 checks the error, the others use the recipe only.
NO_SOLVED_FIELDS_CASES = {"fold_3_p2_fold"}
