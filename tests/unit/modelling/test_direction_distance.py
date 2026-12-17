"""Frame coordinates with a separate direction and distance.

The fixtures are analytic: a cylinder of radius r around the y axis, where the direction
is the hoop and the distance from the plane x = 0 is ``r * theta``.
"""

import numpy as np
import pandas as pd
import pytest

from LoopStructural import GeologicalModel
from LoopStructural.geometry import BoundingBox
from LoopStructural.modelling.features import (
    DirectionDistance,
    DistanceFeature,
    LambdaGeologicalFeature,
    StartSurface,
)
from LoopStructural.modelling.features._direction_distance import FrameDirection, unit
from LoopStructural.modelling.features.builders import DistanceFeatureBuilder
from LoopStructural.modelling.features.fold import FoldEvent, FoldFrame

LO, HI = np.array([-2.0, 0.0, 1.0]), np.array([2.0, 1.0, 3.0])


def radius(p):
    return np.hypot(p[:, 0], p[:, 2])


def radial(p):
    return np.c_[p[:, 0], np.zeros(len(p)), p[:, 2]] / radius(p)[:, None]


def arc(p):
    return radius(p) * np.arctan2(p[:, 0], p[:, 2])


def cylinder():
    return LambdaGeologicalFeature(radius, name="cylinder", gradient_function=radial)


def points(n=200, seed=0, margin=0.1):
    return np.random.default_rng(seed).uniform(LO + margin, HI - margin, (n, 3))


def build(settings, interpolatortype="FDI", lo=LO, hi=HI, scale=1.0, **kwargs):
    surface = LambdaGeologicalFeature(
        lambda p: scale * radius(p / scale),
        name="cylinder",
        gradient_function=lambda p: radial(p / scale),
    )
    builder = DistanceFeatureBuilder(
        interpolatortype,
        BoundingBox(origin=lo * scale, maximum=hi * scale),
        500 if interpolatortype == "P2" else 4000,
        "distance",
        surface=surface,
        settings=settings,
        buffer=0.0,
    )
    builder.update_build_arguments({"solver": "cg", **kwargs})
    return builder.feature


def settings(scale=1.0, **kwargs):
    start = StartSurface.plane([0, 0, 0], [1, 0, 0])
    return DirectionDistance(axis=[0, 1, 0], start=start, **kwargs)


def test_direction_is_unit_and_in_the_surface():
    p = points()
    for pitch in (0.0, 35.0, 90.0):
        t = FrameDirection(cylinder(), axis=[0, 1, 0], pitch=pitch)(p)
        np.testing.assert_allclose(np.linalg.norm(t, axis=1), 1)
        np.testing.assert_allclose(np.einsum("ij,ij->i", t, radial(p)), 0, atol=1e-12)
        np.testing.assert_allclose(t[:, 1], np.sin(np.deg2rad(pitch)), atol=1e-12)


def test_direction_is_nan_where_the_heading_is_normal_to_the_surface():
    p = np.array([[0.0, 0.5, 2.0], [1.9, 0.5, 1.1]])
    t = FrameDirection(cylinder(), heading=[0, 0, 1])(p)
    assert np.isnan(t[0]).all()
    assert np.isfinite(t[1]).all()


def test_pitch_fit_ignores_a_few_opposite_signs():
    p = points(40)
    direction = FrameDirection(cylinder(), axis=[0, 1, 0], pitch=145.0)
    vectors = direction(p)
    vectors[:5] *= -1
    assert FrameDirection(cylinder(), axis=[0, 1, 0]).fit_pitch(p, vectors) % 360 == (
        pytest.approx(145.0)
    )


@pytest.mark.parametrize("interpolatortype", ["FDI", "PLI", "P2"])
def test_distance_is_the_arc_length(interpolatortype):
    feature = build(settings(), interpolatortype)
    p = points()
    sign = np.sign(feature.evaluate_direction(np.array([[0.0, 0.5, 2.0]]))[0, 0])
    np.testing.assert_allclose(sign * feature.evaluate_value(p), arc(p), atol=0.03)


def test_the_gradient_of_the_distance_is_not_the_direction():
    feature = build(settings())
    p = np.array([[1.5, 0.5, 1.5]])
    cosine = np.einsum(
        "ij,ij->i", unit(feature.evaluate_gradient(p)), feature.evaluate_direction(p)
    )
    # grad(r theta) = theta e_r + e_theta, so the angle is atan(theta)
    assert cosine[0] == pytest.approx(np.cos(np.arctan(np.pi / 4)), abs=0.02)


@pytest.mark.parametrize("interpolatortype", ["FDI", "PLI", "P2"])
def test_distance_does_not_change_with_the_length_unit(interpolatortype):
    p = points()
    small = build(settings(), interpolatortype, tol=1e-10).evaluate_value(p)
    large = build(settings(), interpolatortype, scale=1000.0, tol=1e-10).evaluate_value(p * 1000)
    np.testing.assert_allclose(large / 1000, small, atol=1e-3)


def test_rate_scales_the_distance():
    p = points()
    one, half = build(settings()), build(settings(rate=0.5))
    np.testing.assert_allclose(half.evaluate_value(p), one.evaluate_value(p) / 2, atol=1e-3)


def test_path_distance_is_an_independent_check():
    feature = build(settings())
    p = points()
    # the highest point of the arc to the plane x = 0 is at z = r
    top = feature.interpolator.local_to_world_points(
        np.asarray(feature.interpolator.support.maximum)[None, :]
    )[0, 2]
    p = np.vstack([p, [[1.99, 0.5, top - 0.1], [-1.99, 0.5, top - 0.1]]])
    path = feature.path_distance(p)
    inside = radius(p) < top - 0.1
    np.testing.assert_allclose(np.abs(path[inside]), np.abs(arc(p[inside])), atol=0.01)
    np.testing.assert_allclose(path[inside], feature.evaluate_value(p[inside]), atol=0.03)
    outside = radius(p) > top + 0.01
    assert outside.sum() >= 2
    assert np.isnan(path[outside]).all()


def test_start_surface_sample_is_on_the_surface():
    feature = build(settings())
    feature.evaluate_value(points(1))
    start = feature.builder.start_points
    assert 0 < len(start) <= 500
    np.testing.assert_allclose(start[:, 0], 0, atol=1e-9)


def test_settings_refuse_two_headings():
    with pytest.raises(ValueError, match="not both"):
        DirectionDistance(heading=[1, 0, 0], axis=[0, 1, 0])


@pytest.mark.parametrize("sense", [1, -1])
@pytest.mark.parametrize("plunge", [-60.0, 20.0, 85.0])
def test_signed_axis_rotation_gives_back_the_axis(sense, plunge):
    """The angle of the scalar field frame is a mirror image for one of the two senses."""
    p = points(50)
    n = radial(p)
    hoop = np.cross([0.0, 1.0, 0.0], n)
    angle = np.deg2rad(plunge)
    axis = np.cos(angle) * np.tile([0.0, 1.0, 0.0], (len(p), 1)) + np.sin(angle) * hoop
    pole = unit(np.cross(axis, n) + 0.3 * n)

    class Coordinate(DistanceFeature):
        def __init__(self):
            pass

        def evaluate_direction(self, pos, ignore_regions=False):
            return sense * np.cross([0.0, 1.0, 0.0], radial(pos))

        def evaluate_value(self, pos, ignore_regions=False):
            return sense * arc(pos)

    class Poles:
        def get_gradient_constraints(self):
            return np.c_[p, pole, np.ones(len(p))]

        def get_norm_constraints(self):
            return np.zeros((0, 7))

        def get_orientation_constraints(self):
            return self.get_gradient_constraints()

    frame = FoldFrame("frame", [cylinder(), Coordinate(), None])
    assert frame.signed_axis_rotation
    far, _ = frame.calculate_fold_axis_rotation(Poles())
    fold = FoldEvent(frame, fold_axis_rotation=lambda gy: far)
    fold.fold_axis_sign = frame.calculate_fold_axis_sign(Poles(), fold.get_fold_axis_orientation)
    found = fold.get_fold_axis_orientation(p)
    np.testing.assert_allclose(np.abs(np.einsum("ij,ij->i", found, axis)), 1, atol=1e-9)
    assert (np.einsum("ij,ij->i", np.cross(n, pole), found) > 0).all()


def frame_data(coord1=True):
    p = points(40, seed=3)
    n = radial(p)
    data = pd.DataFrame(p, columns=["X", "Y", "Z"])
    data[["gx", "gy", "gz"]] = n
    data["val"], data["coord"], data["feature_name"] = radius(p), 0, "s1"
    if not coord1:
        return data
    hoop = data.copy()
    hoop[["gx", "gy", "gz"]] = np.cross([0.0, 1.0, 0.0], n)
    hoop["val"], hoop["coord"] = np.nan, 1
    return pd.concat([data, hoop], ignore_index=True)


def test_fold_frame_option():
    model = GeologicalModel(LO, HI)
    model.data = frame_data()
    start = StartSurface.plane([0, 0, 0], [1, 0, 0])
    frame = model.create_and_add_fold_frame(
        "s1",
        nelements=4000,
        direction_distance=DirectionDistance(axis=[0, 1, 0], start=start),
    )
    p = points()
    # the fitted cylinder has an error at the corners, so use the rms
    error = frame[1].evaluate_value(p) - arc(p)
    assert np.sqrt(np.mean(error**2)) < 0.02 * np.ptp(arc(p))
    # the path in the fitted cylinder does not have the error of the cylinder
    path = frame[1].path_distance(p)
    assert np.sqrt(np.nanmean((frame[1].evaluate_value(p) - path) ** 2)) < 0.02
    # the third coordinate is normal to the first two
    t2 = frame[2].evaluate_direction(p)
    for i in (0, 1):
        other = frame[i].evaluate_direction(p)
        np.testing.assert_allclose(np.einsum("ij,ij->i", t2, other), 0, atol=1e-9)


def test_frame_without_the_option_is_not_changed():
    model = GeologicalModel(LO, HI)
    model.data = frame_data()
    frame = model.create_and_add_fold_frame("s1", nelements=1000)
    assert not isinstance(frame[1], DistanceFeature)
    assert not frame.signed_axis_rotation
    p = points(20)
    np.testing.assert_allclose(
        frame[1].evaluate_direction(p), unit(frame[1].evaluate_gradient(p)), atol=1e-14
    )


def test_faults_refuse_the_option():
    model = GeologicalModel(LO, HI)
    model.data = frame_data()
    with pytest.raises(NotImplementedError, match="fold frames"):
        model.create_and_add_fault("s1", 1.0, direction_distance=True)


def test_distance_follows_a_new_solution_of_coordinate_0():
    model = GeologicalModel(LO, HI)
    model.data = frame_data(coord1=False)
    frame = model.create_and_add_fold_frame(
        "s1", nelements=1000, direction_distance=DirectionDistance(axis=[0, 1, 0])
    )
    p = points(5)
    frame[1].evaluate_value(p)
    first = frame[1].interpolator.c
    frame[1].evaluate_value(p)
    assert frame[1].interpolator.c is first
    frame.builder[0].update_build_arguments({"regularisation": 0.2})
    frame[1].evaluate_value(p)
    assert frame[1].interpolator.c is not first


@pytest.mark.parametrize(
    "option, kwargs, expected",
    [
        (None, {}, [1.0, 1.0]),
        (True, {}, [1.0, 0.1]),
        (DirectionDistance(regularisation=0.3), {}, [1.0, 0.3]),
        (True, {"regularisation": 0.7}, [0.7, 0.7]),
        (True, {"regularisation": [1.0, 0.5, 1.0]}, [1.0, 0.5]),
    ],
)
def test_default_regularisation_of_the_distance(option, kwargs, expected):
    model = GeologicalModel(LO, HI)
    data = frame_data()
    if option is None:
        # the scalar field needs data
        direction = data.iloc[[0]].assign(coord=1, gx=1.0, gy=0.0, gz=0.0, val=np.nan)
        data = pd.concat([data, direction], ignore_index=True)
    model.data = data
    frame = model.create_and_add_fold_frame(
        "s1", nelements=500, direction_distance=option, **kwargs
    )
    used = [frame.builder[i].build_arguments["regularisation"] for i in (0, 1)]
    assert used == expected
