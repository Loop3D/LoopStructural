"""Separate direction and distance fields for the coordinates of a structural frame.

One scalar field cannot give the direction and the distance of a frame
coordinate on a curved surface: if the gradient stays in the surface, its length
must change along the surface. Here a coordinate has two fields:

- a unit direction ``t``, calculated at each point from coordinate 0 and a heading
- a distance ``T``, a scalar field with ``t . grad(T) = rate`` and ``T = 0`` on a
  start surface

``grad(T)`` is not parallel to ``t``. Use :meth:`BaseFeature.evaluate_direction`
for a direction, and ``evaluate_gradient`` only for the derivative of ``T``.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from loop_interpolation import DiscreteInterpolator
from numpy.typing import ArrayLike

from ...utils import getLogger
from ._base_geological_feature import BaseFeature
from ._geological_feature import GeologicalFeature

logger = getLogger(__name__)


def unit(vectors: np.ndarray) -> np.ndarray:
    """Normalise vectors (N, 3). A vector of length 0 gives NaN."""
    vectors = np.asarray(vectors, dtype=float)
    length = np.linalg.norm(vectors, axis=1, keepdims=True)
    return np.divide(vectors, length, out=np.full_like(vectors, np.nan), where=length > 0)


def project_to_surface(vectors: np.ndarray, normals: np.ndarray) -> np.ndarray:
    """Remove the part of ``vectors`` that is parallel to the unit ``normals``."""
    return vectors - np.einsum("ij,ij->i", vectors, normals)[:, None] * normals


def _vector_field(value: ArrayLike | Callable) -> Callable:
    """Make a function of points from a constant vector or from a function."""
    if callable(value):
        return value
    vector = np.asarray(value, dtype=float)
    if vector.shape != (3,) or not np.linalg.norm(vector) > 0:
        raise ValueError(f"Need a function or a vector of 3 components, got {value}")
    return lambda points: np.tile(vector, (len(points), 1))


class StartSurface:
    """The surface where the distance is zero.

    Parameters
    ----------
    function : callable
        takes world points (N, 3) and returns a scalar that is zero on the surface
        and has a different sign on each side
    """

    def __init__(self, function: Callable) -> None:
        self.function = function

    @classmethod
    def plane(cls, point: ArrayLike, normal: ArrayLike) -> StartSurface:
        """Make a plane from a point and a normal vector."""
        point, normal = np.asarray(point, dtype=float), np.asarray(normal, dtype=float)
        return cls(lambda points: (points - point) @ normal)

    @classmethod
    def level(cls, feature: BaseFeature, value: float = 0.0) -> StartSurface:
        """Make the surface ``feature = value``."""
        return cls(lambda points: feature.evaluate_value(points, ignore_regions=True) - value)

    def __call__(self, points: np.ndarray) -> np.ndarray:
        """Evaluate the signed function of the surface at world points."""
        return np.asarray(self.function(points), dtype=float)

    def sample(
        self, interpolator: DiscreteInterpolator, n: int = 500, nsteps: int = 25
    ) -> np.ndarray:
        """Find points on the surface inside the support of an interpolator.

        The points are the linear zero crossings on the edges of a regular grid.

        Parameters
        ----------
        interpolator : DiscreteInterpolator
            gives the box and the local coordinates
        n : int
            maximum number of points
        nsteps : int
            number of grid nodes on each axis

        Returns
        -------
        np.ndarray
            world points, shape (M, 3) with ``M <= n``
        """
        support = interpolator.support
        origin, maximum = np.asarray(support.origin), np.asarray(support.maximum)
        margin = 1e-6 * (maximum - origin)
        axes = [np.linspace(a, b, nsteps) for a, b in zip(origin + margin, maximum - margin)]
        local = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
        world = interpolator.local_to_world_points(local.reshape(-1, 3))
        value = self(world).reshape(local.shape[:3])
        world = world.reshape(local.shape)
        found = []
        for axis in range(3):
            first = [slice(None)] * 3
            second = [slice(None)] * 3
            first[axis], second[axis] = slice(None, -1), slice(1, None)
            a, b = value[tuple(first)], value[tuple(second)]
            # a zero on a node belongs to one edge only
            crossing = np.isfinite(a) & np.isfinite(b) & ((a <= 0) != (b <= 0))
            part = (a[crossing] / (a[crossing] - b[crossing]))[:, None]
            p, q = world[tuple(first)][crossing], world[tuple(second)][crossing]
            found.append(p + part * (q - p))
        points = np.vstack(found)
        if len(points) > n:
            points = points[np.random.default_rng(0).permutation(len(points))[:n]]
        return points


@dataclass(eq=False)
class DirectionDistance:
    """Settings for a frame coordinate with a separate direction and distance.

    The direction comes from one of these, in this order:

    1. ``heading``: the direction is the heading, projected into the surfaces of
       coordinate 0.
    2. ``axis`` and ``pitch``: with ``s`` the axis projected into the surface and ``n``
       the normal, the direction is ``cos(pitch) (s x n) + sin(pitch) s``.
    3. The fold of a folded fold frame: its fold axis is the ``axis``. The pitch is 0 if
       it is not given, so the direction goes across the parent fold.
    4. The mean of the orientation data of coordinate 1 is the heading.

    Parameters
    ----------
    axis : array_like or callable, optional
        a vector, or a function of the world points
    pitch : float, optional
        angle in degrees. If it is None, ``axis`` is given and coordinate 1 has
        orientation data, the pitch is fitted to these data. Without data it is 0.
    heading : array_like or callable, optional
        a vector, or a function of the world points
    start : StartSurface, optional
        where the distance is zero. Default: the hinge surface of the parent fold for a
        folded fold frame, otherwise the plane normal to the direction at the centre of
        the data.
    rate : float
        change of the distance for each unit of length along the direction
    weight : float
        weight of the rows ``t . grad(T) = rate``
    start_weight : float
        weight of the points on the start surface
    regularisation : float
        regularisation of the distance, if the frame gets no ``regularisation``. It is
        less than for a scalar field: in a tight fold the distance changes quickly
        across the layers, and a value of 1 makes it too short.
    n_start : int
        maximum number of points on the start surface
    min_gradient : float
        there is no direction where the length of the gradient of coordinate 0 is less
        than this part of its median
    min_sine : float
        there is no direction where the sine of the angle between the heading (or the
        axis) and the normal is less than this value
    """

    axis: ArrayLike | Callable | None = None
    pitch: float | None = None
    heading: ArrayLike | Callable | None = None
    start: StartSurface | None = None
    rate: float = 1.0
    weight: float = 1.0
    start_weight: float = 1.0
    regularisation: float = 0.1
    n_start: int = field(default=500, repr=False)
    min_gradient: float = field(default=0.1, repr=False)
    min_sine: float = field(default=0.05, repr=False)

    def __post_init__(self) -> None:
        """Refuse settings that have no clear meaning."""
        if self.heading is not None and (self.axis is not None or self.pitch is not None):
            raise ValueError("Give a heading, or an axis and a pitch, but not both")
        if self.rate == 0:
            raise ValueError("The rate must not be 0")


class FrameDirection:
    """Unit direction in the surfaces of a feature.

    Parameters
    ----------
    surface : BaseFeature
        the feature whose level sets contain the direction (coordinate 0)
    heading, axis, pitch
        see :class:`DirectionDistance`. The pitch is in degrees.
    min_sine : float
        see :class:`DirectionDistance`
    """

    def __init__(
        self,
        surface: BaseFeature,
        heading: ArrayLike | Callable | None = None,
        axis: ArrayLike | Callable | None = None,
        pitch: float = 0.0,
        min_sine: float = 0.05,
    ) -> None:
        if (heading is None) == (axis is None):
            raise ValueError("Give a heading or an axis")
        self.surface = surface
        self.heading = None if heading is None else _vector_field(heading)
        self.axis = None if axis is None else _vector_field(axis)
        self.pitch = pitch
        self.min_sine = min_sine

    def evaluate(self, points: np.ndarray, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
        """Calculate the direction and the length of the gradient of the surface feature.

        Parameters
        ----------
        points : np.ndarray
            world points, shape (N, 3)
        **kwargs
            passed to ``evaluate_gradient`` of the surface feature

        Returns
        -------
        tuple
            unit vectors (N, 3), NaN where there is no direction, and lengths (N,)
        """
        points = np.asarray(points, dtype=float)
        gradient = np.array(self.surface.evaluate_gradient(points, **kwargs), dtype=float)
        normal = unit(gradient)
        reference = self.axis if self.heading is None else self.heading
        in_surface = project_to_surface(unit(reference(points)), normal)
        in_surface[~(np.linalg.norm(in_surface, axis=1) >= self.min_sine)] = np.nan
        direction = unit(in_surface)
        if self.heading is None:
            pitch = np.deg2rad(self.pitch)
            direction = np.cos(pitch) * np.cross(direction, normal) + np.sin(pitch) * direction
        return direction, np.linalg.norm(gradient, axis=1)

    def __call__(self, points: np.ndarray, **kwargs: object) -> np.ndarray:
        """Calculate the unit direction at world points."""
        return self.evaluate(points, **kwargs)[0]

    def fit_pitch(self, points: np.ndarray, vectors: np.ndarray) -> float:
        """Set the pitch to the mean pitch of direction observations.

        The mean uses double angles, so a few observations with the opposite sign do
        not change the line. The sign is the sign of the majority.
        """
        normal = unit(self.surface.evaluate_gradient(points, ignore_regions=True))
        strike = unit(project_to_surface(unit(self.axis(points)), normal))
        across = np.cross(strike, normal)
        vectors = unit(project_to_surface(unit(vectors), normal))
        a, b = np.einsum("ij,ij->i", vectors, strike), np.einsum("ij,ij->i", vectors, across)
        angle = np.arctan2(a, b)
        angle = angle[np.isfinite(angle)]
        if len(angle) == 0:
            raise ValueError("No orientation observation gives a pitch")
        pitch = np.angle(np.mean(np.exp(2j * angle))) / 2
        if np.sum(np.sign(np.cos(angle - pitch))) < 0:
            pitch += np.pi
        self.pitch = float(np.rad2deg(pitch))
        return self.pitch


class DistanceFeature(GeologicalFeature):
    """Frame coordinate with a separate direction and distance.

    ``evaluate_value`` is the distance ``T``, ``evaluate_direction`` is the direction
    ``t`` and ``evaluate_gradient`` is the gradient of ``T``.
    """

    def evaluate_direction(
        self, pos: np.ndarray, ignore_regions: bool = False, **kwargs: object
    ) -> np.ndarray:
        """Calculate the unit direction of the coordinate, NaN where it is not defined."""
        self.builder.up_to_date()
        return self.builder.direction(pos, ignore_regions=ignore_regions, **kwargs)

    def path_distance(
        self, points: np.ndarray, step: float | None = None, max_length: float | None = None
    ) -> np.ndarray:
        """Trace each point along the direction to the start surface.

        This does not use the interpolated distance, so it is an independent check.

        Parameters
        ----------
        points : np.ndarray
            world points, shape (N, 3)
        step : float, optional
            length of a step, default half the smallest cell size of the support
        max_length : float, optional
            length where a trace stops, default 4 times the diagonal of the support

        Returns
        -------
        np.ndarray
            signed path length multiplied by the rate. NaN where the path leaves the
            support, or comes to a point without a direction, before the start surface.
        """
        self.builder.up_to_date()
        support = self.interpolator.support
        size = np.asarray(support.maximum) - np.asarray(support.origin)
        step = 0.5 * float(np.min(support.step_vector)) if step is None else step
        max_length = 4 * float(np.linalg.norm(size)) if max_length is None else max_length
        points = np.asarray(points, dtype=float)
        result = np.full(len(points), np.nan)
        for sense in (-1.0, 1.0):
            length = self._trace(points, sense, step, max_length)
            better = np.isfinite(length) & ~(np.abs(result) <= length)
            result[better] = -sense * length[better]
        return result * self.builder.settings.rate

    def _trace(
        self, points: np.ndarray, sense: float, step: float, max_length: float
    ) -> np.ndarray:
        """Length of the Runge-Kutta 4 path from the points to the start surface."""
        support = self.interpolator.support
        origin, maximum = np.asarray(support.origin), np.asarray(support.maximum)

        def t(p: np.ndarray) -> np.ndarray:
            return sense * self.builder.direction(p, ignore_regions=True)

        def inside(p: np.ndarray) -> np.ndarray:
            local = self.interpolator.world_to_local_points(p)
            return ((local >= origin) & (local <= maximum)).all(axis=1)

        start = self.builder.start
        x = points.copy()
        side = start(x)
        length = np.full(len(x), np.nan)
        length[side == 0] = 0.0
        active = np.flatnonzero(np.isfinite(side) & (side != 0))
        for i in range(int(np.ceil(max_length / step))):
            if len(active) == 0:
                break
            p = x[active]
            k1 = t(p)
            k2 = t(p + step / 2 * k1)
            k3 = t(p + step / 2 * k2)
            k4 = t(p + step * k3)
            new = p + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            new_side = np.full(len(new), np.nan)
            ok = np.isfinite(new).all(axis=1)
            ok[ok] = inside(new[ok])
            if ok.any():
                new_side[ok] = start(new[ok])
            ok = np.isfinite(new_side)
            old = side[active]
            crossed = ok & ((new_side > 0) != (old > 0))
            part = old[crossed] / (old[crossed] - new_side[crossed])
            length[active[crossed]] = (i + part) * step
            go_on = ok & ~crossed
            x[active[go_on]], side[active[go_on]] = new[go_on], new_side[go_on]
            active = active[go_on]
        return length

    def copy(self, name: str | None = None) -> DistanceFeature:
        """Make a copy that shares the builder."""
        return DistanceFeature(
            name=name or f"{self.name}_copy",
            faults=self.faults,
            regions=[],
            builder=self.builder,
            model=self.model,
        )
