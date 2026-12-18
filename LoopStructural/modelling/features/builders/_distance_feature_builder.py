"""Builder for a frame coordinate with a separate direction and distance."""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np
from loop_interpolation import P1Interpolator

from ....geometry import BoundingBox
from ....utils import InterpolatorError, getLogger
from ....utils._fault_block import restore_through
from .._base_geological_feature import BaseFeature
from .._direction_distance import (
    DirectionDistance,
    DistanceFeature,
    FrameDirection,
    StartSurface,
)
from ._geological_feature_builder import GeologicalFeatureBuilder

if TYPE_CHECKING:
    from ..fold import FoldEvent

logger = getLogger(__name__)


class DistanceFeatureBuilder(GeologicalFeatureBuilder):
    """Build the distance ``T`` of a frame coordinate from a direction ``t``.

    The least-squares system has the rows ``t . grad(T) = rate`` in each cell,
    ``T = 0`` on the start surface, the value data of the coordinate and the
    regularisation. The orientation data of the coordinate are used only for the
    direction.

    Parameters
    ----------
    surface : GeologicalFeature
        coordinate 0 of the frame
    settings : DirectionDistance
        how to make the direction and the start surface
    fold : FoldEvent, optional
        the fold of coordinate 0, for a folded fold frame
    interpolatortype, bounding_box, nelements, name, **kwargs
        see :class:`GeologicalFeatureBuilder`
    """

    def __init__(
        self,
        interpolatortype: str,
        bounding_box: BoundingBox,
        nelements: int = 1000,
        name: str = "Feature",
        *,
        surface: BaseFeature,
        settings: DirectionDistance,
        fold: FoldEvent | None = None,
        **kwargs: object,
    ) -> None:
        super().__init__(interpolatortype, bounding_box, nelements, name, **kwargs)
        self.surface = surface
        self.settings = settings
        self.update_build_arguments({"regularisation": settings.regularisation})
        self.fold = fold
        self.direction: FrameDirection | None = None
        self.start: StartSurface | None = None
        self.start_points = np.zeros((0, 3))
        self._surface_solution = None
        self._feature = DistanceFeature(self._name, builder=self, regions=[], faults=self.faults)

    def up_to_date(self, callback: Callable | None = None) -> None:
        """Build the distance again if coordinate 0 has a new solution."""
        if self.surface.builder is not None:
            self.surface.builder.up_to_date()
            if self.surface.interpolator.c is not self._surface_solution:
                self._up_to_date = False
        super().up_to_date(callback=callback)

    def _make_direction(self) -> FrameDirection:
        """Make the direction from the settings, the fold or the orientation data."""
        settings = self.settings
        data = self.get_orientation_constraints()
        if settings.heading is not None:
            return FrameDirection(
                self.surface, heading=settings.heading, min_sine=settings.min_sine
            )
        axis, pitch = settings.axis, settings.pitch
        if axis is None and self.fold is not None:
            # Go across the parent fold. The start surface is a hinge surface of this fold,
            # so a direction near its axis would not come to the start surface.
            axis = self.fold.get_fold_axis_orientation
            pitch = pitch or 0.0
            if len(data) > 0:
                logger.info(f"{self.name}: the orientation data of this coordinate are not used")
        if axis is not None:
            direction = FrameDirection(
                self.surface, axis=axis, pitch=pitch or 0.0, min_sine=settings.min_sine
            )
            if pitch is None and len(data) > 0:
                direction.fit_pitch(data[:, :3], data[:, 3:6])
                logger.info(f"{self.name}: fitted pitch {direction.pitch} degrees")
            return direction
        if len(data) == 0:
            raise InterpolatorError(
                f"{self.name} has no direction: give a heading, an axis or orientation data"
            )
        mean = np.mean(data[:, 3:6] / np.linalg.norm(data[:, 3:6], axis=1)[:, None], axis=0)
        return FrameDirection(self.surface, heading=mean, min_sine=settings.min_sine)

    def _make_start(self) -> StartSurface:
        """Make the start surface from the settings, the parent fold or the data."""
        if self.settings.start is not None:
            return self.settings.start
        centre = np.mean(self.surface.builder.get_data_locations(), axis=0)
        if self.fold is not None:
            parent = self.fold.foldframe[0]
            return StartSurface.level(parent, self._hinge_value(parent, centre))
        normal = self.direction(centre[None, :], ignore_regions=True)[0]
        if not np.isfinite(normal).all():
            raise InterpolatorError(
                f"{self.name} has no direction at the centre of the data, give a start surface"
            )
        return StartSurface.plane(centre, normal)

    def _hinge_value(self, parent: BaseFeature, centre: np.ndarray) -> float:
        """Value of the parent coordinate 0 at the hinge that is nearest to the data."""
        points = self.surface.builder.get_data_locations()
        value = parent.evaluate_value(points, ignore_regions=True)
        middle = float(parent.evaluate_value(centre[None, :], ignore_regions=True)[0])
        if not np.isfinite(middle):
            middle = float(np.nanmedian(value))
        s = np.linspace(np.nanmin(value), np.nanmax(value), 2001)
        angle = np.asarray(self.fold.fold_limb_rotation(s), dtype=float)
        change = np.flatnonzero((angle[:-1] <= 0) != (angle[1:] <= 0))
        if len(change) == 0:
            logger.warning(f"{self.name}: the parent fold has no hinge in the data, use the centre")
            return middle
        part = angle[change] / (angle[change] - angle[change + 1])
        hinge = s[change] + part * (s[change + 1] - s[change])
        return float(hinge[np.argmin(np.abs(hinge - middle))])

    def add_data_to_interpolator(
        self, constrained: bool = False, force_constrained: bool = False, **kwargs: object
    ) -> None:
        """Add the value data and the start points as value constraints."""
        self.start_points = self.start.sample(self.interpolator, self.settings.n_start)
        if len(self.start_points) == 0:
            raise InterpolatorError(f"The start surface of {self.name} is not in the model")
        n = len(self.start_points)
        rows = np.vstack(
            [
                self.get_value_constraints(),
                np.c_[self.start_points, np.zeros(n), np.full(n, self.settings.start_weight)],
            ]
        )
        rows[:, :3] = restore_through(rows[:, :3], self.faults)
        self.interpolator.set_value_constraints(rows)
        self.data_added = True
        self._up_to_date = False

    def install_gradient_constraint(self) -> None:
        """Add the rows ``t . grad(T) = rate`` at the centre of each cell."""
        name = f"{self.surface.name}_distance"
        self.excluded_rows.pop(name, None)
        support = self.interpolator.support
        points = support.barycentre
        direction, length = self.direction.evaluate(
            self.interpolator.local_to_world_points(points), ignore_regions=True
        )
        valid = np.isfinite(direction).all(axis=1)
        strong = length >= self.settings.min_gradient * np.nanmedian(length)
        excluded = {
            "no_direction": int((~valid).sum()),
            "weak_reference_gradient": int((valid & ~strong).sum()),
        }
        if any(excluded.values()):
            self.excluded_rows[name] = {k: v for k, v in excluded.items() if v > 0}
        valid &= strong
        if not valid.any():
            raise InterpolatorError(f"{self.name} has no direction in the model")
        weight = np.full(valid.sum(), float(self.settings.weight))
        if isinstance(self.interpolator, P1Interpolator):
            # P1 multiplies the weight by the element size, so the weight would
            # change with the length unit of the model
            weight = weight / np.asarray(support.element_size)[valid]
        self.interpolator.add_gradient_orthogonal_constraints(
            points[valid],
            self.interpolator.world_to_local_vectors(direction[valid]),
            w=weight,
            b=self.settings.rate,
            name=name,
        )

    def build(self, data_region: float | None = None, **kwargs: object) -> DistanceFeature:
        """Make the direction and the start surface, then solve the distance."""
        if kwargs.get("solver") == "native":
            # the native solver has no row with a target that is not 0
            logger.warning(f"{self.name}: solver 'native' is not possible here, use 'cg'")
            kwargs["solver"] = "cg"
        if self.surface.builder is not None:
            self.surface.builder.up_to_date()
            self._surface_solution = self.surface.interpolator.c
        self.direction = self._make_direction()
        self.start = self._make_start()
        self.data_added = False
        return super().build(data_region=data_region, **kwargs)
