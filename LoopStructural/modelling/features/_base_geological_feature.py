from __future__ import annotations

from abc import ABCMeta, abstractmethod

import numpy as np
from loop_common._revision_counter import bump_revision

from LoopStructural.geometry import VectorPoints
from LoopStructural.modelling.features import FeatureType
from LoopStructural.utils import LoopIsosurfacer, LoopValueError, getLogger, surface_list
from LoopStructural.utils._fault_block import block_kwargs, is_in, restore_through
from LoopStructural.utils.regions import BaseRegion
from LoopStructural.utils.typing import NumericInput

from ..core._change_tracking import _RevisionList
from ._evaluation import evaluation_scope

logger = getLogger(__name__)


def _reachable_features(start) -> dict:
    """Walk the same edges evaluate_value/_apply_faults traverse at runtime and
    return every feature reachable from `start`, keyed by id().

    A feature can trigger evaluation of two kinds of dependency: the faults in
    its own `faults` list, and -- for structural frames such as FaultSegment --
    the coordinate features that make up the frame (evaluating the frame means
    evaluating its components, which in turn apply their own faults). Mirroring
    both edge types here means a cycle anywhere in that call graph is caught
    before it can cause unbounded recursion at evaluation time.
    """
    seen = {}
    stack = [start]
    while stack:
        current = stack.pop()
        neighbours = list(getattr(current, '_faults', None) or [])
        neighbours.extend(getattr(current, 'features', None) or [])
        for neighbour in neighbours:
            if neighbour is None or id(neighbour) in seen:
                continue
            seen[id(neighbour)] = neighbour
            stack.append(neighbour)
    return seen


class BaseFeature(metaclass=ABCMeta):
    """
    Base class for geological features.
    """

    # A change of one of these attributes bumps ``_revision`` (D4).
    _revision: int = 0
    _TRACKED_ATTRIBUTES = frozenset({"name", "regions", "_faults", "faults_enabled", "builder"})

    def __setattr__(self, name: str, value) -> None:
        # a list that is already wrapped is kept: the frame members share one regions list
        wrap = name in ("regions", "_faults") and isinstance(value, list)
        if wrap and type(value) is not _RevisionList:
            value = _RevisionList(value, owner=self)
        object.__setattr__(self, name, value)
        if name in type(self)._TRACKED_ATTRIBUTES:
            object.__setattr__(self, "_revision", bump_revision())

    def __setstate__(self, state: dict) -> None:
        self.__dict__.update(state)
        for name in ("regions", "_faults"):
            if isinstance(self.__dict__.get(name), list):
                self.__dict__[name] = _RevisionList(self.__dict__[name], owner=self)

    def __init__(
        self,
        name: str,
        model=None,
        faults: list | None = None,
        regions: list | None = None,
        builder=None,
    ):
        """Base geological feature, this is a virtual class and should not be
        used directly. Inheret from this to implement a new type of geological
        feature or use one of the exisitng implementations

        Parameters
        ----------
        name :
            Name of the geological feature to add
        model : GeologicalModel, optional
            the model the feature is associated with, by default None
        faults : list, optional
            any faults that fault this feature, by default []
        regions : list, optional
            any regions that affect this feature, by default []
        builder : GeologicalFeatureBuilder, optional
            the builder of the feature, by default None
        """
        self.name = name
        self.type = FeatureType.BASE
        self.regions = list(regions) if regions else []
        self._faults = []
        if faults:
            self.faults = faults
        self._model = model
        self.builder = builder
        self.faults_enabled = True
        self._min = None
        self._max = None

    @property
    def faults(self):
        return self._faults

    @faults.setter
    def faults(self, faults: list):
        _faults = []
        try:
            for f in faults:
                if not issubclass(type(f), BaseFeature):
                    raise TypeError("Faults must be a list of BaseFeature")
                _faults.append(f)
        except TypeError:
            logger.error(
                f'Faults must be a list of BaseFeature \n Trying to set using {type(faults)}'
            )
            raise TypeError("Faults must be a list of BaseFeature")

        for f in _faults:
            if f is self:
                raise LoopValueError(
                    f"Cannot add fault '{f.name}' to itself: a feature cannot be its own fault"
                )
            reachable = _reachable_features(f)
            if id(self) in reachable:
                raise LoopValueError(
                    f"Adding fault '{f.name}' to '{self.name}' would create a circular "
                    "fault dependency (evaluating it would eventually re-evaluate "
                    f"'{self.name}' itself). Check the fault relationships between "
                    f"'{self.name}' and '{f.name}'."
                )

        self._faults = _faults

    def to_json(self):
        """
        Returns a json representation of the geological feature

        Returns
        -------
        json : dict
            json representation of the geological feature
        """
        json = {}
        json["name"] = self.name
        json["regions"] = [r.to_json() for r in self.regions]
        json["faults"] = [f.name for f in self.faults]
        json["type"] = self.type
        return json

    def __str__(self):
        _str = "-----------------------------------------------------\n"
        _str += f"{self.name} {self.type} \n"
        _str += "-----------------------------------------------------\n"
        _str += f"\t{len(self.regions)} regions\n"
        for r in self.regions:
            _str += f"\t \t{r.__str__}\n"
        _str += f"\t{len(self.faults)} faults.\n"
        _str += f"\tFault enabled {self.faults_enabled}\n"

        for f in self.faults:
            _str += f"\t \t{f.__str__}\n"
        return _str

    def __repr__(self):
        return self.__str__()

    @property
    def model(self):
        return self._model

    @model.setter
    def model(self, model):
        from LoopStructural import GeologicalModel

        # causes circular import, could delay import?
        if isinstance(model, GeologicalModel):
            self._model = model
        elif not model:
            self._model = None
            logger.error("Model not set")
        else:
            raise TypeError("Model must be a GeologicalModel")

    def toggle_faults(self):
        """
        Turn the fault off for a feature
        This function is only really used for debugging or creating methods
        explanation figures

        Returns
        -------

        """
        logger.warning(f"Toggling faults for feature {self.name}")
        self.faults_enabled = not self.faults_enabled

    def add_region(self, region):
        """
        Adds a region where the geological feature is active to the model.

        Parameters
        ----------
        region : boolean function(x,y,z)
                returns true if inside region, false if outside
                can be passed as a lambda function e.g.
                lambda pos : feature.evaluate_value(pos) > 0

        Returns
        -------

        """
        self.regions.append(region)

    def __call__(self, xyz, *, block=None):
        """Calls evaluate_value method

        Parameters
        ----------
        xyz : np.ndarray
            location to evaluate feature
        block : dict, optional
            fault block, passed to evaluate_value if given

        Returns
        -------
        np.ndarray
            the value of the feature at the locations
        """
        return self.evaluate_value(xyz, **block_kwargs(block))

    @abstractmethod
    def evaluate_value(self, pos, ignore_regions=False):
        """
        Evaluate the feature at a given position.
        """
        raise NotImplementedError

    def evaluate_normalised_value(self, pos: NumericInput):
        """Evaluate the feature value scaling between 0 and 1

        Parameters
        ----------
        pos : NumericInput
            An array or arraylike object with locations
        """
        with evaluation_scope(self.model):
            value = self.evaluate_value(pos)
            return (value - self.min()) / (self.max() - self.min())

    def _calculate_mask(
        self, evaluation_points: np.ndarray, ignore_regions=False, block=None,
        restored_through=(),
    ) -> np.ndarray:
        """Calculate the mask for which evaluation points need to be calculated

        Parameters
        ----------
        evaluation_points : np.ndarray
            location to be evaluated, Nx3 array
        block : dict, optional
            fault block, passed on to the regions that are features or
            region objects (a plain function region is called without it)
        restored_through : sequence of FaultSegment
            faults whose restoration the points already have. A region that
            is an unconformity is read without applying them again: the
            frame of a fault that younger faults displace is built in the
            restored space, and it ends on the unconformity in that space.

        Returns
        -------
        np.ndarray
            bool mask Nx1 ndarray
        """
        mask = np.zeros(evaluation_points.shape[0]).astype(bool)

        mask[:] = True
        if not ignore_regions:
            # check regions
            for r in self.regions:
                kwargs = block_kwargs(block) if isinstance(r, (BaseRegion, BaseFeature)) else {}
                if restored_through and getattr(r, "takes_restored_through", False):
                    kwargs["restored_through"] = tuple(restored_through)
                mask = np.logical_and(mask, r(evaluation_points, **kwargs))
        return mask

    def _apply_faults(
        self, evaluation_points: np.ndarray, reverse: bool = False, block=None,
        restored_through=(),
    ) -> np.ndarray:
        """Calculate the restored location of the points given any faults if faults are enabled

        Parameters
        ----------
        evaluation_points : np.ndarray
            location to be evaluated, Nx3 array
        block : dict, optional
            fault block, see :meth:`FaultSegment.apply_to_points`
        restored_through : sequence of FaultSegment
            faults whose restoration the points already have (skipped)

        Returns
        -------
        np.ndarray
            faulted value Nx1 ndarray
        """

        if self.faults_enabled:
            from . import _native_faults

            native = _native_faults.restore(
                self,
                evaluation_points,
                reverse=reverse,
                block=block,
                restored_through=restored_through,
            )
            if native is not None:
                return native
            evaluation_points = restore_through(
                evaluation_points,
                self.faults,
                reverse=reverse,
                block=block,
                restored_through=restored_through,
                owner=self,
            )
        return evaluation_points

    def _unrestored_faults(self, restored_through=()) -> list:
        """The faults of the feature that the points have not been restored through."""
        if not self.faults_enabled:
            return []
        return [f for f in self.faults if not is_in(f, restored_through)]

    @abstractmethod
    def evaluate_gradient(self, pos, ignore_regions=False):
        """
        Evaluate the gradient of the feature at a given position.
        """

        raise NotImplementedError

    def min(self):
        """Calculate the min value of the geological feature
        in the model

        Returns
        -------
        minimum, float
            min value of the feature evaluated on a regular grid in the model domain
        """
        if self.model is None:
            return 0

        return np.nanmin(self.evaluate_value(self.model.regular_grid(nsteps=(10, 10, 10))))

    def max(self):
        """Calculate the maximum value of the geological feature
        in the model

        Returns
        -------
        maximum, float
            max value of the feature evaluated on a regular grid in the model domain
        """
        if self.model is None:
            return 0
        return np.nanmax(self.evaluate_value(self.model.regular_grid(nsteps=(10, 10, 10))))

    def __tojson__(self):
        regions = [r.name for r in self.regions]
        faults = [f.name for f in self.faults]
        return {
            "name": self.name,
            "type": self.type,
            "regions": regions,
            "faults": faults,
        }

    def surfaces(
        self,
        value: float | list[float | int] | None = None,
        bounding_box=None,
        name: list[str] | str | None = None,
        colours: str | np.ndarray | None = None,
    ) -> surface_list:
        """Find the surfaces of the geological feature at a given value

        Parameters
        ----------
        value : Union[float, int, List[float, int]]
            value or list of values to find the surface of the feature

        Returns
        -------
        list
            list of surfaces
        """
        if bounding_box is None:
            if self.model is None:
                raise ValueError("Must specify bounding box")
            bounding_box = self.model.bounding_box
        regions = self.regions

        try:
            # A region can also be a plain callable (e.g. the lambdas
            # add_domain_fault_below/above attach for a domain-fault crop),
            # not just another BaseFeature -- those have no .name/.parent,
            # so getattr(..., None) rather than direct attribute access,
            # or this raises AttributeError and silently drops every
            # surface for any feature cropped by a domain fault.
            self.regions = [
                r
                for r in self.regions
                if getattr(r, 'name', None) != self.name
                and getattr(getattr(r, 'parent', None), 'name', None) != self.name
            ]

            callable = lambda xyz: self.evaluate_value(xyz)
            isosurfacer = LoopIsosurfacer(bounding_box, callable=callable)
            if name is None and self.name is not None:
                name = self.name
            surfaces = isosurfacer.fit(value, name, colours=colours)
        except (ValueError, RuntimeError, TypeError, IndexError, AttributeError) as e:
            logger.error(f"Failed to create surface for {self.name} at value {value}")
            logger.error(e)
            surfaces = []
        finally:
            self.regions = regions

        return surfaces

    def scalar_field(self, bounding_box=None):
        """Create a scalar field for the feature

        Parameters
        ----------
        bounding_box : Optional[BoundingBox], optional
            bounding box to evaluate the scalar field in, by default None

        Returns
        -------
        np.ndarray
            scalar field
        """
        if bounding_box is None:
            if self.model is None:
                raise ValueError("Must specify bounding box")
            bounding_box = self.model.bounding_box
        grid = bounding_box.structured_grid(name=self.name)
        value = self.evaluate_value(bounding_box.regular_grid(local=False, order='F'))
        grid.properties[self.name] = value

        value = self.evaluate_value(bounding_box.reproject(bounding_box.cell_centres(order='F')))
        grid.cell_properties[self.name] = value
        return grid

    def gradient_norm_scalar_field(self, bounding_box=None):
        """Create a scalar field for the gradient norm of the feature

        Parameters
        ----------
        bounding_box : Optional[BoundingBox], optional
            bounding box to evaluate the scalar field in, by default None

        Returns
        -------
        np.ndarray
            scalar field of the gradient norm
        """
        if bounding_box is None:
            if self.model is None:
                raise ValueError("Must specify bounding box")
            bounding_box = self.model.bounding_box
        grid = bounding_box.structured_grid(name=self.name)
        value = np.linalg.norm(
            self.evaluate_gradient(bounding_box.regular_grid(local=False, order='F')),
            axis=1,
        )
        grid.properties[self.name] = value

        value = np.linalg.norm(
            self.evaluate_gradient(bounding_box.reproject(bounding_box.cell_centres(order='F'))),
            axis=1,
        )
        grid.cell_properties[self.name] = value
        return grid

    def vector_field(self, bounding_box=None, tolerance=0.05, scale=1.0):
        """Create a vector field for the feature

        Parameters
        ----------
        bounding_box : Optional[BoundingBox], optional
            bounding box to evaluate the vector field in, by default None

        Returns
        -------
        np.ndarray
            vector field
        """
        if bounding_box is None:
            if self.model is None:
                raise ValueError("Must specify bounding box")
            bounding_box = self.model.bounding_box
        points = bounding_box.reproject(bounding_box.cell_centres())
        value = self.evaluate_gradient(points)
        return VectorPoints(points, value, self.name)

    @abstractmethod
    def get_data(self, value_map: dict | None = None):
        """Get the data for the feature

        Parameters
        ----------
        value_map : Optional[dict], optional
            map a scalar value to a string, by default None

        Returns
        -------
        dict
            dictionary of data
        """
        raise NotImplementedError

    @abstractmethod
    def copy(self, name: str | None = None):
        """Copy the feature

        Returns
        -------
        BaseFeature
            copied feature
        """
        raise NotImplementedError
