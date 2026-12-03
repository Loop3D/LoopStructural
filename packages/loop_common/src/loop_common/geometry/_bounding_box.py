from __future__ import annotations

import copy
from itertools import product

import numpy as np

from loop_common._revision_counter import bump_revision
from loop_common.logging import get_logger as getLogger

# from LoopStructural.utils.exceptions import LoopValueError
from loop_common.math import rng

from ._rigid import validate_rigid_rotation
from ._structured_grid import PropertyGrid

logger = getLogger(__name__)


class LoopValueError(ValueError):
    """Custom error for invalid values in LoopStructural."""


class BoundingBox:
    _revision: int = 0

    def __init__(
        self,
        origin: np.ndarray | None = None,
        maximum: np.ndarray | None = None,
        nsteps: np.ndarray | None = None,
        step_vector: np.ndarray | None = None,
        dimensions: int | None = 3,
    ):
        """A bounding box for a model, defined by the
        origin, maximum and number of steps in each direction

        Notes
        -----
        ``nsteps`` is used in two ways, so two spacings are provided:

        * Cell-based (interpolation): ``nsteps`` is the number of cells in each
          direction and ``step_vector`` is ``(maximum - origin) / nsteps``. Interpolation
          supports are built from these.
        * Node-based (values on a grid): ``regular_grid`` returns ``nsteps`` points spanning
          the full extent, so the spacing between them is ``node_step_vector``,
          ``(maximum - origin) / (nsteps - 1)``. ``cell_centres`` returns the
          ``nsteps - 1`` centres of the cells between those points. Use this
          convention (as pyvista/VTK ``ImageData`` and ``numpy.linspace`` do)
          when storing values computed at ``regular_grid`` or ``cell_centres``.

        Parameters
        ----------
        dimensions : int, optional
            _description_, by default 3
        origin : Optional[np.ndarray], optional
            _description_, by default None
        maximum : Optional[np.ndarray], optional
            _description_, by default None
        nsteps : Optional[np.ndarray], optional
            _description_, by default None
        """
        self.dimensions = dimensions

        def _coerce_point(point, name):
            if point is None:
                return None
            arr = np.asarray(point, dtype=float)
            if arr.shape != (self.dimensions,):
                logger.warning(
                    f"{name} has shape {arr.shape} but bounding box has {self.dimensions} dimensions"
                )
                raise LoopValueError(f"{name} has incorrect number of dimensions")
            return arr

        origin = _coerce_point(origin, "Origin")
        maximum = _coerce_point(maximum, "Maximum")

        if nsteps is not None:
            if len(nsteps) != dimensions:
                logger.warning(
                    f"Nsteps has {len(nsteps)} dimensions but bounding box has {dimensions}"
                )
                raise LoopValueError("Nsteps has incorrect number of dimensions")
            if np.any(np.asarray(nsteps) <= 0):
                raise LoopValueError("Nsteps must be positive integers")

        if (
            maximum is None
            and nsteps is not None
            and step_vector is not None
            and origin is not None
        ):
            maximum = np.asarray(origin, dtype=float) + np.asarray(nsteps) * np.asarray(
                step_vector, dtype=float
            )

        if origin is not None and maximum is not None and np.any(maximum < origin):
            raise LoopValueError("Maximum must be greater than or equal to origin")

        self._origin = origin
        self._maximum = maximum

        # Local interpolation coordinate frame (world -> local affine transform).
        self._world_to_local = np.eye(4)
        self._local_to_world = np.eye(4)
        self._local_origin = np.zeros(self.dimensions, dtype=float)
        self._local_rotation = np.eye(self.dimensions, dtype=float)

        if self.valid:
            self.nelements = 10_000
        else:
            default_nsteps = np.ones(self.dimensions, dtype=int) * 50
            if self.dimensions == 3:
                default_nsteps[-1] = 25
            self.nsteps = default_nsteps
        if nsteps is not None:
            self.nsteps = np.array(nsteps)

        self.set_local_transform(local_origin=np.zeros(self.dimensions, dtype=float))

        self.name_map = {
            "xmin": (0, 0),
            "ymin": (0, 1),
            "zmin": (0, 2),
            "xmax": (1, 0),
            "ymax": (1, 1),
            "zmax": (1, 2),
            "lower": (0, 2),
            "upper": (1, 2),
            "minx": (0, 0),
            "miny": (0, 1),
            "minz": (0, 2),
            "maxx": (1, 0),
            "maxy": (1, 1),
            "maxz": (1, 2),
        }

    def set_local_transform(
        self,
        local_origin: np.ndarray | None = None,
        rotation_matrix: np.ndarray | None = None,
    ):
        """Set the world->local affine transform used for interpolation coordinates.

        Parameters
        ----------
        local_origin : Optional[np.ndarray]
            World-space origin of the local frame. If None, uses zeros.
        rotation_matrix : Optional[np.ndarray]
            Rotation matrix mapping world axes to local axes.
        """
        if local_origin is None:
            local_origin = np.zeros(self.dimensions, dtype=float)
        local_origin = np.array(local_origin, dtype=float, copy=True)
        if local_origin.shape != (self.dimensions,):
            raise LoopValueError("Local origin has incorrect number of dimensions")
        if not np.all(np.isfinite(local_origin)):
            raise LoopValueError("Local origin must contain only finite values")

        if rotation_matrix is None:
            rotation_matrix = np.eye(self.dimensions, dtype=float)
        rotation_matrix = validate_rigid_rotation(rotation_matrix, self.dimensions)

        self._local_origin = local_origin
        self._local_rotation = rotation_matrix

        world_to_local = np.eye(4)
        world_to_local[: self.dimensions, : self.dimensions] = rotation_matrix
        world_to_local[: self.dimensions, 3] = -rotation_matrix @ local_origin

        self._world_to_local = world_to_local
        self._local_to_world = np.linalg.inv(world_to_local)
        self._revision = bump_revision()

    def local_enclosure(
        self,
        origin: np.ndarray | None = None,
        maximum: np.ndarray | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return local bounds enclosing a world-space axis-aligned box.

        Parameters
        ----------
        origin : np.ndarray, optional
            World-space minimum corner. Defaults to the bounding box origin.
        maximum : np.ndarray, optional
            World-space maximum corner. Defaults to the bounding box maximum.

        Returns
        -------
        tuple[np.ndarray, np.ndarray]
            Local-space minimum and maximum coordinates.

        Raises
        ------
        LoopValueError
            If either bound is missing, invalid, or has the wrong shape.
        """
        if origin is None:
            origin = self._origin
        if maximum is None:
            maximum = self._maximum
        if origin is None or maximum is None:
            raise LoopValueError("Origin and maximum must be set")

        origin = np.asarray(origin, dtype=float)
        maximum = np.asarray(maximum, dtype=float)
        if origin.shape != (self.dimensions,) or maximum.shape != (self.dimensions,):
            raise LoopValueError("Bounds have incorrect number of dimensions")
        if not np.all(np.isfinite(origin)) or not np.all(np.isfinite(maximum)):
            raise LoopValueError("Bounds must contain only finite values")
        if np.any(origin > maximum):
            raise LoopValueError("Maximum must be greater than or equal to origin")

        corners = np.array(list(product(*zip(origin, maximum))), dtype=float)
        local_corners = self.project(corners)
        return np.min(local_corners, axis=0), np.max(local_corners, axis=0)

    def _apply_affine(
        self, xyz: np.ndarray, matrix: np.ndarray, inplace: bool = False
    ) -> np.ndarray:
        arr = np.asarray(xyz, dtype=float)
        is_vector = arr.ndim == 1
        points = arr.reshape(1, -1) if is_vector else arr
        if points.shape[1] != self.dimensions:
            raise LoopValueError(
                f"locations array is {points.shape[1]}D but bounding box is {self.dimensions}"
            )

        hom = np.ones((points.shape[0], 4), dtype=float)
        hom[:, : self.dimensions] = points
        transformed = (matrix @ hom.T).T[:, : self.dimensions]

        if inplace and isinstance(xyz, np.ndarray):
            xyz[...] = transformed.reshape(arr.shape)
            return xyz
        if is_vector:
            return transformed[0]
        return transformed

    @property
    def local_origin(self):
        """World-space origin of the local interpolation frame."""
        return self._local_origin.copy()

    @property
    def local_rotation(self):
        """Rotation matrix that maps world coordinates into local coordinates."""
        return self._local_rotation.copy()

    @property
    def world_to_local_matrix(self):
        """Homogeneous 4x4 matrix for world -> local coordinates."""
        return self._world_to_local.copy()

    @property
    def local_to_world_matrix(self):
        """Homogeneous 4x4 matrix for local -> world coordinates."""
        return self._local_to_world.copy()

    @property
    def valid(self):
        """Check if the bounding box has valid origin and maximum values.

        Returns
        -------
        bool
            True if both origin and maximum are set, False otherwise
        """
        return self._origin is not None and self._maximum is not None

    @property
    def origin(self) -> np.ndarray:
        """Get the origin coordinates of the bounding box.

        Returns
        -------
        np.ndarray
            Origin coordinates

        Raises
        ------
        LoopValueError
            If the origin is not set
        """
        if self._origin is None:
            raise LoopValueError("Origin is not set")
        return self._origin

    @origin.setter
    def origin(self, origin: np.ndarray):
        """Set the origin coordinates of the bounding box.

        Parameters
        ----------
        origin : np.ndarray
            Origin coordinates
        """
        if self.dimensions != len(origin):
            logger.warning(
                f"Origin has {len(origin)} dimensions but bounding box has {self.dimensions}"
            )
        self._origin = np.asarray(origin, dtype=float)
        self._revision = bump_revision()

    @property
    def maximum(self) -> np.ndarray:
        """Get the maximum coordinates of the bounding box.

        Returns
        -------
        np.ndarray
            Maximum coordinates

        Raises
        ------
        LoopValueError
            If the maximum is not set
        """
        if self._maximum is None:
            raise LoopValueError("Maximum is not set")
        return self._maximum

    @maximum.setter
    def maximum(self, maximum: np.ndarray):
        """Set the maximum coordinates of the bounding box.

        Parameters
        ----------
        maximum : np.ndarray
            Maximum coordinates
        """
        self._maximum = np.asarray(maximum, dtype=float)
        self._revision = bump_revision()

    @property
    def nelements(self):
        """Get the total number of elements in the bounding box.

        Returns
        -------
        int
            Total number of elements (product of nsteps)
        """

        return self.nsteps.prod()

    @property
    def volume(self):
        """Calculate the volume of the bounding box.

        Returns
        -------
        float
            Volume of the bounding box
        """
        length = self.maximum - self.origin
        length = length.astype(float)
        return np.prod(length)

    @property
    def bb(self):
        """Get a numpy array containing origin and maximum coordinates.

        Returns
        -------
        np.ndarray
            Array with shape (2, n_dimensions) containing [origin, maximum]
        """
        return np.array([self.origin, self.maximum])

    @nelements.setter
    def nelements(self, nelements: float):
        """Update the number of elements in the associated grid
        This is for visualisation, not for the interpolation
        When set it will update the nsteps/step vector for cubic
        elements

        Parameters
        ----------
        nelements : int,float
            The new number of elements
        """
        box_vol = self.volume
        ele_vol = box_vol / nelements
        # calculate the step vector of a regular cube
        step_vector = np.zeros(self.dimensions)
        if self.dimensions == 2:
            step_vector[:] = ele_vol ** (1.0 / 2.0)
        elif self.dimensions == 3:
            step_vector[:] = ele_vol ** (1.0 / 3.0)
        else:
            logger.warning("Can only set nelements for 2d or 3D bounding box")
            return
        # number of steps is the length of the box / step vector
        nsteps = np.ceil((self.maximum - self.origin) / step_vector).astype(int)
        self.nsteps = nsteps
        self._revision = bump_revision()

    @property
    def corners(self) -> np.ndarray:
        """Returns the corners of the bounding box in local coordinates



        Returns
        -------
        np.ndarray
            array of corners in clockwise order

        Raises
        ------
        NotImplementedError
            If the bounding box has a number of dimensions other than 2 or 3
        """

        if self.dimensions == 3:
            return np.array(
                [
                    self.origin.tolist(),
                    [self.maximum[0], self.origin[1], self.origin[2]],
                    [self.maximum[0], self.maximum[1], self.origin[2]],
                    [self.origin[0], self.maximum[1], self.origin[2]],
                    [self.origin[0], self.origin[1], self.maximum[2]],
                    [self.maximum[0], self.origin[1], self.maximum[2]],
                    self.maximum.tolist(),
                    [self.origin[0], self.maximum[1], self.maximum[2]],
                ]
            )
        elif self.dimensions == 2:
            return np.array(
                [
                    self.origin.tolist(),
                    [self.maximum[0], self.origin[1]],
                    self.maximum.tolist(),
                    [self.origin[0], self.maximum[1]],
                ]
            )
        else:
            raise NotImplementedError(
                f"corners not yet supported for a {self.dimensions}D bounding box"
            )

    @property
    def corners_global(self) -> np.ndarray:
        """Returns the corners of the bounding box
        in the original space

        Returns
        -------
        np.ndarray
            corners of the bounding box
        """
        return self.corners

    @property
    def step_vector(self):
        if np.any(self.nsteps == 0):
            raise LoopValueError("Cannot compute step_vector: nsteps contains zero values")
        return (self.maximum - self.origin) / self.nsteps

    @property
    def node_step_vector(self):
        """Spacing between the ``nsteps`` points returned by :meth:`regular_grid`.

        ``(maximum - origin) / (nsteps - 1)``; compare ``step_vector``, which divides
        by ``nsteps`` and is the cell size used to build interpolation supports.
        """
        nodes = np.asarray(self.nsteps, dtype=float)
        if np.any(nodes < 2):
            raise LoopValueError("Cannot compute node_step_vector: nsteps must be at least 2")
        return (self.maximum - self.origin) / (nodes - 1)

    @property
    def length(self):
        return self.maximum - self.origin

    def fit(self, locations: np.ndarray, local_coordinate: bool = False) -> BoundingBox:
        """Initialise the bounding box from a set of points.

        Parameters
        ----------
        locations : np.ndarray
            xyz locations of the points to fit the bbox
        local_coordinate : bool, optional
            whether to set the origin to [0,0,0], by default False

        Returns
        -------
        BoundingBox
            A reference to the bounding box object, note this is not a new bounding box
            it updates the current one in place.

        Raises
        ------
        LoopValueError
            _description_
        """
        if locations.shape[1] != self.dimensions:
            raise LoopValueError(
                f"locations array is {locations.shape[1]}D but bounding box is {self.dimensions}"
            )
        origin = locations.min(axis=0)
        maximum = locations.max(axis=0)
        origin = np.array(origin)
        maximum = np.array(maximum)
        self.origin = origin
        self.maximum = maximum
        if local_coordinate:
            self.set_local_transform(local_origin=origin)
        else:
            self.set_local_transform(local_origin=np.zeros(self.dimensions, dtype=float))
        return self

    def with_buffer(self, buffer: float = 0.2) -> BoundingBox:
        """Create a new bounding box with a buffer around the existing bounding box

        Parameters
        ----------
        buffer : float, optional
            percentage to expand the dimensions by, by default 0.2

        Returns
        -------
        BoundingBox
            The new bounding box object.

        Raises
        ------
        LoopValueError
            if the current bounding box is invalid
        """
        if self.origin is None or self.maximum is None:
            raise LoopValueError("Cannot create bounding box with buffer, no origin or maximum")
        # local coordinates, rescale into the original bounding boxes global coordinates
        origin = self.origin - buffer * np.max(self.maximum - self.origin)
        maximum = self.maximum + buffer * np.max(self.maximum - self.origin)
        buffered = BoundingBox(
            origin=origin,
            maximum=maximum,
            nsteps=self.nsteps,
            dimensions=self.dimensions,
        )
        buffered.set_local_transform(
            local_origin=self.local_origin,
            rotation_matrix=self.local_rotation,
        )
        return buffered

    def __call__(self, xyz):
        xyz = np.asarray(xyz, dtype=float)
        if xyz.ndim == 1:
            xyz = xyz[None, :]
        # Calculate center and half-extents of the box
        center = (self.maximum + self.origin) / 2
        half_extents = (self.maximum - self.origin) / 2

        # Calculate the distance from point to center
        offset = np.abs(xyz - center) - half_extents

        # Inside distance: negative value based on the smallest penetration
        inside_distance = np.min(half_extents - np.abs(xyz - center), axis=1)

        # Outside distance: length of the positive components of offset
        outside_distance = np.linalg.norm(np.maximum(offset, 0), axis=1)

        # If any component of offset is positive, we're outside
        # Otherwise, we're inside and return the negative penetration distance
        distance = np.zeros(xyz.shape[0])
        mask = np.any(offset > 0, axis=1)
        distance[mask] = outside_distance
        distance[~mask] = -inside_distance[~mask]
        return distance
        # return outside_distance if np.any(offset > 0) else -inside_distance

    def get_value(self, name):
        ix, iy = self.name_map.get(name, (-1, -1))
        if ix == -1 and iy == -1:
            raise LoopValueError(f"{name} is not a valid bounding box name")
        if iy == -1:
            return self.origin[ix]

        return self.bb[ix, iy]

    def __getitem__(self, name):
        if isinstance(name, str):
            return self.get_value(name)
        elif isinstance(name, tuple):
            return self.origin
        return self.get_value(name)

    def is_inside(self, xyz):
        xyz = np.array(xyz)
        if len(xyz.shape) == 1:
            xyz = xyz.reshape((1, -1))
        if xyz.shape[1] != self.dimensions:
            raise LoopValueError(
                f"locations array is {xyz.shape[1]}D but bounding box is {self.dimensions}"
            )
        if self.dimensions not in (2, 3):
            raise NotImplementedError(
                f"is_inside not yet supported for a {self.dimensions}D bounding box"
            )
        inside = np.ones(xyz.shape[0], dtype=bool)
        for i in range(self.dimensions):
            inside = np.logical_and(inside, xyz[:, i] > self.origin[i])
            inside = np.logical_and(inside, xyz[:, i] < self.maximum[i])
        return inside

    def regular_grid(
        self,
        nsteps: list | np.ndarray | None = None,
        shuffle: bool = False,
        order: str = "F",
        local: bool = True,
    ) -> np.ndarray:
        """Get the grid of points from the bounding box

        Parameters
        ----------
        nsteps : Optional[Union[list, np.ndarray]], optional
            number of steps, by default None uses self.nsteps
        shuffle : bool, optional
            Whether to return points in order or random, by default False
        order : str, optional
            when flattening using numpy "C" or "F", by default "C"
        local : bool, optional
            Whether to return the points in the local coordinate system of global
            , by default True

        Returns
        -------
        np.ndarray
            numpy array N,3 of the points
        """

        if nsteps is None:
            nsteps = self.nsteps
        coordinates = [
            np.linspace(self.origin[i], self.maximum[i], nsteps[i]) for i in range(self.dimensions)
        ]
        coordinate_grid = np.meshgrid(*coordinates, indexing="ij")
        locs = np.array([coord.flatten(order=order) for coord in coordinate_grid]).T

        if local:
            locs = self.project(locs)

        if shuffle:
            # logger.info("Shuffling points")
            rng.shuffle(locs)
        return locs

    def cell_centres(self, order: str = "F") -> np.ndarray:
        """Get the centres of the cells between the points of :meth:`regular_grid`

        There are ``nsteps - 1`` cells in each direction, each ``node_step_vector`` wide,
        so every centre is inside the bounding box.

        Parameters
        ----------
        order : str, optional
            order of the grid, by default "F"

        Returns
        -------
        np.ndarray
            array of cell centres, in the local coordinate system
        """
        half = 0.5 * self.node_step_vector
        coordinates = [
            np.linspace(self.origin[i] + half[i], self.maximum[i] - half[i], self.nsteps[i] - 1)
            for i in range(self.dimensions)
        ]
        coordinate_grid = np.meshgrid(*coordinates, indexing="ij")
        locs = np.array([coord.flatten(order=order) for coord in coordinate_grid]).T
        return self.project(locs)

    def to_dict(self) -> dict:
        """Export the defining characteristics of the bounding
        box to a dictionary for json serialisation

        Returns
        -------
        dict
            dictionary with origin, maximum and nsteps
        """
        return {
            "origin": self.origin.tolist(),
            "maximum": self.maximum.tolist(),
            "nsteps": self.nsteps.tolist(),
            "local_origin": self.local_origin.tolist(),
            "local_rotation": self.local_rotation.tolist(),
        }

    @classmethod
    def from_dict(cls, data: dict) -> BoundingBox:
        """Create a bounding box from a dictionary

        Parameters
        ----------
        data : dict
            dictionary with origin, maximum and nsteps

        Returns
        -------
        BoundingBox
            bounding box object
        """
        bbox = cls(
            origin=np.array(data["origin"]),
            maximum=np.array(data["maximum"]),
            nsteps=np.array(data["nsteps"]),
        )
        if "local_origin" in data or "local_rotation" in data:
            bbox.set_local_transform(
                local_origin=np.array(data.get("local_origin", np.zeros(bbox.dimensions))),
                rotation_matrix=np.array(
                    data.get("local_rotation", np.eye(bbox.dimensions).tolist())
                ),
            )
        return bbox

    def vtk(self):
        """Export the model as a pyvista RectilinearGrid

        Returns
        -------
        pv.RectilinearGrid
            a pyvista grid object

        Raises
        ------
        ImportError
            If pyvista is not installed raise import error
        """
        try:
            import pyvista as pv
        except ImportError:
            raise ImportError("pyvista is required for vtk support")
        x = np.linspace(self.origin[0], self.maximum[0], self.nsteps[0])
        y = np.linspace(self.origin[1], self.maximum[1], self.nsteps[1])
        z = np.linspace(self.origin[2], self.maximum[2], self.nsteps[2])
        return pv.RectilinearGrid(
            x,
            y,
            z,
        )

    def structured_grid(
        self,
        cell_data: dict[str, np.ndarray] | None = None,
        vertex_data: dict | None = None,
        name: str = "bounding_box",
        local_coordinates: bool = False,
    ) -> PropertyGrid:
        """Create a :class:`PropertyGrid` whose nodes are the points of :meth:`regular_grid`.

        The grid has ``nsteps`` nodes in each direction spanning the bounding box
        (spacing :attr:`node_step_vector`), so values computed at ``regular_grid()`` /
        ``cell_centres()`` can be stored on it directly. For a grid to interpolate on, use
        ``loop_common.supports.StructuredGrid`` (built from ``step_vector``, the cell size).

        Parameters
        ----------
        cell_data : dict, optional
            cell properties to store on the grid (copied)
        vertex_data : dict, optional
            node properties to store on the grid (copied)
        name : str, optional
            name of the grid, by default "bounding_box"
        local_coordinates : bool, optional
            build the grid in the bounding box's local frame, by default False

        Returns
        -------
        PropertyGrid
        """
        # python is passing a reference to the cell_data, vertex_data dicts so we need to
        # copy them to make sure that different instances of PropertyGrid are not sharing the same
        # underlying objects
        if cell_data is None:
            cell_data = {}
        if vertex_data is None:
            vertex_data = {}
        _cell_data = copy.deepcopy(cell_data)
        _vertex_data = copy.deepcopy(vertex_data)
        if local_coordinates:
            # Project all corners of the box through the affine transform and
            # take the min/max over all of them. Projecting only the
            # origin/maximum corners is only exact for translation-only
            # transforms; a rotation can move any of the other corners
            # outside the [origin, maximum] range in local space.
            local_points = self.project(self.corners)
            local_origin = np.min(local_points, axis=0)
            local_maximum = np.max(local_points, axis=0)
            step_vector = (local_maximum - local_origin) / (self.nsteps - 1)
            origin = local_origin
        else:
            step_vector = self.node_step_vector
            origin = self.origin
        return PropertyGrid(
            origin=origin,
            step_vector=step_vector,
            nsteps=self.nsteps,
            cell_properties=_cell_data,
            properties=_vertex_data,
            name=name,
        )

    def project(self, xyz, inplace=False):
        """Project a point into the bounding box

        Parameters
        ----------
        xyz : np.ndarray
            point to project
        inplace : bool, optional
            Whether to modify the input array in place, by default False

        Returns
        -------
        np.ndarray
            projected point
        """
        return self._apply_affine(xyz, self.world_to_local_matrix, inplace=inplace)

    def project_vectors(self, vectors: np.ndarray) -> np.ndarray:
        """Rotate vectors from world frame into local frame."""
        arr = np.asarray(vectors, dtype=float)
        is_vector = arr.ndim == 1
        vec = arr.reshape(1, -1) if is_vector else arr
        if vec.shape[1] != self.dimensions:
            raise LoopValueError(
                f"vector array is {vec.shape[1]}D but bounding box is {self.dimensions}"
            )
        projected = (self.local_rotation @ vec.T).T
        return projected[0] if is_vector else projected

    def scale_by_projection_factor(self, value):
        return value / np.max(self.maximum - self.origin)

    def reproject(self, xyz, inplace=False):
        """Reproject a point from the bounding box to the global space

        Parameters
        ----------
        xyz : np.ndarray
            point to reproject
        inplace : bool, optional
            Whether to modify the input array in place, by default False
        Returns
        -------
        np.ndarray
            reprojected point
        """
        return self._apply_affine(xyz, self.local_to_world_matrix, inplace=inplace)

    def reproject_vectors(self, vectors: np.ndarray) -> np.ndarray:
        """Rotate vectors from local frame back into world frame."""
        arr = np.asarray(vectors, dtype=float)
        is_vector = arr.ndim == 1
        vec = arr.reshape(1, -1) if is_vector else arr
        if vec.shape[1] != self.dimensions:
            raise LoopValueError(
                f"vector array is {vec.shape[1]}D but bounding box is {self.dimensions}"
            )
        rotation = self.local_to_world_matrix[: self.dimensions, : self.dimensions]
        reprojected = (rotation @ vec.T).T
        return reprojected[0] if is_vector else reprojected

    def __repr__(self):
        return f"BoundingBox(origin:{self.origin}, maximum:{self.maximum}, nsteps:{self.nsteps})"

    def __str__(self):
        return f"BoundingBox(origin:{self.origin}, maximum:{self.maximum}, nsteps:{self.nsteps})"

    def __eq__(self, other):
        if not isinstance(other, BoundingBox):
            return False
        return (
            np.allclose(self.origin, other.origin)
            and np.allclose(self.maximum, other.maximum)
            and np.allclose(self.nsteps, other.nsteps)
        )

    def matrix(self, normalise: bool = False) -> np.ndarray:
        """Get the world-to-local transformation matrix.

        Returns
        -------
        np.ndarray
            4x4 transformation matrix
        """
        matrix = self.world_to_local_matrix
        if normalise:
            L = np.max(self.maximum - self.origin)
            if L > 0:
                matrix[: self.dimensions, : self.dimensions] /= L
                matrix[: self.dimensions, 3] /= L
        return matrix
