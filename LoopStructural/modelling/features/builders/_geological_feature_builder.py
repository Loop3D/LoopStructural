"""
Feature builder
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ....interpolators import DiscreteInterpolator, GeologicalInterpolator, InterpolatorFactory
from ....modelling.features import GeologicalFeature
from ....utils import getLogger
from ....utils._api_registry import public_api
from ....utils._fault_block import cutters_first, restore_through, with_cutters
from ....utils.helper import (
    get_data_bounding_box_map as get_data_bounding_box,
)
from ....utils.helper import (
    gradient_vec_names,
    inequality_name,
    interface_name,
    normal_vec_names,
    pairs_name,
    tangent_vec_names,
    val_name,
    weight_name,
    xyz_names,
)
from ....utils.maths import gradient_from_tetrahedron, regular_tetraherdron_for_points
from ._base_builder import BaseBuilder

logger = getLogger(__name__)


def _native_step(model, fault, done):
    """Return ``move(points)`` and ``rotate(vectors)`` of one fault, restored through ``done``.

    They do what ``fault.apply_to_points`` and ``fault.apply_to_vectors`` do, with the
    native snapshot of the model if it holds the fault and is up to date.
    """
    from ...core._native_model import restore_fault_step

    kwargs = {"restored_through": done} if done else {}

    def move(points):
        native = restore_fault_step(model, fault, points, done)
        return native if native is not None else fault.apply_to_points(points, **kwargs)

    def rotate(vector):
        # as FaultSegment.apply_to_vectors, with the nodes moved by move
        tetra = regular_tetraherdron_for_points(vector[:, :3], 1.0)
        corners = np.einsum('ikj,ij->ik', tetra - vector[:, None, :3], vector[:, 3:])
        return gradient_from_tetrahedron(move(tetra.reshape(-1, 3)).reshape(-1, 4, 3), corners)

    return move, rotate


class GeologicalFeatureBuilder(BaseBuilder):
    @public_api(tier="stable")
    def __init__(
        self,
        interpolatortype: str,
        bounding_box,
        nelements: int = 1000,
        name="Feature",
        model=None,
        **kwargs,
    ):
        """
        Constructor for a GeologicalFeatureBuilder

        Parameters
        ----------
        interpolator : GeologicalInterpolator
            An empty GeologicalInterpolator
        region : lambda function
            defining whether the location (xyz) should be included in the
        kwargs - name of the feature, region to interpolate the feature
        """
        BaseBuilder.__init__(self, model, name)
        interpolator = InterpolatorFactory.create_interpolator(
            interpolatortype=interpolatortype,
            boundingbox=bounding_box,
            nelements=nelements,
            buffer=kwargs.get("buffer", 0.2),
        )

        if not issubclass(type(interpolator), GeologicalInterpolator):
            raise TypeError(
                f"interpolator is {type(interpolator)} and must be a GeologicalInterpolator"
            )
        self._interpolator = interpolator
        self._up_to_date = self._interpolator.up_to_date
        header = (
            xyz_names()
            + val_name()
            + gradient_vec_names()
            + normal_vec_names()
            + tangent_vec_names()
            + weight_name()
        )
        self.data = pd.DataFrame(columns=header)
        self.data_added = False
        self._support_base = None

        self._feature = GeologicalFeature(
            self._name,
            builder=self,
            regions=[],
            faults=self.faults,
        )
        self._orthogonal_features = {}
        self._equality_constraints = {}
        # Rows not installed from reference features:
        # {constraint name: {reason: number of rows}}
        self.excluded_rows: dict[str, dict[str, int]] = {}
        # add default parameters
        self.update_build_arguments(
            {
                'cpw': 1.0,
                'npw': 1.0,
                'regularisation': 1.0,
                'nelements': self.interpolator.n_elements,
            }
        )

    def set_not_up_to_date(self, caller):
        logger.info(
            f"Setting {self.name} to not up to date from an instance of {caller.__class__.__name__}"
        )
        self._up_to_date = False
        self._interpolator.up_to_date = False
        self.data_added = False

    @property
    def interpolator(self):
        return self._interpolator

    @interpolator.setter
    def interpolator(self, interpolator):
        if not issubclass(type(interpolator), GeologicalInterpolator):
            raise TypeError(
                f"interpolator is {type(interpolator)} and must be a GeologicalInterpolator"
            )

    def add_data_from_data_frame(self, data_frame, overwrite=False):
        """
        Extract data from a pandas dataframe with columns for

        Parameters
        ----------
        data_frame : pd.DataFrame
            a dataframe containing the data to be added

        Returns
        -------

        """
        self.data = data_frame.copy()
        self.data_added = False
        self._up_to_date = False

    def add_orthogonal_feature(self, feature, w=1.0, region=None, step=1, B=0, sample_rule=None):
        """
        Add a constraint to the interpolator so that the gradient of an exisitng
        feature is orthogonal to the feature being built. E.g. dot product
        between gradients should be = 0

        Parameters
        ----------
        feature : GeologicalFeature
            feature which we want to be orthogonal to
        w :  double
            how much to weight in least squares sense
        region : unused
        step : int
            numpy slicing step size to see how many tetras to add
        sample_rule : {None, "centroid", "gauss4"}, optional
            where the constraint is sampled in each tetrahedron. None uses the
            barycentre. "gauss4" uses 4 quadrature points per tetrahedron, which
            a piecewise quadratic interpolator needs because its gradient is
            linear inside a tetrahedron. Rows are weighted by w * sqrt(q).

        Returns
        -------

        Notes
        -----
        The constraint can be applied to a random subset of the tetrahedral
        elements in the mesh
        """
        try:
            step = int(step)  # cast as int in case it was a float
        except ValueError:
            logger.error(f"Cannot cast {step} as integer, setting step to 1")
            step = 1
        self._orthogonal_features[feature.name] = [feature, w, region, step, B, sample_rule]

        logger.info(f"Adding orthogonal constraint {feature.name} to {self.name}")
        self._up_to_date = False

    def add_data_to_interpolator(
        self, constrained=False, force_constrained=False, restore=True, **kwargs
    ):
        """
        Iterates through the list of data and applies any faults active on the
        data in the order they are added

        Parameters
        -----------
        constrained : boolean
        force_constrained : boolean
        restore : boolean
            If False, the vectors are not rotated and the points are not
            restored through the faults.

        Returns
        -------

        """
        logger.info(f'Adding data to interpolator for {self.name}')
        logger.info(f"Data shape: {self.data.shape}")
        logger.info(f'Constrained: {constrained}, force_constrained: {force_constrained}')
        if self.data_added:
            logger.info("Data already added to interpolator")
            return
        # first move the data for the fault
        logger.info(f"Adding {len(self.faults)} faults to {self.name}")
        data = self.data.copy()

        # convert data locations to numpy array and then update
        # for gradient data we need to calculate the rotation of the vector field
        # create a tetrahedron at each point, and assign the corner values as the values that would
        # fit the vector for the gradient. Then apply the fault to these points and then recalculate
        # the gradient using the tetrahedron.

        mask_gradient = np.all(~np.isnan(data.loc[:, gradient_vec_names()].to_numpy(float)), axis=1)
        mask_normal = np.all(~np.isnan(data.loc[:, normal_vec_names()].to_numpy(float)), axis=1)
        mask_tangent = np.all(~np.isnan(data.loc[:, tangent_vec_names()].to_numpy(float)), axis=1)
        mask_vector = mask_gradient | mask_normal | mask_tangent
        if restore and np.sum(mask_vector) > 0:
            # Rotate each vector by each fault at its position restored so far, youngest
            # fault first, as restore_through below moves the points. Each fault is told
            # which faults are already restored, so a fault frame displaced by a younger
            # fault is read at the restored position and does not restore it again
            # (rotating at the present-day position made every fault restore through its
            # whole chain of cutting faults at each step).
            xyz = data.loc[:, xyz_names()].to_numpy(float)
            done = ()
            for f in cutters_first(with_cutters(self.faults)):
                move, rotate = _native_step(self.model, f, done)
                for mask, names in (
                    (mask_normal, normal_vec_names()),
                    (mask_gradient, gradient_vec_names()),
                    (mask_tangent, tangent_vec_names()),
                ):
                    if np.sum(mask) > 0:
                        data.loc[mask, names] = rotate(
                            np.hstack((xyz[mask], data.loc[mask, names].to_numpy(float)))
                        )
                xyz = move(xyz)
                done = done + (f,)

        # Each fault once: a fault displaced by a younger fault of this list
        # evaluates its frame at the points already restored by that fault.
        if restore:
            from ...core._native_model import restore_fault_list

            xyz = data.loc[:, xyz_names()].to_numpy(float)
            restored = restore_fault_list(self.model, self.faults, xyz)
            data.loc[:, xyz_names()] = (
                restored if restored is not None else restore_through(xyz, self.faults)
            )

        # self.check_interpolation_geometry(data.loc[:,xyz_names()].to_numpy())
        # Now check whether there are enough constraints for the
        # interpolator to be able to solve
        # we need at least 2 different value points or a single norm
        # constraint. If there are not enough
        # try converting grad to norms, if still not enough send user an error
        if constrained:
            # Change normals to gradients
            mask = np.all(~np.isnan(data.loc[:, normal_vec_names()]), axis=1)
            if mask.sum() > 0:
                data.loc[mask, gradient_vec_names()] = data.loc[mask, normal_vec_names()].to_numpy(
                    float
                )
                data.loc[mask, normal_vec_names()] = np.nan
        if self.get_norm_constraints().shape[0] > 0:
            constrained = True

        if np.unique(self.get_value_constraints()[:, 3]).shape[0] > 1:
            constrained = True

        if not constrained or force_constrained:
            # change gradient constraints to normal vector constraints
            mask = np.all(~np.isnan(data.loc[:, gradient_vec_names()]), axis=1)
            if mask.sum() > 0:
                data.loc[mask, normal_vec_names()] = data.loc[mask, gradient_vec_names()].to_numpy(
                    float
                )
                data.loc[mask, gradient_vec_names()] = np.nan
                logger.info("Setting gradient points to norm constraints")
                constrained = True
                mask = np.all(~np.isnan(data.loc[:, normal_vec_names()].to_numpy(float)), axis=1)

        if not constrained:
            logger.error("Not enough constraints for scalar field add more")
        # self.interpolator.reset()
        mask = ~np.isnan(data.loc[:, val_name()].to_numpy(float))
        # add value constraints
        if mask.sum() > 0:
            value_data = data.loc[mask[:, 0], xyz_names() + val_name() + weight_name()].to_numpy(
                float
            )
            self.interpolator.set_value_constraints(value_data)

        # add gradient constraints
        mask = np.all(~np.isnan(data.loc[:, gradient_vec_names()].to_numpy(float)), axis=1)
        if mask.sum() > 0:
            gradient_data = data.loc[
                mask, xyz_names() + gradient_vec_names() + weight_name()
            ].to_numpy(float)
            self.interpolator.set_gradient_constraints(gradient_data)

        # add normal vector data
        mask = np.all(~np.isnan(data.loc[:, normal_vec_names()].to_numpy(float)), axis=1)
        if mask.sum() > 0:
            normal_data = data.loc[mask, xyz_names() + normal_vec_names() + weight_name()].to_numpy(
                float
            )
            self.interpolator.set_normal_constraints(normal_data)

        # add tangent data
        mask = np.all(~np.isnan(data.loc[:, tangent_vec_names()].to_numpy(float)), axis=1)
        if mask.sum() > 0:
            tangent_data = data.loc[
                mask, xyz_names() + tangent_vec_names() + weight_name()
            ].to_numpy(float)
            self.interpolator.set_tangent_constraints(tangent_data)

        # add interface constraints
        mask = np.all(~np.isnan(data.loc[:, interface_name()].to_numpy(float)), axis=1)
        if mask.sum() > 0:
            interface_data = data.loc[
                mask, xyz_names() + interface_name() + weight_name()
            ].to_numpy(float)
            self.interpolator.set_interface_constraints(interface_data)
        # add inequality constraints
        mask = np.all(~np.isnan(data.loc[:, inequality_name()].to_numpy(float)), axis=1)
        if mask.sum() > 0:
            inequality_data = data.loc[mask, xyz_names() + inequality_name()].to_numpy(float)
            self.interpolator.set_value_inequality_constraints(inequality_data)
        mask = np.all(~np.isnan(data.loc[:, pairs_name()].to_numpy(float)), axis=1)
        if mask.sum() > 0:
            pairs_data = data.loc[mask, xyz_names() + pairs_name()].to_numpy(float)
            self.interpolator.set_inequality_pairs_constraints(pairs_data)
        self.data_added = True
        self._up_to_date = False

    def install_gradient_constraint(self):
        if issubclass(type(self.interpolator), DiscreteInterpolator):
            for key in [k for k in self.excluded_rows if k.endswith("_orthogonal")]:
                del self.excluded_rows[key]
            for g in self._orthogonal_features.values():
                feature, w, _region, step, B, sample_rule = g
                if w == 0:
                    continue
                logger.info(f"Adding gradient orthogonal constraint {feature.name} to {self.name}")
                logger.info(f'Evaluating gradient {feature.name} for {self.name}')
                support = self.interpolator.support
                tets = np.arange(support.n_elements)[::step]
                if sample_rule is None:
                    points = support.barycentre[tets, :]
                    weight = w
                else:
                    from loop_interpolation._quadrature import tet_quadrature_points

                    points, _, q = tet_quadrature_points(
                        support.nodes, support.elements[tets], sample_rule
                    )
                    weight = w * np.sqrt(q)
                name = f"{feature.name}_orthogonal"
                # The sample points are local. The reference feature
                # works in world coordinates.
                world_points = self.interpolator.local_to_world_points(points)
                # don't worry about masking for unconformities here
                vector = np.asarray(
                    feature.evaluate_gradient(world_points, ignore_regions=True), dtype=float
                )
                norm = np.linalg.norm(vector, axis=1)
                valid = np.all(np.isfinite(vector), axis=1) & np.isfinite(norm) & (norm > 0)
                n_invalid = int((~valid).sum())
                if n_invalid > 0:
                    self.excluded_rows.setdefault(name, {})[
                        "invalid_reference_direction"
                    ] = n_invalid
                if not valid.any():
                    logger.warning(
                        f"No valid reference gradients for {name} in {self.name}: "
                        f"{n_invalid} rows excluded"
                    )
                    continue
                vector = vector[valid] / norm[valid, None]
                local_vector = self.interpolator.world_to_local_vectors(vector)
                self.interpolator.add_gradient_orthogonal_constraints(
                    points[valid],
                    local_vector,
                    w=weight[valid] if np.ndim(weight) > 0 else weight,
                    b=B,
                    name=name,
                )

    def add_equality_constraints(self, feature, region, scalefactor=1.0):
        self._equality_constraints[feature.name] = [feature, region, scalefactor]
        logger.info(f'Adding equality constraints to {self.name}')
        self._up_to_date = False

    def install_equality_constraints(self):
        for key in [k for k in self.excluded_rows if k.endswith("_equality")]:
            del self.excluded_rows[key]
        for e in self._equality_constraints.values():
            name = f"{e[0].name}_equality"
            idc = None
            try:
                # assume all parts of structural frame have the same support
                support = self.interpolator.support

                # work out the values of the nodes where we want hard
                # constraints. The nodes are local. The region and the
                # reference feature work in world coordinates.
                world_nodes = self.interpolator.local_to_world_points(support.nodes)
                selected = np.asarray(e[1](world_nodes), dtype=bool)
                idc = np.flatnonzero(selected)
                val = np.asarray(e[0].evaluate_value(world_nodes[idc]), dtype=float)
                mask = np.isfinite(val)
                n_invalid = int((~mask).sum())
                if n_invalid > 0:
                    self.excluded_rows.setdefault(name, {})["invalid_reference_value"] = n_invalid
                self.interpolator.add_equality_constraints(idc[mask], val[mask] * e[2], name=name)
            except (AttributeError, TypeError, ValueError, RuntimeError) as exc:
                logger.error(f"Could not add equality for {self.name}")
                logger.error(f"Exception: {exc}")
                count = idc.size if idc is not None else self.interpolator.support.n_nodes
                self.excluded_rows.setdefault(name, {})["evaluation_error"] = int(count)

    def get_value_constraints(self):
        """
        Get the value constraints for this geological feature

        Returns
        -------
        np.array((N,4),dtype=double)
        """
        header = xyz_names() + val_name() + weight_name()
        mask = ~np.isnan(self.data.loc[:, val_name()].to_numpy(float))
        return self.data.loc[mask[:, 0], header].to_numpy(float)

    def get_gradient_constraints(self):
        """
        Get the gradient direction constraints

        Returns
        -------
        numpy array
        """
        mask = np.all(~np.isnan(self.data.loc[:, gradient_vec_names()].to_numpy(float)), axis=1)
        if mask.shape[0] > 0:
            return self.data.loc[mask, xyz_names() + gradient_vec_names() + weight_name()].to_numpy(
                float
            )
        else:
            return np.zeros((0, 7))

    def get_tangent_constraints(self):
        """

        Returns
        -------
        numpy array
        """
        mask = np.all(~np.isnan(self.data.loc[:, tangent_vec_names()].to_numpy(float)), axis=1)
        if mask.shape[0] > 0:
            return self.data.loc[mask, xyz_names() + tangent_vec_names() + weight_name()].to_numpy(
                float
            )
        else:
            return np.zeros((0, 7))

    def get_norm_constraints(self):
        """
        Get the gradient norm constraints

        Returns
        -------
        numpy array
        """
        mask = np.all(~np.isnan(self.data.loc[:, normal_vec_names()].to_numpy(float)), axis=1)
        if mask.shape[0] > 0:
            return self.data.loc[mask, xyz_names() + normal_vec_names() + weight_name()].to_numpy(
                float
            )
        else:
            return np.zeros((0, 7))

    def get_orientation_constraints(self):
        """
        Get the orientation constraints

        Returns
        -------
        numpy array
        """
        gradient_constraints = self.get_gradient_constraints()
        normal_constraints = self.get_norm_constraints()
        return np.vstack([gradient_constraints, normal_constraints])

    def get_interface_constraints(self):
        mask = np.all(~np.isnan(self.data.loc[:, interface_name()].to_numpy(float)), axis=1)
        if mask.shape[0] > 0:
            return self.data.loc[mask, xyz_names() + interface_name() + weight_name()].to_numpy(
                float
            )
        else:
            return np.zeros((0, 5))

    # def get_inequality_pair_constraints(self):
    #     mask = np.all(~np.isnan(self.data.loc[:,pairs_name()].to_numpy(float())),axis=1)
    #     if mask.shape[0] > 0:
    #         return self.data.loc[mask, xyz_names() + pairs_name()+weight_name()].to_numpy(float)
    # def get_inequality_constraints(self):
    #     mask = np.all(~np.isnan(self.data.loc[:,inequality_name()].to_numpy(float())),axis=1)
    #     if mask.shape[0] > 0:
    #         return self.data.loc[mask, xyz_names() + inequality_name()+weight_name()].to_numpy(float)
    def get_data_locations(self):
        """
        Get only the location for all data points

        Returns
        -------

        """
        return self.data.loc[:, xyz_names()].to_numpy(float)

    def set_interpolation_geometry(self, origin, maximum, rotation=None):
        """Update the interpolation support geometry to new bounding box

        Parameters
        ----------
        origin : np.array(3)
            origin vector
        maximum : np.array(3)
            maximum vector
        """
        logger.info(f"Setting mesh origin: {origin[0]} {origin[1]} {origin[2]} ")
        logger.info(f"Setting mesh maximum: {maximum[0]} {maximum[1]} {maximum[2]}")
        if np.any(np.isnan(origin)):
            logger.warning("Origin is NaN, not updating")
            return

        if np.any(np.isnan(maximum)):
            logger.warning("Maximum is NaN, not updating")
            return

        # origin/maximum are given in world coordinates (e.g. straight from
        # model.bounding_box or fault-frame data). Use the local box that
        # encloses all corners of the world box.
        if self.interpolator.bounding_box is not None:
            origin, maximum = self.interpolator.bounding_box.local_enclosure(origin, maximum)

        self.interpolator.support.origin = origin
        self.interpolator.support.maximum = maximum
        self.interpolator.support.rotation_xy = rotation
        self._support_base = None
        self._up_to_date = False

        while self.interpolator.dof < 100:
            self.interpolator.support.step_vector = self.interpolator.support.step_vector * 0.9

    def check_interpolation_geometry(self, data, buffer=0.3, restore=True):
        """Check the interpolation support geometry
        to data to make sure everything fits
        Apply the fault to the model grid to ensure that the support
        is big enough to capture the faulted feature.
        If restore is False, the grid is not restored through the faults.
        """
        if self.interpolator.support is not None:
            logger.info(f"Checking interpolation geometry for {self.name}")
            # The grid and the fault restoration are in world coordinates.
            pts = self.model.bounding_box.with_buffer(buffer).regular_grid(local=False)
            if restore:
                pts = restore_through(pts, self.faults)
            pts = self.interpolator.world_to_local_points(pts)
            # Use copies. Do not change the support arrays in place.
            # Grow from the first support, not from a grown one: a rebuild after
            # a change must give the same support as a first build.
            if getattr(self, "_support_base", None) is None:
                self._support_base = (
                    self.interpolator.support.origin.copy(),
                    self.interpolator.support.maximum.copy(),
                )
            origin = np.minimum(self._support_base[0], np.min(pts, axis=0))
            maximum = np.maximum(self._support_base[1], np.max(pts, axis=0))
            self.interpolator.support.origin = origin
            self.interpolator.support.maximum = maximum
            self.update_build_arguments({'nelements': self.interpolator.n_elements})

    def _prepare_interpolator(self, data_region, restore, native, **kwargs):
        """Add the data and set up the interpolator, the steps before the constraints.

        Parameters
        ----------
        data_region : float or None
            Buffer around the data points, as in `build`.
        restore : bool
            Passed to `add_data_to_interpolator`.
        native : bool
            If True, the interpolator solver is set to "native" before the setup.
        kwargs
            Keywords of `build`.
        """
        domain = kwargs.get("domain", None)
        if 'nelements' in kwargs:
            # if the number of elements has changed then update the interpolator
            logger.info(f'Interpolator has {self.interpolator.n_elements} elements')
            logger.info(f'Kwargs has {kwargs["nelements"]} elements')
            if self.interpolator.n_elements != kwargs['nelements']:
                logger.info('Setting nelements to {} for {}'.format(kwargs['nelements'], self.name))
                self.build_arguments['nelements'] = self.interpolator.set_nelements(
                    kwargs['nelements']
                )
                logger.info(f'Interpolator nelements {self.interpolator.n_elements}')
                self._up_to_date = False
        if domain:
            # The native job must not build or evaluate a fault: no restore.
            self.check_interpolation_geometry(None, restore=not native)
        self.add_data_to_interpolator(restore=restore, **kwargs)
        if data_region is not None:
            xyz = self.interpolator.get_data_locations()
            bb, region = get_data_bounding_box(xyz, data_region)
            # if self.model.reuse_supports == False:
            if np.any(np.min(bb[0, :]) < self.interpolator.support.origin):
                neworigin = np.min([self.interpolator.support.origin, bb[0, :]], axis=0)
                logger.info(f"Changing origin of support for {self.name} from \
                        {self.interpolator.support.origin[0]} \
                        {self.interpolator.support.origin[1]} \
                        {self.interpolator.support.origin[2]} \
                        to {neworigin[0]} {neworigin[1]} {neworigin[2]}")

                self.interpolator.support.origin = neworigin
            if np.any(np.max(bb[0, :]) < self.interpolator.support.maximum):
                newmax = np.max([self.interpolator.support.maximum, bb[0, :]], axis=0)
                logger.info(f"Changing origin of support for {self.name} from \
                        from {self.interpolator.support.maximum[0]} \
                        {self.interpolator.support.maximum[1]} \
                            {self.interpolator.support.maximum[2]} \
                                to {newmax[0]} {newmax[1]} {newmax[2]}")

                self.interpolator.support.maximum = newmax
            self.interpolator.set_region(region=region)
        # The interpolator must know the solver before setup: with
        # solver="native" the setup builds no sparse rows in Python.
        if native:
            self.interpolator.solver = "native"
        elif kwargs.get('solver') is not None:
            self.interpolator.solver = kwargs['solver']
        logger.info(f'Setting up interpolator for {self.name}')
        self.interpolator.setup_interpolator(**kwargs)

    def prepare_native_job(self, **kwargs) -> tuple[dict, dict, float | None]:
        """Prepare the interpolator for the native build, without constraints or solve.

        Parameters
        ----------
        kwargs
            Keywords of `build`.

        Returns
        -------
        tuple
            The setup keywords, the solver keywords and the tolerance.
        """
        logger.info(f'Preparing native job for {self.name}')
        self._prepare_interpolator(kwargs.pop('data_region', None), False, True, **kwargs)
        return kwargs, kwargs.get('solver_kwargs', {}), kwargs.get('tol', None)

    def build(self, data_region=None, **kwargs):
        """
        Runs the interpolation and builds the geological feature

        Parameters
        ----------
        fold : FoldEvent
        fold_weights : dict
        data_region : double <1
            If not none adds a region around the data points to the interpolation
            with data_region as a buffer
        kwargs

        Returns
        -------

        """
        logger.info(f'Building {self.name}')
        for f in self.faults:
            f.builder.update()
        self._prepare_interpolator(data_region, True, False, **kwargs)
        logger.info(f'installing gradient constraints {self.name}')
        self.install_gradient_constraint()
        logger.info(f'installing equality constraints {self.name}')
        self.install_equality_constraints()
        logger.info(f'running interpolation for {self.name}')

        solve_kwargs = {}
        # A position tolerance of the feature, else the one of the model.
        # It is passed only when set: other interpolators do not take it.
        position_tolerance = kwargs.get(
            'position_tolerance', getattr(self.model, 'position_tolerance', None)
        )
        if position_tolerance is not None:
            import inspect

            if 'position_tolerance' in inspect.signature(self.interpolator.solve_system).parameters:
                solve_kwargs['position_tolerance'] = position_tolerance
            else:
                logger.warning(
                    f'{type(self.interpolator).__name__} has no position_tolerance; '
                    f'{self.name} is solved with tol'
                )
        self.interpolator.solve_system(
            solver=kwargs.get(
                'solver',
                'native' if self.interpolator.solver == 'native' else 'cg',
            ),
            tol=kwargs.get('tol', None),
            solver_kwargs=kwargs.get('solver_kwargs', {}),
            **solve_kwargs,
        )
        logger.info(f'Finished building  {self.name}')
        self._up_to_date = True
        return self._feature
