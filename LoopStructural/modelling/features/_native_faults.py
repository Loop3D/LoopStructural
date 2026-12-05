"""Decide if LoopStructural uses the native fault kernel.

The native fault kernel is the Rust package ``loop_model_core``.
"""

from __future__ import annotations

import os

import numpy as np

from ...utils import getLogger

logger = getLogger(__name__)

REQUIRED_FAULT_KERNEL_VERSION: int = 1

_core = None
_core_checked = False
_version_warned = False


def native_enabled() -> bool:
    """Return True if the native fault kernel can be used and is not turned off.

    The setting ``LoopStructuralConfig.native_faults`` has priority over the
    environment variable ``LOOPSTRUCTURAL_NATIVE_FAULTS``. The kernel import
    and the version check run once for each session.

    Returns
    -------
    bool
        True if the kernel is on, installed and has the required version.
    """
    global _core, _core_checked, _version_warned
    from LoopStructural import LoopStructuralConfig

    setting = LoopStructuralConfig.native_faults
    if setting is None:
        if os.environ.get("LOOPSTRUCTURAL_NATIVE_FAULTS", "").lower() in {
            "0",
            "false",
            "off",
            "no",
        }:
            return False
    elif not setting:
        return False
    if not _core_checked:
        _core_checked = True
        try:
            import loop_model_core

            _core = loop_model_core
        except ImportError:
            _core = None
    if _core is None:
        return False
    found = getattr(_core, "FAULT_KERNEL_VERSION", None)
    if found != REQUIRED_FAULT_KERNEL_VERSION:
        if not _version_warned:
            _version_warned = True
            logger.warning(
                f"native fault kernel version {found} found, LoopStructural needs "
                f"version {REQUIRED_FAULT_KERNEL_VERSION}; using the Python path"
            )
        return False
    return True


def native_threads() -> int:
    """Return the thread count for the native fault kernel.

    Returns
    -------
    int
        The setting ``LoopStructuralConfig.native_threads``, or 0 if it is None.
        A negative value means all cores, as -1 in joblib.
    """
    from LoopStructural import LoopStructuralConfig

    setting = LoopStructuralConfig.native_threads
    if setting is None:
        return 0
    return max(int(setting), 0)


try:
    _Unsupported  # noqa: B018  Keep the same class when the module is reloaded.
except NameError:

    class _Unsupported(Exception):
        """Raised when a model part cannot go to the native kernel."""


def _grid(member: object, refs: list, grids: list) -> dict:
    """Return the grid dict of one frame member or unconformity field."""
    from loop_common.supports import StructuredGrid
    from loop_interpolation import DiscreteInterpolator

    if member.builder is not None:
        member.builder.up_to_date()
    interpolator = member.interpolator
    if not isinstance(interpolator, DiscreteInterpolator):
        raise _Unsupported("interpolator")
    for name in ("evaluate_value", "_evaluate_value_local", "_evaluate_gradient_local"):
        if getattr(type(interpolator), name) is not getattr(DiscreteInterpolator, name):
            raise _Unsupported("interpolator")
    support = interpolator.support
    if not isinstance(support, StructuredGrid) or not support._has_uniform_lookup():
        raise _Unsupported("support")
    # Same stale-frame check as the Python path.
    interpolator._check_frame()
    interpolator.update()
    box = interpolator.bounding_box
    grid = {
        "origin": np.asarray(support.origin, dtype=float).tolist(),
        "nsteps": [int(n) for n in support.nsteps],
        "step_vector": np.asarray(support.step_vector, dtype=float).tolist(),
        "local_origin": None if box is None else np.asarray(box.local_origin, dtype=float).tolist(),
        "local_rotation": (
            None if box is None else np.asarray(box.local_rotation, dtype=float).tolist()
        ),
        # The raw array is kept here; it is converted only when a kernel is built.
        "values": interpolator.c,
    }
    refs.append(interpolator.c)
    grids.append(grid)
    return grid


def _part(function: object) -> dict:
    """Return the profile dict of one profile function."""
    from .fault._fault_function import Composite, CubicFunction, Ones, Zeros, smooth_peak

    if function is smooth_peak:
        return {"kind": "smooth_peak"}
    kind = type(function)
    if kind is Ones:
        return {"kind": "ones"}
    if kind is Zeros:
        return {"kind": "zeros"}
    if kind is Composite:
        return {
            "kind": "composite",
            "positive": _part(function.positive),
            "negative": _part(function.negative),
        }
    if kind is CubicFunction:
        function.solve()
        return {
            "kind": "cubic",
            "w": [float(x) for x in function.w],
            "lim": [float(function.lim[0]), float(function.lim[1])],
            "min": float(function.min_v),
            "max": float(function.max_v),
            "value_points": [[float(x), float(y)] for x, y in function.value_points],
        }
    raise _Unsupported("profile")


class _Build:
    """State of one spec build: the chain faults, their specs and the arrays used."""

    def __init__(self) -> None:
        self.faults: list = []
        self.index: dict = {}
        self.specs: list = []
        self.refs: list = []
        self.grids: list = []

    def add(self, fault: object) -> int:
        """Return the chain index of a fault; append it if it is new."""
        i = self.index.get(id(fault))
        if i is None:
            i = len(self.faults)
            self.index[id(fault)] = i
            self.faults.append(fault)
        return i

    def indices(self, faults: object, owner: object) -> list:
        """Return the chain indices of the faults in restore order (cached on owner)."""
        from ...utils._fault_block import restore_order

        return [self.add(f) for f in restore_order(faults, owner=owner)]


def _region(region: object, build: _Build) -> dict:
    """Return the region dict of one region object."""
    from ...utils.regions import NegativeRegion, PositiveRegion
    from ._unconformity_feature import UnconformityFeature
    from .fault._fault_segment import FaultSegment

    if type(region) is UnconformityFeature:
        return {
            "kind": "unconformity",
            "field": _grid(region, build.refs, build.grids),
            "faults": build.indices(region.faults, region),
            "value": float(region.value),
            "sign": bool(region.sign),
        }
    if type(region) in (PositiveRegion, NegativeRegion):
        if type(region.feature) is not FaultSegment or region.vector is None:
            raise _Unsupported("region")
        if region.point is None:
            raise _Unsupported("region")
        return {
            "kind": "positive" if isinstance(region, PositiveRegion) else "negative",
            "fault": build.add(region.feature),
            "vector": [float(x) for x in region.vector],
            "point": [float(x) for x in region.point],
        }
    raise _Unsupported("region")


def _fault_spec(fault: object, build: _Build, frame: bool = True) -> dict:
    """Return the spec dict of one fault of the chain.

    With ``frame=False`` the dict has ``"frame": None``. The fault builder is not
    run and the grids are not read (the native build makes the frame).
    """
    from ._geological_feature import GeologicalFeature
    from .fault._fault_function import FaultDisplacement
    from .fault._fault_segment import FaultSegment

    if type(fault) is not FaultSegment:
        raise _Unsupported("fault")
    if frame and fault.builder is not None:
        fault.builder.up_to_date()
    function = fault.faultfunction
    if type(function) is not FaultDisplacement or int(fault.steps) < 1:
        raise _Unsupported("profile")
    members = [fault[i] for i in range(3)]
    for member in members:
        if type(member).evaluate_value is not GeologicalFeature.evaluate_value:
            raise _Unsupported("member")
        if type(member).evaluate_gradient is not GeologicalFeature.evaluate_gradient:
            raise _Unsupported("member")
        same = len(member.faults) == len(members[0].faults) and all(
            a is b for a, b in zip(member.faults, members[0].faults)
        )
        if not same or (len(member.faults) > 0 and not member.faults_enabled):
            raise _Unsupported("member faults")
    return {
        "name": str(fault.name),
        "displacement": float(fault.displacement),
        "steps": int(fault.steps),
        "frame": [_grid(m, build.refs, build.grids) for m in members] if frame else None,
        "cutters": build.indices(members[0].faults, members[0]),
        "regions": [[_region(r, build) for r in m.regions] for m in members],
        "profile": {
            "scale": float(function.scale),
            "gx": _part(function.gx),
            "gy": _part(function.gy),
            "gz": _part(function.gz),
        },
    }
