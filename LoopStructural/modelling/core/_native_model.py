"""Copy a built model to the native model and evaluate it there.

The native model is the Rust class ``loop_model_core.NativeModel``. It is a
read-only snapshot of the solved fields and the fault parameters. The copy
follows the revisions of the Python objects (see ``_change_tracking``).
"""

from __future__ import annotations

import dataclasses
import os
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from loop_common._revision_counter import current_epoch
from loop_common.utils import LoopException

from ...utils import getLogger
from ..features._native_faults import (
    _Build,
    _fault_spec,
    _grid,
    _region,
    _Unsupported,
    native_enabled,
    native_threads,
)
from ._change_tracking import fault_objects, feature_objects, revision_of

logger = getLogger(__name__)

REQUIRED_NATIVE_MODEL_VERSION: int = 2

_version_warned = False
_ERRORS = (_Unsupported, TypeError, ValueError, IndexError, KeyError, AttributeError)


class NativeModelStaleError(LoopException):
    """The model changed during each of 3 tries to copy it. The text names the entries."""


@dataclass(frozen=True)
class _Entry:
    """One copied feature or fault."""

    obj: object  # strong reference, so that id() stays valid
    index: int | None  # native index; None: not supported
    revision: int  # revision_of(...) at copy time
    reason: str | None  # why not supported
    closure: tuple[int, ...]  # the fault indices that the entry uses


@dataclass(frozen=True)
class _State:
    """One snapshot of the native model and what it holds."""

    native: object  # loop_model_core.NativeModel
    epoch: int  # current_epoch() when the state was checked
    features: Mapping[int, _Entry]  # key id(feature)
    faults: Mapping[int, _Entry]  # key id(fault)
    fault_list: tuple[object, ...]  # model fault index -> FaultSegment
    groups: tuple  # the column tuple of OP10


def native_model_enabled(model: object) -> bool:
    """Return True if the native model can be used for a model.

    A model that turns the native model off loses its state (the build of
    ``update`` can have made it).
    """
    enabled = _enabled(model)
    if not enabled and model is not None and getattr(model, "_native", None) is not None:
        model._native = None
    elif enabled and _block_changed(model):
        # The block settings are part of the snapshot: copy the model again.
        model._native = None
        model._native_block = None
    return enabled


def _enabled(model: object) -> bool:
    """Return True if the native model can be used for a model (no side effect).

    The per-model value ``_native_model_enabled`` has priority over the setting
    ``LoopStructuralConfig.native_model``, and this over the environment
    variable ``LOOPSTRUCTURAL_NATIVE_MODEL``. The native fault kernel must also be on.

    Parameters
    ----------
    model : GeologicalModel or None
        The model of the feature.

    Returns
    -------
    bool
        True if the evaluation can go to the native model.
    """
    global _version_warned
    if model is None:
        return False
    from LoopStructural import LoopStructuralConfig

    setting = getattr(model, "_native_model_enabled", None)
    if setting is None:
        setting = LoopStructuralConfig.native_model
    if setting is None:
        setting = os.environ.get("LOOPSTRUCTURAL_NATIVE_MODEL", "").lower() not in {
            "0",
            "false",
            "off",
            "no",
        }
    if not setting or not native_enabled():
        return False
    import loop_model_core

    found = getattr(loop_model_core, "NATIVE_MODEL_VERSION", None)
    if found != REQUIRED_NATIVE_MODEL_VERSION:
        if not _version_warned:
            _version_warned = True
            logger.warning(
                f"native model version {found} found, LoopStructural needs "
                f"version {REQUIRED_NATIVE_MODEL_VERSION}; using the Python path"
            )
        return False
    return True


def _native_feature_values(
    native: object,
    index: int,
    points: np.ndarray,
    threads: int,
    sides: list[int] | None = None,
    restored: list[bool] | None = None,
) -> np.ndarray:
    """Call the native values of one feature (a test can patch this function)."""
    return native.feature_values(index, points, threads, sides, restored)


def _native_feature_gradients(
    native: object,
    index: int,
    points: np.ndarray,
    scale: float,
    threads: int,
    sides: list[int] | None = None,
    restored: list[bool] | None = None,
) -> tuple:
    """Call the native gradients of one feature (a test can patch this function)."""
    return native.feature_gradients(index, points, scale, threads, sides, restored)


def _native_model_ids(native: object, points: np.ndarray, threads: int) -> np.ndarray:
    """Call the native unit ids (a test can patch this function)."""
    return native.model_ids(points, threads)


def _native_model_gradients(
    native: object, points: np.ndarray, scale: float, threads: int
) -> np.ndarray:
    """Call the native model gradients (a test can patch this function)."""
    return native.model_gradients(points, scale, threads)


def _used(spec: object) -> set:
    """Return the fault indices that a feature or fault dict names."""
    found: set = set()
    if isinstance(spec, dict):
        for key, value in spec.items():
            if key in ("faults", "cutters"):
                found.update(value)
            elif key == "fault":
                found.add(value)
            else:
                found |= _used(value)
    elif isinstance(spec, list):
        for value in spec:
            found |= _used(value)
    return found


class _NativeBuild(_Build):
    """A spec build that starts with the faults of the last state.

    A fault that is in ``failed`` cannot be added: a part that needs it is not supported.
    """

    def __init__(self, fault_list: tuple[object, ...], failed: set) -> None:
        super().__init__()
        self.faults = list(fault_list)
        self.index = {id(f): i for i, f in enumerate(fault_list)}
        self.failed = failed

    def add(self, fault: object) -> int:
        """Return the model index of a fault; append it if it is new."""
        if id(fault) in self.failed:
            raise _Unsupported("fault")
        return super().add(fault)


def _closure(features: list[object]) -> list:
    """Return the faults that the features use, with their cutters."""
    from ...utils._fault_block import with_cutters
    from ..features.fault._fault_segment import FaultSegment

    seeds: list = []
    for feature in features:
        if getattr(feature, "faults_enabled", False):
            seeds.extend(feature.faults)
        for region in getattr(feature, "regions", None) or []:
            seeds.extend(getattr(region, "faults", None) or [])
            inner = getattr(region, "feature", None)
            if type(inner) is FaultSegment:
                seeds.append(inner)
    return with_cutters(seeds)


def _revision(objects: Callable[[], Iterable]) -> int:
    """Return the revision of an object list; -1 if the objects cannot be read."""
    try:
        return revision_of(objects())
    except (TypeError, IndexError, AttributeError):
        return -1


def _feature_spec(feature: object, build: _Build, cutters: dict[int, tuple[int, ...]]) -> dict:
    """Return the native feature dict of a feature, or raise ``_Unsupported``."""
    from ..features._geological_feature import GeologicalFeature

    for name in ("evaluate_value", "evaluate_gradient"):
        if getattr(type(feature), name) is not getattr(GeologicalFeature, name):
            raise _Unsupported("feature")
    field = _grid(feature, build.refs, build.grids)
    order = (
        build.indices(feature.faults, feature) if getattr(feature, "faults_enabled", False) else []
    )
    regions = [_region(r, build) for r in feature.regions]
    done: set = set()
    for i in order:
        if not all(c in done for c in cutters[i]):
            raise _Unsupported("restore order")
        done.add(i)
    return {"name": str(feature.name), "field": field, "faults": order, "regions": regions}


def _try_sync(model: object, features: list[object], old: _State | None) -> _State | None:
    """Make one new state, or return None if the model changed during the copy."""
    from ...utils import _fault_block as fb

    # The new state gets the new epoch, so each entry of the old state is checked too.
    if old is not None:
        features = list(
            {id(f): f for f in [*features, *(e.obj for e in old.features.values())]}.values()
        )
    for feature in features:
        if getattr(feature, "builder", None) is not None:
            feature.builder.up_to_date()
        for region in getattr(feature, "regions", None) or []:
            builder = getattr(region, "builder", None)
            if builder is not None:
                builder.up_to_date()
    faults = _closure(features)

    def revisions() -> dict[tuple[str, int], int]:
        out = {("f", id(f)): _revision(lambda f=f: fault_objects(f)) for f in faults}
        out.update({("g", id(g)): _revision(lambda g=g: feature_objects(g)) for g in features})
        return out

    epoch = current_epoch()
    before = revisions()
    old_faults = old.faults if old is not None else {}
    old_features = old.features if old is not None else {}
    fault_list = old.fault_list if old is not None else ()
    failed: set = set()
    reasons: dict[int, str] = {}
    while True:
        build = _NativeBuild(fault_list, failed)
        fault_specs: dict[int, dict] = {}
        grown = False
        for fault in faults:
            if id(fault) in failed:
                continue
            entry = old_faults.get(id(fault))
            redo = (
                entry is None
                or entry.index is None
                or entry.revision != before[("f", id(fault))]
                or any(id(fault_list[c]) in failed for c in entry.closure)
            )
            if not redo:
                continue
            try:
                slot = build.add(fault)
                fault_specs[slot] = _fault_spec(fault, build)
            except _ERRORS as error:
                failed.add(id(fault))
                reasons[id(fault)] = str(error)
                grown = True
                break
        if not grown:
            break
    new_faults: dict[int, _Entry] = dict(old_faults)
    cutters: dict[int, tuple[int, ...]] = {}
    for fault in faults:
        key = id(fault)
        if key in failed:
            new_faults[key] = _Entry(fault, None, before[("f", key)], reasons[key], ())
            continue
        slot = build.index[key]
        if slot in fault_specs:
            used = tuple(sorted(_used(fault_specs[slot])))
            new_faults[key] = _Entry(fault, slot, before[("f", key)], None, used)
            cutters[slot] = tuple(fault_specs[slot]["cutters"])
        else:
            cutters[slot] = tuple(build.indices(fault[0].faults, fault[0]))
    nfeatures = old.native.feature_count if old is not None else 0
    feature_specs: dict[int, dict | None] = {}
    new_features: dict[int, _Entry] = dict(old_features)
    for feature in features:
        key = id(feature)
        entry = old_features.get(key)
        rev = before[("g", key)]
        if (
            entry is not None
            and entry.index is not None
            and entry.revision == rev
            and not any(id(build.faults[c]) in failed for c in entry.closure)
            # A new fault spec can change the cutters, and so the order, of the entry.
            and not any(c in fault_specs for c in entry.closure)
        ):
            continue
        try:
            spec = _feature_spec(feature, build, cutters)
        except _ERRORS as error:
            new_features[key] = _Entry(feature, None, rev, str(error), ())
            continue
        slot = entry.index if entry is not None and entry.index is not None else None
        if slot is None:
            slot = nfeatures + len([s for s in feature_specs if s >= nfeatures])
        feature_specs[slot] = spec
        new_features[key] = _Entry(feature, slot, rev, None, tuple(sorted(_used(spec))))
    if revisions() != before:
        return None
    for grid in build.grids:
        grid["values"] = np.asarray(grid["values"], dtype=float)
    new_list = tuple(build.faults)
    if old is None:
        native = _make_native(model, fb, fault_specs, feature_specs)
    elif fault_specs or feature_specs:
        changes: dict = {}
        if fault_specs:
            changes["faults"] = dict(sorted(fault_specs.items()))
        if feature_specs:
            changes["features"] = dict(sorted(feature_specs.items()))
        native = old.native.updated(changes)
    else:
        native = old.native
    for array in build.refs:
        array.flags.writeable = False
    return _State(
        native,
        epoch,
        new_features,
        new_faults,
        new_list,
        old.groups if old is not None else (),
    )


def adopt(model: object, native: object, built: list) -> None:
    """Make the state of a native build and set it as ``model._native``.

    The entries of the built features and faults get their revision after the
    write-back, so ``_sync`` does not copy them again.

    Parameters
    ----------
    model : GeologicalModel
        The model.
    native : loop_model_core.NativeModel
        The model that ``build_features`` returned.
    built : list
        A tuple (object, native index, spec dict) for each built feature or fault.
    """
    from ..features.fault._fault_segment import FaultSegment

    old = model._native
    epoch = current_epoch()
    faults = dict(old.faults) if old is not None else {}
    features = dict(old.features) if old is not None else {}
    fault_list = list(old.fault_list) if old is not None else []
    for obj, index, spec in built:
        closure = tuple(sorted(_used(spec)))
        if isinstance(obj, FaultSegment):
            entry = _Entry(obj, index, _revision(lambda o=obj: fault_objects(o)), None, closure)
            faults[id(obj)] = entry
            fault_list.extend([None] * (index + 1 - len(fault_list)))
            fault_list[index] = obj
        else:
            rev = _revision(lambda o=obj: feature_objects(o))
            features[id(obj)] = _Entry(obj, index, rev, None, closure)
    # An entry that was not built can be out of date (for example a changed profile
    # of a fault). Keep the old epoch then, so the next evaluation syncs it.
    if old is not None and (
        any(e.revision != _revision(lambda e=e: fault_objects(e.obj)) for e in faults.values())
        or any(
            e.revision != _revision(lambda e=e: feature_objects(e.obj)) for e in features.values()
        )
    ):
        epoch = old.epoch
    model._native = _State(
        native, epoch, features, faults, tuple(fault_list), old.groups if old is not None else ()
    )


def _block_settings(fb: object) -> dict:
    """Return the block extension settings now in force."""
    return {
        "side_epsilon": fb.BLOCK_SIDE_EPSILON,
        "extension": fb.BLOCK_EXTENSION,
        "exact": fb.BLOCK_EXTENSION_EXACT,
        "limit": fb.BLOCK_EXTENSION_LIMIT,
        "step": fb.BLOCK_EXTENSION_STEP,
    }


def _block_changed(model: object) -> bool:
    """Return True if the block settings differ from those of the native model."""
    from ...utils import _fault_block as fb

    return getattr(model, "_native_block", None) not in (None, _block_settings(fb))


def _make_native(model: object, fb: object, fault_specs: dict, feature_specs: dict) -> object:
    """Make the first native model of a model."""
    import loop_model_core

    box = model.bounding_box
    block = _block_settings(fb)
    model._native_block = block
    spec = {
        "version": 1,
        "block": block,
        "bounds": {
            "origin": np.asarray(box.origin, dtype=float).tolist(),
            "maximum": np.asarray(box.maximum, dtype=float).tolist(),
        },
        "faults": [fault_specs[i] for i in range(len(fault_specs))],
        "features": [feature_specs[i] for i in range(len(feature_specs))],
        "groups": [],
    }
    return loop_model_core.NativeModel(spec)


def _sync(model: object, features: list[object]) -> _State:
    """Copy the changed parts of the model to the native model (3 tries)."""
    with model._native_lock:
        unique = list({id(f): f for f in features}.values())
        for _ in range(3):
            state = _try_sync(model, unique, model._native)
            if state is not None:
                model._native = state
                return state
        raise NativeModelStaleError(
            "The model changed during each of 3 tries to copy it: "
            + ", ".join(str(f.name) for f in unique)
        )


def _state_for(model: object, features: list[object]) -> _State:
    """Return a state that holds the features and is not older than the last change."""
    state = model._native
    if (
        state is None
        or state.epoch != current_epoch()
        or any(id(f) not in state.features for f in features)
    ):
        state = _sync(model, features)
    return state


def _call_state(
    state: _State, block: dict | None, restored_through: Sequence
) -> tuple[list[int], list[bool]] | tuple[None, None]:
    """Return the sides (007 codes) and restored flags of a call; None, None if both are free."""
    from ...utils._fault_block import check_block, is_in

    named = check_block(block) or {}
    if not named and not restored_through:
        return None, None
    if any(f is None for f in state.fault_list):
        return None, None
    return (
        [named.get(f.name, 2) for f in state.fault_list],
        [is_in(f, restored_through) for f in state.fault_list],
    )


def restore_points(
    feature: object,
    points: np.ndarray,
    *,
    reverse: bool = False,
    block: dict | None = None,
    restored_through: Sequence = (),
) -> np.ndarray | None:
    """Restore points through the faults of a feature with the native model.

    Parameters
    ----------
    feature : BaseFeature
        The feature whose faults are restored.
    points : np.ndarray
        Float array of shape (N, 3).
    reverse : bool
        Move the points forward instead of restoring them.
    block : dict, optional
        Fault block, see ``check_block``.
    restored_through : sequence of FaultSegment
        Faults whose restoration the points already have.

    Returns
    -------
    np.ndarray or None
        The restored points, or None if the Python path must be used.
    """
    model = getattr(feature, "model", None)
    points = np.asarray(points)
    if (
        not getattr(feature, "faults_enabled", False)
        or not feature.faults
        or points.dtype.kind != "f"
        or points.ndim != 2
        or points.shape[1] != 3
        or not native_model_enabled(model)
    ):
        return None
    state = _state_for(model, [feature])
    if state.features[id(feature)].index is None:
        return None
    return _restore(
        state,
        feature.faults,
        points,
        feature,
        reverse=reverse,
        block=block,
        restored_through=restored_through,
    )


def _fresh_state(model: object, faults: Sequence, points: np.ndarray) -> _State | None:
    """Return the snapshot if it holds the faults and is not older than the last change."""
    state = getattr(model, "_native", None)
    if (
        not faults
        or points.dtype.kind != "f"
        or points.ndim != 2
        or points.shape[1] != 3
        or not native_model_enabled(model)
        or state is None
        or state.epoch != current_epoch()
        or any(id(f) not in state.faults for f in faults)
    ):
        return None
    return state


def restore_fault_list(
    model: object, faults: Sequence, points: np.ndarray, *, restored_through: Sequence = ()
) -> np.ndarray | None:
    """Restore points through a fault list with the snapshot, as ``restore_through`` does.

    For a feature that is built in Python (no native index), whose faults are in the
    snapshot. Returns None, with no sync, if the snapshot is missing, older than the last
    change or lacks a fault: the Python path must be used.
    """
    points = np.asarray(points)
    state = _fresh_state(model, faults, points)
    if state is None:
        return None
    return _restore(state, faults, points, None, restored_through=restored_through)


def restore_fault_step(
    model: object, fault: object, points: np.ndarray, done: Sequence
) -> np.ndarray | None:
    """Restore points through one fault, as ``fault.apply_to_points(points, restored_through=done)``.

    None if the Python path must be used (see ``restore_fault_list``).
    """
    points = np.asarray(points)
    state = _fresh_state(model, [fault], points)
    if state is None:
        return None
    return _restore(state, [fault], points, None, restored_through=done, chain=False)


def _restore(
    state: _State,
    faults: Sequence,
    points: np.ndarray,
    owner: object,
    *,
    reverse: bool = False,
    block: dict | None = None,
    restored_through: Sequence = (),
    chain: bool = True,
) -> np.ndarray | None:
    from ...utils._fault_block import is_in, restore_order

    if any(f is None for f in state.fault_list):
        return None
    index = {id(f): i for i, f in enumerate(state.fault_list)}
    # chain False: exactly these faults, without the faults that cut them
    ordered = restore_order(faults, reverse=reverse, owner=owner) if chain else faults
    order = [index.get(id(f)) for f in ordered if not is_in(f, restored_through)]
    sides, restored = _call_state(state, block, restored_through)
    if sides is None:
        sides, restored = [2] * len(index), [False] * len(index)
    done = {i for i, flag in enumerate(restored) if flag}
    for i in order:
        if i is None:
            return None
        fault = state.fault_list[i]
        cutters = [index.get(id(c)) for c in restore_order(fault[0].faults, owner=fault[0])]
        # A cutter that is not restored at the turn of its fault needs the Python path.
        if not all(c in done for c in cutters):
            return None
        done.add(i)
    return state.native.restore(
        order,
        np.ascontiguousarray(points, dtype=float),
        bool(reverse),
        sides,
        restored,
        native_threads(),
    )


def feature_value(
    feature: object,
    points: np.ndarray,
    *,
    block: dict | None = None,
    restored_through: Sequence = (),
    ignore_regions: bool = False,
) -> np.ndarray | None:
    """Evaluate a feature with the native model.

    Parameters
    ----------
    feature : GeologicalFeature
        The feature.
    points : np.ndarray
        Array of shape (N, 3).
    block : dict, optional
        Fault block, see ``check_block``.
    restored_through : sequence of FaultSegment
        Faults whose restoration the points already have.
    ignore_regions : bool
        The native model always applies the regions: True gives None for a feature with regions.

    Returns
    -------
    np.ndarray or None
        The values, or None if the Python path must be used.
    """
    model = feature.model
    if (ignore_regions and feature.regions) or not native_model_enabled(model):
        return None
    state = _state_for(model, [feature])
    entry = state.features[id(feature)]
    if entry.index is None:
        return None
    sides, restored = _call_state(state, block, restored_through)
    return _native_feature_values(
        state.native,
        entry.index,
        np.ascontiguousarray(points, dtype=float),
        native_threads(),
        sides,
        restored,
    )


def feature_gradient(
    feature: object,
    points: np.ndarray,
    scale: float,
    *,
    block: dict | None = None,
    restored_through: Sequence = (),
    ignore_regions: bool = False,
) -> np.ndarray | None:
    """Evaluate the gradient of a feature with the native model.

    Parameters
    ----------
    feature : GeologicalFeature
        The feature.
    points : np.ndarray
        Array of shape (N, 3).
    scale : float
        Size of the tetrahedron.
    block : dict, optional
        Fault block, see ``check_block``.
    restored_through : sequence of FaultSegment
        Faults whose restoration the points already have.
    ignore_regions : bool
        The native model always applies the regions: True gives None for a feature with regions.

    Returns
    -------
    np.ndarray or None
        The gradients, or None if the Python path must be used.
    """
    model = feature.model
    if (
        (ignore_regions and feature.regions)
        or not (np.isfinite(scale) and scale > 0)
        or not native_model_enabled(model)
    ):
        return None
    state = _state_for(model, [feature])
    entry = state.features[id(feature)]
    if entry.index is None:
        return None
    sides, restored = _call_state(state, block, restored_through)
    grads, count = _native_feature_gradients(
        state.native,
        entry.index,
        np.ascontiguousarray(points, dtype=float),
        float(scale),
        native_threads(),
        sides,
        restored,
    )
    if count > 0:
        logger.warning(f"{count} points are too close to a fault. Refining the tetrahedron")
    return grads


def _groups(model: object) -> tuple[list, list]:
    """Return the group features (None if missing) and the unit tuples."""
    column = model.stratigraphic_column
    features: list = []
    units: list = []
    for g in reversed(column.get_groups()):
        feature_id = model.feature_name_index.get(g.name, -1)
        if feature_id >= 0:
            features.append(model.features[feature_id])
            units.append(tuple((float(u.min()), float(u.max()), int(u.id)) for u in g.units))
        else:
            logger.error(f"Model does not contain {g.name}")
            features.append(None)
            units.append(())
    return features, units


def _model_state(model: object) -> _State | None:
    """Return a state with the groups of the column, or None for the Python path."""
    if not native_model_enabled(model) or model.stratigraphic_column is None:
        return None
    features, units = _groups(model)
    present = [f for f in features if f is not None]
    state = _state_for(model, present)
    if any(state.features[id(f)].index is None for f in present):
        return None
    groups = tuple(
        (None if f is None else state.features[id(f)].index, u) for f, u in zip(features, units)
    )
    if groups != state.groups:
        with model._native_lock:
            state = _state_for(model, present)
            native = state.native.updated(
                {"groups": [{"feature": i, "units": [list(x) for x in u]} for i, u in groups]}
            )
            state = dataclasses.replace(state, native=native, groups=groups)
            model._native = state
    return state


def model_ids(model: object, points: np.ndarray) -> np.ndarray | None:
    """Evaluate the stratigraphic ids with the native model.

    Parameters
    ----------
    model : GeologicalModel
        The model.
    points : np.ndarray
        Array of shape (N, 3).

    Returns
    -------
    np.ndarray or None
        The unit id of each point, or None if the Python path must be used.
    """
    state = _model_state(model)
    if state is None:
        return None
    return _native_model_ids(
        state.native, np.ascontiguousarray(points, dtype=float), native_threads()
    )


def model_gradient(model: object, points: np.ndarray) -> np.ndarray | None:
    """Evaluate the gradient of the stratigraphic column with the native model.

    Parameters
    ----------
    model : GeologicalModel
        The model.
    points : np.ndarray
        Array of shape (N, 3).

    Returns
    -------
    np.ndarray or None
        The gradients, or None if the Python path must be used.
    """
    state = _model_state(model)
    if state is None:
        return None
    scale = float(np.min(model.bounding_box.step_vector) / 10)
    if not (np.isfinite(scale) and scale > 0):
        return None
    return _native_model_gradients(
        state.native, np.ascontiguousarray(points, dtype=float), scale, native_threads()
    )
