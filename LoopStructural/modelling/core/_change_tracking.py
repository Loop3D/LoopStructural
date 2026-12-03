"""Revision tracking of the objects that a native model entry depends on (D4)."""

from __future__ import annotations

from collections.abc import Callable, Iterable

from loop_common._revision_counter import bump_revision


def _bumping(name: str) -> Callable:
    """Return a list method that calls ``list.<name>`` and then bumps the owner."""
    base = getattr(list, name)

    def method(self: list, *args: object, **kwargs: object) -> object:
        result = base(self, *args, **kwargs)
        owner = getattr(self, "_owner", None)  # unset while a pickle loads
        if owner is not None:
            owner._revision = bump_revision()
        # ``__iadd__`` must return the list itself
        return self if name == "__iadd__" else result

    method.__name__ = name
    return method


class _RevisionList(list):
    """A list that bumps the revision of its owner on each change.

    Parameters
    ----------
    values : Iterable, optional
        The first items of the list.
    owner : object, optional
        The object whose ``_revision`` changes when the list changes.
    """

    def __init__(self, values: Iterable = (), owner: object = None) -> None:
        super().__init__(values)
        self._owner = owner

    for _name in (
        "append",
        "extend",
        "insert",
        "remove",
        "pop",
        "clear",
        "__setitem__",
        "__delitem__",
        "__iadd__",
        "sort",
        "reverse",
    ):
        locals()[_name] = _bumping(_name)
    del _name


def revision_of(objects: Iterable[object]) -> int:
    """Return the largest revision of the objects.

    Parameters
    ----------
    objects : Iterable[object]
        The objects to read. An object that is ``None`` is skipped.

    Returns
    -------
    int
        The largest ``_revision``, or 0 if there is none.
    """
    return max((getattr(o, "_revision", 0) for o in objects if o is not None), default=0)


def _builder_parts(feature: object) -> list:
    """Return the builder and the interpolator of a feature."""
    builder = getattr(feature, "builder", None)
    interpolator = getattr(feature, "interpolator", None)
    if interpolator is None:
        interpolator = getattr(builder, "_interpolator", None)
    return [builder, interpolator]


def feature_objects(feature: object) -> tuple:
    """Return the objects whose change changes the native entry of a feature.

    Parameters
    ----------
    feature : BaseFeature
        The feature.

    Returns
    -------
    tuple
        The feature, its builder, its interpolator, each region, and for each
        region that is a feature its builder and interpolator.
    """
    objects = [feature, *_builder_parts(feature)]
    for region in getattr(feature, "regions", None) or []:
        objects.append(region)
        if hasattr(region, "regions"):
            objects.extend(_builder_parts(region))
    return tuple(objects)


def _profile_parts(function: object) -> list:
    """Return a fault profile and its parts."""
    parts = [function]
    for name in ("positive", "negative"):
        part = getattr(function, name, None)
        if part is not None:
            parts.append(part)
    return parts


def fault_objects(fault: object) -> tuple:
    """Return the objects whose change changes the native entry of a fault.

    Parameters
    ----------
    fault : FaultSegment
        The fault.

    Returns
    -------
    tuple
        The fault, its builder, its displacement function, the profiles
        ``gx``, ``gy`` and ``gz`` with the parts of a composite profile, and
        the objects of each of the 3 frame members.
    """
    displacement = getattr(fault, "faultfunction", None)
    objects = [fault, fault.builder, displacement]
    for name in ("gx", "gy", "gz"):
        profile = getattr(displacement, name, None)
        if profile is not None:
            objects.extend(_profile_parts(profile))
    for member in fault.features[:3]:
        objects.extend(feature_objects(member))
    return tuple(objects)


def source_objects(model: object) -> list:
    """Return each source of a model with the objects that it depends on.

    Parameters
    ----------
    model : GeologicalModel
        The model.

    Returns
    -------
    list
        A pair for each fault of the model and for each fold frame. The pair
        holds the source and its objects.
    """
    sources = [(f, fault_objects(f)) for f in model.faults]
    for feature in model.features:
        fold = getattr(getattr(feature, "builder", None), "fold", None)
        frame = getattr(fold, "foldframe", None)
        if frame is not None:
            members = tuple(o for m in frame.features[:3] for o in feature_objects(m))
            sources.append((frame, (frame, *members)))
    return sources


def mark_stale(model: object) -> None:
    """Mark the builders that a changed source makes stale (T018)."""
    raise NotImplementedError


def record_sources(model: object) -> None:
    """Record the revision of each source of a model (T018)."""
    raise NotImplementedError
