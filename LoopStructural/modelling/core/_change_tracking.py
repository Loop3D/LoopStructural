"""Revision tracking of the objects that a native model entry depends on (D4)."""

from __future__ import annotations

from collections.abc import Callable, Iterable

from loop_common._revision_counter import bump_owner


def _bumping(name: str) -> Callable:
    """Return a list method that calls ``list.<name>`` and then bumps the owner."""
    base = getattr(list, name)

    def method(self: list, *args: object, **kwargs: object) -> object:
        result = base(self, *args, **kwargs)
        owner = getattr(self, "_owner", None)  # unset while a pickle loads
        if owner is not None:
            bump_owner(owner)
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


def _box_revision(model: object) -> tuple:
    """Return the identity and the revision of the bounding box of a model."""
    box = model.bounding_box
    return (id(box), getattr(box, "_revision", 0))


def _depends_on(feature: object, source: object) -> bool:
    """Return True if a feature is built from a source (identity test)."""
    builder = getattr(feature, "builder", None)
    if any(f is source for f in getattr(builder, "faults", None) or []):
        return True
    if _is_source(feature) and any(
        any(f is source for f in getattr(m, "faults", None) or []) for m in feature.features[:3]
    ):
        return True
    fold = getattr(builder, "fold", None)
    return getattr(fold, "foldframe", None) is source


def _is_source(feature: object) -> bool:
    """Return True if a feature is a fault or a structural frame."""
    from ..features import StructuralFrame

    return isinstance(feature, StructuralFrame)


def mark_stale(model: object) -> None:
    """Mark the builders that a changed source or box makes stale.

    Parameters
    ----------
    model : GeologicalModel
        The model. A source with no record has not changed (first build).
        A change of an unconformity is not a source.
    """
    recorded = model._box_revision
    if recorded is not None and recorded != _box_revision(model):
        for f in model.features:
            if getattr(f, "builder", None) is not None:
                f.builder.set_not_up_to_date(model)
        model._native = None
        return
    work = [
        s
        for s, objects in source_objects(model)
        if id(s) in model._source_revisions
        and model._source_revisions[id(s)] != revision_of(objects)
    ]
    seen = set()
    while work:
        source = work.pop()
        if id(source) in seen:
            continue
        seen.add(id(source))
        for g in model.features:
            if getattr(g, "builder", None) is None or not _depends_on(g, source):
                continue
            g.builder.set_not_up_to_date(source)
            if _is_source(g):
                work.append(g)


def record_sources(model: object) -> None:
    """Record the revision of each source and of the box of a model.

    Parameters
    ----------
    model : GeologicalModel
        The model.
    """
    model._source_revisions = {id(s): revision_of(o) for s, o in source_objects(model)}
    model._box_revision = _box_revision(model)
