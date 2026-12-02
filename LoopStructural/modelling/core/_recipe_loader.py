"""Build a model from a recipe."""

from __future__ import annotations

import heapq
import pathlib
from typing import TYPE_CHECKING

import pandas as pd

from ._recipe_schema import RECIPE_VERSION, RecipeError, RecipeV2, validate_recipe

if TYPE_CHECKING:
    from LoopStructural.modelling.core.geological_model import GeologicalModel


def _relations(recipe: RecipeV2) -> tuple[list, dict, dict]:
    """Check the names and kinds, and return the entries and the two edge maps.

    Both maps give, for each name, the names that it needs (build edges) or
    that it uses in a region (region edges).
    """
    section = recipe.model
    kinds = {}
    for i, entry in enumerate(section.features):
        if entry.name in kinds:
            raise RecipeError(f"model.features[{i}] ({entry.name}).name: duplicate feature name")
        kinds[entry.name] = entry.kind
    build = {entry.name: [] for entry in section.features}
    region = {entry.name: [] for entry in section.features}

    def need(place: str, name: str, allowed: tuple, edges: dict | None, owner: str) -> None:
        if name not in kinds or (allowed and kinds[name] not in allowed):
            what = " or ".join(allowed) if allowed else "feature"
            raise RecipeError(f"{place}: '{name}' is not a {what} of the recipe")
        if edges is not None:
            edges[owner].append(name)

    fold_kinds = ("fold_frame", "folded_fold_frame")
    for i, e in enumerate(section.features):
        at = f"model.features[{i}] ({e.name})"
        for j, n in enumerate(e.faults):
            need(f"{at}.faults[{j}]", n, ("fault",), build, e.name)
        if getattr(e, "fold_frame", None) is not None:
            need(f"{at}.fold_frame", e.fold_frame, fold_kinds, build, e.name)
        if getattr(e, "fold", None) is not None:
            need(f"{at}.fold.fold_frame", e.fold.fold_frame, fold_kinds, build, e.name)
        for j, a in enumerate(getattr(e, "abuts", [])):
            need(f"{at}.abuts[{j}].fault", a.fault, ("fault",), build, e.name)
        for j, n in enumerate(getattr(e, "splays", [])):
            need(f"{at}.splays[{j}]", n, ("fault",), build, e.name)
        for j, c in enumerate(e.cut_by):
            need(f"{at}.cut_by[{j}].feature", c.feature, (), region, e.name)
        for j, r in enumerate(e.regions):
            if r.feature is not None:
                need(f"{at}.regions[{j}].feature", r.feature, (), region, e.name)
    for i, u in enumerate(section.unconformities):
        need(f"model.unconformities[{i}].feature", u.feature, (), None, "")
    return section.features, build, region


def build_order(recipe: RecipeV2) -> list[str]:
    """Return the names of the entries in build order.

    Parameters
    ----------
    recipe : RecipeV2
        The checked recipe.

    Returns
    -------
    list of str
        The entry names, built first to last.

    Raises
    ------
    RecipeError
        If a name or a kind is wrong, or the relations have a cycle.
    """
    entries, build, region = _relations(recipe)
    index = {e.name: i for i, e in enumerate(entries)}
    edges = {n: build[n] + region[n] for n in build}
    # Depth first search on all edges: a name on the path that is met again is a cycle.
    state: dict[str, int] = {}

    def visit(name: str, path: list[str]) -> None:
        state[name] = 1
        for other in edges[name]:
            if state.get(other) == 1:
                cycle = [*path[path.index(other) :], other] if other in path else [name, other]
                raise RecipeError("cycle of relations: " + " -> ".join(cycle))
            if other not in state:
                visit(other, [*path, other])
        state[name] = 2

    for e in entries:
        if e.name not in state:
            visit(e.name, [e.name])
    # Kahn on build edges; the smallest file index goes first.
    waiting = {n: len(set(build[n])) for n in build}
    users: dict[str, list[str]] = {n: [] for n in build}
    for n in build:
        for needed in set(build[n]):
            users[needed].append(n)
    ready = [index[n] for n, count in waiting.items() if count == 0]
    heapq.heapify(ready)
    order = []
    while ready:
        name = entries[heapq.heappop(ready)].name
        order.append(name)
        for user in users[name]:
            waiting[user] -= 1
            if waiting[user] == 0:
                heapq.heappush(ready, index[user])
    return order


def _frame(source: object, base_path: str | pathlib.Path | None) -> pd.DataFrame | None:
    """Read a data source into a data frame."""
    if source is None:
        return None
    if source.kind == "inline":
        return pd.DataFrame(**source.dataframe)
    path = pathlib.Path(source.path)
    if not path.is_absolute() and base_path is not None:
        path = pathlib.Path(base_path) / path
    return pd.read_csv(path, float_precision="round_trip")


def _function(spec: object) -> object:
    """Make a fault profile function from its entry."""
    from LoopStructural.modelling.features.fault import _fault_function as ff

    if spec.type == "ones":
        return ff.Ones()
    if spec.type == "zeros":
        return ff.Zeros()
    if spec.type == "smooth_peak":
        return ff.smooth_peak
    if spec.type == "composite":
        return ff.Composite(_function(spec.positive), _function(spec.negative))
    cubic = ff.CubicFunction()
    for c in spec.constraints:
        (cubic.add_cstr if c.type == "value" else cubic.add_grad)(c.x, c.y)
    if spec.lim is not None:
        cubic.set_lim(*spec.lim)
    if spec.min is not None:
        cubic.add_min(spec.min)
    if spec.max is not None:
        cubic.add_max(spec.max)
    return cubic


def _profile(spec: object) -> object:
    """Make the ``faultfunction`` argument from a profile entry."""
    if spec.type != "displacement":
        return spec.type
    from LoopStructural.modelling.features.fault._fault_function import FaultDisplacement

    return FaultDisplacement(
        gx=_function(spec.gx), gy=_function(spec.gy), gz=_function(spec.gz), scale=spec.scale
    )


def _settings(settings: object) -> dict:
    """Turn a settings model into keyword arguments."""
    from LoopStructural.modelling.features.fold.fold_function import FoldRotationType

    out = settings.model_dump(exclude_unset=True)
    for key in ("axis_profile_type", "limb_profile_type"):
        if out.get(key) is not None:
            out[key] = FoldRotationType[out[key]]
    return out


def _cut(model: GeologicalModel, target: object, cut: object) -> None:
    """Add the region of a cut entry to a feature."""
    from LoopStructural.modelling.features import FeatureType, UnconformityFeature

    sign = cut.keep == "below"
    for f in model.features:
        if (
            f.type in (FeatureType.UNCONFORMITY, FeatureType.ONLAPUNCONFORMITY)
            and f.parent.name == cut.feature
            and f.value == cut.value
            and f.sign == sign
        ):
            target.add_region(f)
            return
    target.add_region(UnconformityFeature(model[cut.feature], cut.value, sign=sign))


def _region(model: GeologicalModel, target: object, region: object) -> None:
    """Add the region of a region entry to a feature."""
    from LoopStructural.utils.regions import NegativeRegion, PositiveRegion, RegionEverywhere

    if region.kind == "everywhere":
        target.add_region(RegionEverywhere())
        return
    cls = PositiveRegion if region.kind == "positive" else NegativeRegion
    target.add_region(cls(model[region.feature], region.vector, region.point))


def _create(
    model: GeologicalModel, entry: object, base_path: str | pathlib.Path | None
) -> object:
    """Make one feature and its extra parts."""
    params = _settings(entry.settings)
    params["faults"] = [model[n] for n in reversed(entry.faults)]
    data = _frame(getattr(entry, "data_source", None), base_path)
    if data is not None:
        params["data"] = data
    if getattr(entry, "fold_frame", None) is not None:
        params["fold_frame"] = model[entry.fold_frame]
    if entry.kind == "fault":
        params["displacement"] = entry.displacement
        params["faultfunction"] = _profile(entry.profile)
    feature = model.create_and_add_feature(entry.kind, entry.name, **params)
    if feature is None:
        raise RecipeError(f"feature '{entry.name}': no data for this feature")
    if entry.kind == "fault":
        feature.steps = entry.steps
        for abut in entry.abuts:
            feature.add_abutting_fault(model[abut.fault], positive=(abut.side == 1))
        for host in entry.splays:
            feature.splay[host] = feature.builder.add_splay(model[host])
        for update in entry.geometry_updates:
            for key in update.model_fields_set:
                setattr(feature.builder, key, getattr(update, key))
    if entry.kind == "foliation" and entry.fold is not None:
        model.add_fold_to_feature(
            entry.name, model[entry.fold.fold_frame], **_settings(entry.fold.settings)
        )
    if entry.kind == "foliation" and entry.frame is not None:
        model.convert_feature_to_structural_frame(
            entry.name, **entry.frame.settings.model_dump(exclude_unset=True)
        )
    return feature


def model_from_recipe(
    model_class: type[GeologicalModel],
    recipe: dict,
    base_path: str | pathlib.Path | None = None,
) -> GeologicalModel:
    """Make a model from a recipe. The model is not built.

    Parameters
    ----------
    model_class : type
        The model class.
    recipe : dict
        The recipe.
    base_path : str or pathlib.Path, optional
        The folder for relative data paths.

    Returns
    -------
    GeologicalModel
        The model.
    """
    from LoopStructural.geometry import BoundingBox
    from LoopStructural.modelling.core._model_relationships import FeatureRelationshipManager
    from LoopStructural.modelling.core._model_serializer import ModelSerializer
    from LoopStructural.modelling.core.stratigraphic_column import StratigraphicColumn

    version = recipe.get("version") if isinstance(recipe, dict) else None
    if version == 1:
        return ModelSerializer._from_recipe_v1(model_class, recipe)
    if isinstance(version, int) and version > RECIPE_VERSION:
        raise RecipeError(
            f"recipe version {version} is newer than the supported version {RECIPE_VERSION}"
        )
    r = validate_recipe(recipe)
    order = build_order(r)
    section = r.model
    entries = {e.name: e for e in section.features}

    model = model_class(BoundingBox.from_dict(section.bounding_box.model_dump(exclude_none=True)))
    model.position_tolerance = section.position_tolerance
    data = _frame(section.data_source, base_path)
    if data is not None:
        model.data = data
    column = section.stratigraphic_column
    elements = [e.model_dump(exclude={"min_value", "max_value"}) for e in column.elements]
    model.stratigraphic_column = StratigraphicColumn.from_dict({"elements": elements})
    # by position: the names of units can repeat (a unit in two groups)
    for e, unit in zip(column.elements, model.stratigraphic_column.order):
        if hasattr(e, "min_value"):
            # A value the recipe omits keeps the value the column computed.
            if e.min_value is not None:
                unit.min_value = e.min_value
            if e.max_value is not None:
                unit.max_value = e.max_value
    model.stratigraphic_column.group_mapping = dict(column.group_mapping)

    with FeatureRelationshipManager.explicit_relations(model):
        for name in order:
            _create(model, entries[name], base_path)
            for u in section.unconformities:
                if u.feature == name:
                    FeatureRelationshipManager.add_explicit_unconformity(
                        model, model[name], u.value, u.type == "onlap"
                    )
        for e in section.features:
            for cut in e.cut_by:
                _cut(model, model[e.name], cut)
            for region in e.regions:
                _region(model, model[e.name], region)
    # The build order follows the relations, the model order is the file order
    # (an unconformity stays after its base feature).
    place = {e.name: i for i, e in enumerate(section.features)}

    def position(f: object) -> tuple:
        parent = getattr(f, "parent", None)
        return (place[parent.name], 1) if parent is not None and f.name not in place else (place[f.name], 0)

    model.features.sort(key=position)
    model.feature_name_index = {f.name: i for i, f in enumerate(model.features)}
    return model
