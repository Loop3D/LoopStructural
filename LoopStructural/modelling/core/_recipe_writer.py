"""Write a model as a recipe."""

from __future__ import annotations

import enum
import pathlib
import warnings
from typing import TYPE_CHECKING

import numpy as np

from LoopStructural.modelling.features import FeatureType
from LoopStructural.modelling.features.fault import CubicFunction, FaultDisplacement, Ones, Zeros
from LoopStructural.modelling.features.fault._fault_function import (
    BaseFault,
    BaseFault3D,
    Composite,
    smooth_peak,
)
from LoopStructural.utils.regions import NegativeRegion, PositiveRegion, RegionEverywhere

from ._recipe_schema import (
    RECIPE_SCHEMA_NAME,
    RECIPE_VERSION,
    DomainFaultEntry,
    FaultEntry,
    FoldedFoldFrameEntry,
    FoldedFoliationEntry,
    FoldFrameEntry,
    FoldSettings,
    FoliationEntry,
    FrameBlockSettings,
    RecipeError,
    validate_recipe,
)

if TYPE_CHECKING:
    from LoopStructural.modelling.core.geological_model import GeologicalModel

_ENTRY = {
    "foliation": FoliationEntry,
    "fault": FaultEntry,
    "domain_fault": DomainFaultEntry,
    "fold_frame": FoldFrameEntry,
    "folded_foliation": FoldedFoliationEntry,
    "folded_fold_frame": FoldedFoldFrameEntry,
}
# Creation arguments that are not settings. They have their own key or no meaning.
_NOT_SETTINGS = {"index", "faults", "fold_frame", "data", "displacement", "faultfunction"}
_ALIASES = {
    "fault_extent": "major_axis",
    "fault_influence": "minor_axis",
    "fault_vectical_radius": "intermediate_axis",
}
# For these kinds the values that the builder holds replace the creation values.
_BUILD_KINDS = ("foliation", "domain_fault", "folded_foliation")
_KEEP_CREATION = ("nelements", "interpolatortype")
_UNCONFORMITY_TYPES = (FeatureType.UNCONFORMITY, FeatureType.ONLAPUNCONFORMITY)


def _plain(value: object, place: str) -> object:
    """Change a value to plain data.

    Parameters
    ----------
    value : object
        The value.
    place : str
        The place of the value, for the error message.

    Returns
    -------
    object
        The value with Python types only.

    Raises
    ------
    RecipeError
        If the value is a function or an object with no plain form.
    """
    if isinstance(value, enum.Enum):
        return value.name
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return _plain(value.tolist(), place)
    if isinstance(value, (list, tuple)):
        return [_plain(v, place) for v in value]
    if isinstance(value, dict):
        return {str(k): _plain(v, f"{place}.{k}") for k, v in value.items()}
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    raise RecipeError(f"{place}: a {type(value).__name__} has no recipe form")


def _function(fn: object, place: str) -> dict:
    """Write a built-in profile function as a recipe dict."""
    if fn is smooth_peak:
        return {"type": "smooth_peak"}
    if isinstance(fn, Ones):
        return {"type": "ones"}
    if isinstance(fn, Zeros):
        return {"type": "zeros"}
    if isinstance(fn, Composite):
        return {
            "type": "composite",
            "positive": _function(fn.positive, place),
            "negative": _function(fn.negative, place),
        }
    if isinstance(fn, CubicFunction):
        constraints = []
        for row, y in zip(fn.A, fn.B):
            if row[3] == 1.0:  # value row: x**3, x**2, x, 1
                constraints.append({"type": "value", "x": row[2], "y": y})
            else:  # gradient row: 3x**2, 2x, 1, 0
                constraints.append({"type": "gradient", "x": row[1] / 2, "y": y})
        cubic = {
            "type": "cubic",
            "constraints": constraints,
            "lim": fn.lim,
            "min": fn.min_v,
            "max": fn.max_v,
        }
        return _plain(cubic, place)
    raise RecipeError(f"{place}: a {type(fn).__name__} profile has no recipe form")


def _profile(fault: object) -> dict:
    """Write the displacement profile of a fault."""
    place = f"features: '{fault.name}' profile"
    ff = fault.faultfunction
    if ff is BaseFault.fault_displacement:
        return {"type": "BaseFault"}
    if ff is BaseFault3D.fault_displacement:
        return {"type": "BaseFault3D"}
    if isinstance(ff, FaultDisplacement):
        return {
            "type": "displacement",
            "scale": _plain(ff.scale, place),
            **{g: _function(getattr(ff, g), place) for g in ("gx", "gy", "gz")},
        }
    raise RecipeError(f"{place}: a {type(ff).__name__} has no recipe form")


def _pick(values: dict, cls: object, place: str, unknown: list) -> dict:
    """Keep the plain values whose key is in the closed list of ``cls``.

    A key that is not in the list goes to ``unknown``. A value of None is dropped.
    """
    out = {}
    for key, value in values.items():
        if key in _NOT_SETTINGS:
            continue
        value = _plain(value, f"{place}.{key}")
        if key not in cls.model_fields:
            unknown.append(key)
        elif value is not None:
            out[key] = value
    return out


def _fault_names(builder: object) -> list:
    """Return the names of the faults of a builder (a frame: its first builder)."""
    builder = builder.builders[0] if hasattr(builder, "builders") else builder
    return [f.name for f in builder.faults if getattr(f, "name", None)]


def _regions(feature: object, place: str) -> tuple:
    """Write ``cut_by`` and ``regions`` of a feature."""
    abut = list(getattr(feature, "abut", {}).values())
    cut_by, regions = [], []
    for r in feature.regions:
        if any(r is a for a in abut):
            continue
        if getattr(r, "type", None) in _UNCONFORMITY_TYPES:
            if r.parent is not feature:
                cut_by.append(
                    {
                        "feature": r.parent.name,
                        "value": float(r.value),
                        "keep": "below" if r.sign else "above",
                    }
                )
        elif isinstance(r, RegionEverywhere):
            regions.append({"kind": "everywhere"})
        elif isinstance(r, (PositiveRegion, NegativeRegion)):
            entry = {
                "kind": "positive" if isinstance(r, PositiveRegion) else "negative",
                "feature": r.feature.name,
            }
            for key in ("vector", "point"):
                if getattr(r, key) is not None:
                    entry[key] = _plain(getattr(r, key), place)
            regions.append(entry)
        else:
            raise RecipeError(f"{place}: a region of type {type(r).__name__} has no recipe form")
    return cut_by, regions


def _feature_entry(f: object) -> dict:
    """Write one feature as a recipe entry."""
    name = f.name
    place = f"features: '{name}'"
    src = getattr(f, "_recipe_source", None)
    # The original feature holds the creation values of a folded or converted feature.
    base = src["original"] if src else f
    params = getattr(base, "_recipe_parameters", None) or getattr(f, "_recipe_parameters", None)
    if params is None and src:
        params = {"type": "foliation", "params": {}}
    if params is None or params.get("type") not in _ENTRY:
        raise RecipeError(
            f"{place} ({type(f).__name__}): no recipe form (not made with a built-in feature type)"
        )
    kind = params["type"]
    cls = _ENTRY[kind]
    settings_cls = cls.model_fields["settings"].annotation
    values = dict(params["params"])
    for key, alias in _ALIASES.items():
        if key in values and values.get(alias) is None:
            values[alias] = values[key]
    unknown: list = []
    settings = _pick(values, settings_cls, f"{place} settings", unknown)
    builder = base.builder
    if kind in _BUILD_KINDS:
        for key, value in getattr(builder, "build_arguments", {}).items():
            if key in settings_cls.model_fields and key not in _KEEP_CREATION:
                value = _plain(value, f"{place} settings.{key}")
                if value is not None:
                    settings[key] = value
    if unknown:
        warnings.warn(
            f"{place}: creation arguments {sorted(unknown)} are not in the recipe "
            "and are not written",
            UserWarning,
            stacklevel=3,
        )
    entry = {"name": name, "kind": kind, "settings": settings, "faults": _fault_names(builder)}
    entry["cut_by"], entry["regions"] = _regions(f, place)
    data = params["params"].get("data")
    if kind != "domain_fault" and data is not None:
        entry["data_source"] = {
            "kind": "inline",
            "dataframe": _plain(data.to_dict(orient="split"), f"{place} data"),
        }
    if kind == "fault":
        entry["displacement"] = float(f.displacement)
        entry["steps"] = f.steps
        entry["profile"] = _profile(f)
        entry["abuts"] = [
            {"fault": n, "side": 1 if isinstance(r, PositiveRegion) else -1}
            for n, r in f.abut.items()
        ]
        entry["splays"] = []
        for n, r in f.splay.items():
            if getattr(r, "__name__", None) != "default_splay_region":
                raise RecipeError(f"{place}: the splay region for '{n}' is a user function")
            entry["splays"].append(n)
        entry["geometry_updates"] = _plain(f.builder.geometry_updates, place)
        if f.fault_offset != 0:
            raise RecipeError(f"{place}: a fault offset has no recipe form")
    if kind == "folded_foliation":
        entry["fold_frame"] = f.builder.fold.foldframe.name
    elif kind == "folded_fold_frame":
        entry["fold_frame"] = f.fold.foldframe.name
    if src and src["op"] == "fold":
        entry["fold"] = {
            "fold_frame": src["fold_frame"],
            "settings": _pick(src["settings"], FoldSettings, f"{place} fold", []),
        }
    elif src and src["op"] == "frame":
        entry["frame"] = {
            "settings": _pick(src["settings"], FrameBlockSettings, f"{place} frame", [])
        }
    return entry


def model_to_recipe(
    model: GeologicalModel,
    data_reference: str | pathlib.Path | None = None,
) -> dict:
    """Make a recipe dict from a model.

    Parameters
    ----------
    model : GeologicalModel
        The model.
    data_reference : str or pathlib.Path, optional
        A path to write in place of the inline data.

    Returns
    -------
    dict
        The recipe.

    Raises
    ------
    RecipeError
        If the model has a part with no recipe form, for example a topography
        function, a feature that is not built-in, or a function as a setting.
    """
    if getattr(model, "dtm", None) is not None:
        raise RecipeError("model.dtm: a topography function has no recipe form")
    column = model.stratigraphic_column.to_dict()
    # by position: the names of units can repeat (a unit in two groups)
    for element, unit in zip(column["elements"], model.stratigraphic_column.order):
        if "unconformity_type" not in element:
            # to_dict has no value range, so add the raw one.
            element["min_value"] = unit.min_value
            element["max_value"] = unit.max_value
    column = _plain(column, "stratigraphic_column")
    column["group_mapping"] = _plain(dict(model.stratigraphic_column.group_mapping), "column")
    if data_reference is not None:
        data_source = {"kind": "reference", "path": str(data_reference)}
    elif not model.data.empty:
        data_source = {
            "kind": "inline",
            "dataframe": _plain(model.data.to_dict(orient="split"), "data"),
        }
    else:
        data_source = None
    section = {
        "bounding_box": _plain(model.bounding_box.to_dict(), "bounding_box"),
        "stratigraphic_column": column,
        "data_source": data_source,
        "position_tolerance": _plain(model.position_tolerance, "position_tolerance"),
        "features": [],
        "unconformities": [],
    }
    for f in model.features:
        if getattr(f, "type", None) in _UNCONFORMITY_TYPES:
            section["unconformities"].append(
                {
                    "feature": f.parent.name,
                    "value": float(f.value),
                    "type": "onlap" if f.type == FeatureType.ONLAPUNCONFORMITY else "erosional",
                }
            )
        else:
            section["features"].append(_feature_entry(f))
    recipe = {"schema": RECIPE_SCHEMA_NAME, "version": RECIPE_VERSION, "model": section}
    validate_recipe(recipe)
    return recipe
