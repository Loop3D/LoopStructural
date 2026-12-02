"""Read and write recipe files and solved-field files."""

from __future__ import annotations

import hashlib
import io
import json
import math
import pathlib
import warnings
from typing import TYPE_CHECKING, Union

if TYPE_CHECKING:
    from LoopStructural.modelling.core.geological_model import GeologicalModel
    from LoopStructural.modelling.features.fold.fold_function._base_fold_rotation_angle import (
        BaseFoldRotationAngleProfile,
    )

import numpy as np
from ruamel.yaml import YAML, ScalarNode
from ruamel.yaml.representer import BaseRepresenter

from LoopStructural.modelling.core._recipe_schema import RecipeError

PathLike = Union[str, pathlib.Path]


def _represent_float(representer: BaseRepresenter, x: float) -> ScalarNode:
    # Write the shortest text that reads back to the same float.
    if math.isnan(x):
        text = ".nan"
    elif x in (float("inf"), float("-inf")):
        text = ".inf" if x > 0 else "-.inf"
    else:
        text = repr(x)
        if not any(c in text for c in ".en"):
            text += ".0"
    return representer.represent_scalar("tag:yaml.org,2002:float", text)


def _yaml() -> YAML:
    yaml = YAML(typ="safe", pure=True)
    yaml.default_flow_style = None
    yaml.representer.add_representer(float, _represent_float)
    return yaml


def dump_recipe_yaml(recipe: dict) -> str:
    """Write a recipe as YAML 1.2 text.

    Parameters
    ----------
    recipe : dict
        The recipe.

    Returns
    -------
    str
        The YAML text.
    """
    stream = io.StringIO()
    _yaml().dump(recipe, stream)
    return stream.getvalue()


def parse_recipe_text(text: str, *, json_format: bool) -> dict:
    """Read recipe text.

    Parameters
    ----------
    text : str
        The text of the recipe.
    json_format : bool
        True if the text is JSON.

    Returns
    -------
    dict
        The recipe.
    """
    data = json.loads(text) if json_format else _yaml().load(text)
    if not isinstance(data, dict):
        raise RecipeError("The recipe must be a mapping at the top level.")
    return data


def read_recipe_file(path: PathLike) -> dict:
    """Read a recipe file.

    Parameters
    ----------
    path : str or pathlib.Path
        The file.

    Returns
    -------
    dict
        The recipe.
    """
    path = pathlib.Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Recipe file not found: {path}")
    return parse_recipe_text(
        path.read_text(encoding="utf-8"), json_format=path.suffix == ".json"
    )


def write_recipe_file(recipe: dict, path: PathLike) -> None:
    """Write a recipe file.

    Parameters
    ----------
    recipe : dict
        The recipe.
    path : str or pathlib.Path
        The file.
    """
    path = pathlib.Path(path)
    if path.suffix == ".json":
        warnings.warn(
            "JSON recipe files are deprecated. Use a .yaml file.",
            DeprecationWarning,
            stacklevel=2,
        )
        text = json.dumps(recipe, indent=2)
    else:
        text = dump_recipe_yaml(recipe)
    path.write_text(text, encoding="utf-8")


def recipe_digest(recipe: dict) -> str:
    """Return the digest of a recipe.

    Parameters
    ----------
    recipe : dict
        The recipe.

    Returns
    -------
    str
        The digest.
    """
    text = json.dumps(recipe, sort_keys=True, separators=(",", ":"), allow_nan=True)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def solved_fields_path(recipe_path: PathLike) -> pathlib.Path:
    """Return the solved-field file of a recipe file.

    Parameters
    ----------
    recipe_path : str or pathlib.Path
        The recipe file.

    Returns
    -------
    pathlib.Path
        The ``<stem>.fields.npz`` file next to the recipe.
    """
    p = pathlib.Path(recipe_path)
    return p.parent / (p.stem + ".fields.npz")


def _interpolated_builders(model: GeologicalModel) -> list[tuple]:
    """Return each (coordinate feature, builder) with an interpolator support, once."""
    result = []
    seen: set[int] = set()
    for feature in model.features:
        for coordinate in list(getattr(feature, "features", None) or []) + [feature]:
            builder = getattr(coordinate, "builder", None)
            if builder is None or id(builder) in seen:
                continue
            if not hasattr(getattr(builder, "interpolator", None), "support"):
                continue
            seen.add(id(builder))
            result.append((coordinate, builder))
    return result


def _profile_state(profile: BaseFoldRotationAngleProfile | None) -> dict | None:
    if profile is None:
        return None
    return {
        "type": type(profile).__name__,
        "rotation_angle": np.asarray(profile.rotation_angle, dtype=float).tolist(),
        "fold_frame_coordinate": np.asarray(
            profile.fold_frame_coordinate, dtype=float
        ).tolist(),
        "params": {k: float(v) for k, v in profile.params.items()},
        "evaluation_points": np.asarray(profile.evaluation_points, dtype=float).tolist(),
    }


def save_solved_fields(model: GeologicalModel, path: PathLike, recipe: dict) -> None:
    """Save the solved fields of a model.

    Parameters
    ----------
    model : GeologicalModel
        The built model.
    path : str or pathlib.Path
        The solved-field file.
    recipe : dict
        The recipe of the model.

    Raises
    ------
    RecipeError
        If a builder is not up to date or a support is not a structured support.
    """
    from loop_common.supports._3d_base_structured import BaseStructuredSupport

    arrays: dict = {}
    fields: dict = {}
    folds: dict = {}
    for coordinate, builder in _interpolated_builders(model):
        name = builder.name
        interpolator = builder.interpolator
        support = interpolator.support
        if not builder._up_to_date or not interpolator.up_to_date:
            raise RecipeError(f"feature {name} is not built; call model.update()")
        if not isinstance(support, BaseStructuredSupport):
            raise RecipeError(
                f"The support of feature {name} is {type(support).__name__}, "
                "which cannot be saved as a solved field."
            )
        arrays[name] = np.asarray(interpolator.c, dtype=np.float64)
        fields[name] = {
            "support_type": type(support).__name__,
            "origin": np.asarray(support.origin, dtype=float).tolist(),
            "step_vector": np.asarray(support.step_vector, dtype=float).tolist(),
            "nsteps": [int(n) for n in support.nsteps],
            "rotation_xy": np.asarray(
                getattr(support, "rotation_xy", np.eye(3)), dtype=float
            ).tolist(),
            "dof": int(arrays[name].shape[0]),
        }
        fold = getattr(coordinate, "fold", None)
        if fold is not None:
            folds[name] = {
                "fold_axis": None
                if fold.fold_axis is None
                else np.asarray(fold.fold_axis, dtype=float).tolist(),
                "invert_norm": bool(fold.invert_norm),
                "fold_axis_rotation": _profile_state(fold.fold_axis_rotation),
                "fold_limb_rotation": _profile_state(fold.fold_limb_rotation),
            }
    metadata = {
        "schema": "LoopStructural.SolvedFields",
        "version": 1,
        "recipe_sha256": recipe_digest(recipe),
        "fields": fields,
        "folds": folds,
    }
    arrays["__metadata__"] = np.asarray(json.dumps(metadata))
    np.savez_compressed(path, **arrays)


def load_solved_fields(model: GeologicalModel, path: PathLike, recipe: dict) -> None:
    """Load solved fields into a model.

    Parameters
    ----------
    model : GeologicalModel
        The model from the recipe.
    path : str or pathlib.Path
        The solved-field file.
    recipe : dict
        The recipe of the model.

    Raises
    ------
    RecipeError
        If the file does not match the recipe or the model.
    """
    from LoopStructural.modelling.features.fold.fold_function import (
        FoldRotationType,
        get_fold_rotation_profile,
    )

    with np.load(path) as archive:
        if "__metadata__" not in archive.files:
            raise RecipeError(f"{path} is not a solved-field file.")
        metadata = json.loads(str(archive["__metadata__"]))
        if metadata.get("schema") != "LoopStructural.SolvedFields":
            raise RecipeError(f"{path} is not a solved-field file.")
        if metadata.get("recipe_sha256") != recipe_digest(recipe):
            raise RecipeError(
                "The recipe has changed since the solved fields were saved (digest differs)."
            )
        profiles = {item.value.__name__: item for item in FoldRotationType}
        for coordinate, builder in _interpolated_builders(model):
            name = builder.name
            info = metadata["fields"].get(name)
            if info is None or name not in archive.files:
                raise RecipeError(f"The solved-field file has no field for feature {name}.")
            interpolator = builder.interpolator
            support = interpolator.support
            if info["support_type"] != type(support).__name__:
                raise RecipeError(f"The support type of feature {name} differs.")
            c = np.asarray(archive[name], dtype=np.float64)
            support._origin = np.asarray(info["origin"], dtype=float)
            support._step_vector = np.asarray(info["step_vector"], dtype=float)
            support._nsteps = np.asarray(info["nsteps"], dtype=np.int64)
            if hasattr(support, "rotation_xy"):
                support.rotation_xy = np.asarray(info["rotation_xy"], dtype=float)
            support.onGeometryChange()
            if c.shape[0] != info["dof"] or c.shape[0] != interpolator.dof:
                raise RecipeError(f"The number of coefficients of feature {name} differs.")
            interpolator.c = c
            interpolator.up_to_date = True
            builder._up_to_date = True
            if hasattr(builder, "faults") and hasattr(builder, "_feature"):
                builder._feature.faults = builder.faults
            state = metadata["folds"].get(name)
            fold = getattr(coordinate, "fold", None)
            if state is None or fold is None:
                continue
            fold.fold_axis = (
                None if state["fold_axis"] is None else np.asarray(state["fold_axis"])
            )
            fold.invert_norm = bool(state["invert_norm"])
            for attribute in ("fold_axis_rotation", "fold_limb_rotation"):
                p = state[attribute]
                if p is None:
                    setattr(fold, attribute, None)
                    continue
                profile = get_fold_rotation_profile(
                    profiles[p["type"]],
                    np.asarray(p["rotation_angle"], dtype=float),
                    np.asarray(p["fold_frame_coordinate"], dtype=float),
                )
                profile.update_params(list(p["params"].values()))
                profile.evaluation_points = np.asarray(p["evaluation_points"], dtype=float)
                setattr(fold, attribute, profile)
                profile.add_observer(builder)
