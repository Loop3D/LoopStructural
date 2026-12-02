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
    """
    raise NotImplementedError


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
    """
    raise NotImplementedError
