"""Read and write recipe files and solved-field files."""

from __future__ import annotations

import pathlib
from typing import TYPE_CHECKING, Union

if TYPE_CHECKING:
    from LoopStructural.modelling.core.geological_model import GeologicalModel

PathLike = Union[str, pathlib.Path]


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
    raise NotImplementedError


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
    raise NotImplementedError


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
    raise NotImplementedError


def write_recipe_file(recipe: dict, path: PathLike) -> None:
    """Write a recipe file.

    Parameters
    ----------
    recipe : dict
        The recipe.
    path : str or pathlib.Path
        The file.
    """
    raise NotImplementedError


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
    raise NotImplementedError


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
    raise NotImplementedError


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
