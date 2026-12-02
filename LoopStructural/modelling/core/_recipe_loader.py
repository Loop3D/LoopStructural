"""Build a model from a recipe."""

from __future__ import annotations

import pathlib
from typing import TYPE_CHECKING

from ._recipe_schema import RecipeV2

if TYPE_CHECKING:
    from LoopStructural.modelling.core.geological_model import GeologicalModel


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
    """
    raise NotImplementedError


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
    raise NotImplementedError
