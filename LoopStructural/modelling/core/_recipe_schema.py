"""Schema of the version 2 model recipe."""

from __future__ import annotations

import pydantic
from pydantic import ConfigDict

RECIPE_SCHEMA_NAME: str = "LoopStructural.GeologicalModelRecipe"
RECIPE_VERSION: int = 2


class RecipeError(ValueError):
    """A recipe is not valid, or a model has a part with no recipe form."""


class RecipeV2(pydantic.BaseModel):
    """Root of a version 2 recipe."""

    model_config = ConfigDict(extra="forbid")


def validate_recipe(data: dict) -> RecipeV2:
    """Check a recipe dict against the schema.

    Parameters
    ----------
    data : dict
        The recipe.

    Returns
    -------
    RecipeV2
        The checked recipe.

    Raises
    ------
    RecipeError
        If the recipe is not valid.
    """
    raise NotImplementedError


def recipe_json_schema() -> dict:
    """Return the JSON Schema of the recipe.

    Returns
    -------
    dict
        The output of ``RecipeV2.model_json_schema()``.
    """
    raise NotImplementedError


def format_validation_error(error: pydantic.ValidationError, data: dict) -> str:
    """Write one ``<place>: <problem>`` line for each pydantic error.

    Parameters
    ----------
    error : pydantic.ValidationError
        The error to write.
    data : dict
        The recipe that failed.

    Returns
    -------
    str
        The message.
    """
    raise NotImplementedError
