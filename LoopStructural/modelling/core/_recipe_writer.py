"""Write a model as a recipe."""

from __future__ import annotations

import pathlib
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from LoopStructural.modelling.core.geological_model import GeologicalModel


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
    """
    raise NotImplementedError
