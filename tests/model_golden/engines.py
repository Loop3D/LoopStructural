"""Engine registry of the golden-model suite."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional

REFERENCE_ENGINE: str = "reference"


class NotSupported(Exception):
    """The engine cannot build this case. ``str(exc)`` is the reason."""


@dataclass(frozen=True)
class Engine:
    """A way to build a model from a recipe.

    Parameters
    ----------
    name : str
        Engine name.
    build : callable
        ``build(recipe_path, solved_fields)`` returns a built model.
    """

    name: str
    build: Callable[[Path, bool], object]


ENGINES: Dict[str, Engine] = {}


def recipe_engine(name: str, solver: Optional[str] = None) -> Engine:
    """Make an engine that builds a recipe, with an optional solver."""
    raise NotImplementedError


def register_engine(engine: Engine) -> None:
    """Add an engine. Raise ``ValueError`` if the name exists."""
    raise NotImplementedError


def get_engine(name: str) -> Engine:
    """Return an engine. Raise ``KeyError`` that lists the names."""
    raise NotImplementedError


def engine_names() -> List[str]:
    """Return the names of the engines."""
    raise NotImplementedError
