"""Engine registry of the golden-model suite."""

from __future__ import annotations

import importlib
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional

from LoopStructural import GeologicalModel
from LoopStructural.modelling.core._recipe_io import (
    read_recipe_file,
    solved_fields_path,
    write_recipe_file,
)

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
    """Make an engine that builds a recipe, with an optional solver.

    Parameters
    ----------
    name : str
        Engine name.
    solver : str, optional
        Solver to write in every feature. ``None`` keeps the recipe as it is.

    Returns
    -------
    Engine
        The engine.
    """

    def build(recipe_path: Path, solved_fields: bool) -> GeologicalModel:
        path = Path(recipe_path)
        if solved_fields:
            if not solved_fields_path(path).exists():
                raise FileNotFoundError(f"No solved-field file for {path}")
            return GeologicalModel.load_recipe(path, solved_fields=True)
        if solver is not None:
            recipe = read_recipe_file(path)
            for entry in recipe["model"]["features"]:
                entry.setdefault("settings", {})["solver"] = solver
            path = path.parent / f"recipe.{name}.yaml"
            write_recipe_file(recipe, path)
        model = GeologicalModel.load_recipe(path, solved_fields=False)
        model.update()
        return model

    return Engine(name, build)


def register_engine(engine: Engine) -> None:
    """Add an engine.

    Parameters
    ----------
    engine : Engine
        The engine.

    Raises
    ------
    ValueError
        If the name exists or is ``"reference"``.
    """
    if engine.name == REFERENCE_ENGINE or engine.name in ENGINES:
        raise ValueError(f"Engine name {engine.name!r} is not available")
    ENGINES[engine.name] = engine


def get_engine(name: str) -> Engine:
    """Return an engine.

    Parameters
    ----------
    name : str
        Engine name.

    Returns
    -------
    Engine
        The engine.

    Raises
    ------
    KeyError
        If the name is unknown. The message lists the names.
    """
    if name not in ENGINES:
        raise KeyError(f"Unknown engine {name!r}. Known engines: {engine_names()}")
    return ENGINES[name]


def engine_names() -> List[str]:
    """Return the names of the engines."""
    return list(ENGINES)


register_engine(recipe_engine("python"))
register_engine(recipe_engine("python-cg", "cg"))
register_engine(recipe_engine("python-native-solver", "native"))


def _native_model_engine(name: str, enabled: bool) -> Engine:
    """Return the ``python`` engine with the native model on or off.

    Parameters
    ----------
    name : str
        Engine name.
    enabled : bool
        Value of ``_native_model_enabled`` of the built model.

    Returns
    -------
    Engine
        The engine.
    """
    base = recipe_engine("python")

    def build(path: Path, solved_fields: bool) -> GeologicalModel:
        try:
            native = importlib.import_module("loop_model_core")
        except ImportError as exc:
            raise NotSupported(f"loop_model_core is not installed: {exc}") from exc
        if enabled and not hasattr(native, "NativeModel"):
            raise NotSupported("loop_model_core has no NativeModel")
        model = base.build(path, solved_fields)
        model._native_model_enabled = enabled
        return model

    return Engine(name, build)


register_engine(_native_model_engine("python-evaluation", False))
register_engine(_native_model_engine("native-model", True))


def _build_engine(name: str, native: bool) -> Engine:
    """Return an engine that builds the recipe with the native build on or off.

    Parameters
    ----------
    name : str
        Engine name.
    native : bool
        Value of ``_native_model_enabled`` and ``_native_build_enabled``
        of the built model.

    Returns
    -------
    Engine
        The engine.
    """

    def build(path: Path, solved_fields: bool) -> GeologicalModel:
        if solved_fields:
            return recipe_engine("python").build(path, True)
        native_core = importlib.import_module("loop_model_core")
        if native and getattr(native_core, "NATIVE_MODEL_VERSION", 0) < 2:
            raise NotSupported("loop_model_core has no native build")
        model = GeologicalModel.load_recipe(path, solved_fields=False)
        model._native_model_enabled = native
        model._native_build_enabled = native
        model.update()
        return model

    return Engine(name, build)


register_engine(_build_engine("python-build", False))
register_engine(_build_engine("native-build", True))
