"""Analytic models of the golden-model suite."""

from __future__ import annotations

from typing import Callable, Dict, List, NamedTuple, Tuple

BOX_ORIGIN: Tuple[float, float, float] = (0.0, 0.0, 0.0)
BOX_MAXIMUM: Tuple[float, float, float] = (1000.0, 1000.0, 500.0)


class AnalyticCheck(NamedTuple):
    """Result of one analytic check."""

    name: str
    error: float
    tolerance: float


MODELS: Dict[str, Callable[[], object]] = {}


def make_model(name: str):
    """Return the model of an analytic case, not built."""
    raise NotImplementedError


def check(name: str, model) -> List[AnalyticCheck]:
    """Check a built model against the generating geometry."""
    raise NotImplementedError


def horizon_depth(model, feature: str, value: float, x: float, y: float) -> float:
    """Return the depth where a feature has a value, or ``nan``."""
    raise NotImplementedError
