"""Grids, captured results, records and tiers of the golden-model suite."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

GRID_CELLS: Tuple[int, int, int] = (100, 100, 50)
VALUE_CELLS: Tuple[int, int, int] = (20, 20, 20)
DISPLACEMENT_CELLS: Tuple[int, int, int] = (20, 20, 10)
MAX_SURFACE_VERTICES: int = 2000


@dataclass
class CaseResult:
    """Measures of one built model."""

    box_size: float
    ids: np.ndarray
    nan: Dict[str, np.ndarray]
    levels: Dict[str, List[float]]
    surfaces: Dict[str, np.ndarray]
    misfit: Dict[str, Tuple[float, float]]
    displacement: Dict[str, np.ndarray]

    def save(self, path: Path) -> None:
        """Write the result to an npz file."""
        raise NotImplementedError

    @classmethod
    def load(cls, path: Path) -> "CaseResult":
        """Read a result from an npz file."""
        raise NotImplementedError


@dataclass(frozen=True)
class Record:
    """One comparison result."""

    case: str
    tier: str
    measure: str
    feature: Optional[str]
    value_a: Optional[float]
    value_b: Optional[float]
    difference: Optional[float]
    tolerance: Optional[float]
    status: str
    reason: Optional[str]
    required: bool


@dataclass(frozen=True)
class TierTolerances:
    """Tolerances of one comparison tier."""

    position_rel: float
    value_rel: Optional[float]
    gradient_rel: Optional[float]
    id_disagreement: float
    excuse_id_boundaries: bool
    misfit_factor: Optional[float]
    misfit_floor_rel: float
    orientation_floor_deg: float
    displacement_rel: float


TIERS: Dict[str, TierTolerances] = {
    "same-field": TierTolerances(1e-8, 1e-8, 1e-6, 0.0, True, None, 1e-8, math.degrees(1e-6), 1e-8),
    "re-solve": TierTolerances(
        1e-3, None, None, 0.005, False, 1.1, 1e-3, math.degrees(math.atan(1e-3)), 1e-3
    ),
}


def cell_centres(model, cells: Tuple[int, int, int]) -> np.ndarray:
    """Return the cell centres of the model box, ``x`` slowest."""
    raise NotImplementedError


def measured_features(model) -> Dict[str, object]:
    """Return the features to measure, by name."""
    raise NotImplementedError


def surface_levels(model, values: Dict[str, np.ndarray]) -> Dict[str, List[float]]:
    """Return the surface levels of each measured feature."""
    raise NotImplementedError


def capture(model, levels: Optional[Dict[str, List[float]]] = None) -> CaseResult:
    """Measure a built model."""
    raise NotImplementedError


def compare_results(
    case_id: str,
    tier: str,
    a: CaseResult,
    b: CaseResult,
    model_a,
    model_b,
    required: bool = False,
) -> List[Record]:
    """Compare two captured results and return the records."""
    raise NotImplementedError
