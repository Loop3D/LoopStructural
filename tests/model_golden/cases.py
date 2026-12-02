"""Build cases, tags and stage files of the golden-model suite."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

CASES_DIR: Path = Path(__file__).parent / "cases"
STAGES_DIR: Path = Path(__file__).parent / "stages"
TAGS: Tuple[str, ...] = (
    "fold",
    "p1",
    "p2",
    "fault",
    "splay",
    "unconformity",
    "region",
    "inequality",
)


@dataclass(frozen=True)
class BuildCase:
    """One model that the suite builds.

    Parameters
    ----------
    case_id : str
        Unique id of the case.
    source : str
        Example path, or ``"analytic"``.
    function : str
        Function name that makes the model.
    slow : bool
        True if the case has the marker ``golden_slow``.
    """

    case_id: str
    source: str
    function: str
    slow: bool

    @property
    def directory(self) -> Path:
        """Directory of the case files."""
        return CASES_DIR / self.case_id

    @property
    def recipe_path(self) -> Path:
        """Path of the recipe file of the case."""
        return self.directory / "recipe.yaml"


@dataclass(frozen=True)
class StageList:
    """Required cases of a stage.

    Parameters
    ----------
    stage : str
        Stage name.
    exclude_tags : tuple of str
        Tags that the stage does not support.
    cases : tuple of str
        Required case ids.
    """

    stage: str
    exclude_tags: Tuple[str, ...]
    cases: Tuple[str, ...]


EXAMPLE_CASES: Dict[str, BuildCase] = {}
ANALYTIC_CASES: Dict[str, BuildCase] = {}


def all_cases() -> Dict[str, BuildCase]:
    """Return all cases, sorted by id."""
    raise NotImplementedError


def get_case(case_id: str) -> BuildCase:
    """Return the case with this id. Raise ``KeyError`` if unknown."""
    raise NotImplementedError


def case_tags(case: BuildCase) -> frozenset:
    """Return the tags of a case, read from its recipe and data files."""
    raise NotImplementedError


def cases_without_tags(exclude: Iterable[str]) -> List[str]:
    """Return the sorted ids of the cases that have none of the tags."""
    raise NotImplementedError


def load_stage(stage: str) -> StageList:
    """Read the stage file of a stage."""
    raise NotImplementedError
