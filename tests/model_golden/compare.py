"""Comparison of two engines and the report."""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Sequence

from .cases import BuildCase
from .measures import Record

REPORT_SCHEMA: str = "LoopStructural.ModelGoldenReport"
REPORT_VERSION: int = 1


@dataclass
class Report:
    """Records of one comparison run."""

    engine_a: str
    engine_b: str
    tier: str
    stage: Optional[str]
    commit: str
    created: str
    records: List[Record]

    @property
    def passed(self) -> bool:
        """True if there is no failure."""
        raise NotImplementedError

    def failures(self) -> List[Record]:
        """Return the failed records."""
        raise NotImplementedError

    def summary(self) -> str:
        """Return one line for each failure."""
        raise NotImplementedError

    def to_dict(self) -> dict:
        """Return the report as a dictionary."""
        raise NotImplementedError

    def write(self, path: Path) -> None:
        """Write the report as JSON."""
        raise NotImplementedError


def compare_case(
    case: BuildCase,
    engine_a: str,
    engine_b: str,
    tier: str,
    workdir: Path,
    required: bool = False,
) -> List[Record]:
    """Compare one case with two engines."""
    raise NotImplementedError


def compare_engines(
    engine_a: str,
    engine_b: str,
    *,
    tier: str,
    cases: Optional[Sequence[str]] = None,
    stage: Optional[str] = None,
    workdir: Optional[Path] = None,
) -> Report:
    """Compare cases with two engines and return a report."""
    raise NotImplementedError


def main(argv: Optional[List[str]] = None) -> int:
    """Run the command line and return the exit code."""
    raise NotImplementedError


if __name__ == "__main__":
    sys.exit(main())
