"""Explicit command that writes the reference files."""

from __future__ import annotations

import sys
from typing import List, Optional

from .cases import BuildCase


def write_case(case: BuildCase, reason: str) -> None:
    """Write the reference files of a case."""
    raise NotImplementedError


def validate_case(case: BuildCase) -> List[str]:
    """Return the problems of a case. An empty list means valid."""
    raise NotImplementedError


def provenance() -> dict:
    """Return the provenance of the run."""
    raise NotImplementedError


def main(argv: Optional[List[str]] = None) -> int:
    """Run the command line and return the exit code."""
    raise NotImplementedError


if __name__ == "__main__":
    sys.exit(main())
