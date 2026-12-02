"""CI check that a changed reference has a reason."""

from __future__ import annotations

from typing import List, Optional

REASON_PREFIX: str = "Golden-reference-reason:"
REFERENCE_DIR: str = "tests/model_golden/cases/"


def changed_reference_files(base: str) -> List[str]:
    """Return the reference files that changed since ``base``."""
    raise NotImplementedError


def has_reason(body: str) -> bool:
    """Return True if the body has a reason line with text."""
    raise NotImplementedError


def main(argv: Optional[List[str]] = None) -> int:
    """Run the check and return the exit code."""
    raise NotImplementedError
