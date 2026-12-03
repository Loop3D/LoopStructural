"""CI check that a changed reference has a reason (SC-006)."""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from typing import List, Optional

REASON_PREFIX: str = "Golden-reference-reason:"
REFERENCE_DIR: str = "tests/model_golden/cases/"


def changed_reference_files(base: str) -> List[str]:
    """Return the reference files that changed since ``base``."""
    out = subprocess.check_output(
        ["git", "diff", "--name-only", f"{base}...HEAD", "--", REFERENCE_DIR], text=True
    )
    return [line for line in out.splitlines() if line]


def has_reason(body: str) -> bool:
    """Return True if the body has a reason line with text."""
    return any(
        line.startswith(REASON_PREFIX) and line[len(REASON_PREFIX) :].strip()
        for line in body.splitlines()
    )


def main(argv: Optional[List[str]] = None) -> int:
    """Run the check and return the exit code."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default="origin/master", help="base ref of the comparison")
    args = parser.parse_args(argv)
    changed = changed_reference_files(args.base)
    if not changed or has_reason(os.environ.get("PR_BODY", "")):
        return 0
    print("Reference files changed:")
    print("\n".join(f"  {name}" for name in changed))
    print(f"Add a line to the pull request body: {REASON_PREFIX} <text>")
    return 1


if __name__ == "__main__":
    sys.exit(main())
