"""Tests for the reference reason check (FR-009, SC-006)."""

from __future__ import annotations

import pytest

from tests.model_golden import reference_reason as rr


@pytest.mark.parametrize(
    "body, expected",
    [
        ("x\nGolden-reference-reason: new solver\n", True),
        ("", False),
        ("Golden-reference-reason:   ", False),
        ("text Golden-reference-reason: new solver", False),
    ],
)
def test_has_reason(body: str, expected: bool) -> None:
    """A reason is a line that starts with the prefix and has text."""
    assert rr.has_reason(body) is expected


def test_main_fails_without_reason(monkeypatch: pytest.MonkeyPatch) -> None:
    """A changed reference file and an empty body give exit code 1."""
    monkeypatch.setattr(
        rr, "changed_reference_files", lambda base: ["tests/model_golden/cases/a/reference.npz"]
    )
    monkeypatch.setenv("PR_BODY", "")
    assert rr.main([]) == 1


def test_main_passes_without_changed_file(monkeypatch: pytest.MonkeyPatch) -> None:
    """No changed reference file gives exit code 0."""
    monkeypatch.setattr(rr, "changed_reference_files", lambda base: [])
    monkeypatch.setenv("PR_BODY", "")
    assert rr.main([]) == 0
