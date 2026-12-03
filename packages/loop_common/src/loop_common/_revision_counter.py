from __future__ import annotations

import itertools

_counter = itertools.count(1)
_epoch: int = 0


def bump_revision() -> int:
    """Return a new revision number, larger than all earlier numbers, and make it the epoch.

    Returns
    -------
    int
        The new revision number.
    """
    global _epoch
    value = next(_counter)
    _epoch = value
    return value


def current_epoch() -> int:
    """Return the last revision number that was given; 0 if none.

    Returns
    -------
    int
        The last revision number, or 0.
    """
    return _epoch
