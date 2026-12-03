from __future__ import annotations

import itertools
import threading

_counter = itertools.count(1)
_epoch: int = 0
_epoch_lock = threading.Lock()


def bump_revision() -> int:
    """Return a new revision number, larger than all earlier numbers, and make it the epoch.

    Returns
    -------
    int
        The new revision number.
    """
    value = next_revision()
    publish_epoch(value)
    return value


def next_revision() -> int:
    """Return a new revision number without making it the epoch.

    Returns
    -------
    int
        The new revision number.
    """
    return next(_counter)


def publish_epoch(value: int) -> None:
    """Make ``value`` the epoch. The epoch never goes down.

    Parameters
    ----------
    value : int
        A revision number from ``next_revision``.
    """
    global _epoch
    with _epoch_lock:
        _epoch = max(_epoch, value)


def bump_owner(owner: object) -> int:
    """Give ``owner`` a new revision, then publish the epoch.

    The epoch is published after ``owner._revision`` is set. A reader that sees
    the new epoch then also sees the new revision.

    Parameters
    ----------
    owner : object
        The object that has a ``_revision`` attribute.

    Returns
    -------
    int
        The new revision number.
    """
    value = next_revision()
    object.__setattr__(owner, "_revision", value)
    publish_epoch(value)
    return value


def current_epoch() -> int:
    """Return the last revision number that was given; 0 if none.

    Returns
    -------
    int
        The last revision number, or 0.
    """
    return _epoch
