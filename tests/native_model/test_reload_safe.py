"""A reload of _native_faults must keep the exception class that _native_model catches."""

import importlib

from LoopStructural.modelling.core import _native_model
from LoopStructural.modelling.features import _native_faults


def test_unsupported_survives_reload():
    before = _native_faults._Unsupported
    try:
        importlib.reload(_native_faults)
        assert _native_faults._Unsupported is before
        try:
            raise _native_faults._Unsupported("x")
        except _native_model._ERRORS:
            pass
    finally:
        importlib.reload(_native_faults)
