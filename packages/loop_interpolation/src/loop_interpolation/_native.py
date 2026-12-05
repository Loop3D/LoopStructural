"""Adapter between a ``FiniteDifferenceInterpolator`` and the native core.

The native core is the Rust package ``loop_interpolation_core``. This module
reads the stored constraint data of the interpolator, builds a core
``Problem``, solves it, and writes the field back to ``interpolator.c``.

Two functions are public:

* ``check_supported(interpolator, setup_kwargs, solver_kwargs)`` raises
  ``NotImplementedError`` for a setting that the core cannot represent.
  The message contains the name of the setting.
* ``solve(interpolator, tol, solver_kwargs) -> bool`` runs the solve.

The module does not import the core at import time. The core is imported
inside ``solve``, so this module loads when the core is not installed.

The adapter reads the raw data with the ``get_*_constraints`` methods. It
never reads the sparse rows.

MAPPING from the Python data to the core meaning
------------------------------------------------
The core applies a weight verbatim to a row that it has scaled to unit L2
norm. These are the equivalent Python weights (the same mapping as
``packages/loop_interpolation_core/fixtures/make_fixture.py``).
Python column layouts are x y z | data | weight.

* Grid. ``counts`` is ``support.nsteps`` (number of NODES for each axis).
  The node order is x fastest, as in ``interpolator.c``. A rotated support
  is not supported.
* Regularisation. ``dxx dyy dzz`` are the same in Python and core. The
  cross-derivative weights are divided by 4 inside ``get_operators``, so
  the core weight is ``dxy / 4`` (same for ``dxz`` and ``dyz``).
* Border. ``dx dy dz`` are the same in Python and core.
* Value. Weight is ``cpw * column 4``.
* Gradient (direction only). Weight is ``gpw * column 6``.
* Normal (vector with length). Weight is ``npw / 3 * column 6``. When the
  data has no weight column, the column weight is 1.
* Tangent. Weight is ``tpw * column 6``.
* Equality (``add_equality_constraints``). A value at a support node with
  the weight ``EQUALITY_WEIGHT``.
* Interface. Weight is ``ipw`` (one value for all points). The pairing is
  "star": each point is paired with the first point of its id group.
* Value inequality. Columns x y z | lower | upper. The weight is 1.
* Inequality pairs. Columns x y z | rock id. A pair (a, b) gives the bound
  ``lower <= f(point of a) - f(point of b) <= upper`` for all point
  combinations of the two rock ids. The weight is 1. The first id of a
  pair is the upper side. A row with a nan or inf position is dropped.
  A pair can have ``n_a * n_b`` rows. The setup keyword
  ``inequality_pair_max_rows`` (default 100000) limits the rows of each
  pair. When ``n_a * n_b`` is more than the limit, the adapter uses that
  many random combinations and writes one warning. The random generator is
  ``numpy.random.default_rng`` with the seed ``inequality_pair_seed``
  (default 0), so two runs with the same input give the same rows. The
  adapter picks the indices and does not build the full product. It sends
  the rows to the core in chunks of 100000.
* Directional regularisation. The direction field is evaluated at the
  regularisation sample points (the nodes) and passed with its weight.
* A constraint family with weight 0 is not sent to the core. The core
  raises an error for a weight of 0.
* ``ridge_factor`` goes to ``Problem.set_ridge_factor``. ``solve_system``
  gives the value of the solve (``solver_kwargs`` or the interpolator
  default). When the ridge is off, the adapter sends 0.
* The start value (``x0`` or ``warm_start`` in ``solver_kwargs``) goes to
  ``Problem.set_start``. Without it the core starts from 0.
* Column scaling (``apply_scaling_matrix``) is ignored for any value. It
  changes the conditioning of the matrix, not the minimiser. One info line
  says that the adapter skips it.
"""

from __future__ import annotations

from collections.abc import Mapping
from time import perf_counter

import numpy as np
from loop_common.logging import get_logger as getLogger

logger = getLogger(__name__)

# Keys of solver_kwargs that the adapter accepts. Value: key of the core settings.
_SOLVER_KEYS = {
    "tol": "tol",
    "maxiter": "max_iter",
    "precision": "precision",
    "budget_bytes": "budget_bytes",
    "rho": "rho",
    "inner_max_iter": "inner_max_iter",
    "inner_tol": "inner_tol",
    "admm_abs_tol": "admm_abs_tol",
    "admm_rel_tol": "admm_rel_tol",
}

# Inequality pairs: default cap of rows for each pair, seed of the sampling,
# and rows for each call of add_pair_bound.
_PAIR_MAX_ROWS = 100_000
_PAIR_SEED = 0
_PAIR_CHUNK = 100_000

# Iteration limit for each node when solver_kwargs has no maxiter (as cg)
MAXITER_PER_NODE = 10

_REGULARISATION_KEYS = ("dxx", "dyy", "dzz", "dxy", "dxz", "dyz")
_BORDER_KEYS = ("dx", "dy", "dz")

# Solver keywords the native solver accepts and skips; its stop test is ``tol``.
_IGNORED_KEYS = ("constant_norm_iterations", "rtol", "atol")

_INSTALL_HINT = (
    "solver='native' needs the package loop_interpolation_core. "
    "Install it with: pip install loop-interpolation[native]"
)


def _unsupported(setting: str, reason: str = "") -> NotImplementedError:
    text = f"solver='native' does not support the setting '{setting}'"
    if reason:
        text += f": {reason}"
    return NotImplementedError(text)


def check_supported(interpolator, setup_kwargs, solver_kwargs) -> None:
    """Raise ``NotImplementedError`` for a setting that the core cannot represent.

    Parameters
    ----------
    interpolator : FiniteDifferenceInterpolator
    setup_kwargs : dict or None
        The keywords of ``setup_interpolator``.
    solver_kwargs : dict or None
        The keywords of the solver.
    """
    setup_kwargs = dict(setup_kwargs or {})
    solver_kwargs = dict(solver_kwargs or {})

    # Only the plain finite difference class is known to match the core.
    # A subclass must set the class attribute supports_native = True in its
    # own body. The flag is not inherited, so a subclass of a supported
    # subclass must set it again.
    # Fold, P1 and P2 interpolators add terms that the core cannot represent.
    from ._finite_difference_interpolator import FiniteDifferenceInterpolator

    cls = type(interpolator)
    if cls is not FiniteDifferenceInterpolator and not cls.__dict__.get("supports_native", False):
        raise _unsupported(
            "interpolator class",
            f"{cls.__name__} is not supported; the core works with "
            "FiniteDifferenceInterpolator on a uniform structured grid",
        )

    # Sparse rows that the user adds are not in the raw data. The core cannot
    # read them. setup_interpolator records the names of the rows that it
    # made itself. Each other name in "constraints" is an extra row. This
    # is true after a native setup and after a matrix setup. The rows of
    # "inequality_feature" are always extra.
    if "inequality_feature" in getattr(interpolator, "ineq_constraints", {}):
        raise _unsupported(
            "add_inequality_feature", "the core reads only the raw data, not sparse rows"
        )
    setup_names = getattr(interpolator, "_setup_constraint_names", None) or frozenset()
    if set(getattr(interpolator, "constraints", None) or {}) - setup_names:
        raise _unsupported(
            "add_constraints_to_least_squares",
            "the core reads only the raw data, not sparse rows",
        )

    support = interpolator.support
    if getattr(support, "dimension", None) != 3:
        raise _unsupported("2D support", "the core works on 3D structured grids")
    if type(support).__name__ == "RectilinearGrid" or not all(
        hasattr(support, name) for name in ("origin", "nsteps", "step_vector")
    ):
        raise _unsupported("support type", "the core works on uniform structured grids")
    rotation = getattr(support, "rotation_xy", None)
    if rotation is not None and not np.allclose(np.asarray(rotation, dtype=float), np.eye(3)):
        raise _unsupported("rotation_xy", "rotated supports are not supported")

    if setup_kwargs.get("region") is not None:
        raise _unsupported("region", "a region mask is not supported")
    if "operators" in setup_kwargs:
        raise _unsupported("operators", "custom operators are not supported")
    if setup_kwargs.get("use_regularisation_weight_scale", False) or getattr(
        interpolator, "use_regularisation_weight_scale", False
    ):
        raise _unsupported("use_regularisation_weight_scale")
    if solver_kwargs.get("constant_norm_iterations"):
        raise _unsupported("constant_norm_iterations")
    if setup_kwargs.get("regularisation_matrix_free", False):
        raise _unsupported("regularisation_matrix_free")

    mode = str(
        setup_kwargs.get(
            "interface_pair_mode", getattr(interpolator, "interface_pair_mode", "auto")
        )
    ).lower()
    if mode in ("all", "chain"):
        raise _unsupported("interface_pair_mode", f"mode '{mode}' is not supported; use 'star'")
    if mode == "auto":
        fallback = str(
            setup_kwargs.get(
                "interface_pair_fallback",
                getattr(interpolator, "interface_pair_fallback", "star"),
            )
        ).lower()
        if fallback == "chain":
            raise _unsupported("interface_pair_fallback", "the fallback 'chain' is not supported")

    for key in solver_kwargs:
        if key not in _SOLVER_KEYS and key not in _IGNORED_KEYS:
            raise NotImplementedError(
                f"solver='native' does not support the solver keyword '{key}'. "
                f"Supported keywords: {', '.join(_SOLVER_KEYS)}"
            )

    if getattr(interpolator, "apply_scaling_matrix", False):
        logger.info("solver='native': column scaling (apply_scaling_matrix) is skipped.")


def _core_settings(tol, solver_kwargs, n_nodes=None) -> dict:
    """Make the settings dict of the core from ``tol`` and ``solver_kwargs``.

    Without ``maxiter``, the limit is ``MAXITER_PER_NODE`` x ``n_nodes``, as the
    ``cg`` matrix solver (scipy: 10 x the number of unknowns). The default of
    the core (5000) stops too early on a large grid.
    """
    settings = {}
    if n_nodes and solver_kwargs.get("maxiter") is None:
        settings["max_iter"] = int(MAXITER_PER_NODE * n_nodes)
    if tol is not None:
        settings["tol"] = float(tol)
    dropped = [k for k in ("rtol", "atol") if k in solver_kwargs]
    if dropped:
        logger.warning(
            "solver='native' ignores %s; its stop test is tol (%s).", ", ".join(dropped), tol
        )
    for key, value in solver_kwargs.items():
        if key in _IGNORED_KEYS:
            continue
        if value is None:
            continue
        settings[_SOLVER_KEYS[key]] = value
    return settings


def _flat(a) -> np.ndarray:
    return np.ascontiguousarray(np.asarray(a, dtype=np.float64).ravel())


def _weights(w, n: int) -> np.ndarray:
    """Return a weight array with ``n`` values from a scalar or an array."""
    return np.ascontiguousarray(np.broadcast_to(np.asarray(w, dtype=np.float64), (n,)).copy())


def _rows(array) -> np.ndarray:
    """Return a 2D float array. An empty or missing array gives 0 rows."""
    if array is None:
        return np.zeros((0, 0))
    a = np.asarray(array, dtype=np.float64)
    if a.ndim != 2 or a.shape[0] == 0:
        return np.zeros((0, a.shape[1] if a.ndim == 2 else 0))
    return a


def _weight(interpolator, key: str, default: float = 1.0):
    return interpolator.interpolation_weights.get(key, default)


# How the matrix path treats bad data rows (FD interpolator, shared helpers):
# - A row with a nan or inf in the position or the data is dropped.
# - A negative weight is kept. The solver squares the weight, so only the size counts.
# - A weight of 0 gives a row with no effect. A nan weight is dropped.
# - A gradient or tangent vector of length 0 gives no constraint (dropped).
# - A normal vector of length 0 is kept. It constrains the gradient to 0.
# The native path does the same. A negative weight becomes its absolute value,
# because the core accepts only weights that are more than 0.
# Family of the stored data -> getter of the table (row indices refer to this table)
_GETTERS = {
    "value": lambda i: i.get_value_constraints(),
    "gradient": lambda i: i.get_gradient_constraints(),
    "normal": lambda i: i.get_norm_constraints(),
    "tangent": lambda i: i.get_tangent_constraints(),
}


# Family -> (weight key, data columns, weight column, divisor of the weight)
_FAMILIES = {
    "value": ("cpw", 3, 4, 1.0),
    "gradient": ("gpw", slice(3, 6), 6, 1.0),
    "normal": ("npw", slice(3, 6), 6, 3.0),
    "tangent": ("tpw", slice(3, 6), 6, 1.0),
}


def _keep_rows(points, data, weights, drop_zero_norm=False, name="data"):
    """Return the indices and weights of the rows that the matrix path keeps."""
    data2 = data.reshape(data.shape[0], -1)
    keep = np.isfinite(weights) & (weights != 0)
    keep &= np.isfinite(points).all(axis=1) & np.isfinite(data2).all(axis=1)
    if drop_zero_norm:
        keep &= np.linalg.norm(data2, axis=1) > 0
    n_dropped = int(keep.size - np.count_nonzero(keep))
    if n_dropped:
        logger.debug("native: %d of %d %s rows dropped (bad data)", n_dropped, keep.size, name)
    rows = np.flatnonzero(keep).astype(np.int64)
    return rows, np.ascontiguousarray(np.abs(weights[keep]), dtype=np.float64)


def _add_weighted(add, points, data, weights, drop_zero_norm=False, name="data") -> None:
    """Call ``add(points, data, weights)`` for the rows that the matrix path keeps."""
    rows, w = _keep_rows(points, data, weights, drop_zero_norm, name)
    if rows.size:
        add(_flat(points[rows]), _flat(data[rows]), w)


def _family_inputs(interpolator, family, weight_key, value_cols, scale_col, divisor=1.0):
    """Return ``{"rows", "weights"}`` of a point family (value, gradient, normal, tangent)."""
    rows = _rows(_GETTERS[family](interpolator))
    empty = {"rows": np.zeros(0, dtype=np.int64), "weights": np.zeros(0)}
    if rows.shape[0] == 0:
        return empty
    w = _weights(_weight(interpolator, weight_key) / divisor, rows.shape[0])
    if scale_col is not None and rows.shape[1] > scale_col:
        w = w * rows[:, scale_col]
    data = rows[:, value_cols]
    keep, weights = _keep_rows(
        rows[:, :3],
        data,
        w,
        drop_zero_norm=family in ("gradient", "tangent"),
        name=family,
    )
    return {"rows": keep, "weights": weights}


def _interface_inputs(interpolator):
    """Return ``{"rows", "weight"}`` of the interface rows, or None."""
    interface = _rows(interpolator.get_interface_constraints())
    if interface.shape[0] <= 1:
        return None
    ipw = np.asarray(_weight(interpolator, "ipw"), dtype=np.float64)
    if ipw.size > 1 and not np.all(ipw == ipw.flat[0]):
        raise _unsupported(
            "interface per-point weights", "the core takes one weight for all interface points"
        )
    ipw = float(ipw.flat[0])
    # Same rules as the matrix path:
    # - A row with a nan id or a nan or inf position is dropped.
    # - A group with fewer than two points gives no pair and is dropped.
    # - A negative weight becomes its absolute value (see _keep_rows).
    # - A weight of 0 or a nan weight gives no constraint.
    valid = np.isfinite(interface[:, :4]).all(axis=1)
    ids, counts = np.unique(interface[valid, 3], return_counts=True)
    valid &= np.isin(interface[:, 3], ids[counts > 1])
    n_dropped = int(valid.size - np.count_nonzero(valid))
    if n_dropped:
        logger.debug(
            "native: %d of %d interface rows dropped (bad id, bad position or single point)",
            n_dropped,
            valid.size,
        )
    if np.isfinite(ipw) and ipw != 0 and np.any(valid):
        return {"rows": np.flatnonzero(valid).astype(np.int64), "weight": abs(ipw)}
    return None


def _inequality_inputs(interpolator, setup_kwargs) -> tuple[dict, dict]:
    """Return the ``value_bound`` and ``pair_bound`` inputs."""
    bounds = _rows(interpolator.get_inequality_value_constraints())
    n = bounds.shape[0]
    value_bound = {"rows": np.arange(n, dtype=np.int64), "weights": np.ones(n)}
    empty = np.zeros(0)
    pair_bound = {
        "a": np.zeros(0, dtype=np.int64),
        "b": np.zeros(0, dtype=np.int64),
        "lower": empty,
        "upper": empty,
        "weights": empty,
    }
    pairs_data = _rows(interpolator.get_inequality_pairs_constraints())
    if pairs_data.shape[0] == 0:
        return value_bound, pair_bound
    upper_bound = setup_kwargs.get("inequality_pair_upper_bound", np.finfo(float).eps)
    lower_bound = setup_kwargs.get("inequality_pair_lower_bound", -np.inf)
    pairs = setup_kwargs.get("inequality_pairs", None)
    max_rows = setup_kwargs.get("inequality_pair_max_rows", _PAIR_MAX_ROWS)
    if int(max_rows) < 1:
        raise ValueError(f"inequality_pair_max_rows must be 1 or more, got {max_rows}")
    max_rows = int(max_rows)
    rng = np.random.default_rng(setup_kwargs.get("inequality_pair_seed", _PAIR_SEED))
    # The core stops on a nan or inf position. Drop these rows.
    finite = np.isfinite(pairs_data[:, :3]).all(axis=1)
    if not finite.all():
        logger.debug("native: %d inequality pair rows dropped (bad position)", int((~finite).sum()))
    index = np.flatnonzero(finite)  # row index in the stored table
    ids = pairs_data[index, 3]
    if not pairs:
        # Same default as the matrix solver: each unordered pair of rock ids.
        unique = np.unique(ids)
        pairs = [(a, b) for i, a in enumerate(unique) for b in unique[i + 1 :]]
    a_rows, b_rows = [], []
    for upper_id, lower_id in pairs:
        rows_a = index[ids == upper_id]
        rows_b = index[ids == lower_id]
        n_a, n_b = rows_a.size, rows_b.size
        if n_a == 0 or n_b == 0:
            continue
        # One row for each combination of a point of each rock id. A pair with
        # more than max_rows combinations gets a random sample of max_rows rows.
        total = n_a * n_b
        if total > max_rows:
            logger.warning(
                "native: inequality pair (%s, %s) has %d point combinations. "
                "Only %d random combinations are used (inequality_pair_max_rows).",
                upper_id,
                lower_id,
                total,
                max_rows,
            )
            flat = _sample_indices(rng, total, max_rows)
        else:
            flat = np.arange(total)
        a_rows.append(rows_a[flat // n_b])
        b_rows.append(rows_b[flat % n_b])
    if a_rows:
        a = np.concatenate(a_rows).astype(np.int64)
        count = a.size
        pair_bound = {
            "a": a,
            "b": np.concatenate(b_rows).astype(np.int64),
            "lower": np.full(count, lower_bound),
            "upper": np.full(count, upper_bound),
            "weights": np.ones(count),
        }
    return value_bound, pair_bound


def _sample_indices(rng, total: int, count: int) -> np.ndarray:
    """Return ``count`` different random integers in ``[0, total)``, sorted.

    ``rng.choice(total, replace=False)`` can allocate ``total`` values, and
    ``total`` can be very large. This function allocates about ``count``
    values. When ``total`` is more than 4 times ``count``, it draws with
    replacement and removes the repeats until ``count`` values remain.
    Then, a repeat is rare and a round or two is enough.
    """
    if total <= 4 * count:
        return np.sort(rng.choice(total, size=count, replace=False))
    picked = np.unique(rng.integers(0, total, size=count))
    while picked.size < count:
        extra = rng.integers(0, total, size=count - picked.size)
        picked = np.unique(np.concatenate([picked, extra]))
    return picked


def _regularisation_inputs(interpolator, setup_kwargs) -> tuple[dict, dict, list]:
    """Return the regularisation, border and directional inputs."""
    reg = {}
    for key in _REGULARISATION_KEYS:
        value = float(_weight(interpolator, key))
        reg[key] = value / 4.0 if key in ("dxy", "dxz", "dyz") else value
    border = {key: float(_weight(interpolator, key)) for key in _BORDER_KEYS}

    config = interpolator.resolve_regularisation_config(
        regularisation=setup_kwargs.get("regularisation", None),
        directional_regularisation=setup_kwargs.get("directional_regularisation", None),
    )
    directional = []
    if len(config.directional) == 0:
        return reg, border, directional
    sample_points = np.asarray(interpolator.get_regularisation_sample_points(), dtype=float)
    world_samples = interpolator.local_to_world_points(sample_points)
    for term in config.directional:
        if term.weight == 0:
            continue
        vectors = term.direction(world_samples) if callable(term.direction) else term.direction
        vectors = np.asarray(vectors, dtype=float)
        if vectors.shape != sample_points.shape:
            logger.warning(
                "%s: directional regularisation vectors must have shape %s, got %s. Skipping.",
                term.name,
                sample_points.shape,
                vectors.shape,
            )
            continue
        vectors = interpolator.world_to_local_vectors(vectors)
        directional.append({"vectors": _flat(vectors), "weight": float(term.weight)})
    return reg, border, directional


def problem_inputs(
    interpolator, setup_kwargs: dict, solver_kwargs: dict, tol: float | None
) -> dict:
    """Return the core inputs of an interpolator: row indices, core weights, settings.

    Parameters
    ----------
    interpolator : FiniteDifferenceInterpolator
    setup_kwargs : dict
        The keywords of ``setup_interpolator``.
    solver_kwargs : dict
        The keywords of the solver.
    tol : float or None
        Relative residual tolerance. ``solver_kwargs["tol"]`` wins.

    Returns
    -------
    dict
        Keys ``value``, ``gradient``, ``normal``, ``tangent`` (``rows``,
        ``weights``), ``interface`` (``rows``, ``weight`` or None),
        ``value_bound``, ``pair_bound``, ``regularisation``, ``border``,
        ``directional``, ``ridge_factor`` (always None here) and ``settings``.
        A row index is an index into ``interpolator.data[family]``. The
        ``inequality`` table gives ``value_bound`` and ``inequality_pairs``
        gives ``a`` and ``b`` of ``pair_bound``. The orthogonal and equality
        dicts are not in the result.
    """
    setup_kwargs = dict(setup_kwargs or {})
    solver_kwargs = dict(solver_kwargs or {})
    reg, border, directional = _regularisation_inputs(interpolator, setup_kwargs)
    value_bound, pair_bound = _inequality_inputs(interpolator, setup_kwargs)
    return {
        **{
            family: _family_inputs(interpolator, family, *args)
            for family, args in _FAMILIES.items()
        },
        "interface": _interface_inputs(interpolator),
        "value_bound": value_bound,
        "pair_bound": pair_bound,
        "regularisation": reg,
        "border": border,
        "directional": directional,
        "ridge_factor": None,
        "settings": _core_settings(
            solver_kwargs.get("tol", tol), solver_kwargs, interpolator.support.n_nodes
        ),
    }


def _send(problem, data: Mapping[str, np.ndarray], inputs: dict) -> None:
    """Call the Problem methods for the rows of `inputs` from the tables of `data`."""
    problem.set_regularisation(inputs["regularisation"])
    problem.set_border_regularisation(inputs["border"])
    for term in inputs["directional"]:
        problem.add_directional_regularisation(term["vectors"], term["weight"])
    _send_data(problem, data, inputs)
    _send_inequalities(problem, data, inputs)


def _send_data(problem, data: Mapping[str, np.ndarray], inputs: dict) -> None:
    """Send the value, gradient, normal, tangent and interface rows."""
    for family, method in (
        ("value", "add_value"),
        ("gradient", "add_gradient"),
        ("normal", "add_normal"),
        ("tangent", "add_tangent"),
    ):
        rows = inputs[family]["rows"]
        if rows.size:
            add = getattr(problem, method)  # looked up only when rows exist
            table = np.asarray(data[family], dtype=np.float64)[rows]
            values = table[:, 3] if family == "value" else table[:, 3:6]
            add(_flat(table[:, :3]), _flat(values), inputs[family]["weights"])
    interface = inputs["interface"]
    if interface is not None:
        table = np.asarray(data["interface"], dtype=np.float64)[interface["rows"]]
        problem.add_interface(_flat(table[:, :3]), _flat(table[:, 3]), interface["weight"])


def _send_inequalities(problem, data: Mapping[str, np.ndarray], inputs: dict) -> None:
    """Send the value bounds and the pair bounds."""
    bound = inputs["value_bound"]
    if bound["rows"].size:
        table = np.asarray(data["inequality"], dtype=np.float64)[bound["rows"]]
        problem.add_value_bound(
            _flat(table[:, :3]), _flat(table[:, 3]), _flat(table[:, 4]), bound["weights"]
        )
    pair = inputs["pair_bound"]
    if not pair["a"].size:
        return
    table = np.asarray(data["inequality_pairs"], dtype=np.float64)
    # The rows go in chunks, so no call holds all combinations at once.
    for start in range(0, pair["a"].size, _PAIR_CHUNK):
        k = slice(start, start + _PAIR_CHUNK)
        problem.add_pair_bound(
            _flat(table[pair["a"][k], :3]),
            _flat(table[pair["b"][k], :3]),
            pair["lower"][k],
            pair["upper"][k],
            pair["weights"][k],
        )


def _tables(interpolator) -> dict:
    """Return the tables that the getters give (they may differ from ``data``)."""
    data = {family: get(interpolator) for family, get in _GETTERS.items()}
    data["interface"] = interpolator.get_interface_constraints()
    data["inequality"] = interpolator.get_inequality_value_constraints()
    data["inequality_pairs"] = interpolator.get_inequality_pairs_constraints()
    return data


def _add_data(problem, interpolator) -> None:
    """Send the point constraints, and the rows of a native setup, to the core."""
    inputs = {
        family: _family_inputs(interpolator, family, *args) for family, args in _FAMILIES.items()
    }
    inputs["interface"] = _interface_inputs(interpolator)
    data = _tables(interpolator)
    _send_data(problem, data, inputs)
    _add_extra_rows(problem, interpolator)


def _add_inequalities(problem, interpolator, setup_kwargs) -> None:
    """Send the value bounds and the pair bounds to the core."""
    value_bound, pair_bound = _inequality_inputs(interpolator, setup_kwargs)
    data = {
        "inequality": interpolator.get_inequality_value_constraints(),
        "inequality_pairs": interpolator.get_inequality_pairs_constraints(),
    }
    _send_inequalities(problem, data, {"value_bound": value_bound, "pair_bound": pair_bound})


def _add_extra_rows(problem, interpolator) -> None:
    """Send the orthogonal and equality rows of a native setup to the core."""
    # gradient orthogonal constraints (for example the orthogonal coordinates
    # of a structural frame): the same rows as tangents
    orthogonal = getattr(interpolator, "_native_orthogonal", None)
    if not isinstance(orthogonal, dict):
        orthogonal = {}
    for name, (points, vectors, w) in orthogonal.items():
        _add_weighted(
            problem.add_tangent,
            points,
            vectors,
            _weights(w, points.shape[0]),
            drop_zero_norm=True,
            name=name,
        )

    # equality constraints: a value at a support node
    equality = getattr(interpolator, "_native_equality", None)
    if not isinstance(equality, dict):
        equality = {}
    for name, (points, values, w) in equality.items():
        _add_weighted(problem.add_value, points, values, _weights(w, points.shape[0]), name=name)


def solve(interpolator, tol, solver_kwargs, x0=None, ridge_factor=None) -> bool:
    """Solve the interpolation problem with the native core.

    Parameters
    ----------
    interpolator : FiniteDifferenceInterpolator
    tol : float or None
        Relative residual tolerance. ``None`` keeps the default of the core.
    solver_kwargs : dict or None
        Keys: tol, maxiter, precision, budget_bytes, rho, inner_max_iter,
        inner_tol, admm_abs_tol, admm_rel_tol. ``solve_system`` takes out the
        keys ridge_factor, add_ridge_regularisation, warm_start and x0 and
        gives them as ``x0`` and ``ridge_factor``.
    x0 : np.ndarray or None
        Start value, one value for each node. ``None`` starts from 0.
    ridge_factor : float or None
        Ridge factor. 0 removes the ridge term. ``None`` keeps the default
        of the core (1e-8).

    Returns
    -------
    bool
        True when the solve converged.

    Notes
    -----
    ``interpolator.c`` changes when the solve converged. When the solve does
    not converge, ``c`` keeps its old value, if it is a field of this grid.
    The partial field is in ``interpolator.latest_native_report["field"]``.
    A converged report has no ``field`` key. If the old ``c`` is missing or
    has another size (the grid changed since the last solve), ``c`` gets the
    partial field, as with the matrix solvers (for example ``cg``), which
    write the last iterate to ``c`` also when they do not converge.

    The default of the core is ``tol=1e-8``. The ``cg`` matrix solver uses
    ``rtol=1e-8``. Without ``maxiter`` in ``solver_kwargs``, the limit is 10
    times the number of nodes, the scipy default of ``cg``.
    """
    started = perf_counter()
    solver_kwargs = dict(solver_kwargs or {})
    setup_kwargs = dict(getattr(interpolator, "_setup_kwargs", None) or {})

    # Check the settings first. These errors must not need the core.
    check_supported(interpolator, setup_kwargs, solver_kwargs)

    try:
        import loop_interpolation_core as core
    except ImportError as err:
        raise ImportError(_INSTALL_HINT) from err

    support = interpolator.support
    problem = core.Problem(
        np.asarray(support.origin, dtype=np.float64),
        np.asarray(support.nsteps, dtype=np.int64),
        np.asarray(support.step_vector, dtype=np.float64),
    )
    inputs = problem_inputs(interpolator, setup_kwargs, solver_kwargs, tol)
    _send(problem, _tables(interpolator), inputs)
    _add_extra_rows(problem, interpolator)
    if ridge_factor is not None:
        problem.set_ridge_factor(float(ridge_factor))
    if x0 is not None:
        problem.set_start(np.ascontiguousarray(x0, dtype=np.float64))

    field, report = problem.solve(inputs["settings"])

    # The core can return float32. ``c`` is always float64.
    field = np.asarray(field, dtype=np.float64)
    if field.shape[0] != support.n_nodes:
        raise RuntimeError(
            f"The native solver returned {field.shape[0]} values. "
            f"The support has {support.n_nodes} nodes."
        )

    converged = bool(report.get("converged", False))
    if converged:
        interpolator.c = field
    else:
        # Keep the old ``c``. Give the partial field in the report.
        report["field"] = field
        old = getattr(interpolator, "c", None)
        if old is None or np.shape(old) != (support.n_nodes,) or not np.any(np.isfinite(old)):
            # There is no old field of this grid (a first solve, or the grid
            # changed since the last solve), so a caller cannot use the old c.
            interpolator.c = field
    interpolator.latest_native_report = report
    if not converged:
        logger.warning(
            "The native solver did not converge: %s iterations, residual %s.",
            report.get("iterations"),
            report.get("residual"),
        )
    for message in report.get("warnings", []):
        logger.warning("native solver: %s", message)

    total = perf_counter() - started
    interpolator.latest_solve_timing = {
        "solver": "native",
        "total": total,
        "total_seconds": total,
        "iterations": report.get("iterations"),
        "up_to_date": converged,
    }
    return converged
