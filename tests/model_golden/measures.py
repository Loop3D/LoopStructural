"""Grids, captured results, records and tiers of the golden-model suite."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from skimage.measure import marching_cubes

from LoopStructural.modelling.features import FeatureType, StructuralFrame

GRID_CELLS: Tuple[int, int, int] = (100, 100, 50)
VALUE_CELLS: Tuple[int, int, int] = (20, 20, 20)
DISPLACEMENT_CELLS: Tuple[int, int, int] = (20, 20, 10)
MAX_SURFACE_VERTICES: int = 2000
# Vertices across a fault jump are interpolated off the surface; only near-exact ones are kept.
SURFACE_KEEP_CELL: float = 0.01


@dataclass
class CaseResult:
    """Measures of one built model."""

    box_size: float
    ids: np.ndarray
    nan: Dict[str, np.ndarray]
    levels: Dict[str, List[float]]
    surfaces: Dict[str, np.ndarray]
    misfit: Dict[str, Tuple[float, float]]
    displacement: Dict[str, np.ndarray]

    def save(self, path: Path) -> None:
        """Write the result to an npz file."""
        arrays: Dict[str, np.ndarray] = {
            "box_size": np.asarray(self.box_size, dtype=float),
            "ids": self.ids,
        }
        arrays.update({f"nan::{k}": v for k, v in self.nan.items()})
        arrays.update({f"levels::{k}": np.asarray(v, dtype=float) for k, v in self.levels.items()})
        arrays.update({f"surface::{k}": v for k, v in self.surfaces.items()})
        arrays.update({f"misfit::{k}": np.asarray(v, dtype=float) for k, v in self.misfit.items()})
        arrays.update({f"displacement::{k}": v for k, v in self.displacement.items()})
        np.savez_compressed(path, **arrays)

    @classmethod
    def load(cls, path: Path) -> "CaseResult":
        """Read a result from an npz file."""
        groups: Dict[str, Dict[str, np.ndarray]] = {
            k: {} for k in ("nan", "levels", "surface", "misfit", "displacement")
        }
        with np.load(path, allow_pickle=False) as data:
            box_size = float(data["box_size"])
            ids = data["ids"]
            for key in data.files:
                prefix, sep, name = key.partition("::")
                if sep:
                    groups[prefix][name] = data[key]
        return cls(
            box_size,
            ids,
            groups["nan"],
            {k: [float(x) for x in v] for k, v in groups["levels"].items()},
            groups["surface"],
            {k: (float(v[0]), float(v[1])) for k, v in groups["misfit"].items()},
            groups["displacement"],
        )


@dataclass(frozen=True)
class Record:
    """One comparison result."""

    case: str
    tier: str
    measure: str
    feature: Optional[str]
    value_a: Optional[float]
    value_b: Optional[float]
    difference: Optional[float]
    tolerance: Optional[float]
    status: str
    reason: Optional[str]
    required: bool


@dataclass(frozen=True)
class TierTolerances:
    """Tolerances of one comparison tier."""

    position_rel: float
    value_rel: Optional[float]
    gradient_rel: Optional[float]
    id_disagreement: float
    excuse_id_boundaries: bool
    misfit_factor: Optional[float]
    misfit_floor_rel: float
    orientation_floor_deg: float
    displacement_rel: float


TIERS: Dict[str, TierTolerances] = {
    "same-field": TierTolerances(1e-8, 1e-8, 1e-6, 0.0, True, None, 1e-8, math.degrees(1e-6), 1e-8),
    "re-solve": TierTolerances(
        1e-3, None, None, 0.005, False, 1.1, 1e-3, math.degrees(math.atan(1e-3)), 1e-3
    ),
}


def _step(model, cells: Tuple[int, int, int]) -> np.ndarray:
    """Return the cell size of a grid on the model box."""
    box = model.bounding_box
    return (np.asarray(box.maximum, dtype=float) - np.asarray(box.origin, dtype=float)) / cells


def cell_centres(model, cells: Tuple[int, int, int]) -> np.ndarray:
    """Return the cell centres of the model box, ``x`` slowest."""
    origin = np.asarray(model.bounding_box.origin, dtype=float)
    step = _step(model, cells)
    axes = [origin[a] + (np.arange(cells[a]) + 0.5) * step[a] for a in range(3)]
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)


def measured_features(model) -> Dict[str, object]:
    """Return the features to measure, by name."""
    skip = (FeatureType.UNCONFORMITY, FeatureType.ONLAPUNCONFORMITY)
    out: Dict[str, object] = {}
    for feature in model.features:
        if getattr(feature, "type", None) in skip:
            continue
        if isinstance(feature, StructuralFrame):
            for i in range(3):
                out[f"{feature.name}__{i}"] = feature[i]
        else:
            out[feature.name] = feature
    return out


def surface_levels(model, values: Dict[str, np.ndarray]) -> Dict[str, List[float]]:
    """Return the surface levels of each measured feature."""
    levels: Dict[str, List[float]] = {}
    column = getattr(model, "stratigraphic_column", None)
    groups = {g.name: g for g in column.get_groups()} if column is not None else {}
    fault_names = {f"{fault.name}__0" for fault in getattr(model, "faults", [])}
    for name, grid in values.items():
        finite = grid[np.isfinite(grid)]
        if name in groups:
            found = [
                float(x)
                for unit in groups[name].units
                for x in (unit.min(), unit.max())
                if np.isfinite(x)
            ]
        elif name in fault_names:
            found = [0.0]
        elif finite.size:
            found = [float(x) for x in np.quantile(finite, [0.25, 0.5, 0.75])]
        else:
            found = []
        levels[name] = found
    for feature in model.features:
        parent = getattr(feature, "parent", None)
        value = getattr(feature, "value", None)
        if (
            getattr(feature, "type", None)
            in (FeatureType.UNCONFORMITY, FeatureType.ONLAPUNCONFORMITY)
            and parent is not None
            and value is not None
            and parent.name in levels
        ):
            levels[parent.name].append(float(value))
    return {k: sorted(set(v)) for k, v in levels.items()}


def _surface_key(feature: str, level: float) -> str:
    """Return the key of a surface."""
    return f"{feature}@{float(level)!r}"


def _distance_array(feature, xyz: np.ndarray, level: float) -> np.ndarray:
    """Return the distance of points to a level of a feature (NaN: no distance)."""
    f = np.asarray(feature.evaluate_value(xyz), dtype=float)
    g = np.linalg.norm(np.asarray(feature.evaluate_gradient(xyz), dtype=float), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.abs(f - level) / g
    d = np.where(np.isfinite(f), d, np.nan)
    # A zero gradient is an infinite distance.
    return np.where(np.isfinite(f) & (g == 0), np.inf, d)


def _distance(feature, xyz: np.ndarray, level: float, other=None) -> float:
    """Return the largest distance of points to a level of a feature.

    A NaN gradient (a vertex on the fault extent edge, in both engines; spec 010 T019) has no
    distance: the vertex is dropped, like an off-level-set vertex in _surface. A vertex is
    dropped only if it is NaN in both engines (``other`` is the second engine's feature);
    NaN in one engine only, or NaN everywhere, is an infinite distance.
    """
    d = _distance_array(feature, xyz, level)
    nan = np.isnan(d)
    if other is not None:
        nan_b = np.isnan(_distance_array(other, xyz, level))
        d = np.where(nan ^ nan_b, np.inf, d)
        nan = nan & nan_b
    if nan.all():
        return float("inf")
    return float(np.max(np.where(nan, -np.inf, d)))


def _surface(feature, grid: np.ndarray, level: float, origin, step) -> Optional[np.ndarray]:
    """Return the filtered vertices of one surface, or ``None``."""
    finite = grid[np.isfinite(grid)]
    if not finite.size or not finite.min() <= level <= finite.max():
        return None
    filled = np.where(np.isnan(grid), level + 1e6 * (finite.max() - finite.min() + 1), grid)
    try:
        verts = marching_cubes(filled, level=level, spacing=tuple(step))[0]
    except (ValueError, RuntimeError):
        return None
    verts = verts + origin + 0.5 * step
    f = np.asarray(feature.evaluate_value(verts), dtype=float)
    g = np.linalg.norm(np.asarray(feature.evaluate_gradient(verts), dtype=float), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        keep = np.isfinite(f) & (np.abs(f - level) / g <= SURFACE_KEEP_CELL * step.min())
    verts = verts[keep]
    # Move each vertex onto the level set of A with Newton steps.
    for _ in range(3):
        if not len(verts):
            break
        f = np.asarray(feature.evaluate_value(verts), dtype=float)
        grad = np.asarray(feature.evaluate_gradient(verts), dtype=float)
        n2 = (grad**2).sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            moved = verts - ((f - level) / n2)[:, None] * grad
        good = np.isfinite(moved).all(axis=1) & (n2 > 0)
        verts = moved[good]
    # A Newton step can cross a fault displacement jump and land on a point that is not on
    # the level set (spec 010 T018: 47 units at the strati junction of an_fault_splay, y=400,
    # also between two bit-identical solves). Drop such vertices; no tolerance is changed.
    if len(verts):
        f = np.asarray(feature.evaluate_value(verts), dtype=float)
        g = np.linalg.norm(np.asarray(feature.evaluate_gradient(verts), dtype=float), axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            verts = verts[
                np.isfinite(f) & (np.abs(f - level) / g <= SURFACE_KEEP_CELL * step.min())
            ]
    if len(verts) > MAX_SURFACE_VERTICES:
        pick = np.random.default_rng(0).choice(len(verts), MAX_SURFACE_VERTICES, replace=False)
        verts = verts[np.sort(pick)]
    return verts if len(verts) else None


def _misfit(feature) -> Tuple[float, float]:
    """Return the RMS value misfit and the mean orientation misfit in degrees."""
    value_err: List[np.ndarray] = []
    angles: List[np.ndarray] = []
    # A feature can have no data. Then the misfit is NaN (plan D4).
    for item in feature.get_data() or []:
        xyz = np.asarray(item.locations, dtype=float)
        if len(xyz) == 0:
            continue
        grad = np.asarray(feature.evaluate_gradient(xyz), dtype=float)
        norm = np.linalg.norm(grad, axis=1)
        if hasattr(item, "values"):
            f = np.asarray(feature.evaluate_value(xyz), dtype=float)
            with np.errstate(divide="ignore", invalid="ignore"):
                err = np.abs(f - np.asarray(item.values, dtype=float)) / norm
            value_err.append(err[np.isfinite(err)])
        elif "tangent" not in str(getattr(item, "name", "")):
            vec = np.asarray(item.vectors, dtype=float)
            vn = np.linalg.norm(vec, axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                cos = np.einsum("ij,ij->i", grad, vec) / (norm * vn)
            ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
            angles.append(ang[np.isfinite(ang)])
    v = np.concatenate(value_err) if value_err else np.empty(0)
    a = np.concatenate(angles) if angles else np.empty(0)
    return (
        float(np.sqrt(np.mean(v**2))) if v.size else math.nan,
        float(np.mean(a)) if a.size else math.nan,
    )


def capture(model, levels: Optional[Dict[str, List[float]]] = None) -> CaseResult:
    """Measure a built model."""
    box = model.bounding_box
    origin = np.asarray(box.origin, dtype=float)
    step = _step(model, GRID_CELLS)
    xyz = cell_centres(model, GRID_CELLS)
    ids = np.asarray(model.evaluate_model(xyz)).astype(np.int32).reshape(GRID_CELLS)
    features = measured_features(model)
    values = {
        name: np.asarray(f.evaluate_value(xyz), dtype=float).reshape(GRID_CELLS)
        for name, f in features.items()
    }
    if levels is None:
        levels = surface_levels(model, values)
    surfaces: Dict[str, np.ndarray] = {}
    for name, feature in features.items():
        for level in levels.get(name, []):
            verts = _surface(feature, values[name], level, origin, step)
            if verts is not None:
                surfaces[_surface_key(name, level)] = verts
    disp_xyz = cell_centres(model, DISPLACEMENT_CELLS)
    return CaseResult(
        box_size=float(np.max(np.asarray(box.maximum, dtype=float) - origin)),
        ids=ids,
        nan={k: np.isnan(v) for k, v in values.items()},
        levels={k: list(v) for k, v in levels.items()},
        surfaces=surfaces,
        misfit={name: _misfit(f) for name, f in features.items()},
        displacement={
            fault.name: np.asarray(fault.evaluate_displacement(disp_xyz), dtype=float)
            for fault in getattr(model, "faults", [])
        },
    )


def _boundary_cells(arr: np.ndarray) -> np.ndarray:
    """Return a mask of cells that have a 6-neighbour with another value."""
    mask = np.zeros(arr.shape, dtype=bool)
    for axis in range(3):
        diff = np.diff(arr, axis=axis) != 0
        lo = [slice(None)] * 3
        hi = [slice(None)] * 3
        lo[axis], hi[axis] = slice(None, -1), slice(1, None)
        mask[tuple(lo)] |= diff
        mask[tuple(hi)] |= diff
    return mask


def _status(difference: float, tolerance: float) -> str:
    """Return ``pass`` if the difference is within the tolerance."""
    return "pass" if difference <= tolerance else "fail"


def compare_results(
    case_id: str,
    tier: str,
    a: CaseResult,
    b: CaseResult,
    model_a,
    model_b,
    required: bool = False,
) -> List[Record]:
    """Compare two captured results and return the records."""
    tol = TIERS[tier]
    s = a.box_size
    same = tol.misfit_factor is None
    records: List[Record] = []

    def add(measure, feature, va, vb, diff, tolerance, reason=None) -> None:
        status = _status(diff, tolerance) if reason is None else "fail"
        records.append(
            Record(
                case_id, tier, measure, feature, va, vb, diff, tolerance, status, reason, required
            )
        )

    def missing(measure: str, feature: str) -> None:
        add(measure, feature, None, None, None, None, "missing in engine B")

    # model ids (OP5)
    differ = a.ids != b.ids
    if tol.excuse_id_boundaries:
        differ &= ~_boundary_cells(a.ids)
    agreement = 1.0 - float(differ.sum()) / differ.size
    add("model_id_agreement", None, None, agreement, 1.0 - agreement, tol.id_disagreement)

    # surface distance
    for key, verts in a.surfaces.items():
        name, _, text = key.rpartition("@")
        level = float(text)
        feats_b = measured_features(model_b)
        if name not in feats_b:
            missing("surface_distance", key)
            continue
        feats_a = measured_features(model_a) if model_a is not None else {}
        dist = _distance(feats_b[name], verts, level, feats_a.get(name))
        if name in feats_a and key in b.surfaces:
            dist = max(dist, _distance(feats_a[name], b.surfaces[key], level, feats_b[name]))
        add("surface_distance", key, None, None, dist, tol.position_rel * s)

    # misfits
    for name, (va, oa) in a.misfit.items():
        if name not in b.misfit:
            missing("value_misfit", name)
            continue
        vb, ob = b.misfit[name]
        for measure, x, y, floor, same_tol in (
            ("value_misfit", va, vb, tol.misfit_floor_rel * s, tol.misfit_floor_rel * s),
            ("orientation_misfit", oa, ob, tol.orientation_floor_deg, tol.orientation_floor_deg),
        ):
            if math.isnan(x) and math.isnan(y):
                continue
            if same:
                add(
                    measure, name, x, y, abs(y - x) if not math.isnan(y - x) else math.inf, same_tol
                )
            else:
                ref = 0.0 if math.isnan(x) else x
                add(measure, name, x, y, y, max(tol.misfit_factor * ref, floor))

    # fault displacement
    for name, da in a.displacement.items():
        if name not in b.displacement:
            missing("fault_displacement", name)
            continue
        diff = float(np.max(np.abs(da - b.displacement[name]))) if da.size else 0.0
        add("fault_displacement", name, None, None, diff, tol.displacement_rel * s)

    # NaN points (OP5)
    for name, na in a.nan.items():
        if name not in b.nan:
            missing("nan_points", name)
            continue
        count = (na != b.nan[name]) & ~_boundary_cells(na)
        add("nan_points", name, None, None, float(count.sum()), 0.0)

    # values and gradients, live engines only
    if model_a is not None and tol.value_rel is not None:
        xyz = cell_centres(model_a, VALUE_CELLS)
        feats_a, feats_b = measured_features(model_a), measured_features(model_b)
        for name in a.nan:
            if name not in feats_b or name not in feats_a:
                continue
            fa, fb = feats_a[name], feats_b[name]
            va_, vb_ = fa.evaluate_value(xyz), fb.evaluate_value(xyz)
            dv = np.abs(va_ - vb_)
            dv = np.where(
                np.isfinite(va_) & ~np.isfinite(vb_), np.inf, dv
            )  # NaN in B only is a failure
            add(
                "value",
                name,
                None,
                None,
                float(np.nanmax(dv)) if np.isfinite(dv).any() else 0.0,
                tol.value_rel * s,
            )
            ga = np.asarray(fa.evaluate_gradient(xyz), dtype=float)
            gb = np.asarray(fb.evaluate_gradient(xyz), dtype=float)
            na = np.linalg.norm(ga, axis=1)
            ok = na > 0
            rel = np.linalg.norm(ga - gb, axis=1)[ok] / na[ok]
            rel = np.where(np.isfinite(ga[ok]).all(axis=1) & ~np.isfinite(rel), np.inf, rel)
            add(
                "gradient",
                name,
                None,
                None,
                float(np.nanmax(rel)) if np.isfinite(rel).any() else 0.0,
                tol.gradient_rel,
            )
    return records
