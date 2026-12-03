# Implementation plan: Native model core, stage 1: evaluate a built model

**Feature**: `009-native-model-evaluation`
**Date**: 2026-12-02
**Spec**: [spec.md](spec.md)

<!-- A plan says HOW. Write in ASD-STE100 Simplified Technical English. -->

## Start condition

This spec starts after pull request 431 (spec 007, package
`loop-model-core`) is merged into `master`, and after specs 012 and 008
are merged (order 012, 008, 009, 010, 011). The planner read the code of
pull request 431 from a read-only checkout. Each file path below that is in
`packages/loop_model_core/` or that names `_native_faults.py` is the path
after that merge. The first task (T001) stops if the merge is not done.

## Open points

Each open point has a default. The tasks use the default. No open point
blocks a task. The maintainer can change a default before the task starts.

| Id | Question | Default (used by the tasks) | Tasks that use it |
|---|---|---|---|
| OP1 | Extend the package `loop-model-core` or make a new package? | Extend `loop-model-core` (new Rust module `model`, new Python class `NativeModel`). The package name says "model core", its wheel workflow `.github/workflows/model-core-wheels.yml` already builds the 5 platforms of FR-010, and PyPI publish (`pypi.yml`) and release-please already know it. A new package adds a second wheel matrix for no gain. | T003, T004, T005, T015 |
| OP2 | The switch (FR-008). | As spec 007: setting `LoopStructuralConfig.native_model: bool \| None = None` and environment variable `LOOPSTRUCTURAL_NATIVE_MODEL` (`0`, `false`, `off`, `no` turn it off). The setting has priority. The native model is used only if the 007 switch (`native_faults`) is also on, because both use the same package. A private model attribute `GeologicalModel._native_model_enabled: bool \| None = None` overrides both for one model; only the spec 008 engines (D10) use it. | T006, T010 |
| OP3 | FR-012 says which parts a change makes stale. In this stage the build stays in Python. When does Python apply the rule? | `GeologicalModel.update()` applies it (D5 `mark_stale`) before it builds. An evaluation with no `update()` call keeps the present behaviour (the builders that are stale are built; the dependents of a changed fault are not marked stale). The native path and the Python path give the same result in both cases. The native state never goes out of date: each evaluation compares revisions (D4). | T008, T012 |
| OP4 | A change that no revision can see: a write into the solved node array (`interpolator.c[i] = x`). C-007 asks for a correct result or an error. | When the native model copies a node array, it sets `array.flags.writeable = False`. A later write raises the NumPy `ValueError` "assignment destination is read-only". The library assigns a new array for each solve (`self.c = ...`, `_discrete_interpolator.py` lines 82, 317, 1323, 1465, 1586), so library code does not write into a copied array. T002 checks this with `git grep`. | T002, T009 |
| OP5 | SC-005 asks for the same-field tier against a model that is built from the start. A rebuild starts the iterative solver from the previous solution (`x0_seed`, `_discrete_interpolator.py` line 1044), so the two fields differ by the solver tolerance, not by `1e-8 x box`. Spec gap. | The change tests (D11) set `solver="lu"` (a direct solve does not use the start value) on every feature of both models. With `lu` the two fields agree to round-off. | T012 |
| OP6 | SC-006: "started together with a barrier" does not fix which thread runs first. "The old-state result" then cannot be the only correct result. | Test 1 (100 runs, barrier): the result of the evaluating thread is equal (same-field tier) to the old-state result or to the new-state result, never to a mix. Test 2 (deterministic): a hook holds the evaluation after it reads the snapshot; the other thread changes the model; the result is the old-state result. | T013 |
| OP7 | C-003: the per-call path of spec 007 (`chain_for`, `field_for`) is still used by the build (spec 010 removes it), by `FaultSegment` methods (`evaluate_value`, `evaluate_displacement`, frame values), by block evaluation and by features with no model. | Keep it in this stage. Replace its per-call validity check with the revision epoch (D6): if no revision changed since the cached copy was made, the cache is used with no new spec. The token check of 007 stays as the second check when the epoch changed. | T007 |
| OP8 | The revision counter must be visible to `loop_interpolation` (the interpolators bump it) and to `LoopStructural`. `loop_interpolation` must not import `LoopStructural`. | A private module `loop_common/_revision_counter.py` in `loop-common`, which both packages already depend on. | T002 |
| OP9 | SC-004 needs the QGIS-plugin job to pass against the plugin version that is released with this change. The plugin is in a separate repository. | T016 records each internal change in `COMPAT.md` and runs `.github/workflows/qgis-compat.yml` against the present plugin release. If the job fails, the task stops and reports the failing plugin calls; the maintainer changes the plugin. | T016 |
| OP10 | The stratigraphic column has many mutators (`StratigraphicColumn`, `StratigraphicUnit` setters, `update_order`, `update_from_dict`). Revisions in each of them are easy to miss. | `evaluate_model` and `evaluate_model_gradient` read the groups and units from `get_groups()` (as the present code does on each call; a few groups, microseconds) and compare this small tuple with the copy of the native model. This makes again only the column, not the features or the faults (FR-003 allows it). | T010 |

## Answers

- 2026-12-03, T018 (maintainer): add `LoopStructural/modelling/features/builders/_geological_feature_builder.py` to the Files of T018. A rebuild after `set_not_up_to_date` must add the changed data again: reset `data_added` when the builder is set not up to date, and when new data is added. If a gap to a fresh build remains (cg warm start), stop and report it. Do not change a tolerance.
- 2026-12-03, T015 (maintainer): the same-field comparison of 5 cases fails in the surface_distance measure of spec 008 (3-step Newton projection does not converge on faulted levels; python-vs-python fails too; native values, gradients, NaN patterns and ids are bit-identical to Python). Keep `ex_advanced_1_map_with_faults`, `ex_basic_7_fault_parameters_b`, `ex_basic_7_fault_parameters_d`, `ex_fault_1_faulted_intrusion` and `ex_fold_1_folded_foliation` out of `tests/model_golden/stages/009.yaml`. Record them as a known limit of the 008 measure (T023 measurements.md, T024 ROADMAP). Add a direct value, gradient and id test for them in `test_golden_009.py`. No tolerance and no 008 code changes.

## Summary

Add a native model to the Rust package `loop-model-core` (spec 007). The
native model is one immutable snapshot that holds the bounding box, the
fault chain of all supported faults, the supported features with their
fields, restore orders and regions, and the stratigraphic groups. It
evaluates feature values, feature gradients, model ids and model gradients
with per-point pure functions, mapped with rayon. Python feeds it from the
built Python objects; the Python build does not change.

Each Python object that can change the result of an evaluation gets a
revision number from one process-wide counter. Each change sets a new
number. The model keeps the native snapshot and the revision of each
native entry. An evaluation reads one integer (the counter) to find that
nothing changed. If the counter moved, the evaluation compares the
revisions of the entries that the feature uses, and makes again only the
entries whose revision changed. A new snapshot replaces the old one in one
assignment, so an evaluation that runs in another thread keeps its own
snapshot. `GeologicalModel.update()` applies the stale rules of FR-012.

## Technical context

- Spec 007 (pull request 431) gives the crate
  `packages/loop_model_core/` (crate `loop-model-core`, lib
  `loop_model_core`, features `python` and `parallel`, PyO3 0.29, abi3-py39,
  edition 2024). Types in `src/fault/`: `FaultChain { faults: Vec<Fault>,
  block: BlockSettings }`, `Fault { frame: [GridField; 3], cutters,
  regions: [Vec<Region>; 3], profile, displacement, steps }`, `GridField`,
  `Region::{Sign, Unconformity}`, `Side`, `Extension`. Functions:
  `FaultChain::restore(order, p, reverse, sides, restored)`,
  `FaultChain::frame_value`, `Region::contains(chain, p, sides, restored)`,
  `GridField::value(p)`, `GridField::gradient(p)`,
  `gradient::feature_gradient_threads(chain, field, points, order, sides,
  restored, jumping, scale, threads)`, `pool::pool(threads)`. Python
  module: `FaultChain(spec)`, `GridField(spec)`, `FAULT_KERNEL_VERSION = 1`,
  frozen classes, `guarded()` releases the GIL and turns a panic into
  `RuntimeError`.
- `LoopStructural/modelling/features/_native_faults.py` (007):
  `native_enabled()`, `native_threads()`, `_Unsupported`, `_grid(member,
  refs, grids)`, `_part(function)`, `_Build` (fault list and index),
  `_region(region, build)`, `_fault_spec(fault, build)`, `_freeze`,
  `chain_for(feature)`, `_native_inputs(...)`, `field_for(feature)`,
  `restore(...)`. `chain_for` and `field_for` make the spec and a `_freeze`
  token again on each call: about 30 ms for each call on the oldest feature
  of the 94-fault model.
- Call sites of the 007 path: `GeologicalFeature.evaluate_value` and
  `evaluate_gradient` (`_geological_feature.py`),
  `BaseFeature._apply_faults` (`_base_geological_feature.py`),
  `_evaluation._restore_direct`.
- `GeologicalModel.evaluate_model` loops over
  `reversed(stratigraphic_column.get_groups())`, calls
  `feature.evaluate_value(xyz)` and sets `u.id` where
  `u.min() < v < u.max()`; the start id is `-1`.
  `evaluate_model_gradient` keeps the rows of each group that have no NaN.
  `evaluate_feature_value` and `evaluate_feature_gradient` call the
  feature methods. `update()` calls `f.builder.up_to_date()` for each
  feature. The model has no `__getstate__`; `to_file` and `from_file` use
  `ModelSerializer` (dill).
- Staleness today: `BaseBuilder._up_to_date` (plain attribute, set to
  `False` in many places, set to `True` at the end of
  `GeologicalFeatureBuilder.build`), `DiscreteInterpolator.up_to_date`
  (property), `set_not_up_to_date(caller)`. `FaultSegment.displacement`,
  `steps`, `fault_offset` are plain attributes; `faultfunction` is a
  property. `BaseFeature.regions` is a plain list; `add_region` appends.
  `CubicFunction` sets `up_to_date = False` when a constraint is added.
  `BoundingBox` (`loop_common/geometry/_bounding_box.py`) has setters for
  `origin`, `maximum`, `nelements` and `set_local_transform`.
- Spec 008 gives `tests/model_golden/` (Handover of its plan):
  `Engine(name, build)`, `register_engine`, `recipe_engine`,
  `compare_engines(a, b, tier=..., stage=...)`, tiers `same-field` and
  `re-solve`, stage files `tests/model_golden/stages/<stage>.yaml`, tags,
  markers `golden_slow`. For FR-013: `exclude_tags: [fold, p1, p2]` (a
  recipe cannot hold a Python-function feature or an intrusion, spec 012
  FR-013).
- Spec 012 gives recipes and the solved-field file. In this stage the
  native model is fed from the Python objects, not from a recipe. Spec 010
  feeds it from the recipe.
- `benchmarks/fault_evaluation/many_faults.py` (007) has `build()` and
  `points(count)` for the 94-fault model.
- New names are free (`grep -rnw` in `LoopStructural`, `packages`,
  `tests`, on this branch and on pull request 431): `NativeModel`,
  `_native_model`, `native_model`, `LOOPSTRUCTURAL_NATIVE_MODEL`,
  `NATIVE_MODEL_VERSION`, `NativeModelStaleError`, `_RevisionList`,
  `mark_stale`, `_revision_counter`, `bump_revision`, `current_epoch`. The
  attribute name `_revision` is used only in
  `packages/loop_link/src/loop_link/viewer.py` (a dict `_revisions`, other
  class) and as a function in `tests/fault_evaluation/regenerate.py`; the
  new attribute is on other classes.
- The spec has no `arch-impact` block, so the planner read the
  dependencies from the spec text (specs 007 and 008).

## Constitution check

| Rule | Result | How the plan agrees |
|---|---|---|
| Merge gate: `pytest` and `ruff check LoopStructural packages` pass | Pass | Each task has a test command. T016 runs both gates, with the native model on and off. |
| Numpy-style docstrings (`D`) and type hints (`ANN`) | Pass | Each new Python function has a numpy docstring and type hints. Rust items have doc comments, as in 007. |
| Lint target py39 | Pass | `from __future__ import annotations` in new modules; `typing.Optional`, `Dict` at run time. The wheel is abi3-py39. |
| `ROADMAP.md` is the architecture reference | Pass | T016 records Stage 5 step 1 (this spec) and C-006 (ships in 1.x, on by default when installed). |
| Stages ship independently testable and reversible | Pass | The switch (OP2) turns the native model off. The Python path stays (C-003). |
| Public `GeologicalModel` API is a hard boundary | Pass | No public type, method or attribute changes (FR-005). `regions` stays a `list` (a subclass). Internal changes have `COMPAT.md` entries (T016). |
| QGIS plugin stays separate | Pass | Not changed here. OP9. |
| Specs live in `specs/NNN-name/` | Pass | This file. |
| Release-please per-package paths | Pass | No new package (OP1). `loop-model-core` is already in `.release-please-config.json`. |
| Principle VII (no feature that the spec does not need) | Pass | No native build, no recipe input, no native block evaluation, no native fold, no native `FaultSegment` methods. |

## Design

### D1. Rust: native model types (`src/model/mod.rs`)

Change in the 007 type (one line): `FaultChain.faults` becomes
`Vec<Arc<Fault>>` (`std::sync::Arc`). Code that reads `self.faults[i]`
does not change (deref). The three places that make a chain change:
`python.rs` `parse_chain` (`Arc::new` on each parsed fault),
`tests/fault_restore.rs` and `tests/fault_gradient.rs` (their `chain()`
helpers). So a new snapshot shares each fault that did not change.

```rust
// src/lib.rs
pub mod fault;
pub mod model;

// src/model/mod.rs
pub mod eval;

/// One snapshot of a model. It is read only after it is made.
#[derive(Debug, Clone)]
pub struct Model {
    /// All supported faults of the model; a fault index is its index here.
    pub chain: FaultChain,
    /// One entry for each model feature index; None: not supported (Python evaluates it).
    pub features: Vec<Option<Arc<Feature>>>,
    /// Stratigraphic groups in the order of evaluation (`reversed(get_groups())`).
    pub groups: Arc<Vec<Group>>,
    /// The bounding box of the model, world coordinates.
    pub bounds: Bounds,
}

/// A feature with a field on a structured grid.
#[derive(Debug, Clone)]
pub struct Feature {
    /// The name, for error messages only.
    pub name: String,
    /// The solved field.
    pub field: GridField,
    /// The faults that act on the feature, in restore order (youngest first).
    pub order: Vec<usize>,
    /// The feature has a value only where all regions contain the point.
    pub regions: Vec<Region>,
}

#[derive(Debug, Clone)]
pub struct Group {
    /// Feature index, or None if the model has no feature with the group name.
    pub feature: Option<usize>,
    pub units: Vec<Unit>,
}

#[derive(Debug, Clone, Copy)]
pub struct Unit { pub min: f64, pub max: f64, pub id: i64 }

#[derive(Debug, Clone, Copy)]
pub struct Bounds { pub origin: [f64; 3], pub maximum: [f64; 3] }

/// Below this count of points the batch functions do not use the thread pool.
pub const PAR_MIN_POINTS: usize = 512;
```

Relations (FR-001): "faults that act on a feature" is `Feature.order`;
"faults that cut a fault" is `Fault.cutters` (007). The unconformity of a
feature is a `Region::Unconformity` in `Feature.regions`.

### D2. Rust: evaluation (`src/model/eval.rs`)

Per-point pure functions, then batch functions. `sides` is `Side::Free`
for each fault and `restored` is `false` for each fault (no block, no
restored-through: the public calls). Make the two vectors once for each
batch.

```rust
impl Model {
    /// Value of feature `f` at `p`: NaN outside its regions.
    pub fn feature_value(&self, f: &Feature, p: [f64; 3], sides: &[Side], restored: &[bool]) -> f64;
    pub fn feature_values(&self, feature: usize, points: &[[f64; 3]], threads: usize) -> Result<Vec<f64>, String>;
    /// Gradients and the count of points that straddle a fault (as 007).
    pub fn feature_gradients(&self, feature: usize, points: &[[f64; 3]], scale: f64, threads: usize)
        -> Result<(Vec<[f64; 3]>, usize), String>;
    /// Unit id of each point, -1 if none.
    pub fn model_ids(&self, points: &[[f64; 3]], threads: usize) -> Result<Vec<i64>, String>;
    pub fn model_gradients(&self, points: &[[f64; 3]], scale: f64, threads: usize)
        -> Result<Vec<[f64; 3]>, String>;
}
```

Rules (the same as the present Python code):

- `feature_value`: if a region of `f.regions` does not contain `p`
  (`Region::contains(&self.chain, p, sides, restored)`), return NaN. Else
  `q = self.chain.restore(&f.order, p, false, sides, restored)` and return
  `f.field.value(q)`. The regions read the unrestored point (as
  `_calculate_mask`).
- `feature_values`: an index that is out of range or a `None` entry gives
  `Err` with the index (the Python glue never sends one). Map
  `feature_value` over the points; with the feature `parallel` and
  `points.len() >= PAR_MIN_POINTS`, use `pool::pool(threads).install` and
  `par_iter`; else a serial loop.
- `feature_gradients`: mask as above. If `f.order` is empty: the gradient
  is `f.field.gradient(p)` where the mask is true, NaN elsewhere, count 0.
  Else `jumping[i] = f.order.contains(&i)` for each chain fault, and call
  `gradient::feature_gradient_threads(&self.chain, &f.field, points,
  &f.order, sides, restored, &jumping, scale, threads)`; rows outside the
  mask become NaN (as `GeologicalFeature.evaluate_gradient` with 007).
- `model_ids`: start with `-1`. For each group in order: a group with
  `feature: None` is skipped (Python logs the error, as today). `v =
  feature_values(g.feature)`; for each unit, set `u.id` where
  `u.min < v < u.max` (NaN gives false). A later group overwrites.
- `model_gradients`: start with `0.0`. For each group with a feature, call
  `feature_gradients(..., scale, ...)` and copy the rows that have no NaN.

### D3. Rust: Python class `NativeModel` (`src/python.rs`)

```python
loop_model_core.NATIVE_MODEL_VERSION == 1      # FAULT_KERNEL_VERSION stays 1

class NativeModel:                               # frozen
    def __init__(self, spec: dict) -> None: ...  # ValueError for a bad spec
    def updated(self, changes: dict) -> "NativeModel": ...  # new snapshot; self does not change
    fault_count: int                             # getter
    feature_count: int                           # getter
    def feature_values(self, feature: int, points: np.ndarray, threads: int) -> np.ndarray: ...       # (N,)
    def feature_gradients(self, feature: int, points: np.ndarray, scale: float, threads: int
                          ) -> tuple[np.ndarray, int]: ...                                         # (N, 3), count
    def model_ids(self, points: np.ndarray, threads: int) -> np.ndarray: ...                      # (N,) int64
    def model_gradients(self, points: np.ndarray, scale: float, threads: int) -> np.ndarray: ...  # (N, 3)
```

Spec dict (closed keys, as 007; `version` must be 1):

```json
{
  "version": 1,
  "block": {"side_epsilon": 1e-9, "extension": "smooth", "exact": 1.0, "limit": 2.0, "step": 0.1},
  "bounds": {"origin": [0, 0, 0], "maximum": [1000, 1000, 500]},
  "faults": [ "<fault dict of 007, unchanged; indices are model fault indices>" ],
  "features": [
    {"name": "strati", "field": "<grid dict of 007>", "faults": [3, 0, 1], "regions": ["<region dict of 007>"]},
    null
  ],
  "groups": [ {"feature": 0, "units": [[0.0, 100.0, 1], [100.0, 200.0, 2]]}, {"feature": null, "units": []} ]
}
```

`updated(changes)`: closed keys, all optional:
`{"faults": {int: fault dict}, "features": {int: feature dict | None},
"groups": [...], "bounds": {...}}`. An index is either an existing index
(replace) or the next free index (append; append in increasing order).
Each fault index in the new dicts and in the kept features and faults must
be below the new `fault_count`, else `ValueError`. Kept entries share their
`Arc` (no copy of grid values). The parse functions of 007
(`parse_grid`, `parse_fault`, `parse_region`) are used again; the
feature dict parser is new (`parse_feature`, keys `name`, `field`,
`faults`, `regions`). The methods use `read_points` and `guarded` of 007
(no GIL during the work). `Err(String)` from D2 becomes `ValueError`.

### D4. Python: revisions (`loop_common/_revision_counter.py`, `_change_tracking.py`)

`packages/loop_common/src/loop_common/_revision_counter.py`:

```python
_counter = itertools.count(1)
_epoch: int = 0

def bump_revision() -> int:
    """Return a new revision number (larger than all earlier numbers) and make it the epoch."""
def current_epoch() -> int:
    """Return the last revision number that was given. 0 if none."""
```

`next(_counter)` is atomic under the GIL. A revision is an `int` attribute
`_revision` on an object (class default `0`, so an object of an older
pickle has `0`).

Bump points (each sets `obj._revision = bump_revision()`):

| Object | Where | Change |
|---|---|---|
| `BaseFeature` | new `__setattr__`: bump when `name in type(self)._TRACKED_ATTRIBUTES` | `BaseFeature`: `name`, `regions`, `_faults`, `faults_enabled`, `builder`; `FaultSegment` adds `displacement`, `steps`, `_faultfunction`, `fault_offset`, `splay`, `abut`; `UnconformityFeature` adds `value`, `sign`, `parent`; `StructuralFrame` adds `features` |
| `BaseFeature.regions`, `BaseFeature._faults` | `__setattr__` wraps a list value in `_RevisionList(values, owner=self)` | `append`, `extend`, `insert`, `remove`, `pop`, `clear`, `__setitem__`, `__delitem__`, `__iadd__`, `sort`, `reverse` bump the owner |
| `BaseFeature.__setstate__` | new | wrap `regions` and `_faults` of an older pickle |
| `BaseBuilder._up_to_date` | becomes a property on `BaseBuilder` (storage `_up_to_date_flag`) | bump when the new value is `False`, or when it goes from `False` to `True` (a new build result). Subclass assignments `self._up_to_date = ...` go through the property with no change |
| `DiscreteInterpolator.up_to_date` | existing setter | bump when the value is `False` |
| `DiscreteInterpolator.c` | becomes a property (storage `_c`) | bump on each assignment |
| `FaultProfileFunction`, `FaultDisplacement` | new `__setattr__` | bump for each name except `up_to_date`, `w` and `_revision` (`solve()` writes derived values only) |
| `BoundingBox` | setters of `origin`, `maximum`, `nelements`; `set_local_transform` | bump |

`LoopStructural/modelling/core/_change_tracking.py`:

```python
class _RevisionList(list):
    """A list that bumps the revision of its owner on each change."""
    def __init__(self, values: Iterable = (), owner: object = None) -> None: ...

def revision_of(objects: Iterable[object]) -> int:
    """Return max(getattr(o, "_revision", 0)) over the objects that are not None; 0 if none."""

def feature_objects(feature: BaseFeature) -> tuple:
    """feature, feature.builder, the interpolator, each region, and for each region
    that is a feature its builder and interpolator."""

def fault_objects(fault: FaultSegment) -> tuple:
    """fault, fault.builder, fault.faultfunction and its profile parts (gx, gy, gz,
    the positive and negative parts of a Composite), and feature_objects() of each
    of the 3 frame members."""

def source_objects(model) -> list[tuple[object, tuple]]:
    """Each fault of model.faults with fault_objects(), and each fold frame
    (builder.fold.foldframe of a feature whose builder has `fold`) with
    feature_objects() of its 3 members."""

def mark_stale(model) -> None: ...      # D5
def record_sources(model) -> None: ...  # D5
```

The revision of a native entry is `revision_of(feature_objects(f))` or
`revision_of(fault_objects(f))`. The counter is monotonic, so any bump on
any object of the entry gives a larger maximum.

### D5. Python: stale rules in `update()` (FR-012, OP3)

`GeologicalModel` gets private attributes (set in `__init__` and in
`__setstate__`): `_native = None` (D6 state), `_native_lock =
threading.RLock()`, `_source_revisions: dict[int, int] = {}` (key
`id(source)`), `_box_revision: tuple[int, int] | None = None`
(`(id(bounding_box), bounding_box._revision)`), and
`_native_model_enabled: bool | None = None` (OP2).

`GeologicalModel.update()`: under `self._native_lock`: `mark_stale(self)`,
then the present loop, then `record_sources(self)`.

`mark_stale(model)`:

1. If `_box_revision` is not `None` and differs from the present box
   `(id, _revision)`: call `f.builder.set_not_up_to_date(model)` for each
   feature with a builder, and set `model._native = None`. Return.
2. For each `(source, objects)` of `source_objects(model)` with a recorded
   revision that differs from `revision_of(objects)`: the source changed.
   A source with no record is not changed (first build).
3. For each changed source, mark stale, with a work list:
   - each feature `g` of `model.features` whose `builder.faults` holds the
     source (identity), and for a fault `g`, also each member whose
     `faults` holds it: `g.builder.set_not_up_to_date(source)`; if `g` is a
     fault or a fold frame, add it to the work list (the same rule again);
   - for a fold frame: each feature whose `builder.fold.foldframe` is the
     source.
   A set of `id` stops a cycle.
4. A change of an unconformity (its `value`, `sign` or the field of its
   parent) is not a source. It changes only the regions of the features
   below it; the revisions of their native entries see it (D6). No field is
   solved again.

`record_sources(model)`: store `revision_of(objects)` for each source and
the box revision. It runs after the build, so the build results are in the
record.

### D6. Python: native glue (`LoopStructural/modelling/core/_native_model.py`)

```python
REQUIRED_NATIVE_MODEL_VERSION: int = 1

class NativeModelStaleError(LoopException):
    """The model changed during each of 3 tries to copy it. The text names the entries."""

def native_model_enabled(model: GeologicalModel | None) -> bool: ...
def feature_value(feature: GeologicalFeature, points: np.ndarray) -> np.ndarray | None: ...
def feature_gradient(feature: GeologicalFeature, points: np.ndarray, scale: float) -> np.ndarray | None: ...
def model_ids(model: GeologicalModel, points: np.ndarray) -> np.ndarray | None: ...
def model_gradient(model: GeologicalModel, points: np.ndarray) -> np.ndarray | None: ...
```

`None` means "use the Python path". `LoopException` is the existing base
exception in `loop_common/utils.py` (imported as in
`LoopStructural/utils/__init__.py`, which exports `LoopValueError`).

`native_model_enabled(model)`: `False` if `model` is `None`. Else
`model._native_model_enabled` if it is not `None`. Else
`LoopStructuralConfig.native_model`, or if that is `None` the
environment variable (OP2). Then `_native_faults.native_enabled()` must be
`True` and `loop_model_core.NATIVE_MODEL_VERSION` must equal
`REQUIRED_NATIVE_MODEL_VERSION` (else one warning per session, as 007).

State (immutable; a sync makes a new one):

```python
@dataclass(frozen=True)
class _Entry:
    obj: object                     # strong reference, so that id() stays valid
    index: Optional[int]            # native index; None: not supported
    revision: int                   # revision_of(...) at copy time
    reason: Optional[str]           # why not supported
    closure: Tuple[int, ...]        # features: the fault indices that the entry uses

@dataclass(frozen=True)
class _State:
    native: object                  # loop_model_core.NativeModel
    epoch: int                      # current_epoch() when the state was checked
    features: Mapping[int, _Entry]  # key id(feature)
    faults: Mapping[int, _Entry]    # key id(fault)
    fault_list: Tuple[object, ...]  # model fault index -> FaultSegment
    groups: Tuple                   # the column tuple of OP10
```

Fast path of `feature_value(feature, points)` (FR-003; the only work for
each call when nothing changed):

```python
model = feature.model
if not native_model_enabled(model): return None
state = model._native                          # one read: the snapshot
if state is None or state.epoch != current_epoch() or id(feature) not in state.features:
    state = _sync(model, [feature])            # slow path
entry = state.features[id(feature)]
if entry.index is None: return None
return state.native.feature_values(entry.index, np.ascontiguousarray(points, dtype=float), native_threads())
```

`_sync(model, features)` (slow path, under `model._native_lock`; at most 3
tries):

1. For each feature: `feature.builder.up_to_date()` if it has a builder,
   and the same for the builder of each region that is a feature (the
   present evaluation also builds stale builders).
2. `before`: the revision of each object of the closure: the features, the
   region features, and `with_cutters(...)` of the faults of the features
   and of their regions (007 `_fault_block.with_cutters`).
3. For each fault of the closure whose entry is missing or has another
   revision: make its 007 fault dict with `_fault_spec(fault, build)`, where
   `build` is a `_Build` whose `index` holds the model fault indices of
   `state.fault_list` (a new fault gets the next index). For each feature
   whose entry is missing or has another revision: make its feature dict
   (`_feature_spec`, below). A part that raises `_Unsupported`,
   `TypeError`, `ValueError`, `IndexError`, `KeyError` or
   `AttributeError` gives an entry with `index=None` and the reason
   (FR-004). A feature that uses a fault with `index=None` also gets
   `index=None` (FR-004: dependents).
4. `after`: the revisions again. If `after != before`, try again (another
   thread changed the model during the copy). After the third try, raise
   `NativeModelStaleError` with the names of the changed entries.
5. `native = NativeModel(spec)` if `model._native` is `None`, else
   `state.native.updated(changes)`. Set each copied node array read-only
   (OP4). Assign `model._native = _State(..., epoch=e)` where `e` is
   `current_epoch()` read in step 2. When nothing changed, only `epoch` is
   new (no native call).

`_feature_spec(feature, build)`: the feature must pass the 007 checks of
`field_for` (`evaluate_value` and `evaluate_gradient` not overridden, a
`DiscreteInterpolator` on a `StructuredGrid` with uniform lookup, through
`_grid`). Dict: `name`, `field` (`_grid(feature, ...)`), `faults` (the
model indices of `restore_order(feature.faults, owner=feature)`; empty if
`faults_enabled` is false), `regions` (`_region(r, build)` for each
region; a region of another kind is `_Unsupported`). The cutter check of
`_native_inputs` (each cutter is restored before its fault) is done here
once; a failure is `_Unsupported("restore order")`.

`model_ids(model, points)`: `groups` = tuple of
`(feature index or None, ((u.min(), u.max(), u.id), ...))` for
`reversed(model.stratigraphic_column.get_groups())` (OP10). Sync all group
features (one `_sync` call). If a group feature has `index=None`, return
`None` (the Python loop then routes each feature on its own, FR-007). If
`groups` differs from `state.groups`, `updated({"groups": ...})`. Return
`native.model_ids(points, threads)`. A group with no feature logs
`f"Model does not contain {g.name}"` as today. `model_gradient` is the
same, with `scale = np.min(model.bounding_box.step_vector) / 10`.

Pickle (FR-011): `GeologicalModel.__getstate__` returns `__dict__`
without `_native`, `_native_lock`, `_source_revisions` and
`_box_revision`. `__setstate__` sets them to `None`, a new `RLock`, `{}`
and `None`. Thus the first evaluation after a load makes the native state
again from the loaded Python objects. A model of an older version has no
such keys; `__setstate__` adds them.

Thread safety (FR-009): the native call uses the snapshot that it read in
one statement; a sync makes a new snapshot and does not change the old one.
`update()` and `_sync` take the same lock, so a change through `update()`
waits for a running copy. A change through a setter during a copy is found
by step 4.

### D7. Python: routing (FR-002, FR-005, FR-007)

`GeologicalFeature.evaluate_value`: after the shape check and before
`builder.up_to_date()`:

```python
if block is None and not restored_through and not ignore_regions and fillnan is None:
    native = _native_model.feature_value(self, pos)
    if native is not None:
        return native
```

`GeologicalFeature.evaluate_gradient`: the same condition (no
`fillnan`), after `element_scale_parameter` is resolved:
`_native_model.feature_gradient(self, pos, element_scale_parameter)`; log
the same warning as today if the count of straddling points is above 0.

`GeologicalModel.evaluate_model`: after the `stratigraphic_column is None`
check: `ids = _native_model.model_ids(self, xyz)`; if not `None`, return
`ids.astype(int)`. Else the present loop (each feature still goes native
if it can). `evaluate_model_gradient`: the same with `model_gradient`.
`evaluate_feature_value` and `evaluate_feature_gradient` call the feature
methods; no change.

`fillnan`, `block`, `restored_through`, `ignore_regions`, `FaultSegment`
methods and features with no model use the 007 path (OP7).

### D8. Python: 007 path with the epoch (OP7)

In `_native_faults.chain_for` and `field_for`: the cache tuple gets the
epoch as its first item: `(epoch, token, refs, chain, faults, specs)` and
`(epoch, token, refs, field)`. At the start: `e = current_epoch()`; if the
cache exists and its epoch is `e`, return the cached result with no spec
and no token. Else the present code runs, and the new cache stores `e`
(read before the spec is made). `native_enabled()` stays first.

### D9. Switch and setting (FR-008, OP2)

`LoopStructuralConfig.native_model: bool | None = None` with a docstring
entry next to `native_faults`. Environment variable
`LOOPSTRUCTURAL_NATIVE_MODEL`. Default: on when the package is installed
and the version is right (C-006).

### D10. Spec 008 engines and stage file (FR-013, SC-001)

At the end of `tests/model_golden/engines.py`:

```python
def _native_model_engine(name: str, enabled: bool) -> Engine:
    """The `python` engine, with the native model of spec 009 on or off for the built model."""
    base = recipe_engine("python")
    def build(path: Path, solved_fields: bool) -> GeologicalModel:
        if enabled and not hasattr(importlib.import_module("loop_model_core"), "NativeModel"):
            raise NotSupported("loop_model_core has no NativeModel")
        model = base.build(path, solved_fields)
        model._native_model_enabled = enabled
        return model
    return Engine(name, build)

register_engine(_native_model_engine("python-evaluation", False))
register_engine(_native_model_engine("native-model", True))
```

An `ImportError` of `loop_model_core` gives `not_supported` (008 D6).
`tests/model_golden/stages/009.yaml`:

```yaml
stage: "009"
exclude_tags: [fold, p1, p2]
cases: [<cases_without_tags(["fold", "p1", "p2"]) at the time of the task, sorted>]
```

Gate: `compare_engines("python-evaluation", "native-model",
tier="same-field", stage="009")` passes.

### D11. Tests (`tests/native_model/`)

| File | Content | Marker |
|---|---|---|
| `__init__.py` | empty | |
| `conftest.py` | fixture `native_on` (skip if `loop_model_core.NativeModel` is missing; sets `LoopStructuralConfig.native_model = True`, restores it); fixture `analytic_model(name)` that builds `tests.model_golden.analytic.make_model(name)` | |
| `test_revisions.py` | each bump point of D4 changes `current_epoch()`; `_RevisionList` methods; a native evaluation with no change does not change `current_epoch()` (no hidden cache write); old pickle has `_revision == 0` | |
| `test_native_model_class.py` | `NativeModel` spec errors name the key; `updated` keeps the old snapshot results; append index rules; values equal `FaultChain.restore` + `GridField.values` of 007 at random points | |
| `test_evaluation.py` | for `an_dipping_plane`, `an_fault_throw`, `an_fault_tip`, `an_erosional_unconformity`, `an_flat_layers`: `compare_engines("python-evaluation", "native-model", tier="same-field", cases=[id])` passes; NaN points and points outside the box; a feature that is not built raises as today | |
| `test_changes.py` | US3, SC-005, OP5: for each change (fault displacement x 1.5, one value point of `strati`, `regularisation` x 10 with `update_build_arguments`, fault profile `gz` to `smooth_peak`, unconformity value + 10): change, `update()`, compare with a model built from the start with the change, both with `solver="lu"` on every feature, same-field measures of 008 (`capture`, `compare_results`); also native on against native off after the change; a write into `interpolator.c` raises `ValueError` (OP4) | |
| `test_unsupported.py` | US4, FR-007: a model with a `LambdaGeologicalFeature` and a fault with a Python profile function: native on and off give equal results; the dependents of an unsupported fault go to Python; the fold cases `an_fold` with native on and off, same-field | |
| `test_threads.py` | SC-006, OP6: test 1 (100 runs, `threading.Barrier(2)`, `an_fault_throw`, one thread `evaluate_feature_value`, one thread changes the displacement and calls `update()`); test 2 (hook on `NativeModel.feature_values` through a wrapper in `_native_model`); two threads evaluate at the same time give the serial result | |
| `test_pickle.py` | FR-011: `pickle.dumps`/`loads` and `to_file`/`from_file` of a built model: `_native is None` after load, equal results after the first evaluation; a pickle that has no new attributes (made by deleting them from `__dict__` before dump) loads | |
| `test_settings.py` | FR-008: setting, environment variable, per-model override, version mismatch warns once and uses Python | |
| `test_public_api.py` | FR-005, US2: `isinstance`, `builder`, `interpolator`, `faults`, `regions`; feature and model results on and off are equal | |
| `test_golden_009.py` | SC-001: `compare_engines("python-evaluation", "native-model", tier="same-field", stage="009")` passes | `golden_slow` |

Rust: `packages/loop_model_core/tests/model_eval.rs`: a model with no
fault (values equal `GridField::value`), with one fault (values equal
`chain.restore` then `field.value`), a feature with an unconformity
region (NaN outside), `model_ids` with two groups (later group wins, NaN
gives no id), `updated` shares an unchanged fault (`Arc::ptr_eq`),
`PAR_MIN_POINTS` serial and parallel give the same values.

Existing tests: `tests/fault_evaluation/` tests the 007 path. In its
`conftest.py`, an autouse fixture sets `LoopStructuralConfig.native_model
= False` for the modules whose name starts with `test_native_` and for
`test_concurrency.py`, so they keep testing the 007 path.

### D12. CI, docs and measurements

- `.github/workflows/native.yml`, job `wheel`, step "Install, build and
  test": after `python -m pytest tests/fault_evaluation -q`, add
  `python -m pytest tests/native_model -q` and
  `LOOPSTRUCTURAL_NATIVE_MODEL=off python -m pytest tests/fault_evaluation tests/native_model -q`.
- `.github/workflows/model-core-wheels.yml`: the smoke step also makes a
  `NativeModel` with one feature and no fault and evaluates one point.
- `packages/loop_model_core/README.md`: the `NativeModel` section.
- `COMPAT.md`: entries for the internal changes (D4 property and
  `__setattr__` changes, `_RevisionList`, read-only node arrays, the
  `update()` stale rule, the 007 cache tuple).
- `ROADMAP.md`: Stage 5 step 1, C-006.
- `benchmarks/native_model/timing.py`: SC-002 (10 000 calls of
  `model["strati"].evaluate_value` on 3 points of
  `many_faults.points(3)`, total time) and SC-003 (median of 5
  `evaluate_model` at 5000 points). Results in
  `specs/009-native-model-evaluation/measurements.md` with the CPU, the
  thread settings and the commit.

## Components and files

| Component | Files |
|---|---|
| C1 Native model (Rust) | `packages/loop_model_core/src/lib.rs`, `src/model/mod.rs`, `src/model/eval.rs`, `src/fault/mod.rs`, `src/python.rs`, `tests/model_eval.rs`, `tests/fault_restore.rs`, `tests/fault_gradient.rs`, `README.md` |
| C2 Revision counter and bump points | `packages/loop_common/src/loop_common/_revision_counter.py`, `packages/loop_common/src/loop_common/geometry/_bounding_box.py`, `packages/loop_interpolation/src/loop_interpolation/_discrete_interpolator.py`, `LoopStructural/modelling/core/_change_tracking.py`, `LoopStructural/modelling/features/_base_geological_feature.py`, `LoopStructural/modelling/features/fault/_fault_segment.py`, `LoopStructural/modelling/features/_unconformity_feature.py`, `LoopStructural/modelling/features/_structural_frame.py`, `LoopStructural/modelling/features/fault/_fault_function.py`, `LoopStructural/modelling/features/builders/_base_builder.py` |
| C3 Native glue and routing | `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/features/_geological_feature.py`, `LoopStructural/modelling/features/_native_faults.py`, `LoopStructural/__init__.py` |
| C4 Tests | `tests/native_model/*` (D11), `tests/fault_evaluation/conftest.py`, `tests/model_golden/engines.py`, `tests/model_golden/stages/009.yaml` |
| C5 CI, docs, measurements | `.github/workflows/native.yml`, `.github/workflows/model-core-wheels.yml`, `COMPAT.md`, `ROADMAP.md`, `benchmarks/native_model/__init__.py`, `benchmarks/native_model/timing.py`, `specs/009-native-model-evaluation/measurements.md` |

### Files

- `packages/loop_model_core/src/lib.rs`
- `packages/loop_model_core/src/model/mod.rs`
- `packages/loop_model_core/src/model/eval.rs`
- `packages/loop_model_core/src/fault/mod.rs`
- `packages/loop_model_core/src/python.rs`
- `packages/loop_model_core/tests/model_eval.rs`
- `packages/loop_model_core/tests/fault_restore.rs`
- `packages/loop_model_core/tests/fault_gradient.rs`
- `packages/loop_model_core/README.md`
- `packages/loop_common/src/loop_common/_revision_counter.py`
- `packages/loop_common/src/loop_common/geometry/_bounding_box.py`
- `packages/loop_common/tests/test_revision_counter.py`
- `packages/loop_interpolation/src/loop_interpolation/_discrete_interpolator.py`
- `LoopStructural/modelling/core/_change_tracking.py`
- `LoopStructural/modelling/core/_native_model.py`
- `LoopStructural/modelling/core/geological_model.py`
- `LoopStructural/modelling/features/_base_geological_feature.py`
- `LoopStructural/modelling/features/_geological_feature.py`
- `LoopStructural/modelling/features/_unconformity_feature.py`
- `LoopStructural/modelling/features/_structural_frame.py`
- `LoopStructural/modelling/features/_native_faults.py`
- `LoopStructural/modelling/features/fault/_fault_segment.py`
- `LoopStructural/modelling/features/fault/_fault_function.py`
- `LoopStructural/modelling/features/builders/_base_builder.py`
- `LoopStructural/__init__.py`
- `tests/native_model/__init__.py`
- `tests/native_model/conftest.py`
- `tests/native_model/test_revisions.py`
- `tests/native_model/test_native_model_class.py`
- `tests/native_model/test_evaluation.py`
- `tests/native_model/test_changes.py`
- `tests/native_model/test_unsupported.py`
- `tests/native_model/test_threads.py`
- `tests/native_model/test_pickle.py`
- `tests/native_model/test_settings.py`
- `tests/native_model/test_golden_009.py`
- `tests/native_model/test_public_api.py`
- `tests/fault_evaluation/conftest.py`
- `tests/model_golden/engines.py`
- `tests/model_golden/stages/009.yaml`
- `.github/workflows/native.yml`
- `.github/workflows/model-core-wheels.yml`
- `COMPAT.md`
- `ROADMAP.md`
- `benchmarks/native_model/__init__.py`
- `benchmarks/native_model/timing.py`
- `specs/009-native-model-evaluation/measurements.md`

Files that the tasks read and do not change:
`packages/loop_model_core/src/fault/*.rs` (other than `mod.rs`),
`LoopStructural/utils/_fault_block.py`,
`LoopStructural/modelling/features/builders/_geological_feature_builder.py`,
`LoopStructural/modelling/features/builders/_folded_feature_builder.py`,
`LoopStructural/modelling/core/stratigraphic_column.py`,
`LoopStructural/modelling/features/_evaluation.py`,
`benchmarks/fault_evaluation/many_faults.py`,
`tests/model_golden/compare.py`, `tests/model_golden/measures.py`,
`tests/model_golden/analytic.py`, `tests/model_golden/cases.py`,
`.github/workflows/qgis-compat.yml`, `.github/workflows/pypi.yml`.

## Tests

- **Rust**: `cargo test --release` and `--features parallel` in
  `packages/loop_model_core` (D11, `model_eval.rs`, and the 007 tests).
- **Unit** (default run): `tests/native_model/` except
  `test_golden_009.py`; `packages/loop_common/tests/test_revision_counter.py`.
- **Golden** (`golden_slow`): `test_golden_009.py` (SC-001).
- **Both switches** (SC-004): `pytest` with
  `LOOPSTRUCTURAL_NATIVE_MODEL=on` (default) and `=off`.
- **Measurements** (SC-002, SC-003): `benchmarks/native_model/timing.py`.

## Test commands

```text
cargo test --manifest-path packages/loop_model_core/Cargo.toml --release
cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel
cargo clippy --manifest-path packages/loop_model_core/Cargo.toml --all-targets --features python -- -D warnings
maturin develop --release -m packages/loop_model_core/Cargo.toml
pytest tests/native_model packages/loop_common/tests/test_revision_counter.py -q
pytest -m golden_slow tests/native_model -q
LOOPSTRUCTURAL_NATIVE_MODEL=off pytest -q
python -m benchmarks.native_model.timing --write specs/009-native-model-evaluation/measurements.md
ruff check LoopStructural packages
pytest
```

## Requirement coverage

| Requirement | Planned work |
|---|---|
| FR-001 | D1 `Model` (bounds, chain, features, groups, relations `order` and `cutters`), D3 spec dict, D6 sync |
| FR-002 | D2 rules (restore order, regions on unrestored points, NaN, group order); D7 routing; `test_evaluation.py`, `test_golden_009.py` |
| FR-003 | D6 fast path (one epoch compare), D8 (007 path with the epoch); `test_revisions.py` (no epoch change on evaluation); SC-002 timing |
| FR-004 | D6 `_feature_spec`, `_Unsupported`, dependents of an unsupported fault; `test_unsupported.py` |
| FR-005 | D7 (no public change), D4 (`regions` stays a `list`); COMPAT entries (T016); full suite on and off |
| FR-006 | D4 revisions, D6 slow path (compare revisions, copy only changed entries, `updated` shares the rest) |
| FR-007 | D6 `index=None` gives `None`, D7 Python path; `test_unsupported.py` |
| FR-008 | D9, OP2; `test_settings.py` |
| FR-009 | D6 snapshot, lock, step 4 retry; `test_threads.py` |
| FR-010 | OP1: the existing wheel workflow of `loop-model-core`; D12 smoke step |
| FR-011 | D6 `__getstate__`/`__setstate__`, D4 `BaseFeature.__setstate__`; `test_pickle.py` |
| FR-012 | D5 `mark_stale` (fault, transitive; fold frame; box: all), unconformity through D6 entry revisions; `test_changes.py` |
| FR-013 | D10 stage file `009.yaml` with `exclude_tags: [fold, p1, p2]` |
| SC-001 | `test_golden_009.py` (T014) |
| SC-002 | `benchmarks/native_model/timing.py`, `measurements.md` (T017) |
| SC-003 | same (T017) |
| SC-004 | T016: `pytest` on and off, `qgis-compat.yml` (OP9) |
| SC-005 | `test_changes.py` (OP5) |
| SC-006 | `test_threads.py` (OP6) |

No gap. OP5 and OP6 fill gaps in SC-005 and SC-006.

## Risks

- **A revision that is not bumped.** A new mutator on a tracked class
  that does not set a tracked attribute gives a stale native copy. The
  test "native on against native off after each change" (D11) and the full
  suite with both switches find most of them. The allow-lists in D4 are
  the place to add a name.
- **Hidden attribute writes during evaluation.** If an evaluation writes a
  tracked attribute (for example a cache on `regions`), the epoch moves
  on each call and SC-002 fails. `test_revisions.py` checks this.
- **Behaviour change in `update()`.** After `update()`, a changed fault
  now makes the features that it acts on build again (FR-012). A script
  that changed a displacement and called `update()` gets a new solve of
  those features. This is the spec rule; COMPAT.md records it.
- **Read-only node arrays (OP4).** A user script that writes into
  `interpolator.c` gets an error. COMPAT.md records it.
- **SC-002 overhead.** The Python part of a call (decorator, epoch
  compare, array conversion) must stay under about 50 microseconds. If
  T017 measures more, the task reports the profile; do not change the
  test.
- **Merge order.** Pull request 431 must be merged first (Start
  condition).

## Handover

Specs 010 and 011 plan against this section.

**Native model (Rust, `loop_model_core::model`).** `Model { chain:
FaultChain (faults: Vec<Arc<Fault>>), features: Vec<Option<Arc<Feature>>>,
groups: Arc<Vec<Group>>, bounds: Bounds }`, `Feature { name, field:
GridField, order: Vec<usize>, regions: Vec<Region> }`, `Group { feature:
Option<usize>, units: Vec<Unit> }`, `Unit { min, max, id }`. Evaluation:
`feature_values`, `feature_gradients`, `model_ids`, `model_gradients`
(D2). A snapshot is immutable; a change makes a new snapshot that shares
the unchanged `Arc`s. Spec 010 adds the build: it fills `Feature.field`
from a native solve instead of a Python grid dict, and feeds the model
from the recipe of spec 012.

**Python class.** `loop_model_core.NativeModel(spec)`,
`.updated(changes)`, `NATIVE_MODEL_VERSION = 1`; spec dict in D3 (faults,
regions and grids in the 007 dict form; features `{name, field, faults,
regions}`; groups `{feature, units}`).

**Revisions.** `loop_common._revision_counter.bump_revision()`,
`current_epoch()`; attribute `_revision` on features, builders, discrete
interpolators, fault profiles and bounding boxes (D4 table);
`_change_tracking.revision_of`, `feature_objects`, `fault_objects`,
`source_objects`, `mark_stale`, `record_sources`. Specs 010 and 011 use the
same bump points and the same stale rules (FR-012); 011 adds fold frames
and fold profiles to the bump points (the fold-frame rule is already in
`mark_stale`).

**Switch.** `LoopStructuralConfig.native_model`,
`LOOPSTRUCTURAL_NATIVE_MODEL`, `GeologicalModel._native_model_enabled`
(tests only). Python path: C-003, removed in spec 010 after the 010
comparison passes.

**Spec 008.** Engines `python-evaluation` and `native-model`, stage file
`tests/model_golden/stages/009.yaml`. Spec 010 adds its engine and its
stage file the same way.
