# Implementation plan: Native model core, stage 2: build stratigraphy and faults

**Feature**: `010-native-model-build`
**Date**: 2026-12-02
**Spec**: [spec.md](spec.md)

<!-- A plan says HOW. Write in ASD-STE100 Simplified Technical English. -->

## Start condition

This spec starts after spec 009 is merged into `master` (order 012, 008,
009, 010, 011). Spec 009 starts after pull request 431 (spec 007). The
planner read the code of pull request 431 from a read-only checkout and
the plans of 012, 008 and 009 (not built yet). Each name below that comes
from those plans (for example `NativeModel`, `_native_model.py`,
`compare_engines`) is the name of their Handover sections. The first task
(T001) stops if one of them is missing.

## Open points

Each open point has a default. The tasks use the default. No open point
blocks a task. The maintainer can change a default before the task starts.

| Id | Question | Default (used by the tasks) | Tasks that use it |
|---|---|---|---|
| OP1 | The input of the native build. The 009 Handover says "spec 010 feeds the model from the recipe of spec 012". C-002 and FR-008 say that a change through `feature.builder` or `feature.interpolator` must change the feature definition. | The native build reads the feature definition that Python makes from the builders and the interpolators (D5), not the recipe file. A recipe model has builders that the 012 loader made, so recipe models use the same path. The settings keys of a definition are the `build_arguments` keys, which are the keys of the recipe v2 SCALAR, FRAME and FAULT lists (012 D3). A recipe read in Rust would ignore builder edits and could not hold Python-only features in the same model. | T010, T015, T018 |
| OP2 | How the native build uses the native solver `loop_interpolation_core`. | `loop-model-core` depends on the crate `loop-interpolation-core` as a Rust library (path dependency, `rlib`, no `python` feature) and calls `Problem` directly (D1). No call goes through Python, so a run of many features has no GIL, no copy to NumPy and no Python call for each feature. The solver crate does not change: `Problem::set_start` gives the warm start and `SolveReport.iterations` gives the iteration count. The weight mapping stays in one place: Python `_native.problem_inputs` (D4) gives the row indices and the core weights; Rust only gathers the rows. | T002, T003, T008 |
| OP3 | The `solver` setting of a feature. The native build always solves with the native core. C-003 keeps the default solver of the Python build. | A feature whose `solver` is `None`, `"cg"` or `"native"` uses the native build. Any other value (for example `"lu"`, `"admm"`, `"pyamg"`, a callable) uses the Python build, with the setting name `solver` in the log (FR-007). So a user who chose a direct solver keeps it. | T015 |
| OP4 | The switch. Spec 009 has `LoopStructuralConfig.native_model` and `LOOPSTRUCTURAL_NATIVE_MODEL`. | No new public setting. The native build is on when the native model of 009 is on (`native_model_enabled(model)`). A private model attribute `GeologicalModel._native_build_enabled: bool \| None = None` turns only the build off (`False`); only the 008 engines (D11) and the tests use it. | T011, T018 |
| OP5 | The spec edge case says that a solve that does not converge keeps "the same result rule as the native solver today (the last iterate)". The present rule in `_native.solve` keeps the old field `c` when it is a field of the same grid, and uses the last iterate only when there is no such field. | Use the present rule of `_native.solve` (D6 step 6), with the same warning text. The spec text "(the last iterate)" is a short form of it (reported as a spec problem). | T008 |
| OP6 | Spec 009 C-003: "the Python path of a stage is removed in the next stage, after the 008 comparison passes; the Python path for features of C-002 stays". `loop-model-core` is an optional package (009 C-006: on by default when it is installed), so the pure Python code must stay for an installation without it. | After the 010 comparison passes (T019), remove (a) the per-call native path of spec 007 (`chain_for`, `field_for`, `_native_inputs`, `restore` in `_native_faults.py`); its callers use the native model snapshot (D10); (b) the engines `python-evaluation` and `native-model` of 009 and the 009 gate test. The pure Python build and evaluation stay for C-002 features, for an installation without the package and for `LOOPSTRUCTURAL_NATIVE_MODEL=off`. Making the package required is a 2.0 decision. | T020, T021 |
| OP7 | Which parts of the data preparation move to Rust. The Python fault builder makes the frame data from the fault geometry (`create_data_from_geometry`, `set_mesh_geometry`) and sets the support. | These stay in Python. They run once for each fault definition, not once for each point. The native build does the parts that scale with the data and the faults: restore of points and vectors through the faults, the orthogonal rows of a frame, the splay rows, the assembly, the solve and the build order. If T022 finds that the Python part is more than half of the SC-002 target, the task reports the profile; do not change the target. | T010, T022 |
| OP8 | FR-010 targets. | T001 measures the baselines (median of 3, no profiler, reference computer, commit after 009). Targets: SC-002 = `0.05 x` the `cg` median of the 94-fault model; SC-003 = `1.3 x` the `solver="native"` median of claudius; SC-004 = `0.25 x` the native build from zero of the SC-004 case. T001 writes the numbers in `measurements.md`; T022 compares with them. | T001, T022 |
| OP9 | FR-012 needs a build case with a splay. No example and no 008 case has a splay (spec Context). | Add the analytic case `an_fault_splay` to `tests/model_golden/analytic.py` (D12) and write its case files with the 008 regenerate command. If the check fails with the Python build on the base branch, stop and report (as 008 OP2). | T012 |
| OP10 | A feature region (`PositiveRegion`, `NegativeRegion`, `RegionEverywhere`, a function) does not change the solve, but C-001 says regions use the Python build. | A feature that has a region that is not an unconformity region, or an interpolator region (`data_region`), uses the Python build with the setting name `region`. Unconformity regions (`cut_by`) are native. | T015 |

## Answers

User instruction: do not stop to ask. All open points OP1 to OP10 use the defaults of the table above. Python on this host is `python3`.

## Summary

Add a native build to the native model of spec 009 in `loop-model-core`.
Python makes one build job for each stale feature that the native build
supports: the unrestored constraint data from the interpolator, the row
indices and core weights from the native solver bridge, the grid, the
restore order, the orthogonal rows of a frame and the splay rows. One
native call takes all jobs of a run. It puts them in dependency order,
restores all data of each feature through its faults at once, adds the
orthogonal and splay rows from the fields that it built before, assembles
the `loop_interpolation_core` problem, solves with a warm start when the
grid did not change, and returns a new model snapshot and one report for
each job. Python writes the fields and the restored data back into the
interpolators, so builders and interpolators stay readable and editable.
A feature with a setting that the native build does not support uses the
Python build and is logged once. After the 008 comparison passes, the
per-call fault path of spec 007 and the 009 engines are removed.

## Technical context

- Spec 009 (Handover): `loop_model_core::model::{Model, Feature, Group,
  Unit, Bounds}`; `Model { chain: FaultChain (faults: Vec<Arc<Fault>>),
  features: Vec<Option<Arc<Feature>>>, groups, bounds }`; `Feature { name,
  field: GridField, order: Vec<usize>, regions: Vec<Region> }`; per-point
  `Model::feature_value(&self, f, p, sides, restored)`; Python
  `NativeModel(spec)`, `.updated(changes)`, `NATIVE_MODEL_VERSION = 1`;
  revisions (`bump_revision`, `current_epoch`, `_revision`), `mark_stale`,
  `record_sources`; glue `LoopStructural/modelling/core/_native_model.py`
  (`native_model_enabled`, `_State`, `_Entry`, `_sync`, `_feature_spec`);
  `GeologicalModel._native`, `_native_lock`, `_native_model_enabled`.
- Spec 007 (pull request 431): crate `packages/loop_model_core` (PyO3
  0.29, abi3-py39, edition 2024, features `python`, `parallel`, crate type
  `cdylib` and `rlib`). `FaultChain::apply(fault, p, reverse, sides,
  restored)`, `restore(order, p, reverse, sides, restored)`,
  `frame_value(fault, coordinate, p, sides, restored)`;
  `gradient::feature_gradient_threads`; `GridField { origin, nsteps,
  step_vector, local_origin, local_rotation, values }` with `value`,
  `gradient`; `pool::pool(threads)`. Python: `_native_faults.py`
  (`_grid`, `_part`, `_Build`, `_region`, `_fault_spec`, `chain_for`,
  `field_for`, `_native_inputs`, `restore`).
- Spec 008 (Handover): `Engine`, `register_engine`, `recipe_engine`,
  `NotSupported`, `compare_engines(a, b, tier, stage)`, tiers `same-field`
  and `re-solve`, stage files `tests/model_golden/stages/<stage>.yaml`,
  `cases_without_tags`, tags (`fold`, `p1`, `p2`, `fault`, `splay`,
  `unconformity`, `region`, `inequality`), analytic cases in
  `tests/model_golden/analytic.py` (`MODELS`, `make_model`, `check`,
  `horizon_depth`), regeneration
  `python -m tests.model_golden.regenerate --write --reason TEXT --case ID`.
  For 010 FR-011 the 008 plan gives `exclude_tags: [fold, p1, p2, region,
  inequality]`.
- Spec 012 (Handover): recipe v2; build order is Kahn's algorithm on the
  build edges (`faults`, `fold_frame`, `abuts`, `splays`); a fault entry
  `splays: [host]` means `fault.builder.add_splay(model[host])`.
- Native solver crate `packages/loop_interpolation_core` (crate
  `loop-interpolation-core` 0.1.0, `cdylib` + `rlib`, features `parallel`,
  `python`, `wasm`). `Problem::new(origin, counts, step)`,
  `set_regularisation(RegularisationWeights)`,
  `set_border_regularisation(BorderRegularisationWeights)`,
  `set_ridge_factor`, `set_start(&[f64])`, `add_value`, `add_gradient`,
  `add_normal`, `add_tangent`, `add_interface(points, ids, weight)`,
  `add_directional_regularisation`, `add_value_bound`, `add_pair_bound`
  (all on flat `&[f64]` arrays in the grid frame), `solve(Settings) ->
  (Field, SolveReport)`; `SolveReport { converged, iterations, residual,
  max_violation, peak_bytes, warnings }`; `Field::values_f64()`;
  `Settings` (`precision`, `tol`, `max_iter`, `budget_bytes`, `rho`,
  `inner_max_iter`, `inner_tol`, `admm_abs_tol`, `admm_rel_tol`).
- Python bridge `packages/loop_interpolation/src/loop_interpolation/_native.py`:
  `check_supported(interpolator, setup_kwargs, solver_kwargs)` raises
  `NotImplementedError` with the setting name; `solve(interpolator, tol,
  solver_kwargs, x0, ridge_factor)`; private `_add_data`,
  `_add_regularisation`, `_add_inequalities`, `_core_settings`. The weight
  mapping is in its module docstring. The equality rows of a native setup
  (`_native_equality`) are value rows at node positions with
  `EQUALITY_WEIGHT`; the orthogonal rows (`_native_orthogonal`) are tangent
  rows.
- Splay today: `FaultBuilder.add_splay(splay, splay_region=None)` makes the
  closure `default_splay_region(xyz)` and calls
  `self.builders[0].add_equality_constraints(splay, region, scalefactor)`
  with `scalefactor = splay.fault_major_axis / self.fault_major_axis`.
  `GeologicalFeatureBuilder.install_equality_constraints` evaluates the
  region and `splay.evaluate_value` at the world nodes and calls
  `interpolator.add_equality_constraints(idc, val * scale, name)`.
- Frames today: `StructuralFrameBuilder.build` adds orthogonal features
  (`add_orthogonal_feature(builders[0].feature, w2, step, sample_rule)` on
  coordinate 2; `w1` (to 0) and `w3` (to 2) on coordinate 1).
  `install_gradient_constraint` evaluates
  `feature.evaluate_gradient(world_points, ignore_regions=True)` at the
  element barycentres `support.barycentre[::step]` and adds
  `add_gradient_orthogonal_constraints(points, local_vector, w, b=B)`.
- Data restore today (`add_data_to_interpolator`): vectors are rotated
  fault by fault over `cutters_first(with_cutters(self.faults))` with
  `FaultSegment.apply_to_vectors` (a regular tetrahedron of scale 1 at the
  point, corners restored, gradient again), then all points are restored
  with `restore_through(xyz, self.faults)`. The interpolator stores the
  constraint arrays in `interpolator.data[<family>]` in the local frame
  (`_project_constraint_array`, spec 005). Families: `value` (x y z v w),
  `gradient`, `normal`, `tangent` (x y z vx vy vz w), `interface`
  (x y z id w), `inequality` (x y z lower upper), `inequality_pairs`
  (x y z id).
- `benchmarks/fault_evaluation/many_faults.py` (007) builds the 94-fault
  model (`build()`, `points(count)`).
- New names are free (`grep -rnw` in `LoopStructural`, `packages`, `tests`,
  `benchmarks`, on this branch and on pull request 431): `_native_build`,
  `native_build`, `NATIVE_BUILD_VERSION`, `build_features`, `restore_data`,
  `NativeBuildError`, `fault_splay`, `native-build`. The names
  `problem_inputs`, `prepare_native_job`, `_native_build_enabled`,
  `python-build` are new in their modules.
- The spec has no `arch-impact` block, so the planner read the
  dependencies from the spec text (spec 009, and through it 007, 008, 012).

## Constitution check

| Rule | Result | How the plan agrees |
|---|---|---|
| Merge gate: `pytest` and `ruff check LoopStructural packages` pass | Pass | Each task has a test command. T023 runs both gates with the native model on and off. |
| Numpy-style docstrings (`D`) and type hints (`ANN`) | Pass | Each new Python function has a numpy docstring and type hints. Rust items have doc comments, as in 007 and 009. |
| Lint target py39 | Pass | `from __future__ import annotations` in new modules; `typing.Optional`, `Dict` at run time. The wheel stays abi3-py39. |
| `ROADMAP.md` is the architecture reference | Pass | T023 records Stage 5 step 2 (this spec), OP2 (crate dependency) and OP6 (what Python path is removed). |
| Stages ship independently testable and reversible | Pass | `LOOPSTRUCTURAL_NATIVE_MODEL=off` turns the native build off; the pure Python build stays (OP6). |
| Public `GeologicalModel` API is a hard boundary | Pass | No public type, method or argument changes. `feature.builder` and `feature.interpolator` stay editable (C-002). Internal changes (new `restore` keyword of `add_data_to_interpolator`, write-back, removed 007 functions) have `COMPAT.md` entries (T023). |
| QGIS plugin stays separate | Pass | Not changed here. T023 runs `qgis-compat.yml` (SC-005). |
| Specs live in `specs/NNN-name/` | Pass | This file. |
| Release-please per-package paths | Pass | No new package. `loop-model-core` gets a path dependency; its wheel workflow watches the solver crate path too (T019). |
| Principle VII (no feature that the spec does not need) | Pass | No native fold, mesh, region, inequality feature, constant norm, cancel, new public setting, recipe parser in Rust or native fault geometry. |

## Design

### D1. Crate dependency (OP2)

`packages/loop_model_core/Cargo.toml`:

```toml
[dependencies]
loop-interpolation-core = { path = "../loop_interpolation_core" }

[features]
parallel = ["dep:rayon", "loop-interpolation-core/parallel"]
```

The solver crate is used with its default features (no `python`, no
`wasm`). Maturin builds a path dependency into the wheel and copies it into
the sdist. `packages/loop_model_core/pyproject.toml` does not change unless
`maturin sdist` fails to include the crate (T002 checks it).

### D2. Rust: build types (`src/model/build.rs`)

```rust
// src/model/mod.rs
pub mod build;
pub mod restore_data;
pub mod constraints;

// src/model/build.rs
use loop_interpolation_core::{BorderRegularisationWeights, RegularisationWeights, Settings};

/// What a job builds.
#[derive(Debug, Clone, PartialEq)]
pub enum Target {
    /// A model feature (009 `Model.features` index).
    Feature(usize),
    /// One frame coordinate (0, 1 or 2) of a fault (009 chain index).
    FaultMember { fault: usize, coordinate: usize },
}

/// A table of constraint rows: `cols` values for each row, row-major.
#[derive(Debug, Clone, Default)]
pub struct Table { pub cols: usize, pub values: Vec<f64> }

/// The constraint data of one feature, in the local frame of its grid, not restored.
#[derive(Debug, Clone, Default)]
pub struct Data {
    pub value: Table,            // x y z v w
    pub gradient: Table,         // x y z vx vy vz w
    pub normal: Table,           // x y z vx vy vz w
    pub tangent: Table,          // x y z vx vy vz w
    pub interface: Table,        // x y z id w
    pub inequality: Table,       // x y z lower upper
    pub inequality_pairs: Table, // x y z id
}

/// Rows of one family and their core weights (from `_native.problem_inputs`).
#[derive(Debug, Clone, Default)]
pub struct Rows { pub rows: Vec<usize>, pub weights: Vec<f64> }

/// Pair-bound rows: row indices into `inequality_pairs`.
#[derive(Debug, Clone, Default)]
pub struct Pairs { pub a: Vec<usize>, pub b: Vec<usize>, pub lower: Vec<f64>, pub upper: Vec<f64>, pub weights: Vec<f64> }

/// The solver inputs of one feature.
#[derive(Debug, Clone)]
pub struct Inputs {
    pub value: Rows,
    pub gradient: Rows,
    pub normal: Rows,
    pub tangent: Rows,
    /// Interface rows and the one weight; None: no interface rows.
    pub interface: Option<(Vec<usize>, f64)>,
    pub value_bound: Rows,
    pub pair_bound: Pairs,
    pub regularisation: RegularisationWeights,
    pub border: BorderRegularisationWeights,
    /// Node directions (3 values for each node, local frame) and weight.
    pub directional: Vec<(Vec<f64>, f64)>,
    pub ridge_factor: Option<f64>,
    pub settings: Settings,
}

/// The grid of a job. The local frame is the frame of the grid field (007).
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    pub origin: [f64; 3],
    pub nsteps: [usize; 3],
    pub step_vector: [f64; 3],
    pub local_origin: Option<[f64; 3]>,
    pub local_rotation: Option<[[f64; 3]; 3]>,
}

/// A field that a job reads: a fault member or a model feature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Reference { Feature(usize), FaultMember { fault: usize, coordinate: usize } }

/// Tangent rows orthogonal to the gradient of another field (frames).
#[derive(Debug, Clone)]
pub struct Orthogonal {
    pub reference: Reference,
    /// Sample points (element barycentres, local frame), 3 values each.
    pub points: Vec<f64>,
    pub weight: f64,
    /// Element scale of the gradient (as `GeologicalFeature.evaluate_gradient`).
    pub scale: f64,
}

/// Splay rows: values of the host fault at grid nodes (default splay region).
#[derive(Debug, Clone)]
pub struct Equality {
    pub host: usize,
    pub scale: f64,
    pub weight: f64,
    /// World points of the value-0 rows of coordinate 0 of the splay fault.
    pub surface_points: Vec<[f64; 3]>,
}

/// One feature to build.
#[derive(Debug, Clone)]
pub struct Job {
    pub target: Target,
    pub name: String,
    pub grid: Grid,
    /// Faults that restore the points, in restore order (009 `restore_order`).
    pub order: Vec<usize>,
    /// Faults that rotate the vectors, one by one (`cutters_first(with_cutters(faults))`).
    pub vector_order: Vec<usize>,
    pub data: Data,
    pub inputs: Inputs,
    pub orthogonal: Vec<Orthogonal>,
    pub equality: Vec<Equality>,
    /// Start from the previous field when the grid did not change (FR-005).
    pub warm_start: bool,
    /// For `Target::Feature`: the 009 feature dict without its field.
    pub feature: Option<FeatureShell>,
}

/// The parts of a 009 `Feature` that are not the field.
#[derive(Debug, Clone)]
pub struct FeatureShell { pub order: Vec<usize>, pub regions: Vec<Region> }

/// The parts of a 007 `Fault` that are not the frame.
#[derive(Debug, Clone)]
pub struct FaultShell {
    pub index: usize,
    pub cutters: Vec<usize>,
    pub regions: [Vec<Region>; 3],
    pub profile: Profile,
    pub displacement: f64,
    pub steps: usize,
}

/// The result of one job.
#[derive(Debug, Clone)]
pub struct BuildReport {
    pub target: Target,
    pub name: String,
    pub converged: bool,
    pub iterations: usize,
    pub residual: f64,
    pub warm_start: bool,
    pub seconds: f64,
    pub warnings: Vec<String>,
    /// Rows left out: ("orthogonal", n) or ("equality", n).
    pub excluded: Vec<(String, usize)>,
    /// The restored data, same tables and rows as `Job.data`.
    pub data: Data,
    /// The node values that the snapshot holds for this target.
    pub values: Vec<f64>,
}

/// An error of a build. The snapshot does not change (FR-009).
#[derive(Debug, Clone)]
pub enum NativeBuildError {
    /// A dependency cycle; the job names.
    Cycle(Vec<String>),
    /// A bad job; the job name and the reason.
    Invalid { job: String, reason: String },
    /// A solver error (`CoreError` as text) for the named job.
    Solve { job: String, reason: String },
}

impl Model {
    /// Build the jobs in dependency order. Return a new snapshot and one report for each job.
    pub fn build_features(&self, jobs: Vec<Job>, faults: Vec<FaultShell>, threads: usize)
        -> Result<(Model, Vec<BuildReport>), NativeBuildError>;
}
```

`Region` and `Profile` are the 007 types.

### D3. Rust: data restore (`src/model/restore_data.rs`)

```rust
/// Corners of a regular tetrahedron with centre `p` and edge scale `scale`
/// (port of `regular_tetraherdron_for_points`).
pub fn regular_tetrahedron(p: [f64; 3], scale: f64) -> [[f64; 3]; 4];
/// Gradient of the linear function with `values` at the 4 `corners`
/// (port of `gradient_from_tetrahedron`).
pub fn gradient_from_tetrahedron(corners: &[[f64; 3]; 4], values: [f64; 4]) -> [f64; 3];
/// Restore the points and rotate the vectors of `data` through the faults (world frame).
pub fn restore_data(chain: &FaultChain, grid: &Grid, order: &[usize], vector_order: &[usize],
                    data: &Data, threads: usize) -> Data;
```

Rules (the same steps as `add_data_to_interpolator`):

1. `sides = [Side::Free; n]`, `restored = [false; n]` (n = chain size).
2. For each row: `p = to_world(grid, row[0..3])`. A vector `v =
   to_world_vector(grid, row[3..6])`. `to_world` and `to_local` use
   `local_origin` and `local_rotation` as `GridField` does (identity when
   `None`).
3. Vectors (tables `gradient`, `normal`, `tangent`): `q = p`; `done =
   restored.clone()`; for each `f` of `vector_order`: `t =
   regular_tetrahedron(q, 1.0)`; `c[i] = (t[i] - q) . v`; `t[i] =
   chain.apply(f, t[i], false, &sides, &done)`; `v =
   gradient_from_tetrahedron(&t, c)`; `q = chain.apply(f, q, false,
   &sides, &done)`; `done[f] = true`.
4. Points (all tables): `p = chain.restore(order, p, false, &sides,
   &restored)`.
5. Back: `row[0..3] = to_local(grid, p)`, `row[3..6] =
   to_local_vector(grid, v)`. Other columns do not change. A NaN stays NaN.
6. Rows are independent: with the feature `parallel` and `rows >=
   PAR_MIN_POINTS`, map in `pool::pool(threads).install` with `par_iter`.

### D4. Python: solver inputs (`loop_interpolation/_native.py`)

Refactor the private `_add_data`, `_add_regularisation`, `_add_inequalities`
and `_core_settings` into one public function and one sender:

```python
def problem_inputs(interpolator, setup_kwargs: dict, solver_kwargs: dict, tol: float | None) -> dict:
    """Return the core inputs of an interpolator: row indices, core weights, settings."""

def _send(problem, data: Mapping[str, np.ndarray], inputs: dict) -> None:
    """Call the Problem methods for the rows of `inputs` from the tables of `data`."""
```

`problem_inputs` returns (closed keys; arrays are `int64` or `float64`):

```json
{
  "value":       {"rows": [0, 1, 4], "weights": [1.0, 1.0, 2.0]},
  "gradient":    {"rows": [], "weights": []},
  "normal":      {"rows": [2], "weights": [0.333]},
  "tangent":     {"rows": [], "weights": []},
  "interface":   {"rows": [5, 6, 7], "weight": 1.0},
  "value_bound": {"rows": [], "weights": []},
  "pair_bound":  {"a": [], "b": [], "lower": [], "upper": [], "weights": []},
  "regularisation": {"dxx": 1.0, "dyy": 1.0, "dzz": 1.0, "dxy": 0.25, "dxz": 0.25, "dyz": 0.25},
  "border": {"dx": 1.0, "dy": 1.0, "dz": 1.0},
  "directional": [{"vectors": "<float64 (3 n_nodes,)>", "weight": 1.0}],
  "ridge_factor": null,
  "settings": {"tol": 1e-8, "max_iter": 50000}
}
```

- A row index is the index into `interpolator.data[<family>]` (`value`,
  `gradient`, `normal`, `tangent`, `interface`, `inequality` for
  `value_bound`, `inequality_pairs` for `pair_bound` `a` and `b`).
- The weights, the drop rules (zero-norm vectors, weight 0, NaN ids,
  single-point interface groups, the pair sampling with
  `inequality_pair_max_rows` and `inequality_pair_seed`) and the settings
  are the present rules of `_add_data`, `_add_inequalities`,
  `_add_regularisation` and `_core_settings`, unchanged.
- The orthogonal (`_native_orthogonal`) and equality (`_native_equality`)
  dicts are not in the result. `_native.solve` keeps sending them as today.
- `interface` is `null` when no row is sent.

`solve(...)` becomes: `check_supported`, `problem_inputs`, make the
`Problem`, `_send(problem, interpolator.data, inputs)`, the orthogonal and
equality dicts as today, `set_ridge_factor`, `set_start`, solve. Its
results do not change (the existing native solver tests prove it).

### D5. Python: build jobs (`LoopStructural/modelling/core/_native_build.py`)

```python
EQUALITY_WEIGHT  # imported from loop_interpolation._discrete_interpolator

class _NotNative(Exception):
    """A feature uses the Python build. str(exc) is the setting name."""

def native_build_enabled(model: GeologicalModel) -> bool: ...
def log_python_build(feature_name: str, setting: str) -> None: ...
def make_job(feature: BaseFeature, state: _State, index: int) -> dict: ...      # raises _NotNative
def make_fault_jobs(fault: FaultSegment, state: _State, index: int) -> tuple[dict, list[dict]]: ...
def build(model: GeologicalModel, features: list) -> list: ...                   # D6
```

`native_build_enabled(model)`: `_native_model.native_model_enabled(model)`
and `model._native_build_enabled is not False` (OP4).

`log_python_build`: a module set `_LOGGED: set[tuple[str, str]]`; for a new
pair, `logger.warning(f"Feature '{name}' uses the Python build: the native
build does not support '{setting}'")` (FR-007, SC-006: one line for each
feature and setting in a session).

Support checks of `make_job` (first failure wins; the text in quotes is the
setting name of `_NotNative`):

| Check | Setting |
|---|---|
| The builder is not a `GeologicalFeatureBuilder` (Python-function feature, intrusion, fold builder) or the feature is a `CrossProductGeologicalFeature` | `"feature type"` |
| The builder has `fold` | `"fold"` |
| `solver` is not `None`, `"cg"` or `"native"` (OP3) | `"solver"` |
| `build_arguments` has `data_region` or `domain` (OP10) | `"region"` or `"domain"` |
| A feature region that is not an `UnconformityFeature` region (OP10) | `"region"` |
| `_native.check_supported(interpolator, setup_kwargs, solver_kwargs)` raises `NotImplementedError` | the setting name of its message (`"interpolator class"`, `"rotation_xy"`, `"add_inequality_feature"`, ...) |
| An orthogonal feature that is not a member of a frame built natively, or with `region`, `B != 0` or `sample_rule` not `None` | `"orthogonal feature"` |
| An equality entry whose region function is not named `default_splay_region` | `"splay region"` |
| A fault of `faults`, an orthogonal reference or a splay host has no native entry in `state` and is not built in this run | `"dependency <name>"` |
| A fault: no data for coordinate 2, or `_fault_spec` raises `_Unsupported` | `"fault frame"` or `"fault profile"` |

Job dict (from one member builder; Python calls
`builder.prepare_native_job()` first, D7):

```json
{
  "target": {"feature": 3} ,
  "name": "strati",
  "grid": {"origin": [0,0,0], "nsteps": [41,41,21], "step_vector": [25,25,25],
           "local_origin": null, "local_rotation": null},
  "faults": [0, 2],
  "vector_faults": [2, 0],
  "data": {"value": "<float64 (n, 5)>", "gradient": "<float64 (n, 7)>", "...": "..."},
  "inputs": "<problem_inputs dict, D4>",
  "orthogonal": [{"reference": {"fault": 2, "coordinate": 0}, "points": "<float64 (m, 3)>",
                  "weight": 1.0, "scale": 2.5}],
  "equality": [{"host": 1, "scale": 0.5, "weight": 1e6, "surface_points": "<float64 (k, 3)>"}],
  "warm_start": true,
  "feature": {"faults": [0, 2], "regions": ["<009 region dict>"]}
}
```

- `target`: `{"feature": i}` or `{"fault": k, "coordinate": c}`. Indices
  are the 009 state indices; a new feature or fault gets the next free
  index, as 009 `updated`.
- `grid`: the 007 grid dict of `_grid` without `values`.
- `faults`: the model fault indices of `restore_order(feature.faults,
  owner=feature)` (empty if `faults_enabled` is false); `vector_faults`:
  the indices of `cutters_first(with_cutters(feature.faults))`.
- `data`: `interpolator.data[family]` for the 7 families (an empty
  `(0, cols)` array for a missing family).
- `orthogonal`: for each orthogonal feature of the builder: the reference
  (`{"fault": k, "coordinate": c}` for a frame member), `points =
  support.barycentre[::step]` (local), `weight = w`, `scale` = the value
  that `GeologicalFeature.evaluate_gradient` uses when
  `element_scale_parameter` is `None`.
- `equality`: for each equality entry `[host, region, scale]`: `host` is
  the model fault index of the host, `surface_points` the rows of
  `builders[0].data` with `val == 0` (world, as `default_splay_region`),
  `weight = EQUALITY_WEIGHT`.
- `feature`: for a model feature only: the `faults` and `regions` items of
  009 `_feature_spec` (without `field`).

`make_fault_jobs(fault, state, index)` returns the fault shell (the 007
dict of `_fault_spec(fault, build, frame=False)`, with `"frame": null`)
and the jobs of coordinates 0, 1 and 2.

### D6. Rust: the build (`Model::build_features`)

1. Parse is done (D8). Check: each target once; each fault shell has 3
   jobs; each `Reference`, `order`, `vector_order` and `host` index is an
   existing chain or feature entry or a target of this call; else
   `Invalid`.
2. Order (FR-003): Kahn's algorithm over the jobs. Job B comes after job A
   if B reads A: a fault of `order`, `vector_order` or `host` whose member
   is A (all 3 members of the fault must be built), or an orthogonal
   `reference` that is A. Among the ready jobs, the smallest input index
   first. A cycle gives `Cycle` with the job names.
3. Work copy: `chain = self.chain.clone()` (shares the `Arc`s), `features
   = self.features.clone()`.
4. For each job in order: `data = restore_data(&chain, ...)` (D3). Make
   `Problem::new(grid.origin, grid.nsteps, grid.step_vector)`, then
   `set_regularisation`, `set_border_regularisation`, `set_ridge_factor`
   (when `Some`), each `add_directional_regularisation`, then the rows of
   `inputs` from the restored `data` (the same calls as `_send`).
5. Orthogonal rows (`constraints.rs`): for each entry: world points; the
   reference field and its restore order (a feature: `Feature.field`,
   `Feature.order`; a fault member: `chain.faults[k].frame[c]`, order
   `chain.faults[k].cutters`); gradients with
   `gradient::feature_gradient_threads(&chain, field, points, order, sides,
   restored, jumping, scale, threads)` (no region mask:
   `ignore_regions=True`); keep the rows with a finite, non-zero gradient;
   unit vector; `to_local_vector`; `add_tangent(points_local, vectors,
   [weight; n])`. Excluded count: `("orthogonal", n)`. With no cutters the
   reference gradient is the analytic grid gradient (as
   `GeologicalFeature.evaluate_gradient`); with cutters it is the tetrahedron
   gradient.
6. Splay rows (`constraints.rs`, port of `default_splay_region` and
   `install_equality_constraints`): `ext[i] = chain.frame_value(host, 2,
   s_i)` and `surf[i] = chain.frame_value(host, 0, s_i)` at the surface
   points; `iv = ext[argmin |surf|]` (NaN skipped); `med = median(ext)`
   (NaN skipped). For each grid node `n` (local, x fastest): `w =
   to_world(n)`, `e = frame_value(host, 2, w)`; selected if `med > iv` and
   `e < iv`, or `med < iv` and `e > iv` (NaN: not selected). If `med ==
   iv`: no row and the warning `"Not adding splay, cannot identify splay
   overlap region for <name>"`. For each selected node: `v =
   frame_value(host, 0, w)`; finite: `add_value(n, v * scale, weight)`;
   not finite: counted in `("equality", n)`. `sides` free, `restored`
   none.
7. Warm start (FR-005): the previous field of the target (`features[i]`
   field, or `chain.faults[k].frame[c]`) exists, `job.warm_start` is true
   and its grid (`origin`, `nsteps`, `step_vector`, `local_origin`,
   `local_rotation`) is equal (exact compare) to `job.grid`: call
   `set_start(&previous.values)` and set `warm_start = true` in the
   report.
8. `problem.solve(settings)`. A `CoreError` gives `Solve` (the snapshot
   does not change). Result rule (OP5): converged: the new values; not
   converged: the previous values if a previous field of the same grid
   exists and has a finite value, else the new values; the report gets
   the warning `"The native solver did not converge: <iterations>
   iterations, residual <residual>."`.
9. Store: a feature target: `features[i] = Some(Arc::new(Feature { name,
   field, order: shell.order, regions: shell.regions }))`. A fault member:
   keep the field until the 3 members of the fault are done, then
   `chain.faults[k] = Arc::new(Fault { frame, cutters, regions, profile,
   displacement, steps })` (replace or append). So a later job reads the
   new fault.
10. Return `Model { chain, features, groups: self.groups.clone(), bounds:
    self.bounds }` and the reports in job order of step 2.

Each job runs on all threads inside the solver; the jobs run one after
another.

### D7. Python: builder split (`_geological_feature_builder.py`)

- `add_data_to_interpolator(self, constrained=False, force_constrained=False,
  restore=True, **kwargs)`: with `restore=False`, skip the vector rotation
  and the `restore_through` block. Nothing else changes.
- New method:

```python
def prepare_native_job(self, **kwargs) -> Tuple[dict, dict, Optional[float]]:
    """Run the Python part of `build` for the native build.

    Returns the setup keywords, the solver keywords and tol.
    """
```

It runs the steps of `build(**kwargs)` before `install_gradient_constraint`
with these changes: no `for f in self.faults: f.builder.update()` (the
native order builds the faults); `domain` and `data_region` are rejected
before (D5); `add_data_to_interpolator(restore=False, **kwargs)`;
`self.interpolator.solver = "native"` before `setup_interpolator(**kwargs)`
(a native setup builds no sparse rows). It does not install the orthogonal
and equality rows and does not solve. `build` calls the shared steps
through a private helper so that the two methods do not copy code.

- Write-back (`_native_build.write_back(builder, report)`):
  `interpolator.data[family] = report["data"][family]` for each family
  with rows; `interpolator.c = report["values"]` (read only, 009 OP4);
  `interpolator.up_to_date = True`; `builder.data_added = True`;
  `builder._up_to_date = True`; `interpolator.latest_native_report =
  {converged, iterations, residual, warm_start, warnings}`;
  `interpolator.latest_solve_timing = {"solver": "native-build", "total":
  seconds, "iterations": iterations, "warm_start": warm_start,
  "up_to_date": converged}`; `builder.excluded_rows` gets
  `{"<ref>_orthogonal": {"invalid_reference_direction": n}}` and
  `{"<host>_equality": {"invalid_reference_value": n}}`; each warning of
  the report is logged with `logger.warning("native build: %s", w)`.

### D8. Rust: Python class (`src/python.rs`)

```python
loop_model_core.NATIVE_MODEL_VERSION == 2

class NativeModel:
    def build_features(self, jobs: list[dict], faults: list[dict], threads: int
                       ) -> tuple["NativeModel", list[dict]]: ...
    def restore(self, order: list[int], points: np.ndarray, reverse: bool,
                sides: list[int], restored: list[bool], threads: int) -> np.ndarray: ...
    def feature_values(self, feature: int, points: np.ndarray, threads: int,
                       sides: list[int] | None = None, restored: list[bool] | None = None) -> np.ndarray: ...
    def feature_gradients(self, feature: int, points: np.ndarray, scale: float, threads: int,
                          sides: list[int] | None = None, restored: list[bool] | None = None
                          ) -> tuple[np.ndarray, int]: ...
```

- `build_features`: parse with closed keys (D5 job dict; fault dicts of
  007 with `"frame": null`); the parse functions of 007 and 009 are used
  again (`parse_grid` without values, `parse_region`, `parse_fault` parts,
  `parse_feature` parts). `inputs.settings` uses the parser of
  `loop_interpolation_core` settings keys (`tol`, `max_iter`,
  `precision`, `budget_bytes`, `rho`, `inner_max_iter`, `inner_tol`,
  `admm_abs_tol`, `admm_rel_tol`; `precision` is `"f64"` or `"f32"`).
  Work without the GIL (`guarded`). A `NativeBuildError` gives
  `ValueError` (`Invalid`, `Cycle`) or `RuntimeError` (`Solve`) with the
  job name. A report dict: `{"target", "name", "converged", "iterations",
  "residual", "warm_start", "seconds", "warnings", "excluded": {name: n},
  "data": {family: float64 (n, cols)}, "values": float64 (n_nodes,)}`.
- `restore`, `sides`, `restored` (OP6 a): `sides` uses the 007 codes
  (`2` free, `0` absent, `1` hanging, `-1` foot); `None` means free and
  not restored. `restore` maps `chain.restore` over the points (007
  `restore_batch`).
- `NATIVE_MODEL_VERSION` becomes 2; `_native_model.REQUIRED_NATIVE_MODEL_VERSION`
  becomes 2.

### D9. Python: `update()` (FR-003, FR-004, FR-009)

`GeologicalModel.update()` under `self._native_lock`:

1. `mark_stale(self)` (009).
2. If not `native_build_enabled(self)`: the present loop, then
   `record_sources(self)`. End.
3. `stale` = the features of `self.features` (in that order, which is a
   dependency order) whose builder is not up to date, and for a fault the
   fault (one entry for its 3 members).
4. Save the last state: `saved = (self._native, {id(b): (b.interpolator.c,
   b._up_to_date) for each member builder of stale})`.
5. Walk `stale`. For each feature: `make_job` (or `make_fault_jobs`); on
   `_NotNative(setting)`: `log_python_build(name, setting)`, flush the
   pending jobs (step 6), then `feature.builder.up_to_date()` (the Python
   build) and `_native_model._sync(self, [feature])` (009: copies the
   result into the snapshot if it is supported for evaluation). A feature
   whose dependency was built by Python in this update with no native
   entry also uses the Python build (`"dependency <name>"`).
6. Flush: `native, reports = state.native.build_features(jobs, faults,
   native_threads())`; `write_back` for each report; then
   `_native_model.adopt(self, native, built)`: a new `_State` with the
   entries of the built features and faults at their revision after the
   write-back, so `_sync` does not copy them again.
7. At the end, flush, then `record_sources(self)`.
8. On any exception in steps 5 to 7: restore `self._native = saved[0]`,
   each saved `c` and up-to-date flag (`_up_to_date` and
   `interpolator.up_to_date` set to the saved value, then the builder is
   marked stale again with `set_not_up_to_date(self)` if it was rebuilt),
   and raise again. So evaluation gives the results of the last complete
   state (FR-009) and the next `update()` tries again.

Progress callback: `update(verbose, progressbar)` keeps its present
arguments; the bar moves once for each built feature.

### D10. Removal of the 007 per-call path (OP6 a; after T019)

- `_native_faults.py`: delete `chain_for`, `field_for`, `_native_inputs`,
  `restore`, `_freeze`, their caches and the 009 epoch code in them (009
  D8). Keep `native_enabled`, `native_threads`, `_Unsupported`, `_grid`,
  `_part`, `_Build`, `_region`, `_fault_spec`.
- `_native_model.py` gets:

```python
def restore_points(feature: BaseFeature, points: np.ndarray, *, reverse: bool = False,
                   block: dict | None = None, restored_through: Sequence = ()) -> np.ndarray | None: ...
def feature_value(feature, points, *, block=None, restored_through=(), ignore_regions=False) -> np.ndarray | None: ...
def feature_gradient(feature, points, scale, *, block=None, restored_through=(), ignore_regions=False) -> np.ndarray | None: ...
```

  `block` uses the 007 `check_block` rules and gives `sides`;
  `restored_through` gives `restored` (model fault indices). `None`: the
  Python path (feature with no model, C-002 feature, unsupported fault).
- The former callers (`GeologicalFeature.evaluate_value`,
  `evaluate_gradient`, `BaseFeature._apply_faults`,
  `_evaluation._restore_direct`, the `FaultSegment` methods that used
  `chain_for`) call these functions.
- `tests/fault_evaluation/`: the tests of the removed functions are
  deleted or changed to the new functions; the 009 autouse fixture that
  turns the native model off for `test_native_*` is removed.

### D11. Spec 008 engines and stage file (FR-011, SC-001)

At the end of `tests/model_golden/engines.py` (after the 009 lines; T021
removes the 009 lines):

```python
def _build_engine(name: str, native: bool) -> Engine:
    """Load the recipe and build it with the native build on or off (spec 010)."""
    def build(path: Path, solved_fields: bool) -> GeologicalModel:
        if solved_fields:
            return recipe_engine("python").build(path, True)
        if native and getattr(importlib.import_module("loop_model_core"), "NATIVE_MODEL_VERSION", 0) < 2:
            raise NotSupported("loop_model_core has no native build")
        model = GeologicalModel.load_recipe(path, solved_fields=False)
        model._native_model_enabled = native
        model._native_build_enabled = native
        model.update()
        return model
    return Engine(name, build)

register_engine(_build_engine("python-build", False))
register_engine(_build_engine("native-build", True))
```

`tests/model_golden/stages/010.yaml`:

```yaml
stage: "010"
exclude_tags: [fold, p1, p2, region, inequality]
cases: [<cases_without_tags(["fold", "p1", "p2", "region", "inequality"]) at the time of the task, sorted>]
```

The list must hold `an_fault_splay` (FR-012). Gate (SC-001):
`compare_engines("python-build", "native-build", tier="re-solve",
stage="010")` passes.

### D12. Analytic splay case (OP9, FR-012)

In `tests/model_golden/analytic.py` add `MODELS["fault_splay"]` (case id
`an_fault_splay`, box of 008 D5, `s = 1000`):

- Host fault `fault_a`: centre `(500, 500, 250)`, normal `(1, 0, 0)`,
  slip vector `(0, 0, -1)`, displacement 50, `major_axis 1000`,
  `minor_axis 400`, `intermediate_axis 1000`. Data: `val = 0` on the plane
  `x = 500`, 5 x 5 points with `y, z` in `{100, 300, 500, 700, 900}` x
  `{100, 175, 250, 325, 400}`; normals `(1, 0, 0)` at 5 of them.
- Splay fault `fault_b`: plane through `P0 = (500, 400, 250)`, strike
  vector `(0.5, sqrt(3)/2, 0)`, normal `(sqrt(3)/2, -0.5, 0)`, slip
  `(0, 0, -1)`, displacement 20, centre `P0 + 200 x strike`,
  `major_axis 300`, `minor_axis 200`, `intermediate_axis 1000`. Data:
  `val = 0` at `P0 + t x strike + (0, 0, dz)` for `t` in `{100, 200, 300}`
  and `dz` in `{-150, 0, 150}`; normals at the 3 points with `dz = 0`.
  `model.create_and_add_fault(...)` for `fault_a` first, then `fault_b`,
  then `fault_b.builder.add_splay(model["fault_a"])` (recipe:
  `splays: [fault_a]` on `fault_b`).
- Foliation `strati` (`val = z`, horizons 150, 250, 350, 5 x 5 points with
  `x` in `{50, 150, 250, 350, 450}` and `y` in `{100, 300, 500, 700,
  900}`, footwall only, no faults); column with 4 units, boundaries 150,
  250, 350.
- Check `splay_trace_<y>` for `y` in `{700, 800}`: on the line `z = 250`,
  `y` fixed, `x` from 500 to 1000 (201 samples, first sign change, then
  bisection to `1e-6`), the zero of coordinate 0 of `fault_b`; truth `x =
  500 + (y - 400) x 0.5 / (sqrt(3) / 2)`; error <= 1.0 (`1e-3 s`).

Write the case with `python -m tests.model_golden.regenerate --write
--reason "spec 010 FR-012: fault network with a splay" --case
an_fault_splay`.

### D13. Tests (`tests/native_build/`)

| File | Content | Marker |
|---|---|---|
| `__init__.py` | empty | |
| `conftest.py` | fixture `native_build_on` (skip if `loop_model_core.NATIVE_MODEL_VERSION < 2`; sets `LoopStructuralConfig.native_model = True`, restores it); fixture `case_model(case_id, native)` that loads a case recipe and sets `_native_model_enabled` and `_native_build_enabled` | |
| `test_problem_inputs.py` | D4: `problem_inputs` rows and weights for each family; `_native.solve` gives the same field as before the refactor on the `fixture_20` data of `loop_interpolation_core` | |
| `test_restore_data.py` | FR-002: for `an_fault_throw` and the 94-fault model data of 3 features: native `restore_data` (through `build_features` reports) equals the Python `add_data_to_interpolator` data (`interpolator.data`) to `1e-9 s` | |
| `test_build.py` | US1: `an_flat_layers`, `an_dipping_plane`, `an_fault_throw`, `an_fault_tip`, `an_erosional_unconformity`: `compare_engines("python-build", "native-build", tier="re-solve", cases=[id])` passes; one `build_features` call for the model (a spy counts calls); order: a fault is built before the features that it acts on (report order) | |
| `test_splay.py` | C-004, FR-012: the native splay rows (node set and values) equal `interpolator._native_equality` of the Python build of `an_fault_splay` before the solve; `compare_engines(..., cases=["an_fault_splay"])` passes; a custom region function gives the Python build with setting `"splay region"` | |
| `test_update.py` | US2, FR-004, FR-005, SC-004 shape: build `an_fault_throw` plus one foliation (3 features); `regularisation x 1.1` on `strati` through `feature.builder.update_build_arguments`; `update()` builds only `strati` (reports); `warm_start` is true and `iterations` is less than a build from zero with the new weight; the result passes the re-solve tier against a model built from the start; a change through `feature.interpolator` (`interpolation_weights["cpw"]`) also makes the feature stale and rebuilt (FR-008) | |
| `test_unsupported.py` | US3, FR-007, SC-006: a `PositiveRegion` on `strati` of `an_fault_throw`: one log line names `strati` and `region` (a second `update()` after a change logs nothing new); re-solve tier passes; `solver="lu"` gives the Python build (`"solver"`); a `LambdaGeologicalFeature` and its dependents use Python | |
| `test_failure.py` | FR-009, edge cases: a job that raises (a spy makes `build_features` raise `RuntimeError`) leaves `evaluate_model` equal to the state before `update()`, and the next `update()` builds; a feature with no data raises the same error as the Python build; a solve with `solver_kwargs={"maxiter": 1}` logs the warning and keeps the OP5 rule | |
| `test_golden_010.py` | SC-001: `compare_engines("python-build", "native-build", tier="re-solve", stage="010")` passes | `golden_slow` |

Rust: `packages/loop_model_core/tests/model_build.rs`: tetrahedron port
(gradient of a linear function is exact); `restore_data` with no fault is
the identity; with one fault equals `chain.restore` and the tetra rule;
Kahn order and `Cycle`; warm start on an equal grid gives fewer iterations
and `warm_start: true`; a different grid gives `warm_start: false`;
orthogonal rows of a plane field; splay node selection on a two-fault
chain; a failed solve leaves `self` unchanged.

### D14. CI, docs and measurements

- `benchmarks/native_build/timing.py` (with `__init__.py`): `--baseline`
  (T001): the 94-fault model (`many_faults.build`) with `cg` and with
  `solver="native"`, the claudius model (`load_claudius`, as in
  `examples/claudius_fdi_comparison.py`) with both, the native build off;
  `--measure` (T022): the same models with the native build on, and the
  SC-004 case (the 94-fault model; `regularisation x 1.1` on `group_0`;
  `update()` time against the build from zero). Each time is the median of
  3 runs. Results in `specs/010-native-model-build/measurements.md` with
  the CPU, the thread settings and the commit.
- `.github/workflows/model-core-wheels.yml` and `.github/workflows/native.yml`:
  the path filters add `packages/loop_interpolation_core/**`; the smoke
  step builds one feature of 3 value points with `build_features`;
  `native.yml` runs `pytest tests/native_build -q`.
- `packages/loop_model_core/README.md`: the build section.
- `COMPAT.md`, `ROADMAP.md`: D7 keyword, write-back, D10 removal, OP2, OP6.

## Components and files

| Component | Files |
|---|---|
| C1 Native build (Rust) | `packages/loop_model_core/Cargo.toml`, `Cargo.lock`, `src/model/mod.rs`, `src/model/build.rs`, `src/model/restore_data.rs`, `src/model/constraints.rs`, `src/python.rs`, `tests/model_build.rs`, `README.md` |
| C2 Solver inputs (Python) | `packages/loop_interpolation/src/loop_interpolation/_native.py` |
| C3 Builder split and build glue | `LoopStructural/modelling/features/builders/_geological_feature_builder.py`, `LoopStructural/modelling/core/_native_build.py`, `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/core/geological_model.py`, `LoopStructural/modelling/features/_native_faults.py` |
| C4 Removal of the 007 per-call path | `LoopStructural/modelling/features/_native_faults.py`, `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/features/_geological_feature.py`, `LoopStructural/modelling/features/_base_geological_feature.py`, `LoopStructural/modelling/features/_evaluation.py`, `LoopStructural/modelling/features/fault/_fault_segment.py`, `tests/fault_evaluation/*` |
| C5 Tests and golden | `tests/native_build/*` (D13), `tests/model_golden/analytic.py`, `tests/model_golden/cases/an_fault_splay/*`, `tests/model_golden/engines.py`, `tests/model_golden/stages/010.yaml`, `tests/model_golden/stages/009.yaml`, `tests/native_model/test_golden_009.py` |
| C6 CI, docs, measurements | `.github/workflows/native.yml`, `.github/workflows/model-core-wheels.yml`, `COMPAT.md`, `ROADMAP.md`, `benchmarks/native_build/__init__.py`, `benchmarks/native_build/timing.py`, `specs/010-native-model-build/measurements.md` |

### Files

- `packages/loop_model_core/Cargo.toml`
- `packages/loop_model_core/Cargo.lock`
- `packages/loop_model_core/src/model/mod.rs`
- `packages/loop_model_core/src/model/build.rs`
- `packages/loop_model_core/src/model/restore_data.rs`
- `packages/loop_model_core/src/model/constraints.rs`
- `packages/loop_model_core/src/python.rs`
- `packages/loop_model_core/tests/model_build.rs`
- `packages/loop_model_core/README.md`
- `packages/loop_interpolation/src/loop_interpolation/_native.py`
- `LoopStructural/modelling/features/builders/_geological_feature_builder.py`
- `LoopStructural/modelling/core/_native_build.py`
- `LoopStructural/modelling/core/_native_model.py`
- `LoopStructural/modelling/core/geological_model.py`
- `LoopStructural/modelling/features/_native_faults.py`
- `LoopStructural/modelling/features/_geological_feature.py`
- `LoopStructural/modelling/features/_base_geological_feature.py`
- `LoopStructural/modelling/features/_evaluation.py`
- `LoopStructural/modelling/features/fault/_fault_segment.py`
- `tests/fault_evaluation/conftest.py`
- `tests/fault_evaluation/test_native_*.py` (the files that call the removed functions; T020 lists them)
- `tests/native_build/__init__.py`
- `tests/native_build/conftest.py`
- `tests/native_build/test_problem_inputs.py`
- `tests/native_build/test_restore_data.py`
- `tests/native_build/test_build.py`
- `tests/native_build/test_splay.py`
- `tests/native_build/test_update.py`
- `tests/native_build/test_unsupported.py`
- `tests/native_build/test_failure.py`
- `tests/native_build/test_golden_010.py`
- `tests/native_model/test_golden_009.py` (deleted)
- `tests/model_golden/analytic.py`
- `tests/model_golden/cases/an_fault_splay/recipe.yaml`
- `tests/model_golden/cases/an_fault_splay/data.csv`
- `tests/model_golden/cases/an_fault_splay/reference.npz`
- `tests/model_golden/cases/an_fault_splay/reference.json`
- `tests/model_golden/engines.py`
- `tests/model_golden/stages/009.yaml` (deleted)
- `tests/model_golden/stages/010.yaml`
- `.github/workflows/native.yml`
- `.github/workflows/model-core-wheels.yml`
- `COMPAT.md`
- `ROADMAP.md`
- `benchmarks/native_build/__init__.py`
- `benchmarks/native_build/timing.py`
- `specs/010-native-model-build/measurements.md`

Files that the tasks read and do not change:
`packages/loop_interpolation_core/src/*.rs`,
`packages/loop_model_core/src/fault/*.rs`,
`packages/loop_model_core/src/model/eval.rs`,
`LoopStructural/modelling/features/builders/_fault_builder.py`,
`LoopStructural/modelling/features/builders/_structural_frame_builder.py`,
`LoopStructural/modelling/core/_change_tracking.py`,
`LoopStructural/utils/_fault_block.py`,
`packages/loop_interpolation/src/loop_interpolation/_geological_interpolator.py`,
`packages/loop_interpolation/src/loop_interpolation/_discrete_interpolator.py`,
`benchmarks/fault_evaluation/many_faults.py`,
`tests/model_golden/compare.py`, `tests/model_golden/cases.py`,
`tests/model_golden/regenerate.py`, `.github/workflows/qgis-compat.yml`.

## Tests

- **Rust**: `cargo test --release` and `--features parallel` in
  `packages/loop_model_core` (D13 `model_build.rs` and the 007 and 009
  tests); `cargo test --release` in `packages/loop_interpolation_core`
  (no change expected).
- **Unit** (default run): `tests/native_build/` except
  `test_golden_010.py`; `tests/native_model/`; `tests/fault_evaluation/`.
- **Golden** (`golden_slow`): `test_golden_010.py` (SC-001).
- **Both switches** (SC-005): `pytest` with the native model on (default)
  and `LOOPSTRUCTURAL_NATIVE_MODEL=off`.
- **Measurements** (FR-010, SC-002 to SC-004):
  `benchmarks/native_build/timing.py`.

## Test commands

```text
cargo test --manifest-path packages/loop_model_core/Cargo.toml --release
cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel
cargo clippy --manifest-path packages/loop_model_core/Cargo.toml --all-targets --features python -- -D warnings
cargo fmt --manifest-path packages/loop_model_core/Cargo.toml --check
maturin develop --release -m packages/loop_model_core/Cargo.toml
pytest tests/native_build tests/native_model tests/fault_evaluation -q
pytest -m golden_slow tests/native_build -q
LOOPSTRUCTURAL_NATIVE_MODEL=off pytest -q
python -m benchmarks.native_build.timing --baseline --write specs/010-native-model-build/measurements.md
python -m benchmarks.native_build.timing --measure --write specs/010-native-model-build/measurements.md
ruff check LoopStructural packages
pytest
```

## Requirement coverage

| Requirement | Planned work |
|---|---|
| FR-001 | D2 to D6 (jobs for foliations and fault frames; unconformities are 009 regions of the base feature, built with it), D8, D9 |
| FR-002 | D3 `restore_data` (all rows of a feature in one native call), D6 step 4; `test_restore_data.py` |
| FR-003 | D6 step 2 (Kahn order over the read edges), D9 step 3; `test_build.py`, `model_build.rs` |
| FR-004 | D9 (only stale builders after `mark_stale` get jobs); `test_update.py` |
| FR-005 | D6 step 7 (warm start on an equal grid), report `warm_start`, `iterations`; `test_update.py`, `model_build.rs` |
| FR-006 | D4 (all families of the native solver), D6 steps 5 and 6 (frame rows, splay rows, C-004), D5 table (C-001: regions and inequality features use Python) |
| FR-007 | D5 `_NotNative`, `log_python_build`; D9 step 5; `test_unsupported.py` |
| FR-008 | D5 jobs are made from the builders on each build (OP1); D7 write-back keeps `builder` and `interpolator` filled; `test_update.py` |
| FR-009 | D6 (a failed build returns an error, `self` does not change), D9 step 8; `test_failure.py` |
| FR-010 | T001 (`timing.py --baseline`, median of 3, commit after 009); OP8 |
| FR-011 | D11 stage file `010.yaml` with `exclude_tags: [fold, p1, p2, region, inequality]` |
| FR-012 | D12 `an_fault_splay`; `010.yaml` holds it |
| SC-001 | `test_golden_010.py` (T019) |
| SC-002 | `timing.py --measure` against `0.05 x` the `cg` baseline (T022) |
| SC-003 | same, against `1.3 x` the native baseline (T022) |
| SC-004 | same, `update()` against `0.25 x` the build from zero (T022); shape test in `test_update.py` |
| SC-005 | T023: `pytest` on and off, `qgis-compat.yml` |
| SC-006 | `test_unsupported.py` |

No gap. OP5 fills a gap in the edge cases; OP9 fills FR-012.

## Risks

- **SC-002 and the Python part (OP7).** About 300 member builders run
  `prepare_native_job` (pandas, setup). If this is slow, SC-002 fails
  with a correct build. T022 reports the profile; the fix is a later
  change, not a new target.
- **Equal restore.** The native data restore must equal the Python order
  of `add_data_to_interpolator` (vectors over `with_cutters`, points over
  `restore_order`). `test_restore_data.py` compares the arrays before any
  solve, so a difference shows there and not only as a re-solve misfit.
- **Splay rows.** `frame_value` must give the same value as
  `FaultSegment.evaluate_value` and its members at the nodes.
  `test_splay.py` compares the rows directly.
- **Write-back.** After a native build the interpolator has the restored
  data and the field, but no sparse matrix. Code that reads the matrix of
  a built interpolator (none in the library; `_diagnostics.py` reads the
  data) sees none. `COMPAT.md` records it.
- **Removal scope (OP6).** D10 changes evaluation call sites after the
  gate. The full suite with both switches (T023) protects them.
- **Path dependency in the sdist.** If `maturin sdist` does not include
  `loop_interpolation_core`, T002 stops and reports.

## Handover

Spec 011 plans against this section.

**Native build (Rust, `loop_model_core::model::build`).**
`Model::build_features(&self, jobs: Vec<Job>, faults: Vec<FaultShell>,
threads) -> Result<(Model, Vec<BuildReport>), NativeBuildError>`. `Job {
target, name, grid, order, vector_order, data, inputs, orthogonal,
equality, warm_start, feature }`; `Target::{Feature, FaultMember}`;
`Inputs` mirrors `_native.problem_inputs`; `Reference`, `Orthogonal`,
`Equality`. The build uses `loop_interpolation_core::Problem` as a Rust
library (OP2). Spec 011 adds tetrahedral grids, fold rows and directional
terms as new `Grid` and `Job` variants and keeps this order, warm start and
report.

**Python.** `NativeModel.build_features(jobs, faults, threads)`,
`.restore(...)`, `feature_values(..., sides, restored)`,
`NATIVE_MODEL_VERSION = 2`. Job dict in D5. `_native.problem_inputs(...)`
(D4). `GeologicalFeatureBuilder.prepare_native_job(**kwargs)`,
`add_data_to_interpolator(restore=False)`. `_native_build.make_job`,
`make_fault_jobs`, `build`, `write_back`, `log_python_build`,
`_NotNative`. `GeologicalModel._native_build_enabled` (tests only).

**Python path.** The pure Python build and evaluation stay for C-002
features, for features with a setting of the D5 table and for an
installation without `loop-model-core`. The engines `python-build` and
`native-build` and `stages/010.yaml` are removed by spec 011 after its own
comparison passes (009 C-003).
