# Implementation plan: Native model core, stage 3: folds and tetrahedral meshes

**Feature**: `011-native-folds-and-meshes`
**Date**: 2026-12-02
**Spec**: [spec.md](spec.md)

<!-- A plan says HOW. Write in ASD-STE100 Simplified Technical English. -->

## Start condition

This spec starts after spec 010 is merged into `master` (order 012, 008,
009, 010, 011). The planner read the plans of 012, 008, 009 and 010 (not
built yet) and the code of this branch. Each name below that comes from
those plans (for example `Model::build_features`, `Job`, `_native_build.py`,
`prepare_native_job`, `compare_engines`) is the name of their Handover
sections. The first task (T001) stops if one of them is missing.

## Open points

Each open point has a default. The tasks use the default. No open point
blocks a task. The maintainer can change a default before the task starts.

| Id | Question | Default (used by the tasks) | Tasks that use it |
|---|---|---|---|
| OP1 | Does the native solver `loop_interpolation_core` support rows that are not structured-grid stencils? | No. The crate has only the matrix-free structured-grid `Problem` (stencils, trilinear rows). Add one generic module `sparse` to the crate: `SparseProblem`, a weighted least-squares problem with free sparse rows, solved with the existing `cg::conjugate_gradient_preconditioned` and a Jacobi preconditioner (D1). The crate has no mesh code: `loop-model-core` makes the mesh rows (D4) and gives them to `SparseProblem`. | T003, T009, T014 |
| OP2 | C-005 and FR-008 say `solver="lu"` and `damp=True`. In the code, `resolve_solver_choice` changes an unknown solver (also `"lu"`) to `"cg"` with a warning, and no code reads `damp`. The Python build always adds the ridge term `ridge_factor = 1e-8` (`add_ridge_regulatisation = True`). | A feature with `solver` equal to `None`, `"cg"`, `"native"` or a string that `resolve_solver_choice` changes to `"cg"` (for example `"lu"`) uses the native build. The ridge factor is the Python value: `_solver_pipeline.extract_ridge_options(solver_kwargs, interpolator.add_ridge_regulatisation, interpolator.ridge_factor)`, 0 when the ridge is off. `damp` is ignored, as today. This replaces 010 OP3 for these strings. `"lsmr"`, `"admm"` and a callable still use the Python build (`"solver"`). Reported as a spec problem. | T015, T019, T022 |
| OP3 | The profile fit stays in Python (C-004). The fit reads the restored data of the folded feature and evaluates the built fold frame. The 010 build restores the data in Rust, after Python has made the job. | A fold job restores its data in Python with the present `add_data_to_interpolator(restore=True)` before the fit, and the job has `"data_restored": true`, so Rust does not restore it again (D2). Pending jobs are built (flush) before Python prepares a folded job, so the fold frame exists in the snapshot. A fold job is one feature; the cost of the Python restore is small (one feature, not all faults). | T014, T022 |
| OP4 | FR-004: the source "mean of the intersection lineations" (`av_fold_axis`). | Python computes the mean with the present `set_fold_axis` (it evaluates the built frame through the native model) and sends it as a constant axis. The native model evaluates the two other kinds: a constant axis and a fitted axis rotation profile (D3). | T012, T022 |
| OP5 | Two `FoldEvent` classes exist. `LoopStructural.modelling.features.fold.FoldEvent` inverts `dgz` at all points when `invert_norm` is true. `loop_interpolation._fold_event.FoldEvent` inverts it only where `fold_direction . fold_axis < 0`. | Port `get_deformed_orientation` of the modelling class (the model factory makes it). A fold of another class uses the Python build with the setting `"fold class"`. | T012, T022 |
| OP6 | `P2Fold` uses `P2UnstructuredTetMesh` (an unstructured table, built from a box), not the structured P2 mesh. Its element search uses the AABB grid of `_aabb.py`. | Port the search of `UnStructuredTetMesh` with the same bucket grid and the same tie rule (D4.3). A test compares the element index of each point with Python, also for points on faces and nodes. | T011, T017 |
| OP7 | `Fault.frame` of 007 is `[GridField; 3]`. Can a fault frame of an FR-010 case use a tetrahedral mesh? | No change to faults: a fault frame stays on the structured grid. T001 lists the support of each fault frame of the FR-010 cases. If one is a mesh, T001 stops and reports. | T001 |
| OP8 | 009 C-003 and the 010 Handover: this stage removes the Python path of 010 after its own gate. | After the 011 gate passes (T024), remove: the 010 engines `python-build` and `native-build` (and `_build_engine`), `tests/model_golden/stages/010.yaml`, `tests/native_build/test_golden_010.py`, and the support-check rows of `_native_build.py` that send folds, meshes and `"lu"` to Python (D7). The pure Python build stays for C-002 features, regions, inequality data, constant norm, plain P2, a fault frame on a mesh, an installation without `loop-model-core` and `LOOPSTRUCTURAL_NATIVE_MODEL=off`. The Python fold interpolators of `loop_interpolation` stay (they are public classes). | T024, T025 |
| OP9 | FR-012 targets. | T001 measures the baselines (median of 3, no profiler, reference computer, commit after 010): the build of `examples/2_fold/plot_2_refolded_folds.py` (model part only) and the evaluation of 500 000 points of each of its features (`s2` coordinates 0 to 2, `s1` coordinates 0 to 2, `s0`). Targets: SC-002 = `0.25 x` the build median; SC-003 = `0.15 x` the evaluation median of the same feature, for each feature, all threads. | T001, T026 |
| OP10 | Story 1 needs the same-field tier for P2 fields. 012 writes the solved-field file only for `BaseStructuredSupport` supports (008 Handover). | Extend `save_solved_fields` and `load_solved_fields` to `P2UnstructuredTetMesh`: the file records `support.to_dict()` of the support and the node values; `load` makes the support from the dict and checks the node count (D9). | T016 |
| OP11 | How to prove that the native rows are the Python rows before a solve. | A test method `NativeModel.mesh_rows(job, threads) -> dict` returns the rows of each family (names of the Python `interpolator.constraints`) before the solve. The test compares them with the Python rows (D10). The method is not in the README; COMPAT.md records it as a test hook. | T014, T019 |
| OP12 | Which fold weights apply. The FOLD settings have top-level keys (`fold_orientation`, ...) and the map `fold_weights`. | The weights are the keyword values that `add_fold_constraints` gets in the Python build: `setup_with_fold_constraints` pops `fold_weights` from the setup keywords, and the defaults of the signature of `interpolator.add_fold_constraints` fill the missing keys (`inspect.signature`). A spy test proves it (D6). | T015 |

## Answers

(empty)

## Summary

Add tetrahedral meshes and folds to the native model of specs 009 and 010
in `loop-model-core`. A model feature field is a structured-grid field or a
tetrahedral field (P1 on `TetMesh`, P2 on `P2UnstructuredTetMesh`). The
native model finds the element of a point, and evaluates values and
gradients. A build job can be a mesh job: Rust makes the data rows, the
edge-jump and P2 regularisation rows and the fold rows (orientation, axis,
normalisation with the fold-norm sign check, three directional terms), and
solves them with a new sparse least-squares solver in
`loop_interpolation_core`. The fold geometry (fold axis, fold direction,
`dgz`) is evaluated natively from the fold frame fields and the built-in
rotation profiles, with the parameters of the Python fit. The profile fit,
the S-variogram and `av_fold_axis` stay in Python. A folded fold frame has
coordinate 0 on a mesh and coordinates 1 and 2 on the grid. `solver="lu"`
uses the native build with the Python ridge term. After the 008 comparison
passes, the 010 engines and gate are removed.

## Technical context

- Spec 010 (Handover): `Model::build_features(&self, jobs: Vec<Job>, faults:
  Vec<FaultShell>, threads) -> Result<(Model, Vec<BuildReport>),
  NativeBuildError>`; `Job { target, name, grid, order, vector_order, data,
  inputs, orthogonal, equality, warm_start, feature }`; `Target`, `Data`,
  `Table`, `Rows`, `Inputs`, `Grid`, `Reference`, `Orthogonal`, `Equality`,
  `FeatureShell`, `BuildReport`; `restore_data`; `constraints.rs`
  (orthogonal and splay rows). Python: `NativeModel.build_features(jobs,
  faults, threads)`, `.restore(...)`, `NATIVE_MODEL_VERSION = 2`,
  `_native.problem_inputs`, `_send`, `_core_settings`,
  `GeologicalFeatureBuilder.prepare_native_job(**kwargs)`,
  `add_data_to_interpolator(restore=...)`, `_native_build.make_job`,
  `make_fault_jobs`, `build`, `write_back`, `log_python_build`,
  `_NotNative`, `native_build_enabled`, `GeologicalModel._native_build_enabled`;
  engines `python-build`, `native-build` (`_build_engine`), stage file
  `010.yaml`.
- Spec 009 (Handover): `Model { chain, features: Vec<Option<Arc<Feature>>>,
  groups, bounds }`, `Feature { name, field: GridField, order, regions }`,
  `feature_values`, `feature_gradients`, `model_ids`, `model_gradients`;
  `_native_model.py` (`_State`, `_sync`, `_feature_spec`, `adopt`);
  revisions (`bump_revision`, `_revision`, `_TRACKED_ATTRIBUTES`,
  `mark_stale` with the fold-frame rule, `record_sources`,
  `source_objects`). 009 says that 011 adds fold frames and fold profiles to
  the bump points.
- Spec 008 (Handover): `Engine`, `register_engine`, `NotSupported`,
  `compare_engines(a, b, tier, stage)`, tiers `same-field` and `re-solve`
  (gradients have their own tolerance in the same-field tier), measure
  `analytic`, `cases_without_tags`, stage files, `an_fold` (the C-003
  sine-fold fallback, 008 OP1). For 011 FR-010: `exclude_tags: [region,
  inequality]`. The same-field tier is `not_supported` for P2 until 011
  extends the solved-field file (OP10).
- Spec 012 (Handover): FOLD settings (`fold_axis`, `av_fold_axis`,
  `axis_wl`, `limb_wl`, `*_calculate_wavelength`, `svario`,
  `axis_profile_type`, `limb_profile_type`, `invert_fold_norm`, the fold
  weights, `fold_weights` with `dgz_alignment` and `sample_rule`);
  `_recipe_io.save_solved_fields`, `load_solved_fields`.
- Solver crate `packages/loop_interpolation_core` (OP1): public `Problem`
  (structured grid only), `cg::conjugate_gradient_preconditioned(apply,
  precondition, rhs, x0, max_iter, tol) -> CgResult { x, iterations,
  residual_norm, converged }`, `Settings`, `SolveReport`, `CoreError`
  (`InvalidInput`, `Unsupported`, `NoConstraints`, `GridTooLarge`),
  `PAR_MIN_LEN`.
- Python fold code (read for the ports):
  - `DiscreteFoldInterpolator.add_fold_constraints` (P1): per element:
    `eg = get_element_gradients`, `vol = |det| / 6`; orientation rows
    `(d . eg) vol`, target 0; axis rows `(a . eg) vol`, target 0;
    normalisation rows `(dgz . eg) vol`, target `t * w_n * vol`; weight `w`
    of the family; three directional terms (`dgz`, fold direction, fold
    axis) at the face centres, through `minimise_edge_jumps(w, vector=...)`.
  - `P2FoldInterpolator.add_fold_constraints`: rows at the quadrature points
    of `tet_quadrature_points(nodes, elements, sample_rule)`
    (`centroid`, `gauss4`), `A = v . dN`, target 0 or `t` (not scaled by
    the weight), weight `w sqrt(q)`; no fold regularisation.
  - `resolve_fold_norm_target`: modes `none`, `warn`, `correct`; median of
    `dgz . n` at the normal data; below `-0.2`: warning; `correct` inverts.
  - `FoldedFeatureBuilder.build`: `constrained = fold_normalisation != 0`
    (normalisation weight 0: gradient data, not normal data);
    `set_fold_axis` (given, `av_fold_axis`, fitted axis profile with
    `axis_wl`); `set_fold_limb_rotation` (fitted limb profile, `limb_wl`,
    S-variogram); `cgw` default 0.
  - Profiles: angle `= degrees(arctan(f(s)))`. Fourier: `f = c0 + c1 cos(2
    pi s / w) + c2 sin(2 pi s / w)`. Trigonometric: `f = tan(h) sin(2 pi (s
    - origin) / wavelength) + tan(m)`, `h = (max - min) / 2`, `m = (max +
    min) / 2` (`inflectionpointangle_min`, `_max`). A parameter setter calls
    `notify_observers` (the builder becomes stale).
  - `add_constraints_to_least_squares`: drop NaN rows (`_drop_nan_rows`),
    divide each row with norm > 0 by its norm (also `B`), weight `w`;
    assembly `A w`, `b w` (`_assemble_explicit_constraint_matrix`).
- Supports: `TetMesh` (structured, 5 tetrahedra for each cell, masks
  `tetra_mask_even` and `tetra_mask` by the parity of `ix + iy + iz`,
  element `5 cell + j`; the search keeps the last `j` whose barycentric
  coordinates are all `>= -_BARYCENTRIC_TOLERANCE`; face table
  `shared_element_relationships`, `shared_elements`,
  `shared_element_norm`). `P2UnstructuredTetMesh` (10 nodes for each
  element, order `[v0..v3, e23, e03, e01, e12, e13, e02]`; AABB search;
  `get_quadrature_points`; `to_dict`).
- Measurements of the spec (profiled): element search 6.3 s and element
  gradients 1.9 s of a 22.5 s build; edge jumps 3.1 s.
- New names are free (`grep -rnw` in `LoopStructural`, `packages`, `tests`,
  `benchmarks`): `SparseProblem`, `TetraSupport`, `TetraField`,
  `SupportField`, `FieldEval`, `FoldSpec`, `FoldAxis`, `RotationProfile`,
  `fold_norm_target`, `mesh_rows`, `mesh_inputs`, `native-fold-build`,
  `python-fold-build`, `locate_points`, `_native_fold`. `TetraMesh` and
  `TetMesh` are used (Python), so the Rust types do not use them.
- The spec has no `arch-impact` block. The planner read the dependencies
  from the spec text (010, and through it 009, 008, 012).

## Constitution check

| Rule | Result | How the plan agrees |
|---|---|---|
| Merge gate: `pytest` and `ruff check LoopStructural packages` pass | Pass | Each task has a test command. T027 runs both gates with the native model on and off. |
| Numpy-style docstrings (`D`) and type hints (`ANN`) | Pass | Each new Python function has a numpy docstring and type hints. Rust items have doc comments, as in 007 to 010. |
| Lint target py39 | Pass | `from __future__ import annotations` in new modules; `typing.Optional`, `Dict` at run time. The wheels stay abi3-py39. |
| `ROADMAP.md` is the architecture reference | Pass | T027 records Stage 5 step 3 (this spec), OP1 (sparse solver), OP2 (`lu`), OP8 (removed Python path). |
| Stages ship independently testable and reversible | Pass | `LOOPSTRUCTURAL_NATIVE_MODEL=off` turns the native model off; the pure Python build stays (OP8). |
| Public `GeologicalModel` API is a hard boundary | Pass | No public type, method or argument changes. The fitted profiles and the S-variogram stay readable (FR-007). `feature.builder`, `feature.interpolator` and `fold` stay editable. Internal changes (mesh write-back, removed 010 engines, `"lu"` now native, test hook `mesh_rows`) have `COMPAT.md` entries (T027). |
| QGIS plugin stays separate | Pass | Not changed here. T027 runs `qgis-compat.yml`. |
| Specs live in `specs/NNN-name/` | Pass | This file. |
| Release-please per-package paths | Pass | No new package. `loop-interpolation-core` gets a `CHANGELOG.md` entry for the new module. |
| Principle VII (no feature that the spec does not need) | Pass | No native profile fit, S-variogram, intrusion, constant norm, plain P2, LU solver, fault frame on a mesh, region or inequality on a mesh, new public setting or new public method. |

## Design

### D1. Solver crate: sparse least squares (`loop_interpolation_core/src/sparse.rs`, OP1)

```rust
// src/lib.rs
pub mod sparse;
pub use sparse::SparseProblem;

// src/sparse.rs
/// A weighted linear least-squares problem with free sparse rows.
/// Minimises sum_r (w_r (a_r . x - b_r))^2 + ridge^2 |x|^2.
pub struct SparseProblem {
    dof: usize,
    row_ptr: Vec<usize>,   // CSR, len n_rows + 1
    cols: Vec<u32>,
    coefs: Vec<f64>,
    rhs: Vec<f64>,
    weights: Vec<f64>,
    ridge_factor: f64,     // default 1e-8, as Problem
    start: Option<Vec<f64>>,
    warnings: Vec<String>,
}

impl SparseProblem {
    /// `dof` > 0 and <= the `MAX_NODES` of `problem.rs`, else `InvalidInput` or `GridTooLarge`.
    pub fn new(dof: usize) -> Result<SparseProblem, CoreError>;
    /// Add rows of `width` entries. `cols` and `coefs` have `n * width`
    /// values (row-major), `rhs` and `weights` have `n`. Return the rows kept.
    pub fn add_rows(&mut self, name: &str, width: usize, cols: &[usize], coefs: &[f64],
                    rhs: &[f64], weights: &[f64]) -> Result<usize, CoreError>;
    pub fn set_ridge_factor(&mut self, ridge_factor: f64) -> Result<(), CoreError>;
    pub fn set_start(&mut self, x0: &[f64]) -> Result<(), CoreError>;
    pub fn n_rows(&self) -> usize;
    pub fn warnings(&self) -> &[String];
    pub fn solve(self, s: &Settings) -> Result<(Vec<f64>, SolveReport), CoreError>;
}
```

Rules:

1. `add_rows` uses the rules of `add_constraints_to_least_squares`: a row
   with a non-finite coefficient, target or weight is dropped (port of
   `_drop_nan_rows`; one warning `"<name>: <k> rows with NaN were
   dropped"`); a row whose norm (over the `width` entries as given, before
   equal columns are added) is more than 0 is divided by its norm,
   coefficients and target; a column `>= dof` gives `InvalidInput
   {constraint: "<name>[<row>]"}`. Equal columns in one row add (as the
   Python COO matrix).
2. `solve`: `Precision::F32` gives `Unsupported { setting: "precision" }`;
   no rows gives `NoConstraints`. Make the transposed matrix (CSC) once.
   Normal operator `y = A^T (w^2 (A x)) + ridge^2 x`, right side `A^T (w^2
   b)`, Jacobi diagonal `sum_r w_r^2 a_rc^2 + ridge^2` (after equal columns
   are added). Call `cg::conjugate_gradient_preconditioned(apply,
   precondition, rhs, start, s.max_iter, s.tol)`. Both products are row
   loops; with the feature `parallel` they use `par_iter` with
   `with_min_len(PAR_MIN_LEN)`.
3. `SolveReport { converged, iterations, residual: residual_norm,
   max_violation: 0.0, peak_bytes: <the CSR, CSC and 5 vectors>, warnings }`.

Test `tests/sparse.rs`: a 1D Laplacian with 2 value rows equals the dense
normal-equation solution (1e-8); a NaN row is dropped with the warning;
row normalisation; equal columns add; ridge 0 and 1e-3; `set_start` with
the solution gives 0 or 1 iterations; `F32` and no rows give errors.

### D2. Rust: mesh job types (`loop_model_core/src/model/build.rs`)

Add to the 010 types (nothing is renamed):

```rust
use crate::mesh::TetraSupport;
use crate::model::fold::FoldSpec;

pub struct Job {
    // ... the 010 fields ...
    /// None: a structured-grid job of 010. Some: a mesh job.
    pub mesh: Option<MeshJob>,
    /// True: `data` is already restored (fold jobs, OP3). D3 of 010 is skipped.
    pub data_restored: bool,
}

/// A job on a tetrahedral mesh. `Job.grid` holds the local frame of the mesh.
pub struct MeshJob {
    pub support: Arc<TetraSupport>,
    pub weights: MeshWeights,
    pub fold: Option<FoldJob>,
}

/// Interpolation weights of a P1 or P2 interpolator (`interpolation_weights`).
pub struct MeshWeights {
    pub cgw: f64, pub cpw: f64, pub npw: f64, pub gpw: f64, pub tpw: f64,
    /// P2 only: `interpolation_weights.get("steepness_weight", 0.01)`.
    pub steepness: f64,
    /// P2 only: `quadrature_points` of `minimise_edge_jumps` (None: support default).
    pub quadrature_points: Option<usize>,
}

pub enum Alignment { None, Warn, Correct }
pub enum SampleRule { Centroid, Gauss4 }

/// The fold weights (OP12). None: the family is not added.
pub struct FoldWeights {
    pub orientation: Option<f64>,
    pub axis: Option<f64>,
    pub normalisation: Option<f64>,
    pub norm: f64,
    /// P1 only (`fold_regularisation`).
    pub regularisation: Option<[f64; 3]>,
    pub alignment: Alignment,
    /// P2 only.
    pub sample_rule: SampleRule,
}

pub struct FoldJob { pub geometry: FoldSpec, pub weights: FoldWeights }
```

`Inputs` of 010 is not used by a mesh job, except `ridge_factor` and
`settings`. `BuildReport` does not change. `NativeBuildError` does not
change.

### D3. Rust: fold geometry (`src/model/fold.rs`)

```rust
/// A built-in fold rotation profile with the fitted parameters (C-004).
#[derive(Debug, Clone, PartialEq)]
pub enum RotationProfile {
    Fourier { c0: f64, c1: f64, c2: f64, w: f64 },
    Trigonometric { origin: f64, wavelength: f64, min: f64, max: f64 },
}
impl RotationProfile {
    /// Rotation angle in degrees at the frame coordinate `s`.
    pub fn angle(&self, s: f64) -> f64;
}

pub enum FoldAxis { Constant([f64; 3]), Rotation(RotationProfile) }

/// The fold of a folded feature (port of `FoldEvent`, modelling class, OP5).
pub struct FoldSpec {
    /// Fold frame coordinates 0 and 1 (model features).
    pub frame: [Reference; 2],
    /// Gradient scale of each frame coordinate (as `evaluate_gradient`).
    pub scale: [f64; 2],
    pub axis: FoldAxis,
    pub limb: RotationProfile,
    pub invert_norm: bool,
}

/// The fold directions at world points: fold direction, fold axis, dgz (world, one row each).
pub fn deformed_orientation(view: &Model, fold: &FoldSpec, points: &[[f64; 3]], threads: usize)
    -> (Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<[f64; 3]>);

/// Port of `resolve_fold_norm_target`. Returns the target and an optional warning.
pub fn fold_norm_target(view: &Model, fold: &FoldSpec, normals: &[[f64; 6]], fold_norm: f64,
                        alignment: Alignment, threads: usize) -> (f64, Vec<String>);
```

- `angle`: `degrees(atan(f(s)))` with the D-context functions; NaN `s`
  gives NaN.
- `deformed_orientation` is the port of `get_fold_axis_orientation` and
  `get_deformed_orientation` of `LoopStructural.modelling.features.fold.FoldEvent`,
  with the same divisions (no guard: a zero norm gives NaN, as Python).
  The frame values and gradients come from `view.feature_values` and
  `view.feature_gradients` of 009 (with the regions and restore order of
  the frame feature, as Python `evaluate_value` and `evaluate_gradient`),
  with `fold.scale`. The Rodrigues matrix is the port of `rot_mat`.
- `fold_norm_target`: the median of `dgz . n` over the valid rows (finite,
  norm > 1e-12), the `-0.2` rule and the two warning texts of Python.
- `view` is a `Model` made from the work copy of `build_features` (the
  `Arc`s of `chain` and `features`), so a frame built earlier in the same
  call is used.

### D4. Rust: meshes and fields (`src/mesh/`)

#### D4.1 Types

```rust
// src/lib.rs: pub mod mesh;
// src/mesh/mod.rs
pub mod tetra; pub mod p2; pub mod field;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Order { P1, P2 }

/// How to find the element of a point.
#[derive(Debug, Clone, PartialEq)]
pub enum Search {
    /// `TetMesh`: cells of 5 tetrahedra, element `5 * cell + j`.
    Cells { origin: [f64; 3], nsteps_cells: [usize; 3], step_vector: [f64; 3] },
    /// `UnStructuredTetMesh`: buckets of a regular grid (OP6).
    Buckets { origin: [f64; 3], nsteps: [usize; 3], step_vector: [f64; 3],
              starts: Vec<u32>, items: Vec<u32> },
}

/// Shared faces of neighbour elements (edge-jump rows).
#[derive(Debug, Clone, PartialEq)]
pub struct Faces {
    pub pairs: Vec<[u32; 2]>,        // shared_element_relationships
    pub nodes: Vec<[u32; 3]>,        // shared_elements
    pub normals: Vec<[f64; 3]>,      // shared_element_norm
    /// P2: points (n_faces x q x 3, local) and weights (n_faces x q) of `get_quadrature_points`.
    pub quadrature: Option<(usize, Vec<f64>, Vec<f64>)>,
}

/// A tetrahedral mesh in the local frame.
#[derive(Debug, Clone)]
pub struct TetraSupport {
    pub order: Order,
    pub nodes: Vec<[f64; 3]>,
    /// 4 (P1) or 10 (P2) node indices for each element, Python order.
    pub elements: Vec<u32>,
    pub search: Search,
    /// None for a field that is only evaluated.
    pub faces: Option<Faces>,
    pub local_origin: Option<[f64; 3]>,
    pub local_rotation: Option<[[f64; 3]; 3]>,
    /// Hash of nodes, elements and search (warm start check).
    pub digest: u64,
}

pub struct Location { pub element: usize, pub bary: [f64; 4] }

impl TetraSupport {
    pub fn n_elements(&self) -> usize;
    pub fn width(&self) -> usize;                              // 4 or 10
    pub fn element(&self, e: usize) -> &[u32];
    /// Local point; None: outside (NaN result).
    pub fn locate(&self, p: [f64; 3]) -> Option<Location>;
    /// Shape function values (first `width` entries are used).
    pub fn shape(&self, e: usize, p: [f64; 3]) -> [f64; 10];
    /// Shape function derivatives, local frame.
    pub fn shape_derivatives(&self, e: usize, p: [f64; 3]) -> [[f64; 3]; 10];
    pub fn barycentre(&self, e: usize) -> [f64; 3];
    pub fn volume(&self, e: usize) -> f64;                     // |det| / 6
}
```

#### D4.2 P1 (`tetra.rs`)

- `locate` with `Search::Cells`: port of `_get_element_for_location_block`
  for one point: the cell of the point (`position_to_cell_index`, outside
  the box: None), the 5 elements `5 cell + j` (the index rule of
  `tetra_global_index`), barycentric coordinates by the triple products of
  Python, keep the last `j` with all coordinates `>=
  -_BARYCENTRIC_TOLERANCE` (the same constant). The element nodes come
  from `elements` (the Python `get_elements()` table).
- `shape` = barycentric coordinates; `shape_derivatives` = the element
  gradients (port of `get_element_gradients`, constant in the element).
- `locate_points(support, points, threads) -> Vec<Option<Location>>`: map
  in `pool::pool(threads)` with `par_iter` above `PAR_MIN_POINTS`.

#### D4.3 P2 (`p2.rs`, OP6)

- `Search::Buckets`: Python sends the bucket grid of the AABB of the
  support (`_aabb.py`); Rust fills `starts` and `items` with the rule of
  `_aabb.py` (an element is in each bucket that its bounding box touches).
  `locate`: the candidates of the bucket of the point, in the order of
  `items`; the element is chosen with the tie rule of
  `UnStructuredTetMesh.evaluate_shape` (the task reads it and keeps it).
- `shape`, `shape_derivatives`: port of `P2UnstructuredTetMesh.evaluate_shape`
  and `_evaluate_shape_derivatives_valid` (node order `[v0..v3, e23, e03,
  e01, e12, e13, e02]`). `shape_d2(e) -> [[f64; 10]; 6]`: port of
  `evaluate_shape_d2` (for `minimise_grad_steepness`).
- `tet_quadrature(rule) -> &'static [([f64; 4], f64)]`: port of
  `_quadrature.tet_quadrature` (`centroid`, `gauss4`, weights sum to 1).

#### D4.4 Fields (`field.rs`)

```rust
/// Evaluation of a scalar field at local points.
pub trait FieldEval {
    fn value(&self, p: [f64; 3]) -> f64;
    fn gradient(&self, p: [f64; 3]) -> [f64; 3];
}
impl FieldEval for GridField { /* the 007 methods */ }

pub struct TetraField { pub support: Arc<TetraSupport>, pub values: Vec<f64> }
impl FieldEval for TetraField { /* locate, then sum of shape x values; outside: NaN */ }

pub enum SupportField { Grid(GridField), Tetra(TetraField) }
impl FieldEval for SupportField { /* dispatch */ }
```

- `TetraField` value and gradient are the ports of `TetMesh.evaluate_value`
  and `evaluate_gradient` (P1) and of `P2UnstructuredTetMesh.evaluate_value`
  and `evaluate_gradient` (P2). The local frame conversion is the 007 rule
  of `GridField` (`local_origin`, `local_rotation`).
- 009 `Feature.field` becomes `SupportField`. `gradient::feature_gradient_threads`,
  `Model::feature_value`, `feature_values`, `feature_gradients`,
  `model_ids`, `model_gradients` and the 010 orthogonal rows become
  generic over `F: FieldEval` or take `&SupportField`. Their rules do not
  change. `Fault.frame` stays `[GridField; 3]` (OP7).

### D5. Rust: mesh rows (`src/model/mesh_rows.rs`)

```rust
/// One named family of rows, before `SparseProblem::add_rows`.
pub struct RowBlock { pub name: String, pub width: usize, pub cols: Vec<usize>,
                      pub coefs: Vec<f64>, pub rhs: Vec<f64>, pub weights: Vec<f64> }

/// All rows of a mesh job (data in the local frame, restored).
pub fn mesh_rows(view: &Model, job: &Job, mesh: &MeshJob, data: &Data, threads: usize)
    -> (Vec<RowBlock>, Vec<String>);
```

The names are the names of the Python `interpolator.constraints` (D10
compares them). The order of the blocks is the order of the Python setup.
Each row is a port; the task reads the Python function and keeps its
row order, columns, targets and weights.

| Block (name) | Order | Port of | Rule |
|---|---|---|---|
| `edge jump` | P1 | `P1Interpolator.minimise_edge_jumps(cgw)` | for each face: `[n . Dt, -n . Dn]`, columns the nodes of the 2 elements, target 0, weight `cgw`; skipped if `cgw <= 0` |
| `shared element jump cp<i>` | P2 | `P2Interpolator.minimise_edge_jumps(cgw, quadrature_points)` | one block for each face quadrature point `i`, weight `cgw x weight[:, i]`; skipped if `cgw <= 0` |
| steepness block | P2 | `P2Interpolator.minimise_grad_steepness(w=steepness)` | the name and rows of Python; only if `cgw > 0` |
| `gradient` | both | `DiscreteInterpolator.add_gradient_constraints(gpw)` | Python rows |
| `norm` | P1 | `P1Interpolator.add_norm_constraints(npw)` | 3 rows for each point (one for each axis), target the normal component, weight `npw x w_point` |
| `norm` | P2 | `P2Interpolator.add_norm_constraints(npw)` | Python rows |
| `value` | P1, P2 | `add_value_constraints(cpw)` of the class | shape values, target `v`, weight `cpw x w_point` |
| `tangent` | both | `DiscreteInterpolator.add_tangent_constraints(tpw)` | Python rows |
| `fold orientation`, `fold axis`, `fold normalisation` | P1 | `DiscreteFoldInterpolator.add_fold_constraints` | at each element barycentre; columns the element nodes; D-context rules; the target of the normalisation from `fold_norm_target` |
| `fold regularisation 1` to `3` | P1 | `add_directional_regularisation` + `minimise_edge_jumps(w, vector=...)` | vectors: `dgz`, fold direction, fold axis at the face centres (`get_regularisation_sample_points`, world, then local); a term with weight 0 is skipped |
| `fold orientation`, `fold axis`, `fold normalisation` | P2 | `P2FoldInterpolator.add_fold_constraints` | at the quadrature points of `sample_rule`; weight `w sqrt(q)`; non-finite rows dropped with the Python warning text |

Points outside the mesh are dropped (the `inside` mask of Python). The
gradient, normal and tangent rows use the restored data of `data`. With the
feature `parallel`, the rows of each block are made in parallel (fixed
output order).

### D6. Rust: the build of a mesh job (`build.rs`, `Model::build_features`)

The 010 steps (order, warm start, result rule, store) do not change. For a
job with `mesh: Some(m)`:

1. Step 4 of 010: `data = if job.data_restored { job.data } else {
   restore_data(...) }` (the same for a grid job).
2. `view = Model { chain, features, groups, bounds }` (work copy).
3. `(blocks, warnings) = mesh_rows(&view, job, m, &data, threads)`; the
   warnings go to the report.
4. `SparseProblem::new(m.support.nodes.len())`, `add_rows` for each block,
   `set_ridge_factor(inputs.ridge_factor.unwrap_or(1e-8))`.
5. Warm start (FR-009): the previous field of the target is a
   `SupportField::Tetra` with the same `support.digest`, and
   `job.warm_start`: `set_start(&previous.values)`.
6. `solve(&inputs.settings)`. `CoreError` gives `NativeBuildError::Solve`.
   The 010 result rule (OP5 of 010) applies.
7. Store `Feature { field: SupportField::Tetra(TetraField { support,
   values }), .. }`.

The order of 010 (Kahn) gets one more edge: a fold job comes after the jobs
of its `FoldSpec.frame` references.

### D7. Python: jobs (`LoopStructural/modelling/core/_native_build.py`)

Support check rows of `make_job` (010 D5) that change:

| Check (010) | 011 |
|---|---|
| The builder is not a `GeologicalFeatureBuilder` or has `fold` (`"feature type"`, `"fold"`) | A `FoldedFeatureBuilder` is native. `"fold"` is removed. `"feature type"` stays for Python-function features and intrusions. |
| `solver` | OP2 rule. |
| `_native.check_supported` (structured grid only) | A mesh interpolator uses `_native.mesh_inputs` (D8) and its checks. |

New checks (setting name in quotes): the interpolator is not `P1Interpolator`,
`DiscreteFoldInterpolator` or `P2FoldInterpolator` on `TetMesh` or
`P2UnstructuredTetMesh` (`"interpolator class"`; constant norm and plain P2,
C-001); a profile that is not Fourier series or trigonometric (`"fold
profile"`, C-002); the fold is not the modelling `FoldEvent` (`"fold
class"`, OP5); `mask_fn` given (`"fold mask"`); a fault frame on a mesh
(`"fault support"`, OP7); a fold frame member with no native entry and not
in this run (`"dependency <name>"`).

Job dict additions:

```json
{
  "data_restored": true,
  "mesh": {
    "support": {
      "order": 1,
      "nodes": "<float64 (n, 3), local>",
      "elements": "<int64 (m, 4 or 10)>",
      "search": {"cells": {"origin": [0, 0, 0], "nsteps_cells": [20, 20, 10], "step_vector": [50, 50, 50]}},
      "faces": {"pairs": "<int64 (k, 2)>", "nodes": "<int64 (k, 3)>", "normals": "<float64 (k, 3)>",
                "quadrature": null},
      "local_origin": null, "local_rotation": null
    },
    "weights": {"cgw": 0.0, "cpw": 1.0, "npw": 1.0, "gpw": 1.0, "tpw": 1.0,
                "steepness": 0.01, "quadrature_points": null},
    "fold": {
      "frame": [{"feature": 4}, {"feature": 5}],
      "scale": [2.5, 2.5],
      "axis": {"constant": [0.0, 1.0, 0.0]},
      "limb": {"type": "FOURIER_SERIES", "c0": 0.1, "c1": 0.2, "c2": 0.9, "w": 400.0},
      "invert_norm": false,
      "weights": {"orientation": 10.0, "axis": 10.0, "normalisation": 1.0, "norm": -1.0,
                  "regularisation": [0.1, 0.01, 0.01], "alignment": "warn", "sample_rule": "gauss4"}
    }
  }
}
```

- `search` for P2: `{"buckets": {"origin", "nsteps", "step_vector"}}` from
  the AABB grid of the support. `quadrature` for P2: `{"points": float64
  (k, q, 3), "weights": float64 (k, q)}` from `support.get_quadrature_points(**qp)`.
- `axis`: `{"constant": [...]}` (given or `av_fold_axis`, OP4) or
  `{"rotation": <profile dict>}`. A trigonometric profile dict: `{"type":
  "TRIGONOMETRIC", "origin", "wavelength", "inflectionpointangle_min",
  "inflectionpointangle_max"}`.
- `scale`: the value that `GeologicalFeature.evaluate_gradient` uses for
  each frame coordinate when `element_scale_parameter` is `None` (as 010
  `Orthogonal.scale`).
- `faces` is `null` in a field dict for evaluation only (D9).
- `"data_restored"`: true for a fold job (OP3), false otherwise.

Frames (fold frames and folded fold frames): `make_frame_jobs(frame:
StructuralFrame, state, indices) -> list[dict]` gives 3 jobs, one for each
member, target `{"feature": i}` (the 009 index of the member; a new member
gets the next free index). Member 0 can be a mesh job (with a fold for a
folded fold frame); members 1 and 2 are grid jobs with the orthogonal rows
of 010 (`reference: {"feature": <member 0>}`), so one frame uses two
supports (FR-002).

`update()` (010 D9) gets one rule: before Python prepares a fold job, it
builds the pending jobs (flush), so the frame is in the snapshot for the
fit (OP3).

Write-back (010 `write_back`): for a mesh job, `interpolator.c = values`
(read only); `interpolator.data` is written only when `data_restored` is
false; the other flags as 010.

### D8. Python: inputs of a mesh interpolator (`loop_interpolation/_native.py`)

```python
def mesh_inputs(interpolator, setup_kwargs: dict, solver_kwargs: dict, tol: float | None) -> dict:
    """Return the weights, fold weights, ridge factor and settings of a P1 or P2 interpolator."""
```

- It runs the weight steps of `setup_interpolator` of the class without
  rows: `resolve_regularisation_config`, `_apply_isotropic_regularisation_weight(..., ("cgw",))`,
  `_apply_interpolation_weight_kwargs(..., skip_keys=(...))`, as the class
  does. It raises `NotImplementedError` (010 `_unsupported`) for:
  directional regularisation terms in the setup keywords
  (`"directional_regularisation"`), `use_regularisation_weight_scale`,
  `operators`, `region`, inequality or interface data
  (`"inequality"`, `"interface"`), a `wtfunc` (`"steepness_wtfunc"`).
- `fold`: for a fold interpolator, the dict of D7 `weights` (OP12):
  `fold_weights = setup_kwargs.get("fold_weights", {})`, missing keys from
  `inspect.signature(interpolator.add_fold_constraints)`; an unknown key
  raises `NotImplementedError` with the key. `None` for P1.
- `ridge_factor`: OP2. `settings`: `_core_settings` of 010.
- Result: `{"weights": {...}, "fold_weights": {...} | None, "ridge_factor":
  float, "settings": {...}}`.

### D9. Python: fields, revisions and solved fields

- `_native_model._feature_spec` (009): a feature whose interpolator passes
  the class check of D7 gets `field = _mesh_field(interpolator)`: the D7
  support dict with `"faces": null` and `"values": float64 (n_nodes,)`.
  `NativeModel(spec)` and `.updated(...)` parse it (D11).
- Revisions (009 Handover): `BaseFoldRotationAngleProfile.notify_observers`
  calls `bump_revision` on the profile (`_revision`); the modelling
  `FoldEvent` gets `_TRACKED_ATTRIBUTES = ("foldframe", "fold_axis",
  "fold_axis_rotation", "fold_limb_rotation", "invert_norm")` and the 009
  `__setattr__` bump. `_change_tracking.source_objects` adds, for a feature
  whose builder has `fold`: the fold, its two profiles, and the members of
  its fold frame. So a change of a profile or of the fold weights makes
  the feature stale (spec edge case).
- Solved-field file (OP10, `_recipe_io.py`): `save_solved_fields` accepts a
  `P2UnstructuredTetMesh` support and writes `support.to_dict()` (JSON in
  the npz) and the node values; `load_solved_fields` makes the support with
  `SupportFactory.from_dict`, checks the node count, and sets the values.
  The file version stays 1 (a new optional key).

### D10. Row parity hook (OP11)

`NativeModel.mesh_rows(job: dict, threads: int) -> dict[str, dict]`: parse
one job (D7), make the view of the snapshot, return `{name: {"width",
"cols": int64 (r, width), "coefs": float64 (r, width), "rhs": float64 (r,),
"weights": float64 (r,)}}` after the normalisation of D1 rule 1 (so the
result equals the Python `constraints[name]` matrix rows, `b` and `w`).

### D11. Rust: Python class (`src/python.rs`)

- `NATIVE_MODEL_VERSION == 3`;
  `_native_model.REQUIRED_NATIVE_MODEL_VERSION = 3`.
- The field parser accepts the 007 grid dict or the D7 support dict with
  `values` (closed keys). The job parser accepts `mesh` and
  `data_restored` (default false). `order` is 1 or 2; `elements` width 4
  or 10; `search` has one key, `cells` or `buckets`.
- `mesh_rows` (D10). Errors: `ValueError` with the key name.

### D12. Spec 008 engines and stage file (FR-010, SC-001)

At the end of `tests/model_golden/engines.py`:

```python
def _fold_engine(name: str, native: bool) -> Engine:
    """Load the recipe and build it with the native model on or off (spec 011)."""
    def build(path: Path, solved_fields: bool) -> GeologicalModel:
        if native and getattr(importlib.import_module("loop_model_core"), "NATIVE_MODEL_VERSION", 0) < 3:
            raise NotSupported("loop_model_core has no native fold build")
        model = GeologicalModel.load_recipe(path, solved_fields=solved_fields)
        model._native_model_enabled = native
        model._native_build_enabled = native
        if not solved_fields:
            model.update()
        return model
    return Engine(name, build)

register_engine(_fold_engine("python-fold-build", False))
register_engine(_fold_engine("native-fold-build", True))
```

`tests/model_golden/stages/011.yaml`:

```yaml
stage: "011"
exclude_tags: [region, inequality]
cases: [<cases_without_tags(["region", "inequality"]) at the time of the task, sorted>]
```

Gates: `compare_engines("python-fold-build", "native-fold-build",
tier="re-solve", stage="011")` (SC-001, story 2, with the `analytic`
measure of `an_fold`) and `tier="same-field", stage="011"` (story 1,
FR-011). If a case of the list has a Python-function feature or profile or
an intrusion (FR-010), the task stops and reports it.

### D13. Tests (`tests/native_folds/`)

| File | Content | Marker |
|---|---|---|
| `__init__.py` | empty | |
| `conftest.py` | fixture `native_fold_on` (skip if `NATIVE_MODEL_VERSION < 3`; sets `LoopStructuralConfig.native_model = True`, restores it); factory `case_model(case_id, native)` (as 010 `case_model`) | |
| `test_mesh_inputs.py` | D8 weights for P1, DFI, P2Fold; OP12 spy: the fold weights equal the arguments that `add_fold_constraints` gets in the Python build; each rejected setting raises with its name | |
| `test_mesh_eval.py` | US1, FR-001, FR-011: P1 and P2 fields of `an_fold` and of a small mesh: native `feature_values` and `feature_gradients` equal Python (values `1e-8 s`, gradients `1e-6 |g|`), same NaN points; element index equal to Python for random points, face points and node points (OP6) | |
| `test_solved_fields_p2.py` | OP10: save and load a P2 fold model; values equal; a changed node count raises | |
| `test_fold_rows.py` | D5, D10: for P1 (DFI, `an_fold`), P2 (`gauss4`, `centroid`) and a faulted fold (the 003 `faulted_fold` model): each block of `mesh_rows` equals `interpolator.constraints[name]` of the Python setup (`1e-10`); `fold_normalisation = 0` gives gradient rows, not normal rows; `dgz_alignment="correct"` with inverted normals inverts the target and logs the warning | |
| `test_profiles.py` | US3, FR-006, FR-007: Fourier and trigonometric profiles: the native `angle` equals the Python profile at 100 points (`1e-12`); after a native build, `fold_limb_rotation.params`, `fold_axis_rotation.params` and `svario` are equal to the Python build; too few data gives the Python error | |
| `test_build_folds.py` | US2: `an_fold`, a P2 fold case and the folded fold frame case: re-solve tier passes; one native call for each flush (spy); a folded fold frame has member 0 on a mesh and members 1, 2 on the grid | |
| `test_update_folds.py` | FR-009: a change of `c1` of the limb profile, or of `fold_weights`, makes the feature stale and only it and its dependents are built; warm start on an equal mesh; a failed build keeps the last snapshot; a thread reads during an `update()` | |
| `test_lu_ridge.py` | C-005, OP2: `solver="lu"` and `damp=True` (the `s2` frame of the refolded case): native build, ridge factor `1e-8`, re-solve tier passes; `"lsmr"` uses the Python build | |
| `test_golden_011.py` | SC-001: the two gates of D12 | `golden_slow` |
| `test_examples_011.py` | SC-004: each `ex_` case of `1_basic`, `2_fold`, `3_fault` of the 011 stage list builds with the native engine and the log has no line "uses the Python build" | `golden_slow` |

Rust: `packages/loop_model_core/tests/mesh_eval.rs` (P1 locate and tie
rule on a 2 x 2 x 2 cell mesh, outside gives None, linear field exact
value and gradient, P2 quadratic field exact, bucket search) and
`tests/fold_build.rs` (profile angles; constant-axis fold on a plane frame
gives the expected directions; norm target `-0.2` rule; a P1 job of 20
value points solves; fold job order after its frame; warm start on an
equal digest).

### D14. Removal of the Python path of 010 (OP8, after T024)

- `tests/model_golden/engines.py`: delete `_build_engine` and the two
  `register_engine` lines of 010.
- Delete `tests/model_golden/stages/010.yaml` and
  `tests/native_build/test_golden_010.py`.
- `_native_build.py`: delete the 010 support rows of D7 that this stage
  replaced. The other Python paths stay (OP8).

### D15. CI, docs and measurements

- `benchmarks/native_folds/timing.py` (with `__init__.py`): `--baseline`
  (T001: the refolded-fold model of `examples/2_fold/plot_2_refolded_folds.py`,
  model part only, built with the state after 010; the evaluation of 500 000
  points in the box (seed 0) for each feature); `--measure` (T026: the
  same with the native fold build). Median of 3 runs. Results in
  `specs/011-native-folds-and-meshes/measurements.md` with the CPU, the
  thread settings and the commit.
- `.github/workflows/native.yml`: run `pytest tests/native_folds -q` and
  `cargo test --release` in `packages/loop_interpolation_core`.
- `packages/loop_model_core/README.md`: meshes and folds;
  `packages/loop_interpolation_core/README.md` and `CHANGELOG.md`:
  `SparseProblem`.
- `COMPAT.md`, `ROADMAP.md`: OP1, OP2, OP8, D9, D10.

## Components and files

| Component | Files |
|---|---|
| C1 Sparse solver (Rust) | `packages/loop_interpolation_core/src/sparse.rs`, `src/lib.rs`, `tests/sparse.rs`, `README.md`, `CHANGELOG.md` |
| C2 Meshes and fields (Rust) | `packages/loop_model_core/src/lib.rs`, `src/mesh/mod.rs`, `src/mesh/tetra.rs`, `src/mesh/p2.rs`, `src/mesh/field.rs`, `src/fault/gradient.rs`, `src/model/mod.rs`, `src/model/eval.rs`, `src/model/constraints.rs`, `tests/mesh_eval.rs` |
| C3 Fold and mesh build (Rust) | `packages/loop_model_core/src/model/fold.rs`, `src/model/mesh_rows.rs`, `src/model/build.rs`, `src/python.rs`, `tests/fold_build.rs`, `README.md` |
| C4 Python glue | `packages/loop_interpolation/src/loop_interpolation/_native.py`, `LoopStructural/modelling/core/_native_build.py`, `LoopStructural/modelling/core/_native_model.py`, `LoopStructural/modelling/core/_change_tracking.py`, `LoopStructural/modelling/core/_recipe_io.py`, `LoopStructural/modelling/features/builders/_folded_feature_builder.py`, `LoopStructural/modelling/features/fold/_fold.py`, `LoopStructural/modelling/features/fold/fold_function/_base_fold_rotation_angle.py` |
| C5 Tests and golden | `tests/native_folds/*` (D13), `tests/model_golden/engines.py`, `tests/model_golden/stages/011.yaml`, `tests/model_golden/stages/010.yaml` (deleted), `tests/native_build/test_golden_010.py` (deleted) |
| C6 CI, docs, measurements | `.github/workflows/native.yml`, `COMPAT.md`, `ROADMAP.md`, `benchmarks/native_folds/__init__.py`, `benchmarks/native_folds/timing.py`, `specs/011-native-folds-and-meshes/measurements.md` |

### Files

- `packages/loop_interpolation_core/src/sparse.rs`
- `packages/loop_interpolation_core/src/lib.rs`
- `packages/loop_interpolation_core/tests/sparse.rs`
- `packages/loop_interpolation_core/README.md`
- `packages/loop_interpolation_core/CHANGELOG.md`
- `packages/loop_model_core/src/lib.rs`
- `packages/loop_model_core/src/mesh/mod.rs`
- `packages/loop_model_core/src/mesh/tetra.rs`
- `packages/loop_model_core/src/mesh/p2.rs`
- `packages/loop_model_core/src/mesh/field.rs`
- `packages/loop_model_core/src/fault/gradient.rs`
- `packages/loop_model_core/src/model/mod.rs`
- `packages/loop_model_core/src/model/eval.rs`
- `packages/loop_model_core/src/model/constraints.rs`
- `packages/loop_model_core/src/model/fold.rs`
- `packages/loop_model_core/src/model/mesh_rows.rs`
- `packages/loop_model_core/src/model/build.rs`
- `packages/loop_model_core/src/python.rs`
- `packages/loop_model_core/tests/mesh_eval.rs`
- `packages/loop_model_core/tests/fold_build.rs`
- `packages/loop_model_core/README.md`
- `packages/loop_interpolation/src/loop_interpolation/_native.py`
- `LoopStructural/modelling/core/_native_build.py`
- `LoopStructural/modelling/core/_native_model.py`
- `LoopStructural/modelling/core/_change_tracking.py`
- `LoopStructural/modelling/core/_recipe_io.py`
- `LoopStructural/modelling/features/builders/_folded_feature_builder.py`
- `LoopStructural/modelling/features/fold/_fold.py`
- `LoopStructural/modelling/features/fold/fold_function/_base_fold_rotation_angle.py`
- `tests/native_folds/__init__.py`
- `tests/native_folds/conftest.py`
- `tests/native_folds/test_mesh_inputs.py`
- `tests/native_folds/test_mesh_eval.py`
- `tests/native_folds/test_solved_fields_p2.py`
- `tests/native_folds/test_fold_rows.py`
- `tests/native_folds/test_profiles.py`
- `tests/native_folds/test_build_folds.py`
- `tests/native_folds/test_update_folds.py`
- `tests/native_folds/test_lu_ridge.py`
- `tests/native_folds/test_golden_011.py`
- `tests/native_folds/test_examples_011.py`
- `tests/model_golden/engines.py`
- `tests/model_golden/stages/011.yaml`
- `tests/model_golden/stages/010.yaml` (deleted)
- `tests/native_build/test_golden_010.py` (deleted)
- `.github/workflows/native.yml`
- `COMPAT.md`
- `ROADMAP.md`
- `benchmarks/native_folds/__init__.py`
- `benchmarks/native_folds/timing.py`
- `specs/011-native-folds-and-meshes/measurements.md`

Files that the tasks read and do not change:
`packages/loop_interpolation_core/src/{cg,problem,settings,report,error}.rs`,
`packages/loop_interpolation/src/loop_interpolation/{_discrete_fold_interpolator,_p2_fold_interpolator,_p1interpolator,_p2interpolator,_discrete_interpolator,_fold_setup,_fold_norm_alignment,_quadrature,_solver_pipeline,_solver_strategy}.py`,
`packages/loop_common/src/loop_common/supports/{_3d_structured_tetra,_3d_p2_tetra,_3d_unstructured_tetra,_aabb,_support_factory}.py`,
`LoopStructural/modelling/features/fold/{_foldframe,_svariogram}.py`,
`LoopStructural/modelling/features/fold/fold_function/{_fourier_series_fold_rotation_angle,_trigo_fold_rotation_angle}.py`,
`LoopStructural/modelling/core/_model_feature_factory.py`,
`examples/2_fold/*.py`, `tests/fault_evaluation/models.py`,
`tests/model_golden/compare.py`, `tests/model_golden/cases.py`.

## Tests

- **Rust**: `cargo test --release` in `packages/loop_interpolation_core`
  (`tests/sparse.rs` and the present tests); `cargo test --release` and
  `--features parallel` in `packages/loop_model_core` (`mesh_eval.rs`,
  `fold_build.rs` and the 007 to 010 tests).
- **Unit** (default run): `tests/native_folds/` except the two
  `golden_slow` files; `tests/native_build/`; `tests/native_model/`.
- **Golden** (`golden_slow`): `test_golden_011.py` (SC-001),
  `test_examples_011.py` (SC-004).
- **Both switches**: `pytest` with the native model on and
  `LOOPSTRUCTURAL_NATIVE_MODEL=off`.
- **Measurements** (FR-012, SC-002, SC-003): `benchmarks/native_folds/timing.py`.

## Test commands

```text
cargo test --manifest-path packages/loop_interpolation_core/Cargo.toml --release
cargo test --manifest-path packages/loop_interpolation_core/Cargo.toml --release --features parallel
cargo test --manifest-path packages/loop_model_core/Cargo.toml --release
cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel
cargo clippy --manifest-path packages/loop_model_core/Cargo.toml --all-targets --features python -- -D warnings
cargo clippy --manifest-path packages/loop_interpolation_core/Cargo.toml --all-targets -- -D warnings
cargo fmt --manifest-path packages/loop_model_core/Cargo.toml --check
maturin develop --release -m packages/loop_model_core/Cargo.toml
pytest tests/native_folds tests/native_build tests/native_model -q
pytest -m golden_slow tests/native_folds -q
LOOPSTRUCTURAL_NATIVE_MODEL=off pytest -q
python -m benchmarks.native_folds.timing --baseline --write specs/011-native-folds-and-meshes/measurements.md
python -m benchmarks.native_folds.timing --measure --write specs/011-native-folds-and-meshes/measurements.md
ruff check LoopStructural packages
pytest
```

## Requirement coverage

| Requirement | Planned work |
|---|---|
| FR-001 | D4 (`TetraSupport`, `TetraField`, `SupportField`, P1 and P2 search, values, gradients), D9 `_mesh_field`, D11; `test_mesh_eval.py`, `mesh_eval.rs` |
| FR-002 | D7 `make_frame_jobs` (member 0 on a mesh, members 1 and 2 on the grid with orthogonal rows to member 0); `test_build_folds.py` |
| FR-003 | D3 (`deformed_orientation`, `fold_norm_target`), D5 fold blocks, D8 fold weights (OP12); gradient fallback: `FoldedFeatureBuilder` keeps `constrained = fold_normalisation != 0` (D7, OP3); `test_fold_rows.py` |
| FR-004 | D3 `FoldAxis::{Constant, Rotation}`; OP4 (`av_fold_axis` mean in Python, sent as constant); `test_profiles.py`, `fold_build.rs` |
| FR-005 | D1 `SparseProblem`, D5 (P1 edge jump, P2 jumps and steepness, both sample rules), D6; `test_fold_rows.py`, `test_build_folds.py` |
| FR-006 | D3 `RotationProfile` (Fourier, trigonometric), fit in Python (OP3); `test_profiles.py` |
| FR-007 | The fit and the S-variogram stay on the Python profile objects; `test_profiles.py` |
| FR-008 | OP2 (`"lu"` native, Python ridge factor, `damp` ignored as today); `test_lu_ridge.py` |
| FR-009 | D6 (warm start, result rule, failure of 010), D9 (revisions of folds and profiles); `test_update_folds.py` |
| FR-010 | D12 stage file `011.yaml` (`exclude_tags: [region, inequality]`); D7 keeps Python for C-002 features and intrusions |
| FR-011 | D12 same-field gate; OP10 (P2 solved fields); `test_mesh_eval.py` |
| FR-012 | T001 (`timing.py --baseline`, median of 3, commit after 010); OP9 |
| SC-001 | `test_golden_011.py` (T024) |
| SC-002 | `timing.py --measure` against `0.25 x` the build baseline (T026) |
| SC-003 | same, against `0.15 x` the evaluation baseline of each feature (T026) |
| SC-004 | `test_examples_011.py` (T024) |

No gap. OP2 changes the meaning of FR-008 to the present behaviour of the
code (spec problem). OP10 fills the P2 part of FR-011.

## Risks

- **Row parity.** The fold result must pass the re-solve tier. The ports
  are many (P1, P2, fold, edge jumps, steepness). `test_fold_rows.py`
  compares each block before any solve, so a difference shows there.
- **CG on the normal equations.** The P1 fold system with ridge `1e-8` can
  converge slowly. The Python build uses scipy `cg` on the same system, so
  the iteration count is similar; the Jacobi preconditioner helps. If
  SC-002 fails because of the solve, T026 reports the profile; the fix is
  a later change, not a new target.
- **Python part of a fold build (OP3).** The fit, `av_fold_axis` and the
  data restore of a fold job stay in Python. They evaluate the frame
  through the native model, so they are fast, but T026 reports them.
- **P2 search tie rule (OP6).** A different element on a face changes a
  gradient. `test_mesh_eval.py` compares the element index.
- **Type change of `Feature.field`.** All 009 and 010 code that reads
  `Feature.field` changes to `SupportField`. The 007 to 010 Rust tests
  protect it.

## Handover

Later stages plan against this section.

**Solver crate.** `loop_interpolation_core::SparseProblem` (`new(dof)`,
`add_rows(name, width, cols, coefs, rhs, weights)`, `set_ridge_factor`,
`set_start`, `solve(&Settings) -> (Vec<f64>, SolveReport)`): free sparse
rows with the row rules of `add_constraints_to_least_squares`.

**Native model (Rust).** `mesh::{TetraSupport, Order, Search, Faces,
Location}`, `TetraField`, `SupportField::{Grid, Tetra}`, trait `FieldEval`;
`Feature.field: SupportField`. `model::fold::{FoldSpec, FoldAxis,
RotationProfile, deformed_orientation, fold_norm_target}`;
`model::mesh_rows::{RowBlock, mesh_rows}`; `Job.mesh: Option<MeshJob>`,
`Job.data_restored`, `MeshJob`, `MeshWeights`, `FoldJob`, `FoldWeights`.

**Python.** `NATIVE_MODEL_VERSION = 3`; `NativeModel.mesh_rows(job,
threads)` (test hook); `_native.mesh_inputs(...)`; job keys `mesh`,
`data_restored`; `_native_build.make_frame_jobs`; support dict (D7).

**Python path.** The pure Python build stays for C-002 features, regions,
inequality data, constant norm, plain P2, a fault frame on a mesh, an
installation without `loop-model-core` and `LOOPSTRUCTURAL_NATIVE_MODEL=off`.
The engines `python-fold-build` and `native-fold-build` and `stages/011.yaml`
are removed by the next stage after its own comparison passes (009 C-003).
