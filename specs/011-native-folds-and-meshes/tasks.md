# Tasks: Native model core, stage 3: folds and tetrahedral meshes

**Input**: `specs/011-native-folds-and-meshes/` (`spec.md`, `plan.md`)
**Prerequisites**: `plan.md` (required), `spec.md` (required for the user stories), spec 010 merged (and through it specs 009, 008, 012 and pull request 431)

<!-- Written in ASD-STE100 Simplified Technical English. -->

## Orchestrator notes

- Run this file with the spec-orchestrator skill. It has the rules for the
  worktree, the sub agents, the checks and the commits.
- Waves: 11. Tiers: [S] = simple model, [M] = standard model.
- Do not start a task with "Blocked by".
- Start condition: spec 010 (`Model::build_features`, `Job`,
  `_native_build.py`, `prepare_native_job`, engines `python-build` and
  `native-build`, `NATIVE_MODEL_VERSION == 2`) is merged into the base
  branch. T001 checks this and stops if not.
- Constitution rules for every task: numpy-style docstrings and type hints
  in new Python code; lint target py39 (`from __future__ import
  annotations`; `typing.Optional`, `Dict`, `Tuple` at run time); the public
  `GeologicalModel` API does not change; `feature.builder`,
  `feature.interpolator` and the fold profiles stay editable and readable;
  merge gate `pytest` and `ruff check LoopStructural packages`. Rust: doc
  comments on public items, the data-oriented style of 007 to 010 (flat
  arrays, per-point pure functions, rayon above `PAR_MIN_POINTS` or
  `PAR_MIN_LEN`), `cargo fmt --check` and `cargo clippy --all-targets -- -D
  warnings` pass (`--features python` for `loop_model_core`).
- Rust commands use `--manifest-path packages/loop_model_core/Cargo.toml`
  or `--manifest-path packages/loop_interpolation_core/Cargo.toml`. Run one
  cargo command at a time. Python tests that need the native code first run
  `maturin develop --release -m packages/loop_model_core/Cargo.toml`.
- The open points OP1 to OP12 of `plan.md` have defaults. The tasks use the
  defaults. No task is blocked. If a comparison fails, do not change a
  tolerance of spec 008: stop and report.
- A "port" keeps the row order, the columns, the targets, the weights and
  the NaN rules of the named Python function. Read that function first.

## Phase 1: Setup

- [ ] T001 [P] [Setup] [M] Check the start condition and measure the FR-012 baselines (OP7, OP9).
  - Files: `benchmarks/native_folds/__init__.py`, `benchmarks/native_folds/timing.py`, `specs/011-native-folds-and-meshes/measurements.md`
  - Needs: none
  - Wave: 1
  - Done when: `python -m benchmarks.native_folds.timing --baseline --write specs/011-native-folds-and-meshes/measurements.md` writes the sections "Start", "Fault supports", "Baselines" and "Targets"; or the task stops and reports what is missing.
  - Context: Start check: these must exist: `loop_model_core.NativeModel`
    with `build_features` and `NATIVE_MODEL_VERSION == 2`,
    `LoopStructural/modelling/core/_native_build.py` (`make_job`,
    `write_back`), `prepare_native_job` in
    `_geological_feature_builder.py`, `register_engine("python-build"`
    in `tests/model_golden/engines.py`. Else write nothing and stop.
    "Fault supports" (OP7): for each case of
    `cases_without_tags(["region", "inequality"])`, load the recipe and
    list the support class of each fault frame member; if one is not a
    structured grid, write it and stop. `timing.py` (numpy docstrings):
    `--baseline` builds the model part of
    `examples/2_fold/plot_2_refolded_folds.py` (no viewer; native model
    default on), median of 3, no profiler; then 500 000 points in the
    box (`np.random.default_rng(0)`) and `evaluate_value` of each feature
    (`s2[0..2]`, `s1[0..2]`, `s0`), median of 3. `--measure`: a stub that
    raises `SystemExit("T026")`. Record CPU, thread settings, commit.
    Targets (OP9): SC-002 = 0.25 x build; SC-003 = 0.15 x each feature.

- [ ] T002 [P] [Setup] [S] Add the test package `tests/native_folds` with its fixtures.
  - Files: `tests/native_folds/__init__.py`, `tests/native_folds/conftest.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest tests/native_folds -q` collects with no error.
  - Context: `__init__.py` is empty. `conftest.py` fixtures:
    `native_fold_on`: `lmc = pytest.importorskip("loop_model_core")`;
    skip if `getattr(lmc, "NATIVE_MODEL_VERSION", 0) < 3`; set
    `LoopStructuralConfig.native_model = True` and restore the old value
    after the test. `case_model`: a factory fixture `def make(case_id:
    str, native: bool) -> GeologicalModel` that calls
    `GeologicalModel.load_recipe(get_case(case_id).recipe_path,
    solved_fields=False)` (`from tests.model_golden.cases import
    get_case`), sets `model._native_model_enabled = native` and
    `model._native_build_enabled = native`, and returns the model (not
    built).

- [ ] T003 [P] [Found] [M] Solver crate: add the `SparseProblem` type with stub bodies (D1, OP1).
  - Files: `packages/loop_interpolation_core/src/sparse.rs`, `packages/loop_interpolation_core/src/lib.rs`
  - Needs: none
  - Wave: 1
  - Done when: `cargo test --manifest-path packages/loop_interpolation_core/Cargo.toml --release` passes (the present tests).
  - Context: `lib.rs`: `pub mod sparse;` and `pub use sparse::SparseProblem;`.
    `sparse.rs`: `pub struct SparseProblem { dof: usize, row_ptr:
    Vec<usize>, cols: Vec<u32>, coefs: Vec<f64>, rhs: Vec<f64>, weights:
    Vec<f64>, ridge_factor: f64, start: Option<Vec<f64>>, warnings:
    Vec<String> }`. Methods: `new(dof: usize) -> Result<SparseProblem,
    CoreError>`; `add_rows(&mut self, name: &str, width: usize, cols:
    &[usize], coefs: &[f64], rhs: &[f64], weights: &[f64]) ->
    Result<usize, CoreError>`; `set_ridge_factor(&mut self, f64) ->
    Result<(), CoreError>`; `set_start(&mut self, &[f64]) -> Result<(),
    CoreError>`; `n_rows(&self) -> usize`; `warnings(&self) -> &[String]`;
    `solve(self, s: &Settings) -> Result<(Vec<f64>, SolveReport),
    CoreError>`. `new` works (default ridge 1e-8, the value of
    `Problem`); the other bodies return `Err(CoreError::Unsupported {
    setting: "not implemented".into() })` or `0`.

- [ ] T004 [P] [Found] [M] Rust: add the mesh, fold and mesh-job types with stub functions (D2, D3, D4.1, D5).
  - Files: `packages/loop_model_core/src/lib.rs`, `packages/loop_model_core/src/mesh/mod.rs`, `packages/loop_model_core/src/mesh/tetra.rs`, `packages/loop_model_core/src/mesh/p2.rs`, `packages/loop_model_core/src/mesh/field.rs`, `packages/loop_model_core/src/model/fold.rs`, `packages/loop_model_core/src/model/mesh_rows.rs`, `packages/loop_model_core/src/model/build.rs`
  - Needs: none
  - Wave: 1
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel` passes (the 007 to 010 tests).
  - Context: Copy the types of `plan.md` D2 (`MeshJob`, `MeshWeights`,
    `Alignment`, `SampleRule`, `FoldWeights`, `FoldJob`; `Job` gets
    `mesh: Option<MeshJob>` and `data_restored: bool`, set `None`/`false`
    where 010 code makes a `Job`), D3 (`RotationProfile`, `FoldAxis`,
    `FoldSpec`, `deformed_orientation`, `fold_norm_target`), D4.1
    (`Order`, `Search`, `Faces`, `TetraSupport` with its methods,
    `Location`), D4.4 (`FieldEval`, `TetraField`, `SupportField`; do not
    change `Feature.field` yet) and D5 (`RowBlock`, `mesh_rows`).
    `mesh/mod.rs` dispatches by `order` to `tetra::` and `p2::` free
    functions with the same names; also stub `tetra::locate_points(support,
    points: &[[f64; 3]], threads) -> Vec<Option<Location>>`,
    `p2::shape_d2(support, e) -> [[f64; 10]; 6]`, `p2::tet_quadrature(rule:
    SampleRule) -> &'static [([f64; 4], f64)]`. Bodies: `unimplemented!()`.
    `build_features` gives `NativeBuildError::Invalid` ("mesh jobs not
    implemented") for a job with `mesh: Some`.

- [ ] T005 [P] [Found] [M] Python: revision bump points of folds and fold profiles (D9, FR-009).
  - Files: `LoopStructural/modelling/features/fold/_fold.py`, `LoopStructural/modelling/features/fold/fold_function/_base_fold_rotation_angle.py`, `LoopStructural/modelling/core/_change_tracking.py`
  - Needs: none
  - Wave: 1
  - Done when: `pytest tests/native_model tests/native_build -q` passes with no changed result. T020 tests the new bump points; they pass after T022.
  - Context: Use the 009 helpers: `bump_revision()` from
    `loop_common._revision_counter`, the `_revision` attribute and the
    `_TRACKED_ATTRIBUTES` plus `__setattr__` pattern of `BaseFeature`.
    `FoldEvent` (modelling class) gets `_TRACKED_ATTRIBUTES = ("foldframe",
    "fold_axis", "fold_axis_rotation", "fold_limb_rotation",
    "invert_norm")`. `BaseFoldRotationAngleProfile.notify_observers`
    sets `self._revision = bump_revision()` before it calls the
    observers. `_change_tracking.source_objects`: for a feature whose
    builder has `fold`, add the fold, its two profiles (when not `None`)
    and `feature_objects()` of the members of `fold.foldframe`.

- [ ] T006 [P] [US2] [S] Register the engines `python-fold-build` and `native-fold-build` and add the stage file `011.yaml` (D12, FR-010).
  - Files: `tests/model_golden/engines.py`, `tests/model_golden/stages/011.yaml`
  - Needs: none
  - Wave: 1
  - Done when: `pytest tests/model_golden -q` passes (the 008 stage-file test accepts `011.yaml`).
  - Context: Append to `engines.py` the function `_fold_engine(name: str,
    native: bool) -> Engine` and the two `register_engine(...)` lines of
    `plan.md` D12 exactly (version check `NATIVE_MODEL_VERSION < 3` gives
    `NotSupported("loop_model_core has no native fold build")`;
    `load_recipe(path, solved_fields=solved_fields)`; set
    `_native_model_enabled` and `_native_build_enabled` to `native`;
    `update()` only when `solved_fields` is false). Keep the 010 lines.
    `011.yaml`: `stage: "011"`, `exclude_tags: [region, inequality]`,
    `cases:` the sorted output of `cases_without_tags(["region",
    "inequality"])` from `tests.model_golden.cases`.

## Phase 2: Foundation (sparse solver, meshes, fold geometry, mesh build)

- [ ] T007 [Found] [M] Rust test: `SparseProblem` (D1).
  - Files: `packages/loop_interpolation_core/tests/sparse.rs`
  - Needs: T003
  - Wave: 2
  - Done when: `cargo test --manifest-path packages/loop_interpolation_core/Cargo.toml --release --test sparse` fails with the stubs of T003, then passes after T009.
  - Context: Tests: (1) a 1D chain of 50 unknowns, rows `x[i] - x[i+1]
    = 0` (weight 1) and 2 value rows `x[0] = 0`, `x[49] = 1` (weight 10):
    the result equals the dense solution of `(A^T W^2 A + r^2 I) x =
    A^T W^2 b` (r = 1e-8) to 1e-8; (2) a row with a NaN target is dropped
    and the warning holds the block name and the count; (3) a row `[2, 2]`
    with target 4 acts as `[0.707.., 0.707..]` with target `2.828..`
    (normalisation); (4) equal columns in one row add; (5) ridge 1e-3
    changes the result as the dense formula; (6) `set_start` with the
    solution gives at most 1 iteration; (7) `Precision::F32` gives
    `CoreError::Unsupported`, no rows gives `NoConstraints`, a column
    `>= dof` gives `InvalidInput`.

- [ ] T008 [Found] [M] Rust tests: meshes, fields and the fold build (D4, D3, D6).
  - Files: `packages/loop_model_core/tests/mesh_eval.rs`, `packages/loop_model_core/tests/fold_build.rs`
  - Needs: T004
  - Wave: 2
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test mesh_eval --test fold_build` fails with the stubs of T004, then passes after T014.
  - Context: `mesh_eval.rs`: make a P1 `TetraSupport` of 2 x 2 x 2 cells
    (elements with the masks `tetra_mask_even` `[[7,1,2,4],[6,2,4,7],
    [5,1,4,7],[0,1,2,4],[3,1,2,7]]` and `tetra_mask` `[[0,6,5,3],[7,3,5,6],
    [4,0,5,6],[2,0,3,6],[1,0,3,5]]` by the parity of `ix+iy+iz`, element
    `5 cell + j`); `locate` of a point on a shared face gives the last
    matching `j`; a point outside gives `None`; a linear field gives its
    exact value and gradient (1e-12). A P2 support of one element: a
    quadratic field is exact. A bucket search finds the same element as a
    full scan. `fold_build.rs`: Fourier and trigonometric `angle` at 5
    points (formulas of D-context); a constant-axis fold on a plane frame
    gives the expected directions; `fold_norm_target` with median `-0.5`:
    `Warn` keeps the sign, `Correct` inverts it; a P1 mesh job of 20 value
    points solves; a fold job comes after its frame job; warm start on an
    equal digest gives `warm_start: true`.

- [ ] T009 [Found] [M] Rust: solve with `SparseProblem` (D1, OP1).
  - Files: `packages/loop_interpolation_core/src/sparse.rs`
  - Needs: T007
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_interpolation_core/Cargo.toml --release --features parallel --test sparse` passes.
  - Context: Rules of `plan.md` D1. `add_rows`: port of `_drop_nan_rows`
    and of the row normalisation of `add_constraints_to_least_squares`
    (`packages/loop_interpolation/src/loop_interpolation/_discrete_interpolator.py`):
    the norm is over the `width` entries as given; rows with norm 0 keep
    their values. `solve`: build CSC once; normal operator `A^T (w^2 (A
    x)) + ridge^2 x`; right side `A^T (w^2 b)`; Jacobi diagonal after
    equal columns add; `cg::conjugate_gradient_preconditioned(apply,
    precondition, &rhs, start, s.max_iter, s.tol)`. With feature
    `parallel`: `par_iter().with_min_len(PAR_MIN_LEN)` for both products.
    `SolveReport { converged, iterations, residual: residual_norm,
    max_violation: 0.0, peak_bytes, warnings }`.

- [ ] T010 [Found] [M] Rust: P1 search, tetrahedral fields and evaluation of any field (D4.2, D4.4, FR-001).
  - Files: `packages/loop_model_core/src/mesh/tetra.rs`, `packages/loop_model_core/src/mesh/field.rs`, `packages/loop_model_core/src/fault/gradient.rs`, `packages/loop_model_core/src/model/mod.rs`, `packages/loop_model_core/src/model/eval.rs`, `packages/loop_model_core/src/model/constraints.rs`
  - Needs: T008
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel` passes for the 007 to 010 tests and `--test mesh_eval p1` passes.
  - Context: `tetra.rs`: port of `TetMesh._get_element_for_location_block`
    for one point (`packages/loop_common/src/loop_common/supports/_3d_structured_tetra.py`;
    cell of the point, 5 candidates, triple products, last `j` with all
    coordinates `>= -_BARYCENTRIC_TOLERANCE`, the same constant), of
    `get_element_gradients`, `evaluate_value`, `evaluate_gradient`;
    `locate_points` in `pool::pool(threads)`. `field.rs`: `impl FieldEval
    for GridField` (007 methods), `TetraField` (world to local with the
    007 `GridField` rule; outside gives NaN), `SupportField` dispatch.
    Change 009 `Feature.field` to `SupportField` and make
    `feature_gradient_threads`, `feature_value(s)`, `feature_gradients`,
    `model_ids`, `model_gradients` and the 010 orthogonal rows work with
    `&SupportField` or `F: FieldEval`. No rule changes. `Fault.frame`
    stays `[GridField; 3]`.

- [ ] T011 [P] [Found] [M] Rust: P2 shape functions, bucket search and quadrature (D4.3, OP6).
  - Files: `packages/loop_model_core/src/mesh/p2.rs`
  - Needs: T008
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test mesh_eval p2` passes.
  - Context: Ports (read them in `packages/loop_common/src/loop_common/supports/`):
    `_3d_p2_tetra.P2UnstructuredTetMesh.evaluate_shape`,
    `_evaluate_shape_derivatives_valid`, `evaluate_shape_d2` (node order
    `[v0..v3, e23, e03, e01, e12, e13, e02]`); the bucket fill of
    `_aabb.py` (an element is in each bucket that its bounding box
    touches) into `Search::Buckets { starts, items }`; the element choice
    and the tie rule of `UnStructuredTetMesh` (`_3d_unstructured_tetra.py`)
    for `locate`. `tet_quadrature`: port of `_quadrature.tet_quadrature`
    (`packages/loop_interpolation/src/loop_interpolation/_quadrature.py`;
    `centroid` and `gauss4`, barycentric points, weights sum to 1).

- [ ] T012 [P] [Found] [M] Rust: fold geometry and the fold-norm target (D3, FR-003, FR-004, FR-006, OP4, OP5).
  - Files: `packages/loop_model_core/src/model/fold.rs`
  - Needs: T008
  - Wave: 3
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test fold_build geometry` passes.
  - Context: `RotationProfile::angle(s)` = `degrees(atan(f(s)))`; Fourier
    `f = c0 + c1 cos(2 pi s / w) + c2 sin(2 pi s / w)`; trigonometric `f =
    tan((max - min) / 2) sin(2 pi (s - origin) / wavelength) + tan((max +
    min) / 2)`. `deformed_orientation`: port of `get_fold_axis_orientation`,
    `get_deformed_orientation` and `rot_mat` of
    `LoopStructural/modelling/features/fold/_fold.py` (invert_norm:
    `dgz = -dgz` at all points; no guard on zero norms). Frame values and
    gradients: `view.feature_values(i, ...)` and `view.feature_gradients(i,
    ..., scale, ...)` of 009 for `Reference::Feature(i)`. `fold_norm_target`:
    port of `resolve_fold_norm_target`
    (`packages/loop_interpolation/src/loop_interpolation/_fold_norm_alignment.py`;
    valid rows, median of `dgz . n`, rule `< -0.2`, the two warning texts).

- [ ] T013 [Found] [M] Rust: the rows of a mesh job (D5, FR-003, FR-005).
  - Files: `packages/loop_model_core/src/model/mesh_rows.rs`
  - Needs: T010, T011, T012
  - Wave: 4
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test fold_build rows` passes.
  - Context: One `RowBlock` for each row of the table of `plan.md` D5, in
    that order, with the Python names (`edge jump`, `shared element jump
    cp<i>`, the steepness name of `minimise_grad_steepness`, `gradient`,
    `norm`, `value`, `tangent`, `fold orientation`, `fold axis`, `fold
    normalisation`, `fold regularisation 1` to `3`). Ports (in
    `packages/loop_interpolation/src/loop_interpolation/`):
    `_p1interpolator.py` (`minimise_edge_jumps`, `add_norm_constraints`,
    `add_value_constraints`), `_p2interpolator.py` (`minimise_edge_jumps`,
    `minimise_grad_steepness`, `add_norm_constraints`,
    `add_value_constraints`), `_discrete_interpolator.py`
    (`add_gradient_constraints`, `add_tangent_constraints`,
    `add_directional_regularisation`, `get_regularisation_sample_points`),
    `_discrete_fold_interpolator.py` and `_p2_fold_interpolator.py`
    (`add_fold_constraints`). Rows are before normalisation;
    `SparseProblem::add_rows` normalises. Points outside: dropped.

- [ ] T014 [Found] [M] Rust: build mesh jobs and parse them from Python; version 3 (D6, D10, D11).
  - Files: `packages/loop_model_core/src/model/build.rs`, `packages/loop_model_core/src/python.rs`
  - Needs: T009, T013
  - Wave: 5
  - Done when: `cargo test --manifest-path packages/loop_model_core/Cargo.toml --release --features parallel --test mesh_eval --test fold_build` passes, and `cargo clippy --manifest-path packages/loop_model_core/Cargo.toml --all-targets --features python -- -D warnings` passes.
  - Context: `build_features` for `mesh: Some(m)`: steps 1 to 7 of
    `plan.md` D6 (data restore skipped when `data_restored`; view `Model`
    of the work copy; `mesh_rows`; `SparseProblem::new(nodes)`;
    `add_rows` for each block; ridge `inputs.ridge_factor.unwrap_or(1e-8)`;
    warm start on equal `support.digest`; solve; 010 result rule; store
    `SupportField::Tetra`). Kahn edge: a fold job after the jobs of its
    `frame` references. `python.rs`: `NATIVE_MODEL_VERSION = 3`; field
    parser accepts the D7 support dict plus `values`; job parser accepts
    `mesh` and `data_restored` (closed keys; `order` 1 or 2; `elements`
    width 4 or 10; `search` has one key `cells` or `buckets`; `digest` is a
    hash of nodes, elements and search); new method `mesh_rows(job: dict,
    threads: int) -> dict` (D10, rows after normalisation). Errors:
    `ValueError` with the key name.

- [ ] T015 [P] [Found] [M] Python: `_native.mesh_inputs` with a test (D8, OP2, OP12).
  - Files: `packages/loop_interpolation/src/loop_interpolation/_native.py`, `tests/native_folds/test_mesh_inputs.py`
  - Needs: T002
  - Wave: 2
  - Done when: `pytest tests/native_folds/test_mesh_inputs.py -q` passes, and `pytest packages/loop_interpolation -q -k native` passes.
  - Context: `def mesh_inputs(interpolator, setup_kwargs: dict,
    solver_kwargs: dict, tol: float | None) -> dict` returns
    `{"weights": {"cgw", "cpw", "npw", "gpw", "tpw", "steepness",
    "quadrature_points"}, "fold_weights": dict | None, "ridge_factor":
    float, "settings": dict}`. Weights: the weight steps of the class
    `setup_interpolator` (`resolve_regularisation_config`,
    `_apply_isotropic_regularisation_weight(..., ("cgw",))`,
    `_apply_interpolation_weight_kwargs`) with no rows. Fold weights
    (OP12): `setup_kwargs.get("fold_weights", {})` on the defaults of
    `inspect.signature(interpolator.add_fold_constraints)`; keys
    `orientation`, `axis`, `normalisation`, `norm`, `regularisation`,
    `alignment`, `sample_rule`. Ridge (OP2):
    `_solver_pipeline.extract_ridge_options` with the interpolator values.
    Settings: `_core_settings`. Raise `_unsupported(<name>, ...)` for
    `directional_regularisation`, `use_regularisation_weight_scale`,
    `operators`, `region`, `inequality`, `interface`, `steepness_wtfunc`,
    `mask_fn`. Test: a spy on `add_fold_constraints` proves the weights.

- [ ] T016 [P] [Found] [M] Python: solved-field file for `P2UnstructuredTetMesh`, with a test (D9, OP10, FR-011).
  - Files: `LoopStructural/modelling/core/_recipe_io.py`, `tests/native_folds/test_solved_fields_p2.py`
  - Needs: T002
  - Wave: 2
  - Done when: `pytest tests/native_folds/test_solved_fields_p2.py -q` passes, and `pytest tests -q -k solved_fields` passes.
  - Context: `save_solved_fields(model, path, recipe)` accepts a feature
    whose support is `P2UnstructuredTetMesh` (from
    `loop_common.supports`): it writes `json.dumps(support.to_dict())` and
    the node values `interpolator.c` under the key of that feature (use the
    present key scheme of the file). `load_solved_fields` makes the support
    with `SupportFactory.from_dict`, checks that the node count equals the
    values length (else `ValueError` with the feature name), and sets the
    support and the values. The file version stays 1. Test: build the P2
    fold of `examples/2_fold/plot_3_p2_fold.py` with small `nelements`,
    save, load, and compare `evaluate_value` on 1000 points (`1e-12`); a
    changed node count raises.

## Phase 3: Story 1, evaluate fields on tetrahedral meshes natively (priority: P1)

- [ ] T017 [P] [US1] [M] Test: native evaluation of P1 and P2 fields (D13, FR-001, FR-011, OP6).
  - Files: `tests/native_folds/test_mesh_eval.py`
  - Needs: T002
  - Wave: 2
  - Done when: `pytest tests/native_folds/test_mesh_eval.py -q` fails (or skips with `NATIVE_MODEL_VERSION < 3`) before T018, then passes after T018.
  - Context: Use `native_fold_on` and `case_model`. Build `an_fold` with
    the Python build, and a P2 fold model (`interpolatortype="P2Fold"`,
    small `nelements`). For each P1 and P2 field: evaluate 2000 random
    points in the box plus 200 points on element faces and nodes, with the
    native model on and off: values differ by at most `1e-8 s` (s = box
    size), gradients by at most `1e-6 |g|`, same NaN points. A point
    outside the mesh gives NaN. Face and node points (OP6): the native
    gradient equals the gradient of the element that
    `support.get_element_for_location` gives in Python (`1e-10`), so the
    tie rule is the same.

- [ ] T018 [US1] [M] Python: send tetrahedral fields to the native model (D9, FR-001).
  - Files: `LoopStructural/modelling/core/_native_model.py`
  - Needs: T014, T017
  - Wave: 6
  - Done when: `pytest tests/native_folds/test_mesh_eval.py tests/native_model -q` passes.
  - Context: `_REQUIRED_NATIVE_MODEL_VERSION = 3` (the 010 name
    `REQUIRED_NATIVE_MODEL_VERSION`). New `_mesh_support(interpolator,
    faces: bool) -> dict` (D7 support dict: `order` 1 for `TetMesh`, 2
    for `P2UnstructuredTetMesh`; `nodes` local; `elements` int64;
    `search`: `{"cells": {origin, nsteps_cells, step_vector}}` for P1,
    `{"buckets": {origin, nsteps, step_vector}}` from the AABB grid for P2;
    `faces` `null` when `faces` is false, else `pairs`
    (`shared_element_relationships`), `nodes` (`shared_elements`),
    `normals` (`shared_element_norm`), `quadrature` (P2:
    `get_quadrature_points()` points and weights); `local_origin`,
    `local_rotation` as the 007 `_grid`). `_feature_spec`: an interpolator
    that is `P1Interpolator`, `DiscreteFoldInterpolator` or
    `P2FoldInterpolator` on these supports gets `field =
    {**_mesh_support(i, False), "values": i.c}`; other mesh classes stay
    `_Unsupported("interpolator class")`.

## Phase 4: Story 2, build folds natively (priority: P1)

- [ ] T019 [P] [US2] [M] Tests: fold rows, fold build and `solver="lu"` (D13, FR-002, FR-003, FR-005, FR-008, OP2, OP11).
  - Files: `tests/native_folds/test_fold_rows.py`, `tests/native_folds/test_build_folds.py`, `tests/native_folds/test_lu_ridge.py`
  - Needs: T002
  - Wave: 2
  - Done when: `pytest tests/native_folds/test_fold_rows.py tests/native_folds/test_build_folds.py tests/native_folds/test_lu_ridge.py -q` fails (or skips) before T022, then passes after T022.
  - Context: `test_fold_rows.py`: for `an_fold` (DFI), a P2 fold with
    `sample_rule` `gauss4` and `centroid`, and the `faulted_fold` model of
    `tests/fault_evaluation/models.py`: make the job with
    `_native_build.make_job`, call `native.mesh_rows(job, 1)`, set up the
    Python interpolator, and compare each block with `constraints[name]`
    (`matrix` rows, `b`, `w`) to `1e-10`; `fold_normalisation=0` gives a
    `gradient` block and no `norm` block; `dgz_alignment="correct"` with
    inverted normals inverts the target and logs the warning.
    `test_build_folds.py`: `compare_engines("python-fold-build",
    "native-fold-build", tier="re-solve", cases=[...])` for `an_fold`, a
    P2 case and the refolded case; a folded fold frame has member 0 as a
    `TetraField` and members 1, 2 as grid fields; a spy counts one
    `build_features` call for each flush. `test_lu_ridge.py`: the `s2`
    frame with `solver="lu", damp=True` is built natively with ridge
    `1e-8` and passes the re-solve tier; `solver="lsmr"` logs "uses the
    Python build" with `solver`.

- [ ] T020 [P] [US2] [M] Test: changes, warm start and failure of folded features (D13, FR-009).
  - Files: `tests/native_folds/test_update_folds.py`
  - Needs: T002
  - Wave: 2
  - Done when: `pytest tests/native_folds/test_update_folds.py -q` fails (or skips) before T022, then passes after T022.
  - Context: Use `case_model("an_fold", True)` and `update()`. (1) set
    `feature.builder.fold.fold_limb_rotation.c1 += 0.1` (Fourier) then
    `update()`: only the folded feature and its dependents are built (the
    reports of `build_features`, a spy); (2) a change of `fold_weights`
    through `feature.builder.update_build_arguments` makes it stale; (3)
    an equal mesh gives `warm_start` true in
    `interpolator.latest_native_report`; (4) a spy that makes
    `build_features` raise `RuntimeError`: `evaluate_model` equals the
    state before `update()` and the next `update()` builds; (5) a thread
    evaluates 10 000 points while another runs `update()`: no error and
    each result equals the old or the new state.

- [ ] T021 [P] [US2] [M] Tests: the golden gate and the examples of stage 011 (D12, D13, SC-001, SC-004).
  - Files: `tests/native_folds/test_golden_011.py`, `tests/native_folds/test_examples_011.py`
  - Needs: T002, T006
  - Wave: 2
  - Done when: `pytest -m golden_slow tests/native_folds/test_golden_011.py tests/native_folds/test_examples_011.py -q` collects, and fails or skips before T022.
  - Context: Both files use the marker `golden_slow`.
    `test_golden_011.py`: `compare_engines("python-fold-build",
    "native-fold-build", tier="re-solve", stage="011")` and the same with
    `tier="same-field"`; `assert report.passed, report.summary()`. Also
    assert that the `analytic` records of `an_fold` pass.
    `test_examples_011.py`: for each `ex_` case of the 011 stage list
    whose example file is in `examples/1_basic`, `examples/2_fold` or
    `examples/3_fault` (`get_case(id)` gives the source), build it with
    the `native-fold-build` engine under `caplog` (level WARNING) and
    assert that no record has the text "uses the Python build".

- [ ] T022 [US2] [M] Python: fold, mesh and frame jobs, and the flush before a fold (D7, OP2, OP3, OP4, OP5, FR-002 to FR-005, FR-008).
  - Files: `LoopStructural/modelling/core/_native_build.py`, `LoopStructural/modelling/features/builders/_folded_feature_builder.py`
  - Needs: T005, T015, T018, T019, T020
  - Wave: 7
  - Done when: `pytest tests/native_folds -q` passes (not the `golden_slow` files) and `pytest tests/native_build -q` passes.
  - Context: `_native_build.py`: the D7 check table (`FoldedFeatureBuilder`
    native; `"fold"` row removed; OP2 solver rule with
    `_solver_strategy.resolve_solver_choice`; mesh interpolators use
    `_native.mesh_inputs`; new settings `"interpolator class"`, `"fold
    profile"`, `"fold class"`, `"fold mask"`, `"fault support"`,
    `"dependency <name>"`). Job dict keys `mesh` and `data_restored` of D7;
    `mesh.support = _native_model._mesh_support(interpolator, True)`; the
    fold dict (`frame` 009 indices of `fold.foldframe[0]` and `[1]`,
    `scale`, `axis`, `limb`, `invert_norm`, `weights`). New
    `make_frame_jobs(frame, state, indices) -> list[dict]` (3 member jobs;
    members 1, 2 with orthogonal rows to member 0). In the walk of
    `build`: flush pending jobs before a fold job is prepared. Write-back:
    `interpolator.data` only when `data_restored` is false.
    `FoldedFeatureBuilder.prepare_native_job(**kwargs)`: the steps of
    `build` before `super().build` (`constrained` rule,
    `add_data_to_interpolator(constrained=..., restore=True)`, frame check,
    `set_fold_axis`, `set_fold_limb_rotation`, `cgw` default 0), then the
    010 base steps without setup.

## Phase 5: Story 3, fitted fold profiles (priority: P2)

- [ ] T023 [P] [US3] [M] Test: built-in profiles and fitted parameters (D13, FR-006, FR-007, C-004).
  - Files: `tests/native_folds/test_profiles.py`
  - Needs: T002
  - Wave: 2
  - Done when: `pytest tests/native_folds/test_profiles.py -q` fails (or skips) before T022, then passes after T022.
  - Context: (1) For a `FourierSeriesFoldRotationAngleProfile` and a
    `TrigoFoldRotationAngleProfile` with set parameters, `an_fold` with a
    constant axis: the `fold orientation` block of `NativeModel.mesh_rows`
    equals the block of the Python setup (`1e-10`), for each profile type
    (the native angle is the angle of the Python profile). (2) Build `an_fold` and the
    refolded case with the native model on and off: `fold_limb_rotation.params`,
    `fold_axis_rotation.params` (when set) and `svario` attributes are
    equal, and readable after the build (FR-007). (3) A folded feature with
    2 data points gives the same error or warning as the Python build.

## Phase 6: Gate

- [ ] T024 [US2] [M] Run the golden gate and the example check of stage 011 (SC-001, SC-004).
  - Files: `specs/011-native-folds-and-meshes/measurements.md`
  - Needs: T001, T016, T021, T022, T023
  - Wave: 8
  - Done when: `pytest -m golden_slow tests/native_folds/test_golden_011.py tests/native_folds/test_examples_011.py -q` passes, and `measurements.md` has a section "Gate" with the report summaries and the commit.
  - Context: Run `python -m tests.model_golden.compare --engine-a
    python-fold-build --engine-b native-fold-build --tier re-solve --stage
    011 --report /tmp/report_011_resolve.json` and the same with `--tier
    same-field` (`/tmp/report_011_same.json`). Copy the counts and the
    summary lines into "Gate". If a record fails, do not change a
    tolerance and do not change code: stop and report the case, the
    measure and the values. If a case of the stage list has a
    Python-function feature or profile or an intrusion (FR-010), stop and
    report it. This gate allows the removal task T025 (009 C-003).

## Phase 7: Removal of the Python path of 010 (OP8)

- [ ] T025 [Finish] [M] Remove the 010 engines, the 010 gate test, the 010 stage file and the replaced support checks (D14, OP8).
  - Files: `tests/model_golden/engines.py`, `tests/model_golden/stages/010.yaml`, `tests/native_build/test_golden_010.py`, `LoopStructural/modelling/core/_native_build.py`
  - Needs: T024
  - Wave: 9
  - Done when: `pytest tests/model_golden tests/native_build tests/native_folds -q` passes and `grep -rn "python-build\|native-build\"" tests` prints nothing.
  - Context: In `engines.py` delete the function `_build_engine` and its
    two `register_engine(...)` lines (`python-build`, `native-build`).
    Keep `_fold_engine` and its lines. Delete
    `tests/model_golden/stages/010.yaml` and
    `tests/native_build/test_golden_010.py`. In `_native_build.py` delete
    the code that is dead after T022 (support rows that sent folds,
    meshes and `"lu"` to Python). Keep the Python build for C-002
    features, regions, inequality data, constant norm, plain P2, a fault
    frame on a mesh, no `loop-model-core` and
    `LOOPSTRUCTURAL_NATIVE_MODEL=off`.

## Phase 8: Finish

- [ ] T026 [Finish] [M] Measure SC-002 and SC-003 (D15, OP9).
  - Files: `benchmarks/native_folds/timing.py`, `specs/011-native-folds-and-meshes/measurements.md`
  - Needs: T025
  - Wave: 10
  - Done when: `python -m benchmarks.native_folds.timing --measure --write specs/011-native-folds-and-meshes/measurements.md` writes the section "Results" with each SC, its target from "Targets" and pass or fail.
  - Context: Replace the `--measure` stub of T001. Native fold build on.
    The refolded-fold build (SC-002: at most 0.25 x the build baseline);
    evaluation of the same 500 000 points for each feature (SC-003: at
    most 0.15 x the baseline of that feature). Median of 3, same computer
    and thread settings as "Baselines". Also write the time of the Python
    part (`prepare_native_job` total, the profile fit, `av_fold_axis`,
    with `time.perf_counter`). If a target fails, do not change it: write
    the top 15 lines of `cProfile` (a separate run) and report.

- [ ] T027 [Finish] [M] CI, docs, compatibility notes, and the gates with the native model on and off (D15).
  - Files: `.github/workflows/native.yml`, `packages/loop_model_core/README.md`, `packages/loop_interpolation_core/README.md`, `packages/loop_interpolation_core/CHANGELOG.md`, `COMPAT.md`, `ROADMAP.md`
  - Needs: T026
  - Wave: 11
  - Done when: `ruff check LoopStructural packages && pytest` passes, `LOOPSTRUCTURAL_NATIVE_MODEL=off pytest -q` passes, `cargo test --manifest-path packages/loop_interpolation_core/Cargo.toml --release` passes, and the `qgis-compat.yml` job passes against the present plugin release.
  - Context: `native.yml`: add `python -m pytest tests/native_folds -q`
    and `cargo test --release` in `packages/loop_interpolation_core`.
    `loop_model_core/README.md`: a "Meshes and folds" section (D7 support
    dict and fold dict, `NATIVE_MODEL_VERSION = 3`).
    `loop_interpolation_core` README and CHANGELOG: `SparseProblem` (D1).
    COMPAT: `"lu"` now uses the native build with the Python ridge (OP2),
    mesh write-back (no sparse matrix after a native fold build), the test
    hook `NativeModel.mesh_rows`, the P2 solved-field key, the removed
    010 engines. ROADMAP: a dated entry: Stage 5 step 3 (spec 011) done;
    OP1, OP2, OP8 (what Python path is removed, what stays). Fix only
    failures caused by this spec. If the QGIS job fails, stop and report.

## Wave table

| Wave | Tasks | Tier [S] | Tier [M] |
|---|---|---|---|
| 1 | T001, T002, T003, T004, T005, T006 | 2 | 4 |
| 2 | T007, T008, T015, T016, T017, T019, T020, T021, T023 | 0 | 9 |
| 3 | T009, T010, T011, T012 | 0 | 4 |
| 4 | T013 | 0 | 1 |
| 5 | T014 | 0 | 1 |
| 6 | T018 | 0 | 1 |
| 7 | T022 | 0 | 1 |
| 8 | T024 | 0 | 1 |
| 9 | T025 | 0 | 1 |
| 10 | T026 | 0 | 1 |
| 11 | T027 | 0 | 1 |

## Critical path

T004 -> T008 -> T010 -> T013 -> T014 -> T018 -> T022 -> T024 -> T025 -> T026 -> T027

## Dependencies

- Setup: T001 (start check, baselines), T002 (test package), T003
  (`SparseProblem` stub), T004 (Rust types and stubs), T005 (revision bump
  points) and T006 (engines, stage file) start at once.
- Solver crate: T003 -> T007 (test) -> T009 (solve).
- Native model: T004 -> T008 (tests) -> T010 (P1, fields), T011 (P2) and
  T012 (fold geometry) -> T013 (mesh rows) -> T014 (build, Python class;
  also needs T009).
- Python: T002 -> T015 (`mesh_inputs`), T016 (P2 solved fields); T014,
  T017 -> T018 (mesh fields); T005, T015, T018, T019, T020 -> T022 (jobs).
- Tests first: T017 (story 1), T019, T020, T021 (story 2) and T023
  (story 3) start in wave 2 and pass after T018 or T022.
- T022 -> T024 (gate) -> T025 (remove the 010 Python path) -> T026
  (SC-002, SC-003; uses the T001 baselines) -> T027 (CI, docs, both
  switches, QGIS job).
