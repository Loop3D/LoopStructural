# Feature spec: Golden suite for model builds

**Feature**: `008-model-golden-suite` | **Created**: 2026-12-02 | **Status**: Draft, reviewed 2026-12-02

**Input**: The maintainer wants to move the model engine to Rust in stages
(specs 009 to 011). Before that work starts, a test suite must show that
(1) the present code makes correct models, and (2) a new implementation
agrees with the present code. The existing golden tests freeze the solved
fields and check only the evaluation. This spec adds tests for the full
build, from the input data to the model.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Existing golden tests:
  - `tests/fault_evaluation/` (spec 003): about 20 fault and unconformity
    models. The solved fields are frozen in the `.npz` files of `data/`.
    The tests check restoration, values, gradients and model ids. They do
    not check the solve.
  - `packages/loop_interpolation/tests/golden/`: interpolator results (a
    dome and a fold section, with the FD, P1 and P2 interpolators).
- No test builds a full model from its data and checks the result.
  `documentation.yml` runs the example gallery through sphinx-gallery, but
  only when a maintainer starts it by hand (`workflow_dispatch`). The
  ROADMAP requires the gallery to run for a stage release.
- All example data comes with the package (`LoopStructural.datasets`). No
  example downloads data.
- The stage-3 recipe (`ModelSerializer.from_recipe_dict`) makes every
  feature again as a foliation, from its name, its data and its fault
  links. It does not keep fault geometry or displacement, fold frames,
  folded features, unconformities, or interpolator settings (type, number
  of elements, regularisation, solver). So a recipe cannot describe most
  build cases today. Spec 012 makes the recipe complete (C-004).
- Dependencies: spec 012 (complete model recipe) merged.
- A new solver, a new assembly or a new thread count does not give the
  same field to 1e-8. A test that compares coefficients fails for
  differences that do not change the geology. The build tests must
  compare the geology that a user sees.
- A test that only compares a new implementation with the present one also
  accepts the bugs of the present one. Some cases must have a known answer.
- Words used in this spec:
  - **build case**: input data, a model definition and reference results.
  - **geological comparison**: a comparison of model ids, surface
    positions, data misfit and fault displacement, with tolerances.
  - **analytic case**: a build case whose correct result is known without
    LoopStructural (for example flat layers).
  - **engine**: the code that builds and evaluates a model. Today it is
    the Python code; specs 009 to 011 add a native engine.
  - **same-field tier** and **re-solve tier**: the two tolerance tiers
    of FR-004.

## User scenarios and tests

### User story 1: Build cases from the examples (priority: P1)

A developer runs the test suite. Each example in the list of FR-001 is
also a build case: the test builds the model from its data and compares
the result with stored reference results.

**Why this priority**: the examples are the workflows that users run. They
cover stratigraphy, unconformities, faults, fault networks and folds.

**Independent test**: run the build cases on master. They pass. Change the
regularisation of one example case by a factor of 10. That case fails.

**Acceptance scenarios**:

1. **Given** a build case, **when** the test builds the model on the
   reference computer with the reference engine, **then** the geological
   comparison passes.
2. **Given** a build case and a change that moves a surface by more than
   the tolerance, **when** the test runs, **then** it fails and names the
   feature, the measure and the largest difference.

### User story 2: Analytic cases (priority: P1)

A developer runs build cases whose correct answer is known.

**Why this priority**: these cases check that the model is correct, not
only that it is the same as before.

**Independent test**: each analytic case passes on master with the measure
and tolerance of FR-005.

**Acceptance scenarios**:

1. **Given** flat layers, **when** the model is built, **then** the depth
   of each surface along a vertical line is the known depth within the
   tolerance.
2. **Given** a single fault with a known throw, **when** the model is
   built, **then** the displacement of a surface across the fault is the
   known throw within the tolerance.
3. **Given** a fault with a known tip, **when** the model is built,
   **then** the displacement is 0 within the tolerance at points beyond
   the tip.

### User story 3: Compare two engines (priority: P1)

A developer builds each case with two engines (for example the Python
engine and a native engine) and gets one report of the differences.

**Why this priority**: specs 009 to 011 use this comparison as their
acceptance gate.

**Independent test**: compare the scipy `cg` build with the
`solver="native"` build on all cases. The report has one row for each
case and each measure.

**Acceptance scenarios**:

1. **Given** two engines, **when** the comparison runs, **then** the report
   gives, for each case: the tier, model-id agreement, the largest surface
   distance, the data misfit of each engine, the fault displacement
   difference and the NaN points that differ.
2. **Given** a case that one engine cannot build, **when** the comparison
   runs, **then** the report marks the case as not supported with the
   reason, and the comparison continues.
3. **Given** a case that a stage spec lists as required (FR-011), **when**
   the engine of that stage cannot build it, **then** the comparison fails.

### User story 4: The examples run in CI (priority: P2)

CI runs the example gallery without a display, so that a change that
breaks an example fails a pull request.

**Why this priority**: the ROADMAP requires it for a stage release, and the
build cases of story 1 come from the examples.

**Independent test**: break one example on purpose. The CI job fails.

**Acceptance scenarios**:

1. **Given** a pull request, **when** CI runs, **then** every example in
   `examples/` runs without a display, and the job fails if one fails.

### Edge cases

- Points on a unit boundary: model ids can differ only at points whose
  value is within the value tolerance of the boundary. All other points
  must have the same id.
- NaN points (outside the volume of a fault, or outside a region): both
  engines must have the same NaN points, except at points that are within
  the value tolerance of the edge of the volume or region.
- An example that needs a display: it runs with an off-screen backend.
- A reference made on another computer: the comparison uses tolerances,
  not exact values.
- An analytic case with a misfit near 0: the misfit tolerance uses an
  absolute floor (FR-004).

## Requirements

### Functional requirements

- **FR-001** (story 1): These examples MUST have a build case:
  - `examples/1_basic`: all, except `plot_1_data_preparation.py`,
    `plot_3_model_visualisation.py`, `plot_8_exporting.py` and
    `plot_9_unconformity_stack_performance.py`;
  - `examples/2_fold`: all;
  - `examples/3_fault`: all;
  - `examples/4_advanced`: `plot_1_model_from_geological_map.py` and
    `plot_3_local_weights.py`.
- **FR-002** (story 1): A build case MUST be a model recipe of spec 012 and
  its data, so that each engine under test builds it from the same
  definition (C-004).
- **FR-003** (stories 1 to 3): The geological comparison MUST measure:
  - model-id agreement on a regular grid of 100 × 100 × 50 cells in the
    model box (fraction of equal cells);
  - the largest distance between matching surfaces, for each feature;
  - the misfit at the value and orientation data, for each feature;
  - the fault displacement at stated points, for each fault;
  - the NaN points.
- **FR-004** (stories 1 to 3): The comparison MUST have two tolerance tiers:
  - **same-field tier**: the two engines use the same solved fields (for
    example native evaluation of a field that Python solved). Values and
    positions agree within 1e-8 × the box size; gradients within 1e-6 of
    the gradient norm; model ids and NaN points are the same, except at
    boundaries.
  - **re-solve tier**: the engines solve the fields separately. Model-id
    agreement, surface distance and misfit agree within the tolerances of
    C-002. The misfit tolerance has an absolute floor of 1e-3 × the box
    size.
- **FR-005** (story 2): The suite MUST contain these analytic cases, each
  with its measure:
  - flat layers: depth of each surface along a vertical line;
  - a dipping plane: dip and dip direction of the surface;
  - a single fault with a known throw: displacement of a surface across
    the fault;
  - a fault with a known tip: displacement 0 beyond the tip;
  - an erosional unconformity: units above the unconformity surface are
    not cut by older surfaces;
  - a fold with a known shape (C-003): the measure of C-003.
- **FR-006** (story 3): The comparison MUST run for any two engines and
  MUST write a machine-readable report (one record for each case and
  measure) that specs 009 to 011 can use as their gate.
- **FR-007** (story 3): A case that an engine cannot build MUST be reported
  as not supported, with the reason.
- **FR-008** (story 4): CI MUST run all examples without a display on each
  pull request.
- **FR-009**: The reference results MUST be made again only with an explicit
  command, and the pull request that changes them MUST say why.
- **FR-010**: The default `pytest` run MUST take at most 5 minutes more than
  before this spec, on the CI runner. The plan measures the time before
  this spec. Larger cases MUST be marked and run in a separate CI job.
- **FR-011** (story 3): Each stage spec (009 to 011) MUST list the build
  cases that its engine must build. For a listed case, "not supported"
  MUST fail the comparison.
- **FR-012**: Each reference result MUST record the computer, the operating
  system, the thread count and the commit that made it.

## Success criteria

- **SC-001**: Every example of FR-001 has a build case that passes on
  master.
- **SC-002**: The 6 analytic cases of FR-005 pass on master.
- **SC-003**: The comparison of the scipy `cg` build and the
  `solver="native"` build passes the re-solve tier for all cases that the
  native solver supports.
- **SC-004**: A change of the regularisation by a factor of 10 in any one
  example case (not the analytic cases) makes that case fail.
- **SC-005**: The CI example job passes on master and fails when one example
  is broken.
- **SC-006**: A changed reference without a reason in the pull request is
  found by a CI check.

## Out of scope

- The intrusion workflow (Stage 6, `create_and_add_intrusion`).
  `examples/3_fault/plot_1_faulted_intrusion.py` is a fault example on
  intrusion data, so it is in scope.
- Performance tests. The benchmarks of specs 003 and 007 stay as they are.
- A change to the existing golden tests of spec 003.
- `examples/4_advanced/plot_2_using_logging.py` (logging only) and
  `plot_4_2d_interpolation_comparison.py` (2D interpolators, no model):
  they run in CI (FR-008) but have no build case.

## Clarifications

- **C-001 Purpose.** The suite has two purposes: show that the present
  code is correct (analytic cases) and show that a new engine agrees
  (comparison). **Answer** (maintainer, 2026-12-02): yes, both.
- **C-002 Tolerances of the re-solve tier.** **Answer** (maintainer,
  2026-12-02): model-id agreement ≥ 99.5 % of grid cells, surface
  distance ≤ 1e-3 × box size, misfit ≤ reference misfit × 1.1 or the
  absolute floor, whichever is larger.
- **C-003 Fold analytic case.** **Answer** (maintainer, 2026-12-02): use
  the synthetic refolded-fold model of Laurent et al. (2016), with its
  known generating geometry as the truth. Only the sampled data
  (`refolded_fold.csv`) is in the package today. The plan MUST get the
  generating geometry and state the measure. If it cannot be found, the
  fallback is a cylindrical fold made from a sine function with a stated
  wavelength, amplitude and axis.
- **C-004 Definition of a build case.** **Answer** (maintainer,
  2026-12-02): the recipe is made complete first (spec 012), and each
  build case is a recipe.
