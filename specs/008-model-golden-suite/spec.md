# Feature spec: Golden suite for model builds

**Feature**: `008-model-golden-suite` | **Created**: 2026-12-02 | **Status**: Draft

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
    models. The solved fields are frozen in `data/fields.npz`. The tests
    check restoration, values, gradients and model ids. They do not check
    the solve.
  - `packages/loop_interpolation/tests/golden/`: interpolator results.
- No test builds a full model from its data and checks the result. The
  example gallery (`examples/1_basic` to `examples/4_advanced`) is not run
  in CI (ROADMAP, stage-release track, item 1).
- A new solver, a new assembly or a new thread count does not give the same
  field to 1e-8. A test that compares coefficients fails for differences
  that do not change the geology. The build tests must compare the
  geology that a user sees.
- A test that only compares a new implementation with the present one also
  accepts the bugs of the present one. Some cases must have a known answer.
- Words used in this spec:
  - **build case**: input data, a model definition (a recipe of stage 3)
    and reference results.
  - **geological comparison**: a comparison of model ids, surface
    positions, data misfit and fault displacement, with a tolerance.
  - **analytic case**: a build case whose correct result is known without
    LoopStructural (for example flat layers).
  - **engine**: the code that builds and evaluates a model. Today it is
    the Python code; specs 009 to 011 add a native engine.

## User scenarios and tests

### User story 1: Build cases from the examples (priority: P1)

A developer runs the test suite. Each modelling example of the gallery is
also a build case: the test builds the model from its data and compares
the result with stored reference results.

**Why this priority**: the examples are the workflows that users run. They
cover stratigraphy, unconformities, faults, fault networks and folds.

**Independent test**: run the build cases on master. They pass. Change the
regularisation of one case by a factor of 10. The case fails.

**Acceptance scenarios**:

1. **Given** a build case, **when** the test builds the model on the same
   computer and engine as the reference, **then** the geological comparison
   passes.
2. **Given** a build case and a change that moves a surface by more than
   the tolerance, **when** the test runs, **then** it fails and names the
   feature and the largest difference.

### User story 2: Analytic cases (priority: P1)

A developer runs build cases whose correct answer is known: flat layers,
a dipping plane, a single fault with a known throw, a fault that stops at
a known tip, an unconformity, a fold with a known wavelength and axis.

**Why this priority**: these cases check that the model is correct, not
only that it is the same as before.

**Independent test**: each analytic case passes on master within its
stated tolerance.

**Acceptance scenarios**:

1. **Given** flat layers, **when** the model is built, **then** each
   surface is at its known depth within the tolerance.
2. **Given** a single fault with a known throw, **when** the model is
   built, **then** the displacement of a surface across the fault is the
   known throw within the tolerance.
3. **Given** a fold with a known wavelength and axis, **when** the model is
   built, **then** the fitted wavelength and axis are within the tolerance.

### User story 3: Compare two engines (priority: P1)

A developer builds each case with two engines (for example the Python
engine and a native engine) and gets one report of the differences.

**Why this priority**: specs 009 to 011 use this comparison as their
acceptance gate.

**Independent test**: compare the Python engine with itself, with the
scipy `cg` solver and with `solver="native"`. The report shows the
differences per case and per measure.

**Acceptance scenarios**:

1. **Given** two engines, **when** the comparison runs, **then** the report
   gives, per case: model-id agreement, the largest surface distance, the
   data misfit of each engine and the fault displacement difference.
2. **Given** a case that one engine cannot build, **when** the comparison
   runs, **then** the report marks the case as not supported and does not
   stop.

### User story 4: The examples run in CI (priority: P2)

The CI runs the example gallery without a display, so that a change that
breaks an example fails a pull request.

**Why this priority**: the ROADMAP requires it for a stage release, and the
build cases of story 1 depend on the examples.

**Independent test**: break one example on purpose. The CI job fails.

**Acceptance scenarios**:

1. **Given** a pull request, **when** CI runs, **then** every example in
   `examples/` runs without a display and the job fails if one fails.

### Edge cases

- A build case with points on a unit boundary: model ids differ only within
  the value tolerance of the boundary.
- NaN points (outside a fault's volume or a region): the two engines must
  have the same NaN points.
- An example that downloads data or needs a display: it runs with cached
  data and an off-screen backend, or it is marked and skipped with a reason.
- A reference made on another computer: the comparison uses tolerances,
  not exact values.

## Requirements

### Functional requirements

- **FR-001** (story 1): Each modelling example in `examples/` MUST have a
  build case, except the examples listed in "Out of scope".
- **FR-002** (story 1): A build case MUST be defined by a recipe of stage 3
  and its data, so that any engine that reads a recipe can build it.
- **FR-003** (stories 1 to 3): The geological comparison MUST measure:
  - model-id agreement on a regular grid (fraction of equal cells);
  - the largest distance between matching surfaces, for each feature;
  - the misfit at the value and orientation data, for each feature;
  - the fault displacement at stated points, for each fault;
  - the NaN points.
- **FR-004** (stories 1 to 3): Each measure MUST have a stated tolerance,
  relative to the size of the model box.
  [NEEDS CLARIFICATION: the tolerances. Proposal: model-id agreement
  ≥ 99.5 % of grid cells, surface distance ≤ 1e-3 × box size, misfit not
  more than 10 % above the reference.]
- **FR-005** (story 2): The suite MUST contain at least these analytic
  cases: flat layers, a dipping plane, a single fault with a known throw,
  a fault with a known tip, an erosional unconformity, a fold with a known
  wavelength and axis.
- **FR-006** (story 3): The comparison MUST run for any two engines and
  MUST write a report per case and per measure.
- **FR-007** (story 3): A case that an engine cannot build MUST be reported
  as not supported, with the reason, and MUST NOT stop the comparison.
- **FR-008** (story 4): CI MUST run all examples without a display on each
  pull request.
- **FR-009**: The reference results MUST be made again only with an explicit
  command, and the pull request that changes them MUST say why.
- **FR-010**: The default `pytest` run MUST stay below its present duration
  plus 5 minutes. Larger cases MUST be marked and run in a separate CI job.

## Success criteria

- **SC-001**: Every example of `examples/1_basic`, `examples/2_fold` and
  `examples/3_fault` has a build case that passes on master.
- **SC-002**: The 6 analytic cases of FR-005 pass on master.
- **SC-003**: The comparison of the scipy `cg` solver and `solver="native"`
  on all cases that the native solver supports passes the tolerances of
  FR-004.
- **SC-004**: A change of the regularisation by a factor of 10 in any one
  case makes that case fail.
- **SC-005**: The CI example job passes on master and fails when one example
  is broken.

## Out of scope

- Intrusion cases. The intrusion workflow waits for Stage 6
  (`INTRUSIONS.md`, Phase D).
- Performance tests. The benchmarks of spec 003 and spec 007 stay as they
  are.
- A change to the existing golden tests of spec 003.
- Examples that only show visualisation or export
  (`plot_3_model_visualisation.py`, `plot_8_exporting.py`): they run in CI
  (FR-008) but have no build case.

## Clarifications

- **C-001 Purpose.** The suite has two purposes: show that the present
  code is correct (analytic cases) and show that a new engine agrees
  (comparison). **Answer** (maintainer, 2026-12-02): yes, both.
- **C-002 Tolerances.** [NEEDS CLARIFICATION: see FR-004.]
- **C-003 Fold analytic case.** [NEEDS CLARIFICATION: which fold case has a
  known answer that LoopStructural should match? Proposal: a cylindrical
  fold made from a sine function with a stated wavelength, amplitude and
  axis, sampled on a regular grid.]
