# Feature spec: Native model core, stage 2: build stratigraphy and faults

**Feature**: `010-native-model-build` | **Created**: 2026-12-02 | **Status**: Draft

**Input**: After spec 009 the native model evaluates a built model. The
build (data preparation for each feature, assembly of the constraints,
the solve, and the restoration of data through faults) is still Python
plus a native solver. This stage moves the build of foliations, fault
frames and unconformities into the native model.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Measurements of 2026-11-27 (branch of pull request 431, i7-12700H):
  - Stratigraphy model (`load_claudius`, 110 000 unknowns): 35.0 s with
    the default scipy `cg` solver, 2.3 s with `solver="native"`.
  - Fault and foliation (`load_intrusion` data): 72.8 s with `cg`, 5.6 s
    with `solver="native"`; 5.5 s of the 5.6 s is in the native solve.
  - 94-fault model: 179 s. About 88 % is in fault builders that evaluate
    fault frames at the data of other features, in small batches. The
    solve is about 10 %.
- The native solver (`loop_interpolation_core`) is opt-in. The default is
  scipy `cg`. It supports only the finite-difference interpolator on a
  uniform, not rotated grid, without regions, inequality features,
  constant-norm iterations or custom operators.
- Today a user changes a model through builders and interpolators
  (`feature.builder`, `interpolator`) and through `GeologicalModel`
  methods. The builders track their state with an `up_to_date` flag.
- Dependencies: spec 009 merged. Spec 008 gives the acceptance comparison.
- Words used in this spec:
  - **feature definition**: the inputs of one feature: data, interpolator
    type and settings (for example regularisation weights), solver
    settings, the faults that act on it, regions. It is the part of the
    recipe for that feature.
  - **build result**: the solved field of a feature, derived from its
    definition and from the features it depends on.
  - **stale**: a build result whose definition, or a dependency, changed.
  - **warm start**: a solve that starts from the previous solution.

## User scenarios and tests

### User story 1: Build stratigraphy and faults natively (priority: P1)

A user builds a model of foliations, fault frames and unconformities. The
native model prepares the data, restores the data through the faults,
assembles and solves each feature, with no Python call for each feature or
each fault.

**Why this priority**: the build is now the slowest part of a model, and
most of the time of a faulted build is at the border between Python and
native code.

**Independent test**: build each supported case of spec 008 natively and
with the present code, and compare.

**Acceptance scenarios**:

1. **Given** a supported build case, **when** it is built natively,
   **then** the geological comparison of spec 008 passes.
2. **Given** the 94-fault model, **when** it is built natively, **then** the
   build takes at most 20 s (today 179 s).

### User story 2: Change a setting and build again (priority: P1)

A user built a model with value constraints and wants more regularisation
on one feature. The user changes the weight and calls `model.update()`.
Only that feature and the features that depend on it are solved again, and
each solve starts from the previous solution.

**Why this priority**: interactive change of parameters is the main use in
the QGIS plugin.

**Independent test**: build a model, change the regularisation of one
feature, update, and compare with a model built from the start with the new
weight.

**Acceptance scenarios**:

1. **Given** a built model, **when** the regularisation of feature A
   changes and the model updates, **then** A and the features that depend
   on A are solved again, and no other feature is solved.
2. **Given** the same change, **when** the model updates, **then** the
   result agrees with a model built from the start (spec 008 comparison).
3. **Given** a small change of a weight, **when** the feature is solved
   again with a warm start, **then** the solve takes fewer iterations than a
   solve from zero.

### User story 3: Supported settings (priority: P2)

A user uses the interpolator settings of the present examples (data
weights, regularisation, interface constraints, regions, inequality
constraints). The native build supports them, or says clearly that it uses
the Python build for that feature.

**Acceptance scenarios**:

1. **Given** a feature with a setting that the native build does not
   support, **when** the model builds, **then** that feature uses the
   Python build, the log names the feature and the setting, and the model
   is correct.

### Edge cases

- A feature with no data: the same error as today.
- A solve that does not converge: the same warning and the same result
  rule as the native solver today (the last iterate).
- A fault that changes: all features that the fault acts on are stale.
- A change of the bounding box: all features are stale.
- A cancelled build (for example from the QGIS plugin): the model keeps
  its last complete state.

## Requirements

### Functional requirements

- **FR-001** (story 1): The native model MUST build foliations, fault
  frames and unconformities from their feature definitions, with the
  finite-difference interpolator on structured grids.
- **FR-002** (story 1): The native build MUST restore the data of a feature
  through its faults inside the native model, for all data of the feature
  at once.
- **FR-003** (story 1): The order of the build MUST follow the dependencies
  between features (faults before the features they act on). Features that
  do not depend on each other MAY be built at the same time.
- **FR-004** (story 2): A change of a feature definition through the Python
  API MUST mark that feature and its dependents as stale. `update` MUST
  build only stale features.
- **FR-005** (story 2): A feature that is built again MUST start from its
  previous solution when the grid has not changed.
- **FR-006** (story 3): The native build MUST support: value, gradient,
  normal and tangent constraints, interface constraints, data weights,
  regularisation weights, regions and inequality constraints.
  [NEEDS CLARIFICATION: see C-001.]
- **FR-007** (story 3): A feature with a setting that the native build does
  not support MUST use the Python build and MUST log the feature and the
  setting once.
- **FR-008**: The present builder and interpolator objects
  (`feature.builder`, `feature.interpolator`) MUST stay readable.
  [NEEDS CLARIFICATION: see C-002.]
- **FR-009**: A build that is cancelled or fails MUST leave the last
  complete state of the model.

## Success criteria

- **SC-001**: All supported build cases of spec 008 pass the comparison
  with the present Python build.
- **SC-002**: The 94-fault model builds in at most 20 s on the reference
  computer (today 179 s).
- **SC-003**: The claudius case builds in at most 3 s (2.3 s today with
  `solver="native"`, 35 s with the default solver).
- **SC-004**: After a change of one regularisation weight, an update of the
  claudius case takes at most 50 % of a build from zero.
- **SC-005**: The test suite passes, and the QGIS-plugin compatibility job
  passes against the plugin version released with this change.

## Out of scope

- Folds, tetrahedral meshes (P1, P2) and constant-norm interpolation:
  spec 011.
- Intrusions (Stage 6).
- New interpolation methods.

## Clarifications

- **C-001 Supported constraints.** [NEEDS CLARIFICATION: must regions and
  inequality constraints be native in this stage, or can they use the
  Python build until a later stage? Recommended: native in this stage if
  the examples use them, else later.]
- **C-002 Builder objects.** Users change `feature.builder` and
  `interpolator` objects directly today. [NEEDS CLARIFICATION: (a) they
  stay as editable proxies that change the feature definition; (b) they
  become read-only and the user edits through `GeologicalModel` methods
  only. The plugin can change (spec 009, C-001), so (b) does not block the
  plugin; it changes only user scripts that edit builders. Recommended:
  (b), with editing methods on `GeologicalModel` for each setting that the
  examples and the plugin change.]
- **C-003 Default solver.** [NEEDS CLARIFICATION: before this stage, must
  the native solver become the default for supported features when it is
  installed (a small separate change that gives most of the speed-up of
  SC-003 now)? Recommended: yes, as its own small spec or pull request.]
