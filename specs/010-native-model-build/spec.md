# Feature spec: Native model core, stage 2: build stratigraphy and faults

**Feature**: `010-native-model-build` | **Created**: 2026-12-02 | **Status**: Draft, reviewed 2026-12-02

**Input**: After spec 009 the native model evaluates a built model. The
build (data preparation for each feature, restoration of data through
faults, assembly of the constraints and the solve) is still Python plus a
native solver. This stage moves the build of foliations, fault frames and
unconformities into the native model.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Measurements of 2026-11-27 (branch of pull request 431, i7-12700H, one
  run each; the plan measures again, see FR-010):
  - Stratigraphy model (`load_claudius`, 110 000 unknowns): 35.0 s with
    the default scipy `cg` solver, 2.3 s with `solver="native"`.
  - Fault and foliation (`load_intrusion` data): 72.8 s with `cg`, 5.6 s
    with `solver="native"`; 5.5 s of the 5.6 s is in the native solve.
  - 94-fault model, scipy `cg` solver: 179 s. 105 s is in 78 420 calls
    that restore an average of 3 data points through faults, while fault
    builders evaluate fault frames at the data of other features. Most of
    each call is a Python check of the state of the fault chain. About
    10 % is the solve.
- The native solver (`loop_interpolation_core`) is opt-in. The default is
  scipy `cg`. The native solver supports the finite-difference
  interpolator on a uniform 3D grid that is not rotated, with value,
  gradient, normal and tangent constraints, interface constraints (`star`
  mode), value inequalities and inequality pairs from the data. It does
  not support:
  - inequality features (`add_inequality_feature`);
  - extra sparse rows added to the least-squares system, which includes
    the equality constraints of fault splays (`add_splay`);
  - regions, 2D supports, rotated or rectilinear grids, custom operators;
  - `use_regularisation_weight_scale`, `regularisation_matrix_free`,
    constant-norm iterations;
  - interface pair modes `all` and `chain`;
  - subclasses of the finite-difference interpolator without native
    support.
- No example uses regions, inequality features, constant norm or splays.
  The fault-network example uses cutting faults.
- Today a user changes a model through builders and interpolators
  (`feature.builder`, `feature.interpolator`) and through
  `GeologicalModel` methods.
- `GeologicalModel.update` has no way to cancel a build today; it takes
  only a progress callback.
- Dependencies: spec 009 merged. Spec 008 gives the acceptance comparison.
  Spec 009 defines how a change marks features as out of date (stale).
- Words used in this spec:
  - **feature definition**: the inputs of one feature: data, interpolator
    type and settings (for example regularisation weights), solver
    settings, the faults that act on it.
  - **build result**: the solved field of a feature, made from its
    definition and from the features that it depends on.
  - **stale**: a build result whose definition, or one of its
    dependencies, changed.
  - **warm start**: a solve that starts from the previous solution.

## User scenarios and tests

### User story 1: Build stratigraphy and faults natively (priority: P1)

A user builds a model of foliations, fault frames and unconformities. The
native model prepares the data, restores the data through the faults,
assembles and solves each feature.

**Why this priority**: the build is now the slowest part of a model. In a
faulted build most of the time is at the border between Python and native
code.

**Independent test**: build each case of FR-011 natively and with the
present code, and compare with the re-solve tier of spec 008.

**Acceptance scenarios**:

1. **Given** a case of FR-011, **when** it is built natively, **then** the
   re-solve tier of spec 008 passes.
2. **Given** the 94-fault model, **when** it is built natively, **then** the
   build time meets SC-002.

### User story 2: Change a setting and build again (priority: P1)

A user built a model with value constraints and wants more regularisation
on one feature. The user changes the weight and calls `model.update()`.
Only the stale features are solved again, and each solve starts from the
previous solution.

**Why this priority**: interactive change of parameters is the main use in
the QGIS plugin.

**Independent test**: build a model with at least three features, change
the regularisation of one feature, update, and compare with a model built
from the start with the new weight.

**Acceptance scenarios**:

1. **Given** a built model, **when** the regularisation of feature A
   changes and the model updates, **then** only the features that spec
   009 marks as stale are solved again.
2. **Given** the same change, **when** the model updates, **then** the
   result passes the re-solve tier against a model built from the start.
3. **Given** a regularisation weight multiplied by 1.1, **when** the feature
   is solved again with a warm start, **then** the solve takes fewer
   iterations than a solve from zero, and the iteration count is in the
   solve report.

### User story 3: Settings that the native build does not support (priority: P2)

A user uses a setting that the native build does not support (for example a
region, an inequality feature or a fault splay). The model is still
correct, and the user can see which feature used the Python build.

**Why this priority**: users must never be blocked, and a silent fallback
hides a slow build.

**Independent test**: build a model with a region on one feature, natively
and with the present code, and compare. Check the log.

**Acceptance scenarios**:

1. **Given** a feature with a setting that is not supported, **when** the
   model builds, **then** that feature uses the Python build, the log names
   the feature and the setting once, and the result passes the re-solve
   tier.

### Edge cases

- A feature with no data: the same error as today.
- A solve that does not converge: the same warning and the same result rule
  as the native solver today (the last iterate).
- A fault that changes, a fault that cuts a changed fault, an unconformity
  that changes, a change of the bounding box: the stale rules of spec 009
  apply.
- A build that fails: the model keeps its last complete state.

## Requirements

### Functional requirements

- **FR-001** (story 1): The native model MUST build foliations, fault
  frames and unconformities from their feature definitions, with the
  finite-difference interpolator on structured grids.
- **FR-002** (story 1): The native build MUST restore the data of a feature
  through its faults inside the native model.
- **FR-003** (story 1): The order of the build MUST follow the dependencies
  between features (faults before the features that they act on).
- **FR-004** (story 2): `update` MUST solve again only the features that
  spec 009 marks as stale.
- **FR-005** (story 2): A feature that is solved again MUST start from its
  previous solution when its grid has not changed.
- **FR-006** (stories 1 and 3): The native build MUST support the settings
  that the native solver supports today (Context). Regions and inequality
  features MAY use the Python build in this stage (C-001).
  [NEEDS CLARIFICATION: C-004, fault splays.]
- **FR-007** (story 3): A feature with a setting that the native build does
  not support MUST use the Python build and MUST log the feature and the
  setting once in a session.
- **FR-008**: `feature.builder` and `feature.interpolator` MUST stay
  readable. [NEEDS CLARIFICATION: C-002, whether they stay editable.]
- **FR-009**: A build that fails MUST leave the last complete state of the
  model.
- **FR-010**: Before the plan sets the targets of SC-002 and SC-004, it MUST
  measure the baselines again (median of 3 runs, no profiler, reference
  computer, a stated commit, after spec 009, with the scipy `cg` solver
  and with `solver="native"`).
- **FR-011** (story 1): The build cases that the native build must build
  (spec 008 FR-011): all spec 008 cases without folds, P1 or P2 fields,
  Python-function features, intrusions, regions, inequality features or
  splays.

## Success criteria

- **SC-001**: All cases of FR-011 pass the re-solve tier of spec 008.
- **SC-002**: The 94-fault model builds natively in at most 10 % of the
  scipy `cg` baseline of FR-010 (today 179 s).
  [NEEDS CLARIFICATION: C-005, the target.]
- **SC-003**: The claudius case builds natively in at most 1.3 × the
  `solver="native"` baseline of FR-010 (today 2.3 s).
- **SC-004**: In a case with at least three features, after a change of the
  regularisation of one feature by 1.1 ×, `update` takes at most 50 % of a
  build from zero. [NEEDS CLARIFICATION: C-005, the target.]
- **SC-005**: The test suite passes, and the QGIS-plugin compatibility job
  passes against the plugin version released with this change.
- **SC-006**: The case of story 3 logs one line that names the feature and
  the setting, and passes the re-solve tier.

## Out of scope

- Folds, tetrahedral meshes (P1, P2) and constant-norm interpolation:
  spec 011.
- Intrusions (Stage 6).
- New interpolation methods.
- A way to cancel a build (`update` has none today).
- The default solver of the present Python build (C-003).

## Clarifications

- **C-001 Supported constraints.** Must regions and inequality features be
  native in this stage? **Answer** (from the review evidence, 2026-12-02;
  the maintainer can change it): no. No example uses them. They use the
  Python build (FR-007) until a later spec.
- **C-002 Builder objects.** Users change `feature.builder` and
  `interpolator` objects directly today. [NEEDS CLARIFICATION: (a) they
  stay editable, and a change through them changes the feature definition
  (1.x); (b) they become read-only, and the user changes the model through
  `GeologicalModel` methods only. Option (b) changes the public API, so it
  needs a 2.0 note in the ROADMAP (constitution).]
- **C-003 Default solver.** Making the native solver the default for
  supported features when it is installed gives most of the speed-up
  of SC-003 now. **Answer** (from the review, 2026-12-02): it is not part of
  this spec. It is a small separate change.
- **C-004 Fault splays.** Fault networks can use splay equality constraints,
  and the native solver rejects them. [NEEDS CLARIFICATION: (a) native in
  this stage; (b) the Python build for a feature with a splay, until a
  later spec.]
- **C-005 Targets.** [NEEDS CLARIFICATION: confirm the proposed targets
  of SC-002 (10 % of the `cg` baseline) and SC-004 (50 % of a full build), or
  give others.]
