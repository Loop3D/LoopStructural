# Feature spec: Native model core, stage 3: folds and tetrahedral meshes

**Feature**: `011-native-folds-and-meshes` | **Created**: 2026-12-02 | **Status**: Draft, reviewed 2026-12-02

**Input**: After spec 010 the native model builds stratigraphy and faults
on structured grids. Folded features and fold frames use tetrahedral
meshes, the fold interpolator and the scipy solver, all outside the native
model. This stage moves them into the native model, so that the native
model can build and evaluate every fold and fault example.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Measurements of 2026-11-27 (refolded-fold example, branch of pull
  request 431, i7-12700H, one profiled run; profiling makes Python code
  slower, so the plan measures again, see FR-012): build 22.5 s;
  evaluation of 500 000 points 2.4 s.
  - About half of the build is the scipy `cg` solve. The native solver
    does not support the fold interpolator or tetrahedral supports.
  - The fold constraints need the gradient of the fold frame at each
    element. The search for the element that holds a point on the
    tetrahedral mesh takes 6.3 s, the element gradients 1.9 s. This code
    is Python.
  - The edge-jump regularisation of the P1 interpolator takes 3.1 s.
  - About half of the evaluation time is the element search.
- What the fold workflow does today:
  - **Fold frame**: a structural frame of three coordinates. A folded fold
    frame has coordinate 0 on a tetrahedral mesh (fold interpolator, or
    P2 fold interpolator) and coordinates 1 and 2 on the structured grid
    (finite difference). One frame can use two supports.
  - **Fold constraints**, each with a weight: fold orientation, fold axis,
    fold normalisation (with a sign check that can invert the fold norm)
    and a fold regularisation with three weights. When the normalisation
    weight is 0, gradient data is used in place of normal data.
  - **Fold axis**, from one of three sources: given by the user; the mean
    of the intersection lineations (`av_fold_axis`); or a fold axis
    rotation profile fitted to the data, with an axis wavelength.
  - **Fold limb rotation**: a profile fitted to the rotation angles of the
    data, with a limb wavelength. If no wavelength is given, an
    S-variogram gives a first guess. Built-in profile types: Fourier
    series and trigonometric.
  - The P2 fold interpolator has a sample rule (`gauss4` or `centroid`).
- The profile fit is one scipy `curve_fit` call on the rotation-angle data,
  and the S-variogram is a small computation. The examples read the fitted
  profile and the S-variogram after the build to plot them.
- The refolded-fold example builds the youngest fold frame with
  `solver="lu"` and `damp=True`.
- Dependencies: spec 010 merged.
- Words used in this spec:
  - **tetrahedral mesh**: the structured tetrahedral support of the P1 and
    P2 interpolators.
  - **folded feature**: a foliation or a fold frame that a fold frame
    deforms.

## User scenarios and tests

### User story 1: Evaluate fields on tetrahedral meshes natively (priority: P1)

A user evaluates a feature that was interpolated on a tetrahedral mesh.
The element search, the values and the gradients are computed natively.

**Why this priority**: the fold build (story 2) needs it, and it makes the
evaluation of folded models faster on its own.

**Independent test**: evaluate each P1 and P2 field of the spec 008 cases
natively and with the present code, and compare with the same-field tier
of spec 008.

**Acceptance scenarios**:

1. **Given** a field on a tetrahedral mesh, **when** it is evaluated at
   points, **then** the values and gradients pass the same-field tier, with
   the same NaN points.
2. **Given** the refolded-fold case, **when** 500 000 points are evaluated,
   **then** the time meets SC-003.

### User story 2: Build folds natively (priority: P1)

A user builds a model with fold frames, folded fold frames and folded
foliations. The native model computes the fold constraints, and assembles
and solves the fold interpolators.

**Why this priority**: folds are one of the main workflows, and today
they get no benefit from the native code.

**Independent test**: build the fold cases of spec 008 natively and with
the present code, and compare with the re-solve tier.

**Acceptance scenarios**:

1. **Given** each fold case of spec 008, **when** it is built natively,
   **then** the re-solve tier passes, the native misfit is at most the
   Python misfit × 1.1, and the fold analytic case passes.
2. **Given** the refolded-fold case, **when** it is built natively, **then**
   the build time meets SC-002.

### User story 3: Fitted fold profiles (priority: P2)

A user builds a fold whose rotation profiles are fitted to the data. The
native build uses the fitted profiles, and the user can still read the
fitted profile and the S-variogram after the build.

**Why this priority**: the examples plot the fitted profiles; the fold is
only correct if the profile is the same.

**Independent test**: build the fold examples natively, read the fitted
profile parameters, and compare with the Python build.

**Acceptance scenarios**:

1. **Given** each built-in profile type, **when** the model builds, **then**
   the native build uses profile parameters equal to those of the Python
   fit. [NEEDS CLARIFICATION: C-004, where the fit runs.]
2. **Given** a built fold, **when** the user reads the fitted profile and
   the S-variogram, **then** they are available as before.

### Edge cases

- A fold frame with too few data to fit a profile: the same error or
  warning as today.
- A point outside the mesh: NaN, as today.
- A faulted fold (the spec 003 case `faulted_fold`).
- A P2 fold (the P2 fold example).
- A change of a profile or of the fold weights: the feature is stale
  (spec 009 rules), as the profile notifies its feature today.

## Requirements

### Functional requirements

- **FR-001** (story 1): The native model MUST hold fields on tetrahedral
  meshes (P1 and P2 fold) and MUST evaluate their values and gradients.
- **FR-002** (story 2): The native model MUST support fold frames and
  folded fold frames whose coordinates use different supports.
- **FR-003** (story 2): The native model MUST compute the fold orientation,
  fold axis, fold normalisation and fold regularisation constraints, each
  with its weight, with the fold-norm sign check and the change to
  gradient data when the normalisation weight is 0.
- **FR-004** (story 2): The native model MUST support the three sources of
  the fold axis (given, mean of the intersection lineations, fitted axis
  rotation profile).
- **FR-005** (story 2): The native model MUST assemble and solve the fold
  interpolator, the P1 interpolator (with the edge-jump regularisation) and
  the P2 fold interpolator (with both sample rules).
- **FR-006** (story 3): The native build MUST use built-in fold rotation
  profiles (Fourier series, trigonometric) with the fitted parameters.
- **FR-007** (story 3): After a build, the fitted profiles and the
  S-variogram MUST be readable as today.
- **FR-008** (story 2): The solver settings that the fold examples use
  (`solver="lu"`, `damp=True`) MUST give a result that passes the re-solve
  tier. [NEEDS CLARIFICATION: C-005.]
- **FR-009**: The rules of specs 009 and 010 (stale features, warm start,
  fallback with a log, thread safety) MUST apply to folded features.
- **FR-010** (story 2): The build cases that the native model must build
  (spec 008 FR-011): all spec 008 cases, except cases with Python-function
  features or profiles, regions, inequality features, splays or
  intrusions.
- **FR-011** (story 1): Gradients MUST have their own tolerance (spec
  008 FR-004, same-field tier).
- **FR-012**: Before the plan sets the targets of SC-002 and SC-003, it MUST
  measure the baselines again (median of 3 runs, no profiler, reference
  computer, a stated commit, after spec 010).

## Success criteria

- **SC-001**: All cases of FR-010 pass the re-solve tier of spec 008, and
  the native misfit is at most the Python misfit × 1.1.
- **SC-002**: The refolded-fold case builds natively in at most 25 % of the
  baseline of FR-012 (today 22.5 s, profiled).
- **SC-003**: The evaluation of 500 000 points of each feature of the
  refolded-fold case takes at most 15 % of the baseline of FR-012 (today
  2.4 s, profiled), all threads, reference computer.
- **SC-004**: Every example of `examples/1_basic`, `examples/2_fold` and
  `examples/3_fault` that spec 008 FR-001 lists builds natively, and the
  log has no fallback line. `examples/4_advanced` is not included because
  its examples use settings outside this stage.

## Out of scope

- Intrusions (Stage 6).
- New fold methods.
- Profiles given as Python functions: spec 009, C-002.
- Constant-norm interpolation and the plain P2 interpolator: no example
  uses them (C-001).
- The removal of the Python engine: spec 009, C-003.

## Clarifications

- **C-001 Constant norm and plain P2.** **Answer** (from the review
  evidence, 2026-12-02; the maintainer can change it): out of scope. No
  example uses them.
- **C-002 Python fold profiles.** Follow the answer of spec 009, C-002.
- **C-003 Tolerance of the fold build.** **Answer** (from the review,
  2026-12-02): the gate is the spec 008 comparison of all fold cases plus
  the fold analytic case, and the native misfit is at most the Python
  misfit × 1.1. The fitted parameters are not a gate if the fit stays in
  Python (C-004).
- **C-004 Where the profile fit runs.** [NEEDS CLARIFICATION: (a) the fit
  stays in Python (one cheap `curve_fit` call); the native model gets the
  profile type and the fitted parameters, so the profiles are exactly the
  same; (b) the fit moves to native code, and the gate compares fitted
  parameters with a tolerance.]
- **C-005 LU and damping.** [NEEDS CLARIFICATION: (a) the native solver
  treats `solver="lu"` and `damp=True` as its own solver with a ridge
  term, and the result must pass the re-solve tier; (b) a feature with
  these settings uses the Python build; (c) the native model gets a
  direct (LU) solver.]
