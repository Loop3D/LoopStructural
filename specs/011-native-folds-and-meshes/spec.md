# Feature spec: Native model core, stage 3: folds and tetrahedral meshes

**Feature**: `011-native-folds-and-meshes` | **Created**: 2026-12-02 | **Status**: Draft

**Input**: After spec 010 the native model builds stratigraphy and faults
on structured grids. Folded features and fold frames use tetrahedral
meshes, the fold interpolator and the scipy solver, all outside the native
model. This stage moves them into the native model, so that the native
model can build and evaluate every model of the examples except
intrusions.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Measurements of 2026-11-27 (refolded-fold model of
  `examples/2_fold/plot_2_refolded_folds.py`, branch of pull request 431,
  i7-12700H, one profiled run): build 22.5 s; evaluation of 500 000 points
  2.4 s.
  - About half of the build is the scipy `cg` solve. The native solver
    does not support the fold interpolator or the tetrahedral supports.
  - The fold constraints (`add_fold_constraints`) evaluate the gradient of
    the fold frame at each element. The search for the element that holds
    a point on the tetrahedral mesh takes 6.3 s, the element gradients
    1.9 s. This code is Python.
  - The edge-jump regularisation of the P1 interpolator takes 3.1 s.
  - About half of the evaluation time is the element search.
- The fold workflow also fits fold rotation angle profiles to the data
  (`SVariogram`, Fourier series profiles).
- Dependencies: spec 010 merged.
- Words used in this spec:
  - **tetrahedral mesh**: the structured tetrahedral support of the P1 and
    P2 interpolators.
  - **fold frame**: the structural frame that a fold uses.
  - **folded feature**: a foliation or a fold frame that a fold frame
    deforms.

## User scenarios and tests

### User story 1: Evaluate fields on tetrahedral meshes natively (priority: P1)

A user evaluates a feature that was interpolated on a tetrahedral mesh.
The element search, the values and the gradients are computed natively.

**Why this priority**: it is needed for the fold build (story 2) and it
makes the evaluation of folded models faster on its own.

**Independent test**: evaluate each P1 and P2 field of the spec 008 cases
natively and with the present code, and compare.

**Acceptance scenarios**:

1. **Given** a field on a tetrahedral mesh, **when** it is evaluated at
   points, **then** the values and gradients agree with the present code
   within 1e-8 × box size, with the same NaN points.
2. **Given** the refolded-fold model, **when** 500 000 points are
   evaluated, **then** it takes at most 0.3 s (today 2.4 s).

### User story 2: Build folds natively (priority: P1)

A user builds a model with fold frames and folded features. The native
model computes the fold constraints, assembles and solves the fold
interpolator.

**Why this priority**: folds are one of the main workflows, and today
they get no benefit from the native code.

**Independent test**: build the fold cases of spec 008 natively and with
the present code, and compare.

**Acceptance scenarios**:

1. **Given** each fold case of spec 008, **when** it is built natively,
   **then** the geological comparison passes, and the fold analytic case
   passes its tolerance.
2. **Given** the refolded-fold model, **when** it is built natively,
   **then** it takes at most 5 s (today 22.5 s).

### User story 3: Fold rotation angle profiles (priority: P2)

A user fits a fold rotation angle profile to the data (Fourier series,
trigonometric, or a profile given by the user). The fitted profile gives
the same fold as today.

**Acceptance scenarios**:

1. **Given** each built-in profile type, **when** the model builds, **then**
   the fitted parameters agree with the present code within a stated
   tolerance.
2. **Given** a profile given as a Python function, **when** the model
   builds, **then** it is correct. [NEEDS CLARIFICATION: see C-002.]

### Edge cases

- A fold frame with too few data to fit a profile: the same error or
  warning as today.
- A point outside the mesh: NaN, as today.
- A faulted fold (the spec 003 case `faulted_fold`).
- A P2 mesh (`examples/2_fold/plot_3_p2_fold.py`).

## Requirements

### Functional requirements

- **FR-001** (story 1): The native model MUST hold fields on tetrahedral
  meshes (P1 and P2) and MUST evaluate their values and gradients.
- **FR-002** (story 2): The native model MUST compute the fold constraints
  (fold axis, fold limb rotation, fold direction, fold normal) from the
  fold frame and the fold rotation angle profiles.
- **FR-003** (story 2): The native model MUST assemble and solve the fold
  interpolator and the P1 and P2 interpolators, including the edge-jump
  regularisation.
- **FR-004** (story 3): The built-in fold rotation angle profiles MUST be
  fitted with the same method as today.
- **FR-005**: Constant-norm interpolation MUST be supported.
  [NEEDS CLARIFICATION: see C-001.]
- **FR-006**: The rules of specs 009 and 010 (stale features, warm start,
  fallback with a log, thread safety) MUST apply to folded features.

## Success criteria

- **SC-001**: All fold cases of spec 008 pass the comparison with the
  present Python build.
- **SC-002**: The refolded-fold model builds in at most 5 s on the reference
  computer (today 22.5 s).
- **SC-003**: The evaluation of 500 000 points of the refolded-fold model
  takes at most 0.3 s (today 2.4 s).
- **SC-004**: Every example of `examples/1_basic`, `examples/2_fold` and
  `examples/3_fault` builds natively with no Python fallback.

## Out of scope

- Intrusions (Stage 6).
- New fold methods.
- The removal of the Python engine. A separate decision after this spec
  (see spec 009, C-003).

## Clarifications

- **C-001 Constant-norm interpolation.** [NEEDS CLARIFICATION: is
  constant-norm interpolation (spec 005 OP3) part of this stage, or a later
  one?]
- **C-002 Python fold profiles.** [NEEDS CLARIFICATION: follow the answer of
  spec 009, C-002.]
- **C-003 Tolerance of the profile fit.** [NEEDS CLARIFICATION: the profile
  fit is an optimisation. Proposal: the fold analytic case of spec 008 is
  the gate, not the fitted parameters.]
