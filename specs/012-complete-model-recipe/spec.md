# Feature spec: Complete model recipe

**Feature**: `012-complete-model-recipe` | **Created**: 2026-12-02 | **Status**: Draft

**Input**: The maintainer decided (spec 008, C-004) that each golden build
case is a model recipe, and that the recipe is made complete first. The
recipe also becomes the input contract of the native model core (specs 009
to 011, ROADMAP Stage 5). Today the recipe can describe only foliations.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Stage 3 of the ROADMAP added a provisional recipe (schema
  `LoopStructural.GeologicalModelRecipe`, version 1) with JSON read and
  write functions.
- A version 1 recipe keeps: the bounding box, the stratigraphic column, the
  data (inline or as a file reference), and for each feature its name, a
  kind, the names of its faults and an empty list of regions.
- When a version 1 recipe is loaded, each feature is made again as a
  foliation. The kind is not used. The recipe does not keep:
  - fault geometry (centre, normal, slip vector, axes), displacement and
    displacement profile, the number of displacement steps, and the
    relations between faults (cut, abut, splay);
  - unconformities (erosional, onlap) and their values;
  - fold frames, folded fold frames, folded foliations and their fold
    settings (fold axis source, wavelengths, weights, profile types);
  - interpolator and solver settings (interpolator type, number of
    elements, buffer, regularisation and data weights, solver, damping);
  - regions.
- `tests/fault_evaluation/data/recipes.json` is a separate, test-only
  description of about 20 fault and unconformity models. It shows which
  fault settings the golden tests need.
- Users and the QGIS plugin make models with `GeologicalModel` methods
  (`create_and_add_foliation`, `create_and_add_fault`,
  `create_and_add_fold_frame`, `create_and_add_folded_foliation`,
  `add_unconformity`, and others). A complete recipe must describe each of
  these calls and its settings.
- Words used in this spec:
  - **recipe**: a description of a model as plain data (names, numbers,
    lists, the data table or a reference to it), with no Python objects.
  - **round trip**: write a recipe from a model, load it, and build it.
  - **supported model**: a model whose features can all be written to a
    recipe (FR-002).

## User scenarios and tests

### User story 1: Round trip of every example model (priority: P1)

A developer makes the model of an example with a script, writes its recipe,
loads the recipe into a new model and builds it. The new model is the same
as the model of the script.

**Why this priority**: spec 008 uses recipes as build cases, and the native
model core uses the recipe as its input.

**Independent test**: for each example of spec 008 FR-001, build the model
with the script and from its recipe, and compare.

**Acceptance scenarios**:

1. **Given** an example model, **when** its recipe is written, loaded and
   built, **then** the built model passes the same-field tier of spec 008
   against the model of the script (same engine, same settings).
2. **Given** a recipe of an example, **when** it is written again from the
   loaded model, **then** the second recipe is equal to the first.

### User story 2: Write a model by hand (priority: P1)

A user writes or changes a recipe in a text editor (for example a higher
regularisation for one feature, or a new fault displacement), loads it
and builds the model, with no Python model code.

**Why this priority**: this is outcome 1 of the ROADMAP, and it is how a
user or a tool (for example map2loop) gives a model to the native core.

**Independent test**: change one setting of each kind in a recipe file,
build, and compare with a script that makes the same change.

**Acceptance scenarios**:

1. **Given** a recipe with a changed regularisation weight, **when** it is
   built, **then** the result is the same as a script that sets that
   weight.
2. **Given** a recipe with an error (an unknown key, a wrong type, a fault
   name that does not exist), **when** it is loaded, **then** the error
   names the place in the recipe and the problem.

### User story 3: Old recipes still load (priority: P1)

A user has a version 1 recipe. It loads in the new version and gives the
same model as before.

**Why this priority**: the 1.x line stays backward compatible (ROADMAP
versioning policy).

**Independent test**: load the version 1 fixtures of the present tests.

**Acceptance scenarios**:

1. **Given** a version 1 recipe, **when** it is loaded, **then** the model
   is the same as with the present code.

### User story 4: Models that a recipe cannot describe (priority: P2)

A user has a model with a part that a recipe cannot describe (a feature
defined by a Python function, or an intrusion). The user learns this when
the recipe is written, not later.

**Why this priority**: a recipe that loses a part of a model without an
error gives a wrong model later.

**Independent test**: write the recipe of a model with a
`LambdaGeologicalFeature`.

**Acceptance scenarios**:

1. **Given** a model with a part that a recipe cannot describe, **when**
   the recipe is written, **then** it fails with an error that names the
   feature and the reason.

### Edge cases

- Data given as a file reference that does not exist: an error that names
  the path.
- A fault that cuts a fault that is defined later in the recipe: the
  recipe loads (the order of the features in the file is not the order of
  the build).
- A model with no data for a feature: the same error as the script gives.
- Numbers: values that are written and loaded again are equal to the
  last bit.
- A recipe from a newer version: a clear error that names both versions.

## Requirements

### Functional requirements

- **FR-001** (story 1): A recipe MUST describe these model parts and all
  their settings: foliations, faults (geometry, displacement, displacement
  profile, number of steps, the faults that cut, abut or splay with it),
  fault frames, unconformities (erosional and onlap), fold frames, folded
  fold frames, folded foliations (fold axis source, wavelengths, fold
  weights, built-in rotation profile types), the stratigraphic column,
  regions of the built-in kinds, and the interpolator and solver settings
  of each feature.
- **FR-002** (story 1): Each `GeologicalModel` method that adds a feature
  of FR-001 MUST have a recipe form with the same settings and the same
  defaults.
- **FR-003** (story 1): A model built from a recipe MUST pass the same-field
  tier of spec 008 against the model of the script.
- **FR-004** (story 1): Writing the recipe of a loaded recipe MUST give the
  same recipe.
- **FR-005** (story 2): The recipe format MUST have a published schema, and
  a recipe MUST be checked against it when it is loaded. Errors MUST name
  the place in the recipe.
- **FR-006** (story 2): A recipe MUST contain only plain data, so that a
  program in another language (for example the native core) can read it.
- **FR-007** (story 3): Version 1 recipes MUST load and give the same model
  as with the present code. The new format MUST have version 2.
- **FR-008** (story 4): Writing a recipe of a model with a part that a
  recipe cannot describe MUST fail with an error that names the feature
  and the reason (C-002).
- **FR-009**: The fault and unconformity models of
  `tests/fault_evaluation/` MUST be expressible as recipes.
- **FR-010**: New recipes MUST be written in YAML. Version 1 JSON recipes
  MUST still load, and the present JSON write functions MUST stay in 1.x
  (C-004).
- **FR-011**: The solved fields of a built model MUST be writable to a
  separate file next to the recipe. A recipe with this file MUST load
  without a new solve, and a recipe without it MUST load and solve
  (C-003).

## Success criteria

- **SC-001**: Every example of spec 008 FR-001 passes the round trip of
  story 1 (same-field tier and equal recipes).
- **SC-002**: All version 1 fixtures of the present tests load and give the
  same models.
- **SC-003**: Each of the about 20 models of `tests/fault_evaluation/` has a
  recipe that builds the same model as its present test definition.
- **SC-004**: A test changes one setting of each kind of FR-001 in a recipe
  and checks that the built model changes in the same way as with a
  script.
- **SC-005**: Each error case of story 2 scenario 2 gives a message that
  names the place in the recipe.

## Out of scope

- Intrusions (Stage 6).
- Features and profiles defined by Python functions (spec 009, C-002).
- The native model core (specs 009 to 011).
- A graphical editor for recipes.

## Clarifications

- **C-001 Order.** **Answer** (maintainer, 2026-12-02): the recipe is made
  complete before spec 008, and golden build cases are recipes.
- **C-002 Parts that a recipe cannot describe.** **Answer** (maintainer,
  2026-12-02): writing the recipe fails with an error that names the
  feature and the reason. A recipe is never incomplete without an error.
- **C-003 Solved fields.** **Answer** (maintainer, 2026-12-02): the recipe
  keeps only the definition. The solved fields go in an optional separate
  file.
- **C-004 File format.** **Answer** (maintainer, 2026-12-02): YAML only
  for new recipes. Derived from the 1.x compatibility rule (the maintainer
  can change it): version 1 JSON recipes still load (JSON is valid YAML),
  and the present JSON functions stay until 2.0.
