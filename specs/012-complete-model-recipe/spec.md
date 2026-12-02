# Feature spec: Complete model recipe

**Feature**: `012-complete-model-recipe` | **Created**: 2026-12-02 | **Status**: Draft, reviewed and clarified 2026-12-02

**Input**: The maintainer decided (spec 008, C-004) that each golden build
case is a model recipe, and that the recipe is made complete first. The
recipe also becomes the input contract of the native model core (specs 009
to 011, ROADMAP Stage 5). Today the recipe can describe only foliations.

<!--
A spec says WHAT the user needs and WHY. It does not say HOW.
Write in ASD-STE100 Simplified Technical English.
-->

## Context

- Stage 3 of the ROADMAP added a recipe (schema
  `LoopStructural.GeologicalModelRecipe`, version 1) with JSON read and
  write methods. These methods are marked as provisional public API: they
  have no compatibility promise (`API.md`).
- A version 1 recipe keeps: the bounding box, the stratigraphic column, the
  data (inline or as a file reference), and for each feature its name, a
  kind, the names of its faults and an empty list of regions.
- When a version 1 recipe is loaded, each feature is made again as a
  foliation. The kind is not used. The recipe does not keep:
  - fault geometry (centre, normal, slip vector, axes), displacement,
    displacement profile, the number of displacement steps, and the
    relations between faults (cut, abut, splay);
  - unconformities (erosional, onlap) and the features that they cut;
  - fold frames, folded fold frames, folded foliations and their fold
    settings;
  - interpolator and solver settings;
  - regions;
  - the group mapping and the explicit unit values of the stratigraphic
    column (`StratigraphicColumn.to_dict` drops them).
- No version 1 recipe files are stored. The present tests make version 1
  recipes in memory.
- The order of the calls in a script has a meaning today: `faults=None`
  means "all faults that exist now", and `add_unconformity` cuts the
  features that were added before it.
- Settings arrive as open keyword arguments. An unknown key is ignored
  without a message: one example passes `interpolator_type`, which has no
  effect.
- Some examples use parts that are not `GeologicalModel` methods or not
  plain data today:
  - a fault profile made of profile objects (`FaultDisplacement` with
    `Ones` and `CubicFunction`);
  - abutting faults and splays, added through fault and builder methods by
    the fault-network and geological-map examples;
  - a change of the fault geometry through the builder after the fault is
    made.
- Parameters that are Python functions or objects and cannot be plain
  data: a splay region function (`splayregion`), the topography function
  (`model.dtm`), custom feature types of the feature registry, the
  intrusion models, Python-function features and profiles.
- `tests/fault_evaluation/` has 21 models: 16 generated fault and
  unconformity models, 4 special models (one is a faulted fold that needs
  fold-profile fit settings) and the `plugin` model, which comes from an
  external script. `data/recipes.json` holds the generator settings, not
  model recipes.
- No YAML library is a dependency today. A YAML 1.1 reader (PyYAML) reads
  `1e-08`, a number that the JSON writer makes, as a string.
- Words used in this spec:
  - **recipe**: a description of a model as plain data (names, numbers,
    lists, the data table or a reference to it), with no Python objects.
  - **round trip**: write a recipe from a model, load it, and build it.
  - **relation**: a link between features: a fault that acts on a feature,
    a fault that cuts, abuts or splays from another fault, an unconformity
    that cuts a feature, a fold frame that folds a feature.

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

1. **Given** an example model and its solved-field file, **when** the recipe
   and the file are loaded, **then** the model is not solved again and its
   values agree with the model of the script within 1e-8 × the box size.
2. **Given** an example recipe without the solved-field file, **when** it is
   loaded and built with the same engine and thread count as the script,
   **then** its values agree with the model of the script within
   1e-8 × the box size; if the solve does not give the same result each
   time, the re-solve tier of spec 008 applies.
3. **Given** a recipe of an example, **when** it is written again from the
   loaded model, **then** the second recipe is equal to the first.

### User story 2: Write a model by hand (priority: P1)

A user writes or changes a recipe in a text editor (for example a higher
regularisation for one feature, or a new fault displacement), loads it and
builds the model, with no Python model code.

**Why this priority**: this is outcome 1 of the ROADMAP, and it is how a
user or a tool (for example map2loop) gives a model to the native core.

**Independent test**: change one setting of each kind in a recipe file,
build, and compare with a script that makes the same change.

**Acceptance scenarios**:

1. **Given** a recipe with a changed regularisation weight, **when** it is
   built, **then** the result is the same as a script that sets that
   weight.
2. **Given** a recipe with an error (an unknown key, a wrong type, a
   relation to a feature that does not exist, a cycle of relations),
   **when** it is loaded, **then** the error names the place in the recipe
   and the problem.
3. **Given** a recipe whose features are in a different order in the file,
   **when** it is built, **then** the model is the same.

### User story 3: Old recipes still load (priority: P1)

A user has a version 1 recipe. It loads in the new version and gives the
same model as before.

**Why this priority**: users have saved version 1 recipes.

**Independent test**: load the version 1 recipe files that this spec stores
from the present tests (FR-012).

**Acceptance scenarios**:

1. **Given** a version 1 recipe, **when** it is loaded, **then** the model
   is the same as with the present code.
2. **Given** a version 1 recipe with a feature of kind `fault`, **when** it
   is loaded, **then** the feature is a foliation, as today, and one
   warning says that version 1 recipes lose fault settings and should be
   written again as version 2.

### User story 4: Models that a recipe cannot describe (priority: P2)

A user has a model with a part that a recipe cannot describe (Context).
The user learns this when the recipe is written.

**Why this priority**: a recipe that loses a part of a model without an
error gives a wrong model later.

**Independent test**: write the recipe of a model with a
`LambdaGeologicalFeature`, and of a model with a topography function.

**Acceptance scenarios**:

1. **Given** a model with a part that a recipe cannot describe, **when** the
   recipe is written, **then** it fails with an error that names the
   feature or the setting and the reason.

### Edge cases

- Data given as a file reference that does not exist: an error that names
  the path.
- A feature with no data: the same error as the script gives.
- Numbers: values that are written and loaded again are equal to the last
  bit.
- A recipe from a newer version: an error that names both versions.
- A fault that a script changed through its builder after it was made: the
  recipe keeps the last value.

## Requirements

### Functional requirements

- **FR-001** (story 1): A recipe MUST describe foliations, with their data
  (from the model data or given for the feature) and their interpolator
  and solver settings.
- **FR-002** (story 1): A recipe MUST describe faults and domain faults:
  geometry, displacement, number of steps, and the displacement profile as
  one of the built-in profile types with its parameters.
- **FR-003** (story 1): A recipe MUST describe each relation (Context) as
  an explicit list of feature names. It MUST NOT use "all features so
  far".
- **FR-004** (story 1): A recipe MUST describe erosional and onlap
  unconformities, with their values and the features that they cut.
- **FR-005** (story 1): A recipe MUST describe fold frames, folded fold
  frames, folded foliations, and a fold added to a feature, with the fold
  settings: fold axis source and axis, limb and axis wavelengths, the
  S-variogram switch, the profile types, the fold weights, the
  fold-norm inversion, and the profile-fit settings.
- **FR-006** (story 1): A recipe MUST describe structural frames and a
  feature converted to a structural frame.
- **FR-007** (story 1): A recipe MUST describe the stratigraphic column
  with its group mapping and unit values, the bounding box with its
  rotation and local origin, and regions of the built-in kinds.
- **FR-008** (stories 1 and 2): The build order MUST come from the
  relations, not from the order of the features in the file. A cycle of
  relations MUST be an error.
- **FR-009** (story 2): The settings of each feature kind MUST be a closed
  list in the schema. An unknown key MUST fail on load and name its place.
- **FR-010** (story 2): The recipe format MUST have a published schema, and
  a recipe MUST be checked against it when it is loaded.
- **FR-011** (story 2): A recipe MUST contain only plain data.
- **FR-012** (story 3): Version 1 recipes MUST load and give the same model
  as with the present code; a version 1 entry of kind `fault` loads as a
  foliation with one warning. The version 1 recipes of the present tests
  MUST be stored as files before the format changes.
- **FR-013** (story 4): Writing a recipe of a model with a part that a
  recipe cannot describe MUST fail with an error that names the feature or
  setting and the reason.
- **FR-014**: New recipes MUST be version 2 and written in YAML, read with
  a YAML 1.2 reader. Version 1 JSON recipes MUST be read with a JSON
  reader. The JSON write methods MUST give a deprecation warning and are
  removed at 2.0.
- **FR-015**: The solved fields of a built model MUST be writable to a
  separate file next to the recipe. A recipe with this file MUST load
  without a new solve.
- **FR-016**: The 20 models of `tests/fault_evaluation/` other than
  `plugin` MUST be expressible as recipes.

## Success criteria

- **SC-001**: Every example of spec 008 FR-001 passes the three scenarios
  of story 1.
- **SC-002**: All stored version 1 recipe files load and give the same
  models as the present code.
- **SC-003**: Each of the 20 models of FR-016 has a recipe that builds the
  same model as its present test definition (story 1 scenarios 1 and 2).
- **SC-004**: For each requirement from FR-001 to FR-007, a test changes
  one setting in a recipe and checks that the built model changes in the same
  way as with a script.
- **SC-005**: Each error case of story 2 scenario 2 and of story 4 gives a
  message that names the place, the feature or the setting.
- **SC-006**: Every recipe of SC-001 and SC-003 passes the schema check,
  and a test with one unknown key fails with its place.
- **SC-007**: A test writes and loads 1000 random floats (including values
  such as `1e-08`, very small and very large numbers) and they are equal
  to the last bit.
- **SC-008**: Loading each example recipe with its solved-field file does
  not start a solve (the solve count is 0).

## Out of scope

- Intrusions (Stage 6).
- Features and profiles defined by Python functions (spec 009, C-002), the
  splay region function, the topography function and custom feature types
  of the registry: writing them fails (FR-013).
- The `plugin` model of `tests/fault_evaluation/` (C-007).
- The native model core (specs 009 to 011).
- A graphical editor for recipes.

## Clarifications

- **C-001 Order of the specs.** **Answer** (maintainer, 2026-12-02): the
  recipe is made complete before spec 008, and golden build cases are
  recipes.
- **C-002 Parts that a recipe cannot describe.** **Answer** (maintainer,
  2026-12-02): writing the recipe fails with an error that names the
  feature and the reason.
- **C-003 Solved fields.** **Answer** (maintainer, 2026-12-02): the recipe
  keeps only the definition. The solved fields go in an optional separate
  file.
- **C-004 File format.** **Answer** (maintainer, 2026-12-02): YAML for new
  recipes, read with a YAML 1.2 reader. Version 1 JSON recipes load with a
  JSON reader. The JSON write methods are provisional API; they are
  deprecated now and removed at 2.0.
- **C-005 Build order.** **Answer** (maintainer, 2026-12-02): every
  relation is explicit, and the loader finds the build order from the
  relations. The order in the file has no meaning.
- **C-006 Round-trip check.** **Answer** (maintainer, 2026-12-02): both
  checks of story 1 (with the solved-field file, and with a new solve).
- **C-007 The `plugin` model.** **Answer** (maintainer, 2026-12-02): it is
  not included. It stays as it is until the plugin writes recipes.
- **C-008 Settings.** **Answer** (maintainer, 2026-12-02): a closed list of
  keys for each feature kind; an unknown key fails on load.
- **C-009 Parts that examples use.** **Answer** (maintainer, 2026-12-02):
  the recipe is extended with built-in fault profile types, abut and splay
  relations, and the fault settings that an example changes after the
  fault is made, so that these examples become recipes.
- **C-010 Version 1 faults.** **Answer** (maintainer, 2026-12-02): a
  version 1 entry of kind `fault` loads as a foliation, as today, with one
  warning.
