# ruff: noqa: UP006, UP035, FA100
# Pydantic needs real py39 runtime types in annotations, so typing.Optional and Union stay here.
"""Schema of the version 2 model recipe."""

from typing import Annotated, Any, Dict, List, Literal, Optional, Union

import pydantic
from pydantic import ConfigDict, Field, StrictFloat, StrictInt

RECIPE_SCHEMA_NAME: str = "LoopStructural.GeologicalModelRecipe"
RECIPE_VERSION: int = 2

# A number keeps its type, so a written recipe written again gives the same text.
Number = Union[StrictInt, StrictFloat]
Vec3 = Annotated[List[Number], Field(min_length=3, max_length=3)]
Vec2 = Annotated[List[Number], Field(min_length=2, max_length=2)]


class RecipeError(ValueError):
    """A recipe is not valid, or a model has a part with no recipe form."""


class _Closed(pydantic.BaseModel):
    """Base of all recipe models: unknown keys are errors."""

    model_config = ConfigDict(extra="forbid")


# ---------------------------------------------------------------- model section


class BoundingBoxEntry(_Closed):
    """Bounding box of the model."""

    origin: Vec3
    maximum: Vec3
    nsteps: Annotated[List[StrictInt], Field(min_length=3, max_length=3)]
    local_origin: Optional[Vec3] = None
    local_rotation: Optional[Annotated[List[Vec3], Field(min_length=3, max_length=3)]] = None


class UnitEntry(_Closed):
    """A unit of the stratigraphic column."""

    name: str
    colour: Optional[Union[str, List[Number]]] = None
    thickness: Optional[Number] = None
    uuid: Optional[str] = None
    id: Optional[StrictInt] = None
    min_value: Optional[Number] = None
    max_value: Optional[Number] = None


class ColumnUnconformityEntry(_Closed):
    """An unconformity of the stratigraphic column."""

    name: str
    uuid: Optional[str] = None
    unconformity_type: Literal["erode", "onlap"]


class ColumnEntry(_Closed):
    """The stratigraphic column."""

    elements: List[Union[UnitEntry, ColumnUnconformityEntry]]
    group_mapping: Dict[str, str]


class InlineDataSource(_Closed):
    """Data written in the recipe (a pandas ``split`` dict)."""

    kind: Literal["inline"]
    dataframe: Dict[str, List[Any]]


class ReferenceDataSource(_Closed):
    """Data read from a CSV file."""

    kind: Literal["reference"]
    path: str


DataSource = Annotated[Union[InlineDataSource, ReferenceDataSource], Field(discriminator="kind")]


# ------------------------------------------------------------------- settings


class SolverKwargs(_Closed):
    """Solver keywords."""

    maxiter: Optional[StrictInt] = None
    rtol: Optional[Number] = None
    atol: Optional[Number] = None


class FoldWeights(_Closed):
    """Weights of a fold."""

    fold_orientation: Optional[Number] = None
    fold_axis_w: Optional[Number] = None
    fold_normalisation: Optional[Number] = None
    fold_norm: Optional[Number] = None
    fold_regularisation: Optional[Vec3] = None
    dgz_alignment: Optional[Literal["none", "warn", "correct"]] = None
    sample_rule: Optional[Literal["centroid", "gauss4"]] = None


class _CommonSettings(_Closed):
    """Keys shared by the scalar and frame settings."""

    interpolatortype: Optional[Literal["FDI", "PLI", "P1", "P2", "P2Fold", "DFI", "FDI_CN", "P1_CN"]] = None
    nelements: Optional[Number] = None
    buffer: Optional[Number] = None
    cpw: Optional[Number] = None
    npw: Optional[Number] = None
    gpw: Optional[Number] = None
    tpw: Optional[Number] = None
    ipw: Optional[Number] = None
    tol: Optional[Number] = None
    position_tolerance: Optional[Number] = None
    solver: Optional[str] = None
    solver_kwargs: Optional[SolverKwargs] = None


class ScalarSettings(_CommonSettings):
    """Settings of a scalar feature."""

    regularisation: Optional[Number] = None
    cgw: Optional[Number] = None


class FrameSettings(_CommonSettings):
    """Settings of a structural frame."""

    regularisation: Optional[Union[Number, Vec3]] = None
    w1: Optional[Number] = None
    w2: Optional[Number] = None
    w3: Optional[Number] = None
    step: Optional[StrictInt] = None
    orthogonal_sample_rule: Optional[Literal["centroid", "gauss4"]] = None


class FaultSettings(FrameSettings):
    """Settings of a fault."""

    fault_slip_vector: Optional[Vec3] = None
    fault_normal_vector: Optional[Vec3] = None
    fault_center: Optional[Vec3] = None
    major_axis: Optional[Number] = None
    minor_axis: Optional[Number] = None
    intermediate_axis: Optional[Number] = None
    fault_dip: Optional[Number] = None
    fault_pitch: Optional[Number] = None
    fault_buffer: Optional[Number] = None
    fault_trace_anisotropy: Optional[Number] = None
    fault_dip_anisotropy: Optional[Number] = None
    fault_bounding_box_buffer: Optional[Number] = None
    points: Optional[bool] = None
    force_mesh_geometry: Optional[bool] = None


class _FoldKeys(_Closed):
    """Fold keys without ``invert_fold_norm``."""

    fold_axis: Optional[Vec3] = None
    av_fold_axis: Optional[bool] = None
    axis_wl: Optional[Number] = None
    limb_wl: Optional[Number] = None
    axis_calculate_wavelength: Optional[bool] = None
    limb_calculate_wavelength: Optional[bool] = None
    svario: Optional[bool] = None
    axis_profile_type: Optional[Literal["FOURIER_SERIES", "TRIGONOMETRIC"]] = None
    limb_profile_type: Optional[Literal["FOURIER_SERIES", "TRIGONOMETRIC"]] = None
    fold_orientation: Optional[Number] = None
    fold_axis_w: Optional[Number] = None
    fold_normalisation: Optional[Number] = None
    fold_norm: Optional[Number] = None
    fold_regularisation: Optional[Vec3] = None
    fold_weights: Optional[FoldWeights] = None


class FoldSettings(_FoldKeys):
    """Settings of a fold."""

    invert_fold_norm: Optional[bool] = None


class FoldedFoliationSettings(ScalarSettings, FoldSettings):
    """Settings of a folded foliation."""


class FoldedFoldFrameSettings(FrameSettings, _FoldKeys):
    """Settings of a folded fold frame."""


class FrameBlockSettings(_Closed):
    """Settings of the conversion of a foliation to a frame."""

    buffer: Optional[Number] = None


# --------------------------------------------------------------------- blocks


class FoldBlock(_Closed):
    """A fold added to a foliation."""

    fold_frame: str
    settings: FoldSettings = Field(default_factory=FoldSettings)


class FrameBlock(_Closed):
    """Conversion of a foliation to a structural frame."""

    settings: FrameBlockSettings = Field(default_factory=FrameBlockSettings)


class CutEntry(_Closed):
    """A cut of a feature by an unconformity."""

    feature: str
    value: Number
    keep: Literal["below", "above"]


class RegionEntry(_Closed):
    """A region of a feature."""

    kind: Literal["everywhere", "positive", "negative"]
    feature: Optional[str] = None
    vector: Optional[Vec3] = None
    point: Optional[Vec3] = None


class AbutEntry(_Closed):
    """A fault that another fault abuts."""

    fault: str
    side: Literal[1, -1]


class GeometryUpdate(_Closed):
    """One change of the fault geometry. Exactly one key is set."""

    fault_normal_vector: Optional[Vec3] = None
    fault_slip_vector: Optional[Vec3] = None
    fault_strike_vector: Optional[Vec3] = None
    fault_centre: Optional[Vec3] = None
    fault_minor_axis: Optional[Number] = None
    fault_major_axis: Optional[Number] = None
    fault_intermediate_axis: Optional[Number] = None

    @pydantic.model_validator(mode="after")
    def _one_key(self) -> "GeometryUpdate":
        if len(self.model_fields_set) != 1:
            raise ValueError("a geometry update has exactly one key")
        return self


# ------------------------------------------------------------ fault profiles


class OnesFunction(_Closed):
    """Function with value one."""

    type: Literal["ones"]


class ZerosFunction(_Closed):
    """Function with value zero."""

    type: Literal["zeros"]


class SmoothPeakFunction(_Closed):
    """Smooth peak function."""

    type: Literal["smooth_peak"]


class CubicConstraint(_Closed):
    """A value or gradient constraint of a cubic function."""

    type: Literal["value", "gradient"]
    x: Number
    y: Number


class CubicFunction(_Closed):
    """Cubic function."""

    type: Literal["cubic"]
    constraints: List[CubicConstraint]
    lim: Optional[Vec2] = None
    min: Optional[Number] = None
    max: Optional[Number] = None


class CompositeFunction(_Closed):
    """Function that joins a positive and a negative side."""

    type: Literal["composite"]
    positive: "ProfileFunction"
    negative: "ProfileFunction"


ProfileFunction = Annotated[
    Union[OnesFunction, ZerosFunction, SmoothPeakFunction, CubicFunction, CompositeFunction],
    Field(discriminator="type"),
]
CompositeFunction.model_rebuild()


class BaseFaultProfile(_Closed):
    """Profile ``BaseFault.fault_displacement``."""

    type: Literal["BaseFault"]


class BaseFault3DProfile(_Closed):
    """Profile ``BaseFault3D.fault_displacement``."""

    type: Literal["BaseFault3D"]


class DisplacementProfile(_Closed):
    """A ``FaultDisplacement`` profile."""

    type: Literal["displacement"]
    scale: Number
    gx: ProfileFunction
    gy: ProfileFunction
    gz: ProfileFunction


FaultProfile = Annotated[
    Union[BaseFaultProfile, BaseFault3DProfile, DisplacementProfile],
    Field(discriminator="type"),
]


# -------------------------------------------------------------------- features


class _FeatureBase(_Closed):
    """Keys shared by all features."""

    name: str
    faults: List[str] = Field(default_factory=list)
    cut_by: List[CutEntry] = Field(default_factory=list)
    regions: List[RegionEntry] = Field(default_factory=list)


class _WithData(_FeatureBase):
    """Features that can have their own data."""

    data_source: Optional[DataSource] = None


class FoliationEntry(_WithData):
    """A foliation."""

    kind: Literal["foliation"]
    settings: ScalarSettings = Field(default_factory=ScalarSettings)
    fold: Optional[FoldBlock] = None
    frame: Optional[FrameBlock] = None

    @pydantic.model_validator(mode="after")
    def _not_fold_and_frame(self) -> "FoliationEntry":
        if self.fold is not None and self.frame is not None:
            raise ValueError("fold and frame are not allowed together")
        return self


class FaultEntry(_WithData):
    """A fault."""

    kind: Literal["fault"]
    settings: FaultSettings = Field(default_factory=FaultSettings)
    displacement: Number
    steps: StrictInt = 10
    profile: FaultProfile = Field(default_factory=lambda: BaseFaultProfile(type="BaseFault"))
    abuts: List[AbutEntry] = Field(default_factory=list)
    splays: List[str] = Field(default_factory=list)
    geometry_updates: List[GeometryUpdate] = Field(default_factory=list)


class DomainFaultEntry(_FeatureBase):
    """A domain fault."""

    kind: Literal["domain_fault"]
    settings: ScalarSettings = Field(default_factory=ScalarSettings)


class FoldFrameEntry(_WithData):
    """A fold frame."""

    kind: Literal["fold_frame"]
    settings: FrameSettings = Field(default_factory=FrameSettings)


class FoldedFoliationEntry(_WithData):
    """A foliation with a fold frame."""

    kind: Literal["folded_foliation"]
    settings: FoldedFoliationSettings = Field(default_factory=FoldedFoliationSettings)
    fold_frame: str


class FoldedFoldFrameEntry(_WithData):
    """A fold frame with a fold frame."""

    kind: Literal["folded_fold_frame"]
    settings: FoldedFoldFrameSettings = Field(default_factory=FoldedFoldFrameSettings)
    fold_frame: str


FeatureEntry = Annotated[
    Union[
        FoliationEntry,
        FaultEntry,
        DomainFaultEntry,
        FoldFrameEntry,
        FoldedFoliationEntry,
        FoldedFoldFrameEntry,
    ],
    Field(discriminator="kind"),
]


class UnconformityEntry(_Closed):
    """An explicit unconformity."""

    feature: str
    value: Number
    type: Literal["erosional", "onlap"]


class ModelSection(_Closed):
    """The ``model`` section."""

    bounding_box: BoundingBoxEntry
    stratigraphic_column: ColumnEntry
    data_source: Optional[DataSource] = None
    position_tolerance: Optional[Number] = None
    features: List[FeatureEntry] = Field(default_factory=list)
    unconformities: List[UnconformityEntry] = Field(default_factory=list)


class RecipeV2(_Closed):
    """Root of a version 2 recipe."""

    # "schema" would hide a pydantic attribute, so the key is an alias.
    schema_: Literal["LoopStructural.GeologicalModelRecipe"] = Field(alias="schema")
    version: Literal[2]
    model: ModelSection


def validate_recipe(data: dict) -> RecipeV2:
    """Check a recipe dict against the schema.

    Parameters
    ----------
    data : dict
        The recipe.

    Returns
    -------
    RecipeV2
        The checked recipe.

    Raises
    ------
    RecipeError
        If the recipe is not valid.
    """
    try:
        return RecipeV2.model_validate(data)
    except pydantic.ValidationError as error:
        raise RecipeError(format_validation_error(error, data)) from None


def recipe_json_schema() -> dict:
    """Return the JSON Schema of the recipe.

    Returns
    -------
    dict
        The output of ``RecipeV2.model_json_schema()``.
    """
    return RecipeV2.model_json_schema()


def _place(loc: tuple, data: object) -> str:
    """Write the place of an error from its ``loc`` tuple."""
    place = ""
    node = data
    last = len(loc) - 1
    for n, item in enumerate(loc):
        if isinstance(item, int) and isinstance(node, list) and item < len(node):
            place += f"[{item}]"
            node = node[item]
            if (
                isinstance(node, dict)
                and isinstance(node.get("name"), str)
                and place.endswith(f"features[{item}]")
            ):
                place += f" ({node['name']})"
        elif isinstance(node, dict) and item in node:
            place += f".{item}" if place else str(item)
            node = node[item]
        elif n == last:
            # A missing key is not in the data but is the place of the error.
            place += f".{item}" if place else str(item)
        # Any other item is a union tag (a discriminator or a class name): drop it.
    return place


def format_validation_error(error: pydantic.ValidationError, data: dict) -> str:
    """Write one ``<place>: <problem>`` line for each pydantic error.

    Parameters
    ----------
    error : pydantic.ValidationError
        The error to write.
    data : dict
        The recipe that failed.

    Returns
    -------
    str
        The message.
    """
    lines = []
    for item in error.errors():
        problem = {"extra_forbidden": "unknown key", "missing": "missing key"}.get(
            item["type"], item["msg"]
        )
        lines.append(f"{_place(item['loc'], data) or 'recipe'}: {problem}")
    return "\n".join(lines)

