"""Build cases, tags and stage files of the golden-model suite."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import pandas as pd

from LoopStructural.modelling.core._recipe_io import parse_recipe_text, read_recipe_file

CASES_DIR: Path = Path(__file__).parent / "cases"
STAGES_DIR: Path = Path(__file__).parent / "stages"
TAGS: Tuple[str, ...] = (
    "fold",
    "p1",
    "p2",
    "fault",
    "splay",
    "unconformity",
    "region",
    "inequality",
)


@dataclass(frozen=True)
class BuildCase:
    """One model that the suite builds.

    Parameters
    ----------
    case_id : str
        Unique id of the case.
    source : str
        Example path, or ``"analytic"``.
    function : str
        Function name that makes the model.
    slow : bool
        True if the case has the marker ``golden_slow``.
    """

    case_id: str
    source: str
    function: str
    slow: bool

    @property
    def directory(self) -> Path:
        """Directory of the case files."""
        return CASES_DIR / self.case_id

    @property
    def recipe_path(self) -> Path:
        """Path of the recipe file of the case."""
        return self.directory / "recipe.yaml"


@dataclass(frozen=True)
class StageList:
    """Required cases of a stage.

    Parameters
    ----------
    stage : str
        Stage name.
    exclude_tags : tuple of str
        Tags that the stage does not support.
    cases : tuple of str
        Required case ids.
    """

    stage: str
    exclude_tags: Tuple[str, ...]
    cases: Tuple[str, ...]


_EXAMPLES = "examples/"
# Function name prefix -> example that the function copies.
_SOURCES: Dict[str, str] = {
    "basic_2_": "1_basic/plot_2_surface_modelling.py",
    "basic_4_": "1_basic/plot_4_multiple_groups.py",
    "basic_5_": "1_basic/plot_5_using_stratigraphic_column.py",
    "basic_6_": "1_basic/plot_6_unconformities_and_faults.py",
    "basic_7_": "1_basic/plot_7_fault_parameters.py",
    "fold_1_": "2_fold/plot_1_adding_folds_to_surfaces.py",
    "fold_2_": "2_fold/plot_2_refolded_folds.py",
    "fold_3_": "2_fold/plot_3_p2_fold.py",
    "fault_1_": "3_fault/plot_1_faulted_intrusion.py",
    "fault_2_": "3_fault/plot_2_fault_network.py",
    "fault_3_": "3_fault/plot_3_define_fault_displacement.py",
    "fault_4_": "3_fault/plot_4_updating_fault_geometry.py",
    "advanced_1_": "4_advanced/plot_1_model_from_geological_map.py",
    "advanced_3_": "4_advanced/plot_3_local_weights.py",
}
_FUNCTIONS: Tuple[str, ...] = (
    "basic_2_surface_modelling",
    "basic_4_multiple_groups",
    "basic_5_using_stratigraphic_column",
    "basic_6_unconformities_and_faults",
    "basic_7_fault_parameters_a",
    "basic_7_fault_parameters_b",
    "basic_7_fault_parameters_c",
    "basic_7_fault_parameters_d",
    "fold_1_foliation",
    "fold_1_folded_foliation",
    "fold_2_refolded_folds",
    "fold_3_p2_fold",
    "fault_1_fault_only",
    "fault_1_faulted_intrusion",
    "fault_2_fault_network",
    "fault_3_default_displacement",
    "fault_3_drag_displacement",
    "fault_4_minor_axis_3",
    "fault_4_minor_axis_6",
    "advanced_1_map_processor",
    "advanced_1_map_foliation",
    "advanced_1_map_with_faults",
    "advanced_3_local_weights_a",
    "advanced_3_local_weights_b",
    "advanced_3_local_weights_c",
)
EXAMPLE_CASES: Dict[str, BuildCase] = {
    "ex_" + f: BuildCase(
        "ex_" + f,
        _EXAMPLES + next(v for k, v in _SOURCES.items() if f.startswith(k)),
        f,
        True,
    )
    for f in _FUNCTIONS
}
ANALYTIC_CASES: Dict[str, BuildCase] = {
    "an_" + n: BuildCase("an_" + n, "analytic", n, False)
    for n in (
        "flat_layers",
        "dipping_plane",
        "fault_throw",
        "fault_tip",
        "erosional_unconformity",
        "fold",
    )
}

_FOLD_KINDS = {"fold_frame", "folded_foliation", "folded_fold_frame"}
_P1 = {"PLI", "P1", "P1_CN", "DFI"}
_P2 = {"P2", "P2Fold"}


def all_cases() -> Dict[str, BuildCase]:
    """Return all cases, sorted by id.

    Returns
    -------
    dict of str to BuildCase
        Example and analytic cases.
    """
    merged = {**EXAMPLE_CASES, **ANALYTIC_CASES}
    return {k: merged[k] for k in sorted(merged)}


def get_case(case_id: str) -> BuildCase:
    """Return the case with this id.

    Parameters
    ----------
    case_id : str
        Case id.

    Returns
    -------
    BuildCase
        The case.

    Raises
    ------
    KeyError
        If the id is unknown. The message lists the known ids.
    """
    known = all_cases()
    if case_id not in known:
        raise KeyError(f"Unknown case {case_id!r}. Known cases: {sorted(known)}")
    return known[case_id]


def _finite(frame: pd.DataFrame, column: str) -> pd.Series:
    """Return a mask of the finite rows of a column (False if it is absent)."""
    if column not in frame.columns:
        return pd.Series(False, index=frame.index)
    return pd.to_numeric(frame[column], errors="coerce").map(pd.notna) & pd.to_numeric(
        frame[column], errors="coerce"
    ).abs().ne(float("inf"))


def case_tags(case: BuildCase) -> frozenset:
    """Return the tags of a case, read from its recipe and data files.

    Parameters
    ----------
    case : BuildCase
        The case.

    Returns
    -------
    frozenset of str
        Tags from ``TAGS``.
    """
    directory = CASES_DIR / case.case_id
    model = read_recipe_file(directory / "recipe.yaml").get("model", {})
    tags = set()
    if model.get("unconformities"):
        tags.add("unconformity")
    for entry in model.get("features", []):
        kind = entry.get("kind")
        interpolator = (entry.get("settings") or {}).get("interpolatortype")
        if kind in _FOLD_KINDS or entry.get("fold"):
            tags.add("fold")
        if kind in ("fault", "domain_fault"):
            tags.add("fault")
            if entry.get("splays"):
                tags.add("splay")
        if interpolator in _P1:
            tags.add("p1")
        if interpolator in _P2:
            tags.add("p2")
        if entry.get("regions"):
            tags.add("region")
    data_path = directory / "data.csv"
    if data_path.exists():
        frame = pd.read_csv(data_path)
        if (
            (_finite(frame, "l") & _finite(frame, "u")).any()
            or _finite(frame, "pair_id").any()
        ):
            tags.add("inequality")
    return frozenset(tags)


def cases_without_tags(exclude: Iterable[str]) -> List[str]:
    """Return the sorted ids of the cases that have none of the tags.

    Parameters
    ----------
    exclude : iterable of str
        Tags to exclude.

    Returns
    -------
    list of str
        Sorted case ids.
    """
    exclude = frozenset(exclude)
    return [k for k, c in all_cases().items() if not (case_tags(c) & exclude)]


def load_stage(stage: str) -> StageList:
    """Read the stage file of a stage.

    Parameters
    ----------
    stage : str
        File name of the stage, without ``.yaml``.

    Returns
    -------
    StageList
        The stage.

    Raises
    ------
    ValueError
        If a key, a tag or a case id is unknown.
    """
    path = STAGES_DIR / f"{stage}.yaml"
    data = parse_recipe_text(path.read_text(encoding="utf-8"), json_format=False)
    extra = set(data) - {"stage", "exclude_tags", "cases"}
    if extra:
        raise ValueError(f"{path}: unknown keys {sorted(extra)}")
    tags = tuple(data.get("exclude_tags") or ())
    ids = tuple(data.get("cases") or ())
    if set(tags) - set(TAGS):
        raise ValueError(f"{path}: unknown tags {sorted(set(tags) - set(TAGS))}")
    unknown = set(ids) - set(all_cases())
    if unknown:
        raise ValueError(f"{path}: unknown cases {sorted(unknown)}")
    return StageList(str(data.get("stage", stage)), tags, ids)
