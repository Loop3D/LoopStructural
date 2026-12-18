"""Refolded folds: the fold frame of today against a separate direction and distance.

The truth is analytic. Flat bedding S0 gets two similar folds, F1 and then F2. The
orientation of F2 gives the interference types of Ramsay (1967):

- type 1 (dome and basin): S1 stays planar, the F1 axes are folded
- type 2 (dome, crescent and mushroom): S1 and the F1 axes are folded
- type 3 (hook): S1 is folded, F1 and F2 have the same axis
- type 3, oblique: as type 3, but the F1 axis is 25 degrees from the F2 axis

Laurent et al. (2016) model S2, then S1 in the frame of S2, then S0 in the frame of
S1. This script does the same with noisy orientation data. Only the F1 axis model
changes between the methods:

- ``mean axis``: one constant axis (``av_fold_axis``), as in the Laurent example
- ``scalar field``: coordinate 1 of the S1 frame is one scalar field, with F1 axis data
- ``scalar field, signed``: the same, with the signed axis angle of the new method. The
  angle of today can give a mirror image of the axis, which is a different defect.
- ``direction, distance``: coordinate 1 has a separate direction and distance. It uses no
  F1 axis data.
- ``exact S1 frame``: the true S1, direction and distance. This is the limit of the method.

Run from the root of the repository::

    python -m scripts.validation.refolded_folds
    python -m scripts.validation.refolded_folds --laurent --nelements-s0 20000
    python -m scripts.validation.refolded_folds --figure
"""

from __future__ import annotations

import argparse
import logging
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from LoopStructural import GeologicalModel
from LoopStructural.datasets import load_laurent2016
from LoopStructural.modelling.features import LambdaGeologicalFeature
from LoopStructural.modelling.features.fold import FoldFrame
from LoopStructural.modelling.features.fold.fold_function import FoldRotationType

OUT = Path("docs/investigations/direction-distance-refolded-folds/results")
LO, HI = np.zeros(3), np.array([10.0, 10.0, 6.0])


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


@dataclass
class Refold:
    """Two similar folds. ``n1, d1`` and ``n2, d2`` are the axial normals and shear directions."""

    name: str
    n2: tuple
    d2: tuple
    n1: tuple = (1.0, 0.0, 0.0)
    d1: tuple = (0.0, 0.0, 1.0)
    a1: float = 0.6
    w1: float = 3.0
    a2: float = 0.9
    w2: float = 8.0

    bedding: tuple = (0.0, 0.0, 1.0)

    def __post_init__(self):
        self.n1, self.d1, self.n2, self.d2, self.bedding = (
            unit(np.array(v, dtype=float))
            for v in (self.n1, self.d1, self.n2, self.d2, self.bedding)
        )
        self.centre = (LO + HI) / 2
        self.k1, self.k2 = 2 * np.pi / self.w1, 2 * np.pi / self.w2

    def s2(self, p):
        return (p - self.centre) @ self.n2

    def before_f2(self, p):
        return p - (self.a2 * np.sin(self.k2 * self.s2(p)))[:, None] * self.d2

    def s1(self, p):
        return (self.before_f2(p) - self.centre) @ self.n1

    def s0(self, p):
        q = self.before_f2(p)
        return (q - (self.a1 * np.sin(self.k1 * self.s1(p)))[:, None] * self.d1) @ self.bedding

    def slope2(self, p):
        return self.a2 * self.k2 * np.cos(self.k2 * self.s2(p))

    def normal1(self, p):
        """Gradient of s1: n1 - (d2.n1) slope2 n2."""
        return self.n1 - (self.slope2(p) * (self.d2 @ self.n1))[:, None] * self.n2

    def normal0(self, p):
        slope1 = self.a1 * self.k1 * np.cos(self.k1 * self.s1(p))
        g = self.bedding - (slope1 * (self.d1 @ self.bedding))[:, None] * self.n1
        return g - (self.slope2(p) * (g @ self.d2))[:, None] * self.n2

    def axis1(self, p):
        """F1 fold axis, moved with the F2 deformation."""
        axis = np.cross(self.n1, self.bedding)
        return unit(axis + (self.slope2(p) * (axis @ self.n2))[:, None] * self.d2)

    def axis2(self):
        return unit(np.cross(self.n2, self.n1))

    def t1(self, p):
        """Direction in S1, normal to the F2 axis."""
        n = unit(self.normal1(p))
        return np.cross(np.tile(self.axis2(), (len(p), 1)), n)

    def distance(self, p):
        """Length along t1 from the F2 hinge surface."""
        # ds2/dT = t1.n2 depends only on s2
        s = np.linspace(-12, 12, 20001)
        q = self.centre + s[:, None] * self.n2
        rate = 1 / (self.t1(q) @ self.n2)
        table = np.concatenate([[0], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(s))])
        hinge = self.w2 / 4
        return np.interp(self.s2(p), s, table) - np.interp(hinge, s, table)


CASES = {
    "type 1": Refold("type 1", n2=(0, 1, 0), d2=(0, 0, 1)),
    "type 2": Refold("type 2", n2=(0, 1, 0), d2=(1, 0, 0.6)),
    "type 3": Refold("type 3", n2=(0, 0, 1), d2=(1, 0, 0), a2=0.45, w2=6.0),
    "type 3, oblique": Refold(
        "type 3, oblique",
        n2=(0, 0, 1),
        d2=(1, 0.5, 0),
        a2=0.6,
        w2=6.0,
        bedding=(0, np.sin(np.deg2rad(25)), np.cos(np.deg2rad(25))),
    ),
}


def noisy(rng, vectors, degrees):
    """Add a random rotation of approximately ``degrees`` (rms of each component)."""
    return unit(unit(vectors) + np.deg2rad(degrees) * rng.standard_normal(vectors.shape))


def make_data(case, n1, n0, noise, seed):
    """Orientation data as in the Laurent data set, with one value for S1 and S0."""
    rng = np.random.default_rng(seed)
    margin = 0.03 * (HI - LO)

    def points(n):
        return rng.uniform(LO + margin, HI - margin, (n, 3))

    def rows(name, p, vectors, coord=0):
        frame = pd.DataFrame(p, columns=["X", "Y", "Z"])
        frame[["gx", "gy", "gz"]] = vectors
        frame["val"], frame["feature_name"], frame["coord"] = np.nan, name, coord
        return frame

    p2, p1, p0 = points(10), points(n1), points(n0)
    frames = [
        rows("s2", p2, noisy(rng, np.tile(case.n2, (10, 1)), noise)),
        rows("s1", p1, noisy(rng, case.normal1(p1), noise)),
        rows("s0", p0, noisy(rng, case.normal0(p0), noise)),
    ]
    axes = rows("s1", p1, noisy(rng, case.axis1(p1), noise), coord=1)
    at = case.centre + np.array([[0.0, 0, 0], case.n2, -case.n2])
    for name, p, f in (("s2", at, case.s2), ("s1", at[:1], case.s1), ("s0", at[:1], case.s0)):
        value = rows(name, p, np.nan)
        value["val"] = f(p)
        frames.append(value)
    centre = rows("s1", at[:1], np.nan, coord=1)
    centre["val"] = 0.0
    return pd.concat(frames, ignore_index=True), pd.concat([axes, centre], ignore_index=True)


class ExactCoordinate(LambdaGeologicalFeature):
    """Coordinate 1 with the true direction and distance."""

    def __init__(self, case):
        super().__init__(case.distance, name="s1__1", gradient_function=case.t1)


def angle(a, b):
    """Angle between lines in degrees."""
    return np.rad2deg(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", unit(a), unit(b))), 0, 1)))


METHODS = (
    "mean axis",
    "scalar field",
    "scalar field, signed",
    "direction, distance",
    "exact S1 frame",
)


def build(case, data, axes, method, nelements, nelements_s0=None):
    """Build S2, S1 and S0 as in examples/2_fold/plot_2_refolded_folds.py.

    All methods get the same wavelengths for the first guess of the profiles.
    """
    model = GeologicalModel(LO, HI)
    use_axes = method.startswith("scalar field")
    model.data = pd.concat([data, axes]) if use_axes else data
    common = dict(nelements=nelements, buffer=0.2)
    s2 = model.create_and_add_fold_frame("s2", **common)
    extra = {}
    if method == "direction, distance":
        extra["direction_distance"] = True
    s1 = model.create_and_add_folded_fold_frame(
        "s1", fold_frame=s2, av_fold_axis=True, limb_wl=case.w2, **common, **extra
    )
    if method == "exact S1 frame":
        f0 = LambdaGeologicalFeature(case.s1, name="s1__0", gradient_function=case.normal1)
        s1 = FoldFrame("s1 exact", [f0, ExactCoordinate(case), None])
    if method in ("scalar field, signed", "exact S1 frame"):
        s1.signed_axis_rotation = True
    axis = {"av_fold_axis": True} if method == "mean axis" else {"axis_wl": case.w2}
    common["nelements"] = nelements_s0 or nelements
    s0 = model.create_and_add_folded_foliation(
        "s0", fold_frame=s1, limb_wl=case.w1, **axis, **common
    )
    return model, s2, s1, s0


def evaluate(case, s1, s0, n=3000):
    p = np.random.default_rng(99).uniform(LO + 0.3, HI - 0.3, (n, 3))
    e0 = angle(s0.evaluate_gradient(p), case.normal0(p))
    e1 = angle(s1[0].evaluate_gradient(p), case.normal1(p))
    direction, axis, _ = s0.fold.get_deformed_orientation(p)
    ea = angle(axis, case.axis1(p))
    # the fold frame asks for S0 to contain these two vectors
    ef = angle(np.cross(direction, axis), case.normal0(p))
    out = {}
    for name, e in (("S0", e0), ("S0 of fold", ef), ("S1", e1), ("F1 axis", ea)):
        out[f"{name} median"], out[f"{name} p90"] = np.nanpercentile(e, [50, 90])
    out["missing"] = float(np.mean(~np.isfinite(e0)))
    return out


def run(cases, methods, seeds, n1, n0, noise, nelements, nelements_s0):
    rows = []
    for name in cases:
        case = CASES[name]
        for seed in seeds:
            data, axes = make_data(case, n1, n0, noise, seed)
            for method in methods:
                started = time.perf_counter()
                _, _, s1, s0 = build(case, data, axes, method, nelements, nelements_s0)
                row = dict(case=name, method=method, seed=seed, n1=n1, n0=n0, noise=noise)
                row.update(evaluate(case, s1, s0))
                row["seconds"] = time.perf_counter() - started
                rows.append(row)
                print(name, seed, method, *(f"{k} {v:.1f}" for k, v in list(row.items())[6:]))
    return pd.DataFrame(rows)


def fit_limb_profile(feature, wavelength):
    """Fit the limb rotation in degrees with a robust loss.

    The library fits the tangent of the angle. Some S0 poles of the Laurent data are more
    than 85 degrees from the hinge, so their tangents control the fit, and it does not
    converge. The S0 error is then 60 degrees with each method.
    """
    builder = feature.builder
    builder.set_fold_axis()
    angle_, coordinate = builder.calculate_fold_limb_rotation_angle()
    ok = np.isfinite(angle_) & np.isfinite(coordinate)
    profile = FoldRotationType.FOURIER_SERIES.value(angle_, coordinate)

    def residual(x):
        return np.rad2deg(np.arctan(profile._function(coordinate[ok], *x))) - angle_[ok]

    guesses = [
        [0, 3 * np.cos(phase), 3 * np.sin(phase), wavelength]
        for phase in np.arange(0, 2 * np.pi, np.pi / 4)
    ]
    options = dict(
        loss="soft_l1",
        f_scale=10,
        x_scale=[1, 1, 1, wavelength],
        bounds=([-50, -50, -50, wavelength / 2], [50, 50, 50, wavelength * 2]),
    )
    fits = [least_squares(residual, g, **options) for g in guesses]
    best = min(fits, key=lambda fit: fit.cost)
    profile.update_params(best.x)
    builder.fold.fold_limb_rotation = profile
    return best


def laurent(nelements, nelements_s0, folds=5):
    """Cross-validation of the S0 poles of Laurent et al. (2016).

    There is no truth here and no F1 axis data, so only two methods are possible. Each
    S0 pole is held out one time. The error is the angle between the pole and the model.
    """
    data, bb = load_laurent2016()
    # as in the example: a second value gives S2 a scale
    data = pd.concat(
        [
            data,
            pd.DataFrame(
                [[5923.504395, 4748.135254, 3588.621094, "s2", 1.0]],
                columns=["X", "Y", "Z", "feature_name", "val"],
            ),
        ]
    ).reset_index(drop=True)
    rows = []
    s0_rows = np.flatnonzero((data["feature_name"] == "s0").to_numpy())
    group = np.random.default_rng(0).permutation(len(s0_rows)) % folds
    for method in ("mean axis", "direction, distance"):
        for k in range(folds):
            started = time.perf_counter()
            test = s0_rows[group == k]
            model = GeologicalModel(bb[0, :], bb[1, :])
            model.data = data.drop(index=test)
            s2 = model.create_and_add_fold_frame("s2", nelements=nelements, buffer=0.5)
            new = method == "direction, distance"
            s1 = model.create_and_add_folded_fold_frame(
                "s1",
                fold_frame=s2,
                av_fold_axis=True,
                nelements=nelements,
                buffer=0.3,
                limb_wl=4,
                **({"direction_distance": True} if new else {}),
            )
            # The fitted F2 wavelength is 3.3 in units of S2, and one unit is 1200 m.
            axis = {"axis_wl": 4000.0} if new else {"av_fold_axis": True}
            s0 = model.create_and_add_folded_foliation(
                "s0", fold_frame=s1, nelements=nelements_s0, buffer=0.2, **axis
            )
            # the S-plot of S0 has one hinge and two limbs in 3000 m
            fit_limb_profile(s0, wavelength=6000.0)
            for part, index in (("held out", test), ("used", s0_rows[group != k])):
                p = data.loc[index, ["X", "Y", "Z"]].to_numpy(float)
                pole = data.loc[index, ["gx", "gy", "gz"]].to_numpy(float)
                # the first evaluation builds the model
                e0 = angle(s0.evaluate_gradient(p), pole)
                direction, fold_axis, _ = s0.fold.get_deformed_orientation(p)
                ef = angle(np.cross(direction, fold_axis), pole)
                for i, a, b in zip(index, e0, ef):
                    rows.append(
                        {"method": method, "fold": k, "part": part, "row": i, "S0": a}
                        | {"S0 of fold": b}
                    )
            print(method, k, f"{time.perf_counter() - started:.0f} s")
    return pd.DataFrame(rows)


def figure(path, nelements, nelements_s0, name="type 2"):
    """Draw S0 and the error of the F1 axis on a horizontal section."""
    import matplotlib.pyplot as plt

    case = CASES[name]
    data, axes = make_data(case, 60, 90, 3.0, 0)
    x, y = np.meshgrid(np.linspace(0.3, 9.7, 120), np.linspace(0.3, 9.7, 120))
    p = np.c_[x.ravel(), y.ravel(), np.full(x.size, case.centre[2])]
    truth = case.s0(p)
    levels = np.linspace(truth.min(), truth.max(), 12)
    methods = ("mean axis", "scalar field, signed", "direction, distance")
    fig, ax = plt.subplots(2, 4, figsize=(15, 7.6), sharex=True, sharey=True, layout="constrained")
    ax[0, 0].contour(x, y, truth.reshape(x.shape), levels, cmap="viridis")
    ax[0, 0].set_title("S0, truth")
    ax[1, 0].contour(x, y, case.s1(p).reshape(x.shape), 15, colors="0.5", linewidths=0.8)
    ax[1, 0].set_title("S1, truth")
    for i, method in enumerate(methods, start=1):
        _, _, _, s0 = build(case, data, axes, method, nelements, nelements_s0)
        value = s0.evaluate_value(p)
        # a fold frame gives S0 its own scale
        scale = np.polyfit(value, truth, 1)
        ax[0, i].contour(x, y, np.polyval(scale, value).reshape(x.shape), levels, cmap="viridis")
        ax[0, i].set_title(f"S0, {method}")
        error = angle(s0.fold.get_fold_axis_orientation(p), case.axis1(p)).reshape(x.shape)
        image = ax[1, i].pcolormesh(x, y, error, vmin=0, vmax=45, cmap="magma_r")
        ax[1, i].set_title(f"error of the F1 axis, median {np.median(error):.0f} degrees")
    fig.colorbar(image, ax=ax[1, :], label="degrees")
    for a in ax.flat:
        a.set_aspect("equal")
    fig.suptitle(f"Refolded fold, {name}, section z = {case.centre[2]:.0f}")
    fig.savefig(path, dpi=110)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, default=3)
    parser.add_argument("--nelements", type=int, default=10000)
    parser.add_argument("--nelements-s0", type=int, default=40000)
    parser.add_argument("--cases", nargs="+", default=list(CASES))
    parser.add_argument("--methods", nargs="+", default=list(METHODS))
    parser.add_argument("--noise", type=float, default=3.0)
    parser.add_argument("--n1", type=int, default=60)
    parser.add_argument("--n0", type=int, default=90)
    parser.add_argument("--laurent", action="store_true", help="test the Laurent data set")
    parser.add_argument("--figure", action="store_true", help="draw the type 2 fold")
    parser.add_argument("--out", type=Path, default=OUT / "synthetic.csv")
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    logging.disable(logging.WARNING)
    if args.figure:
        figure(args.out.parent.parent / "type2.png", args.nelements, args.nelements_s0)
        return None
    if args.laurent:
        table = laurent(args.nelements, args.nelements_s0)
        errors = table.groupby(["part", "method"], sort=False)[["S0", "S0 of fold"]]
        print(errors.quantile([0.5, 0.9]).round(1).to_string())
        table.round(3).to_csv(args.out.with_name("laurent.csv"), index=False)
        return table
    table = run(
        args.cases,
        args.methods,
        range(args.seeds),
        args.n1,
        args.n0,
        args.noise,
        args.nelements,
        args.nelements_s0,
    )
    mean = table.groupby(["case", "method"], sort=False).mean(numeric_only=True)
    print(mean.drop(columns=["seed", "n1", "n0", "noise"]).round(1).to_string())
    table.round(3).to_csv(args.out, index=False)
    return table


if __name__ == "__main__":
    main()
