"""
2d. Distance along folded bedding
=================================
A structural frame can use bedding as its first coordinate, and the distance along
bedding as its second coordinate. This gives the position of a point in a folded layer:
which bed it is in, and how far it is from the fold hinge, measured along the bed.

One scalar field cannot give this distance and also have its gradient in the bedding
surface, because the beds are curved. The option :code:`direction_distance` thus uses two
things for the second coordinate:

* a unit direction, which is in the bedding surface and goes across the fold axis
* a distance, which increases by one metre for each metre along this direction

This option is experimental. It is only possible for fold frames.

The example uses the refolded folds of Laurent et al. (2016), as in example 2b.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from LoopStructural import GeologicalModel
from LoopStructural.datasets import load_laurent2016
from LoopStructural.modelling.features.fold.fold_function import FoldRotationType

data, bb = load_laurent2016()
# a second value gives s2 a scale
scale = pd.DataFrame(
    [[5923.504395, 4748.135254, 3588.621094, "s2", 1.0]],
    columns=["X", "Y", "Z", "feature_name", "val"],
)
data = pd.concat([data, scale], ignore_index=True)

model = GeologicalModel(bb[0, :], bb[1, :])
model.data = data

######################################################################
# Fold frames
# ~~~~~~~~~~~
# ``s2`` and ``s1`` are the same as in example 2b. Bedding, ``s0``, is now a fold frame
# and not a foliation. The distance is zero on the hinge surface of the fold of ``s0``,
# which is the F1 fold.

s2 = model.create_and_add_fold_frame("s2", nelements=10000, buffer=0.5)
s1 = model.create_and_add_folded_fold_frame(
    "s1", fold_frame=s2, av_fold_axis=True, nelements=10000, buffer=0.3, limb_wl=4
)
s0 = model.create_and_add_folded_fold_frame(
    "s0",
    fold_frame=s1,
    av_fold_axis=True,
    nelements=20000,
    buffer=0.2,
    direction_distance=True,
)

######################################################################
# Limb rotation of S0
# ~~~~~~~~~~~~~~~~~~~
# The F1 folds are tight. Some poles are more than 85 degrees from the hinge. The automatic
# fit uses the tangent of the angle, which is very large there, so it does not converge on
# these data. Here the same type of curve is fitted to the angle in degrees, and
# :code:`loss="soft_l1"` decreases the effect of outliers.

bedding = s0[0].builder
bedding.set_fold_axis()
rotation, coordinate = bedding.calculate_fold_limb_rotation_angle()


def limb_rotation(s, c0, c1, c2, wavelength):
    x = 2 * np.pi * s / wavelength
    return np.rad2deg(np.arctan(c0 + c1 * np.cos(x) + c2 * np.sin(x)))


fits = [
    least_squares(
        lambda x: limb_rotation(coordinate, *x) - rotation,
        x0=[0, 3 * np.cos(phase), 3 * np.sin(phase), 6000],
        x_scale=[1, 1, 1, 1000],
        bounds=([-50, -50, -50, 3000], [50, 50, 50, 12000]),
        loss="soft_l1",
        f_scale=10,
    )
    for phase in np.arange(0, 2 * np.pi, np.pi / 4)
]
fit = min(fits, key=lambda result: result.cost)

profile = FoldRotationType.FOURIER_SERIES.value(rotation, coordinate)
profile.update_params(fit.x)
bedding.fold.fold_limb_rotation = profile

fig, ax = plt.subplots()
ax.plot(coordinate, rotation, "o", color="#2a78d6", markersize=4, label="S0 data")
s = np.linspace(coordinate.min(), coordinate.max(), 300)
ax.plot(s, profile(s), color="black", label="fitted curve")
ax.set_xlabel("S1 coordinate (m)")
ax.set_ylabel("limb rotation angle (degrees)")
ax.legend()
plt.show()

######################################################################
# Distance along bedding
# ~~~~~~~~~~~~~~~~~~~~~~
# The section is normal to the F1 fold axis. The thin lines are bedding and the dashed line
# is the F1 hinge surface, where the distance is zero. The distance has a different sign on
# each limb.

axis = bedding.fold.fold_axis / np.linalg.norm(bedding.fold.fold_axis)
across = np.array([1.0, 0.0, 0.0]) - axis[0] * axis
across /= np.linalg.norm(across)
up = np.cross(axis, across)
up *= np.sign(up[2])
points = data.loc[(data["feature_name"] == "s0") & data["gx"].notna(), ["X", "Y", "Z"]].to_numpy()
u, v = np.meshgrid(np.linspace(-3500, 3500, 200), np.linspace(-1500, 1300, 150))
section = points.mean(axis=0) + u.reshape(-1, 1) * across + v.reshape(-1, 1) * up

distance = s0[1].evaluate_value(section).reshape(u.shape)
fig, ax = plt.subplots(figsize=(9, 4), layout="constrained")
levels = np.arange(-6000, 6001, 500)
image = ax.contourf(u, v, distance, levels, cmap="RdBu_r", extend="both")
ax.contour(
    u,
    v,
    s0[0].evaluate_value(section).reshape(u.shape),
    30,
    colors="black",
    linewidths=0.7,
    linestyles="-",
)
hinge = s0.builder[1].start(section).reshape(u.shape)
ax.contour(u, v, hinge, [0], colors="black", linewidths=2, linestyles="--")
ax.set_aspect("equal")
ax.set_xlabel("distance across the F1 axis (m)")
ax.set_ylabel("distance in the section (m)")
fig.colorbar(image, label="distance along bedding (m)")
plt.show()

######################################################################
# Check of the distance
# ~~~~~~~~~~~~~~~~~~~~~
# :code:`path_distance` does not use the interpolated distance. It traces each point along
# the direction to the hinge surface and measures the length, so it is an independent
# check. The result is NaN if a path goes out of the model.

solved = s0[1].evaluate_value(points)
traced = s0[1].path_distance(points, step=50)
print(f"median length of the paths: {np.nanmedian(np.abs(traced)):.0f} m")
print(f"median difference: {np.nanmedian(np.abs(solved - traced)):.0f} m")

######################################################################
# The gradient of the distance is not parallel to the direction. Use
# :code:`evaluate_direction` to get the direction in the bedding surface.

direction = s0[1].evaluate_direction(points)
normal = s0[0].evaluate_direction(points)
print(f"largest |direction . normal|: {np.abs(np.sum(direction * normal, axis=1)).max():.1e}")
