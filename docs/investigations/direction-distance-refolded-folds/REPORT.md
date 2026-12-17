# Separate direction and distance for fold frames: prototype and refolded folds

Status: prototype, off by default. Python, fold frames only.
Script: [`scripts/validation/refolded_folds.py`](../../../scripts/validation/refolded_folds.py).
Data: [`results/`](results).

## 1. Summary

Coordinate 1 of a fold frame is one scalar field today. Its gradient gives the direction and its
value gives the distance. On a folded surface one field cannot do both correctly. The new option uses
a unit direction `t`, and a distance `T` with `t . grad(T) = 1`.

```python
s1 = model.create_and_add_folded_fold_frame("s1", fold_frame=s2, direction_distance=True)
```

Median error of the F1 fold axis in degrees (3 seeds, 3 degrees of noise):

| Refold (Ramsay type) | Mean axis | Scalar field, today | Scalar field, sign corrected | **Direction, distance** | Exact S1 frame |
|---|---|---|---|---|---|
| 1, S1 planar, axis folded | 29.2 | 56.3 | 1.3 | **1.0** | 0.6 |
| 2, S1 and axis folded | 29.2 | 42.6 | 23.5 | **2.2** | 0.7 |
| 3, same axis | 0.5 | 1.7 | 0.9 | **1.5** | 0.8 |
| 3, axes 25 degrees apart | 9.2 | 47.1 | 3.2 | **1.8** | 0.8 |

Median error of the S0 normal in degrees:

| Refold | Mean axis | Scalar field, today | Scalar field, sign corrected | **Direction, distance** | Exact S1 frame |
|---|---|---|---|---|---|
| 1 | 23.1 | 39.4 | 6.7 | **6.6** | 6.5 |
| 2 | 18.8 | 38.4 | 19.5 | **8.5** | 8.1 |
| 3 | 8.9 | 9.0 | 8.9 | **8.9** | 8.9 |
| 3, 25 degrees | 10.5 | 36.6 | 9.9 | **9.9** | 9.9 |

![Type 2 refolded fold](type2.png)

- **The new frame is necessary for type 2.** There it decreases the S0 error from 19 to 8.5 degrees,
  which is almost the error with the exact S1 frame.
- **For the other types, the sign correction gives most of the gain** (section 3). The scalar field with
  this correction is almost as good as the new frame.
- The new frame uses **no F1 axis data**. Both scalar field columns use 60 axis observations.
- **It gives no benefit on the Laurent et al. (2016) data set**, and does no damage (section 4).

## 2. What the option does

| Step | Method |
|---|---|
| `t` | Calculated at each point. The fold axis of the parent fold is projected into S1, and `t` is normal to it in S1, so `t` goes across the parent fold. |
| `T` | Least squares: `t . grad(T) = 1` in each cell, `T = 0` on the start surface, and the regularisation. Its default weight is 0.1, not 1 (section 5). |
| Start surface | The hinge surface of the parent fold that is nearest to the data. |
| Axis rotation | The signed angle from `t` to the F1 axis, as a function of `T`. The mean angle is removed before the fit. |

`DirectionDistance(...)` gives control of the axis, pitch, heading, start surface and weights.
`frame[1].evaluate_direction(p)` gives `t`. `frame[1].evaluate_gradient(p)` gives the true gradient of
`T`, which is **not** parallel to `t`. `frame[1].path_distance(p)` traces each point to the start
surface. It is an independent check of `T`, and gives NaN where no path exists.

The mean angle must be removed because the rotation profile is a tangent. If F1 and F2 have the same
axis, the angle is 90 degrees and the tangent has no finite value.

## 3. Defect found in the fold axis rotation of today (not corrected)

`FoldFrame.calculate_fold_axis_rotation` uses an arccos, so the angle has no sign. With exact,
noise-free input, the result is:

| Side of the S0 poles | Type 1, axis error | Type 2, axis error |
|---|---|---|
| Positive side of `cross(n0, t)` | 0 | 0 |
| Negative side | 59 (median) | 29 (median) |

The side depends on the way-up of the poles and on the sign of the two coordinates, so the result can be a mirror image of the fold axis. There
is also a second sign: if the axis points in the wrong sense, the limb rotation gives a mirror image of the
limbs.

The new option controls both signs. A frame without the option keeps the angle of today,
because a correction changes existing models. To use the correction with a scalar field, set
`frame.signed_axis_rotation = True`.

## 4. Laurent et al. (2016) data set

Five-fold cross-validation of the 89 S0 poles. Error in degrees, median / 90th percentile:

| | Mean axis | Direction, distance |
|---|---|---|
| Held-out poles | 5.6 / 13.1 | 5.7 / 12.1 |
| Poles in the model | 5.5 / 13.0 | 5.5 / 11.9 |

- The two methods are equal. The F1 and F2 mean axes are only 2.6 degrees apart in this data set, so it is
  almost a type 3 refold, and one constant axis is sufficient. The data set has no F1 axis data, so
  a scalar field for coordinate 1 is not possible.
- **The limb profile of S0 needed a different fit.** With the fit of the library, the error is approximately
  60 degrees for *both* methods. The library fits the tangent of the angle, and some poles are more than 85
  degrees from the hinge. The script fits the angle in degrees with a robust loss. This is a separate
  problem in the library.

## 5. Distance along bedding in the Laurent model

S0 can also be a fold frame. Coordinate 1 is then the distance along bedding from the F1 hinge
surface, in metres. The example is
[`examples/2_fold/plot_4_distance_along_bedding.py`](../../../examples/2_fold/plot_4_distance_along_bedding.py).

![S0 frame of the Laurent model](laurent_s0_frame.png)

`path_distance` (step 50 m) gives the traced length along the modelled bedding. All points come to the
hinge surface. Differences between coordinate 1 and the trace, with 20000 elements for S0:

| Points | Median path | Regularisation | Median difference | 90th percentile | Too short by |
|---|---|---|---|---|---|
| S0 data | 3333 m | 1.0 | 423 m | 953 m | 15 % |
| S0 data | 3333 m | **0.1 (default)** | 95 m | 291 m | 2 % |
| Box around the data | 2324 m | 1.0 | 290 m | 1003 m | 16 % |
| Box around the data | 2324 m | **0.1 (default)** | 116 m | 297 m | 2 % |

- The F1 limbs are approximately 75 degrees from the hinge orientation, so the distance changes quickly
  across the layers. A regularisation of 1 decreases this change. This is why the default is 0.1. The results
  of sections 1 and 4 do not change with this default, because the F2 folds are open.
- The check is for the modelled bedding. It does not show that the modelled bedding is correct. The
  median angle to the S0 poles is approximately 6 degrees.
- Coordinate 2 has a direction only. A flattened map of a bed also needs a distance along the fold
  axis, which was not tested.

## 6. Synthetic test

Flat bedding gets two similar folds, so S0, S1, the F1 axis, `t` and `T` have exact formulas. The
formulas agree with finite differences. Each model has 10 S2 poles, 60 S1 poles and 90 S0 poles, in a box of
10 x 10 x 6. All methods use the same S2, the same S1 and the same first guess of the wavelengths.

- "S0 of fold" in the CSV file is the normal that the fold frame asks for, before the S0 interpolation.
  For type 2 its median error is 3.4 degrees. Thus most of the 8.5 degrees comes from the S0 mesh.
- For type 3, the limb angle changes with the F2 strain, which a fold profile cannot show. This error (8 to
  9 degrees) is the same with the exact frame.

## 7. Limits

1. **The true folds are similar folds**, and for these the axis rotation is an exact function of `T`.
   This is favourable for the method. Other fold shapes were not tested.
2. The wavelengths are given. On type 1, the automatic estimate of the axis wavelength failed, and then the
   F1 axis error was 26 degrees although `T` was correct.
3. Not tested: frames cut by faults, axis rotation on more than two generations, closed S1 surfaces.
   On a closed surface `T` has no single value.
4. `direction_distance` is refused for faults (`NotImplementedError`). `FaultSegment` moves points along
   the gradient of coordinate 1, which is wrong for this frame.
5. The native solver is not possible for `T`, because it has no rows with a target that is not zero. The
   builder uses `cg` and gives a warning.
6. The option adds one solve if coordinate 1 was not solved before (the mean axis method). It replaces
   the solve of the scalar field.

## 8. Commands

```
python -m scripts.validation.refolded_folds
python -m scripts.validation.refolded_folds --laurent --nelements-s0 20000
python -m scripts.validation.refolded_folds --figure
```
