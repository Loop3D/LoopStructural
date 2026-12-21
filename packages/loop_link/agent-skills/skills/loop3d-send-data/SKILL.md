---
name: loop3d-send-data
description: Send geoscience data from Python to the loop3d viewer with loop-link. Covers the object types (Points, Vectors, Lines, Surface, BlockModel, TetraMesh, Drillhole, Categorical), the adapters for LoopStructural models, pyvista meshes and pandas drillhole tables, groups, ids and revisions, push_objects, refusals, remove, clear and inventory. Use when the user wants to show data, a model or a mesh in loop3d. Do not use for filters, colours or selection after the send.
license: MIT
---

# Send data to loop3d

Read loop3d-connect first if the connection is not set up. It also tells which Python to
use: the project Python, or `loop-link run` when loop-link is a uv tool.

## Rules

- Each object has an `id`. A second send with the same `id` replaces the object.
- Coordinates are world coordinates, shape `(n, 3)`. Give the scene origin near the data
  (`Viewer(origin=...)`), because the viewer uses f32 values relative to the origin.
  The viewer can keep the origin of a scene that exists: read `viewer.scene_origin`.
- A property is a numpy array (one value for each item) or a `Categorical`.
- `send` returns the revision. The viewer can refuse an object after `send` returns.
  Call `viewer.flush()` at the end to get the refusals.

## Object types

| Type | Main fields | Properties |
|---|---|---|
| `Points(vertices)` | `(n, 3)` | `properties`: n values |
| `Vectors(vertices, orientation=(dip_dir, dip))` or `lineation=(trend, plunge)` | degrees | `properties`. Or `Vectors.from_directions(xyz, dirs, kind="normal" or "lineation")` |
| `Lines(vertices, segments)` | segments `(m, 2)` vertex indices | `properties` (n), `cell_properties` (m) |
| `Surface(vertices, triangles)` | triangles `(m, 3)` | `properties` (n), `cell_properties` (m) |
| `BlockModel(origin, cell_sizes, cells)` | `cells` = cells on each axis | node values `(nx+1)(ny+1)(nz+1)`, cell values `nx*ny*nz`, x fastest |
| `TetraMesh(vertices, tetrahedra)` | tetrahedra `(m, 4)` | `properties`, `cell_properties` |
| `Drillhole(collar, survey, intervals)` | collar `(3,)`, survey station coordinates `(k, 3)`, intervals `(j, 2)` from and to | `properties` (k), `interval_properties` (j) |

`Categorical(codes, names, colours=None)`: `codes` are indices into `names`. `colours` is
one RGBA tuple for each name.

## Examples

Points with a number property and a category property:

```python
import numpy as np
from loop_link import Categorical, Points, Viewer

xyz = np.random.default_rng(0).random((100, 3)) * 1000.0
with Viewer() as viewer:
    viewer.send_group("samples", name="Samples")
    viewer.send(
        Points(xyz, properties={
            "grade": xyz[:, 2] / 1000.0,
            "unit": Categorical(codes=np.arange(100) % 3, names=["A", "B", "C"]),
        }),
        id="samples/points", name="Points", parent="samples",
    )
    viewer.flush()
```

A LoopStructural model (needs `loop-link[loopstructural]`):

```python
from loop_link import Viewer, push_objects

surfaces = model.get_stratigraphic_surfaces()       # list of Surface
grid, ids = model.get_block_model()                  # StructuredGrid, unit ids
with Viewer(origin=model.bounding_box.origin) as viewer:
    viewer.send_group("model", name="Model")
    items = [(f"model/{s.name}", s, {"name": s.name, "parent": "model"}) for s in surfaces]
    items.append(("model/block", grid, {"name": "Block model", "parent": "model"}))
    result = push_objects(viewer, items, replace_prefix="model/")
    print(result.summary())
```

`send` accepts a `loop_common.geometry.Surface` (gives `Surface`) and a
`loop_common.geometry.StructuredGrid` (gives `BlockModel`) directly.

A pyvista mesh (needs `loop-link[pyvista]`): `viewer.send(mesh, id="mesh")`. `PolyData`,
`ImageData`, `RectilinearGrid` and `UnstructuredGrid` are accepted. For a point cloud with a
direction array, add `vectors="normals", vectors_kind="normal"`.

Drillholes from tables (needs `loop-link[pandas]`):

```python
from loop_link.adapters.pandas import drillholes_from_pandas

holes = drillholes_from_pandas(collar_df, survey_df, logs_df,
                               hole_id="hole_id", from_="from", to="to")
push_objects(viewer, [(f"holes/{k}", h, {"parent": "holes"}) for k, h in holes.items()])
```

The survey table has `depth`, `azimuth` and `dip`. `dip_positive_down=True` is the default.
All other log columns become interval properties.

## Many objects: push_objects

`push_objects(viewer, items, replace_prefix=None, progress=None, cancel=None)`:

- `items` are `(id, obj)` or `(id, obj, {"name": ..., "parent": ...})`.
- `replace_prefix` removes old objects whose id starts with the prefix and that this call did
  not send. It never removes a group. Use it to update a model without old surfaces left over.
- The result has `sent`, `removed`, `refused`, `skipped`, `cancelled` and `summary()`.

## Other calls

- `viewer.send_group(id, name=None, parent=None)`: a group in the object tree.
- `viewer.remove(id)`, `viewer.clear()`: remove one object, or all objects.
- `viewer.inventory()`: list of `InventoryEntry(id, object_type, revision)`.
- `viewer.flush(settle=0.5, raise_on_refusal=True)`: waits for late replies and raises
  `ViewerRefusedError` for refusals. With `raise_on_refusal=False` it returns `Refusal`
  items (`object_id`, `code`, `message`).
- `viewer.send(obj, id=..., colour=ColourSettings(...))`: sets the colour after the send.
  See loop3d-filter-colour.

## Known limits

- One frame is at most 256 MiB. A larger object gives `ObjectTooLargeError`. Split it.
- An input that loop-link cannot convert gives `InvalidInputError` with the accepted types.
- A missing extra (pandas, pyvista, loop_common) gives `MissingExtraError`. Install the extra.
- Only one data client can own the scene. A second one gives `BusyError`.
