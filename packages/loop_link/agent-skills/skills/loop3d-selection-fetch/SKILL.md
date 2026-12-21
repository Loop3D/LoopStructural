---
name: loop3d-selection-fetch
description: Read and set the selection in the loop3d viewer, watch it for changes, and fetch an object from the viewer back into Python as numpy arrays with loop-link. Use when the user wants to know what they selected in loop3d, to select cells or vertices from Python, to react to a selection, or to get data out of the viewer. Do not use to send data (use loop3d-send-data).
license: MIT
---

# Selection and fetch with loop3d

Read loop3d-connect first if the connection is not set up. It also tells which Python to
use: the project Python, or `loop-link run` when loop-link is a uv tool. These calls use the tool
connection. They need viewer protocol 1.18 or later. An older viewer gives
`MissingFeatureError`.

## Read the selection

```python
from loop_link import Viewer

with Viewer() as viewer:
    sel = viewer.selection()
    if sel.empty:
        print("Nothing is selected.")
    else:
        print(sel.object_id, sel.revision, len(sel.cells), len(sel.vertices))
```

`Selection` has `object_id` (`None` when nothing is selected), `revision`, `cells` and
`vertices` (1-D `uint32` arrays), `empty`, and `same_as(other)`.
The selection is for one object at a time.

## Set the selection

```python
counts = viewer.select("samples/points", vertices=[0, 5, 9])
print(counts)                       # {"cell": 0, "vertex": 3}
viewer.select("model/block", cells=np.flatnonzero(grade > 0.8))
viewer.select("model/block", cells=[])      # clears the selection
```

- Give `cells`, `vertices` or both. An empty list clears.
- Give `revision=` (from `viewer.send` or the inventory) to make sure that the selection is for
  the object that you know. An old revision gives `StaleRevisionError`.

## Watch the selection

```python
def on_change(sel):
    print("selected:", sel.object_id, len(sel.cells))

watcher = viewer.watch_selection(on_change, interval=0.5, initial=True)
...
watcher.stop()
```

- The watcher polls on a thread. `callback` runs on that thread. Keep it short. Do not call
  GUI code from it.
- `initial=True` calls `callback` at once when the selection is not empty.
- `watcher.running` tells if it runs. `watcher.error` holds the error that stopped it.
- Stop the watcher before you close the viewer.

## Fetch an object

```python
result = viewer.fetch("model/block")
print(result.object_type, result.revision, result.name, result.parent)
grid = result.object                    # a loop_link BlockModel, in world coordinates
grade = grid.cell_properties["grade"]
```

`FetchResult` has `id`, `object`, `object_type`, `revision`, `name`, `parent`, `origin` and
`crs`. `object` is a loop_link object (`Points`, `Surface`, `BlockModel`, ...). Give
`progress=` for a fraction from 0 to 1, and `cancel=` (a `threading.Event`) to stop a large
fetch. Call `viewer.release_data()` to free the memory of old fetches.

A typical flow: the user selects cells in loop3d, Python reads the selection, fetches the
object and computes a statistic of the selected cells:

```python
sel = viewer.selection()
obj = viewer.fetch(sel.object_id).object
values = obj.cell_properties["grade"][sel.cells]
print(values.mean())
```

## Known limits

- A fetch of a drillhole keeps only the first interval set. It gives a warning for each
  property that it drops.
- A type that loop-link cannot read gives `UnsupportedObjectError`.
- An unknown id gives `InvalidInputError`.
- loop-link has no call for picks (the objects at a screen point or along a ray). Use
  loop3d-tool-commands.
