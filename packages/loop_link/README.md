# loop-link

Send geoscience data from Python to the LoopConnect viewer.

## Install

```
pip install loop-link
```

Optional extras: `pyvista`, `loopstructural`, `pandas`.

## Token

The package needs a token. It reads the `LOOP3D_TOKEN` environment
variable, then the old `GEOVIEWER_TOKEN` variable. If no variable is set, it
uses the token that the viewer saved in its settings folder
(`%APPDATA%\loop3d` on Windows, else `~/.loop3d`). The package also searches
the old folder `geoviewer` (`~/.geoviewer`), so that it finds a viewer of a
version before the rename to loop3d.

The link is not encrypted. For a host that is not on this computer
(`Viewer(host=...)` with an address that is not loopback), the package does
not use the saved token and does not read the instance files of the local
viewer. Give the token with `token=` or `LOOP3D_TOKEN`. The package gives
a warning, because the token and the data go over the network as plain text.

## Example

```python
import numpy as np
from loop_link import Viewer, Points

viewer = Viewer()
xyz = np.random.rand(100, 3)
viewer.connect()
viewer.send(Points(xyz), id="random-points", name="random points")
viewer.close()
```

## Select and fetch

```python
from loop_link import Viewer, BlockModel

grid = BlockModel((0, 0, 0), (1, 1, 1), (4, 4, 4))
viewer = Viewer()
viewer.send(grid, id="grid")
viewer.select("grid", cells=[12, 13])
sel = viewer.selection()
print(sel.object_id, sel.cells)
watcher = viewer.watch_selection(print, interval=0.5)
watcher.stop()
result = viewer.fetch("grid")
print(result.object)
```

Select, read and fetch use the tool connection. They work while another program holds the data connection.
A viewer without loop3d protocol 1.18 gives `MissingFeatureError`.
A fetch of a drillhole keeps the first interval set. It warns about dropped properties.

## Filter and colour

```python
from loop_link import BlockModel, ColourSettings, Viewer

grid = BlockModel((0, 0, 0), (1, 1, 1), (4, 4, 4))
viewer = Viewer()
viewer.send(grid, id="grid", colour=ColourSettings(array="grade", colour_map="viridis", range=(0.0, 1.0), scale="linear"))
result = viewer.filter_range("grid", "grade", 0.5, 1.0)
print(result.passing, result.total)
viewer.filter_values("grid", "unit", [0, 2], exclude=True)
viewer.filter_remove("grid", "grade")
viewer.set_colour_map("grid", "coolwarm")
print(viewer.colour_map_names())
```

Filter and colour use the tool connection. They work while another program holds the data connection.
The colour map names come from the viewer. A viewer without loop3d protocol 1.18 gives `MissingFeatureError` for `colour_map_names()`.
A filter call waits for the end of the build by default. `wait=False` does not wait, `cancel` is a `threading.Event`, and `progress` gets the fraction.
The counts need a viewer of protocol 1.20. An older viewer gives a `FilterResult` with no counts.
`state` is `building` when the viewer stopped to wait (the build goes on) and `unbuilt` when the viewer has no counts for the new filters.
A value filter uses the integer ids of the categories. These are the codes of `Categorical`.

## Tags and notes

```python
from loop_link import Viewer

viewer = Viewer()
viewer.add_tag(["grid", "faults"], "checked")
viewer.set_tag_colour("checked", (46, 125, 50))
print(viewer.tags())            # [Tag(name='checked', colour=(46, 125, 50), objects=2)]
print(viewer.object_tags("grid"))
viewer.set_note("grid", "Grade from the 2024 assays.")
print(viewer.note("grid"))
```

The other calls are `remove_tag`, `rename_tag` and `delete_tag`. An empty text removes a note.
Tags and notes use the tool connection. The viewer keeps them in its scene file: `send` does not change them and `fetch` does not return them.
Two tag names that differ only by case are the same tag. A tag name has at most 32 characters, and a note has at most 100 000 characters.
A viewer without loop3d spec 124 gives `MissingFeatureError`.

## Commands, screenshots and picks

The viewer has about 145 tool commands: slice planes, view presets, the view, panels, the window and more. `list_commands` gives their names and input schemas, and `run_command` runs any of them.

```python
from loop_link import Camera

names = [command.name for command in viewer.list_commands()]
viewer.run_command("view.set_exaggeration", {"factor": 2.5})
planes = viewer.run_command("slice.list")["slices"]

shot = viewer.screenshot(1600, 900)     # shot.image: uint8 (height, width, 4) RGBA
shot.save("view.png")                    # PNG, no extra package

hits = viewer.pick_ray((500000, 7000000, 1000), (0, 0, -1)).hits
hits = viewer.pick_point(640, 360).hits
```

A command that changes the viewer returns `{"status": "done"}`, and a command that reads returns its data. `screenshot` and the picks take a `Camera` in true world coordinates. The pick positions are also true world coordinates.

## Test against the real codec

Some tests give the frames of `loop_link` to the real loop3d codec.
The loop3d repository is private, so these tests are optional.
Set `LOOP_LINK_GEOVIEWER_REPO` to a loop3d checkout and install Rust (`cargo`).
The tests build a small validator program the first time that they run.
Without the variable, or without `cargo`, these tests skip.
