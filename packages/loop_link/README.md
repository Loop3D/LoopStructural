# loop-link

Send geoscience data from Python to the loop3d 3D viewer (before, its name was geoviewer),
and control the viewer from a script.

With loop-link you can:

- Send points, vectors, lines, surfaces, block models, tetrahedral meshes and drillholes.
- Send LoopStructural models, pyvista meshes and pandas drillhole tables.
- Read and set the selection, and fetch objects back as numpy arrays.
- Filter and colour objects.
- Tag objects and keep notes with them.
- Run any viewer command, take screenshots and pick objects.

loop-link never starts a viewer. It connects to a loop3d viewer that runs on your computer.

## Install

```
pip install loop-link
```

loop-link needs Python 3.10 or later and numpy. Optional extras:

| Extra | Use |
|---|---|
| `loop-link[loopstructural]` | Send LoopStructural `Surface` and `StructuredGrid` objects. |
| `loop-link[pyvista]` | Send pyvista meshes and grids. |
| `loop-link[pandas]` | Make drillholes from collar, survey and log tables. |

## Install as a uv tool

To use loop-link from any folder, for example with the [agent skills](#agent-skills) at user
scope, install it as a uv tool:

```
uv tool install loop-link
uv tool install "loop-link[pyvista,pandas]" --with LoopStructural   # with extras and more packages
```

The tool has its own Python environment and gives the `loop-link` command:

| Command | Effect |
|---|---|
| `loop-link check` | Finds the viewer, connects, and prints the port, CRS, origin, number of objects and number of tool commands. Exit code 1 on an error. |
| `loop-link run script.py [ARGS]` | Runs a Python script with the Python of the tool, so the script can import `loop_link`. |
| `loop-link run -` | Runs the Python code from stdin. |
| `loop-link --version` | Prints the version. |

To run once without an install, use `uvx loop-link run script.py`. `python -m loop_link` is the
same as the `loop-link` command.

## Before you start

1. Start loop3d.
2. Turn on the link in the viewer settings.
3. Give the token to loop-link (see [Token](#token)).

`Viewer()` finds the viewer. It reads the instance files that the viewer writes in its
settings folder: `%APPDATA%\loop3d` on Windows, else `~/.loop3d`. When two or more viewers
run, it uses a window viewer before a headless viewer, then the viewer that had the focus
last. If it finds no viewer in the instance files, it tries port 47615. To use one
specified viewer, give `port=`.

## Token

The package needs a token. It reads the `LOOP3D_TOKEN` environment
variable, then the old `GEOVIEWER_TOKEN` variable. If no variable is set, it
uses the token that the viewer saved in its settings folder. The package also searches
the old folder `geoviewer` (`%APPDATA%\geoviewer` or `~/.geoviewer`), so that it finds a
viewer of a version before the rename to loop3d.

The link is not encrypted. For a host that is not on this computer
(`Viewer(host=...)` with an address that is not loopback), the package does
not use the saved token and does not read the instance files of the local
viewer. Give the token with `token=` or `LOOP3D_TOKEN`. The package gives
a warning, because the token and the data go over the network as plain text.

## Example

```python
import numpy as np
from loop_link import Categorical, Points, Viewer

xyz = np.random.default_rng(0).random((100, 3)) * 1000.0
points = Points(
    xyz,
    properties={
        "grade": xyz[:, 2] / 1000.0,
        "unit": Categorical(codes=np.arange(100) % 3, names=["A", "B", "C"]),
    },
)

with Viewer() as viewer:
    viewer.send_group("samples", name="Samples")
    viewer.send(points, id="samples/points", name="Points", parent="samples")
    viewer.flush()          # wait for the viewer, and raise an error for a refused object
    print(viewer.inventory())
```

`with Viewer() as viewer` connects at the start and closes at the end. Without `with`,
the first call connects, and you call `viewer.close()` at the end.

## Send data

| Object | Data |
|---|---|
| `Points(vertices)` | Points. |
| `Vectors(vertices, orientation=..., lineation=...)` | Points with planes or lines. |
| `Lines(vertices, segments)` | Line segments. |
| `Surface(vertices, triangles)` | A triangle surface. |
| `BlockModel(origin, cell_sizes, cells)` | A regular grid of cells. |
| `TetraMesh(vertices, tetrahedra)` | A tetrahedral mesh. |
| `Drillhole(collar, survey, intervals)` | One drillhole with intervals. |

Each object has `properties` (one value for each vertex). Most objects also have
`cell_properties` (one value for each cell), and `Drillhole` has `interval_properties`. A
property is a numpy array, or a `Categorical` for named categories.

- `viewer.send(obj, id=..., name=..., parent=...)` sends one object and returns its revision.
  A second send with the same `id` replaces the object. `colour=ColourSettings(...)` sets the
  colours after the send.
- `viewer.send_group(id, name=..., parent=...)` makes a group in the object tree.
- `viewer.remove(id)` and `viewer.clear()` remove objects.
- `viewer.inventory()` lists the objects in the viewer.
- `viewer.flush()` waits for the viewer. A refused object gives `ViewerRefusedError`.
- `push_objects(viewer, items, replace_prefix=...)` sends many objects and returns a
  `PushResult`. With `replace_prefix`, it removes the old objects with that id prefix that
  it did not send. It never removes a group.

`viewer.send` also accepts a LoopStructural `Surface` or `StructuredGrid`, and a pyvista mesh
or grid. For drillhole tables, use `drillholes_from_pandas`:

```python
from loop_link.adapters.pandas import drillholes_from_pandas

holes = drillholes_from_pandas(collar, survey, logs)   # dict of hole id to Drillhole
viewer.send_group("holes", name="Drillholes")
for hole_id, hole in holes.items():
    viewer.send(hole, id=f"holes/{hole_id}", parent="holes")
```

The viewer uses 32-bit floats, so a coordinate far from the scene origin loses precision.
Give an origin near your data with `Viewer(origin=...)`, and the CRS with
`Viewer(crs="EPSG:28350")`.

## Two connections

loop-link opens two connections to the viewer:

- The **data connection** sends objects. Only one program can have it at a time.
- The **tool connection** does all the other calls: selection, fetch, filters, colours,
  tags, notes, commands, screenshots and picks. These calls work while another program
  has the data connection.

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
The viewer keeps the tags and notes in its scene file: `send` does not change them and `fetch` does not return them.
Two tag names that differ only by case are the same tag. A tag name has at most 32 characters, and a note has at most 100 000 characters.
A viewer without loop3d spec 124 gives `MissingFeatureError`.

## Commands, screenshots and picks

The viewer has about 145 tool commands: slice planes, view presets, the view, panels, the window and more. `list_commands` gives their names and input schemas, and `run_command` runs any of them.

```python
from loop_link import Viewer

viewer = Viewer()
names = [command.name for command in viewer.list_commands()]
viewer.run_command("view.set_exaggeration", {"factor": 2.5})
planes = viewer.run_command("slice.list")["slices"]

shot = viewer.screenshot(1600, 900)     # shot.image: uint8 (height, width, 4) RGBA
shot.save("view.png")                    # PNG, no extra package

hits = viewer.pick_ray((500000, 7000000, 1000), (0, 0, -1)).hits
hits = viewer.pick_point(640, 360).hits
```

A command that changes the viewer returns `{"status": "done"}`, and a command that reads returns its data. `screenshot` and the picks take a `Camera` in true world coordinates. The pick positions are also true world coordinates.
For tags and notes, use the methods in [Tags and notes](#tags-and-notes), not `run_command`.

## Errors

All errors are subclasses of `LoopLinkError`.

| Error | Cause |
|---|---|
| `NoViewerError` | No viewer runs, or its link is off. |
| `TokenError` | There is no token, or the viewer refused the token. |
| `InvalidInputError` | An argument is not valid, or the viewer refused a command. The message gives the reason. |
| `ViewerRefusedError` | The viewer refused one or more objects. `refusals` lists them. |
| `MissingFeatureError` | The viewer is too old for this call. Update loop3d. |
| `ViewerClosedError` | The connection is closed. |
| `BusyError` | The scene was busy for too long. Try again. |
| `CancelledError` | The `cancel` event was set. |
| `StaleRevisionError` | The object is not at the revision that you expect. |
| `ObjectTooLargeError` | The object is larger than the limit. Send smaller objects. |
| `UnsupportedObjectError` | loop-link cannot fetch this type of object. |
| `MissingExtraError` | An optional package is not installed. Install the extra. |

## Agent skills

The folder `agent-skills` has skills that teach an AI coding agent (Claude Code, Codex) to use
loop-link. To install them in Claude Code:

```
claude plugin marketplace add Loop3D/LoopStructural
claude plugin install loop-link@loop3d
```

The skills run their Python code with the project Python, or with `loop-link run` when
loop-link is a [uv tool](#install-as-a-uv-tool). With the uv tool, the skills work in all
projects. For Codex, and for more information, see the
[skills README](https://github.com/Loop3D/LoopStructural/tree/master/packages/loop_link/agent-skills).

## Tests

```
pip install "loop-link[tests]"
python -m pytest packages/loop_link/tests
```

The tests use `loop_link.testing.FakeViewer`. You can also use this fake viewer in the tests
of your own code.

Some tests give the frames of `loop_link` to the real loop3d codec.
The loop3d repository is private, so these tests are optional.
Set `LOOP_LINK_GEOVIEWER_REPO` to a loop3d checkout and install Rust (`cargo`).
The tests build a small validator program the first time that they run.
Without the variable, or without `cargo`, these tests skip.
