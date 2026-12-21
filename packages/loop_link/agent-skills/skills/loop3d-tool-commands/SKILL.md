---
name: loop3d-tool-commands
description: Run any loop3d viewer command from Python with loop-link, take screenshots of the view and pick objects. Covers Viewer.list_commands, Viewer.run_command, Viewer.screenshot, Viewer.pick_ray and Viewer.pick_point, with slice planes, view presets, object visibility, the object tree fold, vertical exaggeration, panels, theme, window size and window images. Use when the user wants to control the loop3d view, slices or presets from a script or an agent, to take an image of the view, or to find the object at a point. Do not use to send, filter, colour, select or fetch data, or for tags and notes (use the other loop-link skills).
license: MIT
---

# Run loop3d tool commands

Read loop3d-connect first if the connection is not set up. It also tells which Python to
use: the project Python, or `loop-link run` when loop-link is a uv tool.

loop3d has about 145 tool commands. loop-link has its own methods for the filter, colour,
selection, fetch, tag and note commands. For all other commands, use these `Viewer` methods:

| Method | Result |
|---|---|
| `viewer.list_commands()` | A list of `CommandInfo`: `name`, `description`, `needs_window`, `input_schema`, `long`. |
| `viewer.run_command(name, input)` | Runs one command. Returns the result as a `dict`. |
| `viewer.screenshot(width, height, camera=...)` | A `Screenshot` of the 3D view. |
| `viewer.pick_ray(origin, direction)` | A `PickResult`: the objects along a ray. |
| `viewer.pick_point(x, y)` | A `PickResult`: the objects under a point of the view. |

These methods need a loop-link after 0.1.0. Connect first (skill loop3d-connect).

## Run a command

Always read the input schema before you run a command that you have not used. The viewer
refuses an unknown field.

```python
from loop_link import Viewer

with Viewer() as viewer:
    commands = {c.name: c for c in viewer.list_commands()}
    print(commands["slice.set_marks"].input_schema)

    viewer.run_command("view.set_exaggeration", {"factor": 2.5})
    viewer.run_command("view.zoom_all")                  # no input: send nothing
    planes = viewer.run_command("slice.list")["slices"]  # a read command returns data
```

A command that changes the viewer returns `{"status": "done"}`. A command that reads
returns its data. For a long command (`long` is `True`), give `timeout=`, `progress=` and
`cancel=` (a `threading.Event`).

## Commands that agents use often

| Command | Input | Notes |
|---|---|---|
| `object.set_visible` | `{"id": "a", "visible": False, "include_contents": True}` | `include_contents` (1.37) also sets the objects in a group. |
| `object.set_visible_many` | see the schema | Many objects in one call. |
| `objects.toggle_fold` | `{}` or `{"fold": True}` | Folds or unfolds all groups in the object tree (1.35). |
| `slice.list` | `{}` | Each plane has `id`, `index`, `on`, `marks_shown` (1.36). |
| `slice.add`, `slice.remove`, `slice.set_on`, `slice.set_value` | see the schema | `index` is the place of the plane in the list, from 0. |
| `slice.set_scope` | `{"index": 0, "scope": "selected", "ids": ["a"]}` | `all`, `visible` or `selected` (1.29). |
| `slice.set_attached` | `{"index": 0, "ids": ["a"], "attached": True}` | A group id acts on each object in it (1.29). |
| `slice.set_marks` | `{"index": 0, "shown": False}` | Hides the plane marks. The plane still clips (1.34). |
| `preset.save` | `{"name": "Run 1"}` | Without lists, it keeps the current visibility and slice planes (1.36). |
| `preset.apply`, `preset.get`, `preset.remove` | `{"name": "Run 1"}` | |
| `preset.rename` | `{"name": "Run 1", "new_name": "Run A"}` | |
| `preset.list` | `{}` | |
| `view.set_exaggeration` | `{"factor": 2.5}` | 0.1 to 100 (1.31). |
| `view.zoom_all` | `{}` | |
| `colour.set_categories`, `colour.get` | see the schema | Category colours, and the colour settings of an object (1.26). |
| `ui.show_panel`, `ui.hide_panel` | `{"panel": "slice_planes"}` | Needs a window (1.28). |
| `ui.set_theme` | `{"theme": "dark"}` | Needs a window. |
| `window.set_size` | `{"width": 1280, "height": 800}` | Needs a window. |
| `window.save_image` | `{"path": "C:/out/view.png"}` | A PNG of the window with its panels. Needs a window. |

Do not use `run_command` for `tag.*` and `note.*`. Use the methods of skill loop3d-tags-notes.

Example: hide the marks of the first slice plane, save a preset, and save an image.

```python
viewer.run_command("slice.set_marks", {"index": 0, "shown": False})
viewer.run_command("preset.save", {"name": "Section A"})
viewer.screenshot(1600, 900).save("section_a.png")
```

## Screenshots

`viewer.screenshot()` gives the 3D view without the panels. The view does not change.

```python
from loop_link import Camera

shot = viewer.screenshot(1600, 900)          # or no size: the size of the view
shot.image                                   # numpy uint8, (height, width, 4), sRGB RGBA, top row first
shot.save("view.png")                        # PNG, no extra package

camera = Camera(position=(500100, 7000200, 300), target=(500000, 7000000, 0))
viewer.screenshot(800, 600, camera=camera)   # another camera, true world coordinates
```

`Camera` also takes `projection="perspective"` or `"orthographic"`, and `height=` (metres)
for an orthographic camera. The side of an image is at most 8192 pixels. Give `width` and
`height` together. `shot.see_through_incomplete` is `True` when the image does not have all
the see-through layers. Use the command `window.save_image` for an image with the panels.

## Picks

```python
result = viewer.pick_ray((500000, 7000000, 1000), (0, 0, -1), tolerance=1.0, max_hits=5)
for hit in result.hits:                      # nearest first
    print(hit.object_id, hit.position, hit.association, hit.index, hit.values)

result = viewer.pick_point(640, 360)         # pixels from the top left corner of the view
```

The coordinates are true world coordinates, not the coordinates less the scene origin.
`hit.values` holds the values of the data arrays at the hit, by name. `result.truncated` is
`True` when more hits exist than `max_hits` (1 to 1000). A headless viewer needs
`width=` and `height=` for `pick_point`.

## Errors

| Error | Cause | Action |
|---|---|---|
| `InvalidInputError` with "list_commands" | The viewer does not know the name. | Call `list_commands()`. The viewer can be older. |
| `InvalidInputError` | The input is wrong, or the viewer refused the command. The text names the field or the reason. | Read the schema and fix the input. |
| `MissingFeatureError` | The command needs a window, and the viewer is headless. Or the viewer is too old. | Use a window viewer, or update loop3d. |
| `BusyError` | The scene was busy for more than 5 s. | Try again later. |
| `CancelledError` | The `cancel` event was set. | |
| `ViewerRefusedError` | Codes `no_gpu`, `too_large`, `failed`, `timeout`, `not_available`. `error.refusals[0].code` gives the code. | `too_large`: use a smaller image. `failed`: ask the user to show the window. |
| `ViewerClosedError` | The connection closed, or no answer in time. | Give a larger `timeout`, or check the viewer. |

## Known limits

- A tool change of the theme, the layout or the window size is saved only when the viewer closes.
- The preset and slice commands make no undo step.
- The command names and schemas come from the viewer. Read them with `list_commands()`; do
  not guess them.
