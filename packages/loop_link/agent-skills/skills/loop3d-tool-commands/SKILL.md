---
name: loop3d-tool-commands
description: Run the loop3d viewer commands that loop-link does not wrap, with the loop3d example program tool_probe. Covers the command list and its input schemas, slice planes, view presets, object visibility, the object tree fold, vertical exaggeration, panels, theme, window size, window images, screenshots and picks. Use when the user wants to control the loop3d view, slices or presets from a script or an agent, or to take an image of the view. Do not use to send, filter, colour, select or fetch data, or for tags and notes (use the loop-link skills).
license: MIT
---

# Run loop3d tool commands

loop3d has about 145 commands. loop-link wraps only the filter, colour, selection, fetch, tag
and note commands. For the other commands use `tool_probe`, a small tool program of loop3d.

## Get tool_probe

`tool_probe` is an example program in the loop3d source. The user must have the loop3d
source and Rust. In the loop3d checkout, build it with the lock script (never with `-p`):

```sh
scripts/cargo-lock.sh build --workspace --examples      # Bash
scripts\cargo-lock.ps1 build --workspace --examples     # PowerShell
```

The program is in the `debug/examples` folder of the target folder. If the user does not have
`tool_probe`, tell them. Do not try other ways to send these commands.

`tool_probe` finds the viewer in the same way as loop-link: the instance files in the `loop3d`
settings folder, and the token from `LOOP3D_TOKEN` or the saved token. It never starts a viewer.

## Use

| Action | Result |
|---|---|
| `tool_probe list` | Prints each command. Run it first: it gives the names and the input schemas of this viewer. |
| `tool_probe run <name> '<json>'` | Runs one command. Prints the progress and the result. |
| `tool_probe shot <out.rgba> [width height]` | Writes the raw RGBA bytes of a screenshot. |
| `tool_probe pick-ray ox oy oz dx dy dz` | Prints the objects along a ray. |

The first line of output is `ActiveViewer` (a window viewer) or `Headless`.
In PowerShell, put the JSON in single quotes, or use a variable.

## Commands that agents use often

Always check the input schema with `tool_probe list` before a command. The viewer refuses an
unknown field with `invalid_input`.

| Command | Input | Notes |
|---|---|---|
| `object.set_visible` | `{"id": "a", "visible": false, "include_contents": true}` | `include_contents` (1.37) also sets the objects in a group. |
| `object.set_visible_many` | see `list` | Many objects in one call. |
| `objects.toggle_fold` | `{}` or `{"fold": true}` | Folds or unfolds all groups in the object tree (1.35). |
| `slice.list` | `{}` | Each plane has `id`, `index`, `on`, `marks_shown` (1.36). |
| `slice.add`, `slice.remove`, `slice.set_on`, `slice.set_value` | see `list` | `index` is the place of the plane in the list, from 0. |
| `slice.set_scope` | `{"index": 0, "scope": "selected", "ids": ["a"]}` | `all`, `visible` or `selected` (1.29). |
| `slice.set_attached` | `{"index": 0, "ids": ["a"], "attached": true}` | A group id acts on each object in it (1.29). |
| `slice.set_marks` | `{"index": 0, "shown": false}` | Hides the plane marks. The plane still clips (1.34). |
| `preset.save` | `{"name": "Run 1"}` | Without lists, it keeps the current visibility and slice planes (1.36). |
| `preset.apply`, `preset.get`, `preset.remove` | `{"name": "Run 1"}` | |
| `preset.rename` | `{"name": "Run 1", "new_name": "Run A"}` | |
| `preset.list` | `{}` | |
| `view.set_exaggeration` | `{"factor": 2.5}` | 0.1 to 100 (1.31). |
| `view.zoom_all` | `{}` | |
| `tag.*`, `note.*` | | Use loop-link `Viewer.add_tag`, `Viewer.set_note` and the other calls of loop3d-tags-notes. |
| `colour.set_categories`, `colour.get` | see `list` | Category colours, and the colour settings of an object (1.26). |
| `ui.show_panel`, `ui.hide_panel` | `{"panel": "slice_planes"}` | Needs a window (1.28). |
| `ui.set_theme` | `{"theme": "dark"}` | Needs a window. |
| `window.set_size` | `{"width": 1280, "height": 800}` | Needs a window. |
| `window.save_image` | `{"path": "C:/out/view.png"}` | A PNG of the window with its panels. Needs a window. |

Example: save a preset, hide the marks of the first slice plane, and save an image.

```sh
tool_probe run slice.list '{}'
tool_probe run slice.set_marks '{"index": 0, "shown": false}'
tool_probe run preset.save '{"name": "Section A"}'
tool_probe run window.save_image '{"path": "C:/out/section_a.png"}'
```

## Screenshots

`tool_probe shot out.rgba 1600 900` writes raw bytes: `height x width x 4`, sRGB RGBA, the top
row first. Convert them to PNG in Python:

```python
import numpy as np
from PIL import Image

data = np.fromfile("out.rgba", dtype=np.uint8).reshape(900, 1600, 4)
Image.fromarray(data, "RGBA").save("out.png")
```

Use `window.save_image` for an image with the panels. Use `shot` for the 3D view only.

## Errors

| Code | Meaning | Action |
|---|---|---|
| `unknown_command` | The viewer does not know the name. | Run `list`. The viewer can be older. |
| `invalid_input` | The input is wrong. The error names the field. | Fix the field. Check the schema. |
| `needs_window` | A headless viewer cannot run it. | Use a window viewer. |
| `no_gpu` | A headless viewer has no GPU for an image. | Use a window viewer. |
| `busy` | The scene was busy for more than 5 s. | Try again later. |
| `too_large` | An image side is more than 8192 pixels, or the image is more than 256 MiB. | Use a smaller size. |
| `failed` | The image did not draw in 12 s, for example a hidden window. | Ask the user to show the window. |

## Known limits

- `tool_probe` is a test example, not a product program. Its output format can change.
- A tool change of the theme, the layout or the window size is saved only when the viewer closes.
- The preset and slice commands make no undo step.
- A follow-up for loop-link is to wrap the other commands in Python, so that this skill is
  not necessary.
