---
name: loop3d-filter-colour
description: Filter and colour objects in the loop3d viewer from Python with loop-link. Covers range filters, category filters, turning filters on and off, removing and cancelling filters, the filter counts, the colour property, colour map, colour range, log or linear scale, plain colour and ColourSettings. Use when the user wants to show only part of an object, colour an object by a property, or read how many items pass a filter. Do not use to send data (use loop3d-send-data).
license: MIT
---

# Filter and colour objects in loop3d

Read loop3d-connect first if the connection is not set up. It also tells which Python to
use: the project Python, or `loop-link run` when loop-link is a uv tool. The object must be in the scene
(see loop3d-send-data). Filter and colour calls use the tool connection, so they work while
another program owns the data connection.

## Colour

| Call | Effect |
|---|---|
| `viewer.set_colour_property(id, "grade")` | Colours the object by an array. `None` shows no array. |
| `viewer.set_colour_map(id, "viridis")` | Sets the colour map. An unknown name gives `InvalidInputError` with the list of names. |
| `viewer.colour_map_names()` | The names that the viewer knows. |
| `viewer.set_colour_range(id, low, high)` | Sets the colour limits. `low` must be less than `high`. |
| `viewer.clear_colour_range(id)` | Goes back to the range of the data. |
| `viewer.set_colour_scale(id, "log")` | `"linear"` or `"log"`. |
| `viewer.set_object_colour(id, (200, 80, 40))` | A plain RGB colour, 0 to 255. `None` removes it. |
| `viewer.apply_colour(id, ColourSettings(...))` | All of the above in one call. A `None` field sends no command. |

```python
from loop_link import ColourSettings, Viewer

with Viewer() as viewer:
    viewer.apply_colour("samples/points", ColourSettings(
        array="grade", colour_map="viridis", range=(0.0, 1.0), scale="linear"))
```

`ColourSettings` checks its values when you make it. A bad value gives `InvalidInputError`
that names the field. You can also give `colour=ColourSettings(...)` to `viewer.send`.

## Filters

A filter hides the items of an object that do not pass. An object can have one filter for each
array. All filters of an object apply together.

| Call | Effect |
|---|---|
| `viewer.filter_range(id, array, minimum, maximum, keep_nan=False)` | Keeps the items with a value in the range. |
| `viewer.filter_values(id, array, codes, exclude=False)` | Keeps the items with these category codes. `exclude=True` removes them. |
| `viewer.filter_enable(id, array, on=True)` | Turns the filter of the array on or off. |
| `viewer.filter_remove(id, array)` | Removes the filter of the array. |
| `viewer.cancel_filter(id)` | Stops a build that runs. |

Each filter call (not `cancel_filter`) returns a `FilterResult`:

- `passing`: the number of items that pass.
- `total`: the number of items of the object.
- `state`: `None` when the build is done, `"building"` when the viewer stopped waiting and the
  build goes on, `"unbuilt"` when the viewer has no counts.

The counts are `None` for a viewer older than protocol 1.20.

```python
from loop_link import Viewer

with Viewer() as viewer:
    result = viewer.filter_range("samples/points", "grade", 0.5, 1.0)
    print(f"{result.passing} of {result.total} points pass")
    viewer.filter_values("samples/points", "unit", [0, 2], exclude=True)
    viewer.filter_remove("samples/points", "grade")
```

## Long filters

Each filter call takes `wait=True`, `timeout=60.0`, `cancel=` and `progress=`:

- `wait=False` returns at once and does not wait for the build.
- `cancel` is a `threading.Event`. When it is set, the viewer stops the build and the call
  raises `CancelledError`.
- `progress` is called with a fraction from 0 to 1.

## Known limits

- A category filter uses the integer codes, not the names. The codes are the `codes` of the
  `Categorical` that you sent. To find the codes of an object in the viewer, fetch it (see
  loop3d-selection-fetch) and read its `Categorical`.
- `colour_map_names()` needs viewer protocol 1.18. An older viewer gives
  `MissingFeatureError`.
- loop-link has no call for category colours (`colour.set_categories`) or to read the colour
  settings back (`colour.get`). Use loop3d-tool-commands for these.
- A refused command gives `InvalidInputError` with the reason from the viewer.
