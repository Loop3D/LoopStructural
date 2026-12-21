---
name: loop3d-connect
description: Connect Python to a running loop3d viewer (formerly geoviewer) with the loop-link package. Finds the viewer and the token, checks the link, and fixes NoViewerError, TokenError, BusyError and MissingFeatureError. Use before any other loop-link work, when a loop-link call cannot reach the viewer, or when the user asks how to set up the link. Do not use to send data (use loop3d-send-data).
license: MIT
---

# Connect to loop3d

`loop-link` is a Python package. It sends data to the loop3d viewer and reads data back.
It never starts a viewer. The user must start loop3d and turn the link on.

## Install and run Python

Use the first way that works:

1. **The project Python has loop-link.** `python -c "import loop_link"` works. Run the
   examples of the loop3d skills with that Python.
2. **loop-link is a uv tool.** `loop-link --version` works. The tool has its own Python with
   loop-link in it. Write the code to a script file and run it with that Python:

   ```sh
   loop-link run script.py [ARGS]     # the script can import the modules next to it
   ```

   To give the code on stdin, use `-` as the script: `loop-link run - < script.py` in Bash,
   `Get-Content script.py | loop-link run -` in PowerShell.

3. **Neither.** Ask the user before you install anything. To install for all projects:

   ```sh
   uv tool install loop-link
   uv tool install "loop-link[pyvista,pandas,loopstructural]"   # with the adapters
   uv tool install loop-link --with LoopStructural               # to build models in scripts
   ```

   Or, for one project: `pip install loop-link` (add the same extras).
   To run once with no install: `uvx loop-link run script.py`.

The `loop-link` command needs a loop-link version after 0.2.0. Before that version is on PyPI,
install it from GitHub:
`uv tool install "git+https://github.com/Loop3D/LoopStructural#subdirectory=packages/loop_link"`.

## Procedure

1. Make sure that loop3d runs on this computer and that the link is on.
   The link listens on `127.0.0.1`, port `47615` by default.
2. If the `loop-link` command is available, run `loop-link check`. It prints the port, the CRS,
   the origin, the number of objects and the number of tool commands, then `link: ok`. On an
   error it prints the error type and gives exit code 1.
3. In Python, connect with the defaults. Use a `with` block, so that the connection closes:

   ```python
   from loop_link import Viewer

   with Viewer() as viewer:
       print(viewer.scene_crs, viewer.scene_origin)
       for entry in viewer.inventory():
           print(entry)
   ```

4. If the call fails, read the error type and use the table below.

## How loop-link finds the viewer and the token

| Item | Order of search |
|---|---|
| Port | `port=` argument, then the instance files `<settings>/instances/*.json` (a window viewer first, then the focused one), then port 47615. |
| Token | `token=` argument, then `LOOP3D_TOKEN`, then `GEOVIEWER_TOKEN`, then `<settings>/link.json`. |
| Settings folder | `settings_dir=` argument, then `%APPDATA%\loop3d` on Windows or `~/.loop3d` on other systems, then the old `geoviewer` folder. |

The viewer writes `link.json` when the user saves a token in the link popup.
For a host that is not on this computer, loop-link does not read `link.json` or the instance
files, and it gives a warning: the link is not encrypted.

## Errors

All errors are subclasses of `loop_link.LoopLinkError`.

| Error | Cause | Action |
|---|---|---|
| `NoViewerError` | No viewer answers. | Ask the user to start loop3d and turn the link on. Do not start a viewer yourself. |
| `TokenError` | No token, or the viewer refused it. | Ask the user to save a token in the link popup, or to set `LOOP3D_TOKEN`. Never print the token. |
| `BusyError` | Another client owns the data connection. | Close the other client. Select, fetch, filter and colour still work, because they use the tool connection. |
| `MissingFeatureError` | The viewer is too old for this call, or it has no window. | Tell the user which feature the message names. Ask them to update loop3d. |
| `ViewerClosedError` | The viewer closed the connection. | Connect again with `viewer.connect()`. |
| `ViewerRefusedError` | The viewer refused an object or a message. | Read the message. See loop3d-send-data. |

## Two connections

- The **data connection** sends objects (`send`, `send_group`, `remove`, `clear`). One data
  client at a time owns the scene.
- The **tool connection** runs commands (`select`, `selection`, `fetch`, filters, colours).
  Up to 8 tools can connect at the same time. `viewer.tool_connected` tells if it is open.

## Safety rules

- Keep the token secret. Do not write it in code, logs, notebooks or commits.
- Do not connect to a viewer on another computer unless the user asks. The data goes as plain text.
- Call `viewer.close()`, or use `with`, when the work is done.

## Related skills

- loop3d-send-data: send objects and models.
- loop3d-filter-colour: filters and colours.
- loop3d-selection-fetch: selection and fetch.
- loop3d-tool-commands: slices, view presets, screenshots and other viewer commands.
