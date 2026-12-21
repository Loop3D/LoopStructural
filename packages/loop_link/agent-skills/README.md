# loop-link agent skills

Skills that teach an AI coding agent (Claude Code, Codex) to use the `loop-link` Python
package with the loop3d viewer.

| Skill | Use |
|---|---|
| `loop3d-connect` | Find the viewer and the token, check the link, fix connection errors. |
| `loop3d-send-data` | Send objects, LoopStructural models, pyvista meshes and drillhole tables. |
| `loop3d-filter-colour` | Filters, filter counts and colours. |
| `loop3d-selection-fetch` | Read, set and watch the selection. Fetch objects back to numpy. |
| `loop3d-tags-notes` | Tags and notes of objects. |
| `loop3d-tool-commands` | Any viewer command (slices, view presets, panels and more), screenshots and picks. |

## Use the skills in all projects

The skills run Python code that imports `loop_link`. To use them in any folder, install
loop-link as a uv tool. The tool has its own Python, and the skills run their code with
`loop-link run`:

```sh
uv tool install loop-link
loop-link check          # test the link to a running loop3d viewer
```

Add extras or packages when your scripts need them, for example
`uv tool install "loop-link[pyvista,pandas]" --with LoopStructural`.
Then install the skills at user scope (below). The plugin install is at user scope by default.

## Install in Claude Code

This folder is a Claude Code plugin. The marketplace file is
`.claude-plugin/marketplace.json` at the root of the LoopStructural repository.

```sh
claude plugin marketplace add Loop3D/LoopStructural
claude plugin install loop-link@loop3d
```

The skills then have the names `/loop-link:loop3d-connect` and so on. Claude also uses them
without the command when a task needs them.

## Install in Codex

Codex reads skills from `.agents/skills/` in a repository, or from `~/.agents/skills/` for
all projects. Copy the skill folders:

```sh
mkdir -p ~/.agents/skills
cp -r skills/loop3d-* ~/.agents/skills/
```

In PowerShell:

```powershell
New-Item -ItemType Directory -Force "$HOME\.agents\skills"
Copy-Item -Recurse skills\loop3d-* "$HOME\.agents\skills\"
```

## Versions

- The skills are for loop3d protocol 1.37 and loop-link 0.2.0 or later. `loop3d-tags-notes`
  needs a loop3d viewer with spec 124 (object tags and notes).
- The `loop-link` command (`check` and `run`) needs a loop-link version after 0.2.0.

## Change the skills

Edit the files in `skills/`. Keep each `SKILL.md` short. Write in ASD-STE100 Simplified
Technical English. Run the example checks:

```sh
python -m pytest packages/loop_link/tests/test_agent_skills.py
```
