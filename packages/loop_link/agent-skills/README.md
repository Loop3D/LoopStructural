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

- The skills are for loop3d protocol 1.37 and loop-link after 0.1.0. `loop3d-tags-notes`
  needs a loop3d viewer with spec 124 (object tags and notes).
- loop-link 0.1.0 searches only the old `geoviewer` names. See `loop3d-connect` for the
  workaround.

## Change the skills

Edit the files in `skills/`. Keep each `SKILL.md` short. Write in ASD-STE100 Simplified
Technical English. Run the example checks:

```sh
python -m pytest packages/loop_link/tests/test_agent_skills.py
```
