---
name: loop3d-tags-notes
description: Read and change the tags and the notes of objects in the loop3d viewer from Python with loop-link. Covers the tag list with colours and counts, the tags of one object, adding and removing a tag on many objects, renaming, colouring and deleting a tag, and reading, setting and removing the note of an object. Use when the user wants to mark objects (for example "checked" or "final"), find which objects have a tag, or keep a text with an object. Do not use to send, filter or colour data (use the other loop3d skills).
license: MIT
---

# Tags and notes of objects in loop3d

Read loop3d-connect first if the connection is not set up. It also tells which Python to
use: the project Python, or `loop-link run` when loop-link is a uv tool. The objects must be in the scene
(see loop3d-send-data). Tags and notes use the tool connection.

The viewer keeps the tags and the notes in its scene file. The data connection does not send
them, so `viewer.send` does not change them and `viewer.fetch` does not return them.

## Tags

A tag is a name with a colour. An object can have many tags. Two names that differ only by
case are the same tag. The viewer removes the spaces at the ends of a name.

| Call | Effect |
|---|---|
| `viewer.tags()` | A list of `Tag(name, colour, objects)`. `colour` is `(r, g, b)`. `objects` is the number of objects with the tag. |
| `viewer.object_tags(id)` | The tag names of one object. |
| `viewer.add_tag(ids, name)` | Gives the tag to the objects. A new name makes a new tag with the next palette colour. |
| `viewer.remove_tag(ids, name)` | Takes the tag from the objects. The tag stays in the list with its colour. |
| `viewer.rename_tag(name, new_name)` | Renames the tag. The objects keep it. |
| `viewer.set_tag_colour(name, (r, g, b))` | Sets the colour, 0 to 255 for each value. |
| `viewer.delete_tag(name)` | Deletes the tag. All objects lose it. |

`ids` is one id or a list of ids.

```python
from loop_link import Viewer

with Viewer() as viewer:
    viewer.add_tag(["model/fault_1", "model/fault_2"], "checked")
    viewer.set_tag_colour("checked", (46, 125, 50))
    for tag in viewer.tags():
        print(f"{tag.name}: {tag.objects} objects, colour {tag.colour}")
    print(viewer.object_tags("model/fault_1"))
    viewer.remove_tag("model/fault_2", "checked")
```

To find the objects that have a tag, read the tags of each object in the inventory:

```python
tagged = [e.id for e in viewer.inventory() if "checked" in viewer.object_tags(e.id)]
```

This sends one command for each object. For a large scene, keep the list of ids in your script.

## Notes

A note is a text of an object, at most 100 000 characters. It can have many lines.

| Call | Effect |
|---|---|
| `viewer.note(id)` | The note. An object with no note gives `""`. |
| `viewer.set_note(id, text)` | Sets the note. An empty text removes it. |

```python
with Viewer() as viewer:
    viewer.set_note("model/fault_1", "Dip from the 2024 survey.\nCheck the south end.")
    print(viewer.note("model/fault_1"))
    viewer.set_note("model/fault_1", "")
```

## Errors

| Error | Cause |
|---|---|
| `InvalidInputError` before a command is sent | An empty id, an empty name, a name longer than 32 characters, a colour that is not three integers from 0 to 255, or a note that is too long. |
| `InvalidInputError` from the viewer | No object has the id, no tag has the name, a tag has the new name already, or the scene has 1 000 tags. The message gives the reason. |
| `MissingFeatureError` | The viewer is older than loop3d spec 124 and has no tags or notes. |

## Known limits

- Each change is one undo step in the viewer. The viewer asks no question.
- There is no call to list the objects of one tag. Use the inventory loop above. In the
  viewer, the Objects search accepts `tag:<name>`.
- When an object is removed, its tags and its note go with it. The tags stay in the list.
