# Graphics (`src/graphics`)

Shared graphics code. Not tied to one MD project.

| Path | VMD command |
|------|-------------|
| `molRep.tcl` | `Rep` add/delete/hide/show, `Mol` on/off, `DrawCom` |
| `molLabel.tcl` | `Label` atom / time / clear |
| `playMol.tcl` | `PlayMol on` / `PlayMol off` — one molecule visible at a time |
| `render.tcl` | `Snapshot`, `TrajSnapshot`, `SnapRotate`, `RockingMovie` |
| `imageMovie/` | PNG stacks to GIF or video |

These Tcl files load automatically from `callScripts.tcl`. In an already open VMD session:

```tcl
source ~/myScripts/callScripts.tcl
Rep help
PlayMol help
Label help
```

Examples:

```tcl
Rep add -sel "resname LI" -style Licorice -color red
Rep delete -sel "resname LI" -style Licorice -color red
PlayMol on
PlayMol on -dwell 1500
PlayMol off
```
