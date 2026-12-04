# Graphics (`src/graphics`)

Shared graphics code. Not tied to one MD project.

| Path | VMD command |
|------|-------------|
| `molRep.tcl` | `Rep` add/delete/hide/show, `Mol` (on/off + T/A/D/F), `DrawCom` |
| `molLabel.tcl` | `Label` atom / time / clear |
| `render.tcl` | `Snapshot`, `TrajSnapshot`, `SnapRotate`, `RockingMovie` |
| `imageMovie/` | PNG stacks to GIF or video |

These Tcl files load automatically from `callScripts.tcl`. In an already open VMD session:

```tcl
source ~/myScripts/callScripts.tcl
Rep help
Mol help
Label help
```

Examples:

```tcl
Rep add -sel "resname LI" -style Licorice -color red
Rep delete -sel "resname LI" -style Licorice -color red
Mol d off -mol all
Mol a on -mol top
Mol f on -mol 2
Mol t -mol 2
Mol play on -dwell 1500 -mol {0 2 5}
Mol play off
Mol status
```

`Rep show/hide` toggles representation rows for selected molecules.
VMD main-window toggles are molecule-level and are controlled by `Mol`:
`T` top, `A` active, `D` displayed, `F` fixed.
`Mol play ...` runs one-molecule-at-a-time playback.
