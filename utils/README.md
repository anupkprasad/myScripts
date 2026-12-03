# Utils

Shared helpers used across research fields.

Naming: see [docs/convention.md](../docs/convention.md) — **lowerCamelCase** files, **PascalCase** public functions; same stem across languages.

| Path | Role |
|------|------|
| `tools.tcl` | VMD — **`Tools`** lists the custom commands |
| `parseFiles.tcl` | VMD — **`LoadStruct help`** |
| `trajFunctions.tcl` | VMD — **`Traj help`** (align, save, wrap, secondary structure) |
| `parseFiles.py` | MDAnalysis — `LoadUniverse`, `LoadCifs`, `LoadPdbs` (same job as the Tcl file) |
| `plotStyle.py`, `basicFunction.py` | Plotting / small helpers |
| `arialFonts/` | Bundled fonts |

Image and movie helpers are in `src/graphics/imageMovie/`.

## VMD

```tcl
Tools
LoadStruct help
LoadStruct pdb
LoadStruct cif -prefix seed -multimol 1
LoadStruct xtc -top ../equilibration/min.gro -traj md.xtc
Traj align
Traj align -mol 1 -refmol 0 -sel "protein and name CA"
Traj save -fmt pdb -beg 0 -end 10 -sel protein -out frame
Traj wrap
Traj ss
```

## Python

```python
from utils.parseFiles import LoadUniverse, LoadCifs

u = LoadUniverse("top.pdb", "traj.xtc")
u = LoadCifs(directory=".", prefix="seed")
```

```bash
python ~/myScripts/utils/parseFiles.py help
python ~/myScripts/utils/parseFiles.py cif -prefix seed
```
