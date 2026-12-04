# Utils

Shared helpers used across research fields.

Naming: see [docs/convention.md](../docs/convention.md) — **lowerCamelCase** files, **PascalCase** public functions; same stem across languages.

| Path | Role |
|------|------|
| `tools.tcl` | VMD — **`Tools`** lists the custom commands |
| `parseFiles.tcl` | VMD — **`LoadStruct help`** |
| `align.tcl` | VMD — **`Align help`** (frame, average, or another molecule) |
| `align.py` | MDAnalysis — `Align` (same job as `align.tcl`) |
| `trajFunctions.tcl` | VMD — **`Traj help`** (save, wrap, secondary structure) |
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
Align frame
Align average -sel "protein and name CA"
Align mol -mol 1 -refmol 0 -sel "protein and name CA"
Traj save -fmt pdb -beg 0 -end 10 -sel protein -out frame
Traj wrap
Traj ss
```

## Python

```python
from utils.parseFiles import LoadUniverse, LoadCifs
from utils.align import Align

u = LoadUniverse("top.pdb", "traj.xtc")
Align(u, sel="protein and name CA", ref="average")
u = LoadCifs(directory=".", prefix="seed")
```

```bash
python ~/myScripts/utils/parseFiles.py help
python ~/myScripts/utils/parseFiles.py cif -prefix seed
python ~/myScripts/utils/align.py -top top.pdb -traj traj.xtc -ref average -sel "protein and name CA" -out aligned.xtc
```
