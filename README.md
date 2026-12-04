# myScripts

Personal computational-biology toolkit for **MD** (GROMACS, NAMD, VMD), **bioinformatics** (sequence / structure), and **machine learning** (AlphaFold3, PyRosetta).

Code is organized by **research field**, not by language. Python, Tcl, and bash live side by side under the same folder.

## Layout

```text
src/
  md/                 # setup, analysis, enhanced sampling
  graphics/           # VMD graphics Tcl + image/movie helpers
  bioinformatics/     # sequence + structure (PyMOL, HexDock)
  machine_learning/   # AlphaFold3 + PyRosetta
  experimentals/      # extra lab tools not yet in a field folder
  myscripts/          # shared paths (ROOT, DATA, REF, GRAPHICS)
utils/                # shared loaders and plot helpers
scripts/              # thin CLI wrappers for reusable tools
docs/                 # convention, tutorials, project docs
data/
  reference/          # kinase PDBs and other reference structures
  forcefields/        # GMX + NAMD parameter sets
working_dir/          # temporary data and task-specific scripts (gitignored)
trash/                # discarded code kept on disk (gitignored)
callScripts.tcl       # VMD entry → auto-loads Tcl under src/ and utils/
```

## Install

```bash
conda activate myScriptsEnv   # or your env with MDAnalysis / matplotlib
cd ~/myScripts
pip install -e .
```

Optional: add `~/myScripts/scripts` to `PATH`.

```bash
export PATH="$HOME/myScripts/scripts:$PATH"
```

Override repo root if needed:

```bash
export MYSCRIPTS_ROOT=/path/to/myScripts
```

## VMD

In `~/.vmdrc` (already set in this machine’s [`.vmdrc`](.vmdrc)):

```tcl
source ~/myScripts/callScripts.tcl
```

That loads [`src/md/vmd_autoload.tcl`](src/md/vmd_autoload.tcl), which:

- sets `::myscripts::ROOT`, `::myscripts::DATA`, `refStructures`, `pathSetup`, …
- sources core Tcl (`utils/tools.tcl`, `basicFunctions`, `utils/trajFunctions.tcl`, `utils/parseFiles.tcl`) first
- then auto-sources Tcl under `src/md/`, `src/graphics/`, `src/bioinformatics/`, and `utils/`

**Adding a new VMD command:** put `MyTool.tcl` in `src/md/analysis/`, `src/graphics/`, or `utils/` and restart VMD. Do not edit `callScripts.tcl` for each file. Naming: [docs/convention.md](docs/convention.md).

```tcl
Tools                 ;# list the custom commands
LoadStruct help       ;# pdb / cif / dcd / xtc
Align help            ;# fit to a frame, an average, or another molecule
Traj help             ;# save, wrap, secondary structure
TrajCluster help
InterDomain help
```

## Quick commands

```bash
# Pairwise RMSD clustering + heatmap
traj-cluster help
python src/md/analysis/trajClustering.py cluster -top top.pdb -traj traj.xtc \
  -sel "protein and name CA" -ncluster 4 -outdir traj_clusters
python src/md/analysis/trajClustering.py plot \
  -matrix traj_clusters/rmsd_matrix.dat -out heatmap.png

# Secondary-structure heatmap
secstr-module from-traj -top top.pdb -traj traj.xtc -sel "protein" -out ss.png
secstr-module from-vmd -file ss_traj.dat -resNum 17 -out ss_vmd.png

# From Python
python -c "from myscripts.paths import ROOT, DATA, REF; print(ROOT, REF)"
```

In VMD Tk console:

```tcl
InterDomain help
TrajCluster help
```

## Docs

| Guide | Topic |
|-------|--------|
| [docs/tutorials/01_install_and_vmd.md](docs/tutorials/01_install_and_vmd.md) | Install + VMD autoload |
| [docs/tutorials/02_md_analysis.md](docs/tutorials/02_md_analysis.md) | InterDomain, TrajCluster, secStr |
| [docs/tutorials/03_af3_and_sequence.md](docs/tutorials/03_af3_and_sequence.md) | AF3 prep + sequence tools |
| [src/md/README.md](src/md/README.md) | MD field map |
| [src/bioinformatics/README.md](src/bioinformatics/README.md) | Sequence / PyMOL / docking |
| [src/machine_learning/README.md](src/machine_learning/README.md) | AF3 / PyRosetta |
| [utils/README.md](utils/README.md) | Shared utilities |

## License

MIT — see repository history / project convention.
