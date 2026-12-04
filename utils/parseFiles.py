#!/usr/bin/env python3
"""
Load structures / trajectories into an MDAnalysis Universe.

Same role as utils/parseFiles.tcl (LoadStruct in VMD).
Same base name on purpose: parseFiles.py ↔ parseFiles.tcl.

    from utils.parseFiles import LoadUniverse, LoadPdbs, LoadCifs

    u = LoadUniverse("top.pdb", "traj.xtc")
    u = LoadCifs(directory=".", prefix="seed")          # one Universe, one frame per CIF
    models = LoadCifs(directory=".", prefix="seed", multimol=1)

CLI:

    python parseFiles.py help
    python parseFiles.py cif -prefix seed -multimol 1
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Union

import numpy as np

PathLike = Union[str, Path]


HELP = """
parseFiles — MDAnalysis loaders (companion to parseFiles.tcl)

Commands:
  universe   Load topology + optional trajectory (pdb/gro/psf + xtc/dcd/…)
  pdb        Load PDB files
  cif        Load CIF files
  help       Show this message

pdb / cif options:
  -dir <path>      directory to search (default: current directory)
  -prefix <text>   if set, take files from subdirectories whose names start
                   with this text. If omitted, take files in -dir itself.
  -multimol 0|1    0 = every file is a frame of one Universe (default)
                   1 = each file is its own Universe

Examples:
  python parseFiles.py universe -top top.pdb -traj traj.xtc
  python parseFiles.py cif -dir ./models
  python parseFiles.py cif -prefix seed
  python parseFiles.py cif -prefix seed -multimol 1
"""


def _requireMda():
    try:
        import MDAnalysis as mda
    except ImportError as exc:
        raise SystemExit(
            "MDAnalysis is required. Activate myScriptsEnv, e.g.\n"
            "  conda activate myScriptsEnv"
        ) from exc
    return mda


def LoadUniverse(
    top: PathLike,
    traj: Optional[Union[PathLike, Sequence[PathLike]]] = None,
    **kwargs,
):
    """Load a topology and optional trajectory into an MDAnalysis Universe."""
    mda = _requireMda()
    topPath = Path(top).expanduser().resolve()
    if not topPath.is_file():
        raise FileNotFoundError(f"topology not found: {topPath}")
    if traj is None:
        return mda.Universe(str(topPath), **kwargs)
    if isinstance(traj, (str, Path)):
        trajPaths = [Path(traj).expanduser().resolve()]
    else:
        trajPaths = [Path(t).expanduser().resolve() for t in traj]
    for trajPath in trajPaths:
        if not trajPath.is_file():
            raise FileNotFoundError(f"trajectory not found: {trajPath}")
    return mda.Universe(str(topPath), *[str(t) for t in trajPaths], **kwargs)


def _dictSortKey(path: Path):
    """Order paths the way Tcl `lsort -dictionary` does (seed-2 before seed-10)."""
    chunks = re.split(r"(\d+)", str(path))
    key = []
    for chunk in chunks:
        if chunk.isdigit():
            key.append((0, int(chunk)))
        else:
            key.append((1, chunk.lower()))
    return key


def CollectStructFiles(
    ext: str,
    directory: PathLike = ".",
    prefix: str = "",
) -> List[Path]:
    """PDB/CIF paths in `directory`, or inside subdirectories named `prefix*`.

    Same search as ``LoadStruct pdb`` / ``LoadStruct cif`` in parseFiles.tcl.
    """
    directory = Path(directory).expanduser().resolve()
    if not directory.is_dir():
        raise FileNotFoundError(f"not a directory: {directory}")
    suffix = "." + ext.lstrip(".").lower()
    if prefix == "":
        files = [p for p in directory.glob(f"*{suffix}") if p.is_file()]
        if not files:
            raise FileNotFoundError(f"no {suffix} files in {directory}")
    else:
        subdirs = [
            p for p in directory.iterdir() if p.is_dir() and p.name.startswith(prefix)
        ]
        if not subdirs:
            raise FileNotFoundError(
                f"no subdirectories matching '{prefix}*' under {directory}"
            )
        files = []
        for sub in subdirs:
            files.extend(p for p in sub.glob(f"*{suffix}") if p.is_file())
        if not files:
            raise FileNotFoundError(
                f"no {suffix} files in subdirectories '{prefix}*' under {directory}"
            )
    return sorted(files, key=_dictSortKey)


def _isCif(path: Path) -> bool:
    return path.suffix.lower() in {".cif", ".mmcif"}


def _requireBioPdb():
    try:
        from Bio.PDB import MMCIFParser, PDBIO, PDBParser
    except ImportError as exc:
        raise SystemExit(
            "Biopython is required to read mmCIF (MDAnalysis has no CIF topology reader).\n"
            "  conda activate myScriptsEnv && pip install biopython"
        ) from exc
    return MMCIFParser, PDBIO, PDBParser


def _assignPdbChainIds(structure) -> dict:
    """Give every chain a one-character id so PDBIO can write the file.

    mmCIF chain ids such as ``HC`` are longer than the PDB format allows.
    Existing one-character ids are kept. A longer id is replaced by the first
    free letter, in the order the chains appear.
    """
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789"
    used = set()
    for model in structure:
        for chain in model:
            if len(str(chain.id)) == 1:
                used.add(str(chain.id))
    mapping = {}
    for model in structure:
        pending = []
        for chain in list(model):
            old = str(chain.id)
            if len(old) <= 1:
                continue
            if old not in mapping:
                letter = next(char for char in letters if char not in used)
                used.add(letter)
                mapping[old] = letter
            pending.append((chain, old))
        for chain, old in pending:
            model.detach_child(chain.id)
            chain.id = mapping[old]
            model.add(chain)
    return mapping


def _cifToTempPdb(cifPath: Path, pdbPath: Path) -> Path:
    """Convert mmCIF → PDB for MDAnalysis (which cannot parse CIF topologies)."""
    MMCIFParser, PDBIO, _ = _requireBioPdb()
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(cifPath.stem, str(cifPath))
    _assignPdbChainIds(structure)
    io = PDBIO()
    io.set_structure(structure)
    pdbPath.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(pdbPath))
    return pdbPath


def _coordsFromPath(path: Path) -> np.ndarray:
    """Atomic coordinates (nAtoms, 3) from PDB or CIF.

    CIF coordinates are read back from the same PDB conversion used as the
    topology, so the atom order matches the Universe.
    """
    if _isCif(path):
        universe = _universeFromStructureFile(path)
        return np.asarray(universe.atoms.positions, dtype=np.float32)
    mda = _requireMda()
    u = mda.Universe(str(path))
    return np.asarray(u.atoms.positions, dtype=np.float32)


def _bfactorsFromPath(path: Path) -> np.ndarray:
    """Per-atom B-factors / pLDDT (nAtoms,) from PDB or CIF."""
    if _isCif(path):
        MMCIFParser, _, _ = _requireBioPdb()
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure(path.stem, str(path))
        return np.asarray([a.bfactor for a in structure.get_atoms()], dtype=np.float32)
    mda = _requireMda()
    u = mda.Universe(str(path))
    return np.asarray(u.atoms.tempfactors, dtype=np.float32)


def _universeFromStructureFile(path: Path):
    """Build an MDAnalysis Universe from PDB or CIF (CIF via temp PDB)."""
    import tempfile

    mda = _requireMda()
    if not _isCif(path):
        return mda.Universe(str(path))
    tmp = Path(tempfile.mkdtemp(prefix="parseFiles_cif_")) / f"{path.stem}.pdb"
    _cifToTempPdb(path, tmp)
    return mda.Universe(str(tmp))


def _coordsFromStructures(paths: Sequence[Path]) -> tuple:
    """Return (templateUniverse, coords array shape (nFrames, nAtoms, 3))."""
    if not paths:
        raise ValueError("no structure files to load")
    template = _universeFromStructureFile(paths[0])
    nAtoms = template.atoms.n_atoms
    frames = np.empty((len(paths), nAtoms, 3), dtype=np.float32)
    frames[0] = np.asarray(template.atoms.positions, dtype=np.float32)
    if frames[0].shape[0] != nAtoms:
        raise ValueError(
            f"atom count mismatch between topology and coords for {paths[0]}"
        )
    for i, path in enumerate(paths[1:], start=1):
        xyz = _coordsFromPath(path)
        if xyz.shape[0] != nAtoms:
            raise ValueError(
                f"atom count mismatch: {paths[0].name} has {nAtoms}, "
                f"{path.name} has {xyz.shape[0]}"
            )
        frames[i] = xyz
    return template, frames


def _universeFromFrames(template, frames: np.ndarray):
    """Attach in-memory coordinates as trajectory frames."""
    template.load_new(frames, order="fac")
    return template


def _resolveStructPaths(
    ext: str,
    files: Optional[Iterable[PathLike]],
    directory: PathLike,
    prefix: str,
) -> List[Path]:
    if files is None:
        return CollectStructFiles(ext, directory, prefix)
    paths = [Path(f).expanduser().resolve() for f in files]
    if not paths:
        raise FileNotFoundError("no structure files given")
    return paths


def _loadStructures(paths: Sequence[Path], multimol: int = 0):
    """One Universe of frames, or one Universe per file when multimol is 1."""
    if not paths:
        raise ValueError("no structure files to load")
    if multimol:
        loaded = []
        for path in paths:
            if _isCif(path):
                loaded.append(_universeFromStructureFile(path))
            else:
                loaded.append(LoadUniverse(path))
        return loaded
    if len(paths) == 1 and not _isCif(paths[0]):
        return LoadUniverse(paths[0])
    template, frames = _coordsFromStructures(paths)
    if len(paths) == 1:
        return template
    return _universeFromFrames(template, frames)


def LoadPdbs(
    files: Optional[Iterable[PathLike]] = None,
    directory: PathLike = ".",
    prefix: str = "",
    multimol: int = 0,
):
    """Load PDB files from a directory, or from subdirectories named ``prefix*``.

    ``multimol=0`` returns one Universe (one frame per file). ``multimol=1``
    returns a list of Universes, one file each.
    """
    paths = _resolveStructPaths("pdb", files, directory, prefix)
    return _loadStructures(paths, multimol)


def LoadCifs(
    files: Optional[Iterable[PathLike]] = None,
    directory: PathLike = ".",
    prefix: str = "",
    multimol: int = 0,
):
    """Load CIF files from a directory, or from subdirectories named ``prefix*``.

    CIF is converted with Biopython because MDAnalysis cannot read CIF topologies.
    ``multimol=0`` returns one Universe (one frame per file). ``multimol=1``
    returns a list of Universes, one file each.
    """
    paths = _resolveStructPaths("cif", files, directory, prefix)
    return _loadStructures(paths, multimol)


def Af3CifPaths(directory: PathLike = ".", pattern: str = "seed") -> List[Path]:
    """CIF paths under subdirectories whose names start with ``pattern``."""
    return CollectStructFiles("cif", directory, pattern)


def LoadAf3(directory: PathLike = ".", pattern: str = "seed", multimol: int = 0):
    """Load CIFs from ``pattern*`` subdirectories.

    Same search as ``LoadStruct cif -prefix <pattern>``. Default ``multimol=0``
    is one Universe with one frame per structure. pLDDT stays in the B-factor.
    """
    paths = Af3CifPaths(directory, pattern=pattern)
    print(f"parseFiles: loading {len(paths)} CIF models…")
    loaded = _loadStructures(paths, multimol)
    if not multimol:
        loaded._af3CifPaths = paths  # type: ignore[attr-defined]
        print(f"parseFiles: ensemble {len(paths)} frames from {directory}")
    else:
        print(f"parseFiles: {len(loaded)} molecules from {directory}")
    return loaded


def LoadXtc(top: PathLike, traj: PathLike, **kwargs):
    """Load GRO/PDB topology + XTC trajectory."""
    return LoadUniverse(top, traj, **kwargs)


def LoadDcd(top: PathLike, traj: Union[PathLike, Sequence[PathLike]], **kwargs):
    """Load PSF/PDB topology + DCD trajectory (one or more files)."""
    return LoadUniverse(top, traj, **kwargs)


# Backward-compatible aliases (older camelCase / snake_case names)
loadUniverse = LoadUniverse
loadAf3 = LoadAf3
loadPdbs = LoadPdbs
loadCifs = LoadCifs
loadXtc = LoadXtc
loadDcd = LoadDcd
af3CifPaths = Af3CifPaths
collectStructFiles = CollectStructFiles


def load_universe(*args, **kwargs):
    return LoadUniverse(*args, **kwargs)


def load_af3(*args, **kwargs):
    return LoadAf3(*args, **kwargs)


def load_pdbs(*args, **kwargs):
    return LoadPdbs(*args, **kwargs)


def load_cifs(*args, **kwargs):
    return LoadCifs(*args, **kwargs)


def main(argv=None):
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("command", nargs="?", default="help")
    parser.add_argument("-top", default=None)
    parser.add_argument("-traj", default=None)
    parser.add_argument("-dir", default=".")
    parser.add_argument("-prefix", default="")
    parser.add_argument("-pattern", default="")
    parser.add_argument("-multimol", type=int, default=0)
    parser.add_argument("-h", "--help", action="store_true")
    args = parser.parse_args(argv)

    if args.command in {"help", "-h", "--help"} or args.help:
        print(HELP)
        return 0

    if args.command == "universe":
        if args.top is None:
            print("parseFiles universe: -top is required", file=sys.stderr)
            return 1
        u = LoadUniverse(args.top, args.traj)
        print(f"Universe: {u.atoms.n_atoms} atoms, {len(u.trajectory)} frames")
        return 0

    if args.command in {"pdb", "cif"}:
        prefix = args.prefix or args.pattern
        loader = LoadPdbs if args.command == "pdb" else LoadCifs
        loaded = loader(directory=args.dir, prefix=prefix, multimol=args.multimol)
        if args.multimol:
            print(f"loaded {len(loaded)} molecules")
        else:
            print(
                f"Universe: {loaded.atoms.n_atoms} atoms, "
                f"{len(loaded.trajectory)} frames"
            )
        return 0

    print(f"parseFiles: unknown command '{args.command}'", file=sys.stderr)
    print(HELP)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
