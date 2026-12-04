#!/usr/bin/env python3
"""
interDomain — two-domain geometry with MDAnalysis.

Same measurements as interDomain.tcl, without VMD. Selections are MDAnalysis
text. A VMD range such as ``resid 54 to 311`` is accepted and read as
``resid 54-311``.

What is measured
    distance     mass-weighted COM–COM distance
    com          both centers of mass
    angle        smaller angle between the first principal axes (0–90 deg)
    dihedral     signed twist of those axes about the COM–COM vector
    geometry     distance, both COMs, angle, and dihedral in one pass
    interface    residue pairs within a cutoff, plus per-frame contact counts
    geometcluster  k-means on selected geometry features
    rmsdcluster    fit sel1, then cluster frames by RMSD of sel2

The first principal axis is the inertia eigenvector with the largest
eigenvalue (MDAnalysis ``principal_axes()[0]``, the same axis VMD
``measure inertia`` returns first). Its sign is flipped when needed so it
stays continuous with the previous frame. Dihedral sign is therefore fixed
by the first analyzed frame. MDAnalysis forces a right-handed axis set, so
that sign can differ from a VMD run by one global flip.

Public API
    InterDomain(universe, command, sel1, sel2, ...)
    DomainDistance, DomainCenters, DomainAngle, DomainDihedral, DomainGeometry
    DomainInterface, GeometCluster, RmsdCluster, ReadGeometry
    HighDensityFrame(table)         model closest to the busiest COM/dihedral cell

Fit the universe before calling this module. That step lives in
``utils.align.Align`` (``ref="average"`` or ``ref="frame"``).

``InterDomain`` does not open files. Pass a Universe you already built:
an MD trajectory from ``LoadUniverse``, or an AF3 ensemble from ``LoadAf3``
(each model is one frame).

CLI
    python -m md.analysis.interDomain help
    python -m md.analysis.interDomain geometry \\
        -top top.pdb -traj traj.xtc \\
        -sel1 "resid 54 to 311" -sel2 "resid 437 to 623" -out geometry.dat

From another project
    from utils.parseFiles import LoadAf3, LoadUniverse
    from md.analysis.interDomain import InterDomain

    md = LoadUniverse("top.pdb", "traj.xtc")
    af3 = LoadAf3("./af3_job")          # 200 structures, one frame each
    table = InterDomain(af3, "geometry", sel1="resid 1 to 100", sel2="resid 200 to 300")
    pairs, perFrame = InterDomain(md, "interface", sel1="resid 1 to 100", sel2="resid 200 to 300", cutoff=5)
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

PathLike = Union[str, Path]
FeatureName = str

_RANGE = re.compile(r"(\d+)\s+to\s+(\d+)", re.IGNORECASE)
_INT_COLUMNS = {
    "frame",
    "resid1",
    "resid2",
    "n_frames",
    "n_atom_contacts",
    "n_residue_pairs",
    "n_res_sel1",
    "n_res_sel2",
    "cluster",
    "representative_frame",
    "center_frame",
}
_FEATURE_ALIASES = {
    "com": "com",
    "distance": "com",
    "distance_a": "com",
    "angle": "angle",
    "axis_angle": "angle",
    "axis_angle_deg": "angle",
    "dihedral": "dihedral",
    "dihedral_deg": "dihedral",
}

HELP = """
InterDomain (Python) — two-domain geometry with MDAnalysis

Commands:
  distance      COM–COM distance for each frame
  com           Center of mass of sel1 and sel2 for each frame
  angle         Angle between the first principal axes (0–90 deg)
  dihedral      Signed twist of those axes about the COM–COM vector
  geometry      distance, both COMs, angle, and dihedral in one pass
  interface     Residue pairs within a cutoff (default 5 A)
  geometcluster Group frames by selected geometry features, write PDBs
  rmsdcluster   Fit sel1, cluster frames by RMSD of sel2, write PDBs
  help          Show this message

Common options:
  -top <file>       topology (PDB, GRO, TPR, ...)
  -traj <file>      trajectory (XTC, DCD, TRR, ...); optional for one structure
  -sel1 <text>      domain 1 (MDAnalysis selection; "resid 1 to 10" is ok)
  -sel2 <text>      domain 2
  -out <file>       output table (each command has its own default name)
  -first <frame>    first frame, inclusive (default: 0)
  -last <frame|end> last frame, inclusive (default: end)
  -stride <n>       use every n-th frame (default: 1)

interface also accepts:
  -cutoff <A>       contact distance in Angstrom (default: 5.0)

geometcluster also accepts:
  -features <list>  com, angle, dihedral (default: com,dihedral)
                    com is the COM–COM distance. dihedral is stored as
                    sin and cos so -180 and 180 stay neighbors.
  -ncluster <k>     number of groups (default: 3)
  -outdir <dir>     output directory (default: geomet_clusters)
  -data <file>      existing geometry table; if omitted, geometry is calculated
  -maxiter <n>      k-means iterations (default: 50)
  -nopdb            do not write one PDB per member frame

rmsdcluster also accepts one of:
  -ncluster <k>     cut the tree into k groups
  -cutoff <A>       stop when the average RMSD of the next merge exceeds this
  -outdir <dir>     output directory (default: rmsd_clusters)
  -nopdb            do not write member PDBs

Selections are fixed atom sets (they are not re-evaluated each frame).
Add "and not name H*" to ignore hydrogens.
Output tables: lines starting with # are metadata. pandas can read them with
  pandas.read_csv(path, sep=r"\\s+", comment="#")

Examples:
  python -m md.analysis.interDomain distance \\
      -top top.pdb -traj traj.xtc -sel1 "resid 54 to 311" -sel2 "resid 437 to 623"
  python -m md.analysis.interDomain geometry \\
      -top top.pdb -traj traj.xtc -sel1 "protein and name CA and resid 1 to 100" \\
      -sel2 "protein and name CA and resid 200 to 300" -out geometry.dat
  python -m md.analysis.interDomain interface \\
      -top top.pdb -traj traj.xtc -sel1 "resid 1 to 100" -sel2 "resid 200 to 300" -cutoff 5
  python -m md.analysis.interDomain geometcluster \\
      -top top.pdb -traj traj.xtc -sel1 "resid 1 to 100" -sel2 "resid 200 to 300" \\
      -features "com,angle" -ncluster 4
  python -m md.analysis.interDomain rmsdcluster \\
      -top top.pdb -traj traj.xtc -sel1 "resid 1 to 100" -sel2 "resid 200 to 300" \\
      -ncluster 5 -outdir rmsd_clusters

From Python, pass a Universe you already have (MD trajectory or AF3 ensemble).
Nothing is read from disk unless you set outPath or outDir:

  from utils.parseFiles import LoadAf3, LoadUniverse
  from md.analysis.interDomain import InterDomain

  ensemble = LoadAf3("./af3_job")     # one frame per structure
  md = LoadUniverse("top.pdb", "traj.xtc")
  table = InterDomain(ensemble, "geometry", sel1="resid 1 to 100", sel2="resid 200 to 300")
  pairs, perFrame = InterDomain(md, "interface", sel1="resid 1 to 100", sel2="resid 200 to 300")
"""


def _requireMda():
    try:
        import MDAnalysis as mda
        from MDAnalysis.analysis.align import rotation_matrix
        from MDAnalysis.lib.distances import capped_distance
    except ImportError as exc:
        raise SystemExit(
            "MDAnalysis is required. Activate myScriptsEnv, e.g.\n"
            "  conda activate myScriptsEnv"
        ) from exc
    return mda, rotation_matrix, capped_distance


def _selectionText(text: str) -> str:
    """Turn a VMD ``resid a to b`` range into an MDAnalysis ``resid a-b`` range."""
    return _RANGE.sub(r"\1-\2", text)


def FrameIndices(nFrames: int, first: int = 0, last: Union[int, str] = "end", stride: int = 1) -> List[int]:
    """Inclusive frame list. ``last`` may be ``"end"``."""
    if nFrames < 1:
        raise ValueError("trajectory has no frames")
    if last == "end" or last is None or last == "":
        lastFrame = nFrames - 1
    else:
        lastFrame = int(last)
    firstFrame = int(first)
    step = int(stride)
    if firstFrame < 0 or lastFrame >= nFrames or firstFrame > lastFrame or step < 1:
        raise ValueError(
            f"bad range first={firstFrame} last={lastFrame} stride={step} (nFrames={nFrames})"
        )
    return list(range(firstFrame, lastFrame + 1, step))


def _selectPair(universe, sel1: str, sel2: str, minAtoms: int):
    text1 = _selectionText(sel1)
    text2 = _selectionText(sel2)
    ag1 = universe.select_atoms(text1)
    ag2 = universe.select_atoms(text2)
    if ag1.n_atoms < minAtoms or ag2.n_atoms < minAtoms:
        raise ValueError(
            f"selection too small (sel1={ag1.n_atoms} atoms, sel2={ag2.n_atoms} atoms, need >= {minAtoms})"
        )
    overlap = len(set(ag1.ix.tolist()) & set(ag2.ix.tolist()))
    if overlap:
        print(f"InterDomain: warning: sel1 and sel2 share {overlap} atoms")
    return ag1, ag2


def _progress(step: int, total: int, frame: int) -> None:
    if step == 1 or step == total or step % 100 == 0:
        print(f"InterDomain: frame {frame} ({step}/{total})")


def _unit(vector: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    if norm < 1e-8:
        raise ValueError("principal axis is undefined; the selection may be too small or linear")
    return np.asarray(vector, dtype=float) / norm


def FirstPrincipalAxis(atomGroup) -> np.ndarray:
    """Unit vector of the largest-eigenvalue principal axis."""
    if atomGroup.n_atoms < 3:
        raise ValueError(f"a principal axis needs at least 3 atoms (got {atomGroup.n_atoms})")
    return _unit(atomGroup.principal_axes()[0])


def ContinuousAxis(axis: np.ndarray, previous: Optional[np.ndarray]) -> np.ndarray:
    """Flip ``axis`` so it points the same way as ``previous``."""
    if previous is not None and float(np.dot(axis, previous)) < 0.0:
        axis = -axis
    return axis


def AxisAngle(axis1: np.ndarray, axis2: np.ndarray) -> float:
    """Smaller angle between two axes, in degrees, in [0, 90]."""
    cosine = min(1.0, abs(float(np.dot(axis1, axis2))))
    return float(np.degrees(np.arccos(cosine)))


def AxisDihedral(axis1: np.ndarray, axis2: np.ndarray, com1: np.ndarray, com2: np.ndarray) -> float:
    """Signed twist of the two axes about the COM–COM vector, in degrees.

    Returns NaN when a center coincides or an axis is parallel to that vector.
    """
    hinge = np.asarray(com2, dtype=float) - np.asarray(com1, dtype=float)
    h2 = float(np.dot(hinge, hinge))
    if h2 < 1e-8:
        return float("nan")
    proj1 = axis1 - hinge * (float(np.dot(axis1, hinge)) / h2)
    proj2 = axis2 - hinge * (float(np.dot(axis2, hinge)) / h2)
    n1sq = float(np.dot(proj1, proj1))
    n2sq = float(np.dot(proj2, proj2))
    if n1sq < 1e-10 or n2sq < 1e-10:
        return float("nan")
    n1 = proj1 / np.sqrt(n1sq)
    n2 = proj2 / np.sqrt(n2sq)
    sign = 1.0 if float(np.dot(np.cross(n1, n2), hinge)) >= 0.0 else -1.0
    cosine = float(np.clip(np.dot(n1, n2), -1.0, 1.0))
    return float(sign * np.degrees(np.arccos(cosine)))


def _centers(ag1, ag2) -> Tuple[np.ndarray, np.ndarray, float]:
    com1 = np.asarray(ag1.center_of_mass(), dtype=float)
    com2 = np.asarray(ag2.center_of_mass(), dtype=float)
    return com1, com2, float(np.linalg.norm(com2 - com1))


def _axes(ag1, ag2, prev1: Optional[np.ndarray], prev2: Optional[np.ndarray]):
    axis1 = ContinuousAxis(FirstPrincipalAxis(ag1), prev1)
    axis2 = ContinuousAxis(FirstPrincipalAxis(ag2), prev2)
    return axis1, axis2


def _meta(sel1: str, sel2: str, nFrames: int, frames: Sequence[int], extra: Optional[List[Tuple[str, object]]] = None):
    items: List[Tuple[str, object]] = [
        ("sel1", sel1),
        ("sel2", sel2),
        ("frames", nFrames),
        ("frames_analyzed", len(frames)),
        ("first", frames[0]),
        ("last", frames[-1]),
        ("stride", frames[1] - frames[0] if len(frames) > 1 else 1),
    ]
    if extra:
        items.extend(extra)
    return items


def _field(value) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "nan" if isinstance(value, float) else "-"
    text = str(value).replace(" ", "_").replace("\t", "_")
    return text if text else "-"


def _fmtCell(value, column: str) -> str:
    if column in _INT_COLUMNS:
        return _field(int(value))
    if isinstance(value, (float, np.floating)):
        if np.isnan(value):
            return "nan"
        return f"{float(value):.4f}"
    return _field(value)


def _writeTable(path: PathLike, title: str, meta: Sequence[Tuple[str, object]], columns: Sequence[str], records: Sequence[dict]) -> Path:
    outPath = Path(path)
    outPath.parent.mkdir(parents=True, exist_ok=True)
    with outPath.open("w") as handle:
        handle.write(f"# {title}\n")
        for key, value in meta:
            handle.write(f"# {key}: {value}\n")
        handle.write("# pandas: read_csv(path, sep=r'\\s+', comment='#')\n")
        handle.write(" ".join(columns) + "\n")
        for record in records:
            handle.write(" ".join(_fmtCell(record[col], col) for col in columns) + "\n")
    print(f"InterDomain: wrote {outPath}")
    print("InterDomain: columns: " + " ".join(columns))
    return outPath


def _framesOf(universe, first, last, stride) -> List[int]:
    return FrameIndices(len(universe.trajectory), first, last, stride)


def DomainDistance(universe, sel1: str, sel2: str, first: int = 0, last: Union[int, str] = "end", stride: int = 1, outPath: Optional[PathLike] = None) -> pd.DataFrame:
    """Mass-weighted COM–COM distance for each selected frame."""
    ag1, ag2 = _selectPair(universe, sel1, sel2, 1)
    frames = _framesOf(universe, first, last, stride)
    records = []
    for step, frame in enumerate(frames, start=1):
        _progress(step, len(frames), frame)
        universe.trajectory[frame]
        _, _, dist = _centers(ag1, ag2)
        records.append({"frame": frame, "distance_A": dist})
    table = pd.DataFrame.from_records(records)
    if outPath is not None:
        _writeTable(
            outPath,
            "InterDomain distance",
            _meta(sel1, sel2, len(universe.trajectory), frames, [("units", "Angstrom")]),
            ["frame", "distance_A"],
            records,
        )
    return table


def DomainCenters(universe, sel1: str, sel2: str, first: int = 0, last: Union[int, str] = "end", stride: int = 1, outPath: Optional[PathLike] = None) -> pd.DataFrame:
    """Mass-weighted center of mass of each domain."""
    ag1, ag2 = _selectPair(universe, sel1, sel2, 1)
    frames = _framesOf(universe, first, last, stride)
    records = []
    for step, frame in enumerate(frames, start=1):
        _progress(step, len(frames), frame)
        universe.trajectory[frame]
        com1, com2, _ = _centers(ag1, ag2)
        records.append({
            "frame": frame,
            "com1_x": com1[0], "com1_y": com1[1], "com1_z": com1[2],
            "com2_x": com2[0], "com2_y": com2[1], "com2_z": com2[2],
        })
    columns = ["frame", "com1_x", "com1_y", "com1_z", "com2_x", "com2_y", "com2_z"]
    table = pd.DataFrame.from_records(records, columns=columns)
    if outPath is not None:
        _writeTable(
            outPath,
            "InterDomain COM",
            _meta(sel1, sel2, len(universe.trajectory), frames, [("units", "Angstrom")]),
            columns,
            records,
        )
    return table


def _geometryRows(universe, ag1, ag2, frames: Sequence[int], withAxes: bool, axisReference: str = "previous"):
    """``axisReference`` is ``previous`` for a trajectory, or ``first`` for independent models.

    A principal axis has no head or tail. ``previous`` follows the frame before
    this one, which is right for a continuous trajectory. ``first`` keeps every
    frame in the same direction as the first analyzed frame, which is right
    after an ensemble has been fit to one average structure.
    """
    if axisReference not in {"previous", "first"}:
        raise ValueError("axisReference must be 'previous' or 'first'")
    records = []
    prev1 = None
    prev2 = None
    for step, frame in enumerate(frames, start=1):
        _progress(step, len(frames), frame)
        universe.trajectory[frame]
        com1, com2, dist = _centers(ag1, ag2)
        row = {
            "frame": frame,
            "com1_x": com1[0], "com1_y": com1[1], "com1_z": com1[2],
            "com2_x": com2[0], "com2_y": com2[1], "com2_z": com2[2],
            "distance_A": dist,
        }
        if withAxes:
            axis1, axis2 = _axes(ag1, ag2, prev1, prev2)
            if axisReference == "previous" or prev1 is None:
                prev1, prev2 = axis1, axis2
            row["axis_angle_deg"] = AxisAngle(axis1, axis2)
            row["dihedral_deg"] = AxisDihedral(axis1, axis2, com1, com2)
            if np.isnan(row["dihedral_deg"]):
                print(f"InterDomain: frame {frame} has no dihedral")
        records.append(row)
    return records


def DomainAngle(universe, sel1: str, sel2: str, first: int = 0, last: Union[int, str] = "end", stride: int = 1, outPath: Optional[PathLike] = None, axisReference: str = "previous") -> pd.DataFrame:
    """Smaller angle between the first principal axes, in degrees."""
    ag1, ag2 = _selectPair(universe, sel1, sel2, 3)
    frames = _framesOf(universe, first, last, stride)
    records = _geometryRows(universe, ag1, ag2, frames, withAxes=True, axisReference=axisReference)
    angleRows = [{"frame": row["frame"], "axis_angle_deg": row["axis_angle_deg"]} for row in records]
    table = pd.DataFrame.from_records(angleRows)
    if outPath is not None:
        _writeTable(
            outPath,
            "InterDomain principal-axis angle",
            _meta(sel1, sel2, len(universe.trajectory), frames, [
                ("axis", "first principal axis, largest inertia eigenvalue"),
                ("angle", "smaller angle between axes, degrees, range 0-90"),
            ]),
            ["frame", "axis_angle_deg"],
            angleRows,
        )
    return table


def DomainDihedral(universe, sel1: str, sel2: str, first: int = 0, last: Union[int, str] = "end", stride: int = 1, outPath: Optional[PathLike] = None, axisReference: str = "previous") -> pd.DataFrame:
    """Signed twist of the first principal axes about the COM–COM vector."""
    ag1, ag2 = _selectPair(universe, sel1, sel2, 3)
    frames = _framesOf(universe, first, last, stride)
    records = _geometryRows(universe, ag1, ag2, frames, withAxes=True, axisReference=axisReference)
    dihedralRows = [{"frame": row["frame"], "dihedral_deg": row["dihedral_deg"]} for row in records]
    table = pd.DataFrame.from_records(dihedralRows)
    if outPath is not None:
        _writeTable(
            outPath,
            "InterDomain principal-axis dihedral",
            _meta(sel1, sel2, len(universe.trajectory), frames, [
                ("dihedral", "signed twist about the COM-COM vector, degrees, range -180 to 180"),
                ("note", "nan if an axis is parallel to the COM-COM vector"),
            ]),
            ["frame", "dihedral_deg"],
            dihedralRows,
        )
    return table


_GEOMETRY_COLUMNS = [
    "frame", "com1_x", "com1_y", "com1_z", "com2_x", "com2_y", "com2_z",
    "distance_A", "axis_angle_deg", "dihedral_deg",
]


def DomainGeometry(universe, sel1: str, sel2: str, first: int = 0, last: Union[int, str] = "end", stride: int = 1, outPath: Optional[PathLike] = None, axisReference: str = "previous") -> pd.DataFrame:
    """COM coordinates, COM–COM distance, axis angle, and dihedral for each frame.

    ``axisReference="first"`` keeps both principal axes pointing the same way
    as in the first frame. Use that for independent models. The default
    ``"previous"`` follows the preceding frame and is the right choice for a
    continuous trajectory.
    """
    ag1, ag2 = _selectPair(universe, sel1, sel2, 3)
    frames = _framesOf(universe, first, last, stride)
    records = _geometryRows(universe, ag1, ag2, frames, withAxes=True, axisReference=axisReference)
    table = pd.DataFrame.from_records(records, columns=_GEOMETRY_COLUMNS)
    if outPath is not None:
        _writeTable(
            outPath,
            "InterDomain geometry",
            _meta(sel1, sel2, len(universe.trajectory), frames, [
                ("units", "Angstrom"),
                ("axis_angle_deg", "smaller angle between first principal axes, 0-90"),
                ("dihedral_deg", "signed twist about COM-COM, -180 to 180"),
                ("axis_reference", axisReference),
            ]),
            _GEOMETRY_COLUMNS,
            records,
        )
    return table


def _residueKeys(atomGroup) -> List[Tuple[int, str, str, str]]:
    chains = atomGroup.chainIDs if hasattr(atomGroup, "chainIDs") else [""] * atomGroup.n_atoms
    segs = atomGroup.segids if hasattr(atomGroup, "segids") else [""] * atomGroup.n_atoms
    keys = []
    for resid, resname, chain, seg in zip(atomGroup.resids, atomGroup.resnames, chains, segs):
        keys.append((
            int(resid),
            "" if resname is None else str(resname),
            "" if chain is None else str(chain),
            "" if seg is None else str(seg),
        ))
    return keys


def _framesFile(outPath: Path) -> Path:
    if outPath.suffix == ".dat":
        return outPath.with_name(outPath.stem + "_frames.dat")
    return Path(str(outPath) + "_frames.dat")


def DomainInterface(universe, sel1: str, sel2: str, cutoff: float = 5.0, first: int = 0, last: Union[int, str] = "end", stride: int = 1, outPath: Optional[PathLike] = None):
    """Residue pairs with any atom–atom contact closer than ``cutoff`` angstroms.

    Returns ``(pairs, perFrame)``. ``pairs`` has occupancy across the analyzed
    frames and the minimum distance. ``perFrame`` counts atom contacts and
    residue pairs in each frame.
    """
    _, _, cappedDistance = _requireMda()
    if cutoff <= 0:
        raise ValueError("-cutoff must be a positive number (Angstrom)")
    ag1, ag2 = _selectPair(universe, sel1, sel2, 1)
    keys1 = _residueKeys(ag1)
    keys2 = _residueKeys(ag2)
    frames = _framesOf(universe, first, last, stride)
    tally: Dict[Tuple, List[float]] = {}
    perFrame = []
    for step, frame in enumerate(frames, start=1):
        _progress(step, len(frames), frame)
        universe.trajectory[frame]
        pairs, dists = cappedDistance(
            ag1.positions, ag2.positions, max_cutoff=float(cutoff), return_distances=True,
        )
        seen: Dict[Tuple, float] = {}
        res1on = set()
        res2on = set()
        for (i, j), dist in zip(pairs, dists):
            key = keys1[int(i)] + keys2[int(j)]
            dist = float(dist)
            if key not in seen or dist < seen[key]:
                seen[key] = dist
            res1on.add(keys1[int(i)])
            res2on.add(keys2[int(j)])
        for key, dist in seen.items():
            if key not in tally:
                tally[key] = [1.0, dist]
            else:
                tally[key][0] += 1.0
                if dist < tally[key][1]:
                    tally[key][1] = dist
        perFrame.append({
            "frame": frame,
            "n_atom_contacts": int(len(pairs)),
            "n_residue_pairs": len(seen),
            "n_res_sel1": len(res1on),
            "n_res_sel2": len(res2on),
        })
    nAnalyzed = len(frames)
    pairRows = []
    for key, (count, mind) in tally.items():
        pairRows.append({
            "resid1": key[0], "resname1": key[1], "chain1": key[2], "segname1": key[3],
            "resid2": key[4], "resname2": key[5], "chain2": key[6], "segname2": key[7],
            "n_frames": int(count),
            "occupancy": count / float(nAnalyzed),
            "min_distance_A": mind,
            "_key": "|".join(str(part) for part in key),
        })
    pairRows.sort(key=lambda row: (-row["n_frames"], row["_key"]))
    pairColumns = [
        "resid1", "resname1", "chain1", "segname1",
        "resid2", "resname2", "chain2", "segname2",
        "n_frames", "occupancy", "min_distance_A",
    ]
    pairsTable = pd.DataFrame.from_records(
        [{col: row[col] for col in pairColumns} for row in pairRows],
        columns=pairColumns,
    )
    frameColumns = ["frame", "n_atom_contacts", "n_residue_pairs", "n_res_sel1", "n_res_sel2"]
    frameTable = pd.DataFrame.from_records(perFrame, columns=frameColumns)
    if outPath is not None:
        meta = _meta(sel1, sel2, len(universe.trajectory), frames, [
            ("cutoff_A", cutoff),
            ("occupancy", "n_frames / frames_analyzed"),
            ("contact", "at least one atom pair within the cutoff"),
        ])
        _writeTable(outPath, "InterDomain interface residue pairs", meta, pairColumns, pairRows)
        _writeTable(_framesFile(Path(outPath)), "InterDomain interface per frame", meta, frameColumns, perFrame)
    return pairsTable, frameTable


def ReadGeometry(path: PathLike) -> pd.DataFrame:
    """Read a geometry table written by this module or by interDomain.tcl.

    Rows with a missing angle or dihedral are dropped. Those frames cannot
    be placed in geometry clustering.
    """
    table = pd.read_csv(path, sep=r"\s+", comment="#")
    needed = ["frame", "distance_A", "axis_angle_deg", "dihedral_deg"]
    missing = [name for name in needed if name not in table.columns]
    if missing:
        raise ValueError(f"{path} needs columns {', '.join(needed)}")
    numeric = table[needed].apply(pd.to_numeric, errors="coerce")
    usable = numeric.dropna(subset=["axis_angle_deg", "dihedral_deg"])
    if usable.empty:
        raise ValueError(f"no usable rows in {path}")
    return usable.reset_index(drop=True)


def _parseFeatures(text: str) -> List[FeatureName]:
    names: List[FeatureName] = []
    for tok in text.replace(",", " ").split():
        key = _FEATURE_ALIASES.get(tok.lower())
        if key is None:
            raise ValueError(f"unknown feature '{tok}'. Use com, angle, dihedral")
        if key not in names:
            names.append(key)
    if not names:
        raise ValueError("-features needs at least one of: com, angle, dihedral")
    return names


def _featureMatrix(table: pd.DataFrame, featureNames: Sequence[FeatureName]) -> np.ndarray:
    columns = []
    for name in featureNames:
        if name == "com":
            columns.append(table["distance_A"].to_numpy(dtype=float))
        elif name == "angle":
            columns.append(table["axis_angle_deg"].to_numpy(dtype=float))
        else:
            theta = np.deg2rad(table["dihedral_deg"].to_numpy(dtype=float))
            columns.append(np.sin(theta))
            columns.append(np.cos(theta))
    packed = np.column_stack(columns)
    mean = packed.mean(axis=0)
    scale = np.sqrt(((packed - mean) ** 2).mean(axis=0))
    scale = np.where(scale < 1e-8, 1.0, scale)
    return (packed - mean) / scale


def _kmeans(features: np.ndarray, k: int, maxIter: int) -> np.ndarray:
    """Deterministic k-means. The first center is row 0, then the farthest points."""
    n = features.shape[0]
    centers = np.zeros((k, features.shape[1]), dtype=float)
    centers[0] = features[0]
    for c in range(1, k):
        nearest = np.full(n, np.inf)
        for center in centers[:c]:
            nearest = np.minimum(nearest, np.sum((features - center) ** 2, axis=1))
        centers[c] = features[int(np.argmax(nearest))]
    labels = np.zeros(n, dtype=int)
    for iteration in range(maxIter):
        distances = np.sum((features[:, None, :] - centers[None, :, :]) ** 2, axis=2)
        newLabels = np.argmin(distances, axis=1).astype(int)
        changed = not np.array_equal(newLabels, labels)
        labels = newLabels
        for c in range(k):
            members = features[labels == c]
            if len(members) == 0:
                far = int(np.argmax(np.sum((features - centers[0]) ** 2, axis=1)))
                centers[c] = features[far]
                changed = True
            else:
                centers[c] = members.mean(axis=0)
        if iteration > 0 and not changed:
            break
    return labels


def _circularMeanDeg(values: np.ndarray) -> float:
    theta = np.deg2rad(np.asarray(values, dtype=float))
    return float(np.degrees(np.arctan2(np.sin(theta).sum(), np.cos(theta).sum())))


def _rankLabels(labels: np.ndarray) -> np.ndarray:
    """Renumber groups 1..k by decreasing size. Ties keep the smaller raw label."""
    rawIds = sorted(set(int(label) for label in labels), key=lambda label: (-int(np.sum(labels == label)), label))
    remap = {old: new for new, old in enumerate(rawIds, start=1)}
    return np.asarray([remap[int(label)] for label in labels], dtype=int)


def _clearClusterDirs(outDir: Path) -> None:
    outDir.mkdir(parents=True, exist_ok=True)
    for path in outDir.glob("cluster*"):
        if path.is_dir() and re.fullmatch(r"cluster[0-9]+", path.name):
            shutil.rmtree(path)


def _writeMemberPdbs(universe, frames: Iterable[int], folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    for frame in frames:
        universe.trajectory[int(frame)]
        universe.atoms.write(folder / f"frame_{int(frame)}.pdb")


def GeometCluster(
    geometry: Union[pd.DataFrame, PathLike],
    features: str = "com,dihedral",
    nCluster: int = 3,
    maxIter: int = 50,
    universe=None,
    outDir: Optional[PathLike] = None,
    writePdbs: bool = True,
):
    """k-means on z-scored geometry features.

    ``geometry`` is a table from :func:`DomainGeometry` or :func:`ReadGeometry`,
    or a path to one. ``com`` uses the COM distance, ``angle`` the axis angle,
    and ``dihedral`` the sine and cosine of the twist. Returns
    ``(summary, membership)``.
    """
    if nCluster < 2:
        raise ValueError("-ncluster must be an integer >= 2")
    if maxIter < 1:
        raise ValueError("-maxiter must be a positive integer")
    featureNames = _parseFeatures(features)
    table = ReadGeometry(geometry) if not isinstance(geometry, pd.DataFrame) else geometry.copy()
    table = table.dropna(subset=["axis_angle_deg", "dihedral_deg"]).reset_index(drop=True)
    if len(table) < nCluster:
        raise ValueError(f"{len(table)} frames are fewer than -ncluster {nCluster}")
    print(f"InterDomain: geometcluster features = {', '.join(featureNames)}")
    packed = _featureMatrix(table, featureNames)
    raw = _kmeans(packed, nCluster, maxIter)
    labels = _rankLabels(raw)
    summaryRows = []
    memberRows = []
    groups: Dict[int, List[int]] = {}
    for index, label in enumerate(labels):
        groups.setdefault(int(label), []).append(index)
    for clusterId in sorted(groups):
        idxs = groups[clusterId]
        block = packed[idxs]
        centroid = block.mean(axis=0)
        distances = np.sum((block - centroid) ** 2, axis=1)
        bestLocal = int(np.argmin(distances))
        subset = table.iloc[idxs]
        rep = int(subset.iloc[bestLocal]["frame"])
        summaryRows.append({
            "cluster": clusterId,
            "n_frames": len(idxs),
            "mean_distance_A": float(subset["distance_A"].mean()),
            "mean_angle_deg": float(subset["axis_angle_deg"].mean()),
            "mean_dihedral_deg": _circularMeanDeg(subset["dihedral_deg"].to_numpy()),
            "representative_frame": rep,
        })
        order = np.argsort(subset["frame"].to_numpy())
        for local in order:
            row = subset.iloc[int(local)]
            memberRows.append({
                "frame": int(row["frame"]),
                "cluster": clusterId,
                "distance_A": float(row["distance_A"]),
                "axis_angle_deg": float(row["axis_angle_deg"]),
                "dihedral_deg": float(row["dihedral_deg"]),
            })
        print(f"InterDomain: cluster{clusterId} has {len(idxs)} frames, representative frame {rep}")
    summaryCols = [
        "cluster", "n_frames", "mean_distance_A", "mean_angle_deg",
        "mean_dihedral_deg", "representative_frame",
    ]
    memberCols = ["frame", "cluster", "distance_A", "axis_angle_deg", "dihedral_deg"]
    summary = pd.DataFrame.from_records(summaryRows, columns=summaryCols)
    membership = pd.DataFrame.from_records(memberRows, columns=memberCols)
    if outDir is not None:
        folder = Path(outDir)
        _clearClusterDirs(folder)
        meta = [
            ("method", "k-means on z-scored selected geometry features"),
            ("features", ",".join(featureNames)),
            ("ncluster", nCluster),
            ("nframes", len(table)),
            ("outdir", folder),
        ]
        _writeTable(folder / "summary.dat", "InterDomain geometry clusters", meta, summaryCols, summaryRows)
        _writeTable(
            folder / "frames.dat",
            "InterDomain geometry cluster membership",
            [("ncluster", nCluster), ("features", ",".join(featureNames))],
            memberCols,
            memberRows,
        )
        if writePdbs:
            if universe is None:
                print("InterDomain: no universe given; skipped member PDBs")
            else:
                for clusterId, idxs in groups.items():
                    frames = [int(table.iloc[i]["frame"]) for i in idxs]
                    _writeMemberPdbs(universe, sorted(frames), folder / f"cluster{clusterId}")
                print(f"InterDomain: wrote PDBs under {folder}/cluster1 .. cluster{nCluster}")
    return summary, membership


def _fitTransform(mobilePositions: np.ndarray, reference: np.ndarray):
    """Rotation and centers that fit ``mobilePositions`` onto ``reference``."""
    _, rotationMatrix, _ = _requireMda()
    mobile = np.asarray(mobilePositions, dtype=np.float64)
    ref = np.asarray(reference, dtype=np.float64)
    mobileCenter = mobile.mean(axis=0)
    refCenter = ref.mean(axis=0)
    rotation, _ = rotationMatrix(mobile - mobileCenter, ref - refCenter)
    return rotation, mobileCenter, refCenter


def _fitSel2(sel1Positions: np.ndarray, reference: np.ndarray, sel2Positions: np.ndarray) -> np.ndarray:
    """Move sel2 by the rotation that fits sel1 onto ``reference``."""
    rotation, mobileCenter, refCenter = _fitTransform(sel1Positions, reference)
    coords = np.asarray(sel2Positions, dtype=np.float64)
    return (coords - mobileCenter) @ rotation.T + refCenter


def HighDensityFrame(
    table: pd.DataFrame,
    x: str = "distance_A",
    y: str = "dihedral_deg",
    xBins: int = 8,
    yBins: int = 8,
) -> dict:
    """Frame closest to the mean of the most populated grid cell.

    ``y`` is treated as a circular angle in degrees. The circle is rotated so
    the largest empty gap lies on the branch cut, then the values are binned.
    """
    if xBins < 1 or yBins < 1:
        raise ValueError("bin counts must be positive")
    if x not in table.columns or y not in table.columns:
        raise ValueError(f"table needs columns {x} and {y}")
    work = table.dropna(subset=[x, y]).reset_index(drop=True)
    if work.empty:
        raise ValueError("no rows to bin")
    xs = work[x].to_numpy(dtype=float)
    ys = work[y].to_numpy(dtype=float)
    order = np.sort(np.mod(ys + 180.0, 360.0))
    gaps = np.diff(order, append=order[0] + 360.0)
    cut = float(order[int(np.argmax(gaps))] + gaps.max() / 2.0)
    shifted = np.mod(ys - cut + 180.0, 360.0) - 180.0
    counts, xEdges, yEdges = np.histogram2d(xs, shifted, bins=[int(xBins), int(yBins)])
    flat = int(np.argmax(counts))
    ix, iy = np.unravel_index(flat, counts.shape)
    xLo, xHi = float(xEdges[ix]), float(xEdges[ix + 1])
    yLo, yHi = float(yEdges[iy]), float(yEdges[iy + 1])
    xIn = (xs >= xLo) & (xs <= xHi if ix == len(xEdges) - 2 else xs < xHi)
    yIn = (shifted >= yLo) & (shifted <= yHi if iy == len(yEdges) - 2 else shifted < yHi)
    members = np.flatnonzero(xIn & yIn)
    if len(members) == 0:
        raise ValueError("the densest grid cell is empty")
    meanX = float(xs[members].mean())
    meanShift = float(shifted[members].mean())
    dx = (xs[members] - meanX) / max(xHi - xLo, 1e-8)
    dy = (shifted[members] - meanShift) / max(yHi - yLo, 1e-8)
    bestLocal = int(np.argmin(dx * dx + dy * dy))
    best = int(members[bestLocal])
    row = work.iloc[best]
    return {
        "frame": int(row["frame"]),
        "x": float(row[x]),
        "y": float(row[y]),
        "nInCell": int(len(members)),
        "cellCount": int(counts[ix, iy]),
        "xBin": (xLo, xHi),
        "yShiftBin": (yLo, yHi),
        "shiftCut": cut,
        "counts": counts,
        "xEdges": xEdges,
        "yEdges": yEdges,
        "shifted": shifted,
    }


def _pairwiseRmsd(poses: np.ndarray) -> np.ndarray:
    n = poses.shape[0]
    matrix = np.zeros((n, n), dtype=float)
    for i in range(n):
        diff = poses[i + 1:] - poses[i]
        if len(diff):
            matrix[i, i + 1:] = np.sqrt(np.mean(np.sum(diff * diff, axis=2), axis=1))
        if i == 0 or (i + 1) % 25 == 0 or i == n - 1:
            print(f"InterDomain: RMSD row {i + 1}/{n}")
    matrix += matrix.T
    return matrix


def _averageLinkage(matrix: np.ndarray, nCluster: Optional[int], cutoff: Optional[float]) -> List[List[int]]:
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    condensed = squareform(matrix, checks=False)
    if condensed.size == 0:
        return [[0]]
    tree = linkage(condensed, method="average")
    if nCluster is not None:
        flat = fcluster(tree, t=nCluster, criterion="maxclust")
    else:
        flat = fcluster(tree, t=float(cutoff), criterion="distance")
    groups: Dict[int, List[int]] = {}
    for index, label in enumerate(flat):
        groups.setdefault(int(label), []).append(index)
    return list(groups.values())


def _writeRmsdMatrix(path: Path, frames: Sequence[int], matrix: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("# RMSD of sel2 after fitting sel1\n")
        handle.write("# rows and columns follow frame_order\n")
        handle.write("# frame_order: " + " ".join(str(frame) for frame in frames) + "\n")
        handle.write("# pandas: read_csv(path, sep=r'\\s+', comment='#', index_col=0)\n")
        handle.write("frame " + " ".join(str(frame) for frame in frames) + "\n")
        for i, frame in enumerate(frames):
            values = " ".join(f"{matrix[i, j]:.4f}" for j in range(len(frames)))
            handle.write(f"{frame} {values}\n")
    print(f"InterDomain: wrote {path} ({len(frames)} x {len(frames)})")


def RmsdCluster(
    universe,
    sel1: str,
    sel2: str,
    nCluster: Optional[int] = None,
    cutoff: Optional[float] = None,
    first: int = 0,
    last: Union[int, str] = "end",
    stride: int = 1,
    outDir: Optional[PathLike] = None,
    writePdbs: bool = True,
):
    """Fit domain 1, then average-linkage clustering on the RMSD of domain 2.

    Give ``nCluster`` or ``cutoff``, not both. Returns ``(summary, membership, matrix)``.
    The matrix rows follow the analyzed frame order.
    """
    if (nCluster is None) == (cutoff is None):
        raise ValueError("set -ncluster or -cutoff, not both")
    if nCluster is not None and nCluster < 2:
        raise ValueError("-ncluster must be an integer >= 2")
    if cutoff is not None and cutoff <= 0:
        raise ValueError("-cutoff must be a positive RMSD in Angstrom")
    ag1, ag2 = _selectPair(universe, sel1, sel2, 3)
    frames = _framesOf(universe, first, last, stride)
    if len(frames) < 2:
        raise ValueError("rmsdcluster needs at least 2 frames")
    universe.trajectory[frames[0]]
    reference = ag1.positions.copy()
    nRef = ag1.n_atoms
    nMobile = ag2.n_atoms
    poses = np.zeros((len(frames), nMobile, 3), dtype=float)
    print(f"InterDomain: fitting sel1 and recording sel2 for {len(frames)} frames")
    for step, frame in enumerate(frames, start=1):
        _progress(step, len(frames), frame)
        universe.trajectory[frame]
        if ag1.n_atoms != nRef or ag2.n_atoms != nMobile:
            raise ValueError(f"selection atom count changed at frame {frame}")
        poses[step - 1] = _fitSel2(ag1.positions, reference, ag2.positions)
    print(f"InterDomain: pairwise RMSD of sel2 for {len(frames)} frames")
    matrix = _pairwiseRmsd(poses)
    rawGroups = _averageLinkage(matrix, nCluster, cutoff)
    ranked = sorted(rawGroups, key=lambda members: (-len(members), members[0]))
    print(f"InterDomain: hierarchical clustering produced {len(ranked)} clusters")
    summaryRows = []
    memberRows = []
    for clusterId, members in enumerate(ranked, start=1):
        memberArr = np.asarray(members, dtype=int)
        meanToAll = matrix[np.ix_(memberArr, memberArr)].mean(axis=1)
        centerLocal = int(np.argmin(meanToAll))
        center = int(memberArr[centerLocal])
        centerFrame = int(frames[center])
        summaryRows.append({
            "cluster": clusterId,
            "n_frames": len(members),
            "center_frame": centerFrame,
            "mean_rmsd_to_center_A": float(meanToAll[centerLocal]),
        })
        for member in sorted(members):
            memberRows.append({
                "frame": int(frames[member]),
                "cluster": clusterId,
                "rmsd_to_center_A": float(matrix[member, center]),
            })
        print(f"InterDomain: cluster{clusterId} has {len(members)} frames, center frame {centerFrame}")
    summaryCols = ["cluster", "n_frames", "center_frame", "mean_rmsd_to_center_A"]
    memberCols = ["frame", "cluster", "rmsd_to_center_A"]
    summary = pd.DataFrame.from_records(summaryRows, columns=summaryCols)
    membership = pd.DataFrame.from_records(memberRows, columns=memberCols)
    frameIndex = pd.Index(frames, name="frame")
    matrixTable = pd.DataFrame(matrix, index=frameIndex, columns=frames)
    if outDir is not None:
        folder = Path(outDir)
        _clearClusterDirs(folder)
        matrixPath = folder / "rmsd_matrix.dat"
        _writeRmsdMatrix(matrixPath, frames, matrix)
        _writeTable(
            folder / "summary.dat",
            "InterDomain RMSD clusters",
            [
                ("method", "fit sel1, average-linkage hierarchical clustering on the sel2 RMSD matrix"),
                ("sel1", sel1),
                ("sel2", sel2),
                ("reference_frame", frames[0]),
                ("ncluster", "" if nCluster is None else nCluster),
                ("cutoff_A", "" if cutoff is None else cutoff),
                ("frames_analyzed", len(frames)),
                ("matrix", matrixPath),
                ("outdir", folder),
            ],
            summaryCols,
            summaryRows,
        )
        _writeTable(
            folder / "frames.dat",
            "InterDomain RMSD cluster membership",
            [("ncluster", "" if nCluster is None else nCluster), ("cutoff_A", "" if cutoff is None else cutoff)],
            memberCols,
            memberRows,
        )
        if writePdbs:
            for clusterId, members in enumerate(ranked, start=1):
                _writeMemberPdbs(universe, [frames[i] for i in sorted(members)], folder / f"cluster{clusterId}")
            print(f"InterDomain: wrote PDBs under {folder}/cluster1 .. cluster{len(ranked)}")
    return summary, membership, matrixTable


def InterDomain(
    universe,
    command: str = "geometry",
    sel1: Optional[str] = None,
    sel2: Optional[str] = None,
    first: Union[int, str] = 0,
    last: Union[int, str] = "end",
    stride: int = 1,
    cutoff: float = 5.0,
    features: str = "com,dihedral",
    nCluster: Optional[int] = None,
    maxIter: int = 50,
    outPath: Optional[PathLike] = None,
    outDir: Optional[PathLike] = None,
    data: Optional[Union[pd.DataFrame, PathLike]] = None,
    writePdbs: bool = False,
    geometryPath: Optional[PathLike] = None,
):
    """Run one InterDomain command on an existing MDAnalysis Universe.

    ``universe`` may come from a simulation (``LoadUniverse``) or from a
    structural ensemble already stored as trajectory frames (``LoadAf3``,
    ``LoadPdbs``). Frames are the models. No topology or trajectory is opened
    here. Files are written only when ``outPath``, ``outDir``, or
    ``geometryPath`` is set. Member PDBs are written only when ``writePdbs``
    is true and ``outDir`` is set.

    ``command`` is distance, com, angle, dihedral, geometry, interface,
    geometcluster, or rmsdcluster.
    """
    name = str(command).lower()
    if name in {"help", "-h", "--help"}:
        print(HELP)
        return None
    if name == "cluster":
        raise ValueError("'cluster' was renamed to 'geometcluster'")
    needsSelection = name in {
        "distance", "com", "angle", "dihedral", "geometry", "interface", "rmsdcluster",
    } or (name == "geometcluster" and data is None)
    if needsSelection and (not sel1 or not sel2):
        raise ValueError("-sel1 and -sel2 are required")
    if needsSelection and universe is None:
        raise ValueError("a Universe is required")

    if name == "distance":
        return DomainDistance(universe, sel1, sel2, first, last, stride, outPath)
    if name == "com":
        return DomainCenters(universe, sel1, sel2, first, last, stride, outPath)
    if name == "angle":
        return DomainAngle(universe, sel1, sel2, first, last, stride, outPath)
    if name == "dihedral":
        return DomainDihedral(universe, sel1, sel2, first, last, stride, outPath)
    if name == "geometry":
        return DomainGeometry(universe, sel1, sel2, first, last, stride, outPath)
    if name == "interface":
        return DomainInterface(universe, sel1, sel2, cutoff, first, last, stride, outPath)
    if name == "geometcluster":
        if data is None:
            geometry = DomainGeometry(universe, sel1, sel2, first, last, stride, geometryPath)
        else:
            geometry = data
        return GeometCluster(
            geometry,
            features=features,
            nCluster=3 if nCluster is None else nCluster,
            maxIter=maxIter,
            universe=universe,
            outDir=outDir,
            writePdbs=writePdbs,
        )
    if name == "rmsdcluster":
        return RmsdCluster(
            universe,
            sel1,
            sel2,
            nCluster=nCluster,
            cutoff=cutoff,
            first=first,
            last=last,
            stride=stride,
            outDir=outDir,
            writePdbs=writePdbs,
        )
    raise ValueError(f"unknown command '{command}'")


def _loadUniverse(top: str, traj: Optional[str]):
    from utils.parseFiles import LoadUniverse

    return LoadUniverse(top, traj)


def _defaultOut(command: str) -> str:
    return {
        "distance": "InterDomain_distance.dat",
        "com": "InterDomain_com.dat",
        "angle": "InterDomain_angle.dat",
        "dihedral": "InterDomain_dihedral.dat",
        "geometry": "InterDomain_geometry.dat",
        "interface": "InterDomain_interface.dat",
    }[command]


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(prog="interDomain", add_help=False)
    parser.add_argument("command", nargs="?", default="help")
    parser.add_argument("-top", default=None)
    parser.add_argument("-traj", default=None)
    parser.add_argument("-sel1", default=None)
    parser.add_argument("-sel2", default=None)
    parser.add_argument("-out", default=None)
    parser.add_argument("-first", default=0)
    parser.add_argument("-last", default="end")
    parser.add_argument("-stride", type=int, default=1)
    parser.add_argument("-cutoff", type=float, default=None)
    parser.add_argument("-ncluster", type=int, default=None)
    parser.add_argument("-outdir", default=None)
    parser.add_argument("-data", default=None)
    parser.add_argument("-maxiter", type=int, default=50)
    parser.add_argument("-features", default="com,dihedral")
    parser.add_argument("-nopdb", action="store_true")
    parser.add_argument("-h", "--help", action="store_true")
    args = parser.parse_args(argv)
    command = args.command
    if args.help or command in {"help", "-h", "--help"}:
        print(HELP)
        return 0
    if command == "cluster":
        print("InterDomain: 'cluster' was renamed to 'geometcluster'")
        print(HELP)
        return 1

    needsUniverse = command in {"distance", "com", "angle", "dihedral", "geometry", "interface", "rmsdcluster"}
    if command == "geometcluster" and not args.data:
        needsUniverse = True
    if needsUniverse and not args.top:
        print("InterDomain: -top is required", file=sys.stderr)
        print(HELP)
        return 1
    if command not in {"geometcluster"} and command != "rmsdcluster":
        if command in {"distance", "com", "angle", "dihedral", "geometry", "interface"} and (not args.sel1 or not args.sel2):
            print("InterDomain: -sel1 and -sel2 are required", file=sys.stderr)
            return 1
    if command in {"rmsdcluster", "geometcluster"} and not args.data and (not args.sel1 or not args.sel2):
        print("InterDomain: -sel1 and -sel2 are required", file=sys.stderr)
        return 1

    universe = _loadUniverse(args.top, args.traj) if args.top else None
    if command in {"geometcluster", "rmsdcluster"}:
        outDir = args.outdir or ("geomet_clusters" if command == "geometcluster" else "rmsd_clusters")
        outPath = None
    elif command in {"distance", "com", "angle", "dihedral", "geometry", "interface"}:
        outDir = None
        outPath = args.out or _defaultOut(command)
    else:
        outDir = None
        outPath = None
    try:
        InterDomain(
            universe,
            command,
            sel1=args.sel1,
            sel2=args.sel2,
            first=args.first,
            last=args.last,
            stride=args.stride,
            cutoff=5.0 if command == "interface" and args.cutoff is None else args.cutoff,
            features=args.features,
            nCluster=args.ncluster,
            maxIter=args.maxiter,
            outPath=outPath,
            outDir=outDir,
            data=args.data,
            writePdbs=not args.nopdb,
            geometryPath=None if args.data else "InterDomain_geometry.dat",
        )
    except (ValueError, FileNotFoundError) as exc:
        print(f"InterDomain: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
