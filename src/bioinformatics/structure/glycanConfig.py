#!/usr/bin/env python3
"""
glycanConfig — handedness of a pyranose glycan from coordinates.

When to use
    A structure names a sugar (for example XYP) but the name is only the
    input label. This reads the coordinates and checks that each ring has the
    handedness of β-D-xylopyranose and that the glycosidic link is O4–C1.

What is measured
    At each chiral carbon the signed volume is

        (a - c) · ((b - c) × (d - c))

    c is the carbon. a, b, and d are three bonded atoms in a fixed order.
    The sign is the configuration. The reference signs below are the ones
    measured on β-1,4 D-xylopyranose. A volume smaller than 0.5 in magnitude
    is flat and is not called. The reducing end often has no O1, so its C1
    is reported as absent rather than wrong.

Public API
    GlycanConfig(structure)         one CIF, one record per sugar chain
    GlycanConfigJob(directory)      every seed-*_sample-*/model.cif

Example
    from bioinformatics.structure.glycanConfig import GlycanConfig

    records = GlycanConfig("model.cif")
    print(records[0]["ok"], records[0]["residues"][1]["centers"]["C1"])

CLI
    python -m bioinformatics.structure.glycanConfig model.cif
    python -m bioinformatics.structure.glycanConfig -dir ./af3_job
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

PathLike = Union[str, Path]

# Atom order (a, b, d) around carbon c, then the sign for β-D-xylopyranose.
# C1 uses the glycosidic oxygen (O4 of the previous sugar, or O1 if it is present).
BETA_D_XYLOPYRANOSE = {
    "C1": (("O5", "C2", "glycosidic"), 1.0),
    "C2": (("C1", "C3", "O2"), -1.0),
    "C3": (("C2", "C4", "O3"), 1.0),
    "C4": (("C3", "C5", "O4"), -1.0),
}
_LINK_MIN = 1.05
_LINK_MAX = 1.80


def _signedVolume(center: np.ndarray, atomA: np.ndarray, atomB: np.ndarray, atomD: np.ndarray) -> float:
    return float(np.dot(atomA - center, np.cross(atomB - center, atomD - center)))


def _parseSugars(path: Path, resname: str) -> Dict[str, Dict[int, Dict[str, np.ndarray]]]:
    """Return chain → resid → atom name → xyz for one residue name."""
    lines = path.read_text(errors="replace").splitlines()
    columns: List[str] = []
    dataStart = None
    for i, line in enumerate(lines):
        if line.startswith("_atom_site."):
            if dataStart is None:
                dataStart = i
            columns.append(line.split(".", 1)[1].strip())
        elif dataStart is not None:
            dataStart = i
            break
    if not columns or dataStart is None:
        raise ValueError(f"no _atom_site loop in {path}")
    index = {name: n for n, name in enumerate(columns)}
    needed = ("label_comp_id", "label_atom_id", "auth_asym_id", "auth_seq_id", "Cartn_x", "Cartn_y", "Cartn_z")
    missing = [name for name in needed if name not in index]
    if missing:
        raise ValueError(f"{path} atom site is missing {', '.join(missing)}")

    chains: Dict[str, Dict[int, Dict[str, np.ndarray]]] = {}
    for line in lines[dataStart:]:
        if not line or line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
            if chains:
                break
            continue
        parts = line.split()
        if parts[index["label_comp_id"]] != resname:
            continue
        chain = parts[index["auth_asym_id"]]
        resid = int(parts[index["auth_seq_id"]])
        xyz = np.array(
            [
                float(parts[index["Cartn_x"]]),
                float(parts[index["Cartn_y"]]),
                float(parts[index["Cartn_z"]]),
            ]
        )
        chains.setdefault(chain, {}).setdefault(resid, {})[parts[index["label_atom_id"]]] = xyz
    return chains


def _glycosidicLink(
    chain: Dict[int, Dict[str, np.ndarray]],
    resid: int,
) -> Tuple[Optional[int], Optional[str], Optional[float]]:
    """Nearest atom in another residue of this chain to C1, if it is a bond."""
    center = chain[resid].get("C1")
    if center is None:
        return None, None, None
    bestResid = None
    bestName = None
    bestDistance = _LINK_MAX
    for otherResid, atoms in chain.items():
        if otherResid == resid:
            continue
        for name, xyz in atoms.items():
            distance = float(np.linalg.norm(xyz - center))
            if distance < bestDistance:
                bestResid = otherResid
                bestName = name
                bestDistance = distance
    if bestName is None:
        return None, None, None
    return bestResid, bestName, bestDistance


def _centerStatus(volume: float, expectedSign: float, flat: float) -> str:
    if abs(volume) < flat:
        return "flat"
    if np.sign(volume) == np.sign(expectedSign):
        return "match"
    return "inverted"


def _evaluateChain(
    chain: Dict[int, Dict[str, np.ndarray]],
    linkAtom: str,
    flat: float,
) -> List[dict]:
    rows = []
    for resid in sorted(chain):
        atoms = chain[resid]
        donorResid, donorAtom, distance = _glycosidicLink(chain, resid)
        glycosidic = None
        linkName = None
        if donorAtom is not None and donorResid is not None:
            glycosidic = chain[donorResid][donorAtom]
            linkName = donorAtom
        elif "O1" in atoms and "C1" in atoms:
            glycosidic = atoms["O1"]
            linkName = "O1"
            distance = float(np.linalg.norm(atoms["O1"] - atoms["C1"]))

        centers = {}
        for carbon, (order, expected) in BETA_D_XYLOPYRANOSE.items():
            if carbon not in atoms:
                centers[carbon] = {"volume": None, "expected": expected, "status": "missing"}
                continue
            points = []
            absent = False
            for name in order:
                if name == "glycosidic":
                    if glycosidic is None:
                        absent = True
                        break
                    points.append(glycosidic)
                elif name not in atoms:
                    centers[carbon] = {"volume": None, "expected": expected, "status": "missing"}
                    points = None
                    break
                else:
                    points.append(atoms[name])
            if points is None:
                continue
            if absent:
                centers[carbon] = {"volume": None, "expected": expected, "status": "absent"}
                continue
            volume = _signedVolume(atoms[carbon], points[0], points[1], points[2])
            centers[carbon] = {
                "volume": volume,
                "expected": expected,
                "status": _centerStatus(volume, expected, flat),
            }

        linkOk = True
        linkNote = "none"
        if donorAtom is not None:
            linkOk = donorAtom == linkAtom and distance is not None and _LINK_MIN <= distance <= _LINK_MAX
            linkNote = donorAtom
        elif linkName == "O1":
            linkNote = "O1"

        rows.append(
            {
                "resid": resid,
                "linkFrom": donorResid,
                "linkAtom": linkNote,
                "linkDistance": distance,
                "linkOk": linkOk,
                "centers": centers,
            }
        )

    nAbsent = sum(1 for row in rows if row["centers"].get("C1", {}).get("status") == "absent")
    for row in rows:
        bad = []
        for carbon, info in row["centers"].items():
            status = info["status"]
            if status == "absent" and carbon == "C1" and nAbsent == 1:
                continue
            if status != "match":
                bad.append(f"{carbon} {status}")
        if not row["linkOk"]:
            bad.append(f"link {row['linkAtom']}")
        row["ok"] = not bad
        row["reason"] = ", ".join(bad)
    return rows


def GlycanConfig(
    structure: PathLike,
    resname: str = "XYP",
    linkAtom: str = "O4",
    flat: float = 0.5,
) -> List[dict]:
    """Handedness of each ``resname`` chain in one CIF.

    A chain is ok when every assigned center matches β-D-xylopyranose, the
    inter-residue link atom is ``linkAtom``, and at most one residue (the
    reducing end) has no anomeric oxygen.
    """
    path = Path(structure).expanduser().resolve()
    chains = _parseSugars(path, resname)
    records = []
    for chainId in sorted(chains):
        residues = _evaluateChain(chains[chainId], linkAtom, flat)
        records.append(
            {
                "file": str(path),
                "chain": chainId,
                "resname": resname,
                "nResidues": len(residues),
                "ok": bool(residues) and all(row["ok"] for row in residues),
                "residues": residues,
            }
        )
    return records


def _jobModels(directory: Path) -> List[Path]:
    models = sorted(directory.glob("seed-*_sample-*/model.cif"))
    if models:
        return models
    return sorted(directory.glob("*.cif"))


def GlycanConfigJob(
    directory: PathLike,
    resname: str = "XYP",
    linkAtom: str = "O4",
    flat: float = 0.5,
) -> List[dict]:
    """Run :func:`GlycanConfig` on every model in an AF3 job directory."""
    folder = Path(directory).expanduser().resolve()
    if not folder.is_dir():
        raise ValueError(f"not a directory: {folder}")
    models = _jobModels(folder)
    if not models:
        raise ValueError(f"no CIF models in {folder}")
    records = []
    for model in models:
        records.extend(GlycanConfig(model, resname=resname, linkAtom=linkAtom, flat=flat))
    return records


def _formatVolume(info: dict) -> str:
    status = info["status"]
    if info["volume"] is None:
        return status
    return f"{status} ({info['volume']:+.2f})"


def _printRecord(record: dict, failuresOnly: bool) -> None:
    if failuresOnly and record["ok"]:
        return
    flag = "ok" if record["ok"] else "FAIL"
    print(f"{flag}  {record['file']}  chain {record['chain']}  {record['nResidues']} {record['resname']}")
    if record["ok"] and failuresOnly:
        return
    for row in record["residues"]:
        if failuresOnly and row["ok"]:
            continue
        distance = "—" if row["linkDistance"] is None else f"{row['linkDistance']:.3f} A"
        centers = "  ".join(
            f"{carbon} {_formatVolume(info)}" for carbon, info in row["centers"].items()
        )
        reason = "" if row["ok"] else f"  [{row['reason']}]"
        print(f"  resid {row['resid']:<3} link {row['linkAtom']} {distance}  {centers}{reason}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Check that a glycan's coordinates are β-D-xylopyranose with the expected link atom."
    )
    parser.add_argument("structure", nargs="?", help="One CIF, or an AF3 job directory")
    parser.add_argument("-dir", dest="directory", help="AF3 job directory (seed-*_sample-*/model.cif)")
    parser.add_argument("-resname", default="XYP", help="Residue name to check (default: XYP)")
    parser.add_argument("-link", default="O4", help="Expected glycosidic atom on the previous sugar (default: O4)")
    parser.add_argument("-flat", type=float, default=0.5, help="Volume below this is called flat (default: 0.5)")
    parser.add_argument("--failures", action="store_true", help="Print only chains that do not match")
    args = parser.parse_args(argv)

    target = args.directory or args.structure
    if not target:
        parser.print_help()
        return 2
    path = Path(target).expanduser().resolve()
    if path.is_dir():
        records = GlycanConfigJob(path, resname=args.resname, linkAtom=args.link, flat=args.flat)
        failuresOnly = True if args.directory or args.failures else args.failures
    else:
        records = GlycanConfig(path, resname=args.resname, linkAtom=args.link, flat=args.flat)
        failuresOnly = args.failures

    if not records:
        print(f"glycanConfig: no {args.resname} residues in {path}")
        return 1

    nOk = sum(1 for record in records if record["ok"])
    print(f"glycanConfig: {nOk}/{len(records)} chains match β-D-xylopyranose, link atom {args.link}")
    for record in records:
        _printRecord(record, failuresOnly=failuresOnly if path.is_dir() else args.failures)
    return 0 if nOk == len(records) else 1


if __name__ == "__main__":
    sys.exit(main())
