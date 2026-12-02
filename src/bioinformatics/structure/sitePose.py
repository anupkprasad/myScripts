#!/usr/bin/env python3
"""
sitePose — phosphosite closeness and local peptide tilt in a kinase ensemble.

When to use
    Each AF3 model has a kinase (chain A) and a substrate fragment (chain B).
    You already know the AF residue numbers of the VAIK lysine, the HRD
    aspartate, the DFG aspartate, and the phosphosite. You want, per model:

      distance   catalytic center → phosphosite side-chain oxygen (Å)
      angle      catalytic normal → Cα(i−1) to Cα(i+1) vector (0–180°)

Frame
    The center is the mean of the three catalytic Cα atoms.
    The normal z is the unit vector (HRD − VAIK) × (DFG − VAIK).
    The peptide vector runs from Cα of the residue before the site to Cα of
    the residue after it. The angle is arccos of the dot product of the two
    unit vectors, so 90° means the local peptide lies along the catalytic plane.

Oxygen atom
    SER OG, THR OG1, TYR OH.

Public API
    MeasureSitePose(cif, vaikResid, hrdResid, dfgResid, siteResid)
    MeasureEnsembleSitePose(jobDir, ...) → list of row dicts
    PlotSitePose(rows, outFile)

Example
    from bioinformatics.structure.sitePose import MeasureEnsembleSitePose, PlotSitePose

    rows = MeasureEnsembleSitePose(
        "/path/pair03_mknk1_arhgap35_s1221",
        vaikResid=30, hrdResid=163, dfgResid=184, siteResid=11,
    )
    PlotSitePose(rows, "sitePose.png")
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np

PathLike = Union[str, Path]

_OXYGEN = {"SER": "OG", "THR": "OG1", "TYR": "OH"}
_SEED_NAME = re.compile(r"seed-(\d+)_sample-(\d+)")


def _unit(vector: np.ndarray) -> np.ndarray:
    length = float(np.linalg.norm(vector))
    if length == 0.0:
        raise ValueError("zero-length vector")
    return vector / length


def CatalyticFrame(vaikCa: np.ndarray, hrdCa: np.ndarray, dfgCa: np.ndarray):
    """Center and unit normal from the three catalytic Cα coordinates."""
    origin = (vaikCa + hrdCa + dfgCa) / 3.0
    normal = _unit(np.cross(hrdCa - vaikCa, dfgCa - vaikCa))
    return origin, normal


def PeptideAngleDeg(normal: np.ndarray, caPrev: np.ndarray, caNext: np.ndarray) -> float:
    """Angle in degrees, 0–180, between the normal and Cα(i+1) − Cα(i−1)."""
    peptide = caNext - caPrev
    cosine = float(np.dot(_unit(peptide), _unit(normal)))
    cosine = max(-1.0, min(1.0, cosine))
    return float(np.degrees(np.arccos(cosine)))


def _atomSite(cifPath: Path) -> Tuple[dict, dict]:
    """(chain, resid, atom) → xyz, and (chain, resid) → residue name."""
    coords: Dict[Tuple[str, int, str], np.ndarray] = {}
    resname: Dict[Tuple[str, int], str] = {}
    columns: List[str] = []
    inSite = False
    with open(cifPath) as handle:
        for line in handle:
            if line.startswith("_atom_site."):
                inSite = True
                columns.append(line.split(".", 1)[1].strip())
                continue
            if not inSite:
                continue
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                if coords:
                    break
                continue
            parts = line.split()
            if len(parts) < len(columns):
                continue
            record = dict(zip(columns, parts))
            chain = record["label_asym_id"]
            resid = int(record["label_seq_id"])
            atom = record["label_atom_id"]
            coords[(chain, resid, atom)] = np.array(
                [float(record["Cartn_x"]), float(record["Cartn_y"]), float(record["Cartn_z"])],
                dtype=float,
            )
            resname[(chain, resid)] = record["label_comp_id"]
    if not coords:
        raise ValueError(f"no atom_site records in {cifPath}")
    return coords, resname


def _xyz(coords: dict, chain: str, resid: int, atom: str, cifPath: Path) -> np.ndarray:
    key = (chain, resid, atom)
    if key not in coords:
        raise KeyError(f"{cifPath.name}: missing {atom} of chain {chain} resid {resid}")
    return coords[key]


def MeasureSitePose(
    cifFile: PathLike,
    vaikResid: int,
    hrdResid: int,
    dfgResid: int,
    siteResid: int,
    kinaseChain: str = "A",
    siteChain: str = "B",
) -> dict:
    """Distance (Å) and peptide angle (deg) for one model."""
    cifFile = Path(cifFile)
    coords, resname = _atomSite(cifFile)
    vaik = _xyz(coords, kinaseChain, vaikResid, "CA", cifFile)
    hrd = _xyz(coords, kinaseChain, hrdResid, "CA", cifFile)
    dfg = _xyz(coords, kinaseChain, dfgResid, "CA", cifFile)
    origin, normal = CatalyticFrame(vaik, hrd, dfg)

    siteName = resname.get((siteChain, siteResid))
    if siteName not in _OXYGEN:
        raise KeyError(
            f"{cifFile.name}: chain {siteChain} resid {siteResid} is {siteName}, "
            "expected SER, THR, or TYR"
        )
    oxygen = _xyz(coords, siteChain, siteResid, _OXYGEN[siteName], cifFile)
    caPrev = _xyz(coords, siteChain, siteResid - 1, "CA", cifFile)
    caNext = _xyz(coords, siteChain, siteResid + 1, "CA", cifFile)
    return {
        "distance_A": float(np.linalg.norm(oxygen - origin)),
        "peptide_angle_deg": PeptideAngleDeg(normal, caPrev, caNext),
        "site_resname": siteName,
        "site_oxygen": _OXYGEN[siteName],
    }


def _modelSortKey(path: Path) -> tuple:
    match = _SEED_NAME.fullmatch(path.parent.name)
    if not match:
        return (10**9, 10**9, path.parent.name)
    return (int(match.group(1)), int(match.group(2)), path.parent.name)


def EnsembleModelCifs(jobDir: PathLike) -> List[Path]:
    """seed-*_sample-*/model.cif in numeric seed, sample order."""
    jobDir = Path(jobDir)
    cifs = [path for path in jobDir.glob("seed-*_sample-*/model.cif") if path.is_file()]
    if not cifs:
        raise FileNotFoundError(f"no seed-*_sample-*/model.cif in {jobDir}")
    return sorted(cifs, key=_modelSortKey)


def _rankingScores(jobDir: Path) -> Dict[str, float]:
    table = jobDir / "ranking_scores.csv"
    scores: Dict[str, float] = {}
    if not table.is_file():
        return scores
    with open(table) as handle:
        for row in csv.DictReader(handle):
            name = f"seed-{row['seed']}_sample-{row['sample']}"
            scores[name] = float(row["ranking_score"])
    return scores


def MeasureEnsembleSitePose(
    jobDir: PathLike,
    vaikResid: int,
    hrdResid: int,
    dfgResid: int,
    siteResid: int,
    kinaseChain: str = "A",
    siteChain: str = "B",
) -> List[dict]:
    """One row per AF3 sample. ``is_top`` marks the highest ranking_score."""
    jobDir = Path(jobDir)
    scores = _rankingScores(jobDir)
    rows = []
    for cif in EnsembleModelCifs(jobDir):
        pose = MeasureSitePose(
            cif,
            vaikResid=vaikResid,
            hrdResid=hrdResid,
            dfgResid=dfgResid,
            siteResid=siteResid,
            kinaseChain=kinaseChain,
            siteChain=siteChain,
        )
        model = cif.parent.name
        rows.append(
            {
                "model": model,
                "ranking_score": scores.get(model, ""),
                "distance_A": pose["distance_A"],
                "peptide_angle_deg": pose["peptide_angle_deg"],
                "site_resname": pose["site_resname"],
                "site_oxygen": pose["site_oxygen"],
                "is_top": 0,
            }
        )
    ranked = [row for row in rows if row["ranking_score"] != ""]
    if ranked:
        best = max(ranked, key=lambda row: float(row["ranking_score"]))
        best["is_top"] = 1
    return rows


_FIELDS = [
    "model",
    "ranking_score",
    "distance_A",
    "peptide_angle_deg",
    "site_resname",
    "site_oxygen",
    "is_top",
]


def WriteSitePose(rows: Sequence[dict], outFile: PathLike) -> Path:
    outFile = Path(outFile)
    outFile.parent.mkdir(parents=True, exist_ok=True)
    with open(outFile, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "model": row["model"],
                    "ranking_score": row["ranking_score"],
                    "distance_A": f"{row['distance_A']:.4f}",
                    "peptide_angle_deg": f"{row['peptide_angle_deg']:.4f}",
                    "site_resname": row["site_resname"],
                    "site_oxygen": row["site_oxygen"],
                    "is_top": row["is_top"],
                }
            )
    return outFile


def PlotSitePose(rows: Sequence[dict], outFile: PathLike, title: str = "") -> Path:
    """Scatter of distance (x) versus peptide angle (y). The top-ranked model is marked."""
    import matplotlib.pyplot as plt

    outFile = Path(outFile)
    outFile.parent.mkdir(parents=True, exist_ok=True)
    body = [row for row in rows if not row["is_top"]]
    top = [row for row in rows if row["is_top"]]
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    ax.scatter(
        [row["distance_A"] for row in body],
        [row["peptide_angle_deg"] for row in body],
        s=18,
        c="#4c78a8",
        alpha=0.75,
        linewidths=0,
        label="ensemble",
        zorder=2,
    )
    if top:
        ax.scatter(
            [row["distance_A"] for row in top],
            [row["peptide_angle_deg"] for row in top],
            s=90,
            c="#e45756",
            marker="*",
            label=top[0]["model"],
            zorder=3,
        )
    ax.axhline(90, color="#bbbbbb", lw=0.8, ls="--", zorder=1)
    ax.set_xlabel("Distance, catalytic center to site oxygen (Å)")
    ax.set_ylabel("Angle, normal to Cα(i−1)→Cα(i+1) (deg)")
    if title:
        ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(outFile, dpi=200)
    plt.close(fig)
    return outFile


def main(argv=None):
    parser = argparse.ArgumentParser(description="Phosphosite distance and peptide angle for one AF3 ensemble")
    parser.add_argument("-dir", required=True, help="AF3 job directory")
    parser.add_argument("-vaik", type=int, required=True, help="chain A resid of the VAIK lysine")
    parser.add_argument("-hrd", type=int, required=True, help="chain A resid of the HRD aspartate")
    parser.add_argument("-dfg", type=int, required=True, help="chain A resid of the DFG aspartate")
    parser.add_argument("-site", type=int, required=True, help="chain B resid of the phosphosite")
    parser.add_argument("-out", required=True, help="output TSV")
    parser.add_argument("-plot", default="", help="output scatter PNG")
    args = parser.parse_args(argv)

    rows = MeasureEnsembleSitePose(
        args.dir,
        vaikResid=args.vaik,
        hrdResid=args.hrd,
        dfgResid=args.dfg,
        siteResid=args.site,
    )
    out = WriteSitePose(rows, args.out)
    print(f"sitePose: {len(rows)} models → {out}")
    if args.plot:
        plot = PlotSitePose(rows, args.plot, title=Path(args.dir).name)
        print(f"sitePose: scatter → {plot}")


if __name__ == "__main__":
    main()
