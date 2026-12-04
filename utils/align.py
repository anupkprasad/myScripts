#!/usr/bin/env python3
"""
Fit a trajectory onto a frame, an average structure, or another trajectory.

Same job as utils/align.tcl (Align in VMD). The fit atoms are -sel / sel.
Every atom in the mobile universe is moved. Coordinates are kept in memory.

    from utils.align import Align
    from utils.parseFiles import LoadUniverse

    u = LoadUniverse("top.pdb", "traj.xtc")
    Align(u, sel="protein and name CA", ref="average")

    mobile = LoadUniverse("mobile.pdb", "mobile.xtc")
    reference = LoadUniverse("ref.pdb")
    Align(mobile, sel="protein and name CA", refMobile=reference, refFrame=0)

CLI:

    python align.py -top top.pdb -traj traj.xtc -ref average -sel "protein and name CA" -out aligned.xtc
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Optional, Union

PathLike = Union[str, Path]

HELP = """
align — fit a trajectory with MDAnalysis (companion to align.tcl)

  python align.py -top <file> [-traj <file>] [options]

Options:
  -top <file>       mobile topology (pdb/gro/psf)
  -traj <file>      mobile trajectory (xtc/dcd/trr). Omit for one structure.
  -sel <text>       atoms used for the fit (default: protein).
                    The whole system is moved.
  -ref frame|average
                    frame = one frame (default). average = mean structure.
  -frame <n>        reference frame (default: 0)
  -refTop <file>    topology of the reference trajectory
  -refTraj <file>   trajectory of the reference
  -refSel <text>    atoms on the reference (default: the same text as -sel)
  -mode each|once   each = every frame fitted to the reference (default)
                    once = place frame 0 on the reference, then fit later
                    frames onto that placed frame. Requires -refTop.
  -out <file>       write the aligned system (pdb/xtc/dcd/trr)

Examples:
  python align.py -top top.pdb -traj traj.xtc -ref frame -frame 0
  python align.py -top top.pdb -traj traj.xtc -ref average -sel "protein and name CA" -out aligned.xtc
  python align.py -top mobile.pdb -traj mobile.xtc -refTop ref.pdb -refSel "protein and name CA" -out mobile_fit.xtc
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


def _asUniverse(mobile, traj=None):
    """Accept a Universe, or a topology path plus an optional trajectory."""
    if not isinstance(mobile, (str, Path)):
        return mobile
    from utils.parseFiles import LoadUniverse

    return LoadUniverse(mobile, traj)


def _selection(mobileSel: str, refSel: str):
    if refSel == mobileSel:
        return mobileSel
    return {"mobile": mobileSel, "reference": refSel}


def _checkCounts(mobile, reference, mobileSel: str, refSel: str) -> None:
    nMobile = mobile.select_atoms(mobileSel).n_atoms
    nRef = reference.select_atoms(refSel).n_atoms
    if nMobile == 0 or nRef == 0:
        raise ValueError("Align: the selection is empty. Check sel (and refSel).")
    if nMobile != nRef:
        raise ValueError(
            f"Align: fit selection has {nMobile} atoms and the reference has {nRef}. "
            'Use the same atoms on both, for example "protein and name CA".'
        )


def _averageUniverse(universe, sel: str, frame: int):
    """Align universe onto `frame`, then return a one-frame average universe."""
    from MDAnalysis.analysis import align

    nFrames = universe.trajectory.n_frames
    if frame < 0 or frame >= nFrames:
        raise ValueError(f"Align: frame {frame} is outside 0-{nFrames - 1}")
    averaged = align.AverageStructure(
        universe, universe, select=sel, ref_frame=frame, match_atoms=False
    ).run()
    reference = getattr(averaged.results, "universe", None)
    if reference is None:
        raise RuntimeError("Align: MDAnalysis did not return an average structure")
    return reference


def _writeUniverse(universe, out: PathLike) -> None:
    mda = _requireMda()
    path = Path(out).expanduser()
    path.parent.mkdir(parents=True, exist_ok=True)
    nAtoms = universe.atoms.n_atoms
    with mda.Writer(str(path), nAtoms) as writer:
        for _ts in universe.trajectory:
            writer.write(universe.atoms)
    if path.suffix.lower() in {".xtc", ".dcd", ".trr"}:
        universe.trajectory[0]
        topPath = path.with_name(path.stem + "_frame0.pdb")
        universe.atoms.write(str(topPath))
        print(f"Align: wrote {path} and {topPath}")
    else:
        print(f"Align: wrote {path}")


def Align(
    mobile,
    traj: Optional[PathLike] = None,
    sel: str = "protein",
    ref: str = "frame",
    frame: int = 0,
    refMobile=None,
    refTraj: Optional[PathLike] = None,
    refSel: Optional[str] = None,
    mode: str = "each",
    inMemory: bool = True,
    out: Optional[PathLike] = None,
):
    """Fit `mobile` onto a frame, its average, or `refMobile`.

    The whole mobile system is moved. The universe is modified in memory
    and returned. `ref` is ``frame`` or ``average``. `mode` ``once`` places
    frame 0 on the reference, then fits later frames onto that placed frame.
    """
    _requireMda()
    from MDAnalysis.analysis import align

    if ref not in {"frame", "average"}:
        raise ValueError("Align: ref must be frame or average")
    if mode not in {"each", "once"}:
        raise ValueError("Align: mode must be each or once")
    if frame < 0:
        raise ValueError("Align: frame must be >= 0")

    mobile = _asUniverse(mobile, traj)
    if inMemory:
        mobile.transfer_to_memory()
    refSelText = sel if refSel is None else refSel

    if refMobile is None:
        if mode == "once":
            raise ValueError(
                "Align: mode once needs refMobile. On one trajectory use ref frame or average."
            )
        nFrames = mobile.trajectory.n_frames
        if frame >= nFrames:
            raise ValueError(f"Align: frame {frame} is outside 0-{nFrames - 1}")
        if ref == "average":
            reference = _averageUniverse(mobile, sel, frame)
            refFrame = 0
            fitSel = _selection(sel, sel)
        else:
            reference = mobile
            refFrame = frame
            fitSel = sel
        _checkCounts(mobile, reference, sel, sel)
        align.AlignTraj(
            mobile,
            reference,
            select=fitSel,
            ref_frame=refFrame,
            in_memory=True,
            match_atoms=False,
        ).run()
    else:
        reference = _asUniverse(refMobile, refTraj)
        if inMemory and reference is not mobile:
            reference.transfer_to_memory()
        if ref == "average":
            reference = _averageUniverse(reference, refSelText, frame)
            refFrame = 0
        else:
            nFrames = reference.trajectory.n_frames
            if frame >= nFrames:
                raise ValueError(f"Align: frame {frame} is outside 0-{nFrames - 1}")
            refFrame = frame
        _checkCounts(mobile, reference, sel, refSelText)
        fitSel = _selection(sel, refSelText)
        if mode == "each":
            align.AlignTraj(
                mobile,
                reference,
                select=fitSel,
                ref_frame=refFrame,
                in_memory=True,
                match_atoms=False,
            ).run()
        else:
            mobile.trajectory[0]
            reference.trajectory[refFrame]
            align.alignto(mobile, reference, select=fitSel, match_atoms=False)
            if mobile.trajectory.n_frames > 1:
                align.AlignTraj(
                    mobile,
                    mobile,
                    select=sel,
                    ref_frame=0,
                    in_memory=True,
                    match_atoms=False,
                ).run(start=1)

    if out is not None:
        _writeUniverse(mobile, out)
    return mobile


def _cli(argv) -> int:
    if len(argv) == 0 or argv[0] in {"help", "-h", "--help"}:
        print(HELP)
        return 0
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("-top", required=True)
    parser.add_argument("-traj", default=None)
    parser.add_argument("-sel", default="protein")
    parser.add_argument("-ref", default="frame")
    parser.add_argument("-frame", type=int, default=0)
    parser.add_argument("-refTop", default=None)
    parser.add_argument("-refTraj", default=None)
    parser.add_argument("-refSel", default=None)
    parser.add_argument("-mode", default="each")
    parser.add_argument("-out", default=None)
    try:
        opt = parser.parse_args(argv)
    except SystemExit:
        print(HELP)
        return 2
    Align(
        opt.top,
        traj=opt.traj,
        sel=opt.sel,
        ref=opt.ref,
        frame=opt.frame,
        refMobile=opt.refTop,
        refTraj=opt.refTraj,
        refSel=opt.refSel,
        mode=opt.mode,
        out=opt.out,
    )
    return 0


if __name__ == "__main__":
    sys.exit(_cli(sys.argv[1:]))
