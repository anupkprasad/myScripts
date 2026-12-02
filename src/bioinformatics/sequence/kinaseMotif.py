#!/usr/bin/env python3
"""
kinaseMotif — map kinase catalytic residues from an MSA to sequence numbers.

When to use
    A kinase-domain alignment is in hand and a structure (AF3, PDB) was built
    from those ungapped sequences. You need the residue number of

      - K of the VAIK / AxK motif (β3 catalytic lysine)
      - D of the HRD motif (catalytic loop base; HTD / HLD / HYD count)
      - D of the DFG motif (activation-loop Asp; DLG / DFD count)

    Those numbers are the structure resid when the model contains the full
    chain sequence numbered from 1 (AF3 ``label_seq_id`` and ``auth_seq_id``).

Public API
    FindCatalyticColumns(records) → column indices (1-based) and scores
    MapCatalyticResidues(records, chainId="A") → one dict per sequence
    WriteCatalyticResidueMap(records, outFile, chainId="A") → TSV path

Example
    from bioinformatics.sequence import LoadMsa, MapCatalyticResidues

    records = LoadMsa("kinase_msa.fasta")
    rows = MapCatalyticResidues(records, chainId="A")
    # rows[0]["vaikResid"], rows[0]["hrdResid"], rows[0]["dfgResid"]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Union

from Bio.SeqRecord import SeqRecord

PathLike = Union[str, Path]

_GAP = set("-.")


def _sequences(records: Sequence[SeqRecord]) -> List[str]:
    seqs = [str(rec.seq).upper() for rec in records]
    if not seqs:
        raise ValueError("no sequences in the alignment")
    width = len(seqs[0])
    if any(len(seq) != width for seq in seqs):
        raise ValueError("records are not a rectangular alignment")
    return seqs


def _freq(column: Sequence[str], alphabet: str) -> float:
    allowed = set(alphabet)
    return sum(aa in allowed for aa in column) / len(column)


def _bestColumn(scored: List[tuple], what: str) -> tuple:
    if not scored:
        raise ValueError(f"no {what} column in this alignment")
    scored.sort(key=lambda item: (item[0], -item[1]), reverse=True)
    bestScore, bestCol = scored[0]
    second = scored[1][0] if len(scored) > 1 else None
    return bestCol, bestScore, second


def FindCatalyticColumns(records: Sequence[SeqRecord]) -> Dict[str, float]:
    """
    Locate the three catalytic columns.

    Returns 1-based alignment columns ``vaikCol``, ``hrdCol``, ``dfgCol``
    plus the winning score and the runner-up score for each motif.
    """
    seqs = _sequences(records)
    nCol = len(seqs[0])

    def column(idx: int) -> List[str]:
        return [seq[idx] for seq in seqs]

    vaikHits = []
    for idx in range(3, nCol):
        kFreq = _freq(column(idx), "K")
        aFreq = _freq(column(idx - 2), "A")
        if kFreq < 0.7 or aFreq < 0.4:
            continue
        score = (
            kFreq
            + aFreq
            + 0.5 * _freq(column(idx - 3), "VILMFYW")
            + 0.5 * _freq(column(idx - 1), "VILMCA")
        )
        vaikHits.append((score, idx))
    vaikCol, vaikScore, vaikSecond = _bestColumn(vaikHits, "VAIK/AxK lysine")

    hrdHits = []
    for idx in range(vaikCol + 3, nCol):
        dFreq = _freq(column(idx), "D")
        hFreq = _freq(column(idx - 2), "HY")
        if dFreq < 0.7 or hFreq < 0.5:
            continue
        score = dFreq + hFreq + _freq(column(idx - 1), "R")
        hrdHits.append((score, idx))
    hrdCol, hrdScore, hrdSecond = _bestColumn(hrdHits, "HRD aspartate")

    dfgHits = []
    for idx in range(hrdCol + 1, nCol - 2):
        dFreq = _freq(column(idx), "D")
        hydFreq = _freq(column(idx + 1), "FLYWMI")
        tailFreq = _freq(column(idx + 2), "GD")
        if dFreq < 0.7 or hydFreq < 0.5 or tailFreq < 0.4:
            continue
        score = dFreq + hydFreq + tailFreq
        dfgHits.append((score, idx))
    dfgCol, dfgScore, dfgSecond = _bestColumn(dfgHits, "DFG aspartate")

    return {
        "vaikCol": vaikCol + 1,
        "vaikScore": vaikScore,
        "vaikSecond": vaikSecond if vaikSecond is not None else float("nan"),
        "hrdCol": hrdCol + 1,
        "hrdScore": hrdScore,
        "hrdSecond": hrdSecond if hrdSecond is not None else float("nan"),
        "dfgCol": dfgCol + 1,
        "dfgScore": dfgScore,
        "dfgSecond": dfgSecond if dfgSecond is not None else float("nan"),
    }


def _ungappedPos(seq: str, col0: int) -> Optional[int]:
    """1-based residue number, or None when this sequence is gapped at col0."""
    if seq[col0] in _GAP:
        return None
    return sum(aa not in _GAP for aa in seq[: col0 + 1])


def _motif(seq: str, start: int, length: int) -> str:
    return "".join("." if aa in _GAP else aa for aa in seq[start : start + length])


def MapCatalyticResidues(
    records: Sequence[SeqRecord],
    chainId: str = "A",
) -> List[dict]:
    """
    Per-sequence residue numbers for the three catalytic residues.

    ``vaikResid``, ``hrdResid``, and ``dfgResid`` are 1-based positions in the
    ungapped sequence. In an AF3 model of that sequence they are ``label_seq_id``
    and ``auth_seq_id`` on ``chainId``.
    """
    columns = FindCatalyticColumns(records)
    vaik0 = int(columns["vaikCol"]) - 1
    hrd0 = int(columns["hrdCol"]) - 1
    dfg0 = int(columns["dfgCol"]) - 1
    rows = []
    for rec, seq in zip(records, _sequences(records)):
        vaikPos = _ungappedPos(seq, vaik0)
        hrdPos = _ungappedPos(seq, hrd0)
        dfgPos = _ungappedPos(seq, dfg0)
        present = [str(pos) for pos in (vaikPos, hrdPos, dfgPos) if pos is not None]
        if len(present) == 3:
            pymolSele = f"chain {chainId} and resi {'+'.join(present)}"
        else:
            pymolSele = ""
        rows.append(
            {
                "kinase": rec.id,
                "chain": chainId,
                "vaikMotif": _motif(seq, vaik0 - 3, 4),
                "vaikAa": seq[vaik0],
                "vaikAlnCol": vaik0 + 1,
                "vaikResid": vaikPos if vaikPos is not None else "",
                "hrdMotif": _motif(seq, hrd0 - 2, 3),
                "hrdAa": seq[hrd0],
                "hrdAlnCol": hrd0 + 1,
                "hrdResid": hrdPos if hrdPos is not None else "",
                "dfgMotif": _motif(seq, dfg0, 3),
                "dfgAa": seq[dfg0],
                "dfgAlnCol": dfg0 + 1,
                "dfgResid": dfgPos if dfgPos is not None else "",
                "catalyticResids": ",".join(present),
                "pymolSele": pymolSele,
            }
        )
    return rows


_FIELDNAMES = [
    "kinase",
    "chain",
    "vaik_motif",
    "vaik_K_aa",
    "vaik_aln_col",
    "vaik_resid",
    "hrd_motif",
    "hrd_D_aa",
    "hrd_aln_col",
    "hrd_resid",
    "dfg_motif",
    "dfg_D_aa",
    "dfg_aln_col",
    "dfg_resid",
    "catalytic_resids",
    "pymol_sele",
]

_KEY_FOR_FIELD = {
    "kinase": "kinase",
    "chain": "chain",
    "vaik_motif": "vaikMotif",
    "vaik_K_aa": "vaikAa",
    "vaik_aln_col": "vaikAlnCol",
    "vaik_resid": "vaikResid",
    "hrd_motif": "hrdMotif",
    "hrd_D_aa": "hrdAa",
    "hrd_aln_col": "hrdAlnCol",
    "hrd_resid": "hrdResid",
    "dfg_motif": "dfgMotif",
    "dfg_D_aa": "dfgAa",
    "dfg_aln_col": "dfgAlnCol",
    "dfg_resid": "dfgResid",
    "catalytic_resids": "catalyticResids",
    "pymol_sele": "pymolSele",
}


def WriteCatalyticResidueMap(
    records: Sequence[SeqRecord],
    outFile: PathLike,
    chainId: str = "A",
) -> Path:
    """Write one TSV row per sequence. Residue numbers are ready for COM."""
    outFile = Path(outFile).expanduser().resolve()
    outFile.parent.mkdir(parents=True, exist_ok=True)
    rows = MapCatalyticResidues(records, chainId=chainId)
    with open(outFile, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_FIELDNAMES, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row[_KEY_FOR_FIELD[field]] for field in _FIELDNAMES})
    print(f"kinaseMotif: {len(rows)} sequences → {outFile}")
    return outFile


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Map VAIK-K, HRD-D, and DFG-D from a kinase MSA to residue numbers"
    )
    parser.add_argument("alignment", help="FASTA (or Clustal) kinase-domain MSA")
    parser.add_argument("-out", required=True, help="output TSV")
    parser.add_argument("-fmt", default="fasta", choices=["fasta", "clustal", "a3m"])
    parser.add_argument("-chain", default="A", help="structure chain id written into the table")
    args = parser.parse_args(argv)

    from bioinformatics.sequence.msaIO import LoadMsa

    records = LoadMsa(args.alignment, fmt=args.fmt)
    columns = FindCatalyticColumns(records)
    print(
        "kinaseMotif: columns "
        f"VAIK-K={int(columns['vaikCol'])} "
        f"HRD-D={int(columns['hrdCol'])} "
        f"DFG-D={int(columns['dfgCol'])}"
    )
    WriteCatalyticResidueMap(records, args.out, chainId=args.chain)


if __name__ == "__main__":
    main()
