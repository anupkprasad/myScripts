#!/usr/bin/env python3
"""
inputAF3 — build AlphaFold3 *input* JSON before running a prediction.

When to use
    You have a sequence (and optional PTMs / ligand / custom MSA) and need a
    job JSON that AF3 can read. Official fields:
    https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md

Public API
    GenerateAf3InputJson(...)           one job, one MSA × template condition
    GenerateAf3Conditions(...)          one JSON per condition, named by tag
    GenerateMultichainAf3InputJson(...) multi-chain complex
    ConditionLabel(msa, template)       tag such as noMSA_noTemp

MSA (unpairedMsa / pairedMsa)
    af3MSA      both fields null. AF3 builds the MSA.
    noMSA       both fields "". Query sequence only.
    customMSA   your A3M in unpairedMsa; pairedMsa is "" unless you set it.

Templates
    af3Temp     templates null. AF3 searches for templates.
    noTemp      templates []. Template-free.
    userTemp    templates is your list of mmCIF hits.

Filenames omit the AF3 defaults. No ``noMSA`` or ``customMSA`` means ``af3MSA``.
No ``noTemp`` or ``userTemp`` means ``af3Temp``. So the plain name is AF3 MSA
and AF3 templates; ``noTemp`` is AF3 MSA without templates; ``noMSA_noTemp``
sets both exceptions.

Related modules
    msaAF3.CustomMsa     → pack a local A3M into unpairedMsa string
    extractAF3           → pull MSA/templates *after* a finished AF3 job
    utils.parseFiles.LoadAf3 → load predicted CIFs

Example
    from machine_learning.alphafold3 import GenerateAf3Conditions, CustomMsa

    # Four jobs: AF3 MSA or no MSA, each with AF3 templates or none.
    GenerateAf3Conditions(
        name="B3GALNT1",
        modelSeeds=list(range(200)),
        sequence="VNWMY...",
        outDir="json",
        ligand="UD2",
    )
    # writes B3GALNT1.json,            B3GALNT1_noTemp.json,
    #        B3GALNT1_noMSA.json,        B3GALNT1_noMSA_noTemp.json

    # One job: your MSA, template-free.
    seq, a3m = CustomMsa("query.a3m")
    GenerateAf3InputJson(
        name="B3GALNT1_customMSA_noTemp",
        modelSeeds=[0],
        sequence=seq,
        outputFile="json/B3GALNT1_customMSA_noTemp.json",
        msa="customMSA",
        unpairedMsa=a3m,
        template="noTemp",
        ligand="UD2",
    )
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Union

PathLike = Union[str, Path]


def _formatPtms(ptmList: Optional[Sequence[dict]]) -> List[dict]:
    if not ptmList:
        return []
    return [{"ptmType": ptm["type"], "ptmPosition": ptm["position"]} for ptm in ptmList]


# Internal mode → filename tag. AF3 itself uses null / "" / a list.
MSA_MODES = {
    "af3": "af3MSA",
    "af3msa": "af3MSA",
    "none": "noMSA",
    "no": "noMSA",
    "nomsa": "noMSA",
    "custom": "customMSA",
    "custommsa": "customMSA",
}
TEMPLATE_MODES = {
    "af3": "af3Temp",
    "af3temp": "af3Temp",
    "none": "noTemp",
    "no": "noTemp",
    "notemp": "noTemp",
    "free": "noTemp",
    "user": "userTemp",
    "custom": "userTemp",
    "usertemp": "userTemp",
    "customtemp": "userTemp",
}


def _canon(value: str, table: dict, what: str) -> str:
    key = str(value).strip().lower()
    if key not in table:
        known = ", ".join(sorted(set(table.values())))
        raise ValueError(f"{what} must be one of {known}; got {value!r}")
    label = table[key]
    return {"af3MSA": "af3", "noMSA": "none", "customMSA": "custom",
            "af3Temp": "af3", "noTemp": "none", "userTemp": "user"}[label]


def _resolveMsa(
    msa: Optional[str],
    unpairedMsa: Optional[str],
    pairedMsa: Optional[str],
) -> tuple:
    """Return ``(unpairedMsa, pairedMsa)`` for an AF3 protein chain.

    ``msa`` selects a standard condition. These names are equivalent:

    * ``"af3"`` / ``"af3MSA"`` — both fields stay unset (JSON ``null``).
      AF3 builds the MSA.
    * ``"none"`` / ``"noMSA"`` — both fields are ``""``. The model sees only
      the query.
    * ``"custom"`` / ``"customMSA"`` — ``unpairedMsa`` is the supplied A3M.
      ``pairedMsa`` defaults to ``""``.

    With ``msa=None``, pass both fields or neither. AF3 rejects a chain that
    sets only one of them.
    """
    if msa is None:
        if (unpairedMsa is None) != (pairedMsa is None):
            raise ValueError(
                "unpairedMsa and pairedMsa must both be set or both be left unset"
            )
        return unpairedMsa, pairedMsa

    mode = _canon(msa, MSA_MODES, "msa")
    if mode == "af3":
        if unpairedMsa not in (None, "") or pairedMsa not in (None, ""):
            raise ValueError("msa='af3MSA' builds the MSA; do not also pass one")
        return None, None
    if mode == "none":
        if unpairedMsa not in (None, "") or pairedMsa not in (None, ""):
            raise ValueError("msa='noMSA' is MSA-free; do not also pass an MSA")
        return "", ""
    if not unpairedMsa:
        raise ValueError("msa='customMSA' requires unpairedMsa")
    return unpairedMsa, "" if pairedMsa is None else pairedMsa


def _checkUserTemplates(templates: Optional[List]) -> List:
    if not templates:
        raise ValueError(
            "template='userTemp' requires templates=[{mmcif or mmcifPath, "
            "queryIndices, templateIndices}, ...]"
        )
    checked = []
    for i, item in enumerate(templates):
        if not isinstance(item, dict):
            raise ValueError(f"templates[{i}] must be a dict")
        if "mmcif" not in item and "mmcifPath" not in item:
            raise ValueError(f"templates[{i}] needs mmcif or mmcifPath")
        query = item.get("queryIndices")
        hit = item.get("templateIndices")
        if not isinstance(query, (list, tuple)) or not isinstance(hit, (list, tuple)):
            raise ValueError(f"templates[{i}] needs queryIndices and templateIndices")
        if len(query) != len(hit):
            raise ValueError(f"templates[{i}] index lists must be the same length")
        checked.append(dict(item))
    return checked


def _resolveTemplate(template: Optional[str], templates: Optional[List]):
    """Return the JSON ``templates`` value.

    * ``"af3"`` / ``"af3Temp"`` — ``null``. AF3 searches for templates.
    * ``"none"`` / ``"noTemp"`` — ``[]``. Template-free.
    * ``"user"`` / ``"userTemp"`` — the caller's template list.

    With ``template=None``, ``templates`` keeps that same meaning: ``None``
    searches, ``[]`` is template-free, and a list is user-provided.
    """
    if template is None:
        return templates
    mode = _canon(template, TEMPLATE_MODES, "template")
    if mode == "af3":
        if templates not in (None, []):
            raise ValueError("template='af3Temp' searches; do not also pass templates")
        return None
    if mode == "none":
        if templates not in (None, []):
            raise ValueError("template='noTemp' is template-free; do not also pass templates")
        return []
    return _checkUserTemplates(templates)


def ConditionLabel(msa: Optional[str] = None, template: Optional[str] = None) -> str:
    """Filename tag such as ``noMSA_noTemp`` or ``noTemp``.

    ``af3MSA`` and ``af3Temp`` are the defaults, so they are left out of the
    name. Pass one side or both. Remaining tags are joined with ``_``, MSA
    first. Both defaults return an empty string.
    """
    if msa is None and template is None:
        raise ValueError("pass msa and/or template")
    parts = []
    if msa is not None:
        mode = _canon(msa, MSA_MODES, "msa")
        if mode != "af3":
            parts.append({"none": "noMSA", "custom": "customMSA"}[mode])
    if template is not None:
        mode = _canon(template, TEMPLATE_MODES, "template")
        if mode != "af3":
            parts.append({"none": "noTemp", "user": "userTemp"}[mode])
    return "_".join(parts)


def GenerateAf3InputJson(
    name: str,
    modelSeeds: List[int],
    sequence: str,
    outputFile: PathLike,
    ptms: Optional[List[dict]] = None,
    unpairedMsa: Optional[str] = None,
    pairedMsa: Optional[str] = None,
    templates: Optional[List] = None,
    chainId: str = "A",
    ligand: Optional[str] = None,
    msa: Optional[str] = None,
    template: Optional[str] = None,
):
    """
    Write a single-chain (optional ligand) AlphaFold3 input JSON.

    PTMs: ``[{"type": "SEP", "position": 11}, ...]`` (1-based).
    ``msa``: ``af3MSA`` builds the MSA, ``noMSA`` is query-only, ``customMSA``
    uses ``unpairedMsa``. ``template``: ``af3Temp`` searches, ``noTemp`` is
    template-free, ``userTemp`` uses ``templates``. A ligand CCD code is
    written as chain L and also adds two Mg ions.
    """
    unpairedMsa, pairedMsa = _resolveMsa(msa, unpairedMsa, pairedMsa)
    templates = _resolveTemplate(template, templates)
    ptmBlock = _formatPtms(ptms or [])
    protein = {
        "id": chainId,
        "sequence": sequence,
        "modifications": ptmBlock,
        "unpairedMsa": unpairedMsa,
        "pairedMsa": pairedMsa,
        "templates": templates,
    }
    sequences = [{"protein": protein}]
    if ligand:
        sequences.extend(
            [
                {"ligand": {"id": ["L"], "ccdCodes": [ligand]}},
                {"ligand": {"id": ["I"], "ccdCodes": ["MG"]}},
                {"ligand": {"id": ["J"], "ccdCodes": ["MG"]}},
            ]
        )

    af3Input = {
        "dialect": "alphafold3",
        "version": 1,
        "name": name,
        "sequences": sequences,
        "modelSeeds": modelSeeds,
    }
    outPath = Path(outputFile).expanduser().resolve()
    outPath.parent.mkdir(parents=True, exist_ok=True)
    with open(outPath, "w") as fh:
        json.dump(af3Input, fh, indent=2)
    print(f"inputAF3: wrote {outPath}")
    return outPath


def GenerateMultichainAf3InputJson(
    name: str,
    modelSeeds: List[int],
    sequence: List[str],
    outputFile: PathLike,
    ptms: Optional[List] = None,
    unpairedMsa: Optional[str] = None,
    pairedMsa: Optional[str] = None,
    templates: Optional[List] = None,
    chainId: Optional[List[str]] = None,
    msa: Optional[str] = None,
    template: Optional[str] = None,
):
    """
    Write a multi-chain AlphaFold3 input JSON.

    ptms: per-chain list-of-lists, or a flat list applied to every chain (legacy).
    MSA fields are attached to the first chain only (AF3 convention for complexes).
    ``msa`` and ``template`` use the same names as ``GenerateAf3InputJson``.
    """
    unpairedMsa, pairedMsa = _resolveMsa(msa, unpairedMsa, pairedMsa)
    templates = _resolveTemplate(template, templates)
    if chainId is None:
        chainId = [chr(ord("A") + i) for i in range(len(sequence))]
    if len(chainId) != len(sequence):
        raise ValueError("chainId length must match sequence length")

    if ptms is None:
        ptmBlocks = [[] for _ in sequence]
    elif ptms and isinstance(ptms[0], dict):
        formatted = _formatPtms(ptms)
        ptmBlocks = [formatted for _ in sequence]
    else:
        ptmBlocks = [_formatPtms(chainPtms) for chainPtms in ptms]

    if len(ptmBlocks) != len(sequence):
        raise ValueError(
            f"ptms length ({len(ptmBlocks)}) must match sequence length ({len(sequence)})"
        )

    sequencesBlock = []
    for i, (cid, seq) in enumerate(zip(chainId, sequence)):
        protein: Dict = {
            "id": cid,
            "sequence": seq,
            "modifications": ptmBlocks[i],
            "templates": templates,
        }
        if i == 0:
            protein["unpairedMsa"] = unpairedMsa
            protein["pairedMsa"] = pairedMsa
        sequencesBlock.append({"protein": protein})

    af3Input = {
        "dialect": "alphafold3",
        "version": 1,
        "name": name,
        "sequences": sequencesBlock,
        "modelSeeds": modelSeeds,
    }
    outPath = Path(outputFile).expanduser().resolve()
    outPath.parent.mkdir(parents=True, exist_ok=True)
    with open(outPath, "w") as fh:
        json.dump(af3Input, fh, indent=2)
    print(f"inputAF3: wrote {outPath}")
    return outPath


def _modeList(value, canon_table: dict, what: str) -> List[str]:
    if isinstance(value, str):
        value = [value]
    return [_canon(item, canon_table, what) for item in value]


def GenerateAf3Conditions(
    name: str,
    modelSeeds: List[int],
    sequence: str,
    outDir: PathLike,
    msa: Sequence[str] = ("af3", "none"),
    template: Sequence[str] = ("af3", "none"),
    unpairedMsa: Optional[str] = None,
    pairedMsa: Optional[str] = None,
    templates: Optional[List] = None,
    ptms: Optional[List[dict]] = None,
    chainId: str = "A",
    ligand: Optional[str] = None,
) -> List[Path]:
    """Write one JSON per MSA × template condition.

    Default grid is the four jobs that need no extra alignment or structure:
    ``af3MSA``/``noMSA`` × ``af3Temp``/``noTemp``. Add ``"customMSA"`` to
    ``msa`` and pass ``unpairedMsa``. Add ``"userTemp"`` to ``template`` and
    pass ``templates``.

    Each file is ``{name}.json`` when both sides are the AF3 defaults, and
    ``{name}_{tag}.json`` otherwise. The tag lists only the exceptions:
    ``noTemp`` means AF3 MSA and no templates; ``noMSA_noTemp`` sets both.
    The JSON ``name`` matches that filename stem.
    """
    msaModes = _modeList(msa, MSA_MODES, "msa")
    templateModes = _modeList(template, TEMPLATE_MODES, "template")
    folder = Path(outDir).expanduser().resolve()
    written = []
    for msaMode in msaModes:
        for templateMode in templateModes:
            label = ConditionLabel(msaMode, templateMode)
            job = f"{name}_{label}" if label else name
            written.append(
                GenerateAf3InputJson(
                    name=job,
                    modelSeeds=modelSeeds,
                    sequence=sequence,
                    outputFile=folder / f"{job}.json",
                    ptms=ptms,
                    unpairedMsa=unpairedMsa if msaMode == "custom" else None,
                    pairedMsa=pairedMsa if msaMode == "custom" else None,
                    templates=templates if templateMode == "user" else None,
                    chainId=chainId,
                    ligand=ligand,
                    msa=msaMode,
                    template=templateMode,
                )
            )
    return written


def _mapLegacyKwargs(kwargs: dict) -> dict:
    alias = {
        "model_seeds": "modelSeeds",
        "output_file": "outputFile",
        "PTMs": "ptms",
        "unpaired_msa": "unpairedMsa",
        "paired_msa": "pairedMsa",
        "chainID": "chainId",
    }
    out = dict(kwargs)
    for old, new in alias.items():
        if old in out and new not in out:
            out[new] = out.pop(old)
    return out


def generateAF3InputJson(*args, **kwargs):
    return GenerateAf3InputJson(*args, **_mapLegacyKwargs(kwargs))


def generateMultichainAF3InputJson(*args, **kwargs):
    return GenerateMultichainAf3InputJson(*args, **_mapLegacyKwargs(kwargs))


USAGE = """
inputAF3 — AlphaFold3 input JSON

Filename tags omit the AF3 defaults (af3MSA, af3Temp).
Exceptions:   noMSA  customMSA  noTemp  userTemp
Examples:     B3GALNT1.json  B3GALNT1_noTemp.json  B3GALNT1_noMSA_noTemp.json

GenerateAf3Conditions(name, modelSeeds, sequence, outDir, ligand=...)
    writes the four jobs that need no extra MSA or structure.

GenerateAf3InputJson(..., msa="customMSA", unpairedMsa=a3m, template="noTemp")
    writes one job. User templates need template="userTemp" and templates=[...].
"""


if __name__ == "__main__":
    print(USAGE)
