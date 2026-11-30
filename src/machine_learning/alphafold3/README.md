# alphafold3

Open any `.py` file — the top docstring has purpose, when to use, and examples.

| File | Role | Main entry |
|------|------|------------|
| `inputAF3.py` | Build AF3 **input** JSON | `GenerateAf3InputJson` |
| `extractAF3.py` | Pull MSA + templates from finished job `*_data.json` | `ExtractMsaTemplate` |
| `plddtAF3.py` | Mean CA pLDDT over predicted CIFs | `PlotCAPlddt` |
| `msaAF3.py` | Pack / convert / jackhmmer MSA for custom inputs | `CustomMsa` |

Structures: `utils.parseFiles.LoadAf3`.

## Input JSON

`inputAF3.py` writes the file AlphaFold3 reads before a prediction. One protein chain looks like this:

```json
{
  "dialect": "alphafold3",
  "version": 1,
  "name": "job_noTemp",
  "modelSeeds": [0, 1],
  "sequences": [
    {
      "protein": {
        "id": "A",
        "sequence": "MKTFF...",
        "modifications": [],
        "unpairedMsa": null,
        "pairedMsa": null,
        "templates": []
      }
    },
    {"ligand": {"id": ["L"], "ccdCodes": ["UD2"]}}
  ]
}
```

`unpairedMsa` is the homolog alignment for that chain. `pairedMsa` lines up the same organism across chains, so a single protein leaves it empty. `templates` is a list of mmCIF hits (`mmcif` or `mmcifPath`, plus `queryIndices` and `templateIndices`).

| You want | Set this |
|---|---|
| AF3 builds the MSA (`af3MSA`) | `unpairedMsa` and `pairedMsa` are `null` |
| No MSA (`noMSA`) | both are `""` |
| Your A3M (`customMSA`) | `unpairedMsa` is the A3M, `pairedMsa` is `""` |
| AF3 finds templates (`af3Temp`) | `templates` is `null` |
| Template-free (`noTemp`) | `templates` is `[]` |
| Your structures (`userTemp`) | `templates` is that list |

Pass `msa` and `template` to `GenerateAf3InputJson`. `GenerateAf3Conditions` writes every pair you ask for. The default four are AF3 MSA or no MSA, each with AF3 templates or none. Filenames leave out `af3MSA` and `af3Temp`: if the name does not say `noMSA` or `customMSA`, AlphaFold3 builds the MSA, and if it does not say `noTemp` or `userTemp`, AlphaFold3 searches for templates. `{name}.json` is both defaults. `{name}_noTemp.json` is the AF3 MSA with no templates. `{name}_noMSA_noTemp.json` sets both exceptions. The JSON `name` matches that stem.

```python
from machine_learning.alphafold3 import GenerateAf3Conditions, GenerateAf3InputJson

GenerateAf3Conditions(
    name="B3GALNT1",
    modelSeeds=[0, 1],
    sequence="MKTFF...",
    outDir="json",
    ligand="UD2",
)

GenerateAf3InputJson(
    name="B3GALNT1_customMSA_userTemp",
    modelSeeds=[0],
    sequence=sequence,
    outputFile="json/B3GALNT1_customMSA_userTemp.json",
    msa="customMSA",
    unpairedMsa=a3m,
    template="userTemp",
    templates=[{
        "mmcifPath": "hit.cif",
        "queryIndices": [0, 1, 2],
        "templateIndices": [5, 6, 7],
    }],
    ligand="UD2",
)
```

```python
from machine_learning.alphafold3 import (
    GenerateAf3InputJson, ExtractMsaTemplate, PlotCAPlddt,
)

ExtractMsaTemplate("./af3_job", outDir="./af3_features", chainId="A")
```

```bash
python -m machine_learning.alphafold3.extractAF3 extract -dir ./af3_job -out ./af3_features -chain A
python -m machine_learning.alphafold3.plddtAF3 -dir ./af3_job -sel "protein and name CA" -out plddt.png
```
