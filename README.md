# RepeatUnitCheck

**String deduplication can call a polymer dataset clean when it is not.**

`*CCO*`, `*COC*` and `*OCC*` are one polymer written three ways. RepeatUnitCheck checks two-ended
PSMILES repeat units and gives each polymer a key that ignores where the chain was cut, which way it
was written, and whether the unit was doubled.

## Findings

| Dataset | Result |
|---|---|
| Open Polymer Challenge | No exact train/test overlap, yet **48 of 3,488** test polymers are already in the training files |
| PolyMetriX Tg | In **114** rows, H-capping the canonical PSMILES gives a different molecule than the raw column |
| PolyOmics | **254** of 95,335 rows are a polymer that also appears written another way |

Details: [docs/audit_report.md](docs/audit_report.md)

## Quick start

```bash
py -m pip install -e ".[test]"
ruc-audit train.csv test.csv --smiles-col SMILES --out results/mydata
```

```python
from repeatunitcheck import read_unit, polymer_key

polymer_key(read_unit("*CCO*")) == polymer_key(read_unit("*COC*"))   # True
```

On macOS and Linux, use `python3` instead of `py`.

## How it works

Three copies of the unit are joined head to tail into a ring. The canonical SMILES of that ring is the
key: a ring has no start and no direction. Doubled units are reduced first. RDKit only.

Scope: linear units with two attachment points. Stereochemistry is not part of the key.

## Reproduce

Put the datasets in `data/` ([PolyMetriX](https://zenodo.org/records/15783761),
[PolyOmics](https://huggingface.co/datasets/Kendrick921/PolyOmics),
[Open Polymer Challenge](https://www.kaggle.com/competitions/neurips-open-polymer-prediction-2025))
and run the scripts in `analysis/`.

## License

BSD-3-Clause
