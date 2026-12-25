# RepeatUnitCheck

**String deduplication can call a polymer dataset clean when it is not.**

`*CCO*`, `*COC*` and `*OCC*` are one polymer written three ways. RepeatUnitCheck checks two-ended
PSMILES repeat units and gives each polymer a key that ignores where the chain was cut, which way it
was written, and whether the unit was doubled.

## Findings

| Dataset | Result |
|---|---|
| Open Polymer Challenge | No exact train/test overlap, yet **48 of 3,488** test polymers are already in the training files (20 differ only in stereo notation; 13 of the 48 have a released test label) |
| PolyMetriX Tg | In **108** of 7,367 rows, the canonical PSMILES is cut at a double or triple bond where the raw column is not, so H-capping it adds hydrogens that do not belong there |
| PolyOmics | **260** of 95,335 rows are a polymer that also appears written another way (stereo-only differences not counted) |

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
key: a ring has no start and no direction. Doubled units are reduced first. The key needs only RDKit.

Closing a repeat unit into a ring is an established idea: the Ramprasad group's
[canonicalize_psmiles](https://github.com/Ramprasad-Group/canonicalize_psmiles) uses it to rewrite a PSMILES
in canonical form. RepeatUnitCheck uses the ring only as a comparison key, for auditing datasets.

Scope: linear units with two attachment points. The key ignores stereochemistry and counter-ions, and keeps
isotopes. Compare only keys made with the same RDKit version.

## Reproduce

Put the datasets in `data/` ([PolyMetriX](https://zenodo.org/records/15783761),
[PolyOmics](https://huggingface.co/datasets/Kendrick921/PolyOmics),
[Open Polymer Challenge](https://www.kaggle.com/competitions/neurips-open-polymer-prediction-2025))
and run the scripts in `analysis/`.

## License

The code is BSD-3-Clause. Example structures and values in `results/`, `docs/` and `tests/` come from
[PolyMetriX](https://zenodo.org/records/15783761) (Kunchapu and Jablonka) and
[PolyOmics](https://huggingface.co/datasets/Kendrick921/PolyOmics) (RadonPy consortium), both
[CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/), and were reprocessed here. Open Polymer Challenge
data are not included, apart from a few quoted examples.
