# Audit of three public polymer datasets

RepeatUnitCheck 0.1.0, RDKit 2026.03.1. November 2026.

## Data

| Dataset | Source | Rows | Labels |
|---|---|---:|---|
| PolyMetriX curated Tg v6 | Zenodo 15783761, CC-BY-4.0 | 7,367 | Experimental Tg, merged from 9 sources |
| PolyOmics, general polymers | HF `Kendrick921/PolyOmics`, CC-BY-4.0 | 95,335 homopolymer rows | RadonPy MD: tg, density, Cp, refractive index |
| Open Polymer Challenge (OPC) | Kaggle competition files + released test set | 20,468 | Tg, FFV, Tc, Density, Rg |

## Method

Each record is parsed and its attachment points are checked. It then gets two keys:

- **Exact key:** the canonical PSMILES as written. Two rows share it only if they are the same string
  up to atom order.
- **Polymer key:** three copies of the unit are joined head to tail into a ring, and the ring's
  canonical SMILES is taken. The key does not depend on the cut position or the reading direction.
  Units that are an exact multiple of a smaller unit are reduced to that unit first. Stereochemistry is
  not part of the key.

A **hidden duplicate** is a set of rows that share a polymer key but not an exact key. These are
reported in two groups: rows that differ only in stereo notation, and rows that are written
differently (a different cut, direction or unit multiplicity).

## Open Polymer Challenge

This is the only one of the three datasets with published train and test splits.

**No training file and no test file share an exact string.** This holds for all 21 file pairs.
At the polymer level, however, **48 of 3,488 test polymers (1.4%)** already appear in the training
files:

| Kind | private | public | Total |
|---|---:|---:|---:|
| Different cut, direction, multiplicity or multiple-bond cut | 25 | 3 | **28 (0.8%)** |
| Stereo notation only (e.g. `N=N` vs `/N=N/`) | 18 | 2 | 20 (0.6%) |

Examples:

- `*NCC(C)(C)CC(C)CCNC(=O)c1ccc(C(*)=O)cc1` (test) and `*CCC(C)CC(C)(C)CNC(=O)c1ccc(C(=O)N*)cc1`
  (train): the same polyamide, read in the opposite direction and cut elsewhere.
- Tetrabromo- and tetrachloro-bisphenol A polycarbonate: `*OC(=O)Oc1c(Br)...` (test) and
  `*Oc1c(Br)...OC(*)=O` (dataset2 and dataset4).
- A doubled PES unit (test) and the single PES unit (train).

**Independent check.** A second method that does not use the polymer key searches the H-capped 4-mer
of one SMILES as a substructure of the 6-mer of the other, in both directions.
- It confirmed 24 of the 28 non-stereo cases.
- 3 cases have double-bond attachment points, so no oligomer could be built.
- 1 case is the doubled PES unit, which the check does not handle.
- All 4 were confirmed by hand.

**Labels.** No leaked polymer has the same property labelled in both train and test, so there is no
direct label leakage. The structure itself is in the training files, labelled with other properties
(mostly FFV or Tg). Multi-task models can use this.

**Within the training files** there are 739 hidden duplicate groups. 737 of them differ only in stereo
notation. String comparison misses 631 polymers that `train.csv` and `dataset2` share.

## PolyMetriX Tg

| Measure | Result |
|---|---:|
| Unparsable or out-of-profile rows | 0 |
| Repeated exact strings | 7 rows |
| Hidden duplicate groups | 4 (1 stereo-only, 3 rewritten: 6 rows, 0.08%) |
| Doubled units | 1 row |

**Canonical column moves the cut onto multiple bonds.**
- In 108 rows, the raw column (`PSMILES_not_canonicalize`) cuts the chain at single bonds, but the
  canonical `PSMILES` column cuts it at a double or triple bond. Example:
  `*C#Cc1cccc(C#C[SiH2]*)c1` becomes `[*]#C[SiH2]C#Cc1cccc(C#[*])c1`.
- The polymer is the same: in all 108 rows, the polymer key matches the raw column.
- Replacing `*` with H gives the wrong molecule in these rows. RDKit accepts `[H]#C` without an error
  and turns the terminal alkyne into a methyl group.
- As a result, the H-capped formula from the canonical column differs from the raw column in
  **114 rows (1.55%)**, e.g. C10H12Si instead of C10H8Si.
- In 1 further row, the two columns describe different molecules: the ether oxygen sits on a different
  carbon of the phthalazinone ring.

## PolyOmics

| Measure | Result |
|---|---:|
| Out-of-profile rows | 3 (isotope-labelled template stars) |
| Repeated exact strings | 16,959 rows (repeat simulations under identical conditions) |
| Hidden duplicate groups | 130 (61 stereo-only, 69 rewritten: 254 rows, 0.27%) |
| Doubled units | 104 rows (0.11%) |

Two further observations do not depend on RepeatUnitCheck; a simple grouping finds them:
- Across repeat simulations of the same string, the median Tg spread is 53 K.
- 3,052 of 56,064 Tg values (5.4%) are above 1000 K. The largest is above 250,000 K.

## Limits

- Stereochemistry is deliberately left out of the key. Some of the stereo-only groups may be
  genuinely different polymers.
- PolyMetriX lists names for only 199 rows, so names were not checked against structures.
- The rates are small. The consistent pattern across all three datasets is that exact-string
  deduplication reports no duplicates or leakage where polymer-level comparison does.
