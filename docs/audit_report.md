# Audit of three public polymer datasets

RepeatUnitCheck 0.1.0, RDKit 2026.03.1. December 2026.

## Data

| Dataset | Source | Rows | Labels |
|---|---|---:|---|
| PolyMetriX curated Tg v6 | Zenodo 15783761, CC-BY-4.0 | 7,367 | Experimental Tg, curated from 9 sources |
| PolyOmics, general polymers | HF `Kendrick921/PolyOmics`, CC-BY-4.0 | 95,335 rows without a copolymer type | RadonPy MD: tg, density, Cp, refractive index |
| Open Polymer Challenge (OPC) | Kaggle competition files + released test set | 20,468 | Tg, FFV, Tc, Density, Rg (simulated; `dataset2` has SMILES only) |

## Method

Each record is parsed and its attachment points are checked. It then gets two keys:

- **Exact key:** the canonical PSMILES as written. Two rows share it only if they are the same string
  up to atom order.
- **Polymer key:** three copies of the unit are joined head to tail into a ring, and the ring's
  canonical SMILES is taken. The key does not depend on the cut position or the reading direction.
  Units that are an exact multiple of a smaller unit are reduced to that unit first. Stereochemistry and
  counter-ions are not part of the key; isotopes are.

A **hidden duplicate** is a set of rows that share a polymer key but not an exact key. These are
reported in two groups: rows that differ only in stereo notation, and rows that are written
differently (a different cut, direction or unit multiplicity).

## Open Polymer Challenge

This is the only one of the three datasets with published train and test splits.

**No training file shares an exact string with a released test file.** This holds for all 10 pairs. At the
polymer level, however, **48 of 3,488 test polymers (1.4%)** already appear in the training files (13 test
rows could not be given a key and are not counted):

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
(mostly FFV or Tg). Multi-task models can use this. Only 13 of the 48 polymers have any label in the
released test files.

**Within the training files** there are 739 hidden duplicate groups. 737 of them differ only in stereo
notation. String comparison misses 631 polymers that `train.csv` and `dataset2` share; all 631
differ only in stereo notation.

## PolyMetriX Tg

| Measure | Result |
|---|---:|
| Unparsable or out-of-profile rows | 0 |
| Repeats of the same exact key | 7 rows |
| Hidden duplicate groups | 4 (1 stereo-only, 3 rewritten: 6 rows, 0.08%) |
| Doubled units | 1 row |

**Canonical column moves the cut onto multiple bonds.**
- In 108 rows, the raw column (`PSMILES_not_canonicalize`) cuts the chain at single bonds, but the
  canonical `PSMILES` column cuts it at a double or triple bond. Example:
  `*C#Cc1cccc(C#C[SiH2]*)c1` becomes `[*]#C[SiH2]C#Cc1cccc(C#[*])c1`.
- The polymer is the same: in all 108 rows, the polymer key matches the raw column.
- Replacing `*` with H gives the wrong molecule in these rows. RDKit accepts `[H]#C` without an error
  and turns the terminal alkyne into a methyl group.
- As a result, the H-capped canonical unit has 2 extra hydrogens (double bond, 105 rows) or 4 (triple
  bond, 3 rows), e.g. C10H12Si instead of C10H8Si.
- The H-capped formula differs between the two columns in **114 rows (1.55%)**: these 108, 5 rows where
  the raw column is the one cut at a double bond, and 1 row where `*CC*` was shortened to `*C*`.
- The polymer key is the same in both columns for all 7,367 rows, so the canonical column keeps the
  connectivity of the polymer. It does lose some stereo notation: in 366 rows it specifies fewer E/Z
  double bonds than the raw column.

## PolyOmics

| Measure | Result |
|---|---:|
| Out-of-profile rows | 3 (branched templates with 5 attachment points) |
| Repeats of the same exact key | 16,959 rows (mostly repeat simulations at the same temperature and pressure; software version or tacticity setting can differ) |
| Hidden duplicate groups | 131 (61 stereo-only, 70 rewritten: 260 rows, 0.27%) |
| Units that are a multiple of a smaller unit | 105 rows (0.11%): 100 doubled, 4 tripled, 1 quadrupled |

Two further observations do not depend on RepeatUnitCheck; a simple grouping finds them:
- Across repeat simulations of the same string, the median Tg spread is 54 K.
- 3,052 of 56,064 Tg values (5.4%) are above 1000 K. The largest is above 1,000,000 K.

## Limits

- Stereochemistry is deliberately left out of the key. Some of the stereo-only groups may be
  genuinely different polymers.
- PolyMetriX lists names for only 199 rows, so names were not checked against structures.
- The key is an RDKit canonical SMILES, so its text can change between RDKit versions. For the 21,412
  distinct PolyMetriX and OPC units, RDKit 2026.03.1 and 2026.09.3 gave different text for 1 unit and
  the same groups of duplicates.
- The rates are small. In all three datasets, polymer-level comparison finds duplicates that exact-string
  comparison misses. Most of those in the OPC training files differ only in stereo notation.
