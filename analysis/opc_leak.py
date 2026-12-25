"""OPC: classify hidden train/test leakage and confirm it with an independent method.

  py -X utf8 analysis/opc_leak.py   (first: py -X utf8 analysis/analyze_datasets.py opc)

The independent check does not use the macrocycle key: the H-capped 4-mer of A must be a
substructure of the 6-mer of B, and vice versa. Different cuts of the same infinite chain pass;
different polymers do not. This search is slow for symmetric polymers: allow an hour.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from repeatunitcheck.core import build_oligomer, read_unit  # noqa: E402

rows = pd.read_csv(ROOT / "results" / "opc_rows.csv", keep_default_na=False, low_memory=False)
ok = rows[(rows.polymer_key != "") & (rows.split != "competition/test")].copy()
ok["flat"] = ok.exact_key.map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False))
LABELS = ["Tg", "FFV", "Tc", "Density", "Rg"]
ok["Tc"] = ok.Tc.where(ok.Tc != "", ok.TC_mean)  # dataset1 names this column TC_mean

train = ok[ok.split.str.startswith("competition/")]
test = ok[ok.split.str.startswith("test/")]


def oligo(text: str, n: int) -> Chem.Mol | None:
    u = read_unit(text)
    try:
        return build_oligomer(u, n)[0]
    except Exception:
        return None


def same_chain(a: str, b: str) -> bool | None:
    ua, ub = read_unit(a), read_unit(b)
    a4, b6, b4, a6 = oligo(a, 4), oligo(b, 6), oligo(b, 4), oligo(a, 6)
    if None in (a4, b6, b4, a6):
        return None
    flat = lambda m: Chem.MolFromSmiles(Chem.MolToSmiles(m, isomericSmiles=False))  # noqa: E731
    a4, b6, b4, a6 = map(flat, (a4, b6, b4, a6))
    return b6.HasSubstructMatch(a4) and a6.HasSubstructMatch(b4)


leaks = []
train_keys = train.groupby("polymer_key")
for key, g in test.groupby("polymer_key"):
    if key not in train_keys.groups:
        continue
    tr = train_keys.get_group(key)
    t_in, tr_in = g.input.iloc[0], tr.input.iloc[0]
    if set(g.flat) & set(tr.flat):
        kind = "stereo_only"          # identical once stereo is removed
    else:
        kind = "rewriting"            # cut position / direction / multiplicity
    rec = {"test_split": g.split.iloc[0], "test": t_in, "train": tr_in,
           "train_files": sorted(tr.split.unique()), "kind": kind}
    if kind == "rewriting":
        rec["independent_check"] = same_chain(t_in, tr_in)
    for lab in LABELS:
        tv, rv = pd.to_numeric(g[lab], errors="coerce").dropna(), pd.to_numeric(tr[lab], errors="coerce").dropna()
        if len(tv):
            rec[f"test_{lab}"] = float(tv.mean())
        if len(rv):
            rec[f"train_{lab}"] = float(rv.mean())
    leaks.append(rec)

df = pd.DataFrame(leaks)
n_test = test.groupby("split").polymer_key.nunique().to_dict()
res = {
    "test_unique_polymers": n_test,
    "leaked_polymers": int(len(df)),
    "leaked_with_test_label": int(df[[c for c in df if c in {f"test_{x}" for x in LABELS}]].notna().any(axis=1).sum()),
    "by_split_kind": df.groupby(["test_split", "kind"]).size().to_dict() if len(df) else {},
    "independent_check_rewriting": df.loc[df.kind == "rewriting", "independent_check"].value_counts(dropna=False).to_dict(),
    "test_labels_present": {lab: int(df[f"test_{lab}"].notna().sum()) for lab in LABELS if f"test_{lab}" in df},
    "label_pairs": {lab: int((df.get(f"test_{lab}", pd.Series(dtype=float)).notna() &
                              df.get(f"train_{lab}", pd.Series(dtype=float)).notna()).sum()) for lab in LABELS},
    "examples_rewriting": df[df.kind == "rewriting"].head(12).to_dict("records"),
}
res["by_split_kind"] = {" / ".join(k): v for k, v in res["by_split_kind"].items()}
df.to_csv(ROOT / "results" / "opc_leaks.csv", index=False)
(ROOT / "results" / "opc_leaks.json").write_text(json.dumps(res, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(json.dumps({k: v for k, v in res.items() if k != "examples_rewriting"}, ensure_ascii=False, indent=1, default=str))
for r in res["examples_rewriting"]:
    print(r["independent_check"], "|", r["test"], "|", r["train"], "|", r["train_files"])
