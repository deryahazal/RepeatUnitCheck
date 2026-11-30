"""Dataset audits: PolyMetriX Tg, PolyOmics and the Open Polymer Challenge.

  py -X utf8 analysis/analyze_datasets.py polymetrix
  py -X utf8 analysis/analyze_datasets.py polyomics
  py -X utf8 analysis/analyze_datasets.py cross
  py -X utf8 analysis/analyze_datasets.py opc

Outputs are written to results/.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from repeatunitcheck.audit import audit_frame, summarize  # noqa: E402

DATA, OUT = ROOT / "data", ROOT / "results"
OUT.mkdir(exist_ok=True)


def save(name: str, obj: dict) -> None:
    (OUT / f"{name}.json").write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=str), encoding="utf-8")


def polymetrix() -> None:
    cols = ["PSMILES", "PSMILES_not_canonicalize", "meta.polymer", "labels.Exp_Tg(K)", "meta.source",
            "meta.num_of_points", "meta.std", "meta.reliability"]
    df = pd.read_csv(DATA / "polymetrix_tg.csv", usecols=cols)
    t0 = time.time()
    canon = audit_frame(df, "PSMILES")
    raw = audit_frame(df, "PSMILES_not_canonicalize")
    print(f"audit: {time.time() - t0:.1f}s")
    canon["split"] = "all"
    canon["Tg"] = df["labels.Exp_Tg(K)"].values
    summ = summarize(canon, ["Tg"])

    # 1) Does the published canonical column describe the same polymer as the raw column?
    both = (canon.polymer_key != "") & (raw.polymer_key != "")
    changed = both & (canon.polymer_key != raw.polymer_key)
    fid = {
        "rows": len(df),
        "canon_valid": int((canon.polymer_key != "").sum()),
        "raw_valid": int((raw.polymer_key != "").sum()),
        "raw_ok_canon_invalid": int(((raw.polymer_key != "") & (canon.polymer_key == "")).sum()),
        "canon_ok_raw_invalid": int(((canon.polymer_key != "") & (raw.polymer_key == "")).sum()),
        "identity_changed": int(changed.sum()),
        "examples_changed": [
            {"raw": r, "canon": c, "Tg": t} for r, c, t in
            df.loc[changed, ["PSMILES_not_canonicalize", "PSMILES", "labels.Exp_Tg(K)"]].head(12).values.tolist()
        ],
        "canon_status_when_raw_ok": canon.loc[(raw.polymer_key != "") & (canon.polymer_key == ""),
                                              ["graph_status", "profile_status"]].value_counts().to_dict(),
        "canon_flag_counts": summ["flags"],
        "raw_flag_counts": summarize(raw.assign(split="all"), [])["flags"],
    }
    fid["canon_status_when_raw_ok"] = {" / ".join(k): v for k, v in fid["canon_status_when_raw_ok"].items()}

    # 2) Duplicates and Tg conflicts from the raw column (independent of canonical-column issues)
    raw["split"] = "all"
    raw["Tg"] = df["labels.Exp_Tg(K)"].values
    raw["source"] = df["meta.source"].values
    rsum = summarize(raw, ["Tg"])
    ok = raw[raw.polymer_key != ""]
    groups = ok.groupby("polymer_key")
    dup = groups.filter(lambda g: len(g) > 1)
    spread = dup.groupby("polymer_key").Tg.agg(lambda s: s.max() - s.min())
    rsum["tg_spread_K"] = {
        "groups": int(len(spread)),
        "records_in_groups": int(len(dup)),
        "ge_10K": int((spread >= 10).sum()), "ge_25K": int((spread >= 25).sum()), "ge_50K": int((spread >= 50).sum()),
        "median": float(spread.median()) if len(spread) else None,
    }
    rsum["dup_sources"] = dup.groupby("polymer_key").source.agg(lambda s: "+".join(sorted(set(s)))).value_counts().head(10).to_dict()
    rsum["names_present"] = int(df["meta.polymer"].notna().sum())
    rsum["review_by_reliability"] = pd.crosstab(raw.review.str.len() > 0, df["meta.reliability"]).to_dict()

    canon.to_csv(OUT / "polymetrix_canon_rows.csv", index=False)
    raw.to_csv(OUT / "polymetrix_raw_rows.csv", index=False)
    save("polymetrix_canon_fidelity", fid)
    save("polymetrix_raw_summary", rsum)
    print(json.dumps({"fidelity": {k: v for k, v in fid.items() if k != "examples_changed"},
                      "raw": {k: v for k, v in rsum.items() if k not in ("hidden_examples", "labels")},
                      "raw_tg": rsum["labels"]}, ensure_ascii=False, indent=1, default=str))


def polyomics() -> None:
    cols = ["UUID", "smiles_list", "smiles_1", "copoly_type", "tg", "density", "Cp", "refractive_index", "polymer_class"]
    df = pd.read_csv(DATA / "polyomics_general.csv", usecols=cols, low_memory=False)
    homo = df[df.copoly_type.isna()].reset_index(drop=True)
    print("rows", len(df), "homopolymers", len(homo))
    t0 = time.time()
    rows = audit_frame(homo, "smiles_1")
    print(f"audit: {time.time() - t0:.1f}s")
    rows["split"] = "all"
    labs = ["tg", "density", "Cp", "refractive_index"]
    for c in labs:
        rows[c] = pd.to_numeric(homo[c], errors="coerce").values
    summ = summarize(rows, labs)
    rows.to_csv(OUT / "polyomics_rows.csv", index=False)
    save("polyomics_summary", summ)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("hidden_examples",)}, ensure_ascii=False, indent=1, default=str))


def cross() -> None:
    a = pd.read_csv(OUT / "polymetrix_raw_rows.csv", keep_default_na=False)
    b = pd.read_csv(OUT / "polyomics_rows.csv", keep_default_na=False)
    a, b = a[a.polymer_key != ""], b[b.polymer_key != ""]
    ka, kb = set(a.polymer_key), set(b.polymer_key)
    ea, eb = set(a.exact_key), set(b.exact_key)
    shared = ka & kb
    only_via_key = [k for k in shared if not (set(a[a.polymer_key == k].exact_key) & set(b[b.polymer_key == k].exact_key))]
    res = {"polymetrix_polymers": len(ka), "polyomics_polymers": len(kb), "shared_polymers": len(shared),
           "shared_exact_strings": len(ea & eb), "shared_only_after_key": len(only_via_key),
           "examples": [{"polymetrix": a[a.polymer_key == k].input.iloc[0], "polyomics": b[b.polymer_key == k].input.iloc[0]}
                        for k in only_via_key[:10]]}
    save("cross_overlap", res)
    print(json.dumps(res, ensure_ascii=False, indent=1))


OPC_LABELS = ["Tg", "FFV", "Tc", "Density", "Rg", "TC_mean"]


def opc() -> None:
    """Open Polymer Challenge: every CSV under data/opc/; each file is a split."""
    root = DATA / "opc"
    frames = []
    for f in sorted(root.rglob("*.csv")):
        df = pd.read_csv(f)
        smi = next((c for c in df.columns if c.lower() == "smiles"), None)
        if smi is None:
            print("no SMILES column, skipped:", f.relative_to(root))
            continue
        df = df.rename(columns={smi: "SMILES"})
        df["split"] = str(f.relative_to(root).with_suffix("")).replace("\\", "/")
        frames.append(df[["SMILES", "split"] + [c for c in OPC_LABELS if c in df.columns]])
        print(f"{df['split'].iloc[0]}: {len(df)} rows, labels {[c for c in OPC_LABELS if c in df.columns]}")
    df = pd.concat(frames, ignore_index=True)
    labels = [c for c in OPC_LABELS if c in df.columns]
    t0 = time.time()
    rows = audit_frame(df, "SMILES")
    print(f"audit: {time.time() - t0:.1f}s")
    rows["split"] = df["split"].values
    for lab in labels:
        rows[lab] = pd.to_numeric(df[lab], errors="coerce").values
    summ = summarize(rows, labels)

    ok = rows[rows.polymer_key != ""]
    splits = sorted(ok.split.unique())
    pairs = []
    for i, a in enumerate(splits):
        for b in splits[i + 1:]:
            A, B = ok[ok.split == a], ok[ok.split == b]
            ke, kp = set(A.exact_key) & set(B.exact_key), set(A.polymer_key) & set(B.polymer_key)
            only_key = [k for k in kp if not (set(A[A.polymer_key == k].exact_key) & set(B[B.polymer_key == k].exact_key))]
            entry = {"a": a, "b": b, "a_polymers": int(A.polymer_key.nunique()), "b_polymers": int(B.polymer_key.nunique()),
                     "shared_exact": len(ke), "shared_polymer": len(kp), "shared_only_via_key": len(only_key),
                     "examples_only_via_key": [{"a": A[A.polymer_key == k].input.iloc[0], "b": B[B.polymer_key == k].input.iloc[0]}
                                               for k in only_key[:8]]}
            # if a polymer is labelled in both splits, how well do the values agree?
            for lab in labels:
                ma = A.dropna(subset=[lab]).groupby("polymer_key")[lab].mean()
                mb = B.dropna(subset=[lab]).groupby("polymer_key")[lab].mean()
                common = ma.index.intersection(mb.index)
                if len(common):
                    diff = (ma[common] - mb[common]).abs()
                    entry[f"{lab}_both_labelled"] = int(len(common))
                    entry[f"{lab}_median_absdiff"] = float(diff.median())
                    entry[f"{lab}_max_absdiff"] = float(diff.max())
            pairs.append(entry)
    summ["split_pairs"] = pairs
    rows.to_csv(OUT / "opc_rows.csv", index=False)
    save("opc_summary", summ)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("hidden_examples",)}, ensure_ascii=False, indent=1, default=str))


if __name__ == "__main__":
    {"polymetrix": polymetrix, "polyomics": polyomics, "cross": cross, "opc": opc}[sys.argv[1]]()
