"""Audit one or more polymer CSV files.

Example (`ruc-audit` once installed, otherwise `py -X utf8 -m repeatunitcheck.audit`):
  ruc-audit data/train.csv data/test.csv --smiles-col SMILES --labels Tg FFV --out results/opc

Each file is a split; a polymer that appears in more than one split is reported as leakage.
Outputs: <out>_rows.csv (one verdict per row), <out>_summary.json (counts, duplicate groups, label conflicts).
"""
from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from pathlib import Path

import pandas as pd

from .core import audit_record


def audit_frame(df: pd.DataFrame, smiles_col: str) -> pd.DataFrame:
    cache: dict[str, dict] = {}
    rows = []
    for text in df[smiles_col].astype("string").fillna(""):
        if text not in cache:
            cache[text] = audit_record(text)
        rows.append(cache[text])
    out = pd.DataFrame(rows)
    for col in ("flags", "review"):
        out[col] = out[col].map(lambda xs: ";".join(xs))
    return out


def summarize(rows: pd.DataFrame, labels: list[str]) -> dict:
    n = len(rows)
    ok = rows[(rows.graph_status == "ok") & (rows.profile_status == "ok")]
    split_flags = lambda col: Counter(f for v in rows[col] for f in v.split(";") if f)  # noqa: E731

    exact_groups = ok.groupby("exact_key")
    poly_groups = ok.groupby("polymer_key")
    hidden = []  # same polymer, written differently (cut, direction, multiplicity)
    for keyv, g in poly_groups:
        if keyv and g.exact_key.nunique() > 1:
            hidden.append({"polymer_key": keyv, "records": len(g),
                           "writings": sorted(g.input.unique().tolist())[:6],
                           "splits": sorted(g.split.unique().tolist())})
    leak_exact = sum(1 for _, g in exact_groups if g.split.nunique() > 1)
    leak_poly = sum(1 for k, g in poly_groups if k and g.split.nunique() > 1)

    conflicts = {}
    for lab in labels:
        if lab not in ok:
            continue
        vals = ok[["polymer_key", "exact_key", lab, "split"]].dropna(subset=[lab])
        g = vals.groupby("polymer_key")[lab]
        spread = (g.max() - g.min())[g.count() > 1]
        hidden_only = vals.groupby("polymer_key").exact_key.nunique()
        conflicts[lab] = {
            "labelled_records": int(len(vals)),
            "unique_polymers": int(vals.polymer_key.nunique()),
            "duplicate_polymers_with_label": int((g.count() > 1).sum()),
            "median_spread": float(spread.median()) if len(spread) else None,
            "max_spread": float(spread.max()) if len(spread) else None,
            "label_std": float(vals[lab].std()),
            "dups_via_rewriting_only": int(((g.count() > 1) & (hidden_only > 1)).sum()),
            "top_spreads": [{"polymer_key": k, "spread": float(v),
                             "inputs": sorted(ok[ok.polymer_key == k].input.unique().tolist())[:4]}
                            for k, v in spread.sort_values(ascending=False).head(5).items()],
        }

    return {
        "records": n,
        "unique_inputs": int(rows.input.nunique()),
        "graph_status": rows.graph_status.value_counts().to_dict(),
        "profile_status": rows[rows.graph_status == "ok"].profile_status.value_counts().to_dict(),
        "flags": dict(split_flags("flags").most_common()),
        "review": dict(split_flags("review").most_common()),
        "ring_relation": ok.ring_relation.value_counts().head(15).to_dict(),
        "valid_records": int(len(ok)),
        "unique_exact": int(ok.exact_key.nunique()),
        "unique_polymers": int(ok.polymer_key.replace("", pd.NA).nunique()),
        "exact_duplicate_records": int(len(ok) - ok.exact_key.nunique()),
        "hidden_duplicate_groups": len(hidden),
        "hidden_duplicate_records": int(sum(h["records"] for h in hidden)),
        "hidden_examples": sorted(hidden, key=lambda h: -h["records"])[:15],
        "cross_split_exact": leak_exact,
        "cross_split_polymer": leak_poly,
        "labels": conflicts,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--smiles-col", default="SMILES")
    ap.add_argument("--labels", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    frames = []
    for f in args.files:
        df = pd.read_csv(f)
        df["split"] = Path(f).stem
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    t0 = time.time()
    rows = audit_frame(df, args.smiles_col)
    rows["split"] = df["split"].values
    for lab in args.labels:
        rows[lab] = pd.to_numeric(df[lab], errors="coerce").values
    summary = summarize(rows, args.labels)
    summary["seconds"] = round(time.time() - t0, 1)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    rows.to_csv(f"{out}_rows.csv", index=False)
    Path(f"{out}_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k not in ("hidden_examples",)}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
