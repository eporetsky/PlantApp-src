#!/usr/bin/env python3
import argparse
import gzip
from pathlib import Path

import pandas as pd


def read_tsv(path: str, **kwargs) -> pd.DataFrame:
    path = str(path)
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as h:
            return pd.read_csv(h, sep="\t", **kwargs)
    return pd.read_csv(path, sep="\t", **kwargs)


def safe_text(x) -> str:
    if x is None or pd.isna(x):
        return ""
    s = str(x).strip()
    if s.lower() == "nan":
        return ""
    return s


def join_nonempty(parts: list[str], sep: str = " | ") -> str:
    cleaned = [safe_text(p) for p in parts]
    cleaned = [c for c in cleaned if c]
    return sep.join(cleaned)


def main():
    ap = argparse.ArgumentParser(description="Merge per-reference annotations into a final annotation TSV.")
    ap.add_argument("--at", required=True, help="results/.../at.annot.tsv.gz")
    ap.add_argument("--os", required=True, help="results/.../os.annot.tsv.gz")
    ap.add_argument("--out", required=True, help="Final output .annot.tsv.gz")
    args = ap.parse_args()

    at = read_tsv(args.at, dtype=str) if Path(args.at).exists() else pd.DataFrame(columns=["protein_id", "annotation_at"])
    os_ = read_tsv(args.os, dtype=str) if Path(args.os).exists() else pd.DataFrame(columns=["protein_id", "annotation_os"])

    if at.empty and os_.empty:
        out = pd.DataFrame({"protein_id": [], "annotation": []})
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(args.out, sep="\t", index=False, compression="gzip")
        return

    merged = at.merge(os_, on="protein_id", how="outer")
    merged["annotation_at"] = merged.get("annotation_at", "").apply(safe_text)
    merged["annotation_os"] = merged.get("annotation_os", "").apply(safe_text)

    merged["annotation"] = merged.apply(
        lambda r: join_nonempty([r.get("annotation_at", ""), r.get("annotation_os", "")]), axis=1
    )
    merged["annotation"] = merged["annotation"].apply(safe_text)
    merged = merged[merged["annotation"] != ""]

    out = merged[["protein_id", "annotation"]].copy()
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False, compression="gzip")


if __name__ == "__main__":
    main()

