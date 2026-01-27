#!/usr/bin/env python3
"""
Combined annotation script: reads DIAMOND results for both Araport11 (AT) and
IRGSP rice (OS), joins with description tables in memory, merges, and writes
a single final annotation TSV. No intermediate files.
"""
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


def join_nonempty(parts: list[str], sep: str) -> str:
    cleaned = [p for p in (safe_text(p) for p in parts) if p]
    return sep.join(cleaned)


def build_at_annotation(row) -> str:
    name = safe_text(row.get("name"))
    if not name:
        return ""
    curator = safe_text(row.get("Curator_summary"))
    comp = safe_text(row.get("Computational_description"))
    short = safe_text(row.get("short_description"))
    body = join_nonempty([curator, comp, short], sep=";")
    if not body:
        return ""
    return f"{name}: {body}"


def build_os_annotation(row) -> str:
    name = safe_text(row.get("name"))
    if not name:
        return ""
    sym = safe_text(row.get("CGSNL_symbol"))
    gname = safe_text(row.get("CGSNL_name"))
    desc = safe_text(row.get("Description"))
    body = join_nonempty([sym, gname, desc], sep=";")
    if not body:
        return ""
    return f"{name}: {body}"


def annotate_from_diamond(dmnd_path: str, desc_path: str, kind: str) -> pd.DataFrame:
    """
    Build annotation DataFrame from a DIAMOND TSV and description table.
    Returns DataFrame with columns: protein_id, annotation_{kind}
    """
    dmnd = read_tsv(dmnd_path, header=None, names=["protein_id", "name"], dtype=str)
    if dmnd.empty:
        return pd.DataFrame({"protein_id": pd.Series(dtype=str), f"annotation_{kind}": pd.Series(dtype=str)})

    dmnd["protein_id"] = dmnd["protein_id"].astype(str)
    dmnd["name"] = dmnd["name"].astype(str)

    # Deduplicate (defensive)
    dmnd = dmnd.drop_duplicates("protein_id", keep="first")

    # Rice transcript IDs often include a suffix like "-01"; normalize for join
    if kind == "os":
        dmnd["name"] = dmnd["name"].str.split("-").str[0]

    desc = read_tsv(desc_path, dtype=str)
    merged = dmnd.merge(desc, on="name", how="left")

    if kind == "at":
        merged[f"annotation_{kind}"] = merged.apply(build_at_annotation, axis=1)
    else:
        merged[f"annotation_{kind}"] = merged.apply(build_os_annotation, axis=1)

    out = merged[["protein_id", f"annotation_{kind}"]].copy()
    out[f"annotation_{kind}"] = out[f"annotation_{kind}"].apply(safe_text)
    out = out[out[f"annotation_{kind}"] != ""]
    return out


def main():
    ap = argparse.ArgumentParser(
        description="Build merged annotations from DIAMOND results (AT + OS) in memory."
    )
    ap.add_argument("--diamond-at", required=True, help="DIAMOND outfmt 6 TSV for Araport11")
    ap.add_argument("--diamond-os", required=True, help="DIAMOND outfmt 6 TSV for IRGSP rice")
    ap.add_argument("--desc-at", required=True, help="Araport11 description table (tsv.gz)")
    ap.add_argument("--desc-os", required=True, help="IRGSP rice description table (tsv.gz)")
    ap.add_argument("--out", required=True, help="Final merged annotation output (.tsv.gz)")
    args = ap.parse_args()

    # Build annotations in memory
    at_df = annotate_from_diamond(args.diamond_at, args.desc_at, "at")
    os_df = annotate_from_diamond(args.diamond_os, args.desc_os, "os")

    # Merge AT and OS
    if at_df.empty and os_df.empty:
        out = pd.DataFrame({"protein_id": [], "annotation": []})
    else:
        merged = at_df.merge(os_df, on="protein_id", how="outer")
        merged["annotation_at"] = merged.get("annotation_at", pd.Series(dtype=str)).apply(safe_text)
        merged["annotation_os"] = merged.get("annotation_os", pd.Series(dtype=str)).apply(safe_text)

        merged["annotation"] = merged.apply(
            lambda r: join_nonempty([r.get("annotation_at", ""), r.get("annotation_os", "")], sep=" | "),
            axis=1,
        )
        merged["annotation"] = merged["annotation"].apply(safe_text)
        merged = merged[merged["annotation"] != ""]
        out = merged[["protein_id", "annotation"]].copy()

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False, compression="gzip")
    print(f"Wrote {len(out)} annotations to {args.out}")


if __name__ == "__main__":
    main()
