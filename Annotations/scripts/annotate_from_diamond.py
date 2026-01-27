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


def write_tsv_gz(df: pd.DataFrame, path: str):
    df.to_csv(path, sep="\t", index=False, compression="gzip")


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


def main():
    ap = argparse.ArgumentParser(description="Build annotation strings from DIAMOND top-hit TSV.")
    ap.add_argument("--diamond-tsv", required=True, help="DIAMOND outfmt 6 with qseqid sseqid")
    ap.add_argument("--desc-tsv", required=True, help="Prepared desc table (tsv.gz)")
    ap.add_argument("--kind", required=True, choices=["at", "os"], help="Reference type to format")
    ap.add_argument("--out", required=True, help="Output mapping (protein_id + annotation_<kind>) as .tsv.gz")
    args = ap.parse_args()

    dmnd = read_tsv(args.diamond_tsv, header=None, names=["protein_id", "name"], dtype=str)
    if dmnd.empty:
        out = pd.DataFrame({"protein_id": [], f"annotation_{args.kind}": []})
        write_tsv_gz(out, args.out)
        return

    dmnd["protein_id"] = dmnd["protein_id"].astype(str)
    dmnd["name"] = dmnd["name"].astype(str)

    # Deduplicate (defensive; some runs showed duplicates historically)
    dmnd = dmnd.drop_duplicates("protein_id", keep="first")

    # Rice transcript IDs often include a suffix like "-01"; normalize for join
    if args.kind == "os":
        dmnd["name"] = dmnd["name"].str.split("-").str[0]

    desc = read_tsv(args.desc_tsv, dtype=str)

    merged = dmnd.merge(desc, on="name", how="left")
    if args.kind == "at":
        merged[f"annotation_{args.kind}"] = merged.apply(build_at_annotation, axis=1)
    else:
        merged[f"annotation_{args.kind}"] = merged.apply(build_os_annotation, axis=1)

    out = merged[["protein_id", f"annotation_{args.kind}"]].copy()
    out[f"annotation_{args.kind}"] = out[f"annotation_{args.kind}"].apply(safe_text)
    out = out[out[f"annotation_{args.kind}"] != ""]

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    write_tsv_gz(out, args.out)


if __name__ == "__main__":
    main()

