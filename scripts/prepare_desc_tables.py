#!/usr/bin/env python3
import argparse
import gzip
from pathlib import Path

import pandas as pd


def read_tsv_maybe_gz(path: str, **kwargs) -> pd.DataFrame:
    path = str(path)
    if path.endswith(".gz"):
        encoding = kwargs.pop("encoding", "utf-8")
        with gzip.open(path, "rt", encoding=encoding, errors="strict") as h:
            # pandas' encoding=... is ignored for file-like objects; decoding must
            # happen at open() time.
            return pd.read_csv(h, sep="\t", **kwargs)
    return pd.read_csv(path, sep="\t", **kwargs)


def safe_len(x) -> int:
    if pd.isna(x):
        return 0
    return len(str(x))


def prepare_desc_os(rice_desc_path: str) -> pd.DataFrame:
    # IRGSP representative annotation table
    df = read_tsv_maybe_gz(rice_desc_path, encoding="ISO-8859-1")
    keep = ["Transcript_ID", "CGSNL Gene Symbol", "CGSNL Gene Name", "Description"]
    missing = [c for c in keep if c not in df.columns]
    if missing:
        raise ValueError(f"Rice desc missing columns: {missing}. Have: {list(df.columns)}")
    df = df[keep].copy()
    df["Transcript_ID"] = df["Transcript_ID"].astype(str).str.split("-").str[0]
    df = df.rename(
        columns={
            "Transcript_ID": "name",
            "CGSNL Gene Symbol": "CGSNL_symbol",
            "CGSNL Gene Name": "CGSNL_name",
        }
    )

    df["_len"] = (
        df["CGSNL_symbol"].apply(safe_len)
        + df["CGSNL_name"].apply(safe_len)
        + df["Description"].apply(safe_len)
    )
    df = df.sort_values("_len", ascending=False)
    df = df.drop_duplicates("name", keep="first")
    df = df.drop(columns=["_len"])
    return df


def prepare_desc_at(araport_desc_path: str) -> pd.DataFrame:
    df = read_tsv_maybe_gz(araport_desc_path, encoding="ISO-8859-1")
    # Expect at least these columns
    required = ["name", "Curator_summary", "Computational_description", "short_description"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Araport desc missing columns: {missing}. Have: {list(df.columns)}")

    df = df.copy()
    df["_len"] = (
        df["Curator_summary"].apply(safe_len)
        + df["Computational_description"].apply(safe_len)
        + df["short_description"].apply(safe_len)
    )
    df = df.sort_values("_len", ascending=False)
    df = df.drop_duplicates("name", keep="first")
    df = df.drop(columns=["_len"])
    return df


def main():
    ap = argparse.ArgumentParser(description="Prepare cleaned reference description tables for annotation.")
    ap.add_argument("--araport-desc", required=True, help="Araport11 functional descriptions (tsv/txt, optionally gz)")
    ap.add_argument("--rice-desc", required=True, help="IRGSP representative annotation table (tsv, optionally gz)")
    ap.add_argument("--out-at", required=True, help="Output desc_at.tsv.gz")
    ap.add_argument("--out-os", required=True, help="Output desc_os.tsv.gz")
    args = ap.parse_args()

    out_at = Path(args.out_at)
    out_os = Path(args.out_os)
    out_at.parent.mkdir(parents=True, exist_ok=True)
    out_os.parent.mkdir(parents=True, exist_ok=True)

    at = prepare_desc_at(args.araport_desc)
    os_ = prepare_desc_os(args.rice_desc)

    at.to_csv(out_at, sep="\t", index=False, compression="gzip")
    os_.to_csv(out_os, sep="\t", index=False, compression="gzip")


if __name__ == "__main__":
    main()

