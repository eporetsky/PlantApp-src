#!/usr/bin/env python3
import argparse
import gzip
import os
from pathlib import Path

import pandas as pd
from Bio import SeqIO


def open_maybe_gz(path: str, mode: str):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)  # noqa: P201


def first_record_info(fasta_path: str) -> dict:
    with open_maybe_gz(fasta_path, "rt") as h:
        rec = next(SeqIO.parse(h, "fasta"), None)
        if rec is None:
            raise ValueError(f"No FASTA records found in {fasta_path}")
        return {
            "id": str(rec.id).strip(),
            "description": str(rec.description).strip(),
        }


def ensure_header(path: Path):
    if path.exists() and path.stat().st_size > 0:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wt") as out:
        out.write(
            "\t".join(
                [
                    "genome",
                    "original_file",
                    "original_first_id",
                    "clean_first_id",
                    "original_first_defline",
                ]
            )
            + "\n"
        )


def append_row_locked(tsv_path: Path, row: dict):
    """
    Append safely under parallel snakemake using an OS-level file lock (Linux).
    """
    import fcntl

    ensure_header(tsv_path)

    with open(tsv_path, "r+") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.seek(0, os.SEEK_END)
        f.write(
            "\t".join(
                [
                    row["genome"],
                    row["original_file"],
                    row["original_first_id"],
                    row["clean_first_id"],
                    row["original_first_defline"],
                ]
            )
            + "\n"
        )
        f.flush()
        os.fsync(f.fileno())
        fcntl.flock(f, fcntl.LOCK_UN)


def main():
    ap = argparse.ArgumentParser(description="Append first-record protein ID changes to a TSV audit log.")
    ap.add_argument("--genome", required=True)
    ap.add_argument("--original-fasta", required=True)
    ap.add_argument("--clean-fasta", required=True)
    ap.add_argument("--out-tsv", required=True, help="TSV audit log to append to (e.g. protein_ids.change.tsv)")
    ap.add_argument("--marker", required=True, help="Per-genome marker file to prevent duplicate appends")
    args = ap.parse_args()

    marker = Path(args.marker)
    marker.parent.mkdir(parents=True, exist_ok=True)
    if marker.exists():
        # already recorded for this genome
        return

    orig = first_record_info(args.original_fasta)
    clean = first_record_info(args.clean_fasta)

    row = {
        "genome": str(args.genome),
        "original_file": Path(args.original_fasta).name,
        "original_first_id": orig["id"],
        "clean_first_id": clean["id"],
        "original_first_defline": orig["description"],
    }

    append_row_locked(Path(args.out_tsv), row)
    marker.write_text("ok\n")


if __name__ == "__main__":
    main()

