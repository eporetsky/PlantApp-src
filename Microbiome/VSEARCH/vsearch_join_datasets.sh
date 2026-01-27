#!/usr/bin/env bash
set -euo pipefail

# USAGE: ./vsearch_join_datasets.sh [--root /path/to/experiments] [--out /path/to/closed_reference_db]
# Copies only relevant minimal files from each experiment accession to closed_reference_db/{accession}/dada2/ and deseq2/

ROOT="$(pwd)"
OUT="${ROOT%/}/closed_reference_db"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --root) ROOT="$2"; shift 2 ;;
    --out) OUT="$2"; shift 2 ;;
    -h|--help)
      echo "Usage: $0 [--root DIR] [--out DIR]" >&2
      exit 0 ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
done

mkdir -p "$OUT"

# Files to keep from dada2_output
DADA2_KEEP=(ASVs.fasta ASV_counts.tsv ASV_taxonomy.txt track_reads.csv phyloseq_object.rds)

# Loop through all accessions in root
for d in "$ROOT"/*; do
  accession="$(basename "$d")"
  DADA2_SRC="$d/dada2_output"
  DESEQ2_SRC="$d/deseq2_batch_output"
  DADA2_DEST="$OUT/$accession/dada2"
  DESEQ2_DEST="$OUT/$accession/deseq2"

  if [[ -e "$DADA2_SRC/ASVs.fasta" ]]; then
    mkdir -p "$DADA2_DEST" "$DESEQ2_DEST"
    echo "Copying minimal files from $DADA2_SRC to $DADA2_DEST..."
    for f in "${DADA2_KEEP[@]}"; do
      if [[ -e "$DADA2_SRC/$f" ]]; then
        cp -av "$DADA2_SRC/$f" "$DADA2_DEST/"
      fi
    done
    if [[ -d "$DESEQ2_SRC" ]]; then
      echo "Copying minimal files from $DESEQ2_SRC to $DESEQ2_DEST..."
      find "$DESEQ2_SRC" -maxdepth 1 \( -name '*.tsv' \) -exec cp -av {} "$DESEQ2_DEST/" \;
    else
      echo "No deseq2_batch_output in $d, skipping."
    fi
  else
    echo "Skipping $accession: no dada2_output/ASVs.fasta found."
  fi
done

echo "All selected minimal data copied to $OUT/"
