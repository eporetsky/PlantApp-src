# Closed Reference Database Creation

This repository contains scripts to build a closed reference database from multiple preprocessed microbiome datasets. The process consolidates ASV sequences from multiple experiments, removes redundancy, and creates a searchable database for closed-reference mapping.

## Overview

The database creation process consists of two main steps:

1. **Join datasets**: Consolidate minimal files from multiple experiment accessions
2. **Build database**: Combine, dereplicate, and cluster ASV sequences into a closed reference database

## Usage

```bash
# Step 1: Join datasets from multiple accessions
bash vsearch_join_datasets.sh

# Step 2: Build the closed reference database
bash vsearch_build_closed_reference_db.sh
```

Both scripts support optional arguments (see `--help` for details).

## Script Details

### 1. `vsearch_join_datasets.sh`

This script consolidates essential files from multiple preprocessed microbiome experiments into a centralized `closed_reference_db` directory structure.

**What it does:**
- Scans the root directory for experiment accessions (subdirectories)
- For each accession with a `dada2_output/ASVs.fasta` file:
  - Copies essential DADA2 output files (`ASVs.fasta`, `ASV_counts.tsv`, `ASV_taxonomy.txt`, `track_reads.csv`, `phyloseq_object.rds`) to `closed_reference_db/{accession}/dada2/`
  - Copies all `.tsv` files from `deseq2_batch_output/` (if present) to `closed_reference_db/{accession}/deseq2/`
- Skips accessions that don't have the required DADA2 output

**Output structure:**
```
closed_reference_db/
├── {accession1}/
│   ├── dada2/
│   └── deseq2/
├── {accession2}/
│   ├── dada2/
│   └── deseq2/
└── ...
```

### 2. `vsearch_build_closed_reference_db.sh`

This script combines ASV sequences from all accessions, removes redundancy, and creates a vsearch UDB database for closed-reference mapping.

**What it does:**
- **Combines ASVs**: Merges all `ASVs.fasta` files from `*/dada2_output/` directories, prefixing sequence headers with their accession ID to avoid collisions
- **Dereplicates**: Removes exact duplicate sequences using full-length dereplication
- **Clusters**: Groups similar sequences at a specified identity threshold (default: 97% identity) using `vsearch --cluster_fast`
- **Builds database**: Creates a vsearch UDB database (`ASVs_closedref.udb`) from the clustered centroids for efficient closed-reference mapping

**Output files:**
- `ASVs_all.fasta`: All ASVs with accession-prefixed headers
- `ASVs_all.derep.fasta`: Dereplicated sequences
- `ASVs_closedref.fasta`: Cluster centroids (representative sequences)
- `ASVs_closedref.udb`: vsearch database for closed-reference mapping
- `derep.uc`, `cluster.uc`: Mapping files tracking sequence membership
- `inputs.tsv`: Log of which ASV files were used

**Parameters:**
- `--id`: Identity threshold for clustering (default: 0.97)
- `--threads`: Number of threads (default: auto-detected via `nproc`)
- `--root`: Root directory containing accessions (default: current directory)
- `--out`: Output directory (default: `{root}/closed_reference_db`)

## Requirements

- `vsearch` (install via `conda install -c bioconda vsearch` or similar)
- Bash shell with standard utilities
- Preprocessed microbiome datasets with DADA2 output structure
