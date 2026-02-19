# Mutual Rank–based coexpression pipeline and meta-analysis

This repository runs **Mutual Rank (MR)** coexpression analysis on RNA-seq CPM data, then aggregates results across experiments into **consistency** (how often gene pairs co-express) and **co-clustering** (how often gene pairs fall in the same cluster) for a meta-analysis of gene coexpression.

---

## Environment

Create and activate the conda environment:

```bash
conda env create -f environment.yml
conda activate mutclust
```

Requires: **Python 3.9**, **mutclust**, **clusterone**, **pandas**, **numpy**, **scipy**, and **pigz** (for fast gzip decompression). Optional: **pyrra** and **statsmodels** for the GRN batch script.

---

## Pipeline overview

1. **MutClust batch** (`mutclust.batch.sh`) — For each CPM file: compute MR networks and run clustering → outputs `MR/` and `CLS/`.
2. **Consistency batch** (`consistency.batch.py`) — For each species: sum how many experiments have each gene pair in the MR network → outputs `consistency/*.consistency.npz`.
3. **Co-clustering batch** (`coclustering.batch.py`) — For each species: sum how many experiments put each gene pair in the same cluster → outputs `coclustering/*.coclustering.npz`.

The consistency and co-clustering matrices are **sparse count matrices** (genes × genes) suitable for downstream filtering (e.g. edges seen in ≥ *k* experiments) and integration with other analyses.

---

## Directory layout (expected)

| Path | Description |
|------|-------------|
| `data/{species}/cpm/*.cpm.tsv.gz` | Input: genes × samples CPM tables (e.g. one per accession/study). |
| `MR/{species}/*.mr.tsv.gz` | Mutual Rank networks: Gene1, Gene2, MR (one file per CPM). |
| `CLS/{species}/*.cls10.tsv` | Cluster membership: clusterID, geneID (one file per MR run). |
| `consistency/{species}.consistency.npz` | Per-species sparse matrix: count of experiments where each pair is in the MR network. |
| `coclustering/{species}.coclustering.npz` | Per-species sparse matrix: count of experiments where each pair co-clusters. |

Species (e.g. `AtCol0`, `SlHeinz1706`) are inferred from directory names under `data/`, `MR/`, and `CLS/`.

---

## 1. `mutclust.batch.sh` — MR and clustering

**Purpose:** For every `data/*/cpm/*.cpm.tsv.gz` file, compute the Mutual Rank coexpression network and then run MutClust clustering on it.

**Usage:**
```bash
./mutclust.batch.sh
```

**Behaviour:**
- Loops over all `data/{genotype}/cpm/*.cpm.tsv.gz`.
- **Skip rule:** If the CPM has fewer than 12 samples (columns), the script skips that file and removes any existing `MR` and `CLS` outputs for it.
- **Step 1 — MR:** `mutclust mr --input <cpm> --output MR/{genotype}/{accession}.mr.tsv.gz -m 200 -t 70 --log2`. Builds the MR network; skips if the `.mr.tsv.gz` already exists.
- **Step 2 — Clustering:** `mutclust cls --input <mr_file> --output CLS/{genotype}/{accession}.cls10.tsv -e 10`. Produces clusters; skips if the `.cls10.tsv` already exists.

**Outputs:**
- `MR/{genotype}/{accession}.mr.tsv.gz` — Gene1, Gene2, MR.
- `CLS/{genotype}/{accession}.cls10.tsv` — clusterID, geneID.

---

## 2. `consistency.batch.py` — Coexpression consistency (meta-analysis)

**Purpose:** For each species, count in how many experiments each gene pair appears in the MR network (i.e. is among the top coexpressed pairs). This yields a **consistency** matrix: edges that appear in many experiments are more stable.

**Usage:**
```bash
python consistency.batch.py
```

**Inputs:**
- `data/{species}/cpm/` — used only to get the gene list (from the first CPM file, by file size).
- `MR/{species}/*.mr.tsv.gz` — one MR network per experiment.

**Behaviour:**
- For each species directory under `MR/`, builds a gene list and a gene→index map from the corresponding `data/{species}/cpm/` CPM.
- For each `.mr.tsv.gz` file, builds a sparse adjacency matrix (gene pairs present in that MR network) and **adds** it into a species-level count matrix.
- Saves one sparse matrix per species. Skips species that already have `consistency/{species}.consistency.npz`.

**Output:** `consistency/{species}.consistency.npz` — sparse matrix (genes × genes), dtype uint8. Entry *(i,j)* = number of experiments where that gene pair is in the MR network. Symmetric.

**Note:** MR files are read via `pigz -dc` for fast decompression; `pigz` must be installed.

---

## 3. `coclustering.batch.py` — Co-clustering meta-analysis

**Purpose:** For each species, count in how many experiments each gene pair appears in the **same cluster** (from the CLS files). This yields a **co-clustering** matrix: pairs that cluster together across many experiments are robustly co-clustered.

**Usage:**
```bash
python coclustering.batch.py
```

**Inputs:**
- `data/{species}/cpm/` — for the gene list (same as consistency).
- `CLS/{species}/*.cls10.tsv` — cluster membership: clusterID, geneID.

**Behaviour:**
- For each species under `CLS/`, gets the gene list from `data/{species}/cpm/`.
- For each `.cls10.tsv`, builds a sparse matrix of gene pairs that co-occur in the same cluster. Only clusters with **2–49 genes** are used (singletons and huge clusters excluded). Each experiment contributes at most 1 to each pair (capped so repeated pairs in one experiment don’t double-count).
- Sums these matrices across experiments and saves one sparse matrix per species. Skips species that already have `coclustering/{species}.coclustering.npz`.

**Output:** `coclustering/{species}.coclustering.npz` — sparse matrix (genes × genes), dtype uint16. Entry *(i,j)* = number of experiments where the two genes were in the same cluster. Symmetric.

---

## Order of execution

1. Place CPM files in `data/{species}/cpm/*.cpm.tsv.gz`.
2. Run **`./mutclust.batch.sh`** to generate `MR/` and `CLS/`.
3. Run **`python consistency.batch.py`** to generate `consistency/*.consistency.npz`.
4. Run **`python coclustering.batch.py`** to generate `coclustering/*.coclustering.npz`.

Consistency and co-clustering scripts can be run in any order after step 2; they are independent of each other.