#!/usr/bin/env python3
"""
Consensus Cluster Batch Processor
================================

This script loops over all genotypes in the MR/ directory. For each genotype, it combines the information from all corresponding
CLS/{genotype}/*.cls10.tsv files (clusters of genes in experiments) into a gene-gene co-clustering matrix. The script:

- Uses the first CPM file in data/{genotype}/cpm/ to determine the full ordered list of geneIDs (all files have the same).
- For each experiment, adds a +1 for every gene-pair that clusters together (self-pairing is set to 0).
- Builds a sparse count matrix and normalizes to sparse consensus matrix P (fraction of experiments, or weighted sum if needed).
- Saves results to CONS/{genotype}.cnt.npz (consensus count) and CONS/{genotype}.pij.npz (consensus matrix), if not already present.
- Runs hierarchical clustering (with easy-defaults for future tuning), saves results:
   - Dendrogram plot:     CONS/{genotype}.dend.png
   - Cluster labels:      CONS/{genotype}.cls.tsv (one gene per line)
   - Per-experiment consensus output: CONS/{genotype}/{experiment}.tcl10.sv

All matrix operations use scipy.sparse for scalability; outputs and parameters are easy to adjust. The script assumes all CPM and CLS formats as above.

"""

import os
import glob
import gzip
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
import matplotlib.pyplot as plt
from scipy.spatial.distance import squareform
import argparse
import subprocess
import tempfile


# Try importing Leiden/igraph, else set to None
try:
    import igraph as ig
    import leidenalg
    have_leiden = True
except ImportError:
    have_leiden = False
    print("WARNING: python-igraph and/or leidenalg not installed. Only hierarchical will be used.")

# ========== Parameters for clustering (EDIT HERE if needed) ==========
ALPHA = 1.0  # exponent for distance (used only in hierarchical fallback; not used for mcl or leiden)
LINKAGE = 'average'  # linkage for hierarchical (unused in main modes)
CONS_THRESHOLD = 0.00  # e.g., 0.4 to sparsify consensus before clustering; None disables
N_CLUSTERS = None  # Forced k for hierarchical

# ---- Leiden clustering parameter ----
# LEIDEN_RESOLUTION controls the granularity of clusters: higher = more/finer clusters, lower = fewer/larger.
LEIDEN_RESOLUTION = 100.0  # try 2.0, 3.0+ if clusters are too large or not enough clusters; try <1.0 for fewer, larger clusters

# ---- MCL clustering parameter ----
# MCL_INFLATION controls cluster granularity: higher (>2.0) = finer/more/smaller clusters, lower (<2.0) = coarser/fewer/larger clusters
MCL_INFLATION = 2.0  # typically 1.2-3.0; adjust up for more/smaller clusters


def find_first_cpm_file(genotype):
    cpm_path = f'data/{genotype}/cpm/*.cpm.tsv.gz'
    files = glob.glob(cpm_path)
    if not files:
        raise FileNotFoundError(f"No CPM files for genotype {genotype}")
    return files[0]


def get_gene_list_from_cpm(cpm_file):
    opener = gzip.open if cpm_file.endswith('.gz') else open
    with opener(cpm_file, 'rt') as f:
        header = f.readline()
        genes = [line.split('\t')[0] for line in f]
    return genes


def process_experiment_cls(cls_file, gene2idx):
    clusters = {}
    df = pd.read_csv(cls_file, sep='\t', usecols=['clusterID', 'geneID'])
    for cid, subdf in df.groupby('clusterID'):
        members = subdf['geneID'].map(gene2idx).dropna().astype(int).values
        # Only retain clusters with 2-49 genes inclusive
        if 1 < len(members) < 50:
            clusters[cid] = members
    return clusters


def update_coclust_matrix(countM, clusters):
    for members in clusters.values():
        # Increment every gene pair (no self edges!)
        for i in range(len(members)):
            for j in range(i+1, len(members)):
                idx_i, idx_j = members[i], members[j]
                countM[idx_i, idx_j] += 1
                countM[idx_j, idx_i] += 1  # symmetric
    return countM

# --- Check and load annotation table, merge it by geneID ---
def merge_annotation(out_tab, genotype):
    annot_file_gz = f'annotations/{genotype}.annot.tsv.gz'
    annot_file = f'annotations/{genotype}.annot.tsv'
    if os.path.exists(annot_file_gz):
        annf = gzip.open(annot_file_gz, 'rt')
    elif os.path.exists(annot_file):
        annf = open(annot_file, 'rt')
    else:
        print(f"  (No annotation file for {genotype})")
        return out_tab
    annot_df = pd.read_csv(annf, sep='\t')
    annf.close()
    ann_col = [c for c in annot_df.columns if 'annot' in c or 'annotation' in c]
    if not ann_col:
        ann_col = [annot_df.columns[-1]]
    annot_df = annot_df.rename(columns={annot_df.columns[0]:'geneID', ann_col[0]:'annotation'})
    merged = pd.merge(out_tab, annot_df, on='geneID', how='left')
    return merged

# --- Leiden clustering ---
def leiden_clusters(P, gene_list, resolution=LEIDEN_RESOLUTION):
    '''Cluster sparse consensus matrix with Leiden. resolution > 1 gives more/finer/smaller clusters; < 1 gives fewer/bigger clusters.'''
    coo = P.tocoo()
    g = ig.Graph(n=len(gene_list), edges=list(zip(coo.row, coo.col)), edge_attrs={'weight':coo.data})
    partition = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, weights='weight', resolution_parameter=resolution)
    memberships = np.array(partition.membership)
    return memberships

# --- MCL clustering helper ---
def mcl_clusters(P, gene_list, CONS_THRESHOLD, inflation=MCL_INFLATION):
    # P: sparse consensus matrix, use only upper triangle (no self) as .abc
    rows, cols, data = sparse.find(sparse.triu(P, k=1))
    with tempfile.NamedTemporaryFile('w+', delete=False) as tf_in, \
         tempfile.NamedTemporaryFile('r', delete=False) as tf_out:
        for r, c, w in zip(rows, cols, data):
            if w>CONS_THRESHOLD:
                tf_in.write(f"{gene_list[r]} {gene_list[c]} {w:.6f}\n")
        tf_in.flush()
        cmd = ["mcl", tf_in.name, "--abc", "-I", str(inflation), "-o", tf_out.name]
        subprocess.run(cmd, check=True)
        tf_out.seek(0)
        clusters = []
        for line in tf_out:
            clusters.append(line.strip().split())
    # Map only clusters with 2+ genes
    gene2cluster = {}
    filtered_clusters = [(cid, genes) for cid, genes in enumerate(clusters) if len(genes) > 1]
    for clid, (cid, genes) in enumerate(filtered_clusters):
        for g in genes:
            gene2cluster[g] = clid
    memberships = [gene2cluster.get(gid, -1) for gid in gene_list]  # -1 for all unclustered
    # Clean up temp files
    import os
    os.unlink(tf_in.name)
    os.unlink(tf_out.name)
    print(f"  -> {len(filtered_clusters)} clusters (2+ members), {sum(x==-1 for x in memberships)} unclustered genes")
    return memberships

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--method', choices=['mcl', 'leiden'], default='mcl', help='Consensus clustering method to use')
    args = parser.parse_args()
    print(f"Clustering method: {args.method}")
    mrdir = 'MR'
    genotypes = [d for d in os.listdir(mrdir)
                 if os.path.isdir(os.path.join(mrdir, d))]
    for genotype in genotypes:
        if genotype != 'ZmB73':
            continue
        print(f"=== Processing genotype: {genotype} ===")
        consdir = f'CONS/{genotype}'
        os.makedirs(consdir, exist_ok=True)
        cpm_file = find_first_cpm_file(genotype)
        gene_list = get_gene_list_from_cpm(cpm_file)
        gene2idx = {gid: i for i, gid in enumerate(gene_list)}
        n_genes = len(gene_list)
        cnt_fn = f'CONS/{genotype}.cnt.npz'
        pij_fn = f'CONS/{genotype}.pij.npz'
        if os.path.exists(cnt_fn) and os.path.exists(pij_fn):
            print(f"  -> consensus matrices already exist, skipping to clustering/results.")
            counts = sparse.load_npz(cnt_fn)
            pijmat = sparse.load_npz(pij_fn)
        else:
            countM = sparse.lil_matrix((n_genes, n_genes), dtype=np.float32)
            clsfiles = sorted(glob.glob(f'CLS/{genotype}/*.cls10.tsv'))
            n_exp = len(clsfiles)
            if n_exp == 0:
                print(f"Warning: No CLS files found for genotype {genotype}")
                continue
            for cfile in clsfiles:
                clusters = process_experiment_cls(cfile, gene2idx)
                countM = update_coclust_matrix(countM, clusters)
            countM.setdiag(0)
            countM = countM.tocsr()
            pijmat = countM.copy()
            pijmat.data /= n_exp
            sparse.save_npz(cnt_fn, countM)
            sparse.save_npz(pij_fn, pijmat)
            print(f"  -> matrices saved to {cnt_fn}, {pij_fn}")
        # --- Apply filtering threshold to consensus matrix for all methods ---
        if CONS_THRESHOLD is not None:
            print(f"  -> Applying CONS_THRESHOLD: Pij < {CONS_THRESHOLD} set to zero before clustering")
            pijmat = pijmat.tocsr()
            # Efficient: only update stored nonzero elements, avoids dense materialization
            mask = pijmat.data < CONS_THRESHOLD
            pijmat.data[mask] = 0
            pijmat.eliminate_zeros()
        # Clustering dispatch
        if args.method == 'mcl':
            # MCL 'inflation' (-I) parameter controls cluster granularity: higher (>2) -> smaller/finer clusters; lower (<2) -> larger/coarser clusters
            print(f"  -> Running MCL clustering (inflation={MCL_INFLATION}) ...")
            membership = mcl_clusters(pijmat, gene_list, CONS_THRESHOLD, inflation=MCL_INFLATION)
            out_tab = pd.DataFrame({'geneID': gene_list, 'cluster': membership})
        elif args.method == 'leiden':
            print(f"  -> Running Leiden clustering (resolution={LEIDEN_RESOLUTION}) ...")
            membership = leiden_clusters(pijmat, gene_list, resolution=LEIDEN_RESOLUTION)
            # Remove all singleton clusters: map single-member Leiden clusters to -1
            from collections import Counter
            counts = Counter(membership)
            valid_labels = set(label for label, cnt in counts.items() if cnt > 1)
            cleaned_membership = [m if m in valid_labels else -1 for m in membership]
            num_clusters = sum(v > 1 for v in counts.values())
            num_unclustered = sum(1 for m in cleaned_membership if m == -1)
            print(f"  -> {num_clusters} clusters (2+ members), {num_unclustered} unclustered genes (singleton clusters removed)")
            out_tab = pd.DataFrame({'geneID': gene_list, 'cluster': cleaned_membership})
        else:
            raise ValueError(f"Unknown clustering method: {args.method}")
        out_tab = merge_annotation(out_tab, genotype)
        # Remove -1 ('unclustered') cluster assignments: only keep genes in real clusters
        out_tab = out_tab[out_tab['cluster'] != -1]
        out_tab = out_tab.sort_values('cluster', ascending=True)
        out_tab.to_csv(f'CONS/{genotype}.cls.tsv', sep='\t', index=False)
        print(f"  -> saved consensus clusters for {genotype}")

if __name__ == '__main__':
    main()
