import os
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, lil_matrix, save_npz
import time

os.makedirs('coclustering', exist_ok=True)

def get_gene_list_from_cpm(cpm_dir):
    cpm_files = [os.path.join(cpm_dir, f) for f in os.listdir(cpm_dir) if f.endswith('.cpm.tsv.gz')]
    cpm_files.sort(key=lambda f: os.path.getsize(f))
    df = pd.read_csv(cpm_files[0], sep='\t', index_col=0)
    return list(df.index)

def build_experiment_coclustering_matrix(cls_file, gene_to_idx, n_genes):
    df = pd.read_csv(cls_file, sep='\t', usecols=['clusterID', 'geneID'])
    clusters = [subdf['geneID'].map(gene_to_idx).dropna().astype(int).values
                for _, subdf in df.groupby('clusterID')]
    clusters = [m for m in clusters if 1 < len(m) < 50]  # Only 2-49 members
    # Use lil_matrix here because adding many edges (modifying sparsity pattern) is much faster vs. csr_matrix
    # SparseEfficiencyWarning: Changing the sparsity structure of a csr_matrix is expensive. lil_matrix is more efficient.
    matrix = lil_matrix((n_genes, n_genes), dtype=np.uint8)
    for members in clusters:
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                idx_i, idx_j = members[i], members[j]
                matrix[idx_i, idx_j] += 1
                matrix[idx_j, idx_i] += 1
    matrix = matrix.tocsr()  # Efficient for arithmetic ops and compatible for summing into count_matrix
    matrix.data[matrix.data > 1] = 1  # Cap entries at 1 (no double-count within experiment)
    return matrix

def process_species_sparse(species_dir):
    cpm_dir = os.path.join("data", species_dir, 'cpm')
    cls_dir = os.path.join("CLS", species_dir)
    gene_list = get_gene_list_from_cpm(cpm_dir)
    gene_to_idx = {gene: idx for idx, gene in enumerate(gene_list)}
    n_genes = len(gene_list)

    cls_files = [os.path.join(cls_dir, f) for f in os.listdir(cls_dir) if f.endswith('.cls10.tsv')]
    if not cls_files:
        print(f'No CLS files found for {species_dir}')
        return

    count_matrix = csr_matrix((n_genes, n_genes), dtype=np.uint16)
    for cls_file in cls_files:
        print(f'Processing: {species_dir} {cls_file}')
        experiment_matrix = build_experiment_coclustering_matrix(cls_file, gene_to_idx, n_genes)
        count_matrix += experiment_matrix

    output_path = os.path.join("coclustering", f'{species_dir}.coclustering.npz')
    os.makedirs(os.path.dirname(output_path), exist_ok=True)  # Ensure output dir exists
    save_npz(output_path, count_matrix)
    print(f'Saved co-clustering sparse matrix for {species_dir} to {output_path}')

# Example usage:
for species in os.listdir('CLS'):
    species_dir = os.path.join('CLS', species)
    if os.path.exists(os.path.join("coclustering",f'{species}.coclustering.npz')):
        print(f'Skipping {species} because it already exists')
        continue
    if os.path.isdir(species_dir):
        process_species_sparse(species)