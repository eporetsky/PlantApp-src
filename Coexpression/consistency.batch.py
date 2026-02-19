import os
import gzip
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix, save_npz
import pigz
import subprocess
import time

os.makedirs('consistency', exist_ok=True)

def get_gene_list_from_cpm(cpm_dir):
    cpm_files = [os.path.join(cpm_dir, f) for f in os.listdir(cpm_dir) if f.endswith('.cpm.tsv.gz')]
    cpm_files.sort(key=lambda f: os.path.getsize(f))
    df = pd.read_csv(cpm_files[0], sep='\t', index_col=0)
    return list(df.index)

def build_sparse_network(mr_file, gene_to_idx):
    pigz_proc = subprocess.Popen(
        ['pigz', '-dc', mr_file],
        stdout=subprocess.PIPE
    )
    df = pd.read_csv(pigz_proc.stdout, sep='\t')
    rows = [gene_to_idx[min(g1, g2)] for g1, g2 in zip(df['Gene1'], df['Gene2'])]
    cols = [gene_to_idx[max(g1, g2)] for g1, g2 in zip(df['Gene1'], df['Gene2'])]
    data = np.ones(len(rows), dtype=np.int8)
    mat = coo_matrix((data, (rows, cols)), shape=(len(gene_to_idx), len(gene_to_idx)))
    mat = mat + mat.T
    return mat.tocsr()

def process_species_sparse(species_dir):
    cpm_dir = os.path.join("data", species_dir, 'cpm')
    mr_dir = os.path.join("MR", species_dir)
    gene_list = get_gene_list_from_cpm(cpm_dir)
    gene_to_idx = {gene: idx for idx, gene in enumerate(gene_list)}
    n_genes = len(gene_list)

    mr_files = [os.path.join(mr_dir, f) for f in os.listdir(mr_dir) if f.endswith('.mr.tsv.gz')]
    if not mr_files:
        print(f'No MR files found for {species_dir}')
        return

    # Initialize a count sparse matrix
    count_matrix = csr_matrix((n_genes, n_genes), dtype=np.uint8)
    for mr_file in mr_files:
        print(f'Processing: {species_dir} {mr_file}')
        mat = build_sparse_network(mr_file, gene_to_idx)
        count_matrix += mat

    
    # Save the final count matrix as a single .npz file
    output_path = os.path.join("consistency", f'{species_dir}.consistency.npz')
    save_npz(output_path, count_matrix)
    print(f'Saved coexpression count sparse matrix for {species_dir} to {output_path}')

# Example usage:
for species in os.listdir('MR'):
    species_dir = os.path.join('MR', species)
    if os.path.exists(os.path.join("consistency",f'{species}.consistency.npz')):
        print(f'Skipping {species} because it already exists')
        continue
    if os.path.isdir(species_dir):
        process_species_sparse(species)