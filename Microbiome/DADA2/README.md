# Microbiome Analysis Workflow: DADA2, SILVA, and DESeq2

**Note: This workflow is a work in progress. The workflow facilitates microbiome data analysis but requires manual inspection and parameter adjustments at various steps.**

This repository contains a complete pipeline for analyzing 16S rRNA amplicon sequencing data using DADA2 for ASV inference, SILVA database for taxonomic assignment, and DESeq2 for differential abundance analysis. For more in-depth details on the DADA2 workflow, see the [official DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html).

## Overview

The workflow processes paired-end 16S rRNA sequencing data through the following stages:
1. **Data download and quality control**
2. **Primer removal and read preprocessing**
3. **DADA2 ASV inference and chimera removal**
4. **Taxonomic assignment using SILVA**
5. **Community composition visualization**
6. **Differential abundance analysis with DESeq2**

## Important: Manual Inspection Required

Several steps in this workflow require manual inspection of outputs and subsequent modification of code parameters:

- **Primer sequences**: Verify primer presence and adjust sequences in `2_cutadapt.workflow.sh` and `QC_fastq_adapter_primer.py`
- **DADA2 trimming parameters**: Inspect quality profiles from `3_dada2.workflow.step1.R` and adjust `truncLen` and `trimLeft` in `4_dada2.workflow.step2.R`
- **Metadata columns**: Update column names in `5_plots_NMDS_*.R` scripts and `comparisons.tsv` to match your experimental design

## Workflow Scripts

### 1. `1_dada2.download.sh`
Downloads FASTQ files from SRA using `fasterq-dump`, compresses them with `pigz`, and runs FastQC quality control. Processes samples listed in `samples.tsv` and can utilize a RAM disk for temporary storage. Generates MultiQC reports summarizing FastQC results.

### 2. `QC_fastq_adapter_primer.py`
Quality control script that scans FASTQ files to verify primer sequences are present at expected positions. Takes forward and reverse primer sequences as command-line arguments and reports primer detection rates and average positions across the first 1000 reads of each file. Helps validate that primer sequences match your sequencing data before proceeding.

### 3. `2_cutadapt.workflow.sh`
Removes primer sequences from all FASTQ files using CutAdapt. Processes paired-end files from `fastq_rc/` directory and outputs trimmed files to `fastq_cutadapt/`. Uses `--discard-untrimmed` to keep only reads containing the specified primers. **Requires manual adjustment of primer sequences** (`FORWARD_PRIMER` and `REVERSE_PRIMER` variables) to match your specific primers. Validate % of reads passing filters before proceeding.

### 4. `3_dada2.workflow.step1.R`
Generates quality profile plots for forward and reverse reads to guide parameter selection for the DADA2 filtering step. Creates PDF files showing quality scores across read positions, which should be inspected to determine appropriate `truncLen` and `trimLeft` parameters for `4_dada2.workflow.step2.R`.

### 5. `4_dada2.workflow.step2.R`
Main DADA2 processing script that performs the complete ASV inference pipeline:
- **Filtering and trimming**: Removes low-quality reads based on quality scores
- **Error rate learning**: Estimates sequencing error rates from the data
- **Dereplication**: Collapses identical sequences
- **Sample inference**: Infers true biological sequences (ASVs) using the DADA2 algorithm
- **Read merging**: Merges paired-end reads
- **Chimera removal**: Removes chimeric sequences
- **Taxonomic assignment**: Assigns taxonomy using SILVA database (requires database files)
- **Phyloseq object creation**: Combines ASV table, taxonomy, and metadata into a phyloseq object

Supports checkpoint/resume functionality with `--resume` flag. **Requires manual adjustment of filtering parameters** (`truncLen` and `trimLeft`) based on quality profiles from step 1.

### 6. `QC_dada2.R`
Generates quality control plots for the DADA2 pipeline:
- Read retention through each pipeline step (log scale)
- ASV prevalence across samples
- ASV abundance distribution
- Total reads per sample

Helps identify samples with low read counts or unusual ASV distributions. Ideally, ASVs should be prevalent across samples. If most ASVs are unique to a few samples, it might suggest barcodes and primers were not properly removed.

### 7. `5_plots_NMDS_color.R` / `5_plots_NMDS_color_shape.R`
Creates ordination plots (NMDS and PCoA) using Bray-Curtis distances on relative abundance data. Visualizes community composition differences between groups. **Requires manual adjustment of metadata column names** (`color_col` and optionally `shape_col`) to match your experimental variables.

### 8. `6_deseq2_batch_from_tsv.R`
Performs differential abundance analysis using DESeq2. Reads comparison specifications from `comparisons.tsv` and runs multiple comparisons in batch. For each comparison, generates results at both ASV-level and Family-level aggregation. 

Key features:
- Flexible design formulas (additive terms only)
- Sample filtering using metadata conditions
- Automatic handling of low-abundance ASVs
- Outputs significant results tables (padj < alpha, |log2FC| > threshold)

**Requires manual configuration of `comparisons.tsv`** with appropriate contrast variables, numerators, denominators, design formulas, and filters for your experimental comparisons.

### 9. `QC_ASV_FC.R`
Quality control script for examining specific ASVs of interest. Takes an ASV ID and metadata columns, then generates bar plots showing the abundance of that ASV across experimental groups. Useful for validating differential abundance results or investigating specific taxa.

## Input Files

- **`samples.tsv`**: Tab-separated file with sample metadata. Must include an `accession` column matching FASTQ file names.
- **`comparisons.tsv`**: Tab-separated file defining DESeq2 comparisons with columns: `comparison_id`, `contrast_var`, `numerator`, `denominator`, `design`, `filters`, and optional parameters.

## Output Files

All outputs are saved to the `dada2_output/` directory:
- `ASVs.fasta`: FASTA file of all ASV sequences
- `ASV_counts.tsv`: Count table (samples × ASVs)
- `ASV_taxonomy.txt`: Taxonomic assignments
- `phyloseq_object.rds`: Phyloseq object for downstream analysis
- Quality control plots and statistics

DESeq2 results are saved to `deseq2_batch_output/` with separate files for each comparison at ASV and Family levels.

## Dependencies

- R packages: `dada2`, `phyloseq`, `DESeq2`, `vegan`, `ggplot2`, `DECIPHER`
- Command-line tools: `fasterq-dump`, `cutadapt`, `fastqc`, `multiqc`, `pigz`
- SILVA database files (download separately)

## Usage Example

```bash
# Activate conda environment
conda activate dada

# Using ramdisk (either mounted or not)
mkdir ramdisk # required
sudo mount -t tmpfs -o size=110000m tmpfs ramdisk/ # not required

# Download samples
bash 1_dada2.download.sh

# Check primers
python QC_fastq_adapter_primer.py GTGYCAGCMGCCGCGGTAA GGACTACHVGGGTWTCTAAT

# Remove primers
bash 2_cutadapt.workflow.sh

# Generate quality profiles (inspect outputs!)
Rscript 3_dada2.workflow.step1.R

# Run DADA2 workflow (adjust parameters first!)
Rscript 4_dada2.workflow.step2.R --resume

# Quality control
Rscript QC_dada2.R

# Generate ordination plots
Rscript 5_plots_NMDS_color_shape.R

# Run differential abundance analysis
Rscript 6_deseq2_batch_from_tsv.R comparisons.tsv dada2_output/phyloseq_object.rds
```