#!/usr/bin/env Rscript

# DADA2 Pipeline for 16S rRNA Amplicon Analysis
# This script processes all samples together for optimal ASV inference

library(dada2)
library(ggplot2)
library(phyloseq)
library(DECIPHER)
library(vegan)      # For PCoA
library(DESeq2)    # For differential abundance

# Read sample metadata
metadata <- read.table("samples.tsv", sep = "\t", header = TRUE, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$accession

# Set paths
path <- "fastq_cutadapt/"
output_dir <- "dada2_output"
dir.create(output_dir, showWarnings = FALSE)

# Get list of fastq files
fnFs <- sort(list.files(path, pattern = "_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_2.fastq.gz", full.names = TRUE))

# Extract sample names
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

cat("Found", length(sample.names), "samples\n")
cat("Sample names:", paste(sample.names, collapse = ", "), "\n")

# ============================================================================
# 1. Quality Check
# ============================================================================
cat("\n=== Step 1: Quality Profiles ===\n")

# Check if files exist
if (length(fnFs) == 0 || length(fnRs) == 0) {
  stop("No FASTQ files found in ", path)
}

# Plot quality profiles for first few samples with error handling
# Plot files one at a time to avoid parallel processing issues with NA values
cat("Plotting forward reads...\n")
tryCatch({
  pdf(file.path(output_dir, "quality_profiles_forward.pdf"), width = 10, height = 6)
  # Plot first file only to avoid parallel processing issues
  if (length(fnFs) > 0) {
    print(plotQualityProfile(fnFs[1], n = 1e6))
  }
  dev.off()
  cat("Forward quality profiles saved\n")
}, error = function(e) {
  cat("Warning: Could not generate forward quality profiles:", e$message, "\n")
  try(dev.off(), silent = TRUE)
})

cat("Plotting reverse reads...\n")
tryCatch({
  pdf(file.path(output_dir, "quality_profiles_reverse.pdf"), width = 10, height = 6)
  # Plot first file only to avoid parallel processing issues
  if (length(fnRs) > 0) {
    print(plotQualityProfile(fnRs[1], n = 1e6))
  }
  dev.off()
  cat("Reverse quality profiles saved\n")
}, error = function(e) {
  cat("Warning: Could not generate reverse quality profiles:", e$message, "\n")
  try(dev.off(), silent = TRUE)
})

cat("Quality profile plots saved to", output_dir, "\n")