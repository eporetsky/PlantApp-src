#!/usr/bin/env Rscript

# DADA2 Pipeline for 16S rRNA Amplicon Analysis
# This script processes all samples together for optimal ASV inference

library(dada2)
library(ggplot2)
library(phyloseq)
library(DECIPHER)
library(vegan)      # For PCoA
library(DESeq2)    # For differential abundance

# ----------------------------------------------------------------------------
# Resume / checkpoint support
# ----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
resume <- "--resume" %in% args
force <- "--force" %in% args

if (resume && force) {
  cat("NOTE: both --resume and --force provided; --force will recompute checkpoints.\n")
}

ckpt_dir <- file.path("dada2_output", "checkpoints")
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)

ckpt_path <- function(name) file.path(ckpt_dir, paste0(name, ".rds"))
has_ckpt <- function(name) file.exists(ckpt_path(name))

save_ckpt <- function(name, obj) {
  saveRDS(obj, ckpt_path(name))
  invisible(TRUE)
}

load_ckpt <- function(name) {
  readRDS(ckpt_path(name))
}

# Read sample metadata
metadata <- read.table("samples.tsv", sep = "\t", header = TRUE, stringsAsFactors = FALSE)
if (!("accession" %in% colnames(metadata))) {
  stop(
    "samples.tsv is missing required column 'accession'.\n",
    "Please add an 'accession' column (matching your FASTQ sample IDs) and re-run."
  )
}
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
# 2. Filter and Trim
# ============================================================================
cat("\n=== Step 2: Filter and Trim ===\n")
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

# Standard filtering parameters for 16S V3-V4 region (2x250bp or 2x300bp)
# Adjust truncLen based on your quality profiles
if (resume && has_ckpt("filterAndTrim_out") && !force) {
  cat("Resuming: loading filterAndTrim results from checkpoint\n")
  out <- load_ckpt("filterAndTrim_out")
} else {
  out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                       truncLen = c(240, 250), #V4 350bp
                       trimLeft = c(50, 5), #cutadapt already trimmed
                       maxN = 0,
                       maxEE = c(2, 2),
                       truncQ = 2,
                       rm.phix = TRUE,
                       compress = TRUE,
                       multithread = TRUE)
  save_ckpt("filterAndTrim_out", out)
}

cat("Filtering results:\n")
print(head(out))
write.csv(out, file.path(output_dir, "filtering_stats.csv"))

# ============================================================================
# 3. Learn Error Rates
# ============================================================================
cat("\n=== Step 3: Learn Error Rates ===\n")
if (resume && has_ckpt("errF") && has_ckpt("errR") && !force) {
  cat("Resuming: loading learned error models from checkpoints\n")
  errF <- load_ckpt("errF")
  errR <- load_ckpt("errR")
} else {
  errF <- learnErrors(filtFs, multithread = TRUE)
  errR <- learnErrors(filtRs, multithread = TRUE)
  save_ckpt("errF", errF)
  save_ckpt("errR", errR)
}

# Plot error rates
pdf(file.path(output_dir, "error_rates_forward.pdf"), width = 10, height = 10)
print(plotErrors(errF, nominalQ = TRUE))
dev.off()

pdf(file.path(output_dir, "error_rates_reverse.pdf"), width = 10, height = 10)
print(plotErrors(errR, nominalQ = TRUE))
dev.off()

cat("Error rate plots saved to", output_dir, "\n")

# ============================================================================
# 4. Dereplication
# ============================================================================
cat("\n=== Step 4: Dereplication ===\n")
if (resume && has_ckpt("derepFs") && has_ckpt("derepRs") && !force) {
  cat("Resuming: loading dereplicated objects from checkpoints\n")
  derepFs <- load_ckpt("derepFs")
  derepRs <- load_ckpt("derepRs")
} else {
  derepFs <- derepFastq(filtFs, verbose = TRUE)
  derepRs <- derepFastq(filtRs, verbose = TRUE)
  names(derepFs) <- sample.names
  names(derepRs) <- sample.names
  save_ckpt("derepFs", derepFs)
  save_ckpt("derepRs", derepRs)
}

# ============================================================================
# 5. Sample Inference
# ============================================================================
cat("\n=== Step 5: Sample Inference ===\n")
if (resume && has_ckpt("dadaFs") && has_ckpt("dadaRs") && !force) {
  cat("Resuming: loading DADA2 inference results from checkpoints\n")
  dadaFs <- load_ckpt("dadaFs")
  dadaRs <- load_ckpt("dadaRs")
} else {
  dadaFs <- dada(derepFs, err = errF, multithread = TRUE)
  dadaRs <- dada(derepRs, err = errR, multithread = TRUE)
  save_ckpt("dadaFs", dadaFs)
  save_ckpt("dadaRs", dadaRs)
}

cat("DADA2 inferred sequences for first sample:\n")
print(dadaFs[[1]])

# ============================================================================
# 6. Merge Paired Reads
# ============================================================================
cat("\n=== Step 6: Merge Paired Reads ===\n")
if (resume && has_ckpt("mergers") && !force) {
  cat("Resuming: loading merged pairs from checkpoint\n")
  mergers <- load_ckpt("mergers")
} else {
  mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose = TRUE)
  save_ckpt("mergers", mergers)
}

cat("Merging results for first sample:\n")
print(head(mergers[[1]]))

# ============================================================================
# 7. Construct Sequence Table
# ============================================================================
cat("\n=== Step 7: Construct Sequence Table ===\n")
if (resume && file.exists(file.path(output_dir, "seqtab.rds")) && !force) {
  cat("Resuming: loading sequence table from", file.path(output_dir, "seqtab.rds"), "\n")
  seqtab <- readRDS(file.path(output_dir, "seqtab.rds"))
} else if (resume && has_ckpt("seqtab") && !force) {
  cat("Resuming: loading sequence table from checkpoint\n")
  seqtab <- load_ckpt("seqtab")
} else {
  seqtab <- makeSequenceTable(mergers)
  save_ckpt("seqtab", seqtab)
}
dim(seqtab)

# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
cat("Sequence length distribution:\n")
print(table(nchar(getSequences(seqtab))))

# Save sequence table
saveRDS(seqtab, file.path(output_dir, "seqtab.rds"))

# ============================================================================
# 8. Remove Chimeras
# ============================================================================
cat("\n=== Step 8: Remove Chimeras ===\n")
if (resume && file.exists(file.path(output_dir, "seqtab_nochim.rds")) && !force) {
  cat("Resuming: loading non-chimeric sequence table from", file.path(output_dir, "seqtab_nochim.rds"), "\n")
  seqtab.nochim <- readRDS(file.path(output_dir, "seqtab_nochim.rds"))
} else if (resume && has_ckpt("seqtab_nochim") && !force) {
  cat("Resuming: loading non-chimeric sequence table from checkpoint\n")
  seqtab.nochim <- load_ckpt("seqtab_nochim")
} else {
  seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                      multithread = TRUE, verbose = TRUE)
  save_ckpt("seqtab_nochim", seqtab.nochim)
}
dim(seqtab.nochim)

cat(sprintf("Chimeras removed: %.1f%% of sequences\n", 
            100 * (1 - sum(seqtab.nochim) / sum(seqtab))))

# Save non-chimeric sequence table
saveRDS(seqtab.nochim, file.path(output_dir, "seqtab_nochim.rds"))

# ============================================================================
# 9. Track Reads Through Pipeline
# ============================================================================
cat("\n=== Step 9: Track Reads ===\n")
getN <- function(x) sum(getUniques(x))
track <- cbind(out, 
               sapply(dadaFs, getN), 
               sapply(dadaRs, getN), 
               sapply(mergers, getN), 
               rowSums(seqtab.nochim))

colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
cat("Read tracking through pipeline:\n")
print(track)
write.csv(track, file.path(output_dir, "track_reads.csv"))

# ============================================================================
# 10. Assign Taxonomy
# ============================================================================
cat("\n=== Step 10: Assign Taxonomy ===\n")
cat("NOTE: This requires taxonomy database files.\n")
cat("Download Silva or other database using:\n")
cat("wget https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toSpecies_trainset.fa.gz\n")
cat("wget https://zenodo.org/records/14169026/files/silva_v138.2_assignSpecies.fa.gz\n")

# Check if taxonomy files exist
silva_train <- "../../silva_nr99_v138.2_toSpecies_trainset.fa.gz"
silva_species <- "../../silva_v138.2_assignSpecies.fa.gz"

if (resume && has_ckpt("taxa") && !force) {
  cat("Resuming: loading taxonomy assignments from checkpoint\n")
  taxa <- load_ckpt("taxa")
} else if (file.exists(silva_train)) {
  cat("Assigning taxonomy using Silva database...\n")
  taxa <- assignTaxonomy(seqtab.nochim, silva_train, multithread = TRUE)
  
  if (file.exists(silva_species)) {
    cat("Adding species-level assignments...\n")
    taxa <- addSpecies(taxa, silva_species)
  }
  
  # Some SILVA trainsets (e.g. "*toSpecies*") can already include a Species rank,
  # and addSpecies() can introduce another Species column. Ensure unique names and
  # collapse duplicates (Species + Species.1) into a single Species column.
  colnames(taxa) <- make.names(colnames(taxa), unique = TRUE)
  if ("Species.1" %in% colnames(taxa)) {
    taxa[, "Species"] <- ifelse(
      is.na(taxa[, "Species"]) | taxa[, "Species"] == "",
      taxa[, "Species.1"],
      taxa[, "Species"]
    )
    taxa <- taxa[, setdiff(colnames(taxa), "Species.1"), drop = FALSE]
  }
  
  cat("Taxonomy assignment complete:\n")
  print(head(taxa))
  
  save_ckpt("taxa", taxa)
  saveRDS(taxa, file.path(output_dir, "taxa.rds"))
  write.csv(taxa, file.path(output_dir, "taxonomy.csv"))
} else {
  cat("WARNING: Taxonomy database not found. Skipping taxonomy assignment.\n")
  cat("Please download Silva database files to the working directory.\n")
  taxa <- NULL
}

# ============================================================================
# 11. Export Results
# ============================================================================
cat("\n=== Step 11: Export Results ===\n")

# Export ASV sequences
asv_seqs <- colnames(seqtab.nochim)
asv_headers <- paste0(">ASV", seq_along(asv_seqs))
asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, file.path(output_dir, "ASVs.fasta"))

# Export ASV table
asv_tab <- t(seqtab.nochim)
row.names(asv_tab) <- paste0("ASV", seq_len(nrow(asv_tab)))
write.table(asv_tab, file.path(output_dir, "ASV_table.txt"), 
            sep = "\t", quote = FALSE, col.names = NA)

# Export count table (TSV format for easy import)
write.table(asv_tab, file.path(output_dir, "ASV_counts.tsv"), 
            sep = "\t", quote = FALSE, col.names = NA)

if (!is.null(taxa)) {
  # Export taxonomy with ASV IDs
  taxa_export <- taxa
  row.names(taxa_export) <- paste0("ASV", seq_len(nrow(taxa_export)))
  write.table(taxa_export, file.path(output_dir, "ASV_taxonomy.txt"), 
              sep = "\t", quote = FALSE, col.names = NA)
}

# ============================================================================
# 12. Create Phyloseq Object (if taxonomy available)
# ============================================================================
if (!is.null(taxa)) {
  cat("\n=== Step 12: Create Phyloseq Object ===\n")
  
  # Create sample_data DF (matching order to sequence table)
  valid_samples <- intersect(sample.names, metadata$accession)
  metadata_sub <- metadata[valid_samples, ]

  # Subset sequence table to matched samples only
  sample_idx <- match(valid_samples, sample.names)
  seqtab.nochim <- seqtab.nochim[sample_idx, , drop=FALSE]
  sample.names <- valid_samples

  # Create phyloseq object
  ps <- phyloseq(
    otu_table(seqtab.nochim, taxa_are_rows = FALSE),
    tax_table(taxa),
    sample_data(metadata_sub)
  )
  
  saveRDS(ps, file.path(output_dir, "phyloseq_object.rds"))
  cat("Phyloseq object saved\n")
  
  # Basic summary statistics
  cat("\nPhyloseq object summary:\n")
  print(ps)
}

cat("\n=== DADA2 Pipeline Complete! ===\n")
cat("All results saved to:", output_dir, "\n")
cat("\nKey output files:\n")
cat("  - ASVs.fasta: FASTA file of all ASV sequences\n")
cat("  - ASV_counts.tsv: Count table (samples x ASVs)\n")
cat("  - ASV_taxonomy.txt: Taxonomic assignments\n")
cat("  - track_reads.csv: Read counts through each step\n")
cat("  - phyloseq_object.rds: R object for downstream analysis\n")

