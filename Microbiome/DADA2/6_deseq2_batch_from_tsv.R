#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(DESeq2)
  library(dplyr)
})

# Batch DESeq2 runner driven by a TSV file (one row per comparison).
# LIMITATIONS (intentional for now):
# - No repeated-measures / paired designs (e.g. subject/block terms) are implemented.
# - No interaction terms are implemented (e.g. tissue:treatment). Only additive designs (A + B + C).
#   If you want interactions soon, we can extend the `design` parser to allow ":" safely.
#
# Usage:
#   Rscript deseq2_batch_from_tsv.R comparisons.tsv [phyloseq_rds] [outdir]
#
# Defaults:
#   phyloseq_rds: dada2_output/phyloseq_object.renamed.rds if present, else dada2_output/phyloseq_object.rds
#   outdir: deseq2_batch_output
#
# Selecting the phyloseq input explicitly:
# - Option A (recommended): pass as 2nd argument:
#     Rscript deseq2_batch_from_tsv.R comparisons.tsv dada2_output/phyloseq_object.renamed.rds
# - Option B: set env var PHYLOSEQ_RDS:
#     PHYLOSEQ_RDS=dada2_output/phyloseq_object.renamed.rds Rscript deseq2_batch_from_tsv.R comparisons.tsv
#
# Required TSV columns:
#   comparison_id   Unique identifier used for output filenames
#   contrast_var    Metadata column used for the contrast (e.g. group2)
#   numerator       Level in contrast_var (e.g. Severe)
#   denominator     Level in contrast_var (e.g. Ambient)
#
# Optional TSV columns:
#   design          RHS of design formula, e.g. "group1 + group2" (default: contrast_var)
#   filters         Subsetting rules, e.g. "group1=Soil|Rhizosphere;time=Day1;group2!=Pretreatment"
#   min_count       Drop taxa with total counts < min_count (default 0)
#   alpha           padj cutoff for significant table (default 0.05)
#   lfc_threshold   abs(log2FC) cutoff for significant table (default 1)
#   fitType         DESeq2 fitType (default "parametric")
#   write_all       yes/no (default "no") write full results table in addition to significant table
#
# Filter grammar:
#   - Conditions separated by ';'
#   - Either "col=val1|val2" (keep only) or "col!=val1|val2" (exclude)
#   - Whitespace ignored around tokens
#
# Output naming:
# - For each TSV row, we write TWO result tables (ISV + Family) into `outdir`:
#     {id}.ISV.tsv
#     {id}.Family.tsv
#   where {id} comes from column `sample_id` if present, else `comparison_id`.
#   (ISV here is the ASV-level analysis; rename in filenames if you prefer ASV.)

default_rds <- if (file.exists("dada2_output/phyloseq_object.renamed.rds")) {
  "dada2_output/phyloseq_object.renamed.rds"
} else {
  "dada2_output/phyloseq_object.rds"
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Missing comparisons TSV path.\nUsage: Rscript deseq2_batch_from_tsv.R comparisons.tsv [phyloseq_rds] [outdir]")
comparisons_tsv <- args[[1]]
phyloseq_rds_env <- Sys.getenv("PHYLOSEQ_RDS", unset = "")
phyloseq_rds <- if (length(args) >= 2) args[[2]] else if (phyloseq_rds_env != "") phyloseq_rds_env else default_rds
outdir <- if (length(args) >= 3) args[[3]] else "deseq2_batch_output"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

trim_ws <- function(x) gsub("^\\s+|\\s+$", "", x)

as_bool <- function(x, default = FALSE) {
  if (is.null(x) || is.na(x) || x == "") return(default)
  tolower(as.character(x)) %in% c("1", "true", "t", "yes", "y")
}

as_num <- function(x, default) {
  if (is.null(x) || is.na(x) || x == "") return(default)
  as.numeric(x)
}

parse_filters <- function(filters_str) {
  if (is.null(filters_str) || is.na(filters_str)) return(list())
  s <- trim_ws(as.character(filters_str))
  if (s == "" || tolower(s) %in% c("none", "null", "na")) return(list())
  parts <- unlist(strsplit(s, ";", fixed = TRUE))
  parts <- trim_ws(parts)
  parts <- parts[parts != ""]
  rules <- list()
  for (p in parts) {
    op <- NULL
    if (grepl("!=", p, fixed = TRUE)) op <- "!="
    if (is.null(op) && grepl("=", p, fixed = TRUE)) op <- "="
    if (is.null(op)) stop(paste0("Invalid filter '", p, "'. Expected col=... or col!=..."))
    pieces <- unlist(strsplit(p, op, fixed = TRUE))
    if (length(pieces) != 2) stop(paste0("Invalid filter '", p, "'."))
    col <- trim_ws(pieces[[1]])
    vals <- trim_ws(unlist(strsplit(pieces[[2]], "|", fixed = TRUE)))
    vals <- vals[vals != ""]
    if (col == "" || length(vals) == 0) stop(paste0("Invalid filter '", p, "'."))
    rules[[length(rules) + 1]] <- list(col = col, op = op, vals = vals)
  }
  rules
}

apply_filters_to_meta <- function(meta, rules) {
  keep <- rep(TRUE, nrow(meta))
  for (r in rules) {
    if (!r$col %in% colnames(meta)) {
      stop(paste0("Filter column '", r$col, "' not found. Available: ", paste(colnames(meta), collapse = ", ")))
    }
    v <- as.character(meta[[r$col]])
    if (r$op == "=") keep <- keep & (v %in% r$vals)
    if (r$op == "!=") keep <- keep & !(v %in% r$vals)
  }
  rownames(meta)[keep]
}

parse_design_terms <- function(design_str, default_term) {
  if (is.null(design_str) || is.na(design_str) || trim_ws(design_str) == "" ||
      tolower(trim_ws(design_str)) %in% c("default", "none", "null", "na")) {
    return(c(default_term))
  }
  # Keep it intentionally simple: split on '+'. (No interactions/random effects here.)
  terms <- trim_ws(unlist(strsplit(as.character(design_str), "\\+")))
  terms <- terms[terms != ""]
  unique(terms)
}

safe_tax_glom <- function(ps, taxrank) {
  taxrank <- as.character(taxrank)
  if (taxrank == "ASV") return(ps)
  if (is.null(tax_table(ps, errorIfNULL = FALSE))) {
    stop("taxrank != ASV requires tax_table(ps) to be present.")
  }

  tax_mat <- as(tax_table(ps), "matrix")
  colnames(tax_mat) <- make.names(colnames(tax_mat), unique = TRUE)
  target <- make.names(taxrank)
  if (!target %in% colnames(tax_mat)) {
    stop(paste0("Requested taxrank '", taxrank, "' not found in tax_table. Available: ", paste(colnames(tax_mat), collapse = ", ")))
  }
  x <- as.character(tax_mat[, target])
  x[is.na(x) | x == ""] <- "Unassigned"
  tax_mat[, target] <- x
  tax_table(ps) <- tax_table(tax_mat)

  ps2 <- tax_glom(ps, taxrank = target, NArm = FALSE)
  tax2 <- as.data.frame(tax_table(ps2))
  colnames(tax2) <- make.names(colnames(tax2), unique = TRUE)
  ids <- as.character(tax2[[target]])
  ids[is.na(ids) | ids == ""] <- "Unassigned"
  taxa_names(ps2) <- make.unique(ids)
  ps2
}

write_log <- function(path, lines) {
  cat(paste0(lines, collapse = "\n"), file = path)
  cat("\n", file = path, append = TRUE)
}

cat("Loading phyloseq:", phyloseq_rds, "\n")
ps0 <- readRDS(phyloseq_rds)
meta0 <- data.frame(sample_data(ps0), check.names = FALSE)

# Build a stable ASV index for THIS experiment so outputs never use raw sequences as IDs.
# This maps the original taxa_names(ps0) to ASV1..ASVn and is reused across all comparisons.
asv_map <- data.frame(
  taxa_name = taxa_names(ps0),
  feature_id = paste0("ASV", seq_along(taxa_names(ps0))),
  stringsAsFactors = FALSE
)

cmp <- read.delim(comparisons_tsv, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
if (!("comparison_id" %in% colnames(cmp)) && !("sample_id" %in% colnames(cmp))) {
  stop("comparisons TSV must include either 'comparison_id' or 'sample_id' column.")
}
required <- c("contrast_var", "numerator", "denominator")
missing <- setdiff(required, colnames(cmp))
if (length(missing) > 0) stop(paste0("comparisons TSV is missing required columns: ", paste(missing, collapse = ", ")))

run_one_taxrank <- function(
  ps_in,
  output_id,
  taxrank,
  contrast_var,
  numerator,
  denominator,
  design_terms_raw,
  min_count,
  alpha,
  lfc_threshold,
  fitType,
  write_all,
  asv_map
) {
  # Agglomerate counts to the requested level ("ASV" leaves counts as-is).
  ps <- safe_tax_glom(ps_in, taxrank)

  cat("Before filter: ASV count =", ntaxa(ps), "\n")
  # Filter taxa with very low total counts (optional).
  if (!is.na(min_count) && min_count > 0) {
    taxa_keep <- taxa_names(ps)[taxa_sums(ps) >= min_count]
    ps <- prune_taxa(taxa_keep, ps)
    cat("After min_count filter: ASV count =", ntaxa(ps), "\n")
  }

  # Additional filter: remove ASVs not present in at least min_samples samples (prevalence)
  min_samples <- 4  # You can set this number as needed
  mat <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) {
    asv_prevalence <- rowSums(mat > 0)
  } else {
    asv_prevalence <- colSums(mat > 0)
  }
  preval_keep <- names(asv_prevalence)[asv_prevalence >= min_samples]
  ps <- prune_taxa(preval_keep, ps)
  cat("After prevalence filter: ASV count =", ntaxa(ps), "\n")

  #print(colnames(otu_table(ps))[1:4])


  # Drop design terms that collapse to a single level after filtering.
  # This avoids non-full-rank design matrices (DESeq2 will error otherwise).
  meta <- data.frame(sample_data(ps), check.names = FALSE)
  design_terms <- character(0)
  for (t in design_terms_raw) {
    nlv <- length(unique(as.character(meta[[t]])))
    if (t == contrast_var || nlv > 1) design_terms <- c(design_terms, t)
  }
  design_terms <- unique(design_terms)
  if (!contrast_var %in% design_terms) design_terms <- c(design_terms, contrast_var)
  if (length(design_terms) == 0) stop("No usable design terms after filtering.")

  design_formula <- stats::as.formula(paste0("~ ", paste(design_terms, collapse = " + ")))
  print(design_formula)

  # DESeq2 requires factors for categorical variables. If the metadata columns
  # are stored as characters, DESeq2 will auto-convert (warning). We convert
  # explicitly to keep output clean and deterministic.
  meta_for_deseq <- data.frame(sample_data(ps), check.names = FALSE)
  for (t in design_terms) {
    meta_for_deseq[[t]] <- as.factor(meta_for_deseq[[t]])
  }
  sample_data(ps) <- sample_data(meta_for_deseq)

  # Run DESeq2 with the requested contrast.
  dds <- phyloseq_to_deseq2(ps, design_formula)

  # Use size factor estimation robust to zeros
  suppressWarnings(dds <- estimateSizeFactors(dds, type = 'poscounts'))
  dds <- DESeq(dds, fitType = fitType)
  res <- results(dds, contrast = c(contrast_var, numerator, denominator))
  res_df <- as.data.frame(res)
  res_df$taxa_name <- rownames(res_df)  # raw taxa_names() (may be sequences)

  # Attach taxonomy (if available for this taxrank).
  if (!is.null(tax_table(ps, errorIfNULL = FALSE))) {
    tax <- as.data.frame(tax_table(ps))
    colnames(tax) <- make.names(colnames(tax), unique = TRUE)
    tax$taxa_name <- rownames(tax)
    res_df <- dplyr::left_join(tax, res_df, by = "taxa_name")
  }

  # Ensure the output always has these first columns (in this order):
  # feature_id, Family, Species, log2FoldChange, padj
  # and ensure ASV-level feature_id is ASV1..ASVn (not a sequence).
  if (taxrank == "ASV") {
    res_df <- dplyr::left_join(res_df, asv_map, by = "taxa_name")
    if (any(is.na(res_df$feature_id))) {
      stop("Internal error: failed to map some ASV taxa_name values to ASV1..ASVn feature_id.")
    }
  } else if (taxrank == "Family") {
    # In Family-glommed data, taxa_name is already the Family label.
    res_df$feature_id <- paste0("Family", seq_len(nrow(res_df)))
    if (!"Family" %in% colnames(res_df)) res_df$Family <- res_df$taxa_name
    if (!"Species" %in% colnames(res_df)) res_df$Species <- NA_character_
  } else {
    # For future taxranks: provide a generic stable ID and keep taxa_name as label.
    res_df$feature_id <- paste0(taxrank, seq_len(nrow(res_df)))
    if (!"Family" %in% colnames(res_df)) res_df$Family <- NA_character_
    if (!"Species" %in% colnames(res_df)) res_df$Species <- NA_character_
  }

  # If taxonomy columns exist but have been name-mangled (rare), make sure these exist.
  if (!"Family" %in% colnames(res_df)) res_df$Family <- NA_character_
  if (!"Species" %in% colnames(res_df)) res_df$Species <- NA_character_

  # Sort by log2FC (requested). Use decreasing log2FC; keep NAs at bottom.
  res_df <- res_df %>%
    dplyr::arrange(dplyr::desc(log2FoldChange))

  # Significant subset (then also sort by log2FC).
  sig <- res_df %>%
    dplyr::filter(!is.na(padj)) %>%
    dplyr::filter(padj < alpha & abs(log2FoldChange) > lfc_threshold) %>%
    dplyr::arrange(dplyr::desc(log2FoldChange))

  order_cols <- function(df) {
    first <- c("feature_id", "Family", "Species", "log2FoldChange", "padj")
    for (cname in first) {
      if (!cname %in% colnames(df)) df[[cname]] <- NA
    }
    rest <- setdiff(colnames(df), first)
    df[, c(first, rest), drop = FALSE]
  }
  res_df <- order_cols(res_df)
  sig <- order_cols(sig)

  # Output format: TSV, flat directory, fixed filenames per row.
  # Requested naming: {id}.ISV.tsv and {id}.Family.tsv
  label <- if (taxrank == "ASV") "ISV" else taxrank
  sig_path <- file.path(outdir, paste0(output_id, ".", label, ".tsv"))
  utils::write.table(sig, sig_path, sep = "\t", quote = FALSE, row.names = FALSE)

  if (write_all) {
    all_path <- file.path(outdir, paste0(output_id, ".", label, ".all.tsv"))
    utils::write.table(res_df, all_path, sep = "\t", quote = FALSE, row.names = FALSE)
  }

  list(
    taxrank = taxrank,
    design = deparse(design_formula),
    n_samples = nsamples(ps),
    n_taxa = ntaxa(ps),
    sig_rows = nrow(sig),
    sig_csv = sig_path
  )
}

for (i in seq_len(nrow(cmp))) {
  row <- cmp[i, , drop = FALSE]
  comparison_id <- if ("comparison_id" %in% colnames(row)) as.character(row$comparison_id) else ""
  sample_id <- if ("sample_id" %in% colnames(row)) as.character(row$sample_id) else ""
  output_id <- if (!is.na(sample_id) && trim_ws(sample_id) != "") sample_id else comparison_id
  if (is.na(output_id) || trim_ws(output_id) == "") {
    stop(paste0("Row ", i, " is missing both sample_id and comparison_id."))
  }
  contrast_var <- as.character(row$contrast_var)
  numerator <- as.character(row$numerator)
  denominator <- as.character(row$denominator)

  design_terms_raw <- parse_design_terms(if ("design" %in% colnames(row)) row$design else NA, default_term = contrast_var)
  rules <- parse_filters(if ("filters" %in% colnames(row)) row$filters else NA)
  min_count <- as_num(if ("min_count" %in% colnames(row)) row$min_count else NA, default = 0)
  alpha <- as_num(if ("alpha" %in% colnames(row)) row$alpha else NA, default = 0.05)
  lfc_threshold <- as_num(if ("lfc_threshold" %in% colnames(row)) row$lfc_threshold else NA, default = 1)
  fitType <- if ("fitType" %in% colnames(row) && !is.na(row$fitType) && trim_ws(row$fitType) != "") as.character(row$fitType) else "parametric"
  write_all <- as_bool(if ("write_all" %in% colnames(row)) row$write_all else NA, default = FALSE)

  log_path <- file.path(outdir, paste0(output_id, ".run.log.txt"))

  # If outputs already exist for this ID, skip the comparison.
  # This is useful for re-running long batches without re-computing finished rows.
  out_isv <- file.path(outdir, paste0(output_id, ".ISV.tsv"))
  out_fam <- file.path(outdir, paste0(output_id, ".Family.tsv"))
  out_isv_all <- file.path(outdir, paste0(output_id, ".ISV.all.tsv"))
  out_fam_all <- file.path(outdir, paste0(output_id, ".Family.all.tsv"))
  outputs_exist <- file.exists(out_isv) && file.exists(out_fam) &&
    (!write_all || (file.exists(out_isv_all) && file.exists(out_fam_all)))
  if (outputs_exist) {
    write_log(log_path, c(
      paste0("row: ", i),
      paste0("output_id: ", output_id),
      "SKIP: output files already exist.",
      paste0("ISV: ", out_isv),
      paste0("Family: ", out_fam),
      paste0("write_all: ", write_all)
    ))
    cat("Skipping row ", i, " (", output_id, "): outputs already exist\n", sep = "")
    next
  }

  # Validate metadata columns
  if (!contrast_var %in% colnames(meta0)) {
    stop(paste0("contrast_var '", contrast_var, "' not found in sample_data. Available: ", paste(colnames(meta0), collapse = ", ")))
  }
  if (!all(design_terms_raw %in% colnames(meta0))) {
    bad <- setdiff(design_terms_raw, colnames(meta0))
    stop(paste0("Design term(s) not found in sample_data: ", paste(bad, collapse = ", ")))
  }

  # Subset samples by filters
  # This is how you handle "additional columns" like tissue/time/etc:
  # specify them in the TSV `filters` column (e.g. tissue=BulkSoil|Rhizosphere;time=Day7).
  keep_samples <- apply_filters_to_meta(meta0, rules)
  ps <- prune_samples(keep_samples, ps0)
  meta <- data.frame(sample_data(ps), check.names = FALSE)

  # DEBUG: print the whole metadata table after filtering samples, before continuing
  cat("\n==== Filtered metadata table ====" ,"\n")
  print(meta)
  cat("==== End of filtered metadata table ====\n\n")

  # Ensure numerator/denominator exist after filtering
  lvls <- unique(as.character(meta[[contrast_var]]))
  if (!numerator %in% lvls || !denominator %in% lvls) {
    write_log(log_path, c(
      paste0("row: ", i),
      paste0("output_id: ", output_id),
      paste0("SKIP: contrast levels not present after filtering."),
      paste0("contrast_var: ", contrast_var),
      paste0("numerator: ", numerator),
      paste0("denominator: ", denominator),
      paste0("levels present: ", paste(lvls, collapse = ", "))
    ))
    cat("Skipping ", comparison_id, " (missing levels after filtering)\n", sep = "")
    next
  }

  # Run BOTH ASV-level and Family-level tables for each comparison row.
  # This keeps the workflow consistent across studies.
  out_asv <- run_one_taxrank(
    ps_in = ps,
    output_id = output_id,
    taxrank = "ASV",
    contrast_var = contrast_var,
    numerator = numerator,
    denominator = denominator,
    design_terms_raw = design_terms_raw,
    min_count = min_count,
    alpha = alpha,
    lfc_threshold = lfc_threshold,
    fitType = fitType,
    write_all = write_all,
    asv_map = asv_map
  )

  out_fam <- run_one_taxrank(
    ps_in = ps,
    output_id = output_id,
    taxrank = "Family",
    contrast_var = contrast_var,
    numerator = numerator,
    denominator = denominator,
    design_terms_raw = design_terms_raw,
    min_count = min_count,
    alpha = alpha,
    lfc_threshold = lfc_threshold,
    fitType = fitType,
    write_all = write_all,
    asv_map = asv_map
  )

  write_log(log_path, c(
    paste0("row: ", i),
    paste0("output_id: ", output_id),
    paste0("filters: ", if ("filters" %in% colnames(row)) as.character(row$filters) else ""),
    paste0("contrast: ", contrast_var, " ", numerator, " vs ", denominator),
    paste0("design_terms_requested: ", paste(design_terms_raw, collapse = " + ")),
    paste0("alpha: ", alpha),
    paste0("lfc_threshold: ", lfc_threshold),
    paste0("fitType: ", fitType),
    "",
    paste0("ASV: n_samples=", out_asv$n_samples, " n_taxa=", out_asv$n_taxa, " design=", out_asv$design),
    paste0("ASV: sig_rows=", out_asv$sig_rows, " sig_csv=", out_asv$sig_csv),
    "",
    paste0("Family: n_samples=", out_fam$n_samples, " n_taxa=", out_fam$n_taxa, " design=", out_fam$design),
    paste0("Family: sig_rows=", out_fam$sig_rows, " sig_csv=", out_fam$sig_csv)
  ))

  cat("Done row ", i, " (", output_id, ")\n", sep = "")
}

cat("All comparisons finished.\n")


