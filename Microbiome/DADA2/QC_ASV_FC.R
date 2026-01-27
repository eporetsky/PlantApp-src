#!/usr/bin/env Rscript

library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript QC_ASV_FC.R <ASV_ID> <comma_separated_groupcols> [phyloseq_rds]\nExample: Rscript QC_ASV_FC.R ASV1 condition,tissue [dada2_output/phyloseq_object.rds]")
}

asv_code <- args[1]
columns <- args[2]
phylo_file <- ifelse(length(args) >= 3, args[3], "dada2_output/phyloseq_object.rds")

# --- LOAD DATA ---
ps <- readRDS(phylo_file)

# --- MAP ASV1, ASV2, ... TO SEQUENCE ---
seqs <- taxa_names(ps)
asv_ids <- paste0("ASV", seq_along(seqs))
# Create a named mapping for translation
asv_map <- setNames(seqs, asv_ids)

if (!(asv_code %in% asv_ids)) {
  stop(paste("ASV ID", asv_code, "not found. Choose from:", paste(head(asv_ids), collapse=", "), "... (etc)"))
}

asv_seq <- asv_map[[asv_code]]
cat(sprintf("ASV %s sequence:\n%s\n", asv_code, asv_seq))
samples <- rownames(sample_data(ps))
if (taxa_are_rows(ps)) {
  asv_vals <- as.vector(otu_table(ps)[asv_seq, ])
} else {
  asv_vals <- as.vector(otu_table(ps)[, asv_seq])
}
# log10(x+1) transformation
asv_vals_log <- log10(asv_vals + 1)
plot_df <- data.frame(Sample = samples, Count = asv_vals_log, stringsAsFactors = FALSE)

md <- as.data.frame(sample_data(ps))
md$Sample <- rownames(md)
plot_df <- inner_join(plot_df, md, by = "Sample")

group_vars <- gsub(" ", "", unlist(strsplit(columns, ",")))
if (!all(group_vars %in% colnames(plot_df)))
  stop(paste("One or more specified columns not found in metadata:", paste(setdiff(group_vars, colnames(plot_df)), collapse=", ")))
plot_df <- plot_df %>% mutate(Group = apply(select(., all_of(group_vars)), 1, function(x) paste(x, collapse = " | ")))

# --- PLOT ---
p <- ggplot(plot_df, aes(x = Group, y = Count, color = Group)) +
  geom_bar(stat = "summary", fun = mean, fill = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(width = 0.2, height = 0, size = 2, alpha = 0.7) +
  labs(title = sprintf("%s abundance grouped by: %s", asv_code, columns),
       y = "ASV abundance",
       x = "Group") +
  theme_bw(base_size = 15) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

outname <- sprintf("%s_%s_barplot.png", asv_code, gsub(",", "_", columns))
ggsave(outname, plot = p, width=9, height=5)
cat("Plot saved to", outname, "\n")
