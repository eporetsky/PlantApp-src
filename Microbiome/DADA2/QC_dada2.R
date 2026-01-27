#!/usr/bin/env Rscript

library(ggplot2)
library(reshape2)

# ---- Read DADA2 pipeline tracking ----
track <- read.csv("dada2_output/track_reads.csv", row.names=1)
track$Sample <- rownames(track)

# Melt for ggplot ease
mt <- melt(track, id.vars="Sample", variable.name="Step", value.name="Reads")

# Plot pipeline loss for each sample
p1 <- ggplot(mt, aes(x=Step, y=Reads, group=Sample, color=Sample)) +
  geom_line(alpha=0.4) +
  geom_point(alpha=0.7) +
  scale_y_log10() +
  labs(title="DADA2 Read Retention by Step", subtitle="Each line is a sample. Log10 scale.", y="Reads (log10)", x="") +
  theme_bw() + theme(legend.position = "none")

ggsave("dada2_output/QC_DADA2_read_pipeline_log.png", p1, width=8, height=5)
print("Saved: QC_DADA2_read_pipeline_log.png")

# ---- ASV sharing and abundance ----
asv <- read.table("dada2_output/ASV_counts.tsv", header=TRUE, row.names=1, check.names=FALSE)

# How many samples does each ASV occur in?
asv_prevalence <- rowSums(asv > 0)
asv_abundance  <- rowSums(asv)

# Plot: How many ASVs are in only 1 sample, 2 samples, ...etc?
prev_tab <- data.frame(SamplesWithASV = asv_prevalence)
prev_counts <- as.data.frame(table(SamplesWithASV = prev_tab$SamplesWithASV))

p2 <- ggplot(prev_counts, aes(x=SamplesWithASV, y=Freq)) +
  geom_bar(stat="identity", fill="steelblue") +
  scale_y_log10() +
  labs(title="ASV Prevalence Across Samples", x="Samples where ASV is present", y="Number of ASVs (log10)") +
  theme_bw()

ggsave("dada2_output/QC_ASV_sample_prevalence.png", p2, width=7, height=5)
print("Saved: QC_ASV_sample_prevalence.png")

# Plot: Distribution of ASV abundances (total reads per ASV)
p3 <- ggplot(data.frame(Abundance=asv_abundance), aes(x=Abundance)) +
  geom_histogram(bins=80, fill="darkgreen", alpha=.7) +
  scale_x_log10() +
  labs(title="ASV Abundance Distribution", x="Total reads per ASV (log10)", y="Count") +
  theme_bw()

ggsave("dada2_output/QC_ASV_abundance_hist.png", p3, width=7, height=5)
print("Saved: QC_ASV_abundance_hist.png")

# ---- Total counts per sample (horizontal barplot) ----
sample_counts <- colSums(asv)
sample_counts_df <- data.frame(Sample=names(sample_counts), TotalReads=sample_counts, stringsAsFactors=FALSE)
# Order by count for clearer plot
sample_counts_df <- sample_counts_df[order(sample_counts_df$TotalReads), ]

# Calculate plot height (min 4, max 20)
plot_height <- max(4, min(20, 0.30 * nrow(sample_counts_df)))
p4 <- ggplot(sample_counts_df, aes(x=reorder(Sample, TotalReads), y=TotalReads)) +
  geom_bar(stat="identity", fill="purple4", alpha=0.8) +
  coord_flip() +
  theme_bw() +
  labs(title="Total Reads per Sample", x="Sample", y="Total Reads")
ggsave("dada2_output/QC_Total_Reads_per_sample.png", p4, width=8, height=plot_height)
print(paste0("Saved: QC_Total_Reads_per_sample.png; Height: ", plot_height))