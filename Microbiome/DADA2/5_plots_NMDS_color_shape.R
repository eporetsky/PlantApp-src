#!/usr/bin/env Rscript

library(phyloseq)
library(vegan)
library(ggplot2)
library(RColorBrewer)

# --- User settings ---
# Set these to your metadata columns
color_col <- "treatment"  # group by color
shape_col <- "source"      # group by shape

# ------------------------------

ps <- readRDS("dada2_output/phyloseq_object.rds")
meta <- data.frame(sample_data(ps), check.names = FALSE)

# Use as-is: don't convert to factor, don't drop samples, don't rename columns
# Just warn if the columns aren't there
if (!(color_col %in% colnames(meta))) stop(paste("Column for color (", color_col, ") not found!", sep=""))
if (!(shape_col %in% colnames(meta))) stop(paste("Column for shape (", shape_col, ") not found!", sep=""))

# Compute relative abundance
ps_rel <- transform_sample_counts(ps, function(x) if(sum(x)==0) x else x/sum(x))

# NMDS ordination
set.seed(42)
ord_nmds <- ordinate(ps_rel, method = "NMDS", distance = "bray", trymax=100, k=2)
# PCoA ordination
ord_pcoa <- ordinate(ps_rel, method = "PCoA", distance = "bray")

# NMDS plot
data_nmds <- plot_ordination(ps_rel, ord_nmds, justDF=TRUE)
data_nmds$color <- meta[ rownames(data_nmds), color_col ]
data_nmds$shape <- meta[ rownames(data_nmds), shape_col ]
p_nmds <- ggplot(data_nmds, aes(x=NMDS1, y=NMDS2, color=as.factor(color), shape=as.factor(shape))) +
  geom_point(size=3, alpha=0.9) +
  stat_ellipse(aes(group=as.factor(color), fill=as.factor(color)), type="t", geom="polygon", alpha=0.2, color=NA, show.legend=FALSE, inherit.aes = TRUE) +
  theme_bw() +
  labs(
    title = "NMDS (Bray-Curtis) colored by group",
    color = color_col,
    shape = shape_col
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1")
ggsave("dada2_output/NMDS_groups.png", plot=p_nmds, width=8, height=6)
cat("NMDS plot saved to dada2_output/NMDS_groups.png\n")

# PCoA plot
data_pcoa <- plot_ordination(ps_rel, ord_pcoa, justDF=TRUE)
data_pcoa$color <- meta[ rownames(data_pcoa), color_col ]
data_pcoa$shape <- meta[ rownames(data_pcoa), shape_col ]
p_pcoa <- ggplot(data_pcoa, aes(x=Axis.1, y=Axis.2, color=as.factor(color), shape=as.factor(shape))) +
  geom_point(size=3, alpha=0.9) +
  stat_ellipse(aes(group=as.factor(color), fill=as.factor(color)), type="t", geom="polygon", alpha=0.2, color=NA, show.legend=FALSE, inherit.aes = TRUE) +
  theme_bw() +
  labs(
    title = "PCoA (Bray-Curtis) colored by group",
    color = color_col,
    shape = shape_col
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1")
ggsave("dada2_output/PCoA_groups.png", plot=p_pcoa, width=8, height=6)
cat("PCoA plot saved to dada2_output/PCoA_groups.png\n")
